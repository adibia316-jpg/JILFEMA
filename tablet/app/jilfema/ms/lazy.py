"""Large-file support: index an mzML/mzXML file once, then read spectra from disk on demand.

The index keeps, per scan, its metadata (level, time, precursor, polarity, function, TIC, base peak,
m/z range) and a reduced copy of survey scans — the CACHE_PEAKS most intense peaks, after simple
centroiding of profile data — so chromatograms and quick XICs need no file access. Full spectra are
read with pyteomics' byte-offset index when viewed. The index is saved under ~/.jilfema/cache so
the file opens instantly next time.
"""

import hashlib
import json
import os
import threading
from collections import OrderedDict

import numpy as np
import pandas as pd

from jilfema.ms.io import mass_bounds, Run, _from_mzml, _from_mzxml, _open_reader, is_ms_record, selects_precursor

CACHE_PEAKS = 300          # most intense peaks kept per survey scan for fast chromatograms/XICs
LRU_SPECTRA = 64           # full spectra kept in memory while browsing
INDEX_VERSION = 3  # 2: scan type and isolation window per scan; 3: scan filter and acquisition events
CACHE_DIR = os.path.join(os.path.expanduser("~"), ".jilfema", "cache")


def centroid_profile(mz, inten):
    """Simple centroiding of profile data: local maxima, intensity-weighted over ±1 point."""
    if len(mz) < 3:
        return mz, inten
    i = np.nonzero((inten[1:-1] > inten[:-2]) & (inten[1:-1] >= inten[2:]) & (inten[1:-1] > 0))[0] + 1
    w = inten[i - 1] + inten[i] + inten[i + 1]
    cmz = (mz[i - 1] * inten[i - 1] + mz[i] * inten[i] + mz[i + 1] * inten[i + 1]) / np.where(w > 0, w, 1)
    return cmz, inten[i]


def is_survey(sp):
    """Scans whose reduced copy is cached: MS1, and MSᴱ high-energy scans (no precursor)."""
    return sp.ms_level == 1 or np.isnan(sp.precursor_mz)


class DamagedScan(ValueError):
    """A spectrum that cannot be read from the file even after reopening it."""


class LazySpectrum:
    """Spectrum metadata with peaks loaded from the file only when .mz / .intensity are used."""

    __slots__ = ("_run", "ms_level", "rt", "precursor_mz", "precursor_charge", "polarity", "collision_energy",
                 "scan_id", "centroided", "function", "name", "meta", "_tic", "_bp", "_n", "_purity")

    def __init__(self, run, row):
        self._purity = np.nan
        self._run = run
        self.ms_level = int(row["ms_level"])
        self.rt = float(row["rt"])
        self.precursor_mz = float(row["precursor_mz"])
        self.precursor_charge = int(row["precursor_charge"])
        self.polarity = str(row["polarity"])
        self.collision_energy = float(row["collision_energy"])
        self.scan_id = str(row["scan_id"])
        self.centroided = bool(row["centroided"])
        self.function = int(row["function"])
        self.name = ""
        self.meta = {"scan_type": str(row.get("scan_type", "full scan")), "filter": str(row.get("filter", "") or ""),
                     "mz_range": (float(row.get("mz_min", np.nan)), float(row.get("mz_max", np.nan)))}
        if np.isfinite(row.get("iso_lo", np.nan)):
            self.meta["isolation"] = (float(row["iso_lo"]), float(row["iso_hi"]))
        self._tic = float(row["tic"])
        self._bp = (float(row["bp_mz"]), float(row["bp_int"]))
        self._n = int(row["n_peaks"])

    def _full(self):
        return self._run.load(self.scan_id)

    def cached_peaks(self):
        """The most intense peaks kept in the index (survey scans; empty for MS/MS) — no file access."""
        return self._run.cached(self._run._pos[self.scan_id])

    @property
    def mz(self):
        return self._full().mz

    @property
    def intensity(self):
        return self._full().intensity

    @property
    def tic(self):
        return self._tic

    @property
    def base_peak(self):
        return self._bp

    @property
    def n_peaks(self):
        return self._n


class LazyRun(Run):
    """A Run backed by a file on disk (see module docstring)."""

    def __init__(self, path, kind, name, table, offsets, cache_mz, cache_int):
        self.path, self.kind = path, kind
        self.table = table.reset_index(drop=True)
        self.offsets, self.cache_mz, self.cache_int = offsets, cache_mz, cache_int
        self._reader = None
        self._lock = threading.RLock()
        self._lru = OrderedDict()
        spectra = [LazySpectrum(self, r) for r in self.table.to_dict("records")]
        super().__init__(name, spectra, "mzML" if kind == ".mzml" else "mzXML",
                         {"Loading": "indexed — spectra read from disk on demand",
                          "File size": f"{os.path.getsize(path) / 1e9:.2f} GB"})
        self._pos = {s.scan_id: i for i, s in enumerate(self.spectra)}

    # pickling/copying for Streamlit: drop the open file handle
    def __getstate__(self):
        d = dict(self.__dict__)
        d["_reader"] = None
        d.pop("_lock", None)
        return d

    def __setstate__(self, d):
        self.__dict__.update(d)
        self._lock = threading.RLock()

    def reader(self):
        if self._reader is None:
            self._reader = _open_reader(self.path, self.kind)
        return self._reader

    def _reopen(self):
        try:
            if self._reader is not None:
                self._reader.close()
        except Exception:  # noqa: BLE001
            pass
        self._reader = None

    def close(self):
        """Release the indexed source file explicitly, including on Windows."""
        with self._lock:
            self._reopen()
            self._lru.clear()

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc_value, traceback):
        self.close()
        return False

    def load(self, scan_id):
        """One full spectrum from the file. The file handle is shared, so reads are serialised (Streamlit can run
        two reruns at once); a failed read is retried once with a fresh handle before reporting a damaged scan."""
        with self._lock:
            if scan_id in self._lru:
                self._lru.move_to_end(scan_id)
                return self._lru[scan_id]
            conv = _from_mzml if self.kind == ".mzml" else _from_mzxml
            try:
                sp = conv(self.reader().get_by_id(scan_id))
            except Exception:  # noqa: BLE001 - position or decompression error: retry once from scratch
                self._reopen()
                try:
                    sp = conv(self.reader().get_by_id(scan_id))
                except Exception as e:  # noqa: BLE001
                    self._reopen()
                    raise DamagedScan(
                        f"Scan '{scan_id}' of {os.path.basename(self.path)} could not be read ({e}). The file is "
                        "probably damaged or incompletely copied: convert or copy it again (msconvert), and check "
                        "that the copy has the same size as the original.") from e
            self._lru[scan_id] = sp
            if len(self._lru) > LRU_SPECTRA:
                self._lru.popitem(last=False)
            return sp

    def cached(self, i):
        a, b = self.offsets[i], self.offsets[i + 1]
        return self.cache_mz[a:b], self.cache_int[a:b].astype(float)

    def summary(self):
        t = self.table
        lv = t["ms_level"].value_counts().sort_index()
        rts = t["rt"].dropna()
        pols = sorted(p for p in t["polarity"].unique() if p)
        funcs = sorted(f for f in t["function"].unique() if f)
        rows = {"File": self.name, "Format": self.source_format, "Spectra": len(t),
                **{f"MS{k} spectra": int(v) for k, v in lv.items()},
                "Retention time (min)": f"{rts.min():.2f} – {rts.max():.2f}" if len(rts) else "—",
                "m/z range": f"{t['mz_min'].min():.4f} – {t['mz_max'].max():.4f}" if t["n_peaks"].sum() else "—",
                "Polarity": ", ".join(pols) or "unknown",
                "Data type": "centroid" if t["centroided"].all() else "profile (or mixed)"}
        if funcs:
            rows["Waters functions"] = ", ".join(map(str, funcs))
        rows.update(self.info)
        return rows

    def _select(self, ms_level, function):
        t = self.table
        m = t["ms_level"] == ms_level
        if function is not None:
            m &= t["function"] == function
        return np.nonzero(m.to_numpy())[0]

    def chromatogram(self, kind="TIC", ms_level=1, function=None):
        idx = self._select(ms_level, function)
        col = "tic" if kind == "TIC" else "bp_int"
        return self.table["rt"].to_numpy()[idx], self.table[col].to_numpy()[idx]

    def xic(self, mz, tol_ppm=5.0, ms_level=1, function=None, exact=False, tol_abs=None, precursor=None,
            prec_tol=0.5, polarity=None, rt_range=None):
        """Extracted-ion chromatogram: summed intensity within ±tol_ppm (or ±tol_abs Da) of mz. With `precursor`,
        only MS/MS scans of that precursor (product-ion chromatogram); these are always read from the file."""
        idx = self._select(ms_level, function)
        if rt_range is not None:
            times = self.table["rt"].to_numpy()[idx]
            idx = idx[(times >= rt_range[0]) & (times <= rt_range[1])]
        if polarity is not None:
            idx = np.array([i for i in idx if self.spectra[i].polarity == polarity], int)
        if precursor is not None:
            idx = np.array([i for i in idx if selects_precursor(self.spectra[i], precursor, prec_tol)], int)
            exact = True
        tol = tol_abs if tol_abs is not None else mz * tol_ppm * 1e-6
        rt = self.table["rt"].to_numpy()[idx]
        y = np.zeros(len(idx))
        if exact:
            for k, i in enumerate(idx):
                s = self.load(self.spectra[i].scan_id)
                lo, hi = mass_bounds(s.mz, mz - tol, mz + tol)
                y[k] = s.intensity[lo:hi].sum()
            return rt, y
        for k, i in enumerate(idx):
            a, b = self.offsets[i], self.offsets[i + 1]
            if a == b:
                continue
            seg = self.cache_mz[a:b]
            lo, hi = mass_bounds(seg, mz - tol, mz + tol)
            y[k] = self.cache_int[a + lo:a + hi].sum()
        return rt, y


# ---------------------------------------------------------------- building and caching the index

def _events(table):
    """Acquisition events as functions for files without Waters function numbers (see io.assign_functions)."""
    from jilfema.ms.io import event_key
    m1 = table["ms_level"] == 1
    if not m1.any() or (table.loc[m1, "function"] != 0).any():
        return
    keys = [event_key(1, f, t, ce, p) for f, t, ce, p in table.loc[m1, ["filter", "scan_type", "collision_energy",
                                                                         "polarity"]].itertuples(index=False)]
    order = list(dict.fromkeys(keys))
    if len(order) > 1:
        num = {k: i + 1 for i, k in enumerate(order)}
        table.loc[m1, "function"] = [num[k] for k in keys]


def _cache_path(path):
    st = os.stat(path)
    key = f"{os.path.abspath(path)}|{st.st_size}|{st.st_mtime_ns}|{INDEX_VERSION}|{CACHE_PEAKS}"
    return os.path.join(CACHE_DIR, hashlib.sha1(key.encode()).hexdigest() + ".npz")


INDEX_COLUMNS = ["ms_level", "rt", "precursor_mz", "precursor_charge", "polarity", "collision_energy", "scan_id",
                 "centroided", "function", "tic", "bp_mz", "bp_int", "n_peaks", "mz_min", "mz_max", "scan_type",
                 "iso_lo", "iso_hi", "filter"]


def build_index(path, kind, progress=None):
    """One sequential pass over the file. `progress(fraction)` is called as it goes."""
    convert = _from_mzml if kind == ".mzml" else _from_mzxml
    empty_mz, empty_int = np.zeros(0), np.zeros(0, np.float32)
    rows, part_mz, part_int = [], [], []
    with _open_reader(path, kind) as reader:
        total = max(len(reader), 1)
        for n, rec in enumerate(reader):
            if not is_ms_record(rec):  # UV/PDA spectra stored alongside the MS scans
                continue
            sp = convert(rec)
            bp = sp.base_peak
            rows.append({"ms_level": sp.ms_level, "rt": sp.rt, "precursor_mz": sp.precursor_mz,
                         "precursor_charge": sp.precursor_charge, "polarity": sp.polarity,
                         "collision_energy": sp.collision_energy, "scan_id": sp.scan_id, "centroided": sp.centroided,
                         "function": sp.function, "tic": sp.tic, "bp_mz": bp[0], "bp_int": bp[1],
                         "n_peaks": len(sp.mz), "mz_min": sp.mz[0] if len(sp.mz) else np.nan,
                         "mz_max": sp.mz[-1] if len(sp.mz) else np.nan,
                         "scan_type": sp.meta.get("scan_type", "full scan"),
                         "iso_lo": sp.meta.get("isolation", (np.nan, np.nan))[0],
                         "iso_hi": sp.meta.get("isolation", (np.nan, np.nan))[1],
                         "filter": sp.meta.get("filter", "")})
            cm, ci = empty_mz, empty_int
            if is_survey(sp) and len(sp.mz):
                cm, ci = (sp.mz, sp.intensity) if sp.centroided else centroid_profile(sp.mz, sp.intensity)
                if len(cm) > CACHE_PEAKS:
                    keep = np.sort(np.argpartition(ci, -CACHE_PEAKS)[-CACHE_PEAKS:])
                    cm, ci = cm[keep], ci[keep]
                cm, ci = cm.astype(np.float64), ci.astype(np.float32)
            part_mz.append(cm)
            part_int.append(ci)
            if progress and n % 200 == 0:
                progress(min(n / total, 1.0))
    table = pd.DataFrame(rows, columns=INDEX_COLUMNS)
    _events(table)
    # same order as small files: by retention time, then MS level
    order = np.lexsort((table["ms_level"].to_numpy(), np.nan_to_num(table["rt"].to_numpy(), nan=np.inf)))
    table = table.iloc[order].reset_index(drop=True)
    part_mz = [part_mz[i] for i in order]
    part_int = [part_int[i] for i in order]
    offsets = np.concatenate([[0], np.cumsum([len(m) for m in part_mz])]).astype(np.int64)
    cache_mz = np.concatenate(part_mz) if part_mz else empty_mz
    cache_int = np.concatenate(part_int) if part_int else empty_int
    if progress:
        progress(1.0)
    return table, offsets, cache_mz, cache_int


def open_indexed(path, kind, name=None, progress=None, use_cache=True):
    """LazyRun for `path`, building (or loading a saved) index."""
    cp = _cache_path(path)
    if use_cache and os.path.exists(cp):
        try:
            z = np.load(cp, allow_pickle=False)
            table = pd.DataFrame(json.loads(str(z["table"])))
            return LazyRun(path, kind, name or os.path.basename(path), table, z["offsets"], z["cache_mz"],
                           z["cache_int"])
        except Exception:  # noqa: BLE001 - a damaged cache is simply rebuilt
            pass
    table, offsets, cache_mz, cache_int = build_index(path, kind, progress)
    try:
        os.makedirs(CACHE_DIR, exist_ok=True)
        np.savez(cp, table=json.dumps(table.to_dict("list")), offsets=offsets, cache_mz=cache_mz,
                 cache_int=cache_int)
    except OSError:
        pass  # caching is an optimisation only
    return LazyRun(path, kind, name or os.path.basename(path), table, offsets, cache_mz, cache_int)
