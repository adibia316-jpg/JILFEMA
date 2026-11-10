"""Open a Waters MassLynx .raw folder directly, without converting it.

Full-scan MS functions (MS, MSᴱ low and high energy, continuum or centroid) are decoded from the _FUNCnnn.DAT
files (see jilfema.ms.waters for the record layouts) and presented like a large indexed mzML file: one pass
builds an index (TIC, base peak, the 300 most intense peaks per scan) that is saved, and full spectra are
decoded from disk when viewed.

Safety check: before a function is used, the decoded intensity sums of complete scans are compared with the
TIC that MassLynx stored in the index. If they do not agree (median ratio outside 1 ± 1 %), the function is
refused and the run should be converted with msconvert instead. TOF MS/MS functions (targeted MS/MS, ToF-MS/MS
of fixed precursors) are product-ion spectra in the same record layout: they are read as MS/MS scans with the
precursor ("Set Mass") and collision energy of the function from _extern.inf (a function without a fixed set mass,
e.g. data-dependent MS/MS, is read with the precursor marked as not stored). Quadrupole MRM, SIR, daughter scans
and UV/PDA functions are listed and left out.
"""

import hashlib
import json
import os

import numpy as np
import pandas as pd

from jilfema.ms import waters
from jilfema.ms.lazy import CACHE_DIR, CACHE_PEAKS, INDEX_COLUMNS, LazyRun, centroid_profile

TIC_TOLERANCE = 0.01
READER_VERSION = 2
UNSUPPORTED = ("MRM", "SIR", "DAUGHTER", "DIODE", "PDA", "ANALOG", " UV")
MSMS_WORDS = ("MSMS", "MS/MS", "MS2")


def is_msms(kind):
    return any(w in str(kind).upper() for w in MSMS_WORDS)


def _first_number(text):
    import re
    m = re.search(r"-?\d+(?:\.\d+)?", str(text))
    return float(m.group(0)) if m else np.nan


def msms_settings(fs):
    """(precursor m/z, collision energy) of a TOF MS/MS function from its _extern.inf parameters (NaN when the
    function has no fixed set mass, e.g. data-dependent MS/MS)."""
    prec, ce = np.nan, np.nan
    for k, v in fs.items():
        kl = k.lower()
        if np.isnan(prec) and any(w in kl for w in ("set mass", "parent mass", "precursor mass", "msms mass")):
            val = _first_number(v)
            prec = val if np.isfinite(val) and val > 10 else np.nan
        if np.isnan(ce) and "collision energy" in kl and "low" not in kl and "ramp" not in kl:
            ce = _first_number(v)
    return prec, ce


class WatersDecodeError(Exception):
    pass


def ms_functions(raw):
    """[(function number, type text, supported?, reason)] for every _FUNCnnn.IDX in the folder."""
    general, settings = waters.read_extern(raw)
    out = []
    for idx in sorted(f for f in os.listdir(raw) if f.upper().startswith("_FUNC") and f.upper().endswith(".IDX")):
        num = int(idx[5:8])
        kind = settings.get(num, {}).get("Type", "")
        layout = waters.read_index(os.path.join(raw, idx))
        if num not in settings:  # UV/PDA and analog detectors have no MS parameters in _extern.inf
            out.append((num, "detector (UV/PDA or analog)", False, "not a mass spectrometry function"))
        elif layout is None:
            out.append((num, kind or "unknown", False, "index not readable"))
        elif any(u in kind.upper() for u in UNSUPPORTED):
            out.append((num, kind, False, "scan type not decoded directly — convert with msconvert"))
        elif is_msms(kind):
            prec, ce = msms_settings(settings[num])
            note = (f"MS/MS of m/z {prec:.4f}" if np.isfinite(prec) else "MS/MS, precursor not stored (data-dependent)") \
                + (f", CE {ce:g} eV" if np.isfinite(ce) else "")
            out.append((num, kind, True, note))
        elif kind and "MS" not in kind.upper() and "TOF" not in kind.upper():
            out.append((num, kind, False, "not a mass spectrometry function"))
        else:
            out.append((num, kind or "MS", True, ""))
    return out


def verify_function(raw, func, n_check=30):
    """Median and spread of decoded-sum / stored-TIC over complete, non-empty scans spread over the run."""
    rt, counts, tic, _ = waters.read_index(os.path.join(raw, f"_FUNC{func:03d}.IDX"))
    if tic is None:
        return np.nan, "no TIC stored in the index"
    good = np.nonzero((counts > 0) & (tic > 0))[0]
    ratios = []
    for i in good[np.linspace(0, len(good) - 1, min(n_check, len(good))).astype(int)] if len(good) else []:
        try:
            _, inten, flag = waters.read_scan(raw, func, int(i))
        except (EOFError, ValueError):
            continue
        ratios.append(inten[~flag].sum() / tic[i])
    if not ratios:
        return np.nan, "no complete scans to check"
    return float(np.median(ratios)), f"{len(ratios)} scans checked, ratio {np.min(ratios):.4f}–{np.max(ratios):.4f}"


def _polarity(general):
    text = " ".join(str(v) for k, v in general.items() if "polarity" in k.lower() or "ion mode" in k.lower())
    return "negative" if "-" in text or "neg" in text.lower() else "positive" if text else ""


def _cache_path(raw):
    parts = []
    for f in sorted(os.listdir(raw)):
        if f.upper().endswith((".DAT", ".IDX")):
            st = os.stat(os.path.join(raw, f))
            parts.append(f"{f}:{st.st_size}:{int(st.st_mtime)}")
    key = f"{os.path.abspath(raw)}|{'|'.join(parts)}|{READER_VERSION}|{CACHE_PEAKS}"
    return os.path.join(CACHE_DIR, "waters_" + hashlib.sha1(key.encode()).hexdigest() + ".npz")


class WatersRun(LazyRun):
    """A Waters .raw folder read directly; spectra decoded from the .DAT files on demand."""

    def __init__(self, raw, name, table, offsets, cache_mz, cache_int, checks):
        self._raw = raw
        super().__init__(raw, ".raw", name, table, offsets, cache_mz, cache_int)
        self.source_format = "Waters .raw (read directly)"
        size = sum(os.path.getsize(os.path.join(raw, f)) for f in os.listdir(raw))
        self.info = {"Loading": "read directly from the .raw folder — spectra decoded on demand",
                     "Folder size": f"{size / 1e9:.2f} GB", **checks}

    def reader(self):  # no mzML reader behind this run
        return None

    def load(self, scan_id):
        from jilfema.ms.io import Spectrum
        if scan_id in self._lru:
            self._lru.move_to_end(scan_id)
            return self._lru[scan_id]
        row = self.table.iloc[self._pos[scan_id]]
        func, scan = int(row["function"]), int(scan_id.rsplit("scan=", 1)[1]) - 1
        mz, inten, _ = waters.read_scan(self._raw, func, scan)
        sp = Spectrum(mz, inten, ms_level=int(row["ms_level"]), rt=float(row["rt"]), polarity=str(row["polarity"]),
                      precursor_mz=float(row["precursor_mz"]), collision_energy=float(row["collision_energy"]),
                      centroided=bool(row["centroided"]), scan_id=scan_id, function=func)
        sp.meta["scan_type"] = str(row.get("scan_type") or "full scan")
        self._lru[scan_id] = sp
        if len(self._lru) > 64:
            self._lru.popitem(last=False)
        return sp


def open_waters(raw, name=None, progress=None, use_cache=True):
    """WatersRun for a .raw folder: verifies each supported function against the stored TIC, then builds (or loads)
    the index. Raises WatersDecodeError when no function can be read reliably."""
    raw = raw.rstrip("/\\")
    name = name or os.path.basename(raw)
    issues = waters.check_folder(raw)
    funcs = ms_functions(raw)
    general, settings = waters.read_extern(raw)
    checks, ok = {}, []
    for num, kind, supported, reason in funcs:
        label = f"Function {num} ({kind})"
        if not supported:
            checks[label] = f"left out: {reason}"
            continue
        ratio, note = verify_function(raw, num)
        if reason:  # MS/MS: what was read from the method
            note = f"{reason}; {note}"
        if np.isfinite(ratio) and abs(ratio - 1) <= TIC_TOLERANCE:
            checks[label] = f"decoded and verified against the stored TIC ({note})"
            ok.append(num)
        else:
            checks[label] = f"refused: decoded intensities do not match the stored TIC ({note})"
    if not ok:
        raise WatersDecodeError("No function of this run could be decoded and verified. "
                                + " ".join(f"{k}: {v}." for k, v in checks.items())
                                + (" Folder problems: " + " ".join(issues) if issues else "")
                                + " Convert the run with msconvert instead (Import → Vendor raw files).")
    cp = _cache_path(raw)
    if use_cache and os.path.exists(cp):
        try:
            z = np.load(cp, allow_pickle=False)
            table = pd.DataFrame(json.loads(str(z["table"])))
            if set(table["function"]) == set(ok):
                return WatersRun(raw, name, table, z["offsets"], z["cache_mz"], z["cache_int"], checks)
        except Exception:  # noqa: BLE001 - a damaged cache is rebuilt
            pass
    pol = _polarity(general)
    rows, part_mz, part_int = [], [], []
    total = sum(len(waters.read_index(os.path.join(raw, f"_FUNC{f:03d}.IDX"))[0]) for f in ok)
    done = 0
    for func in ok:
        rt, counts, tic, _ = waters.read_index(os.path.join(raw, f"_FUNC{func:03d}.IDX"))
        centroid = "centroid" in settings.get(func, {}).get("Data Format", "").lower()
        msms = is_msms(settings.get(func, {}).get("Type", ""))
        prec, ce = msms_settings(settings.get(func, {})) if msms else (np.nan, np.nan)
        for i in range(len(rt)):
            try:
                mz, inten, _ = waters.read_scan(raw, func, i)
            except (EOFError, ValueError):
                mz, inten = np.zeros(0), np.zeros(0)
            bp = int(np.argmax(inten)) if len(inten) else None
            rows.append({"ms_level": 2 if msms else 1, "rt": float(rt[i]), "precursor_mz": prec, "precursor_charge": 0,
                         "polarity": pol, "collision_energy": ce,
                         "scan_id": f"function={func} process=0 scan={i + 1}", "centroided": centroid,
                         "function": func, "tic": float(inten.sum()), "bp_mz": float(mz[bp]) if bp is not None else np.nan,
                         "bp_int": float(inten[bp]) if bp is not None else 0.0, "n_peaks": len(mz),
                         "mz_min": float(mz[0]) if len(mz) else np.nan, "mz_max": float(mz[-1]) if len(mz) else np.nan,
                         "scan_type": "MS/MS" if msms else "full scan", "iso_lo": np.nan, "iso_hi": np.nan})
            cm, ci = (mz, inten) if centroid else centroid_profile(mz, inten)
            if len(cm) > CACHE_PEAKS:
                keep = np.sort(np.argpartition(ci, -CACHE_PEAKS)[-CACHE_PEAKS:])
                cm, ci = cm[keep], ci[keep]
            part_mz.append(np.asarray(cm, np.float64))
            part_int.append(np.asarray(ci, np.float32))
            done += 1
            if progress and done % 100 == 0:
                progress(min(done / max(total, 1), 1.0))
    table = pd.DataFrame(rows, columns=INDEX_COLUMNS)
    order = np.lexsort((table["function"].to_numpy(), table["rt"].to_numpy()))
    table = table.iloc[order].reset_index(drop=True)
    part_mz = [part_mz[i] for i in order]
    part_int = [part_int[i] for i in order]
    offsets = np.concatenate([[0], np.cumsum([len(m) for m in part_mz])]).astype(np.int64)
    cache_mz = np.concatenate(part_mz) if part_mz else np.zeros(0)
    cache_int = np.concatenate(part_int) if part_int else np.zeros(0, np.float32)
    try:
        os.makedirs(CACHE_DIR, exist_ok=True)
        np.savez(cp, table=json.dumps(table.to_dict("list")), offsets=offsets, cache_mz=cache_mz, cache_int=cache_int)
    except OSError:
        pass
    if progress:
        progress(1.0)
    return WatersRun(raw, name, table, offsets, cache_mz, cache_int, checks)
