"""Reading, writing and converting mass-spectrometry files.

Open formats are handled here: mzML and mzXML (read with pyteomics), MGF, MSP and a CSV peak
list; mzML is written with psims. Vendor raw files (Waters MassLynx .raw folders, Thermo .raw,
Agilent .d, Sciex .wiff, Bruker .d) are converted to mzML with ProteoWizard msconvert or
ThermoRawFileParser when one of them is installed; their vendor libraries cannot be bundled.
"""

import glob
import gzip
import hashlib
import os
import re
import shutil
import subprocess
import warnings
from dataclasses import dataclass, field

import numpy as np
import pandas as pd


@dataclass
class Spectrum:
    mz: np.ndarray
    intensity: np.ndarray
    ms_level: int = 2
    rt: float = np.nan                 # minutes
    precursor_mz: float = np.nan
    precursor_charge: int = 0
    polarity: str = ""                 # "positive" / "negative" / ""
    collision_energy: float = np.nan
    scan_id: str = ""
    centroided: bool = True
    function: int = 0                  # Waters acquisition function (MSE low/high energy), if known
    name: str = ""
    meta: dict = field(default_factory=dict)

    @property
    def tic(self):
        return float(self.intensity.sum()) if len(self.intensity) else 0.0

    @property
    def base_peak(self):
        if not len(self.mz):
            return np.nan, 0.0
        i = int(np.argmax(self.intensity))
        return float(self.mz[i]), float(self.intensity[i])

    @property
    def n_peaks(self):
        return len(self.mz)


def selects_precursor(s, precursor, prec_tol=0.5):
    """True if MS/MS scan s fragments `precursor`: inside its isolation window when known (DIA/SWATH), else its
    precursor m/z within prec_tol (DDA, PRM, ToF-MRM)."""
    iso = s.meta.get("isolation") if s.meta else None
    if iso and iso[1] - iso[0] > 2 * prec_tol:
        return iso[0] <= precursor <= iso[1]
    return abs(s.precursor_mz - precursor) <= prec_tol


class Chromatogram(tuple):
    """A stored chromatogram: unpacks as (id, kind, time in min, intensity) and also carries the selected-reaction
    (Q1 precursor / Q3 product m/z), collision energy and polarity for MRM/SRM and SIR/SIM traces."""

    def __new__(cls, cid, kind, t, y, q1=np.nan, q3=np.nan, ce=np.nan, polarity=""):
        obj = super().__new__(cls, (cid, kind, t, y))
        obj.q1, obj.q3, obj.ce, obj.polarity = q1, q3, ce, polarity
        return obj

    def __getnewargs__(self):
        return (*self, self.q1, self.q3, self.ce, self.polarity)

    def __reduce__(self):
        return (Chromatogram, self.__getnewargs__())

    @property
    def is_transition(self):
        return "reaction monitoring" in self[1] or (np.isfinite(self.q1) and np.isfinite(self.q3))

    @property
    def is_sim(self):
        return "selected ion monitoring" in self[1] or self[0].upper().startswith("SIM")


@dataclass
class Run:
    name: str
    spectra: list
    source_format: str
    info: dict = field(default_factory=dict)
    chromatograms: list = field(default_factory=list)   # [(id, kind, time in min, intensity)] stored in mzML

    def level(self, n):
        return [s for s in self.spectra if s.ms_level == n]

    def summary(self):
        lv = pd.Series([s.ms_level for s in self.spectra]).value_counts().sort_index()
        rts = [s.rt for s in self.spectra if not np.isnan(s.rt)]
        mz_lo = min((s.mz.min() for s in self.spectra if len(s.mz)), default=np.nan)
        mz_hi = max((s.mz.max() for s in self.spectra if len(s.mz)), default=np.nan)
        pols = sorted({s.polarity for s in self.spectra if s.polarity})
        funcs = sorted({s.function for s in self.spectra if s.function})
        rows = {"File": self.name, "Format": self.source_format, "Spectra": len(self.spectra),
                **{f"MS{k} spectra": int(v) for k, v in lv.items()},
                "Retention time (min)": f"{min(rts):.2f} – {max(rts):.2f}" if rts else "—",
                "m/z range": f"{mz_lo:.4f} – {mz_hi:.4f}" if not np.isnan(mz_lo) else "—",
                "Polarity": ", ".join(pols) or "unknown",
                "Data type": "centroid" if all(s.centroided for s in self.spectra) else "profile (or mixed)"}
        if funcs:
            rows["Waters functions"] = ", ".join(map(str, funcs))
        rows.update(self.info)
        return rows

    def chromatogram(self, kind="TIC", ms_level=1, function=None):
        sp = [s for s in self.spectra if s.ms_level == ms_level and (function is None or s.function == function)]
        rt = np.array([s.rt for s in sp])
        y = np.array([s.tic if kind == "TIC" else s.base_peak[1] for s in sp])
        return rt, y

    def xic(self, mz, tol_ppm=5.0, ms_level=1, function=None, exact=True, tol_abs=None, precursor=None,
            prec_tol=0.5, polarity=None, rt_range=None):
        """Extracted-ion chromatogram: summed intensity within ±tol_ppm (or ±tol_abs Da) of mz. With `precursor`,
        only MS/MS scans of that precursor are used (product-ion chromatogram for DDA, PRM/ToF-MRM and DIA)."""
        sp = [s for s in self.spectra if s.ms_level == ms_level and (function is None or s.function == function)
              and (precursor is None or selects_precursor(s, precursor, prec_tol))
              and (polarity is None or s.polarity == polarity)
              and (rt_range is None or rt_range[0] <= s.rt <= rt_range[1])]
        tol = tol_abs if tol_abs is not None else mz * tol_ppm * 1e-6
        rt, y = [], []
        for s in sp:
            lo, hi = mass_bounds(s.mz, mz - tol, mz + tol)
            rt.append(s.rt)
            y.append(float(s.intensity[lo:hi].sum()))
        return np.array(rt), np.array(y)


# ---------------------------------------------------------------- readers

def _minutes(value):
    """Retention time in minutes, honouring the unit pyteomics attaches (seconds or minutes)."""
    if value is None:
        return np.nan
    unit = str(getattr(value, "unit_info", "") or "").lower()
    v = float(value)
    return v / 60 if unit.startswith("s") else v


def _clean(mz, inten):
    mz = np.asarray(mz, float)
    inten = np.asarray(inten, float)
    order = np.argsort(mz, kind="stable")
    return mz[order], inten[order]


def _function(scan_id):
    m = re.search(r"function=(\d+)", scan_id or "")
    return int(m.group(1)) if m else 0


NON_MS_SPECTRA = ("electromagnetic radiation spectrum", "absorption spectrum", "emission spectrum")


def is_ms_record(rec):
    """False for UV/PDA spectra, which msconvert writes into the same mzML as the MS scans."""
    return not any(k in rec for k in NON_MS_SPECTRA)


def _from_mzml(s):
    """One pyteomics mzML record → Spectrum."""
    scan = (s.get("scanList") or {}).get("scan", [{}])[0]
    sp = Spectrum(*_clean(s.get("m/z array", []), s.get("intensity array", [])),
                  ms_level=int(s.get("ms level", 1)), rt=_minutes(scan.get("scan start time")),
                  polarity="positive" if "positive scan" in s else "negative" if "negative scan" in s else "",
                  centroided="profile spectrum" not in s, scan_id=s.get("id", ""))
    sp.function = _function(sp.scan_id)
    sp.meta["scan_type"] = ("SIM" if "SIM spectrum" in s else "SRM" if "SRM spectrum" in s else
                            "full scan")
    if scan.get("filter string"):  # Thermo scan filter, e.g. "FTMS + p ESI Full ms [100.00-1500.00]"
        sp.meta["filter"] = str(scan["filter string"])
    prec = (s.get("precursorList") or {}).get("precursor", [])
    if prec:
        ion = prec[0].get("selectedIonList", {}).get("selectedIon", [{}])[0]
        win = prec[0].get("isolationWindow", {})
        target = win.get("isolation window target m/z")
        sp.precursor_mz = float(ion.get("selected ion m/z", target if target is not None else np.nan))
        sp.precursor_charge = int(ion.get("charge state", 0) or 0)
        ce = prec[0].get("activation", {}).get("collision energy")
        sp.collision_energy = float(ce) if ce is not None else np.nan
        lo, hi = win.get("isolation window lower offset"), win.get("isolation window upper offset")
        if lo is not None and hi is not None:
            sp.meta["isolation"] = (float(target if target is not None else sp.precursor_mz) - float(lo),
                                    float(target if target is not None else sp.precursor_mz) + float(hi))
    elif s.get("scanList", {}).get("scan", [{}])[0].get("collision energy") is not None:
        sp.collision_energy = float(s["scanList"]["scan"][0]["collision energy"])  # e.g. Agilent All Ions
    return sp


def _from_mzxml(s):
    """One pyteomics mzXML record → Spectrum."""
    sp = Spectrum(*_clean(s.get("m/z array", []), s.get("intensity array", [])),
                  ms_level=int(s.get("msLevel", 1)), rt=_minutes(s.get("retentionTime")),
                  polarity={"+": "positive", "-": "negative"}.get(s.get("polarity", ""), ""),
                  centroided=bool(int(s.get("centroided", 1) or 0)) if "centroided" in s else True,
                  scan_id=str(s.get("id", s.get("num", ""))))
    prec = s.get("precursorMz") or []
    if prec:
        sp.precursor_mz = float(prec[0].get("precursorMz", np.nan))
        sp.precursor_charge = int(prec[0].get("precursorCharge", 0) or 0)
    if s.get("collisionEnergy") is not None:
        sp.collision_energy = float(s["collisionEnergy"])
    if s.get("filterLine"):
        sp.meta["filter"] = str(s["filterLine"])
    return sp


def event_key(ms_level, filt, scan_type, ce, polarity):
    """What makes MS1 scans belong to one acquisition event when the file has no Waters function numbers: the
    Thermo scan filter (without the mass range), else scan type, collision energy (Agilent / Thermo all-ions
    channels) and polarity (polarity switching)."""
    if filt:
        return re.sub(r"\[[^\]]*\]", "", re.sub(r"\d+\.\d+@", "@", str(filt))).strip()
    ce_key = round(float(ce)) if ce is not None and np.isfinite(ce) else None
    return f"MS{ms_level} {scan_type} CE={ce_key} {polarity}"


def assign_functions(spectra):
    """Number the MS1 acquisition events (scan filters, all-ions collision energies, polarities) as functions 1,
    2, … in order of appearance, when the file does not carry Waters function numbers and has more than one event.
    Returns the number of MS1 events."""
    ms1 = [x for x in spectra if x.ms_level == 1]
    if not ms1 or any(x.function for x in ms1):
        return len({x.function for x in ms1}) if ms1 else 0
    keys = [event_key(1, (x.meta or {}).get("filter"), (x.meta or {}).get("scan_type", "full scan"),
                      x.collision_energy, x.polarity) for x in ms1]
    order = list(dict.fromkeys(keys))
    if len(order) > 1:
        num = {k: i + 1 for i, k in enumerate(order)}
        for x, k in zip(ms1, keys):
            x.function = num[k]
    return len(order)


def _open_reader(path, kind):
    from pyteomics import mzml, mzxml
    cls = mzml.MzML if kind == ".mzml" else mzxml.MzXML
    return cls(path, decode_binary=True, use_index=True)


def read_mzml(path):
    with _open_reader(path, ".mzml") as reader:
        return [_from_mzml(s) for s in reader if is_ms_record(s)]


def read_mzxml(path):
    with _open_reader(path, ".mzxml") as reader:
        return [_from_mzxml(s) for s in reader]


def _polarity(text):
    t = str(text or "").strip().lower()
    return "positive" if t in ("positive", "pos", "p", "+") else "negative" if t in ("negative", "neg", "n", "-") else ""


def _float(v):
    try:
        return float(str(v).split()[0])
    except (TypeError, ValueError, IndexError):
        return np.nan


def read_mgf(path):
    from pyteomics import mgf
    out = []
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        for i, s in enumerate(mgf.MGF(path)):
            p = s["params"]
            charge = p.get("charge")
            sp = Spectrum(*_clean(s.get("m/z array", []), s.get("intensity array", [])),
                          ms_level=int(_float(p.get("mslevel", 2)) or 2),
                          precursor_mz=float(p["pepmass"][0]) if p.get("pepmass") else np.nan,
                          precursor_charge=int(charge[0]) if charge else 0,
                          polarity=_polarity(p.get("ionmode") or p.get("polarity")),
                          scan_id=str(p.get("scans", p.get("title", i + 1))),
                          name=str(p.get("name", p.get("title", ""))),
                          meta={k: v for k, v in p.items() if k not in ("pepmass", "charge")})
            if "rtinseconds" in p:
                sp.rt = _float(p["rtinseconds"]) / 60
            elif "rtinminutes" in p:
                sp.rt = _float(p["rtinminutes"])
            out.append(sp)
    return out


_MSP_KEYS = {"precursormz": "precursor_mz", "precursor_mz": "precursor_mz", "pepmass": "precursor_mz",
             "ion_mode": "polarity", "ionmode": "polarity", "collision_energy": "collision_energy",
             "retentiontime": "rt", "retention_time": "rt", "rt": "rt", "name": "name"}


def read_msp(path):
    """NIST/MassBank/MoNA style MSP: 'Key: value' headers, then 'Num Peaks' and 'm/z intensity' pairs."""
    text = _read_text(path)
    out = []
    for block in re.split(r"\n\s*\n", text.strip()):
        meta, peaks, in_peaks = {}, [], False
        for line in block.splitlines():
            if not line.strip():
                continue
            if in_peaks:
                for pair in re.split(r";", line):
                    nums = re.findall(r"[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?", pair)
                    if len(nums) >= 2:
                        peaks.append((float(nums[0]), float(nums[1])))
                continue
            key, _, val = line.partition(":")
            if key.strip().lower().replace(" ", "") == "numpeaks":
                in_peaks = True
                continue
            meta[key.strip()] = val.strip()
        if not peaks and not meta:
            continue
        arr = np.array(peaks) if peaks else np.zeros((0, 2))
        sp = Spectrum(*_clean(arr[:, 0], arr[:, 1]), meta=meta)
        for k, v in meta.items():
            attr = _MSP_KEYS.get(k.lower())
            if attr == "polarity":
                sp.polarity = _polarity(v)
            elif attr == "name":
                sp.name = v
            elif attr in ("precursor_mz", "collision_energy", "rt"):
                setattr(sp, attr, _float(v))
        st = meta.get("Spectrum_type", meta.get("spectrum_type", "MS2"))
        sp.ms_level = int(re.sub(r"\D", "", st) or 2)
        sp.scan_id = meta.get("DB#", meta.get("Name", str(len(out) + 1)))
        out.append(sp)
    return out


def read_csv_peaks(path_or_df):
    """Long peak table: one row per peak with columns spectrum/scan, m/z, intensity (+ optional rt,
    ms_level, precursor_mz). A two-column table (m/z, intensity) is read as one spectrum."""
    df = path_or_df if isinstance(path_or_df, pd.DataFrame) else pd.read_csv(path_or_df, sep=None, engine="python")
    cols = {c.lower().replace(" ", "").replace("_", ""): c for c in df.columns}

    def col(*names):
        return next((cols[n] for n in names if n in cols), None)

    mz_c, int_c = col("m/z", "mz", "mass"), col("intensity", "int", "abundance", "counts")
    if mz_c is None or int_c is None:
        num = df.select_dtypes("number").columns
        if len(num) < 2:
            raise ValueError("The table needs m/z and intensity columns.")
        mz_c, int_c = num[0], num[1]
    key = col("spectrum", "scan", "scanid", "spectrumid")
    groups = df.groupby(key, sort=False) if key else [(1, df)]
    out = []
    for k, g in groups:
        sp = Spectrum(*_clean(g[mz_c], g[int_c]), scan_id=str(k))
        for name, attr in [(("rt", "retentiontime", "rtmin"), "rt"), (("mslevel", "level"), "ms_level"),
                           (("precursormz", "precursor"), "precursor_mz")]:
            c = col(*name)
            if c is not None:
                v = g[c].iloc[0]
                setattr(sp, attr, int(v) if attr == "ms_level" else float(v))
        out.append(sp)
    return out


def _read_text(path):
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8", errors="replace") as fh:
        return fh.read()


READERS = {".mzml": ("mzML", read_mzml), ".mzxml": ("mzXML", read_mzxml), ".mgf": ("MGF", read_mgf),
           ".msp": ("MSP", read_msp), ".csv": ("CSV peak list", read_csv_peaks), ".txt": ("CSV peak list", read_csv_peaks)}
OPEN_EXTENSIONS = sorted(READERS)


def file_kind(path):
    p = str(path).lower().rstrip("/\\")
    if p.endswith(".gz"):
        p = p[:-3]
    return next((ext for ext in READERS if p.endswith(ext)), None)


def read_chromatograms(path):
    """Chromatograms stored in an mzML file (TIC, pressure, temperatures, PDA channels…).

    Uses the file's offset index when present, so it does not scan the spectra of a large file.
    """
    from pyteomics import mzml
    out = []
    try:
        with mzml.MzML(path, decode_binary=True, use_index=True) as r:
            ids = list(r.index["chromatogram"].keys()) if "chromatogram" in r.index else []
            if ids:
                recs = [r.get_by_id(i, element_type="chromatogram") for i in ids]
            elif os.path.getsize(path) < LARGE_FILE_MB * 1e6:
                recs = list(r.iterfind("chromatogram"))
            else:
                recs = []  # scanning a multi-GB file for chromatograms the index does not list is not worth it
    except Exception:  # noqa: BLE001 - chromatograms are optional extras
        return out
    for c in recs:
        t, y = c.get("time array"), c.get("intensity array")
        if t is None or y is None or not len(t):
            continue
        unit = str(getattr(t, "unit_info", "") or "").lower()
        kind = next((k for k in c if str(k).endswith("chromatogram")), "chromatogram")
        cid = str(c.get("id", kind))
        q1, q3, ce = _transition(c, cid)
        pol = "positive" if "positive scan" in c else "negative" if "negative scan" in c else ""
        out.append(Chromatogram(cid, kind, np.asarray(t, float) / (60 if unit.startswith("s") else 1),
                                np.asarray(y, float), q1, q3, ce, pol))
    return out


def _transition(c, cid):
    """Q1 (precursor) and Q3 (product) m/z and collision energy of an SRM/SIM chromatogram, from its
    precursor/product elements or, failing that, from an id such as 'SRM SIC Q1=300.1 Q3=150.05'."""
    def target(el):
        el = el or {}
        win = el.get("isolationWindow", {})
        v = win.get("isolation window target m/z")
        if v is None:
            v = (el.get("selectedIonList", {}).get("selectedIon", [{}])[0] or {}).get("selected ion m/z")
        return float(v) if v is not None else np.nan
    prec = c.get("precursor")
    q1, q3 = target(prec), target(c.get("product"))
    ce = (prec or {}).get("activation", {}).get("collision energy")
    m1 = re.search(r"Q1=([\d.]+)", cid)
    m3 = re.search(r"Q3=([\d.]+)", cid)
    if np.isnan(q1) and m1:
        q1 = float(m1.group(1))
    if np.isnan(q3) and m3:
        q3 = float(m3.group(1))
    if np.isnan(q1):
        ms = re.match(r"SIM SIC ([\d.]+)", cid)
        q1 = float(ms.group(1)) if ms else np.nan
    return q1, q3, float(ce) if ce is not None else np.nan


NO_SPECTRA_HELP = ("This file contains **no spectra**, only stored chromatograms. If it was converted from a Waters "
                   ".raw folder, the converter probably could not find the scan data: check that the folder still "
                   "contains its large _FUNC001.DAT, _FUNC002.DAT… files (copies without them convert to "
                   "chromatograms only), and that no filter (e.g. MS level) removed every scan. A Waters MSᴱ run "
                   "should give one spectrum per scan — several thousand.")

LARGE_FILE_MB = 300  # mzML/mzXML above this size are indexed and read on demand


def read_run(path, name=None, lazy="auto", progress=None):
    """Read any supported open-format file (optionally .gz) into a Run.

    Large mzML/mzXML files and gzip-compressed mzML/mzXML (lazy="auto", or lazy=True) are indexed instead of
    loaded, so memory use stays small whatever the file size (see jilfema.ms.lazy).
    """
    ext = file_kind(path)
    if ext is None:
        raise ValueError(f"Unsupported file type: {os.path.basename(str(path))}. "
                         f"Open formats: {', '.join(OPEN_EXTENSIONS)}. Convert vendor files first.")
    compressed_xml=str(path).lower().endswith('.gz') and ext in ('.mzml','.mzxml')
    big = (os.path.getsize(path)>LARGE_FILE_MB*1e6 or compressed_xml) if lazy=="auto" else bool(lazy)
    if big and ext in (".mzml", ".mzxml"):
        from jilfema.ms import lazy as lz
        name = name or os.path.basename(str(path))
        if str(path).lower().endswith(".gz"):
            # random access needs an uncompressed file: unpack once next to the index cache
            os.makedirs(lz.CACHE_DIR, exist_ok=True)
            st_ = os.stat(path)
            identity=f"{os.path.realpath(path)}|{st_.st_size}|{st_.st_mtime_ns}"
            target=os.path.join(lz.CACHE_DIR,hashlib.sha256(identity.encode()).hexdigest()+ext)
            if not os.path.exists(target):
                import tempfile
                part=None
                try:
                    with tempfile.NamedTemporaryFile(dir=lz.CACHE_DIR,suffix=ext+'.part',delete=False) as dst:
                        part=dst.name
                        with gzip.open(path,'rb') as src:
                            shutil.copyfileobj(src,dst,16<<20)
                    try:
                        os.replace(part,target)
                        part=None
                    except OSError:
                        if not os.path.exists(target):
                            raise
                finally:
                    if part is not None:
                        try: os.unlink(part)
                        except FileNotFoundError: pass
            path = target
        run = lz.open_indexed(path, ext, name, progress)
        if ext == ".mzml":
            run.chromatograms = read_chromatograms(path)
        return run
    label, reader = READERS[ext]
    src = path
    tmp = None
    if str(path).lower().endswith(".gz") and ext in (".mzml", ".mzxml", ".mgf"):
        import tempfile
        tmp = tempfile.NamedTemporaryFile(suffix=ext, delete=False)
        with gzip.open(path, "rb") as fh:
            shutil.copyfileobj(fh, tmp)
        tmp.close()
        src = tmp.name
    chroms = []
    try:
        spectra = reader(src)
        if ext == ".mzml":
            chroms = read_chromatograms(src)
    finally:
        if tmp:
            os.unlink(tmp.name)
    spectra.sort(key=lambda s: (np.nan_to_num(s.rt, nan=np.inf), s.ms_level))
    assign_functions(spectra)
    seen = {}
    for s in spectra:  # libraries sometimes reuse scan numbers; ids must be unique for mzML and CSV
        n = seen.get(s.scan_id, 0)
        seen[s.scan_id] = n + 1
        if n:
            s.scan_id = f"{s.scan_id}#{n + 1}"
    return Run(name or os.path.basename(str(path)), spectra, label, chromatograms=chroms)


# ---------------------------------------------------------------- writers

def write_mzml(run, path):
    from psims.mzml.writer import MzMLWriter
    levels = {s.ms_level for s in run.spectra}
    with MzMLWriter(open(path, "wb"), close=True) as w:
        w.controlled_vocabularies()
        w.file_description((["MS1 spectrum"] if 1 in levels else []) + (["MSn spectrum"] if levels - {1} else []))
        w.software_list([{"id": "JILFEMA", "version": "2", "params": ["custom unreleased software tool"]}])
        w.instrument_configuration_list([w.InstrumentConfiguration(id="IC1", component_list=[])])
        w.data_processing_list([w.DataProcessing([w.ProcessingMethod(
            order=1, software_reference="JILFEMA", params=["Conversion to mzML"])], id="DP1")])
        with w.run(id=re.sub(r"\W", "_", run.name) or "run", instrument_configuration="IC1"):
            with w.spectrum_list(count=len(run.spectra)):
                for i, s in enumerate(run.spectra):
                    params = [{"ms level": s.ms_level}, "MS1 spectrum" if s.ms_level == 1 else "MSn spectrum"]
                    if s.name:
                        params.append({"spectrum title": s.name})
                    prec = None
                    if s.ms_level > 1 and not np.isnan(s.precursor_mz):
                        prec = {"mz": float(s.precursor_mz), "charge": s.precursor_charge or None,
                                "activation": ["collision-induced dissociation"] + (
                                    [{"collision energy": float(s.collision_energy)}]
                                    if not np.isnan(s.collision_energy) else [])}
                    # psims writes "positive scan" unless told otherwise; unknown polarity is omitted
                    w.write_spectrum(s.mz, s.intensity, id=s.scan_id or f"scan={i + 1}", centroided=s.centroided,
                                     polarity=f"{s.polarity} scan" if s.polarity else None,
                                     scan_start_time=None if np.isnan(s.rt) else float(s.rt),
                                     params=params, precursor_information=prec)


def write_mgf(spectra, path, only_msn=True):
    from pyteomics import mgf
    items = []
    for i, s in enumerate(spectra):
        if only_msn and s.ms_level < 2:
            continue
        p = {"title": s.name or s.scan_id or f"spectrum {i + 1}", "mslevel": s.ms_level}
        if not np.isnan(s.precursor_mz):
            p["pepmass"] = s.precursor_mz
        if s.precursor_charge:
            p["charge"] = f"{abs(s.precursor_charge)}{'-' if s.polarity == 'negative' else '+'}"
        if not np.isnan(s.rt):
            p["rtinseconds"] = round(s.rt * 60, 3)
        if s.polarity:
            p["ionmode"] = s.polarity
        if not np.isnan(s.collision_energy):
            p["collision_energy"] = s.collision_energy
        if s.scan_id:
            p["scans"] = s.scan_id
        items.append({"m/z array": s.mz, "intensity array": s.intensity, "params": p})
    mgf.write(items, output=path, fragment_format="{:.6f} {:.6g}", key_order=["title", "pepmass", "charge", "mslevel"])
    return len(items)


def write_msp(spectra, path, only_msn=True):
    n = 0
    with open(path, "w", encoding="utf-8") as fh:
        for i, s in enumerate(spectra):
            if only_msn and s.ms_level < 2:
                continue
            fh.write(f"Name: {s.name or s.scan_id or f'spectrum {i + 1}'}\n")
            if not np.isnan(s.precursor_mz):
                fh.write(f"PrecursorMZ: {s.precursor_mz:.6f}\n")
            if s.polarity:
                fh.write(f"Ion_mode: {s.polarity.upper()[0]}\n")
            if not np.isnan(s.collision_energy):
                fh.write(f"Collision_energy: {s.collision_energy:g}\n")
            if not np.isnan(s.rt):
                fh.write(f"RetentionTime: {s.rt:.4f}\n")
            fh.write(f"Spectrum_type: MS{s.ms_level}\nNum Peaks: {len(s.mz)}\n")
            for m, it in zip(s.mz, s.intensity):
                fh.write(f"{m:.6f}\t{it:.6g}\n")
            fh.write("\n")
            n += 1
    return n


def peaks_table(spectra):
    rows = []
    for i, s in enumerate(spectra):
        rows.append(pd.DataFrame({"spectrum": s.scan_id or i + 1, "ms_level": s.ms_level, "rt_min": s.rt,
                                  "precursor_mz": s.precursor_mz, "polarity": s.polarity, "mz": s.mz,
                                  "intensity": s.intensity}))
    return pd.concat(rows, ignore_index=True) if rows else pd.DataFrame()


def write_csv(spectra, path):
    peaks_table(spectra).to_csv(path, index=False)


WRITERS = {"mzML": ".mzML", "MGF (MS/MS spectra)": ".mgf", "MSP (MS/MS spectra)": ".msp", "CSV peak list": ".csv"}


def export(run, fmt, path):
    if fmt == "mzML":
        write_mzml(run, path)
    elif fmt.startswith("MGF"):
        write_mgf(run.spectra, path, only_msn=any(s.ms_level > 1 for s in run.spectra))
    elif fmt.startswith("MSP"):
        write_msp(run.spectra, path, only_msn=any(s.ms_level > 1 for s in run.spectra))
    else:
        write_csv(run.spectra, path)


def export_bytes(run, fmt):
    import tempfile
    with tempfile.TemporaryDirectory() as d:
        p = os.path.join(d, "out" + WRITERS[fmt])
        export(run, fmt, p)
        with open(p, "rb") as fh:
            return fh.read()


# ---------------------------------------------------------------- vendor files

VENDORS = {
    "waters": "Waters MassLynx (.raw folder)",
    "thermo": "Thermo Xcalibur (.raw file)",
    "agilent": "Agilent MassHunter (.d folder)",
    "bruker": "Bruker (.d folder)",
    "sciex": "Sciex (.wiff)",
}


def vendor_kind(path):
    p = str(path).rstrip("/\\")
    low = p.lower()
    if low.endswith(".raw"):
        if os.path.isdir(p):
            return "waters"
        return "thermo"
    if low.endswith(".d") and os.path.isdir(p):
        names = {n.lower() for n in os.listdir(p)}
        if names & {"analysis.tdf", "analysis.baf", "analysis.yep"}:
            return "bruker"
        return "agilent"
    if low.endswith((".wiff", ".wiff2")):
        return "sciex"
    return None


def _first(paths):
    return next((p for p in paths if p and os.path.exists(p)), None)


def find_tools():
    """Locate installed converters. Returns {tool: path}."""
    tools = {}
    msconvert = shutil.which("msconvert") or _first(sorted(
        glob.glob(r"C:\Program Files\ProteoWizard\ProteoWizard*\msconvert.exe") +
        glob.glob(os.path.expandvars(r"%LOCALAPPDATA%\Apps\ProteoWizard*\msconvert.exe")) +
        glob.glob(r"C:\Program Files (x86)\ProteoWizard\ProteoWizard*\msconvert.exe"), reverse=True))
    if msconvert:
        tools["msconvert"] = msconvert
    trfp = shutil.which("ThermoRawFileParser") or shutil.which("ThermoRawFileParser.exe") or shutil.which(
        "thermorawfileparser") or _first(glob.glob(r"C:\Program Files\ThermoRawFileParser*\ThermoRawFileParser.exe"))
    if trfp:
        tools["ThermoRawFileParser"] = trfp
    if shutil.which("docker"):
        tools["docker"] = shutil.which("docker")
    return tools


DOCKER_IMAGE = "proteowizard/pwiz-skyline-i-agree-to-the-vendor-licenses"


def conversion_command(tool, tool_path, src, outdir, fmt="mzML", centroid=True, lockmass=None):
    """Command line for converting one vendor file. `lockmass` = (positive m/z, negative m/z) for
    Waters lock-mass correction, e.g. leucine enkephalin (556.2766, 554.2620)."""
    src = os.path.abspath(src)
    outdir = os.path.abspath(outdir)
    if tool == "ThermoRawFileParser":
        cmd = [tool_path, "-i", src, "-o", outdir, "-f", {"mzML": "2", "MGF": "0"}[fmt]]
        if not centroid:
            cmd.append("-p")
        return cmd
    args = [f"--{fmt.lower() if fmt != 'mzML' else 'mzML'}", "--zlib"]
    if lockmass:
        args += ["--filter", f"lockmassRefiner mz={lockmass[0]} mzNegIons={lockmass[1]} tol=0.1"]
    if centroid:
        args += ["--filter", "peakPicking vendor msLevel=1-"]
    if tool == "docker":
        folder, base = os.path.split(src)
        return [tool_path, "run", "--rm", "-v", f"{folder}:/data", "-v", f"{outdir}:/out", DOCKER_IMAGE,
                "wine", "msconvert", f"/data/{base}", *args, "-o", "/out"]
    return [tool_path, src, *args, "-o", outdir]


def run_conversion(cmd, timeout=3600):
    """Run a converter. Returns (success, combined log)."""
    try:
        res = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout)
    except FileNotFoundError as e:
        return False, f"Converter not found: {e}"
    except subprocess.TimeoutExpired:
        return False, f"Conversion did not finish within {timeout // 60} minutes."
    return res.returncode == 0, (res.stdout or "") + (res.stderr or "")


def converted_file(src, outdir, fmt="mzML"):
    """Path of the converter's output for `src` (both tools name it after the input file)."""
    stem = os.path.splitext(os.path.basename(str(src).rstrip("/\\")))[0]
    ext = ".mzML" if fmt == "mzML" else ".mgf"
    hits = [p for p in glob.glob(os.path.join(outdir, stem + "*")) if p.lower().endswith(ext.lower())]
    return max(hits, key=os.path.getmtime) if hits else None


def bytes_to_tempfile(data, suffix):
    import tempfile
    tmp = tempfile.NamedTemporaryFile(suffix=suffix, delete=False)
    tmp.write(data if isinstance(data, bytes) else data.encode())
    tmp.close()
    return tmp.name


def read_any(path, name=None, lazy="auto"):
    """Any supported data: open formats (mzML, mzXML, MGF … also .gz) or a vendor raw file / folder (Waters .raw
    read directly, others converted once and cached). Used to read whole folders of injections."""
    if vendor_kind(path):
        run, _note = open_vendor(path)
        if name:
            run.name = name
        return run
    return read_run(path, name=name, lazy=lazy)


def list_data(folder, open_formats=(".mzml", ".mzxml", ".mzml.gz", ".mzxml.gz"), vendor=True):
    """Injection files in a folder, sorted by name (usually the injection order): mzML / mzXML files and, with
    vendor=True, Waters / Thermo .raw, Agilent / Bruker .d and Sciex .wiff. Returns full paths."""
    out = []
    for f in sorted(os.listdir(folder), key=str.lower):
        p = os.path.join(folder, f)
        low = f.lower()
        if os.path.isfile(p) and low.endswith(open_formats):
            out.append(p)
        elif vendor and vendor_kind(p) and not low.endswith(".d.zip"):
            out.append(p)
    return out


def source_metadata_key(path):
    """File-tree metadata fingerprint; intentionally does not hash potentially multi-GB contents."""
    path=os.path.abspath(os.fspath(path));items=[]
    if os.path.isdir(path):
        def failed(error):raise error
        for folder,_,files in os.walk(path,onerror=failed):
            for name in files:
                full=os.path.join(folder,name);stat=os.stat(full)
                items.append((os.path.relpath(full,path),stat.st_size,stat.st_mtime_ns))
    else:
        stat=os.stat(path);items=[('',stat.st_size,stat.st_mtime_ns)]
    return hashlib.sha256(repr((path,sorted(items))).encode()).hexdigest()


def open_vendor(path, progress=None, direct=True, lockmass=None, centroid=True):
    """Open a vendor raw file or folder in one step: Waters .raw folders are read directly (verified against the
    stored TIC, see jilfema.ms.waters_run); everything else — and Waters functions that cannot be decoded
    directly (DDA MS/MS, MRM, SIR) — is converted in the background with ThermoRawFileParser or ProteoWizard
    msconvert, cached, and opened. Returns (Run, note)."""
    import hashlib
    kind = vendor_kind(path)
    if kind is None:
        raise ValueError(f"Not a vendor raw file or folder: {path}")
    note = ""
    if kind == "waters" and direct:
        from jilfema.ms import waters_run
        try:
            funcs = waters_run.ms_functions(path)
            run = waters_run.open_waters(path, progress=progress)
            skipped = [f"{n} ({k})" for n, k, ok, _ in funcs if not ok and "detector" not in k]
            if not skipped:
                return run, "Read directly from the .raw folder."
            note = ("Read directly; function(s) " + ", ".join(skipped) + " need conversion — converting the whole "
                    "run instead so that every function is available.")
        except waters_run.WatersDecodeError as e:
            note = f"Direct reading refused ({e}). Converting instead."
    tools = find_tools()
    if kind == "thermo" and "ThermoRawFileParser" in tools:
        tool = "ThermoRawFileParser"
    elif "msconvert" in tools:
        tool = "msconvert"
    elif "docker" in tools:
        tool = "docker"
    else:
        raise ValueError(
            f"{VENDORS[kind]} files are converted with a free converter that is not installed: install "
            "ProteoWizard (msconvert, Windows; reads Waters, Thermo, Agilent, Sciex and Bruker — all acquisition modes "
            "including DDA, DIA, MRM and SIR)" + (" or ThermoRawFileParser (any system)" if kind == "thermo" else "")
            + ", then open the file again." + (f" {note}" if note else ""))
    from jilfema.ms.lazy import CACHE_DIR
    fingerprint=source_metadata_key(path)
    key = hashlib.sha256(f"{fingerprint}|{lockmass}|{centroid}|{tool}|{tools[tool]}".encode()).hexdigest()[:24]
    outdir = os.path.join(CACHE_DIR, "converted", key)
    out = converted_file(path, outdir)
    if not out:
        os.makedirs(outdir, exist_ok=True)
        ok, log = run_conversion(conversion_command(tool, tools[tool], path, outdir, "mzML", centroid, lockmass))
        out = converted_file(path, outdir)
        if not ok or not out:
            raise ValueError((f"{note} " if note else "") + f"Conversion with {tool} failed: {log[-800:]}")
    run = read_run(out, name=os.path.basename(str(path).rstrip("/\\")), progress=progress)
    return run, (note + " " if note else "") + f"Converted with {tool} (cached for next time)."


def mass_bounds(masses, lower, upper):
    """Slice indices for a closed m/z interval, scalar or vector bounds."""
    return np.searchsorted(masses, lower, "left"), np.searchsorted(masses, upper, "right")

def survey_function(counts):
    """Prefer the lowest numbered main function, excluding sparse reference channels."""
    if not counts:
        return None
    cutoff = max(counts.values()) * 0.5
    return min((f for f, n in counts.items() if n >= cutoff),
               key=lambda f: (f is None, f if f is not None else 0))
