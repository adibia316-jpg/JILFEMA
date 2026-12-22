"""MS/MS spectral libraries: import (MSP, MGF), a compact on-disk index, and library search.

Works with any library exported to MSP or MGF:
- NIST MS/MS (commercial; export your licensed copy to MSP with NIST's lib2nist program)
- MassBank (Europe), MoNA (MassBank of North America), GNPS, and in-house libraries (free / open licences)
Libraries are indexed once into ~/.jilfema/libraries (precursor-sorted arrays, metadata as JSON) and searched
offline: candidates within the precursor window are scored with weighted spectral entropy similarity
(Li et al. 2021) or cosine, as in MS-DIAL, mzmine and matchms.
"""

import gzip
import json
import os
import re

import numpy as np
import pandas as pd

from jilfema.ms import chem
from jilfema.ms import tools as mstools

LIB_DIR = os.path.join(os.path.expanduser("~"), ".jilfema", "libraries")

# where to get free libraries (download pages; file links change between releases)
SOURCES = [
    {"Library": "MassBank (Europe)", "Licence": "CC BY / CC BY-SA (per record)", "Format": "MSP (NIST format)",
     "Page": "https://github.com/MassBank/MassBank-data/releases",
     "File": "https://github.com/MassBank/MassBank-data/releases/latest/download/MassBank_NISTformat.msp",
     "Notes": "Strong in environmental contaminants, pesticides, pharmaceuticals (Eawag, UFZ, NORMAN)."},
    {"Library": "MoNA — MassBank of North America", "Licence": "CC BY 4.0 (most collections)",
     "Format": "MSP (NIST compatible)", "Page": "https://mona.fiehnlab.ucdavis.edu/downloads", "File": "",
     "Notes": "Largest open collection; choose the 'LC-MS/MS' export (several hundred MB)."},
    {"Library": "GNPS", "Licence": "CC0 for GNPS spectra; imported libraries vary", "Format": "MSP / MGF",
     "Page": "https://external.gnps2.org/gnpslibrary",
     "File": "https://external.gnps2.org/gnpslibrary/ALL_GNPS_NO_PROPOGATED.msp",
     "Notes": "Natural products, metabolites, drugs; check licences of third-party sub-libraries."},
    {"Library": "NIST MS/MS (tandem)", "Licence": "Commercial — your licensed copy", "Format": "Export to MSP",
     "Page": "https://chemdata.nist.gov/", "File": "",
     "Notes": "Use NIST's lib2nist to export the library to MSP, then import it here. Not redistributable."},
]

SOURCES += [
    {'Library':'MS-DIAL / RIKEN public MSP libraries','Licence':'Per collection; verify provider terms',
     'Format':'MSP','Page':'https://systemsomicslab.github.io/compms/msdial/main.html','File':'',
     'Notes':'Choose the correct LC-MS/MS or GC-EI collection; retain experimental versus predicted status.'},
    {'Library':'mzCloud','Licence':'Provider access/licence terms','Format':'Online search; permitted exports only',
     'Page':'https://www.mzcloud.org/','File':'',
     'Notes':'Use provider website. No public bulk/API connector or native mzCloud database reader is assumed.'},
]

META_KEYS = {"name": "Name", "formula": "Formula", "inchikey": "InChIKey", "smiles": "SMILES",
             "precursor_type": "Adduct", "adduct": "Adduct", "ion_mode": "Polarity", "ionmode": "Polarity",
             "instrument_type": "Instrument", "instrument": "Instrument", "collision_energy": "CE",
             "db#": "ID", "spectrumid": "ID", "accession": "ID", "comment": "Comment",
             "source":"Source", "source_url":"Source URL", "license":"Licence", "licence":"Licence",
             "copyright":"Copyright", "authors":"Authors", "publication":"Reference", "record_date":"Source date",
             "links":"Source identifiers", "ms_type":"MS type", "retentiontime": "RT",
             "rt": "RT"}
PRECURSOR_KEYS = ("precursormz", "precursor_mz", "pepmass", "selectedionmz")


def _norm_key(k):
    return k.strip().lower().replace(" ", "_")


def _polarity(v):
    v = str(v).strip().lower()
    return 1 if v.startswith("p") or v == "+" or v.endswith("+") else -1 if v.startswith("n") or v.endswith("-") else 0


def _open_text(path):
    return gzip.open(path, "rt", encoding="utf-8", errors="replace") if str(path).endswith(".gz") else \
        open(path, encoding="utf-8", errors="replace")


def iter_msp(path):
    """Stream (metadata dict, mz array, intensity array) records from an MSP file without loading it all."""
    meta, peaks, in_peaks = {}, [], False
    with _open_text(path) as fh:
        for line in fh:
            s = line.strip()
            if not s:
                if meta or peaks:
                    yield meta, peaks
                meta, peaks, in_peaks = {}, [], False
                continue
            if in_peaks and s.lower().startswith('name:'):
                yield meta,peaks
                meta,peaks,in_peaks={},[],False
            if in_peaks:
                for pair in s.split(";"):
                    nums = re.findall(r"[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?", pair)
                    if len(nums) >= 2:
                        peaks.append((float(nums[0]), float(nums[1])))
                continue
            key, sep, val = s.partition(":")
            if not sep:
                continue
            if _norm_key(key) == "num_peaks":
                in_peaks = True
                continue
            meta[_norm_key(key)] = val.strip()
        if meta or peaks:
            yield meta, peaks


def iter_mgf(path):
    meta, peaks, inside = {}, [], False
    with _open_text(path) as fh:
        for line in fh:
            s = line.strip()
            if s.upper() == "BEGIN IONS":
                meta, peaks, inside = {}, [], True
            elif s.upper() == "END IONS":
                inside = False
                yield meta, peaks
            elif inside and s:
                if "=" in s and not s[0].isdigit():
                    k, _, v = s.partition("=")
                    meta[_norm_key(k)] = v.strip()
                else:
                    nums = s.split()
                    if len(nums) >= 2:
                        try:
                            peaks.append((float(nums[0]), float(nums[1])))
                        except ValueError:
                            pass


MASSBANK_FIELDS = {"CH$NAME": "name", "CH$FORMULA": "formula", "CH$EXACT_MASS": "exactmass", "CH$SMILES": "smiles",
                   "CH$IUPAC": "inchi", "ACCESSION": "db#", "RECORD_TITLE": "title"}


def _massbank_records(lines):
    meta, peaks, in_peaks = {}, [], False
    for line in lines:
        s = line.rstrip("\n")
        if s.startswith("//"):
            if meta or peaks:
                yield meta, peaks
            meta, peaks, in_peaks = {}, [], False
            continue
        if in_peaks:
            if s.startswith("  "):
                nums = s.split()
                if len(nums) >= 2:
                    try:
                        peaks.append((float(nums[0]), float(nums[1])))
                    except ValueError:
                        pass
                continue
            in_peaks = False
        key, sep, val = s.partition(": ")
        if not sep:
            continue
        val = val.strip()
        if key == "PK$PEAK":
            in_peaks = True
        elif key in MASSBANK_FIELDS:
            meta.setdefault(MASSBANK_FIELDS[key], val)
            if key=='ACCESSION':
                from urllib.parse import quote
                meta['source']='MassBank'
                meta['source_url']='https://massbank.eu/MassBank/RecordDisplay?id='+quote(val,safe='')
        elif key in ('AUTHORS','LICENSE','COPYRIGHT','PUBLICATION','DATE','RECORD_DATE'):
            label='record_date' if key in ('DATE','RECORD_DATE') else key.lower()
            meta[label]='; '.join(filter(None,[meta.get(label,''),val]))
        elif key == "CH$LINK" and val.upper().startswith("INCHIKEY"):
            meta["inchikey"] = val.split(None, 1)[1] if " " in val else ""
        elif key in ("AC$MASS_SPECTROMETRY", "MS$FOCUSED_ION", "AC$CHROMATOGRAPHY"):
            k, _, v = val.partition(" ")
            k = k.upper()
            if k == "ION_MODE":
                meta["ion_mode"] = v
            elif k == "PRECURSOR_M/Z":
                meta["precursormz"] = v
            elif k == "PRECURSOR_TYPE":
                meta["precursor_type"] = v
            elif k == "COLLISION_ENERGY":
                meta["collision_energy"] = v
            elif k == "RETENTION_TIME":
                meta["retentiontime"] = v.split()[0] if v else ""
            elif k == "MS_TYPE":
                meta["ms_type"] = v
        elif key == "AC$INSTRUMENT_TYPE":
            meta["instrument_type"] = val
    if meta or peaks:
        yield meta, peaks


def iter_massbank(path):
    """MassBank record files (.txt, one record per file, or many records separated by '//'), a folder of them, or a
    .zip of them (MsBackendMassbank format)."""
    import zipfile
    if os.path.isdir(path):
        for root, _d, files in os.walk(path):
            for f in sorted(files):
                if f.lower().endswith(".txt"):
                    with open(os.path.join(root, f), encoding="utf-8", errors="replace") as fh:
                        yield from _massbank_records(fh)
    elif str(path).lower().endswith(".zip"):
        with zipfile.ZipFile(path) as z:
            for n in sorted(z.namelist()):
                if n.lower().endswith(".txt"):
                    yield from _massbank_records(z.read(n).decode("utf-8", "replace").splitlines())
    else:
        with _open_text(path) as fh:
            yield from _massbank_records(fh)


def is_massbank(path):
    """True for a MassBank record file, a folder or a zip of them."""
    import zipfile
    try:
        if os.path.isdir(path):
            return any(f.lower().endswith(".txt") for _r, _d, fs in os.walk(path) for f in fs)
        if str(path).lower().endswith(".zip"):
            with zipfile.ZipFile(path) as z:
                n = next((x for x in z.namelist() if x.lower().endswith(".txt")), None)
                return bool(n) and z.read(n)[:200].decode("utf-8", "replace").startswith("ACCESSION:")
        with _open_text(path) as fh:
            return fh.read(200).startswith("ACCESSION:")
    except (OSError, zipfile.BadZipFile):
        return False


def build_index(path, name=None, progress=None, min_peaks=1):
    """Read a library file (MSP/MGF, optionally .gz, or MassBank records: a .txt, a folder or a .zip of them) and
    save a compact index; returns the library name."""
    name = name or re.sub(r"\.(msp|mgf|txt|zip)(\.gz)?$", "", os.path.basename(str(path).rstrip("/\\")), flags=re.I)
    reader = iter_mgf if re.search(r"\.mgf(\.gz)?$", str(path), re.I) else \
        iter_massbank if is_massbank(path) else iter_msp
    size = max(os.path.getsize(path), 1) if os.path.isfile(path) else 10 ** 7
    prec, pol, offs, mzs, ints, metas = [], [], [0], [], [], []
    n = 0
    for meta, peaks in reader(path):
        n += 1
        if len(peaks) < min_peaks:
            continue
        pm = next((meta[k] for k in PRECURSOR_KEYS if k in meta), "")
        try:
            pmz = float(str(pm).split()[0]) if pm else np.nan
        except ValueError:
            pmz = np.nan
        a = np.array(peaks, float)
        a=a[np.isfinite(a).all(axis=1)&(a[:,0]>0)&(a[:,1]>0)]
        if len(a)<min_peaks:continue
        a = a[np.argsort(a[:, 0])]
        prec.append(pmz)
        pol.append(_polarity(meta.get("ion_mode", meta.get("ionmode", meta.get("charge", "")))))
        mzs.append(a[:, 0])
        ints.append(a[:, 1].astype(np.float32))
        offs.append(offs[-1] + len(a))
        m = {}
        for k, v in meta.items():
            label = META_KEYS.get(k)
            if label:
                m[label] = v
            elif k == "title" and "Name" not in m:
                m["Name"] = v
        metas.append(m)
        if progress and n % 2000 == 0:
            progress(min(0.99, (n * 600) / size))  # rough: a few hundred bytes per record
    if not prec:
        raise ValueError("No spectra with peaks were found in this file (is it MSP, MGF or MassBank records?).")
    prec = np.array(prec, float)
    order = np.argsort(np.where(np.isfinite(prec), prec, np.inf), kind="stable")
    offs = np.array(offs, np.int64)
    lens = np.diff(offs)[order]
    new_offs = np.concatenate([[0], np.cumsum(lens)]).astype(np.int64)
    mz_all = np.concatenate([mzs[i] for i in order])
    int_all = np.concatenate([ints[i] for i in order])
    os.makedirs(LIB_DIR, exist_ok=True)
    np.savez(os.path.join(LIB_DIR, name + ".npz"), prec=prec[order], pol=np.array(pol, np.int8)[order],
             offsets=new_offs, mz=mz_all, intensity=int_all)
    with open(os.path.join(LIB_DIR, name + ".json"), "w", encoding="utf-8") as fh:
        json.dump({"source": os.path.abspath(path), "spectra": int(len(order)),
                   "meta": [metas[i] for i in order]}, fh)
    if progress:
        progress(1.0)
    return name


def installed():
    """Installed libraries: name → number of spectra."""
    if not os.path.isdir(LIB_DIR):
        return {}
    out = {}
    for f in sorted(os.listdir(LIB_DIR)):
        if f.endswith(".json"):
            try:
                with open(os.path.join(LIB_DIR, f), encoding="utf-8") as fh:
                    out[f[:-5]] = json.load(fh)["spectra"]
            except (OSError, ValueError, KeyError):
                continue
    return out


def remove(name):
    for ext in (".npz", ".json"):
        p = os.path.join(LIB_DIR, name + ext)
        if os.path.exists(p):
            os.remove(p)


SCORE_METHODS = ("Entropy (weighted)", "Entropy (unweighted)", "Cosine")


def prepared(mz, intensity, precursor, tol=.02, unit="Da", noise=.01, precursor_exclusion=1.6):
    """The precise peak list used for both scoring and the processed mirror display."""
    if not np.isfinite(precursor_exclusion) or precursor_exclusion < 0:
        raise ValueError("Precursor exclusion must be finite and nonnegative.")
    limit = precursor - precursor_exclusion if precursor_exclusion else None
    if limit is not None and limit <= 0:
        return np.array([]), np.array([])
    return mstools.clean_spectrum(mz, intensity, tol, unit, noise=noise, max_mz=limit)


class Library:
    def __init__(self, name):
        self.name = name
        with np.load(os.path.join(LIB_DIR, name + ".npz"), allow_pickle=False) as z:
            self.prec, self.pol, self.offsets = z["prec"], z["pol"], z["offsets"]
            self.mz, self.intensity = z["mz"], z["intensity"]
        with open(os.path.join(LIB_DIR, name + ".json"), encoding="utf-8") as fh:
            self.meta = json.load(fh)["meta"]

    def __len__(self):
        return len(self.prec)

    def peaks(self, i):
        a, b = self.offsets[i], self.offsets[i + 1]
        return self.mz[a:b], self.intensity[a:b].astype(float)

    def candidates(self, precursor_mz, tol_da, polarity=0):
        lo=np.searchsorted(self.prec,precursor_mz-tol_da,side='left')
        hi=np.searchsorted(self.prec,precursor_mz+tol_da,side='right')
        idx = np.arange(lo, hi)
        if polarity:
            idx = idx[(self.pol[idx] == polarity) | (self.pol[idx] == 0)]
        return idx


def search(libraries, mz, intensity, precursor_mz, precursor_tol=10.0, precursor_unit="ppm", tol=0.02, unit="Da",
           polarity=0, method="Entropy (weighted)", min_score=0.5, top=10, min_matched=1,
           noise=.01, precursor_exclusion=1.6):
    """Search one MS/MS spectrum in the libraries. Returns a DataFrame of hits (best first)."""
    if not np.isfinite(precursor_mz) or precursor_mz<=0:raise ValueError('Library search needs a finite positive precursor m/z.')
    mstools._check_tolerance(precursor_tol,precursor_unit)
    mstools._check_tolerance(tol, unit)
    if method not in SCORE_METHODS:
        raise ValueError("Choose a supported spectral similarity method.")
    if not np.isfinite(min_score) or not 0 <= min_score <= 1:
        raise ValueError("Minimum score must be between zero and one.")
    if int(top) != top or top < 1 or int(min_matched) != min_matched or min_matched < 1:
        raise ValueError("Candidate count and matched peaks must be positive integers.")
    mz, intensity = np.asarray(mz, float), np.asarray(intensity, float)
    ptol = chem.tol_da(precursor_mz, precursor_tol, precursor_unit)
    rows = []
    q_clean = prepared(mz, intensity, precursor_mz, tol, unit, noise, precursor_exclusion)
    for lib in libraries:
        for i in lib.candidates(precursor_mz, ptol, polarity):
            lmz, lint = lib.peaks(i)
            r_clean = prepared(lmz, lint, lib.prec[i], tol, unit, noise, precursor_exclusion)
            if not len(q_clean[0]) or not len(r_clean[0]):
                continue
            if method.startswith("Entropy"):
                score = mstools.entropy_similarity(*q_clean, *r_clean, tol, unit, weighted=method == "Entropy (weighted)",
                                                   clean=False)
            else:
                score = _cosine(*q_clean, *r_clean, tol, unit)
            matched = _matched(q_clean[0], r_clean[0], tol, unit)
            if not np.isfinite(score) or score < min_score or matched < min_matched:
                continue
            score = float(np.clip(score, 0, 1))
            m = lib.meta[i]
            pairs = list(_pairs(q_clean[0], r_clean[0], tol, unit))
            coverage_q = float(100 * sum(q_clean[1][a] for a, _ in pairs))
            coverage_r = float(100 * sum(r_clean[1][b] for _, b in pairs))
            rows.append({"Score": score, "Score method": method, "Matched peaks": matched,
                         "Query coverage (%)": coverage_q, "Reference coverage (%)": coverage_r,
                         "Query peaks scored": len(q_clean[0]), "Reference peaks scored": len(r_clean[0]),
                         "Polarity evidence": "Known" if lib.pol[i] and polarity else "Check polarity metadata", "Name": m.get("Name", ""),
                         "Formula": m.get("Formula", ""), "Adduct": m.get("Adduct", ""),
                         "Library precursor": lib.prec[i], "Δ precursor (ppm)": chem.ppm(precursor_mz, lib.prec[i]),
                         "CE": m.get("CE", ""), "Instrument": m.get("Instrument", ""), "InChIKey": m.get("InChIKey", ""),
                         "ID": m.get("ID", ""), "Library": lib.name,
                         **{key: m.get(key, "") for key in ("Source", "Source URL", "Reference", "Licence", "Authors")},
                         "_index": int(i)})
    if not rows:
        return pd.DataFrame()
    return pd.DataFrame(rows).sort_values(["Score", "Matched peaks"], ascending=False).head(top).reset_index(drop=True)


def _pairs(a, b, tol, unit):
    """One-to-one, m/z-ordered matches using the query peak's tolerance."""
    i = j = 0
    while i < len(a) and j < len(b):
        delta = a[i] - b[j]
        window = chem.tol_da(a[i], tol, unit)
        if delta < -window:
            i += 1
        elif delta > window:
            j += 1
        else:
            yield i, j
            i += 1
            j += 1


def _matched(a, b, tol, unit):
    return sum(1 for _ in _pairs(a, b, tol, unit))


def _cosine(a_mz, a_int, b_mz, b_int, tol, unit):
    """Cosine of square-root intensities over peaks matched in m/z order."""
    ia, ib = np.sqrt(a_int), np.sqrt(b_int)
    dot = sum(ia[i] * ib[j] for i, j in _pairs(a_mz, b_mz, tol, unit))
    return float(dot / (np.linalg.norm(ia) * np.linalg.norm(ib)))


def download(url, folder=None, progress=None):
    """Download a library file (online add-on; only when the user asks), under the rules of jilfema.security:
    HTTPS to approved sites only, size limit, checksum logged. Returns the local path."""
    from jilfema import security
    path, _ = security.download(url, folder or os.path.join(LIB_DIR, "downloads"), progress)
    return path
