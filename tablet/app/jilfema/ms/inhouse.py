"""An in-house library from your own standards: for every compound of a processed quantitation batch, the
retention time and the MS/MS spectrum measured on your instrument, taken from the standard injection with the
largest peak.

- DDA / PRM / targeted MS/MS: the most intense MS/MS scan of the compound's precursor at its retention time;
- MSᴱ / All Ions (fragment scans without a precursor): the high-energy scan at the apex, keeping only the ions whose
  intensity rises and falls with the compound across its peak (correlation ≥ 0.8) — a simple deconvolution, so
  co-eluting compounds do not add their fragments;
- MRM-only compounds and files without fragment scans: the retention time is kept without a spectrum.

The result is installed as a spectral library (MSP, for library search and annotation) and as a compound list
with retention times (RT evidence in annotation), so identifications on your system can reach levels 1–2.
"""

import datetime as dt
import os

import numpy as np
import pandas as pd

from jilfema.ms import io as msio


def _open(source):
    return msio.read_run(source, lazy="auto") if isinstance(source, str) else source


def _dda_spectrum(run, mz, rt, rt_tol=0.1, ppm=20.0, consensus=False):
    tol = max(0.01, mz * ppm * 1e-6)
    cand = [s for s in run.spectra if s.ms_level >= 2 and np.isfinite(s.precursor_mz)
            and abs(s.precursor_mz - mz) <= tol and abs(s.rt - rt) <= rt_tol]
    if not cand:
        return None
    if consensus and len(cand) >= 2:
        from jilfema.ms import tools
        cm, ci = tools.consensus_spectrum([(c.mz, c.intensity) for c in cand], tol=0.01, min_frac=0.5)
        if len(cm):
            return cm, ci, f"consensus of {len(cand)} MS/MS scans of {mz:.4f} around {rt:.2f} min"
    s = max(cand, key=lambda x: x.tic)
    return np.asarray(s.mz, float), np.asarray(s.intensity, float), f"MS/MS of {mz:.4f} at {s.rt:.2f} min" + (
        f", CE {s.collision_energy:g} eV" if np.isfinite(s.collision_energy) else "")


def _high_energy_scans(run, start, end):
    """Fragment scans without a precursor (MSᴱ high energy, All Ions) between start and end."""
    from jilfema.ms.features import main_function
    main = main_function(run)
    out = []
    for s in run.spectra:
        if not (start <= s.rt <= end):
            continue
        if s.ms_level >= 2 and not np.isfinite(s.precursor_mz):
            out.append(s)
        elif s.ms_level == 1 and main is not None and s.function and s.function != main:
            if s.function == main + 1:  # the first function after the survey = high energy (lock mass is last)
                out.append(s)
    return sorted(out, key=lambda x: x.rt)


def _mse_spectrum(run, mz, apex, start, end, profile, min_corr=0.8, top=60):
    scans = _high_energy_scans(run, start, end)
    if len(scans) < 3:
        return None
    rts = np.array([s.rt for s in scans])
    prec = np.interp(rts, profile[0], profile[1]) if len(profile[0]) else None
    if prec is None or np.std(prec) == 0:
        return None
    best = scans[int(np.argmin(np.abs(rts - apex)))]
    if not len(best.mz):
        return None
    order = np.argsort(best.intensity)[::-1][:top]
    keep_mz, keep_int = [], []
    for i in order:
        m = best.mz[i]
        if m > mz + 1.5:
            continue
        tol = max(0.005, m * 10e-6)
        v = np.array([s.intensity[(s.mz >= m - tol) & (s.mz <= m + tol)].sum() for s in scans])
        if np.std(v) > 0 and np.corrcoef(v, prec)[0, 1] >= min_corr:
            keep_mz.append(m)
            keep_int.append(best.intensity[i])
    if len(keep_mz) < 2:
        return None
    o = np.argsort(keep_mz)
    return (np.array(keep_mz)[o], np.array(keep_int)[o],
            f"MSᴱ/All-ions high energy at {best.rt:.2f} min, {len(keep_mz)} co-eluting fragments")


def collect(sources, method, results, xics=None, polarity="positive", progress=None, consensus=False):
    """One entry per compound (analytes and internal standards) from the standard with the largest peak.
    sources: {file: Run or path}; results: the results table of quant.quantify; xics: the batch traces (used as the
    precursor profile for MSᴱ deconvolution). Returns a DataFrame with Name, Formula, Precursor m/z, Adduct, RT,
    Spectrum (list of (m/z, intensity) or None), Source and Note."""
    std = results[(results["Type"] == "Standard") & results["Found"]]
    meth = method.set_index("Compound")
    runs_cache = {}
    rows = []
    comps = list(method["Compound"])
    for k, c in enumerate(comps):
        g = std[std["Compound"] == c]
        r = meth.loc[c]
        row = {"Name": c, "Formula": str(r.get("Formula", "") or ""), "Precursor m/z": float(r["m/z"]),
               "Adduct": str(r.get("Adduct", "") or ""), "RT": np.nan, "Spectrum": None, "Source": "", "Note": ""}
        if g.empty:
            row["Note"] = "not found in any standard"
            rows.append(row)
            continue
        best = g.loc[g["Area"].idxmax()]
        row["RT"], row["Source"] = float(best["RT"]), str(best["File"])
        if pd.notna(r.get("Q1 (MRM/SIR)", np.nan)):
            row["Note"] = "MRM/SIR: retention time only"
            rows.append(row)
            continue
        f = best["File"]
        src = sources.get(f) if isinstance(sources, dict) else None
        if src is None:
            row["Note"] = "raw file not available: retention time only"
            rows.append(row)
            continue
        if f not in runs_cache:
            runs_cache.clear()
            runs_cache[f] = _open(src)
        run = runs_cache[f]
        sp = _dda_spectrum(run, row["Precursor m/z"], row["RT"], consensus=consensus)
        if sp is None:
            prof = (xics or {}).get(f, {}).get((c, "quant"), (np.array([]), np.array([])))
            sp = _mse_spectrum(run, row["Precursor m/z"], row["RT"], float(best["Start"]), float(best["End"]), prof)
        if sp is None:
            row["Note"] = "no fragment scans at this retention time: retention time only"
        else:
            row["Spectrum"] = list(zip(sp[0].round(5).tolist(), sp[1].round(1).tolist()))
            row["Note"] = sp[2]
        rows.append(row)
        if progress:
            progress((k + 1) / len(comps))
    out = pd.DataFrame(rows)
    out["Polarity"] = polarity
    return out


def to_msp(entries, instrument="", date=None):
    """MSP text (NIST format) of the entries that have a spectrum."""
    date = date or dt.date.today().isoformat()
    blocks = []
    for _, e in entries.iterrows():
        if not e["Spectrum"]:
            continue
        lines = [f"Name: {e['Name']}", f"PrecursorMZ: {e['Precursor m/z']:.5f}",
                 f"Precursor_type: {e['Adduct']}" if e["Adduct"] else "",
                 f"Formula: {e['Formula']}" if e["Formula"] else "",
                 f"Ion_mode: {'P' if str(e['Polarity']).startswith('pos') else 'N'}",
                 f"RetentionTime: {e['RT']:.3f}",
                 f"Instrument: {instrument}" if instrument else "",
                 f"Comments: in-house standard, {e['Source']}, {e['Note']}, {date}",
                 f"Num Peaks: {len(e['Spectrum'])}"]
        lines = [x for x in lines if x] + [f"{m} {i}" for m, i in e["Spectrum"]]
        blocks.append("\n".join(lines))
    return "\n\n".join(blocks) + "\n"


def install(entries, name, instrument=""):
    """Install the entries as a spectral library (if any have spectra) and as a compound list with retention
    times. Returns (number of spectra, number of compounds)."""
    from jilfema.ms import compounds as C
    from jilfema.ms import library as L
    n_spec = int(entries["Spectrum"].map(bool).sum())
    if n_spec:
        os.makedirs(L.LIB_DIR, exist_ok=True)
        path = os.path.join(L.LIB_DIR, f"{name}.msp")
        with open(path, "w", encoding="utf-8") as fh:
            fh.write(to_msp(entries, instrument))
        L.build_index(path, name)
    table = entries[entries["Formula"].astype(str).str.len() > 0][["Name", "Formula", "RT"]]
    n_cmp = C.import_db(table, name) if len(table) else 0
    return n_spec, n_cmp
