# Copyright (c) 2026 Adibia .U. Nathan. All rights reserved.
"""Targeted quantitation of many compounds in many LC-MS files (a quantitation batch).

- Each file is read once: the extracted-ion chromatograms of all compounds (and their qualifier ions) are taken
  in the same pass, kept only around the expected retention time, and the file is closed — so batches of hundreds
  of files fit in memory. Files can be read in parallel (threads).
- Peaks: the largest peak within the retention-time window, boundaries at the valleys or near the baseline, linear
  baseline, area, height, S/N; boundaries can be set by hand.
- Response: area or height, divided by the internal standard's response when one is assigned.
- Calibration per compound: linear or quadratic, weighting none / 1/x / 1/x² / 1/y, intercept or through zero,
  standards can be excluded; R², equation, Sy/x, LOD / LOQ, back-calculated accuracy.
- Results: concentration of every sample × dilution factor, QC accuracy, and flags (not found, < LOD, < LOQ, above
  the calibration range, retention-time shift, qualifier ion ratio, low internal standard).
"""

import os
from concurrent.futures import ThreadPoolExecutor

import re

import numpy as np
import pandas as pd

TYPES = ["Standard", "QC", "Blank", "Sample", "Skip"]
MODELS = ["Linear", "Quadratic", "Average response factor", "Point to point"]
WEIGHTS = ["None", "1/x", "1/x²", "1/y", "1/y²"]
ORIGINS = ["Include intercept", "Force through zero", "Include origin as a point"]
MS_EXT = (".mzml", ".mzxml")

METHOD_COLUMNS = ["Compound", "Formula", "Adduct", "m/z", "RT (min)", "RT window (min)", "Tolerance (ppm)", "Tolerance (Da)",
                  "Qualifier m/z", "Internal standard", "Is internal standard", "MS level", "Polarity", "Function",
                  "Precursor m/z", "Q1 (MRM/SIR)", "Q3 (MRM)", "Qualifier Q3 (MRM)", "More qualifier m/z", "Group", "Limit", "Full-run RT fallback", "Concentration units"]
MRM_TOL = 0.5  # Da: unit-resolution matching of stored MRM / SIR chromatograms
SAMPLE_COLUMNS = ["File", "Sample name", "Type", "Level", "Dilution factor", "Internal standard", "Subtract blank"]
NO_IS = "(none)"  # in the sample list or the override table: no internal-standard correction


# ------------------------------------------------------------------------------------------------ inputs
def list_files(folder, vendor=True):
    """Injections in a folder (sorted by name, i.e. usually the injection order): mzML / mzXML files and vendor raw
    data — Waters .raw folders (read directly), Thermo .raw, Agilent .d … (converted once, then cached)."""
    from jilfema.ms import io as msio
    return msio.list_data(folder, vendor=vendor)


def guess_type(name):
    n = name.lower()
    if any(w in n for w in ("blank", "blk", "solvent")):
        return "Blank", ""
    if "qc" in n:
        return "QC", _number(n)
    if any(w in n for w in ("std", "cal", "standard", "level", "lvl")):
        return "Standard", _number(n)
    return "Sample", ""


def _number(text):
    import re
    m = re.findall(r"(\d+(?:[.,]\d+)?)", text.replace("_", " "))
    return m[-1].replace(",", ".") if m else ""


def checkbox_values(series, field, default=False):
    """Normalize imported checkboxes explicitly; strings such as 'False' are never truthy flags."""
    yes={'true','yes','y','t','1','1.0','1,0','is','istd','internal','internal standard'}
    no={'false','no','n','f','0','0.0','0,0','analyte','target','compound','standard','external','external standard','not internal standard'}
    blank={'','none','nan','na','n/a','<na>'}
    values=[];invalid=[]
    for value in series:
        token=' '.join(str(value).strip().casefold().split())
        if pd.isna(value) or token in blank:values.append(bool(default))
        elif token in yes:values.append(True)
        elif token in no:values.append(False)
        else:invalid.append(value);values.append(bool(default))
    if invalid:
        examples=', '.join(repr(v) for v in invalid[:3])
        raise ValueError(f'{field}: unrecognised checkbox value(s) {examples}. Use True/False, Yes/No or 1/0; leave blank for the default.')
    return pd.Series(values,index=series.index,name=series.name,dtype=bool)


def method_editor_table(method):
    """Supply optional fields and editor-compatible dtypes without requiring a full method."""
    m=method.copy()
    text={'Compound','Formula','Adduct','Internal standard','Group','More qualifier m/z','Polarity','Concentration units'}
    for col in METHOD_COLUMNS:
        if col not in m:m[col]='' if col in text else np.nan
    for col in text:m[col]=m[col].fillna('').astype(str)
    m['Polarity']=m['Polarity'].replace('', 'From adduct')
    m['Is internal standard']=checkbox_values(m['Is internal standard'],'Is internal standard')
    m['Full-run RT fallback']=checkbox_values(m['Full-run RT fallback'],'Full-run RT fallback')
    return m


def method_numbers(series, field):
    """Parse method numbers with a dot or decimal comma; do not silently discard invalid entries."""
    text = series.astype("string").str.strip()
    blank = series.isna() | text.eq("").fillna(False)
    normalized = text.str.replace(",", ".", regex=False)
    values = pd.to_numeric(normalized, errors="coerce").astype(float)
    invalid = ~blank & ~np.isfinite(values)
    if invalid.any():
        examples = ", ".join(repr(v) for v in series[invalid].head(3))
        raise ValueError(f"{field}: invalid numeric value(s) {examples}. Use a dot or decimal comma, without thousands separators.")
    return values


def target_mz(row):
    """m/z of a compound: given, or from its formula and adduct."""
    raw = row.get("m/z")
    v = method_numbers(pd.Series([raw]), "m/z").iloc[0] if isinstance(raw, str) else float(raw) if pd.notna(raw) else np.nan
    if pd.notna(v):
        if not np.isfinite(v) or v <= 0:
            raise ValueError("m/z must be positive, or blank to calculate it from the formula.")
        return float(v)
    from jilfema.ms import chem
    formula = row.get("Formula")
    f = str(formula).strip() if pd.notna(formula) else ""
    if not f:
        raise ValueError(f"{row.get('Compound')}: give an m/z or a formula.")
    adduct = row.get("Adduct")
    a = str(adduct).strip().translate(str.maketrans("⁺⁻", "+-")) if pd.notna(adduct) else ""
    a = a or "[M+H]+"
    if a not in chem.ADDUCTS:
        raise ValueError(f"Unknown adduct {a!r}; select an ion from the Adduct list.")
    return float(chem.ADDUCTS[a].mz(chem.monoisotopic_mass(chem.parse_formula(f))))


def mass_half_width(mz, ppm=5.0, da=np.nan):
    """Symmetric extraction half-width in Da. Explicit Da overrides ppm for each ion."""
    mz = float(mz)
    if not np.isfinite(mz) or mz <= 0:
        raise ValueError("Extraction m/z must be finite and positive.")
    width = float(da) if pd.notna(da) else mz * float(ppm) * 1e-6
    if not np.isfinite(width) or width <= 0:
        raise ValueError("Mass tolerance must be finite and positive (a ± half-width).")
    return width


def set_mass_tolerance(method, compound, value, unit):
    """Update one target's raw method; ppm mode explicitly clears the Da override."""
    value=float(value)
    if not np.isfinite(value) or value<=0:raise ValueError('Mass tolerance must be positive and finite.')
    if unit not in ('ppm','Da'):raise ValueError('Choose ppm or Da.')
    out=method_editor_table(method)
    match=out['Compound'].astype(str).str.strip().eq(str(compound))
    if match.sum()!=1:raise ValueError('Choose one unique compound from the method.')
    prepared=prepare_method(out)
    for field in ('Tolerance (ppm)','Tolerance (Da)'):out[field]=method_numbers(out[field],field)
    mz=float(prepared.set_index('Compound').at[compound,'m/z'])
    out.loc[match,'Tolerance (Da)']=value if unit=='Da' else np.nan
    out.loc[match,'Tolerance (ppm)']=value/mz*1e6 if unit=='Da' else value
    return out


def prepare_method(method):
    """Clean the compound table: m/z computed, defaults filled, duplicates refused."""
    m = method_editor_table(method)
    m = m[m["Compound"].astype(str).str.strip().ne("") & m["Compound"].notna()].reset_index(drop=True)
    m["Compound"] = m["Compound"].astype(str).str.strip()
    if m["Compound"].duplicated().any():
        raise ValueError("Compound names must be unique: " + ", ".join(m.loc[m["Compound"].duplicated(),
                                                                                "Compound"]))
    for col in ("m/z", "RT (min)", "RT window (min)", "Tolerance (ppm)", "Tolerance (Da)",
                "Q1 (MRM/SIR)", "Q3 (MRM)", "Qualifier Q3 (MRM)", "Qualifier m/z", "MS level",
                "Function", "Precursor m/z", "Limit"):
        m[col] = method_numbers(m[col], col)
    m["Adduct"] = m["Adduct"].astype("string").fillna("").str.strip().str.translate(str.maketrans("⁺⁻", "+-"))
    aliases={'':'From adduct','nan':'From adduct','none':'From adduct','auto':'From adduct','from adduct':'From adduct',
             'positive':'Positive','pos':'Positive','+':'Positive','negative':'Negative','neg':'Negative','-':'Negative',
             'any':'Any','all':'Any','both':'Any'}
    raw_pol=m['Polarity'].fillna('').astype(str).str.strip().str.lower()
    invalid=~raw_pol.isin(aliases)
    if invalid.any():raise ValueError('Polarity must be From adduct, Positive, Negative or Any.')
    m['Polarity']=raw_pol.map(aliases)
    derive = m["m/z"].isna() & m["Q1 (MRM/SIR)"].isna()
    m.loc[derive & m["Adduct"].eq(""), "Adduct"] = "[M+H]+"
    m["m/z"] = [(r["Q3 (MRM)"] if pd.notna(r["Q3 (MRM)"]) else r["Q1 (MRM/SIR)"]) if pd.notna(r["Q1 (MRM/SIR)"])
                else target_mz(r) for _, r in m.iterrows()]
    m["RT window (min)"] = pd.to_numeric(m["RT window (min)"], errors="coerce").fillna(0.3)
    da = m["Tolerance (Da)"]
    given = da.notna() & da.astype("string").str.strip().ne("")
    m["Tolerance (Da)"] = pd.to_numeric(da, errors="coerce")
    if (given & (~np.isfinite(m["Tolerance (Da)"]) | (m["Tolerance (Da)"] <= 0))).any():
        raise ValueError("Tolerance (Da) must be a positive finite ± half-width; leave it blank to use ppm.")
    m["Tolerance (ppm)"] = pd.to_numeric(m["Tolerance (ppm)"], errors="coerce").fillna(5.0)
    widths = [mass_half_width(mz, ppm, da) for mz, ppm, da in
              zip(m["m/z"], m["Tolerance (ppm)"], m["Tolerance (Da)"])]
    # Mirror the quantifier's active window in ppm for reporting and existing consumers.
    m["Tolerance (ppm)"] = np.asarray(widths) / m["m/z"].to_numpy(float) * 1e6
    m["RT (min)"] = pd.to_numeric(m["RT (min)"], errors="coerce")
    m["Qualifier m/z"] = pd.to_numeric(m["Qualifier m/z"], errors="coerce")
    m["Is internal standard"] = checkbox_values(m["Is internal standard"], "Is internal standard")
    for field in ('RT window (min)','Qualifier m/z','Precursor m/z','Q1 (MRM/SIR)','Q3 (MRM)','Qualifier Q3 (MRM)'):
        if (m[field].notna() & (m[field]<=0)).any():raise ValueError(field+': use positive values or leave optional fields blank.')
    if (m['RT (min)'].notna() & (m['RT (min)']<0)).any():raise ValueError('RT (min): retention time cannot be negative.')
    for field in ('MS level','Function'):
        values=m[field].dropna()
        if ((values<1)|(values!=np.floor(values))).any():raise ValueError(field+': use positive whole numbers, not fractions.')
    m["MS level"] = pd.to_numeric(m["MS level"], errors="coerce").fillna(1).astype(int)
    m["Function"] = pd.to_numeric(m["Function"], errors="coerce")       # empty = any function
    m["Precursor m/z"] = pd.to_numeric(m["Precursor m/z"], errors="coerce")  # MS2: product ions of this precursor
    m["Internal standard"] = m["Internal standard"].fillna("").astype(str).str.strip()
    m["Group"] = m["Group"].fillna("").astype(str).str.strip()  # compound group for summed totals (e.g. PFAS-20)
    # further confirming ions, e.g. "210.10; 174.05" (the first qualifier stays in 'Qualifier m/z')
    m["More qualifier m/z"] = m["More qualifier m/z"].fillna("").astype(str).str.strip().replace("nan", "")
    m["Limit"] = pd.to_numeric(m["Limit"], errors="coerce")       # limit value (EQS, MRL …) for exceedance checks
    bad = set(m["Internal standard"]) - set(m["Compound"]) - {""}
    if bad:
        raise ValueError("Unknown internal standard(s): " + ", ".join(sorted(bad)))
    is_names=set(m.loc[m['Is internal standard'],'Compound'])
    assigned=m.loc[m['Internal standard'].ne('')]
    if any(r['Internal standard']==r['Compound'] for _,r in assigned.iterrows()):raise ValueError('A compound cannot be its own internal standard.')
    unmarked=set(assigned['Internal standard'])-is_names
    if unmarked:raise ValueError('Mark the referenced compound(s) as internal standards: '+', '.join(sorted(unmarked)))
    return m


# ------------------------------------------------------------------------------------------------ extraction

POLARITIES = ["From adduct", "Positive", "Negative", "Any"]


def _polarity(value):
    text=str(value or '').strip().lower()
    return 'positive' if text in ('positive','pos','+','⁺') else 'negative' if text in ('negative','neg','-','⁻') else ''


def polarity_policy(row):
    """Auto policies keep channels separate; unknown metadata is a fallback channel."""
    value=str(row.get('Polarity') or '').strip().lower()
    if value in ('positive','pos','+','⁺'):return 'positive'
    if value in ('negative','neg','-','⁻'):return 'negative'
    if value in ('any','all','both'):return 'any'
    adduct=str(row.get('Adduct') or '').strip().translate(str.maketrans('⁺⁻','+-'))
    return 'auto_positive' if adduct.endswith('+') else 'auto_negative' if adduct.endswith('-') else 'auto_any'


def _channel(counts,policy):
    """One documented channel, with unknown-only fallback for automatic selection."""
    if policy=='any':return '*'
    if policy in ('positive','negative'):return policy
    want=policy.removeprefix('auto_')
    if want in ('positive','negative'):
        return want if counts.get(want,0)>0 else '' if counts.get('',0)>0 else None
    known=[p for p in ('positive','negative') if counts.get(p,0)>0]
    return max(known,key=lambda p:counts[p]) if known else '' if counts.get('',0)>0 else None


def _polarity_chroms(chroms,policy):
    counts={}
    for c in chroms:
        pol=_polarity(getattr(c,'polarity',''));counts[pol]=counts.get(pol,0)+len(c[2])
    channel=_channel(counts,policy)
    return list(chroms) if channel=='*' else [c for c in chroms if _polarity(getattr(c,'polarity',''))==channel] if channel is not None else []

def _windows(method, extra=0.5):
    """(compound, kind, m/z, half-width Da, RT low, RT high, scan selector) for every quantifier and qualifier ion.
    The scan selector is (MS level, function or None, precursor m/z or None)."""
    rows = []
    for _, r in method.iterrows():
        if pd.notna(r.get("Q1 (MRM/SIR)", np.nan)):
            continue  # MRM / SIR compounds come from stored chromatograms (see _transitions)
        lo, hi = (r["RT (min)"] - r["RT window (min)"] - extra, r["RT (min)"] + r["RT window (min)"] + extra) \
            if pd.notna(r["RT (min)"]) and not r.get("Full-run RT fallback",False) else (-np.inf, np.inf)
        sel = (int(r.get("MS level", 1) if pd.notna(r.get("MS level", 1)) else 1),
               int(r["Function"]) if pd.notna(r.get("Function", np.nan)) else None,
               float(r["Precursor m/z"]) if pd.notna(r.get("Precursor m/z", np.nan)) else None, polarity_policy(r))
        for kind, mz in (("quant", r["m/z"]), ("qual", r["Qualifier m/z"])) + tuple(extra_qualifiers(r)):
            if pd.notna(mz):
                rows.append((r["Compound"], kind, float(mz), mass_half_width(mz, r["Tolerance (ppm)"], r.get("Tolerance (Da)", np.nan)), lo, hi, sel))
    return rows


MAX_QUALIFIERS = 5  # confirming ions per compound: 'qual', 'qual2' … 'qual5'


def extra_qualifiers(row):
    """The further confirming ions of a compound row as (kind, m/z): ('qual2', …), ('qual3', …)."""
    text = str(row.get("More qualifier m/z", "") or "")
    vals = [float(v) for v in re.split(r"[;,\s]+", text) if re.fullmatch(r"\d+(\.\d*)?", v.strip())]
    return [(f"qual{k}", v) for k, v in enumerate(vals[:MAX_QUALIFIERS - 1], start=2)]


def qualifier_kinds(x, c):
    """The confirming-ion traces present for compound c in one file's traces."""
    return [k for k in ["qual"] + [f"qual{i}" for i in range(2, MAX_QUALIFIERS + 1)] if (c, k) in x]


def _matches(sel, level, function, scan):
    lv, fn, prec = sel[:3]
    policy=sel[3] if len(sel)>3 else "any"
    pol=_polarity(getattr(scan,"polarity",""))
    if policy in ("positive","negative") and pol!=policy:return False
    if policy in ("auto_positive","auto_negative") and pol not in ("",policy.removeprefix("auto_")):return False
    if level != lv or (fn is not None and function != fn):
        return False
    if prec is not None:
        from jilfema.ms.io import selects_precursor
        return selects_precursor(scan, prec)
    return True


def _scans(source, levels=(1,)):
    """Scans (Spectrum objects) of a Run or of an mzML/mzXML file at the given MS levels, read one at a time."""
    if not isinstance(source, str):
        for sp in source.spectra:
            if sp.ms_level in levels:
                yield sp
        return
    from jilfema.ms import io as msio
    kind = os.path.splitext(source)[1].lower()
    conv = msio._from_mzml if kind == ".mzml" else msio._from_mzxml
    with msio._open_reader(source, kind) as reader:
        for rec in reader:
            if kind == ".mzml" and not msio.is_ms_record(rec):
                continue
            if int(rec.get("ms level", rec.get("msLevel", 1)) or 1) not in levels:
                continue
            yield conv(rec)


def _match_chromatogram(chroms, q1, q3=np.nan, tol=MRM_TOL):
    """The stored MRM (q1 → q3) or SIR/SIM (q1) chromatogram closest to the given masses, or None."""
    best, dist = None, np.inf
    for c in chroms:
        if not np.isfinite(getattr(c, "q1", np.nan)) or abs(c.q1 - q1) > tol:
            continue
        if np.isfinite(q3):
            if not getattr(c, "is_transition", False) or not np.isfinite(c.q3) or abs(c.q3 - q3) > tol:
                continue
            d = abs(c.q1 - q1) + abs(c.q3 - q3)
        else:
            if not getattr(c, "is_sim", False):
                continue
            d = abs(c.q1 - q1)
        if d < dist:
            best, dist = c, d
    return best


def _transitions(source, method, extra=0.5):
    """Traces of the MRM / SIR compounds from the chromatograms stored in the file."""
    rows = method[method["Q1 (MRM/SIR)"].notna()] if "Q1 (MRM/SIR)" in method else method.head(0)
    if rows.empty:
        return {}
    if isinstance(source, str):
        from jilfema.ms import io as msio
        chroms = msio.read_chromatograms(source)
    else:
        chroms = list(getattr(source, "chromatograms", []) or [])
    out = {}
    for _, r in rows.iterrows():
        policy=polarity_policy(r)
        quant_candidates=[c for c in chroms if _match_chromatogram([c], float(r["Q1 (MRM/SIR)"]),
                           float(r["Q3 (MRM)"]) if pd.notna(r["Q3 (MRM)"]) else np.nan) is not None]
        selected_quant=_polarity_chroms(quant_candidates,policy)
        channel='*' if policy=='any' else _polarity(getattr(selected_quant[0],'polarity','')) if selected_quant else None
        selected_chroms=chroms if channel=='*' else [c for c in chroms if _polarity(getattr(c,'polarity',''))==channel] if channel is not None else []
        lo, hi = (r["RT (min)"] - r["RT window (min)"] - extra, r["RT (min)"] + r["RT window (min)"] + extra) \
            if pd.notna(r["RT (min)"]) and not r.get("Full-run RT fallback",False) else (-np.inf, np.inf)
        for kind, q3 in (("quant", r["Q3 (MRM)"]), ("qual", r["Qualifier Q3 (MRM)"])):
            if kind == "qual" and pd.isna(q3):
                continue
            c = _match_chromatogram(selected_chroms, float(r["Q1 (MRM/SIR)"]), float(q3) if pd.notna(q3) else np.nan)
            if c is None:
                out[(r["Compound"], kind)] = (np.array([]), np.array([]))
                continue
            t, y = np.asarray(c[2], float), np.asarray(c[3], float)
            keep = (t >= lo) & (t <= hi)
            out[(r["Compound"], kind)] = (t[keep], y[keep])
    return out


def extract(source, method, extra=0.5):
    """All XICs of one file in one pass: {(compound, 'quant'|'qual'): (rt, intensity)}, each from the scans its
    compound uses (MS level, function, precursor) and kept only within its retention-time window ± `extra` min.
    MRM / SIR compounds (with a Q1) are taken from the chromatograms stored in the file."""
    owned=None
    if isinstance(source,str):
        from jilfema.ms import io as msio
        if msio.vendor_kind(source) or source.lower().endswith('.gz'):
            owned=msio.read_any(source,lazy=True);source=owned
    try:return _extract_source(source,method,extra)
    finally:
        if owned is not None and callable(getattr(owned,'close',None)):owned.close()


def _extract_source(source,method,extra=.5):
    from jilfema.ms import io as msio
    mrm = _transitions(source, method, extra)
    wins = _windows(method, extra)
    if not wins:
        return mrm
    selectors = list(dict.fromkeys(w[6] for w in wins))
    groups = {sel: [k for k, w in enumerate(wins) if w[6] == sel] for sel in selectors}
    lows = np.array([w[2] - w[3] for w in wins])
    highs = np.array([w[2] + w[3] for w in wins])
    # data per (selector, actual function): selectors without a function use the main survey function of the file
    # (several MS1 functions, e.g. MSᴱ low/high energy, are not mixed), chosen after reading
    data = {}
    counts = {}
    levels = tuple(sorted({sel[0] for sel in selectors}))
    for sp in _scans(source, levels):
        hit = [sel for sel in selectors if _matches(sel, sp.ms_level, sp.function, sp)]
        if not hit:
            continue
        pol=_polarity(getattr(sp,"polarity",""))
        for selector in hit:
            count_key=(selector,pol,sp.function)
            counts[count_key]=counts.get(count_key,0)+1
        mz, it = sp.mz, sp.intensity
        if len(mz) and np.any(np.diff(mz) < 0):
            o = np.argsort(mz)
            mz, it = mz[o], it[o]
        cs = np.concatenate([[0.0], np.cumsum(it, dtype=float)])
        cm = np.concatenate([[0.0], np.cumsum(np.asarray(mz, float) * it, dtype=float)])
        for sel in hit:
            idx = groups[sel]
            if len(mz):
                lo_i, hi_i = msio.mass_bounds(mz, lows[idx], highs[idx])
                v = cs[hi_i] - cs[lo_i]
                weighted = cm[hi_i] - cm[lo_i]
                # Avoid cancellation when a weak target follows a very intense unrelated ion.
                unstable = v <= 32 * np.finfo(float).eps * np.maximum(np.abs(cs[hi_i]), np.abs(cs[lo_i]))
                for j in np.flatnonzero(unstable):
                    a, b = lo_i[j], hi_i[j]
                    v[j] = np.sum(it[a:b], dtype=float)
                    weighted[j] = np.sum(np.asarray(mz[a:b], float) * it[a:b], dtype=float)
                with np.errstate(invalid="ignore", divide="ignore"):
                    wm = np.where(v > 0, weighted / v, np.nan)  # intensity-weighted m/z in window
            else:
                v, wm = np.zeros(len(idx)), np.full(len(idx), np.nan)
            key = (sel, sp.function if sel[1] is None and sel[2] is None else None, "*" if sel[3]=="any" else pol)
            d = data.setdefault(key, ([], [], []))
            d[0].append(sp.rt)
            d[1].append(np.asarray(v, np.float64))
            d[2].append(np.asarray(wm, np.float64))
    out = {}
    for sel, idx in groups.items():
        pol_counts={}
        for (selector,pol,fn),n in counts.items():
            if selector==sel:pol_counts[pol]=pol_counts.get(pol,0)+n
        channel=_channel(pol_counts,sel[3])
        if sel[1] is None and sel[2] is None:
            fns={}
            for (selector,pol,fn),n in counts.items():
                if selector==sel and (channel=='*' or pol==channel):fns[fn]=fns.get(fn,0)+n
            main = msio.survey_function(fns)
            rows=data.get((sel,main,channel),([],[],[]))
        else:
            rows=data.get((sel,None,channel),([],[],[]))
        rts = np.asarray(rows[0], float)
        M = np.vstack(rows[1]) if rows[1] else np.zeros((0, len(idx)), np.float32)
        W = np.vstack(rows[2]) if rows[2] else np.zeros((0, len(idx)))
        o = np.argsort(rts, kind="stable")
        rts, M, W = rts[o], M[o], W[o]
        for j, k in enumerate(idx):
            cmp_, kind, _mz, _h, lo, hi, _s = wins[k]
            keep = (rts >= lo) & (rts <= hi)
            out[(cmp_, kind)] = (rts[keep], M[keep, j].astype(float))
            if kind == "quant":  # measured m/z of every scan, for the mass accuracy of the peak
                out[(cmp_, "mz")] = (rts[keep], W[keep, j])
    out.update(mrm)
    return out


def _extract_path(args):
    path, method, extra = args
    try:
        return extract(path, method, extra), None
    except Exception as e:  # noqa: BLE001
        return None, str(e)


def can_use_processes():
    """Whether this runtime may start Python worker processes.

    The normal launcher also serves Streamlit from a daemon process, even when
    Python is not frozen. Python forbids that process from starting children.
    Both target extraction and feature detection use this capability check.
    """
    import sys
    from jilfema.platform import IS_BROWSER

    if getattr(sys, "frozen", False) or IS_BROWSER or sys.platform == "emscripten":
        return False
    import multiprocessing as mp

    return not mp.current_process().daemon


def default_workers():
    return max(1, min(8, (os.cpu_count() or 2) - 1)) if can_use_processes() else 1


def extract_many(sources, method, workers=1, progress=None, extra=0.5):
    """extract() for many files: {file name: xics}. Sources are paths or {name: Run}. Errors are kept per file.
    Files on disk are read by `workers` separate processes (file parsing is CPU-bound); in-memory runs and the
    browser/desktop builds are processed one by one."""
    items = list(sources.items()) if isinstance(sources, dict) else [(os.path.basename(p), p) for p in sources]
    names=[str(name).casefold() for name,_ in items]
    if len(names)!=len(set(names)):
        raise ValueError('Duplicate injection filenames would overwrite batch traces. Rename the files or process the folders separately.')
    out, errors = {}, {}
    done = [0]

    def one(item):
        name, src = item
        try:
            return name, extract(src, method, extra), None
        except Exception as e:  # noqa: BLE001 - a damaged file must not stop the batch
            return name, None, str(e)

    def collect(res):
        name, x, err = res
        if err:
            errors[name] = err
        else:
            out[name] = x
        done[0] += 1
        if progress:
            progress(done[0] / len(items), name)

    on_disk = all(isinstance(src, str) for _, src in items)
    if workers > 1 and len(items) > 1 and on_disk and can_use_processes():
        import multiprocessing as mp
        from concurrent.futures import ProcessPoolExecutor
        ctx = mp.get_context("spawn" if os.name == "nt" else "fork" if hasattr(os, "fork") else "spawn")
        with ProcessPoolExecutor(max_workers=workers, mp_context=ctx) as ex:
            for (name, _), (x, err) in zip(items, ex.map(_extract_path, [(src, method, extra) for _, src in items],
                                                         chunksize=1)):
                collect((name, x, err))
    elif workers > 1 and len(items) > 1:
        with ThreadPoolExecutor(max_workers=workers) as ex:
            for res in ex.map(one, items):
                collect(res)
    else:
        for it in items:
            collect(one(it))
    return out, errors


# ------------------------------------------------------------------------------------------------ peaks
def _smooth(y, w=5):
    if len(y) < w or w < 2:
        return y.astype(float)
    k = np.ones(w) / w
    return np.convolve(np.pad(y.astype(float), w // 2, mode="edge"), k, mode="valid")[:len(y)]


def _bounds(ys, apex, h, rise=0.08, floor=0.005):
    """Walk down from the apex on both sides until the trace is near the baseline (< floor·h) or rises again by more
    than rise·h above the lowest point reached (a valley before another peak); noise wiggles are ignored."""
    def walk(step):
        i = best = apex
        low = ys[apex]
        while 0 <= i + step < len(ys):
            i += step
            if ys[i] < low:
                low, best = ys[i], i
            nxt = ys[i + step] if 0 <= i + step < len(ys) else ys[i]
            if low <= floor * h or (ys[i] > low + rise * h and nxt > low + rise * h):  # a real rise, not one point
                break
        return best
    return walk(-1), walk(1)


BASELINES = ["Linear between the boundaries", "Horizontal at the lower boundary", "None (drop lines to zero)"]
PEAK_MODELS = ["Sum of the points (trapezoid)", "Gaussian fit", "Tailing peak fit (EMG)"]
PEAK_PICKS = ["Largest in the window", "Closest to the expected RT"]


def gaussian(t, h, mu, sigma):
    return h * np.exp(-0.5 * ((t - mu) / sigma) ** 2)


def emg(t, area, mu, sigma, tau):
    """Exponentially modified Gaussian (tailing peak) with total area `area` (per minute)."""
    from scipy.special import log_ndtr  # log-space form: no overflow far from the peak
    u = (np.asarray(t, float) - mu)
    return np.exp(np.log(area / tau) + sigma ** 2 / (2 * tau ** 2) - u / tau + log_ndtr(u / sigma - sigma / tau))


def _fit_model(t, net, model):
    """Fit a peak shape to the baseline-corrected points; returns (area in intensity × s, fitted curve, R²)."""
    from scipy.optimize import curve_fit
    if len(t) < 5 or net.max() <= 0:
        return None
    h0, mu0 = float(net.max()), float(t[int(np.argmax(net))])
    w = float(np.sum(net) * np.mean(np.diff(t)) / (h0 * np.sqrt(2 * np.pi))) or (t[-1] - t[0]) / 6
    try:
        if model.startswith("Gaussian"):
            p, _ = curve_fit(gaussian, t, net, p0=[h0, mu0, w], bounds=([0, t[0], 1e-4], [h0 * 3, t[-1], t[-1] - t[0]]),
                             maxfev=4000)
            fit = gaussian(t, *p)
            area = p[0] * p[2] * np.sqrt(2 * np.pi) * 60
        else:
            a0 = h0 * w * np.sqrt(2 * np.pi)
            p, _ = curve_fit(emg, t, net, p0=[a0, mu0, w * 0.8, w * 0.5],
                             bounds=([0, t[0] - (t[-1] - t[0]), 1e-4, 1e-4], [a0 * 5, t[-1], t[-1] - t[0],
                                                                               3 * (t[-1] - t[0])]), maxfev=6000)
            fit = emg(t, *p)
            area = p[0] * 60
    except (RuntimeError, ValueError):
        return None
    ss = np.sum((net - net.mean()) ** 2)
    r2 = 1 - np.sum((net - fit) ** 2) / ss if ss > 0 else np.nan
    return float(area), fit, float(r2)


def _local_maxima(ys, cand, frac=0.1):
    top = ys[cand].max()
    out = []
    for i in cand:
        if 0 < i < len(ys) - 1 and ys[i] >= ys[i - 1] and ys[i] > ys[i + 1] and ys[i] >= frac * top:
            out.append(i)
    return out or [int(cand[np.argmax(ys[cand])])]



def integration_profile(times, intensities, baseline=BASELINES[0], model=PEAK_MODELS[0]):
    """The actual baseline, clipped signal and accepted area model for one bounded segment."""
    t, y = np.asarray(times, float), np.asarray(intensities, float)
    if baseline == BASELINES[1]:
        base = np.full(len(t), min(y[0], y[-1]))
    elif baseline == BASELINES[2]:
        base = np.zeros(len(t))
    else:
        base = np.interp(t, [t[0], t[-1]], [y[0], y[-1]])
    net = np.clip(y - base, 0, None)
    area = float(np.sum((net[1:] + net[:-1]) / 2 * np.diff(t)) * 60.0)
    used, status, r2, fitted = PEAK_MODELS[0], "Numerical integration", np.nan, None
    if model != PEAK_MODELS[0]:
        fit = _fit_model(t, net, model)
        if fit is not None:
            r2 = fit[2]
        if fit is not None and np.isfinite(r2) and r2 > 0.8:
            area, fitted, r2 = fit
            used, status = model, "Accepted fit; area includes full model tails"
        else:
            status = "Numerical fallback: fit failed or R² ≤ 0.8"
    return {"baseline": base, "net": net, "fitted": fitted, "area": area,
            "used": used, "status": status, "r2": r2}


def integrate(rt, y, rt_expected=np.nan, window=0.3, start=None, end=None, smooth=5,
              baseline=BASELINES[0], model=PEAK_MODELS[0], pick=PEAK_PICKS[0]):
    """Peak in a trace: apex inside rt_expected ± window (the largest, or the one closest to the expected RT),
    boundaries at the valleys or near the baseline (or given), a baseline (linear, horizontal or none), and the
    area as the sum of the points or from a fitted Gaussian / tailing (EMG) shape. Returns a dict with Found, RT,
    Area (intensity × s), Height, S/N, Start, End, Points, Peaks in window and Fit R²."""
    nan = {"Found": False, "RT": np.nan, "Area": 0.0, "Height": 0.0, "S/N": 0.0, "Start": np.nan, "End": np.nan,
           "Points": 0, "Peaks in window": 0, "Fit R²": np.nan}
    rt, y = np.asarray(rt, float), np.asarray(y, float)
    if rt.ndim != 1 or y.ndim != 1 or len(rt) != len(y):
        raise ValueError("Chromatogram times and intensities must be matching one-dimensional arrays.")
    valid = np.isfinite(rt) & np.isfinite(y)
    rt, y = rt[valid], y[valid]
    order = np.argsort(rt, kind="stable")
    rt, y = rt[order], y[order]
    if len(rt) < 3 or not np.any(y > 0):
        return nan
    ys = _smooth(y, smooth)
    n_peaks = 1
    if start is not None and end is not None and end > start:
        i0, i1 = int(np.searchsorted(rt, start)), int(np.searchsorted(rt, end, "right") - 1)
        i0, i1 = max(0, i0), min(len(rt) - 1, i1)
        if i1 - i0 < 1:
            return nan
        apex = i0 + int(np.argmax(ys[i0:i1 + 1]))
    else:
        inside = np.ones(len(rt), bool) if not np.isfinite(rt_expected) else np.abs(rt - rt_expected) <= window
        if inside.sum() < 2:
            return nan
        cand = np.nonzero(inside)[0]
        maxima = _local_maxima(ys, cand)
        n_peaks = len(maxima)
        if pick == PEAK_PICKS[1] and np.isfinite(rt_expected):
            apex = int(min(maxima, key=lambda i: abs(rt[i] - rt_expected)))
        else:
            apex = int(max(maxima,key=lambda i:ys[i]))
        if np.isfinite(rt_expected) and not (0<apex<len(ys)-1 and ys[apex]>=ys[apex-1] and ys[apex]>ys[apex+1]):return nan
        h = ys[apex]
        if h <= 0:
            return nan
        i0, i1 = _bounds(ys, apex, h)
    seg_t, seg_y = rt[i0:i1 + 1], y[i0:i1 + 1].astype(float)
    profile = integration_profile(seg_t, seg_y, baseline, model)
    base, net = profile["baseline"], profile["net"]
    area, r2 = profile["area"], profile["r2"]
    height = float(net.max()) if len(net) else 0.0
    from jilfema.ms import chromqc
    sbase = np.interp(seg_t, [seg_t[0], seg_t[-1]], [ys[i0], ys[i1]]) if baseline == BASELINES[0] else base
    shp = chromqc.shape(seg_t, np.clip(ys[i0:i1 + 1] - sbase, 0, None), apex - i0)
    shp["Resolution"] = chromqc.resolution(rt, ys, apex, maxima) if start is None and n_peaks > 1 else np.nan
    outside = np.r_[y[:i0], y[i1 + 1:]].astype(float)
    if len(outside) >= 5:
        noise = 1.4826 * np.median(np.abs(outside - np.median(outside)))
        noise = noise if noise > 0 else np.std(outside)
    else:
        noise = np.nan
    # No arbitrary intensity-unit floor: S/N is unavailable without a measurable noise estimate.
    if not np.isfinite(noise) or noise <= 0:
        noise = np.nan
    return {"Found": area > 0 and height > 0, "RT": float(rt[apex]), "Area": area, "Height": height,
            "S/N": float(height / noise) if noise > 0 else np.nan, "Start": float(rt[i0]), "End": float(rt[i1]),
            "Points": int(i1 - i0 + 1), "Peaks in window": n_peaks, "Fit R²": r2, "Integration baseline": baseline, "Integration requested": model,
            "Integration used": profile["used"], "Integration status": profile["status"], **shp}


def peaks(xics, method, samples=None, overrides=None, smooth=5, min_sn=3.0, baseline=BASELINES[0],
          model=PEAK_MODELS[0], pick=PEAK_PICKS[0]):
    """Peak table for every file × compound (and the qualifier area). overrides: {(file, compound): (start, end)}."""
    opts = dict(baseline=baseline, model=model, pick=pick)
    overrides = overrides or {}
    files = list(samples["File"]) if samples is not None else list(xics)
    rows = []
    for f in files:
        x = xics.get(f)
        if x is None:
            continue
        for _, r in method.iterrows():
            c = r["Compound"]
            rt, y = x.get((c, "quant"), (np.array([]), np.array([])))
            se = overrides.get((f, c))
            p = integrate(rt, y, r["RT (min)"], r["RT window (min)"], *(se or (None, None)), smooth=smooth, **opts)
            fallback_used=False
            if se is None and r.get('Full-run RT fallback',False) and np.isfinite(r['RT (min)']) and (
                    not p['Found'] or (np.isfinite(p['S/N']) and p['S/N'] < min_sn)):
                alternative=integrate(rt,y,np.nan,r['RT window (min)'],smooth=smooth,**opts)
                if alternative['Found'] and (not np.isfinite(alternative['S/N']) or alternative['S/N']>=min_sn):
                    p=alternative;fallback_used=True
            outside=bool(p['Found'] and np.isfinite(r['RT (min)']) and abs(p['RT']-r['RT (min)'])>r['RT window (min)'])
            finite = np.isfinite(rt) & np.isfinite(y)
            inside = finite & (np.ones(len(rt), bool) if not np.isfinite(r["RT (min)"]) else
                               np.abs(rt - r["RT (min)"]) <= r["RT window (min)"])
            if len(rt) == 0:
                status = "No extracted trace: check source, mass, MS level, polarity and function"
            elif finite.sum() < 3:
                status = "Fewer than 3 finite trace points"
            elif not np.any(y[finite] > 0):
                status = "No positive XIC signal: check mass tolerance and scan selection"
            elif se is None and inside.sum() < 2:
                status = "Too few scans in RT window"
            elif not p["Found"]:
                status = "No positive integrated peak: review RT window and baseline"
            elif np.isfinite(p["S/N"]) and p["S/N"] < min_sn:
                status = "Below minimum S/N"
            elif not np.isfinite(p["S/N"]):
                status = "Peak detected; S/N unavailable — review required"
            else:
                status = "Manually integrated" if se else "Peak detected"
            if fallback_used:status='Full-run m/z fallback candidate; review expected RT and identity'
            row = {"File": f, "Compound": c, **p, "Manual": se is not None,
                   "RT fallback used":fallback_used,"RT outside expected":outside,
                   "Detection status": status, "Trace points": int(finite.sum()),
                   "Points in RT window": int(inside.sum()),
                   "Maximum XIC intensity": float(np.max(y[finite])) if finite.any() else np.nan}
            in_peak=finite & (rt>=p['Start']) & (rt<=p['End'])
            row['Signal scans']=int(len(np.unique(rt[in_peak & (y>0)])))
            if (c, "mz") in x:
                from jilfema.ms import massacc
                mrt, mzs = x[(c, "mz")]
                row.update(massacc.peak_mass(rt, y, mzs if len(mzs) == len(rt) else np.interp(rt, mrt, mzs),
                                             p["Start"], p["End"], float(r["m/z"]) if pd.notna(r["m/z"]) else np.nan))
            if (c, "qual") in x:
                qrt, qy = x[(c, "qual")]
                q = integrate(qrt, qy, p["RT"] if p["Found"] else r["RT (min)"], 0.05 if p["Found"] else
                              r["RT window (min)"], p["Start"] if p["Found"] else None, p["End"] if p["Found"] else None,
                              smooth=smooth, baseline=baseline)
                row["Qualifier area"] = q["Area"]
                row["Ion ratio"] = q["Area"] / p["Area"] if p["Area"] > 0 else np.nan
                for kk in qualifier_kinds(x, c)[1:]:  # further confirming ions, same boundaries
                    qr2, qy2 = x[(c, kk)]
                    q2 = integrate(qr2, qy2, p["RT"] if p["Found"] else r["RT (min)"], 0.05,
                                   p["Start"] if p["Found"] else None, p["End"] if p["Found"] else None,
                                   smooth=smooth, baseline=baseline)
                    row[f"Ion ratio {kk[4:]}"] = q2["Area"] / p["Area"] if p["Area"] > 0 else np.nan
                if p["Found"]:
                    from jilfema.ms import chromqc
                    row["Purity (qualifier r)"] = chromqc.purity_r(rt, y, qrt, qy, p["Start"], p["End"])
            if p["Found"] and p["S/N"] < min_sn:
                row["Found"] = False
            rows.append(row)
    return pd.DataFrame(rows)


# ------------------------------------------------------------------------------------------------ calibration
def _weights(x, y, weight):
    if weight == "1/x":
        return 1 / np.where(x > 0, x, np.nan)
    if weight == "1/x²":
        return 1 / np.where(x > 0, x, np.nan) ** 2
    if weight == "1/y":
        return 1 / np.where(y > 0, y, np.nan)
    if weight == "1/y²":
        return 1 / np.where(y > 0, y, np.nan) ** 2
    return np.ones_like(x)


def fit_curve(x, y, model="Linear", weight="None", origin="Include intercept"):
    """Weighted least-squares calibration. Returns a dict with coefficients (a + b·x [+ c·x²]), R², Sy/x, LOD/LOQ
    (linear: 3.3 and 10 × Sy/x / slope) and the equation text. Returns None for insufficient usable standards
    or an ambiguous inverse over the calibration range."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    if x.ndim!=1 or y.ndim!=1 or x.shape!=y.shape:raise ValueError('Calibration concentrations and responses must be matching one-dimensional arrays.')
    if model not in MODELS or weight not in WEIGHTS or origin not in ORIGINS:raise ValueError('Choose a supported calibration model, weighting and origin.')
    real=x[np.isfinite(x)&np.isfinite(y)]
    if len(real) and (real<0).any():raise ValueError('Calibration concentrations cannot be negative.')
    finite_y=y[np.isfinite(x)&np.isfinite(y)]
    if len(np.unique(real))>1 and len(finite_y)>1 and np.ptp(finite_y)<=64*np.finfo(float).eps*max(np.max(np.abs(finite_y)),np.finfo(float).tiny):return None
    measured=np.ones(len(x),bool)
    if origin.startswith("Include origin"):  # (0, 0) as an extra standard (Xcalibur 'Include')
        x, y = np.r_[x, 0.0], np.r_[y, 0.0]
        measured=np.r_[measured,False]
    okx = np.isfinite(x) & np.isfinite(y)
    n_lev = len(np.unique(x[okx & (x > 0)]))
    if n_lev == 1:  # one calibration level: single-point calibration through the origin (response factor)
        out = _fit_avg_rf(x, y, min_levels=1)
        if out:
            out["Equation"] = out["Equation"].replace("mean RF", "single-point RF")
            out["Model"] = "Single point (through origin)"
        return out
    if model == "Average response factor":
        return _fit_avg_rf(x, y)
    if model == "Point to point":
        return _fit_p2p(x, y)
    if model == "Quadratic" and n_lev < 3:
        model = "Linear"  # a parabola needs three levels
    w = _weights(x, y, weight)
    if origin.startswith("Include origin"):
        w[-1]=float(np.max(w[np.isfinite(w)])) if np.isfinite(w).any() else 1.0
    ok = np.isfinite(x) & np.isfinite(y) & np.isfinite(w)
    real=x[ok & measured]
    if not len(real):return None
    x, y, w = x[ok], y[ok], w[ok]
    if len(y)>1 and np.ptp(y)<=64*np.finfo(float).eps*max(np.max(np.abs(y)),np.finfo(float).tiny):return None
    deg = 2 if model == "Quadratic" else 1
    through0 = origin.startswith("Force")
    need = deg + (0 if through0 else 1)  # unknowns: 2 points define a line, 1 a line through zero
    if len(np.unique(x)) < need or len(x) < need:
        return None
    scale=float(np.max(np.abs(x))) if len(x) else 1.
    if scale<=0:return None
    cols = [(x/scale) ** k for k in range(0 if not through0 else 1, deg + 1)]
    X = np.column_stack(cols)
    sw = np.sqrt(w)
    beta, _,rank,_ = np.linalg.lstsq(X * sw[:, None], y * sw, rcond=None)
    if rank<X.shape[1]:return None
    a = 0.0 if through0 else float(beta[0])
    rest = beta[1:] if not through0 else beta
    b = float(rest[0])/scale
    c = float(rest[1])/scale**2 if deg == 2 else 0.0
    pred = X@beta
    res = y - pred
    ybar = np.sum(w * y) / np.sum(w)
    sst = np.sum(w * (y - ybar) ** 2) if not through0 else np.sum(w * y ** 2)
    r2 = float(1 - np.sum(w * res ** 2) / sst) if sst > 0 else np.nan
    dof = len(x) - X.shape[1]
    syx = float(np.sqrt(np.sum(res ** 2) / dof)) if dof > 0 else np.nan
    coef = {"a": a, "b": b, "c": c}
    eq = "y = " + (f"{c:.4g}·x² + " if deg == 2 else "") + f"{b:.4g}·x" + ("" if through0 else
                                                                          f" {'+' if a >= 0 else '−'} {abs(a):.4g}")
    if deg == 2:
        edge_slopes = b + 2*c*np.array([x.min(), x.max()])
        if edge_slopes.min() < 0 < edge_slopes.max():
            return None  # Two concentrations can explain one response inside this calibration range.
    out = {**coef, "R²": r2, "Sy/x": syx, "n": int(len(x)), "Equation": eq, "Model": model, "Weighting": weight,
           "Origin": origin, "Min std": float(real.min()), "Max std": float(real.max()), "Fit points":int(len(x)), "n measured":int(len(real))}
    from jilfema.calibration_stats import diagnostics
    # Include-origin has an artificial point: use the lowest measured level for its variance.
    shared = diagnostics(x, y, pred, w, X.shape[1], b + 2*c*real.min(), through0)
    if x.min() != real.min():
        w_low = float(w[np.flatnonzero(x == real.min())[0]])
        sd_low = np.sqrt(np.sum(w * res**2) / dof / w_low) if dof > 0 else np.nan
        shared.update({"SD at lowest standard": sd_low,
                       "LOD": 3.3*sd_low/(b+2*c*real.min()) if b+2*c*real.min() > 0 else np.nan,
                       "LOQ": 10*sd_low/(b+2*c*real.min()) if b+2*c*real.min() > 0 else np.nan})
    out.update(shared)
    if dof > 0 and not origin.startswith("Include origin"):
        # Work in the scaled full-rank design, then transform covariance back.
        powers = list(range(1 if through0 else 0, deg + 1))
        transform = np.zeros((3, len(powers)))
        for j, power in enumerate(powers):
            transform[power, j] = 1 / scale**power
        variance = float(np.sum(w * res**2) / dof)
        weighted_inverse = np.linalg.pinv(X * sw[:, None])
        covariance = (weighted_inverse @ weighted_inverse.T) * variance
        out["Coefficient covariance"] = (transform @ covariance @ transform.T).tolist()
        out["Weighted residual variance"] = variance
        out["Residual df"] = int(dof)
    return out


def _fit_avg_rf(x, y, min_levels=2):
    """Average response factor (US EPA 8000D): RF = response / concentration of every standard, y = mean RF · x;
    acceptable when the RSD of the RFs is ≤ 20 %."""
    ok = np.isfinite(x) & np.isfinite(y) & (x > 0)
    x, y = x[ok], y[ok]
    if len(np.unique(x)) < min_levels or not len(x):
        return None
    rf = y / x
    b = float(rf.mean())
    if not np.isfinite(b) or b<=0:return None
    rsd = float(100 * rf.std(ddof=1) / b) if len(rf) > 1 and b else np.nan
    res = y - b * x
    sst = np.sum(y ** 2)
    syx = float(np.sqrt(np.sum(res ** 2) / (len(x)-1))) if len(x)>1 else np.nan
    sd_low = float(np.std(y[x == x.min()] - b * x.min(), ddof=1)) if (x == x.min()).sum() > 1 else syx
    return {"a": 0.0, "b": b, "c": 0.0, "R²": float(1 - np.sum(res ** 2) / sst) if sst > 0 else np.nan,
            "Sy/x": syx, "n": int(len(x)), "Equation": f"y = {b:.4g}·x (mean RF; RSD {rsd:.1f} %)",
            "Model": "Average response factor", "Weighting": "None", "Origin": "Force through zero",
            "Min std": float(x.min()), "Max std": float(x.max()), "RF RSD %": rsd, "SD at lowest standard": sd_low,
            "LOD": 3.3 * sd_low / b if b > 0 else np.nan, "LOQ": 10 * sd_low / b if b > 0 else np.nan}


def _fit_p2p(x, y):
    """Point to point: straight lines between the mean responses of consecutive levels (no regression)."""
    ok = np.isfinite(x) & np.isfinite(y)
    x, y = x[ok], y[ok]
    lv = np.unique(x)
    if len(lv) < 2:
        return None
    my = np.array([y[x == v].mean() for v in lv])
    delta = np.diff(my)
    if not (np.all(delta > 0) or np.all(delta < 0)):
        return None  # Do not alter measured standards to manufacture an invertible curve.
    b = float((my[-1] - my[0]) / (lv[-1] - lv[0]))
    return {"a": float(my[0] - b * lv[0]), "b": b, "c": 0.0, "R²": np.nan, "Sy/x": np.nan, "n": int(len(x)),
            "Equation": f"point to point ({len(lv)} levels)", "Model": "Point to point", "Weighting": "None",
            "Origin": "", "Min std": float(lv.min()), "Max std": float(lv.max()), "pts": (lv.tolist(), my.tolist()),
            "SD at lowest standard": np.nan, "LOD": np.nan, "LOQ": np.nan}


def curve_y(fit, xs):
    """Response of a fitted curve at concentrations xs (for drawing)."""
    xs = np.asarray(xs, float)
    if fit.get("pts"):
        lx, ly = fit["pts"]
        return np.interp(xs, lx, ly, left=np.nan, right=np.nan)
    return fit["a"] + fit["b"] * xs + fit["c"] * xs ** 2


def inverse(fit, y):
    """Concentration from a response with a fitted curve (quadratic: the monotonic branch of the calibration range; point to
    point: interpolation between the levels, extrapolated from the end segments)."""
    y = np.asarray(y, float)
    if fit.get("pts"):
        lx, ly = (np.asarray(v, float) for v in fit["pts"])
        if np.all(np.diff(ly) < 0):
            ly, lx = ly[::-1], lx[::-1]
        if not np.all(np.diff(ly) > 0):
            return np.full_like(y, np.nan)
        out = np.interp(y, ly, lx)
        lo, hi = y < ly[0], y > ly[-1]
        s0 = (lx[1] - lx[0]) / (ly[1] - ly[0])
        s1 = (lx[-1] - lx[-2]) / (ly[-1] - ly[-2])
        out = np.where(lo, lx[0] + (y - ly[0]) * s0, out)
        return np.where(hi, lx[-1] + (y - ly[-1]) * s1, out)
    a, b, c = fit["a"], fit["b"], fit["c"]
    if c == 0:
        return (y - a) / b if b != 0 else np.full_like(y, np.nan)
    # Stable quadratic roots avoid cancellation when curvature is very small.
    disc = b*b - 4*c*(a-y)
    roundoff=8*np.finfo(float).eps*(b*b+np.abs(4*c*(a-y)))
    disc=np.where((disc<0)&(disc>=-roundoff),0.,disc)
    mid = (fit.get("Min std", 0.) + fit.get("Max std", 0.))/2
    branch = b + 2*c*mid
    if branch == 0:
        return np.full_like(y, np.nan)
    lo, hi = fit.get("Min std"), fit.get("Max std")
    if lo is not None and hi is not None and min(b+2*c*lo,b+2*c*hi) < 0 < max(b+2*c*lo,b+2*c*hi):
        return np.full_like(y,np.nan)
    with np.errstate(invalid="ignore", divide="ignore"):
        q = -.5*(b + np.copysign(np.sqrt(disc),b))
        r1 = q/c
        r2 = np.divide(a-y,q,out=np.zeros_like(y),where=q!=0)
        result = np.where((b+2*c*r1)*branch >= 0,r1,r2)
    return np.where(disc >= 0,result,np.nan)


def standard_levels(samples, method, levels=None):
    """Map explicit level IDs without silently treating an unmapped ID as a concentration."""
    def key(value):
        token=str(value).strip().replace(',','.')
        try:
            number=float(token)
            return format(number,'.15g') if np.isfinite(number) else token
        except ValueError:return token
    table=None
    if levels is not None:
        table=levels.copy();table.index=table.index.map(lambda v:str(v).strip());table.columns=table.columns.map(key)
        if table.index.duplicated().any() or table.columns.duplicated().any():raise ValueError('Level table needs unique compounds and unambiguous level names.')
    rows=[]
    for _,sample in samples.iterrows():
        if sample['Type'] not in ('Standard','QC'):continue
        label=key(sample.get('Level',''))
        for compound in method['Compound']:
            value=np.nan
            if table is not None:
                if label in table.columns and compound in table.index:
                    value=method_numbers(pd.Series([table.at[compound,label]]),'Level table concentration').iloc[0]
            elif label:
                value=pd.to_numeric(pd.Series([label]),errors='coerce').iloc[0]
            if pd.notna(value) and (not np.isfinite(value) or value<0):raise ValueError('Nominal concentrations must be finite and nonnegative.')
            rows.append({'File':sample['File'],'Compound':compound,'Nominal':value})
    return pd.DataFrame(rows,columns=['File','Compound','Nominal'])


def resolve_is(d, method, samples=None, overrides=None):
    """Internal standard used for every row (file × compound): the override table {(file, compound): IS} first,
    then the sample list's 'Internal standard' column (for every analyte of that injection), then the compound
    list. NO_IS or '' means no correction."""
    overrides = overrides or {}
    default = method.set_index("Compound")["Internal standard"].to_dict()
    is_names = set(method.loc[method["Is internal standard"], "Compound"])
    per_sample = {}
    if samples is not None and "Internal standard" in samples:
        per_sample = {f: str(v).strip() for f, v in zip(samples["File"], samples["Internal standard"])
                      if pd.notna(v) and str(v).strip() not in ("", "nan")}
    out = []
    for f, c in zip(d["File"], d["Compound"]):
        if c in is_names:
            out.append("")
            continue
        k = overrides.get((f, c))
        if k is None:
            k = per_sample.get(f, default.get(c, ""))
        out.append("" if k in (NO_IS, None) else str(k))
    return out


def _blank_values(rows, is_ref, is_min):
    """Eligible blank amounts; an unread/missing trace is not a measured non-detection."""
    values = pd.to_numeric(rows["Calculated"], errors="coerce").clip(lower=0)
    found = rows["Found"].fillna(False).astype(bool)
    # Retain the documented zero assumption only for an acquired, usable trace.
    trace = pd.to_numeric(rows.get("Trace points", pd.Series(np.nan, index=rows.index)), errors="coerce").ge(3)
    if "Points in RT window" in rows:
        trace &= pd.to_numeric(rows["Points in RT window"], errors="coerce").ge(2)
    reference = pd.to_numeric(rows["IS used"].map(is_ref), errors="coerce").astype(float)
    normalised = rows["IS used"].eq("") | (
        np.isfinite(rows["IS response"]) & rows["IS response"].gt(0)
        & np.isfinite(reference) & reference.gt(0) & rows["IS response"].ge(is_min / 100 * reference))
    if "RT outside expected" in rows:
        normalised &= ~rows["RT outside expected"].fillna(False).astype(bool)
    supported = pd.Series(True, index=rows.index)
    if "Signal scans" in rows:
        supported = pd.to_numeric(rows["Signal scans"], errors="coerce").ge(3)
    values = values.where(found & normalised & supported & (trace if "Trace points" in rows else True))
    values.loc[~found & trace & normalised] = 0.0
    return values


def quantify(pk, samples, method, levels=None, model="Linear", weight="1/x", origin="Include intercept",
             response="Area", excluded=None, per_compound=None, rt_tol=0.1, ion_ratio_tol=30.0, is_min=50.0,
             is_overrides=None, blank=None, rt_accepted=None):
    """Calibration of every compound and the concentration of every injection.
    blank: blank subtraction — {"on": bool, "compounds": set or None (= all), "skip_files": set of injections not
    corrected, "types": ("Sample",) or ("Sample", "QC")}; the mean calculated amount of the blank injections (usable acquired non-detections = 0) is subtracted before the dilution factor.
    Unusable/missing blanks withhold corrected concentrations; 'Before blank' retains the original result.
    excluded: set of (file, compound) standards left out; per_compound: {compound: (model, weight, origin)};
    is_overrides: {(file, compound): internal standard or NO_IS}. When injections of a compound use different
    internal standards, a calibration is made for each (the standards ratioed to that internal standard).
    Returns (calibration table, results table, fits {compound: fit with its main internal standard})."""
    if samples['File'].duplicated().any() or pk.duplicated(['File','Compound']).any():raise ValueError('Duplicate injection or file/compound results would duplicate quantification; use unique rows.')
    if not samples['Type'].isin(TYPES).all():raise ValueError('Sample types must be Standard, QC, Blank, Sample or Skip.')
    if set(pk['File'])-set(samples['File']):raise ValueError('Peak results include files absent from the sample list.')
    samples=samples.copy()
    if 'Dilution factor' not in samples:samples['Dilution factor']=1.
    samples['Dilution factor']=method_numbers(samples['Dilution factor'],'Dilution factor').fillna(1.)
    if (samples['Dilution factor']<=0).any():raise ValueError('Dilution factors must be positive.')
    excluded = excluded or set()
    per_compound = per_compound or {}
    cols = [c for c in ["File", "Sample name", "Type", "Level", "Dilution factor"] if c in samples]
    d = pk.merge(samples[cols], on="File", how="left")
    d = d[d["Type"] != "Skip"].copy()
    d["Raw response"] = np.where(d["Found"], d[response], 0.0)
    known = set(method["Compound"])
    d["IS used"] = resolve_is(d, method, samples, is_overrides)
    bad = set(d["IS used"]) - known - {""}
    if bad:
        raise ValueError("Unknown internal standard(s): " + ", ".join(sorted(bad)))
    allowed=set(method.loc[method['Is internal standard'],'Compound'])
    if set(d['IS used'])-allowed-{''}:raise ValueError('Assigned reference compounds must be marked as internal standards.')
    # A full-run match is a candidate until reviewed. Do not let an unresolved
    # standard influence either the calibration or the denominator of another ion.
    rt_accepted = set(rt_accepted or ())
    outside = d.get("RT outside expected", pd.Series(False, index=d.index)).fillna(False).astype(bool)
    accepted = pd.Series([(f, c) in rt_accepted for f, c in zip(d["File"], d["Compound"])], index=d.index)
    d["RT exception accepted"] = outside & accepted & d["Type"].eq("Standard")
    withheld = outside & ~d["RT exception accepted"] & d["Type"].eq("Standard")
    eligible = d["Found"] & d["Type"].eq("Standard") & ~withheld
    eligible &= np.array([(f, c) not in excluded for f, c in zip(d["File"], d["Compound"])], dtype=bool)
    d["Standard eligible"] = eligible
    is_resp = d.loc[~d["Type"].eq("Standard") | eligible].set_index(["File", "Compound"])["Raw response"].to_dict()
    d["IS response"] = [is_resp.get((f, k), np.nan) if k else np.nan for f, k in zip(d["File"], d["IS used"])]
    d["Response"] = np.where(d["IS used"].ne(""), d["Raw response"] / d["IS response"].replace(0, np.nan),
                             d["Raw response"])
    nom = standard_levels(samples, method, levels)
    d = d.merge(nom, on=["File", "Compound"], how="left")
    cal_rows, fits = [], {}
    is_names = set(method.loc[method["Is internal standard"], "Compound"])
    ref_rt = method.set_index("Compound")["RT (min)"].to_dict()
    default_is = method.set_index("Compound")["Internal standard"].to_dict()
    for c, g in d.groupby("Compound", sort=False):
        mdl, wt, org = per_compound.get(c, (model, weight, origin))
        if c in is_names:
            references = g[g["Standard eligible"] & g["Raw response"].gt(0)]
            for col in ['Ion ratio'] + [f'Ion ratio {k}' for k in range(2, MAX_QUALIFIERS + 1)]:
                if col in references and references[col].notna().any():
                    d.loc[g.index, col + ' ref'] = references[col].median()
            cal_rows.append({"Compound": c, "Role": "Internal standard",
                             "n": len(references)})
            continue
        std_all = g[g["Standard eligible"] & g["Nominal"].notna()]
        found_std = std_all[np.isfinite(std_all["Response"])]
        d.loc[g.index, "Standard eligible"] = g.index.isin(found_std.index)
        rt_ref = float(found_std["RT"].median()) if len(found_std) else ref_rt.get(c, np.nan)
        ratio_ref = float(found_std["Ion ratio"].median()) if "Ion ratio" in g and found_std["Ion ratio"].notna().any() \
            else np.nan
        used = list(dict.fromkeys(g["IS used"]))
        main = default_is.get(c, "") if default_is.get(c, "") in used else (used[0] if used else "")
        for k in sorted(used, key=lambda v: v != main):
            # standards ratioed to IS k (whatever IS the standards themselves were set to use)
            # Empty Arrow/string File mappings retain their string dtype in pandas 3.
            denominator = (pd.to_numeric(std_all["File"].map(lambda f: is_resp.get((f, k), np.nan)),
                                         errors="coerce").astype(float).replace(0, np.nan) if k else 1.0)
            resp = std_all["Raw response"] / denominator
            fit = fit_curve(std_all["Nominal"], resp, mdl, wt, org)
            if k == main:
                fits[c] = fit
            fits[(c, k)] = fit
            role = "Analyte" if k == main else "Analyte (other internal standard)"
            if fit is None:
                cal_rows.append({"Compound": c, "Role": role, "n": len(std_all), "Internal standard": k,
                                 "Note": "No invertible curve: check usable standards, response monotonicity and model requirements."})
                continue
            cal_rows.append({"Compound": c, "Role": role, "n": fit.get('n measured',fit['n']), "Fit points":fit['n'], "Equation": fit["Equation"],
                             "R²": fit["R²"], "Slope": fit["b"], "Intercept": fit["a"], "Quadratic term": fit["c"],
                             "Sy/x": fit["Sy/x"], "LOD": fit["LOD"], "LOQ": fit["LOQ"],
                             "Range": f"{fit['Min std']:g}–{fit['Max std']:g}", "Model": fit['Model'], "Weighting": fit['Weighting'],
                             "Origin": fit['Origin'], "Requested model":mdl, "Mean RT": rt_ref, "Ion ratio (standards)": ratio_ref,
                             "Internal standard": k or NO_IS})
            rows = g[g["IS used"] == k]
            conc = inverse(fit, rows["Response"].to_numpy())
            d.loc[rows.index, "Calculated"] = np.where(rows["Found"], conc, np.nan)
            d.loc[rows.index, "LOD"] = fit["LOD"]
            d.loc[rows.index, "LOQ"] = fit["LOQ"]
            d.loc[rows.index, "Max std"] = fit["Max std"]
            d.loc[rows.index, "Min std"] = fit["Min std"]
        d.loc[g.index, "Mean RT"] = rt_ref
        d.loc[g.index, "Ion ratio ref"] = ratio_ref
        for k in range(2, MAX_QUALIFIERS + 1):
            col = f"Ion ratio {k}"
            if col in g and found_std[col].notna().any():
                d.loc[g.index, col + " ref"] = float(found_std[col].median())
    if "Calculated" not in d:
        d["Calculated"] = np.nan
    retained = d[d["Standard eligible"] & d["Raw response"].gt(0)]
    is_ref = retained.groupby("Compound")["Raw response"].mean().to_dict()
    d["Blank subtracted"] = np.nan
    d["Blank correction status"] = "Not requested"
    if blank and blank.get("on"):
        comps = blank.get("compounds")
        skip = set(blank.get("skip_files") or ())
        d["Before blank"] = d["Calculated"]
        expected_blanks = set(samples.loc[samples["Type"].eq("Blank"), "File"]) | set(blank.get("expected_blank_files") or ())
        for c in d["Compound"].unique():
            if c in is_names or (comps is not None and c not in comps):
                continue
            g = d["Compound"] == c
            blanks = d.loc[g & (d["Type"] == "Blank")]
            amounts = _blank_values(blanks, is_ref, is_min)
            missing_blanks = expected_blanks - set(blanks["File"])
            m = g & d["Type"].isin(blank.get("types", ("Sample",))) & ~d["File"].isin(skip)
            if missing_blanks or blanks.empty or not np.isfinite(amounts).all():
                reason = (f"{len(missing_blanks)} planned blank injection(s) missing" if missing_blanks else
                          "no blank injections" if blanks.empty else
                          f"{int((~np.isfinite(amounts)).sum())} of {len(blanks)} blanks unusable")
                d.loc[m, "Blank correction status"] = "Unavailable: " + reason
                d.loc[m, "Calculated"] = np.nan
                continue
            bmean = float(amounts.mean())
            d.loc[m, "Blank correction status"] = f"Applied: {len(blanks)} blank(s); acquired non-detections assumed zero"
            d.loc[m, "Blank subtracted"] = bmean
            d.loc[m, "Calculated"] = (d.loc[m, "Calculated"] - bmean).clip(lower=0)
    dil = pd.to_numeric(d["Dilution factor"], errors="coerce").fillna(1.0)
    d["Concentration"] = d["Calculated"] * dil
    d["Accuracy %"] = np.where(d["Nominal"].notna() & (d["Nominal"] > 0), 100 * d["Calculated"] / d["Nominal"],
                               np.nan)
    cal = pd.DataFrame(cal_rows)
    for col in ("LOD", "LOQ", "Min std", "Max std"):
        if col not in d:
            d[col] = np.nan
    flags = []
    tol_ppm = method.set_index("Compound")["Tolerance (ppm)"].to_dict()
    for _, r in d.iterrows():
        f = []
        c = r["Compound"]
        if c in is_names:
            if not r['Found']:f.append('internal standard not found')
            ref = is_ref.get(c, np.nan)
            if ref and np.isfinite(ref) and r["Raw response"] < is_min / 100 * ref:
                f.append(f"IS < {is_min:g} % of standards")
        elif not r["Found"]:
            f.append("not found")
        else:
            if not np.isfinite(r.get("S/N", np.nan)):
                f.append("S/N unavailable: review peak")
            if r['IS used'] and (not np.isfinite(r['IS response']) or r['IS response']<=0):f.append('internal standard missing or not detected')
            if r['IS used'] and np.isfinite(r['IS response']) and r['IS response'] > 0:
                reference = is_ref.get(r['IS used'], np.nan)
                if not np.isfinite(reference) or reference <= 0:
                    f.append("IS reference unavailable: review internal-standard QC")
                elif r['IS response'] < is_min / 100 * reference:
                    f.append(f"IS < {is_min:g} % of standards ({r['IS used']})")
            if not np.isfinite(r['Calculated']) and (
                    not str(r['Blank correction status']).startswith('Unavailable:')
                    or not np.isfinite(r.get('Before blank', np.nan))):
                f.append('no usable calibration / response')
            if np.isfinite(r['Calculated']) and r['Calculated']<0:f.append('negative concentration: review calibration')
            if np.isfinite(r.get('Min std',np.nan)) and np.isfinite(r['Calculated']) and r['Calculated']<r['Min std']:f.append('below calibration range')
            if np.isfinite(r["Calculated"]):
                if np.isfinite(r["LOD"]) and r["Calculated"] < r["LOD"]:
                    f.append("< LOD")
                elif np.isfinite(r["LOQ"]) and r["Calculated"] < r["LOQ"]:
                    f.append("< LOQ")
                if np.isfinite(r["Max std"]) and r["Calculated"] > r["Max std"] * 1.0001:
                    f.append("above range")
            if np.isfinite(r.get("Mean RT", np.nan)) and abs(r["RT"] - r["Mean RT"]) > rt_tol:
                f.append("RT shift")
            if r.get("Peaks in window", 1) > 1:
                f.append("several peaks")
            me = r.get("Mass error (ppm)", np.nan)
            if np.isfinite(me) and np.isfinite(tol_ppm.get(c, np.nan)) and abs(me) > 0.5 * tol_ppm[c]:
                f.append(f"mass error {me:+.1f} ppm")
            if np.isfinite(r.get("Ion ratio ref", np.nan)) and r["Ion ratio ref"] > 0 and np.isfinite(r.get("Ion ratio", np.nan)) and \
                    abs(r["Ion ratio"] / r["Ion ratio ref"] - 1) * 100 > ion_ratio_tol:
                f.append("ion ratio")
            for k in range(2, MAX_QUALIFIERS + 1):
                v, ref = r.get(f"Ion ratio {k}", np.nan), r.get(f"Ion ratio {k} ref", np.nan)
                if np.isfinite(v) and np.isfinite(ref) and ref > 0 and abs(v / ref - 1) * 100 > ion_ratio_tol:
                    f.append(f"ion ratio {k}")
            if r["Type"] in ("Standard", "QC") and np.isfinite(r["Accuracy %"]) and abs(r["Accuracy %"] - 100) > 20:
                f.append("accuracy > ±20 %")
        if str(r.get("Blank correction status", "")).startswith("Unavailable:"):
            f.append("blank correction unavailable: " + r["Blank correction status"].split(": ", 1)[1])
        if r['Found'] and r.get('Signal scans',3)<3:f.append('sparse peak: fewer than 3 signal-bearing scan times')
        if r.get("Trace points", 3) < 3 or r.get("Points in RT window", 2) < 2:
            f.append("unavailable trace")
        if c not in is_names and r['Type'] in ('Standard','QC') and not np.isfinite(r['Nominal']):f.append('nominal concentration missing or level not mapped')
        if r.get('RT outside expected',False):
            f.append("RT exception accepted" if r["RT exception accepted"] else
                     "outside expected RT: m/z candidate; review identity")
        if r.get('RT fallback used',False):f.append('full-run RT fallback')
        if np.isfinite(r.get("Blank subtracted", np.nan)) and r.get("Before blank", np.nan) <= r["Blank subtracted"] \
                and r["Blank subtracted"] > 0:
            f.append("≤ blank")
        flags.append(", ".join(f))
    d["Flags"] = flags
    d["Concentration units"] = d["Compound"].map({r["Compound"]: str(r.get("Concentration units", "") or "").strip() or "Unspecified" for _, r in method.iterrows()})
    # A ratio without a retained reference is not a confirming-ion pass.
    confirmations=[]
    configured=method.set_index('Compound')
    for _,r in d.iterrows():
        compound=configured.loc[r['Compound']]
        columns=(['Ion ratio'] if pd.notna(compound.get('Qualifier m/z')) or pd.notna(compound.get('Qualifier Q3 (MRM)')) else [])
        columns += [f'Ion ratio {kind[4:]}' for kind,_ in extra_qualifiers(compound)]
        if not r['Found'] or not columns:state=''
        elif any(not np.isfinite(r.get(col+' ref',np.nan)) or r.get(col+' ref',0)<=0 for col in columns):state='Reference missing'
        elif any(not np.isfinite(r.get(col,np.nan)) for col in columns):state='Qualifier missing'
        elif any(abs(r[col]/r[col+' ref']-1)*100>ion_ratio_tol for col in columns):state='✗'
        else:state='✓'
        if r.get('Signal scans',3)<3 and r['Found']:state='Peak review'
        if state in ('Reference missing','Qualifier missing'):
            detail='ion ratio '+state.lower()
            d.at[r.name,'Flags']=', '.join(filter(None,[str(d.at[r.name,'Flags']),detail]))
        confirmations.append(state)
    d['Confirm']=confirmations
    if 'RT outside expected' in d:
        d.loc[d['RT outside expected'].fillna(False),'Confirm']='RT review'
    keep = ["File", "Sample name", "Type", "Level", "Compound", "Found", "RT", "Area", "Height", "S/N",
            "Raw response", "IS used", "IS response", "Response", "Nominal", "Before blank", "Blank subtracted", "Blank correction status",
            "Calculated", "Dilution factor", "Concentration",
            "Accuracy %", "Ion ratio"] + [f"Ion ratio {k}" for k in range(2, MAX_QUALIFIERS + 1)] + [
            "Confirm", "Start", "End", "Points", "Peaks in window", "Fit R²", "Measured m/z", "Mass error (ppm)",
            "m/z spread (ppm)", "m/z trend (ppm)", "FWHM (min)", "Width 5% (min)", "Tailing (USP)", "Asymmetry (10%)",
            "Plates", "Resolution", "Purity (qualifier r)", "Manual", "Flags",
            "Detection status", "Trace points", "Points in RT window", "Maximum XIC intensity", "Signal scans", "RT fallback used", "RT outside expected",
            "Integration baseline", "Integration requested", "Integration used", "Integration status", "Concentration units"]
    keep += ["Standard eligible", "RT exception accepted"] + [col for col in d if col.startswith("Ion ratio") and col.endswith(" ref")]
    d["Result status"] = np.select(
        [d["Flags"].str.contains("unavailable trace"), ~d["Found"],
         d["Type"].eq("Standard") & ~d["Standard eligible"], d["Flags"].ne(""),
         d["Concentration"].notna()],
        ["Unavailable", "Not detected", "Excluded standard", "Review required", "Provisional"],
        "Detected only")
    keep.append("Result status")
    return cal, d[[k for k in keep if k in d]].reset_index(drop=True), fits


def compare_is(pk, samples, method, compound, candidates=None, **kw):
    """The concentrations of one compound in every injection with each candidate internal standard (and without
    one), side by side, with the calibration R² of each. Returns (table, summary)."""
    cands = list(candidates) if candidates is not None else \
        [NO_IS] + list(method.loc[method["Is internal standard"], "Compound"])
    files = list(samples.loc[samples["Type"] != "Skip", "File"])
    cols, summ = {}, []
    base = None
    for k in cands:
        ov = {(f, compound): k for f in files}
        cal, res, _ = quantify(pk, samples, method, is_overrides=ov, **kw)
        r = res[res["Compound"] == compound].set_index("Sample name")
        if base is None:
            base = r[["Type"]].copy()
        label = "no internal standard" if k == NO_IS else k
        cols[label] = r["Concentration"]
        row = cal[(cal["Compound"] == compound)]
        qc = r[r["Type"] == "QC"]["Accuracy %"]
        summ.append({"Internal standard": label, "R²": float(row["R²"].iloc[0]) if "R²" in row and len(row) else
                     np.nan, "QC accuracy mean %": float(qc.mean()) if len(qc) else np.nan,
                     "QC accuracy SD %": float(qc.std()) if len(qc) > 1 else np.nan,
                     "Standards RSD of response factor %": _rf_rsd(r)})
    out = pd.concat([base] + [v.rename(k) for k, v in cols.items()], axis=1)
    return out, pd.DataFrame(summ)


def _rf_rsd(r):
    s = r[(r["Type"] == "Standard") & r["Nominal"].notna() & (r["Nominal"] > 0) & r["Found"]]
    rf = s["Response"] / s["Nominal"]
    return float(100 * rf.std() / rf.mean()) if len(rf) > 2 and rf.mean() else np.nan


def is_stability(res, method):
    """Response of every internal standard in every injection, as % of its mean in the standards."""
    names = list(method.loc[method["Is internal standard"], "Compound"])
    r = res[res["Compound"].isin(names)].copy()
    # Empty string maps can retain string dtype in pandas 3; arithmetic must use numeric series.
    r["Raw response"] = pd.to_numeric(r["Raw response"], errors="coerce").astype(float)
    r["Raw response"] = r["Raw response"].where(np.isfinite(r["Raw response"]))
    ref = r[r["Type"] == "Standard"].groupby("Compound")["Raw response"].mean()
    reference = pd.to_numeric(r["Compound"].map(ref), errors="coerce").astype(float)
    r["% of standards"] = 100 * r["Raw response"] / reference.where(reference > 0)
    return r[["File", "Sample name", "Type", "Compound", "Raw response", "% of standards", "RT", "Flags"]]


# ------------------------------------------------------------------------------------------------ saving a batch
BATCH_LIMIT = 1_000_000_000
BATCH_TABLES = ["qb_samples", "qb_method", "qb_meth_used", "qb_levels", "qb_is_ov"]


def batch_to_bytes(S):
    """A processed batch (extracted traces, sample and compound lists, manual integrations, excluded standards,
    internal-standard choices) as compressed bytes, so it reopens without reading the files again."""
    import io
    import json
    xics = S.get("qb_xics") or {}
    index, ts, ys = [], [], []
    pos = 0
    for f, d in xics.items():
        for (c, kind), (t, y) in d.items():
            n = len(t)
            if len(y) != n or np.ndim(t) != 1 or np.ndim(y) != 1:
                raise ValueError("Trace time and intensity arrays must have matching lengths.")
            if (pos + n) * 16 > BATCH_LIMIT:
                raise ValueError("Traces exceed the 1 GB project limit. Save smaller linked batches.")
            index.append([f, c, kind, pos, n])
            ts.append(np.asarray(t, np.float64))
            ys.append(np.asarray(y, np.float64))
            pos += n
    from jilfema.project import df_to_json
    tables = {k: df_to_json(S[k]) for k in BATCH_TABLES
              if isinstance(S.get(k), pd.DataFrame)}
    from jilfema.ms.quant_review import portable_signatures
    meta = {"format": 2, "intensity_dtype": "float64", "tables_format": "project-table-v1", "source_content": S.get("qb_source_content", {}),
            "source_signatures": portable_signatures(S.get("qb_source_signatures")),
            "content_check": S.get("qb_content_check", ""), "content_check_utc": S.get("qb_content_check_time"), "index": index, "tables": tables,
            "override": [[f, c, a, b] for (f, c), (a, b) in (S.get("qb_override") or {}).items()],
            "excluded": [list(x) for x in (S.get("qb_excl") or set())],
            "per_compound": {c: list(v) for c, v in (S.get("qb_percmp") or {}).items()},
            "revision": S.get("qb_revision"), "rt_reviews": S.get("qb_rt_reviews", {}),
            "errors": S.get("qb_errors") or {}, "audit": S.get("qb_int_audit") or [],
            "blank": {"on": bool(S.get("qb_blank_on")), "qc": bool(S.get("qb_blank_qc")),
                      "compounds": list(S["qb_blank_cmps"]) if S.get("qb_blank_cmps") is not None else None}}
    buf = io.BytesIO()
    metadata = np.frombuffer(json.dumps(meta).encode(), np.uint8)
    if pos * 16 + metadata.nbytes + 3 * 128 > BATCH_LIMIT:
        raise ValueError("Saved batch arrays exceed the 1 GB unpacked limit.")
    np.savez_compressed(buf, t=np.concatenate(ts) if ts else np.zeros(0), y=np.concatenate(ys) if ys else
                        np.zeros(0, np.float64), meta=metadata)
    return buf.getvalue()


def batch_from_bytes(data):
    """The session-state entries of a saved batch (see batch_to_bytes)."""
    import io
    import json
    import zipfile
    with zipfile.ZipFile(io.BytesIO(data)) as archive:
        members = archive.infolist()
        if {m.filename for m in members} != {'t.npy', 'y.npy', 'meta.npy'} or len(members) != 3:
            raise ValueError("Invalid saved batch array inventory.")
        if sum(m.file_size for m in members) > BATCH_LIMIT:
            raise ValueError("Saved batch arrays exceed the 1 GB unpacked limit.")
    z = np.load(io.BytesIO(data), allow_pickle=False)
    meta = json.loads(bytes(z["meta"]).decode())
    t, y = z["t"], z["y"].astype(float)
    if t.ndim != 1 or y.ndim != 1 or t.shape != y.shape or t.dtype.kind not in 'fiu' or y.dtype.kind not in 'fiu':
        raise ValueError("Invalid saved batch trace arrays.")
    xics, position = {}, 0
    for f, c, kind, a, n in meta["index"]:
        if not all(isinstance(value, str) for value in (f, c, kind)) or not isinstance(a, int) or not isinstance(n, int) or a != position or n < 0 or a + n > len(t):
            raise ValueError("Invalid saved batch trace index.")
        target = xics.setdefault(f, {})
        if (c, kind) in target:
            raise ValueError("Duplicate saved batch trace.")
        target[(c, kind)] = (t[a:a + n], y[a:a + n])
        position += n
    if position != len(t):
        raise ValueError("Saved batch contains unindexed trace points.")
    z.close()
    out = {"qb_xics": xics, "qb_errors": meta.get("errors", {}),
           "qb_source_content": meta.get("source_content", {}), "qb_source_signatures": meta.get("source_signatures", {}),
           "qb_content_check": meta.get("content_check", ""), "qb_content_check_time": meta.get("content_check_utc"),
           "qb_override": {(f, c): (a, b) for f, c, a, b in meta.get("override", [])},
           "qb_excl": {tuple(x) for x in meta.get("excluded", [])},
           "qb_percmp": {c: tuple(v) for c, v in meta.get("per_compound", {}).items()},
           "qb_int_audit": meta.get("audit", [])}
    out["qb_revision"] = meta.get("revision")
    out["qb_rt_reviews"] = meta.get("rt_reviews", {})
    bl = meta.get("blank")
    if bl:
        out.update({"qb_blank_on": bl.get("on", False), "qb_blank_qc": bl.get("qc", False)})
        if bl.get("compounds") is not None:
            out["qb_blank_cmps"] = bl["compounds"]
    for k, js in meta.get("tables", {}).items():
        if k not in BATCH_TABLES:
            raise ValueError("Unexpected table in saved batch.")
        if meta.get("tables_format") == "project-table-v1":
            from jilfema.project import df_from_json
            out[k] = df_from_json(js)
        else:
            out[k] = pd.read_json(io.StringIO(js), orient="split")
    if "qb_meth_used" in out:
        out["qb_meth_used"] = prepare_method(out["qb_meth_used"])
    return out


def matrix(results, value="Concentration", types=("Sample", "QC")):
    """Injection × compound matrix; retain unavailable values and distinguish repeated labels by file."""
    r = results[results["Type"].isin(types)]
    if r.empty:
        return pd.DataFrame()
    keys = ["Sample name"]
    if "File" in r and r[["Sample name", "File"]].drop_duplicates()["Sample name"].duplicated().any():
        keys.append("File")  # replicate injections may deliberately share a sample label
    if r.duplicated(keys + ["Compound"]).any():
        raise ValueError("Duplicate sample/compound results cannot be collapsed automatically; retain unique injection File identifiers.")
    order = r.drop_duplicates(keys).set_index(keys).index
    compounds = pd.Index(r["Compound"].drop_duplicates(), name="Compound")
    return r.pivot(index=keys, columns="Compound", values=value).reindex(index=order, columns=compounds)


# ------------------------------------------------------------------------------------------------ example
EXAMPLE_COMPOUNDS = [  # name, formula (all [M+H]+), RT (min)
    ("Atrazine", "C8H14ClN5", 6.10), ("Simazine", "C7H12ClN5", 5.42), ("Terbutylazine", "C9H16ClN5", 6.95),
    ("Diuron", "C9H10Cl2N2O", 6.32), ("Isoproturon", "C12H18N2O", 6.05), ("Chlortoluron", "C10H13ClN2O", 5.71),
    ("Linuron", "C9H10Cl2N2O2", 6.80), ("Metolachlor", "C15H22ClNO2", 7.62), ("Carbamazepine", "C15H12N2O", 5.20),
    ("Caffeine", "C8H10N4O2", 2.35), ("Sulfamethoxazole", "C10H11N3O3S", 3.95), ("Trimethoprim", "C14H18N4O3", 2.90),
    ("Metoprolol", "C15H25NO3", 3.60), ("Propranolol", "C16H21NO2", 4.75), ("Diclofenac", "C14H11Cl2NO2", 7.85),
    ("Ibuprofen", "C13H18O2", 8.10), ("Naproxen", "C14H14O3", 6.60), ("Venlafaxine", "C17H27NO2", 4.40),
    ("Citalopram", "C20H21FN2O", 5.05), ("Tramadol", "C16H25NO2", 3.85), ("Lidocaine", "C14H22N2O", 3.30),
    ("Benzotriazole", "C6H5N3", 3.15), ("Tolyltriazole", "C7H7N3", 3.75), ("Acesulfame", "C4H5NO4S", 1.60),
    ("Imidacloprid", "C9H10ClN5O2", 3.45), ("Thiamethoxam", "C8H10ClN5O3S", 2.75), ("Clothianidin", "C6H8ClN5O2S",
                                                                                 3.10),
    ("Acetamiprid", "C10H11ClN4", 3.55), ("Thiacloprid", "C10H9ClN4S", 4.10), ("Azoxystrobin", "C22H17N3O5", 7.05),
    ("Tebuconazole", "C16H22ClN3O", 7.70), ("Propiconazole", "C15H17Cl2N3O2", 7.90), ("Metazachlor", "C14H16ClN3O",
                                                                                      6.20),
    ("Dimethenamid", "C12H18ClNO2S", 6.90), ("Bentazone", "C10H12N2O3S", 4.95), ("MCPA", "C9H9ClO3", 5.85),
    ("Mecoprop", "C10H11ClO3", 6.40), ("2,4-D", "C8H6Cl2O3", 5.60), ("Fluconazole", "C13H12F2N6O", 3.70),
    ("Gabapentin", "C9H17NO2", 1.85), ("Metformin", "C4H11N5", 1.20), ("Hydrochlorothiazide", "C7H8ClN3O4S2", 2.60),
    ("Losartan", "C22H23ClN6O", 6.75), ("Valsartan", "C24H29N5O3", 7.25), ("Irbesartan", "C25H28N6O", 6.85),
    ("Telmisartan", "C33H30N4O2", 7.40), ("Clarithromycin", "C38H69NO13", 6.45), ("Erythromycin", "C37H67NO13", 5.95),
    ("Ciprofloxacin", "C17H18FN3O3", 2.95), ("Oxazepam", "C15H11ClN2O2", 6.15),
]


# confirming ions of the example (m/z, area ratio to the quantifier): isotopes and in-source fragments
SIM_QUALIFIERS = {"Carbamazepine": [(238.10569, 0.17), (194.0964, 0.25)],
                  "Diclofenac": [(298.0210, 0.64), (250.0185, 0.40)]}


def example_method(n=50):
    rows = [{"Compound": c, "Formula": f, "Adduct": "[M+H]+", "RT (min)": rt, "RT window (min)": 0.3,
             "Tolerance (ppm)": 5.0, "Internal standard": "Atrazine-d5" if c in ("Atrazine", "Simazine",
                                                                                  "Terbutylazine") else "",
             "Is internal standard": False} for c, f, rt in EXAMPLE_COMPOUNDS[:n]]
    rows.append({"Compound": "Atrazine-d5", "Formula": "", "Adduct": "[M+H]+", "m/z": 221.13243, "RT (min)": 6.08,
                 "RT window (min)": 0.3, "Tolerance (ppm)": 5.0, "Internal standard": "",
                 "Is internal standard": True})
    rows.append({"Compound": "Carbamazepine-d10", "Formula": "", "Adduct": "[M+H]+", "m/z": 247.16587,
                 "RT (min)": 5.18, "RT window (min)": 0.3, "Tolerance (ppm)": 5.0, "Internal standard": "",
                 "Is internal standard": True})
    m = pd.DataFrame(rows)
    m.loc[m["Compound"] == "Carbamazepine", "Qualifier m/z"] = 238.10569  # 13C isotope as qualifier
    m["More qualifier m/z"] = ""
    for c, (q1, more) in {k: (v[0][0], "; ".join(f"{x:.4f}" for x, _ in v[1:])) for k, v in SIM_QUALIFIERS.items()}.items():
        m.loc[m["Compound"] == c, ["Qualifier m/z", "More qualifier m/z"]] = [q1, more]
    m.loc[m["Compound"].isin(["Carbamazepine", "Oxazepam", "Citalopram", "Venlafaxine"]),
          "Internal standard"] = "Carbamazepine-d10"
    # groups and a limit for the QA/QC view: pesticides at the EU drinking-water limit of 0.1 µg/L per substance
    pest = {"Atrazine", "Simazine", "Terbutylazine", "Diuron", "Isoproturon", "Chlortoluron", "Linuron", "Metolachlor",
            "Imidacloprid", "Thiamethoxam", "Clothianidin", "Acetamiprid", "Thiacloprid", "Azoxystrobin",
            "Tebuconazole", "Propiconazole", "Metazachlor", "Dimethenamid", "Bentazone", "MCPA", "Mecoprop", "2,4-D"}
    m["Group"] = ["Pesticides" if c in pest else "" if c.endswith(("-d5", "-d10")) else "Pharmaceuticals & others"
                  for c in m["Compound"]]
    m.loc[m["Group"] == "Pesticides", "Limit"] = 0.1
    return m


def simulate_mrm_batch(n_samples=10, n_compounds=20, seed=9, levels=(0.5, 1, 2, 5, 10, 20, 50)):
    """Simulated triple-quadrupole MRM batch: each compound has a quantifier and a qualifier transition stored as
    chromatograms (as msconvert writes them). Returns (runs, sample table, method, truth)."""
    from jilfema.ms.io import Chromatogram, Run
    rng = np.random.default_rng(seed)
    base = prepare_method(example_method(n_compounds))
    method = base[["Compound", "RT (min)", "RT window (min)", "Internal standard", "Is internal standard"]].copy()
    method["Q1 (MRM/SIR)"] = base["m/z"].round(1)
    method["Q3 (MRM)"] = (base["m/z"] * rng.uniform(0.45, 0.8, len(base))).round(1)
    method["Qualifier Q3 (MRM)"] = (base["m/z"] * rng.uniform(0.25, 0.44, len(base))).round(1)
    method = prepare_method(method)
    ratio = rng.uniform(0.2, 0.7, len(method))
    rf = rng.lognormal(np.log(5e4), 0.5, len(method))
    files = [(f"Blank_{i}", "Blank", "") for i in (1, 2)]
    files += [(f"Cal_L{k + 1}", "Standard", f"{lv:g}") for k, lv in enumerate(levels)]
    files += [(f"QC_{q:g}", "QC", f"{q:g}") for q in (2, 10, 40)]
    files += [(f"Sample_{i:03d}", "Sample", "") for i in range(1, n_samples + 1)]
    t = np.arange(0.5, 9.0, 0.005)
    runs, truth = {}, []
    for name, typ, lv in files:
        conc = np.zeros(len(method))
        if typ in ("Standard", "QC"):
            conc[:] = float(lv)
        elif typ == "Sample":
            conc = np.where(rng.random(len(method)) < 0.7, rng.lognormal(np.log(3), 1.0, len(method)), 0.0)
        conc[method["Is internal standard"].to_numpy()] = 10.0
        inj = rng.lognormal(0, 0.05)
        chroms = []
        for k, r in method.iterrows():
            truth.append({"File": name, "Compound": r["Compound"], "True concentration": conc[k]})
            rt = r["RT (min)"] + rng.normal(0, 0.005)
            area = rf[k] * conc[k] * inj * rng.lognormal(0, 0.03)
            for q3, f in ((r["Q3 (MRM)"], 1.0), (r["Qualifier Q3 (MRM)"], ratio[k])):
                y = area * f / 60 / (0.025 * np.sqrt(2 * np.pi)) * np.exp(-0.5 * ((t - rt) / 0.025) ** 2)
                y = y + rng.exponential(30, len(t))
                cid = f"SRM SIC Q1={r['Q1 (MRM/SIR)']:.1f} Q3={q3:.1f}"
                chroms.append(Chromatogram(cid, "selected reaction monitoring chromatogram", t, y,
                                           float(r["Q1 (MRM/SIR)"]), float(q3), 20.0, "positive"))
        runs[name] = Run(name, [], "simulated MRM", chromatograms=chroms)
    samples = pd.DataFrame([{"File": n, "Sample name": n, "Type": ty, "Level": lv, "Dilution factor": 1.0}
                            for n, ty, lv in files])
    return runs, samples, method.reindex(columns=METHOD_COLUMNS), pd.DataFrame(truth)


def simulate_batch(n_samples=20, n_compounds=50, seed=5, scan_dt=0.01, rt_range=(1.0, 9.0), levels=(0.5, 1, 2, 5,
                                                                                                       10, 20, 50),
                   with_spectra=True):
    """Simulated quantitation batch: 7 standards, 2 blanks, 3 QCs (2, 10, 40 µg/L) and n samples with 50 compounds
    (+ two internal standards), centroided MS1. Returns (runs {name: Run}, sample table, method, truth table)."""
    from jilfema.ms.io import Run, Spectrum
    rng = np.random.default_rng(seed)
    method = prepare_method(example_method(n_compounds))
    rf = rng.lognormal(np.log(4e4), 0.6, len(method))  # response factor (area per µg/L)
    sig = rng.uniform(0.025, 0.04, len(method))
    files = [(f"Blank_{i}", "Blank", "") for i in (1, 2)]
    files += [(f"Std_L{k + 1}_{lv:g}ugL", "Standard", f"{lv:g}") for k, lv in enumerate(levels)]
    files += [(f"QC_{q:g}", "QC", f"{q:g}") for q in (2, 10, 40)]
    files += [(f"Sample_{i:03d}", "Sample", "") for i in range(1, n_samples + 1)]
    truth = []
    times = np.arange(rt_range[0], rt_range[1], scan_dt)
    runs = {}
    for name, typ, lv in files:
        conc = np.zeros(len(method))
        if typ in ("Standard", "QC"):
            conc[:] = float(lv)
        elif typ == "Sample":
            conc = np.where(rng.random(len(method)) < 0.7, rng.lognormal(np.log(3), 1.1, len(method)), 0.0)
        is_idx = method.index[method["Is internal standard"]]
        conc[is_idx] = 10.0
        inj = rng.lognormal(0, 0.05)  # injection variability, corrected by the IS
        areas = rf * conc * inj * rng.lognormal(0, 0.03, len(method))
        for (_, m), c in zip(method.iterrows(), conc):
            truth.append({"File": name, "Compound": m["Compound"], "True concentration": c})
        mz = method["m/z"].to_numpy()
        rts = method["RT (min)"].to_numpy() + rng.normal(0, 0.01)
        ions = [(mz, rts, areas)]
        iso = method["Compound"].eq("Carbamazepine").to_numpy()
        ions.append((method["Qualifier m/z"].to_numpy()[iso], rts[iso], areas[iso] * 0.17))
        all_mz = np.concatenate([i[0] for i in ions])
        all_rt = np.concatenate([i[1] for i in ions])
        all_a = np.concatenate([i[2] for i in ions])
        all_s = np.concatenate([sig, sig[iso]])
        # further confirming ions (own random numbers, so the rest of the example stays the same)
        ex_mz, ex_rt, ex_a, ex_s = [], [], [], []
        for cname, quals in SIM_QUALIFIERS.items():
            sel = method["Compound"].eq(cname).to_numpy()
            for qmz, ratio in (quals[1:] if cname == "Carbamazepine" else quals):
                ex_mz.append(np.full(sel.sum(), qmz))
                ex_rt.append(rts[sel])
                ex_a.append(areas[sel] * ratio)
                ex_s.append(sig[sel])
        ex_mz, ex_rt, ex_a, ex_s = (np.concatenate(v) if v else np.zeros(0) for v in (ex_mz, ex_rt, ex_a, ex_s))
        rng_q = np.random.default_rng(__import__("zlib").crc32(name.encode()))
        spectra = []
        for t in times:
            h = all_a / 60.0 / (all_s * np.sqrt(2 * np.pi)) * np.exp(-0.5 * ((t - all_rt) / all_s) ** 2)
            on = h > 20
            m_ = all_mz[on] * (1 + rng.normal(0, 1.5e-6, on.sum()))
            it = h[on] * rng.lognormal(0, 0.04, on.sum())
            nmz = rng.uniform(100, 900, 40)
            nit = rng.exponential(120, 40)
            mm, ii = np.r_[m_, nmz], np.r_[it, nit]
            if len(ex_mz):
                he = ex_a / 60.0 / (ex_s * np.sqrt(2 * np.pi)) * np.exp(-0.5 * ((t - ex_rt) / ex_s) ** 2)
                oe = he > 20
                if oe.any():
                    mm = np.r_[mm, ex_mz[oe] * (1 + rng_q.normal(0, 1.5e-6, oe.sum()))]
                    ii = np.r_[ii, he[oe] * rng_q.lognormal(0, 0.04, oe.sum())]
            o = np.argsort(mm)
            spectra.append(Spectrum(mz=mm[o], intensity=ii[o], ms_level=1, rt=float(t), polarity="positive",
                                    scan_id=f"scan={len(spectra) + 1}"))
        runs[name] = Run(name, spectra if with_spectra else [], "simulated")
    samples = pd.DataFrame([{"File": n, "Sample name": n, "Type": t, "Level": lv, "Dilution factor": 1.0}
                            for n, t, lv in files])
    return runs, samples, method, pd.DataFrame(truth)


# ------------------------------------------------------------------------------------------------ IS by recovery
def recovery_by_is(pk, samples, method, spiked, unspiked, added, candidates=None, max_rt_diff=None, **kw):
    """Relative recovery of every target with every candidate internal standard, from spiked and unspiked samples
    (as the R script of Meyer, Stravs & Hollender 2024 / TFAnalyzeR): recovery % = (C spiked − C unspiked) / added
    × 100, with mean C over the replicates of each group. `added` is the spiked amount (same unit as the
    calibration) — one number or {compound: amount}. The best internal standard of a compound is the one with the
    recovery closest to 100 % (within max_rt_diff minutes of the compound when given; '(none)' = no internal
    standard is a candidate too). Returns (long table, best per compound)."""
    is_all = list(method.loc[method["Is internal standard"], "Compound"])
    cands = list(candidates or is_all) + ["(none)"]
    targets = [c for c in method["Compound"] if c not in set(is_all)]
    rt = method.set_index("Compound")["RT (min)"].to_dict()
    rows = []
    for c_is in cands:
        ov = {(f, t): (NO_IS if c_is == "(none)" else c_is) for f in samples["File"] for t in targets}
        try:
            _, res, _ = quantify(pk, samples, method, is_overrides=ov, **kw)
        except ValueError:
            continue
        res = res.set_index(["File", "Compound"])["Calculated"]
        for t in targets:
            cs = [res.get((f, t), np.nan) for f in spiked]
            cu = [res.get((f, t), np.nan) for f in unspiked]
            a = added.get(t, np.nan) if isinstance(added, dict) else float(added)
            ms, mu = np.nanmean(cs) if np.isfinite(cs).any() else np.nan, \
                np.nanmean(cu) if np.isfinite(cu).any() else 0.0
            rec = 100 * (ms - mu) / a if a and np.isfinite(ms) else np.nan
            drt = abs(rt.get(c_is, np.nan) - rt.get(t, np.nan)) if c_is != "(none)" else np.nan
            rows.append({"Compound": t, "Internal standard": c_is, "Recovery %": rec, "|ΔRT| (min)": drt,
                         "Deviation from 100 %": abs(rec - 100) if np.isfinite(rec) else np.nan})
    long = pd.DataFrame(rows)
    if long.empty:
        return long, long
    ok = long["Deviation from 100 %"].notna()
    if max_rt_diff is not None:
        ok &= (long["|ΔRT| (min)"] <= max_rt_diff) | (long["Internal standard"] == "(none)")
    best = long[ok].sort_values("Deviation from 100 %").groupby("Compound", sort=False).head(1)
    current = method.set_index("Compound")["Internal standard"].to_dict()
    best = best.assign(**{"Current internal standard": best["Compound"].map(
        lambda c: current.get(c) or "(none)")}).set_index("Compound").reindex(targets).reset_index()
    return long, best
