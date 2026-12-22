"""Annotation of non-target / suspect features against compound databases and spectral libraries, with a score
for every line of evidence and an identification-confidence level (Schymanski et al. 2014).

Evidence per candidate (each 0–1):
- mass: exp(−½ (Δppm / (tol/2))²) for the adduct m/z;
- isotopes: observed M+1/M area ratio (the feature 1.00336 Da higher at the same RT) vs the formula's theoretical
  ratio (± 20 % relative + 0.5 % absolute);
- retention time: exp(−½ (ΔRT / tol)²) when the database gives a retention time (e.g. your own standards), or
  else from a retention-time model of your system (QSRR, jilfema.ms.rtpredict) with tol = max(tol, RMSE of the
  model) — a predicted RT supports a candidate but never raises it to level 1;
- MS/MS library: spectral entropy similarity of the best MS/MS scan of the feature with a library spectrum of
  the same compound (name or InChIKey);
- in-silico fragments: share of the MS/MS intensity explained by fragments of the candidate structure (RDKit).
The combined score is the weighted mean over the evidence that could be obtained (weights: mass 1, isotopes 1,
RT 1.5, library 3, in-silico 1.5; RT only when the database has retention times, library and in-silico only when
MS/MS scans and libraries / RDKit are available); evidence that was looked for but not found counts as 0.
"""

import re

import numpy as np
import pandas as pd

from jilfema.ms import chem

ADDUCTS = {"positive": ["[M+H]+", "[M+Na]+", "[M+NH4]+"], "negative": ["[M-H]-", "[M+Cl]-"]}
WEIGHTS = {"Mass score": 1.0, "Isotope score": 1.0, "RT score": 1.5, "Library score": 3.0, "In-silico score": 1.5}
C13 = 1.003355


def _db_table(dbs):
    if not dbs:
        return pd.DataFrame(columns=["Name", "Formula", "Mass"])
    d = pd.concat(dbs, ignore_index=True)
    if 'Mass' not in d:d['Mass']=np.nan
    d['_mass_source']='Provided neutral mass'
    d['Mass']=pd.to_numeric(d['Mass'],errors='coerce')
    missing=~np.isfinite(d['Mass'])
    d.loc[missing,'_mass_source']='Calculated from formula'
    for index in d.index[missing]:
        formula=d.at[index,'Formula'] if 'Formula' in d else ''
        try:d.at[index,'Mass']=chem.monoisotopic_mass(chem.parse_formula(formula)) if isinstance(formula,str) and formula else np.nan
        except ValueError:d.at[index,'Mass']=np.nan
    d.loc[~np.isfinite(d['Mass'])|(d['Mass']<=0),'Mass']=np.nan
    rtc = next((c for c in d.columns if str(c).lower() in ("rt", "rt (min)", "retention time", "retention_time")),
               None)
    d["_rt"] = pd.to_numeric(d[rtc], errors="coerce") if rtc else np.nan
    return d.dropna(subset=["Mass"]).sort_values("Mass").reset_index(drop=True)


def _m1_ratio(table, f, samples, ppm):
    """Observed M+1/M ratio of a feature from the feature table (median over the samples where both are found)."""
    mz, rt = table.at[f, "mz"], table.at[f, "rt"]
    target = mz + C13
    iso = table[(np.abs(table["mz"] - target) / target * 1e6 <= max(ppm, 5)) & (np.abs(table["rt"] - rt) <= 0.03)]
    if iso.empty:
        return np.nan
    a = table.loc[f, samples].astype(float)
    b = iso.iloc[0][samples].astype(float)
    ok = (a > 0) & (b > 0)
    return float(np.median(b[ok] / a[ok])) if ok.any() else np.nan


def _theo_m1(formula, adduct):
    try:
        comp = chem.parse_formula(formula)
        ion = chem.ADDUCTS[adduct].ion_formula(comp) if hasattr(chem.ADDUCTS[adduct], "ion_formula") else comp
        pat = chem.isotope_pattern(ion, min_rel=0.1)
        return pat[1][1] / 100 if len(pat) > 1 else 0.0
    except Exception:  # noqa: BLE001
        return np.nan


def ms2_index(runs, progress=None):
    """All MS/MS scans with a precursor in the runs: DataFrame (run, i, precursor, rt, tic)."""
    rows = []
    names = list(runs)
    for k, n in enumerate(names):
        r = runs[n]
        for i, s in enumerate(r.spectra):
            if s.ms_level >= 2 and np.isfinite(s.precursor_mz) and s.precursor_mz>0 and np.isfinite(s.rt) and np.isfinite(s.tic) and s.tic>0:
                rows.append((n, i, float(s.precursor_mz), float(s.rt), float(s.tic),str(s.polarity),int(s.function)))
        if progress:
            progress((k + 1) / len(names))
    return pd.DataFrame(rows, columns=["run", "i", "precursor", "rt", "tic", "polarity", "function"])


def best_ms2(runs, idx, mz, rt, ppm=10.0, rt_tol=0.1, prec_tol_da=0.02, polarity=None, function=None):
    """The most intense MS/MS scan of a precursor near (mz, rt), or None."""
    if idx is None or idx.empty:
        return None
    tol = max(prec_tol_da, mz * ppm * 1e-6)
    m = idx[(np.abs(idx["precursor"] - mz) <= tol) & (np.abs(idx["rt"] - rt) <= rt_tol)]
    if polarity is not None and 'polarity' in m:m=m[m['polarity'].eq(polarity)]
    if function is not None and 'function' in m:m=m[m['function'].eq(function)]
    if m.empty:
        return None
    r = m.loc[m["tic"].idxmax()]
    s = runs[r["run"]].spectra[int(r["i"])]
    try:
        from jilfema.ms import qcstats
        s._purity = qcstats.precursor_purity(runs[r["run"]], int(r["i"]))[0]
    except Exception:  # noqa: BLE001 - purity is extra information only
        pass
    return s


def verified(value):
    """Only an explicit affirmative attestation counts; NaN and the string 'False' do not."""
    return str(value).strip().lower() in ("true", "yes", "1")


def level(row):
    """Identification-confidence level (Schymanski et al. 2014) from the evidence of one candidate."""
    lib, ins, rt = row.get("Library score", np.nan), row.get("In-silico score", np.nan), row.get("RT score", np.nan)
    measured_rt = row.get("RT source", "measured") == "measured"
    if np.isfinite(lib) and lib >= 0.8 and np.isfinite(rt) and rt >= 0.6 and measured_rt and verified(row.get("Reference standard verified", False)) and row.get("Library matched peaks", 3) >= 3:
        return "1 (confirm: same standard measured on your system)"
    if np.isfinite(row.get("Library matched peaks", np.nan)) and row["Library matched peaks"] < 3:
        lib = min(lib, .79)
    if np.isfinite(lib) and lib >= 0.8:
        return "2a (library spectrum match)"
    if (np.isfinite(lib) and lib >= 0.6) or (np.isfinite(ins) and ins >= 0.5):
        return "3 (tentative structure)"
    if verified(row.get("Formula verified", False)) and np.isfinite(row.get("Isotope score", np.nan)) and row["Isotope score"] >= 0.7:
        return "4 (unequivocal formula)"
    return "5 (exact mass)"


def annotate(table, samples, polarity="positive", dbs=None, libraries=None, runs=None, ppm=5.0, rt_tol=0.2,
             features=None, use_insilico=True, max_candidates=10, progress=None, rt_model=None):
    """Candidates for every feature with their evidence scores, combined score and confidence level.
    table: feature table (index = feature, columns mz, rt and one column per sample); runs are used for MS/MS.
    Returns a DataFrame (one row per feature × candidate, best first within each feature)."""
    from jilfema.ms import insilico, library as mslib
    db = _db_table(dbs or [])
    feats = list(features) if features is not None else list(table.index)
    idx = ms2_index(runs) if runs and (libraries or use_insilico) else None
    can_frag = use_insilico and insilico.available()
    rows = []
    masses = db["Mass"].to_numpy()
    rt_pred = {}
    if rt_model is not None and "SMILES" in db:
        from jilfema.ms import rtpredict
        smi = db.loc[db["_rt"].isna() & db["SMILES"].astype(str).str.len().gt(0), "SMILES"].astype(str).unique()
        if len(smi):
            pr = rtpredict.predict(rt_model, pd.DataFrame({"SMILES": smi}))
            rt_pred = dict(zip(smi, pr["RT predicted"]))
    pred_tol = max(rt_tol, float(rt_model["rmse_cv"])) if rt_model is not None else rt_tol
    for k, f in enumerate(feats):
        mz, rt = float(table.at[f, "mz"]), float(table.at[f, "rt"])
        ms2 = best_ms2(runs, idx, mz, rt, ppm=ppm, rt_tol=rt_tol, prec_tol_da=0., polarity=polarity) if idx is not None else None
        hits = None
        library_error = ""
        if ms2 is not None and libraries:
            try:
                hits = mslib.search(libraries, ms2.mz, ms2.intensity, mz, polarity=1 if polarity == "positive"
                                    else -1, min_score=0.3, top=20)
            except (ValueError, OSError) as exc:
                library_error = str(exc)
        obs_m1 = _m1_ratio(table, f, samples, ppm)
        cands = []
        for ad in ADDUCTS[polarity]:
            neutral = chem.ADDUCTS[ad].neutral(mz) if hasattr(chem.ADDUCTS[ad], "neutral") else None
            if neutral is None:
                continue
            tol = mz * ppm * 1e-6 / (1-ppm*1e-6)
            lo, hi = np.searchsorted(masses, [neutral - tol, neutral + tol])
            for j in range(lo, hi):
                c = db.iloc[j]
                theo_mz = chem.ADDUCTS[ad].mz(float(c["Mass"]))
                error=(mz-theo_mz)/theo_mz*1e6
                if abs(error)<=ppm:cands.append((c,ad,error))
        formulas = {str(c.get("Formula", "")) for c, _, _ in cands}
        for c, ad, err in cands:
            r = {"Feature": f, "m/z": mz, "RT": rt, "Name": c.get("Name", ""), "Formula": c.get("Formula", ""),
                 "Adduct": ad, "Error (ppm)": err, "Mass score": float(np.exp(-0.5 * (err / (ppm / 2)) ** 2)),
                 "Unique formula": len(formulas) == 1, "Mass source":c.get('_mass_source',''),
                 "Source":c.get('Source',c.get('Provider','')), "Source URL":c.get('Source URL',c.get('Record URL','')),
                 "Reference":c.get('Reference',''),
                 "Reference standard verified": verified(c.get("Reference standard verified", False)),
                 "Formula verified": verified(c.get("Formula verified", False)),
                 "Candidate origin": c.get("Candidate origin", "Database / suspect list"),
                 "Parent": c.get("Parent", ""), "Generation": c.get("Generation", np.nan),
                 "Formed by": c.get("Formed by", ""), "Rule prior": c.get("Likelihood", np.nan)}
            theo = _theo_m1(str(c.get("Formula", "")), ad)
            r["M+1/M observed"], r["M+1/M theoretical"] = obs_m1, theo
            r["Isotope score"] = float(np.exp(-0.5 * ((obs_m1 - theo) / (0.2 * theo + 0.005)) ** 2)) \
                if np.isfinite(obs_m1) and np.isfinite(theo) else np.nan
            r["RT predicted"], r["RT source"] = np.nan, ""
            if np.isfinite(c["_rt"]):
                r["RT score"], r["RT source"] = float(np.exp(-0.5 * ((rt - c["_rt"]) / rt_tol) ** 2)), "measured"
            elif np.isfinite(rt_pred.get(str(c.get("SMILES", "")), np.nan)):
                r["RT predicted"] = float(rt_pred[str(c["SMILES"])])
                r["RT score"], r["RT source"] = float(np.exp(-0.5 * ((rt - r["RT predicted"]) / pred_tol) ** 2)), \
                    "predicted"
            else:
                r["RT score"] = np.nan
            r["Library score"], r["Library match"] = np.nan, ""
            r["Library search issue"] = library_error
            r["Library matched peaks"] = np.nan
            for key in ("Library reference", "Library source URL", "Library licence"):
                r[key] = ""
            if hits is not None and len(hits):
                ik = str(c.get("InChIKey", "")).strip()[:14]
                name = str(c.get("Name", "")).strip().casefold()
                valid_key = bool(re.fullmatch(r"[A-Z]{14}", ik))
                same = hits["Name"].fillna("").str.strip().str.casefold().eq(name) if name else pd.Series(False, index=hits.index)
                if valid_key:
                    keys = hits["InChIKey"].fillna("").str[:14]
                    known = keys.str.fullmatch(r"[A-Z]{14}", na=False)
                    same = keys.eq(ik) | (same & ~known)
                adducts = hits["Adduct"].fillna("").str.strip()
                m = hits[same & (adducts.eq("") | adducts.eq(ad))]
                if len(m):
                    hit = m.sort_values("Score", ascending=False).iloc[0]
                    r["Library score"] = float(hit["Score"])
                    r["Library match"] = f"{hit['Name']} ({hit['Library']})"
                    r["Library matched peaks"] = int(hit["Matched peaks"])
                    for target, source in (("Library reference", "Reference"), ("Library source URL", "Source URL"),
                                           ("Library licence", "Licence")):
                        r[target] = hit.get(source, "")
            r["In-silico score"] = np.nan
            smi = c.get("SMILES", "")
            if can_frag and ms2 is not None and isinstance(smi, str) and smi:
                try:
                    r["In-silico score"] = float(insilico.score(smi, ms2.mz, ms2.intensity, mz,
                                                                1 if polarity == "positive" else -1, 10.0, "ppm")[0])
                except Exception:  # noqa: BLE001
                    pass
            r["MS/MS scan"] = f"{ms2.rt:.2f} min" if ms2 is not None else ""
            r["Precursor purity"] = getattr(ms2, "_purity", np.nan) if ms2 is not None else np.nan
            rows.append(r)
        if progress:
            progress((k + 1) / max(len(feats), 1))
    if not rows:
        return pd.DataFrame()
    out = pd.DataFrame(rows)
    # evidence that could have been found counts, even when it was not (missing = 0): mass and isotopes always,
    # RT when the database has retention times, library and in-silico when libraries / RDKit and MS/MS exist
    possible = ["Mass score", "Isotope score"]
    if db["_rt"].notna().any() or rt_pred:
        possible.append("RT score")
    if libraries and idx is not None and len(idx):
        possible.append("Library score")
    if can_frag and idx is not None and len(idx):
        possible.append("In-silico score")
    num = sum(WEIGHTS[c] * out[c].fillna(0) for c in possible)
    out["Combined score"] = num / sum(WEIGHTS[c] for c in possible)
    out["Evidence"] = [", ".join(c.replace(" score", "") for c in WEIGHTS if np.isfinite(r[c]))
                       for _, r in out.iterrows()]
    out["Confidence note"] = ["Reference-standard verification explicitly recorded" if
                              verified(v) else "Candidate annotation; no reference-standard verification recorded"
                              for v in out["Reference standard verified"]]
    out["Level"] = [level(r) for _, r in out.iterrows()]
    out = out.sort_values(["Feature", "Combined score"], ascending=[True, False])
    out["Rank"] = out.groupby("Feature").cumcount() + 1
    return out[out["Rank"] <= max_candidates].reset_index(drop=True)


def best(annotations):
    """The top candidate of every feature."""
    if annotations.empty:
        return annotations
    return annotations[annotations["Rank"] == 1].sort_values("Combined score", ascending=False)
