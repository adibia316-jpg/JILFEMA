"""QA/QC rules, limit checks, compound groups and the re-injection list of a quantitation batch (the processing
checks of vendor quantitation software such as TraceFinder, TargetLynx and MassHunter Quant; criteria after
SANTE/11312/2021, US EPA 8000D and EU 2021/808, all adjustable).

Rules (each row: rule, injection, compound, value, limit, result):
- Calibration: R² ≥ min and every standard back-calculated within ±acc % (±acc_low % at the lowest level).
- Blank contamination: no analyte in a blank above blank_frac × LOQ.
- Carry-over: a blank injected right after the highest standard (or a sample above the range) shows < carry %
  of that injection's response.
- QC / check standards: accuracy within ±qc_tol %.
- Duplicates: relative percent difference (RPD) ≤ rpd_max between injections whose sample names differ only by a
  duplicate mark ("dup", "_D", " rep2" …).
- Internal standard: response within is_min–is_max % of its mean in the standards.
- Spikes (optional sample-list columns "Spike of" = name of the unspiked sample, "Spike added" = concentration
  added): recovery within rec_min–rec_max %.
Limits: a "Limit" column in the compound list (e.g. EQS, MRL, action level) → every sample above it is listed.
Groups: a "Group" column (e.g. "PFAS-20", "PAH-16") → sums per sample, with values < LOQ counted as 0, LOQ/2 or
LOQ (choice).
"""

import re

import numpy as np
import pandas as pd

DEFAULT_RULES = {"r2_min": 0.99, "acc": 20.0, "acc_low": 30.0, "blank_frac": 0.3, "carry": 1.0, "qc_tol": 20.0,
                 "rpd_max": 30.0, "is_min": 50.0, "is_max": 150.0, "rec_min": 70.0, "rec_max": 120.0}
DUP = re.compile(r"(?i)[\s_\-.]*(dup(licate)?|d|rep\s*\d|r\d|b)$")


def _row(rule, f, c, v, lim, ok, note=""):
    return {"Rule": rule, "Injection": f, "Compound": c, "Value": v, "Limit": lim,
            "Result": "pass" if ok else "fail", "Note": note}


def check(res, cal, method, samples, rules=None):
    """All QA/QC checks as one table (rule, injection, compound, value, limit, pass/fail, note)."""
    R = dict(DEFAULT_RULES)
    R.update(rules or {})
    rows = []
    is_names = set(method.loc[method["Is internal standard"], "Compound"])
    analytes = [c for c in method["Compound"] if c not in is_names]
    cal_i = cal.drop_duplicates("Compound").set_index("Compound") if len(cal) else pd.DataFrame()
    d = res.copy()
    order = {f: k for k, f in enumerate(samples["File"])}
    d["_order"] = d["File"].map(order)
    # calibration
    for c in analytes:
        if c in cal_i.index and "R²" in cal_i:
            r2 = cal_i.at[c, "R²"]
            if np.isfinite(r2):
                rows.append(_row("Calibration R²", "", c, float(r2), f"≥ {R['r2_min']}", r2 >= R["r2_min"]))
        st = d[(d["Compound"] == c) & (d["Type"] == "Standard") & d["Accuracy %"].notna()]
        if len(st):
            low = st["Nominal"].min()
            for _, r in st.iterrows():
                tol = R["acc_low"] if r["Nominal"] == low else R["acc"]
                rows.append(_row("Standard back-calculation", r["File"], c, float(r["Accuracy %"]),
                                 f"100 ± {tol:g} %", abs(r["Accuracy %"] - 100) <= tol))
    # blanks
    loq = {c: cal_i.at[c, "LOQ"] for c in analytes if c in cal_i.index and "LOQ" in cal_i}
    for _, r in d[(d["Type"] == "Blank") & d["Compound"].isin(analytes)].iterrows():
        q = loq.get(r["Compound"], np.nan)
        v = r["Calculated"] if np.isfinite(r.get("Calculated", np.nan)) else 0.0
        if np.isfinite(q):
            rows.append(_row("Blank contamination", r["File"], r["Compound"], float(v), f"< {R['blank_frac']:g} × LOQ "
                             f"({R['blank_frac'] * q:.3g})", (not r["Found"]) or v < R["blank_frac"] * q))
    # carry-over: blank right after the highest standard or a sample above the range
    seq = d.sort_values("_order")
    files = list(dict.fromkeys(seq["File"]))
    typ = dict(zip(samples["File"], samples["Type"]))
    for c in analytes:
        g = seq[seq["Compound"] == c].set_index("File")
        if g.empty:
            continue
        stds = g[g["Type"] == "Standard"]
        top = stds["Nominal"].max() if len(stds) else np.nan
        for k, f in enumerate(files[:-1]):
            if f not in g.index:
                continue
            high = (g.at[f, "Type"] == "Standard" and g.at[f, "Nominal"] == top) or "above range" in str(g.at[f, "Flags"])
            nxt = files[k + 1]
            if high and typ.get(nxt) == "Blank" and nxt in g.index:
                a, b = float(g.at[f, "Response"] or 0), float(g.at[nxt, "Response"] or 0)
                pct = 100 * b / a if a > 0 else 0.0
                rows.append(_row("Carry-over", nxt, c, pct, f"< {R['carry']:g} % of {f}", pct < R["carry"]))
    # QCs
    for _, r in d[(d["Type"] == "QC") & d["Compound"].isin(analytes)].iterrows():
        if np.isfinite(r.get("Accuracy %", np.nan)):
            rows.append(_row("QC / check standard", r["File"], r["Compound"], float(r["Accuracy %"]),
                             f"100 ± {R['qc_tol']:g} %", abs(r["Accuracy %"] - 100) <= R["qc_tol"]))
    # duplicates
    smp = d[d["Type"].isin(["Sample", "QC"]) & d["Compound"].isin(analytes)].copy()
    smp["_base"] = smp["Sample name"].astype(str).str.replace(DUP, "", regex=True).str.strip()
    for (base, c), g in smp.groupby(["_base", "Compound"]):
        if len(g) == 2 and g["Sample name"].nunique() == 2:
            v = g["Concentration"].astype(float).to_numpy()
            if np.all(np.isfinite(v)) and v.mean() > 0:
                rpd = 100 * abs(v[0] - v[1]) / v.mean()
                rows.append(_row("Duplicate RPD", " / ".join(g["File"]), c, float(rpd), f"≤ {R['rpd_max']:g} %",
                                 rpd <= R["rpd_max"]))
    # internal standards
    for c in is_names:
        g = d[d["Compound"] == c]
        ref = g.loc[g["Type"] == "Standard", "Raw response"].mean() if "Raw response" in g else np.nan
        if np.isfinite(ref) and ref > 0:
            for _, r in g[g["Type"] != "Blank"].iterrows():
                pct = 100 * float(r["Raw response"]) / ref
                rows.append(_row("Internal standard recovery", r["File"], c, pct,
                                 f"{R['is_min']:g}–{R['is_max']:g} %", R["is_min"] <= pct <= R["is_max"]))
    # spikes
    if {"Spike of", "Spike added"} <= set(samples.columns):
        sp = samples.dropna(subset=["Spike of"])
        sp = sp[sp["Spike of"].astype(str).str.strip() != ""]
        name_to_file = dict(zip(samples["Sample name"].astype(str), samples["File"]))
        for _, s in sp.iterrows():
            parent = name_to_file.get(str(s["Spike of"]).strip())
            added = pd.to_numeric(s["Spike added"], errors="coerce")
            if parent is None or not np.isfinite(added) or added <= 0:
                continue
            for c in analytes:
                a = d[(d["File"] == s["File"]) & (d["Compound"] == c)]["Concentration"]
                b = d[(d["File"] == parent) & (d["Compound"] == c)]["Concentration"]
                if len(a) and np.isfinite(a.iloc[0]):
                    base = float(b.iloc[0]) if len(b) and np.isfinite(b.iloc[0]) else 0.0
                    rec = 100 * (float(a.iloc[0]) - base) / added
                    rows.append(_row("Spike recovery", s["File"], c, rec, f"{R['rec_min']:g}–{R['rec_max']:g} %",
                                     R["rec_min"] <= rec <= R["rec_max"]))
    if 'Signal scans' in d:
        for _,r in d[d['Found'] & d['Compound'].isin(analytes)].iterrows():
            if np.isfinite(r['Signal scans']):rows.append(_row('Peak sampling',r['File'],r['Compound'],int(r['Signal scans']),'≥ 3 signal-bearing scan times (screening cue)',r['Signal scans']>=3,'Review extraction and peak shape; this is not a regulatory acceptance threshold.'))
    out = pd.DataFrame(rows, columns=["Rule", "Injection", "Compound", "Value", "Limit", "Result", "Note"])
    return out


def summary(checks):
    if checks.empty:
        return pd.DataFrame(columns=["Rule", "Checked", "Failed"])
    g = checks.groupby("Rule")["Result"]
    return pd.DataFrame({"Checked": g.size(), "Failed": g.apply(lambda s: int((s == "fail").sum()))}).reset_index()


def exceedances(res, method):
    """Samples above the compound's limit (column 'Limit' of the compound list)."""
    if "Limit" not in method:
        return pd.DataFrame()
    lim = pd.to_numeric(method.set_index("Compound")["Limit"], errors="coerce").dropna()
    d = res[res["Type"] == "Sample"].copy()
    d["Limit"] = d["Compound"].map(lim)
    d = d[d["Limit"].notna() & d["Concentration"].notna()]
    d["× limit"] = d["Concentration"] / d["Limit"]
    out = d[d["Concentration"] > d["Limit"]]
    return out[["Sample name", "File", "Compound", "Concentration", "Limit", "× limit", "Flags"]] \
        .sort_values("× limit", ascending=False).reset_index(drop=True)


def group_totals(res, method, cal, below="0", types=("Sample", "QC")):
    """Sum of the concentrations of each compound group per sample. below: how results < LOQ (or not found) count:
    '0', 'LOQ/2' or 'LOQ'."""
    if "Group" not in method:
        return pd.DataFrame()
    grp = method.set_index("Compound")["Group"].fillna("").astype(str).str.strip()
    grp = grp[grp != ""]
    if grp.empty:
        return pd.DataFrame()
    loq = cal.drop_duplicates("Compound").set_index("Compound")["LOQ"] if "LOQ" in cal else pd.Series(dtype=float)
    d = res[res["Type"].isin(types) & res["Compound"].isin(grp.index)].copy()
    d["Group"] = d["Compound"].map(grp)
    q = d["Compound"].map(loq).astype(float)
    low = ~d["Found"] | d["Flags"].astype(str).str.contains("< LO")
    fill = {"0": 0.0 * q, "LOQ/2": q / 2, "LOQ": q}[below]
    d["Value"] = np.where(low, fill, d["Concentration"])
    t = d.pivot_table(index="Sample name", columns="Group", values="Value", aggfunc="sum", sort=False)
    n = d.pivot_table(index="Sample name", columns="Group", values="Compound", aggfunc="count", sort=False)
    t.columns = [f"Σ {c}" for c in t.columns]
    t[[f"n ({c})" for c in n.columns]] = n.values
    return t.reset_index()


NICE = [2, 5, 10, 20, 50, 100, 200, 500, 1000]


def reinjection_list(res, cal, checks=None):
    """What to inject again: samples above the calibration range with a suggested dilution (to bring the result
    to about half of the highest standard), failed QCs, and blanks after a carry-over failure."""
    rows = []
    top = res[res["Type"] == "Standard"].groupby("Compound")["Nominal"].max()
    for _, r in res[(res["Type"] == "Sample") & res["Flags"].astype(str).str.contains("above range")].iterrows():
        hi = top.get(r["Compound"], np.nan)
        need = r["Calculated"] / (0.5 * hi) if np.isfinite(hi) and hi > 0 else np.nan
        dil = next((x for x in NICE if x >= need), NICE[-1]) if np.isfinite(need) else np.nan
        rows.append({"Injection": r["File"], "Sample name": r["Sample name"], "Reason": f"{r['Compound']} above range",
                     "Action": f"dilute 1:{dil:g} and re-inject" if np.isfinite(dil) else "dilute and re-inject"})
    if checks is not None and len(checks):
        for _, r in checks[(checks["Result"] == "fail") & checks["Rule"].isin(
                ["QC / check standard", "Carry-over", "Internal standard recovery", "Duplicate RPD"])].iterrows():
            act = {"QC / check standard": "re-inject the QC (and the samples since the last passing QC)",
                   "Carry-over": "inject a solvent blank; re-inject the following samples if they are positive",
                   "Internal standard recovery": "check the injection; re-inject or re-extract",
                   "Duplicate RPD": "re-inject both duplicates"}[r["Rule"]]
            rows.append({"Injection": r["Injection"], "Sample name": "", "Reason": f"{r['Rule']}: {r['Compound']}",
                         "Action": act})
    out = pd.DataFrame(rows, columns=["Injection", "Sample name", "Reason", "Action"])
    return out.drop_duplicates().reset_index(drop=True)


# ------------------------------------------------------------------------------------------------ screening
CRITERIA = ["Detected (S/N)", "Retention time", "Mass accuracy", "Confirming ions", "Isotope ratio (M+1)"]
C13 = 1.003355


def screening(res, cal, method, rt_tol=0.1, isotope_tol=20.0, sn_min=3.0, identify=None, confirm=None):
    """Identification and confirmation of every compound in every injection (target screening). Each criterion is
    pass / fail / not available: detected with S/N ≥ sn_min; RT within ±rt_tol of the mean RT of the standards (or
    the expected RT); mass error within the compound's ppm tolerance; every confirming ion within its ratio window;
    M+1 isotope ratio (when a confirming ion is the 13C isotope and a formula is given) within ±isotope_tol % of the
    theoretical ratio. Identified = all `identify` criteria pass; Confirmed = identified and all `confirm` criteria
    pass (criteria that cannot be checked for a compound are skipped)."""
    from jilfema.ms.annotate import _theo_m1
    identify = list(CRITERIA[:3] if identify is None else identify)
    confirm = list(CRITERIA[3:] if confirm is None else confirm)
    mi = method.set_index("Compound")
    is_names = set(method.loc[method["Is internal standard"], "Compound"])
    mean_rt = cal.drop_duplicates("Compound").set_index("Compound")["Mean RT"] if "Mean RT" in cal else pd.Series()
    theo = {}
    for c, r in mi.iterrows():
        q = r.get("Qualifier m/z", np.nan)
        f = str(r.get("Formula", "") or "")
        if f and np.isfinite(q) and np.isfinite(r["m/z"]) and abs(q - r["m/z"] - C13) < 0.01:
            theo[c] = _theo_m1(f, str(r.get("Adduct", "") or "[M+H]+"))
    rows = []
    for _, r in res[~res["Compound"].isin(is_names)].iterrows():
        c = r["Compound"]
        crit = {}
        sn = r.get("S/N", np.nan)
        crit["Detected (S/N)"] = None if r["Found"] and not np.isfinite(sn) else bool(r["Found"] and sn >= sn_min)
        exp = mean_rt.get(c, np.nan)
        exp = exp if np.isfinite(exp) else mi.at[c, "RT (min)"]
        crit["Retention time"] = None if not np.isfinite(exp) or not r["Found"] else bool(abs(r["RT"] - exp) <= rt_tol)
        me = r.get("Mass error (ppm)", np.nan)
        crit["Mass accuracy"] = None if not np.isfinite(me) else bool(abs(me) <= mi.at[c, "Tolerance (ppm)"])
        cf = r.get("Confirm", "")
        crit["Confirming ions"] = None if not cf or cf in ('Reference missing','Qualifier missing') else cf == "✓"
        t = theo.get(c, np.nan)
        obs = r.get("Ion ratio", np.nan)
        crit["Isotope ratio (M+1)"] = None if not (np.isfinite(t) and np.isfinite(obs) and t > 0) else \
            bool(abs(obs / t - 1) * 100 <= isotope_tol)
        sparse=r.get('Signal scans',3)<3
        ident = bool(identify) and r['Found'] and all(crit[k] is True for k in identify) and crit['Detected (S/N)'] is True and not sparse
        # Isotope confirmation applies only where the method actually specifies an isotope ion.
        active_confirm=[k for k in confirm if k!='Isotope ratio (M+1)' or c in theo]
        conf = ident and bool(active_confirm) and all(crit[k] is True for k in active_confirm)
        needs_review=sparse or not identify or any(crit[k] is None for k in identify+active_confirm)
        rows.append({"Injection": r["File"], "Sample name": r["Sample name"], "Type": r["Type"], "Compound": c,
                     **{k: ("✓" if v else "✗") if v is not None else "–" for k, v in crit.items()},
                     "Identified": bool(ident), "Confirmed": bool(conf),
                     "Result": "confirmed" if conf else "identified" if ident else
                     "review required" if r["Found"] and needs_review else
                     "detected" if crit["Detected (S/N)"] else "not found",
                     "Concentration": r.get("Concentration", np.nan)})
    return pd.DataFrame(rows)


def screening_matrix(scr, types=("Sample", "QC")):
    """Samples × compounds with ✔✔ confirmed, ✔ identified, ? detected only, '' not found."""
    sym = {"confirmed": "✔✔", "identified": "✔", "detected": "?", "review required": "?", "not found": ""}
    d = scr[scr["Type"].isin(types)].assign(Mark=lambda x: x["Result"].map(sym))
    return d.pivot_table(index="Sample name", columns="Compound", values="Mark", aggfunc="first", sort=False)
