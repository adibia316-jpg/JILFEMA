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
            "Result": "unavailable" if ok is None else "pass" if ok else "fail", "Note": note}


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
    files = list(dict.fromkeys(samples.loc[samples["Type"] != "Skip", "File"]))
    typ = dict(zip(samples["File"], samples["Type"]))
    by_key = {(r["File"], r["Compound"]): r for r in d.to_dict("records")}
    standards = d[d["Type"].eq("Standard")]
    if "Standard eligible" in standards:
        standards = standards[standards["Standard eligible"]]
    is_refs = standards.groupby("Compound")["Raw response"].mean().to_dict() if "Raw response" in d else {}

    def usable(row):
        if row is None:
            return False
        for field, minimum in (("Trace points", 3), ("Points in RT window", 2)):
            if field in row and not row[field] >= minimum:
                return False
        if row.get("Found") and not row.get("Signal scans", 3) >= 3:
            return False
        if row.get("RT outside expected") and not row.get("RT exception accepted"):
            return False
        internal = row.get("IS used", "")
        if internal:
            reference = is_refs.get(internal, np.nan)
            observed = row.get("IS response", np.nan)
            if not (np.isfinite(reference) and reference > 0 and np.isfinite(observed)
                    and observed > 0 and R["is_min"] <= 100 * observed / reference <= R["is_max"]):
                return False
        return True

    def missing(rule, f, c, reason):
        rows.append(_row(rule, f, c, np.nan, "Review", None, reason))

    # calibration
    for c in analytes:
        r2 = cal_i.at[c, "R²"] if c in cal_i.index and "R²" in cal_i else np.nan
        if pd.notna(r2) and np.isfinite(r2):
            rows.append(_row("Calibration R²", "", c, float(r2), f"≥ {R['r2_min']}", r2 >= R["r2_min"]))
        else:
            missing("Calibration R²", "", c, "No usable coefficient of determination.")
        st = d[(d["Compound"] == c) & (d["Type"] == "Standard") & d["Accuracy %"].notna()]
        if len(st):
            low = st["Nominal"].min()
            for _, r in st.iterrows():
                tol = R["acc_low"] if r["Nominal"] == low else R["acc"]
                rows.append(_row("Standard back-calculation", r["File"], c, float(r["Accuracy %"]),
                                 f"100 ± {tol:g} %", abs(r["Accuracy %"] - 100) <= tol))
    # Check every planned file, including those that failed to open.
    for c in analytes:
        q = cal_i.at[c, "LOQ"] if c in cal_i.index and "LOQ" in cal_i else np.nan
        std = d[(d["Type"] == "Standard") & (d["Compound"] == c)]
        top = std["Nominal"].max() if len(std) else np.nan
        for i, f in enumerate(files):
            r = by_key.get((f, c))
            if typ[f] == "Blank":
                v = r.get("Calculated", np.nan) if r else np.nan
                if not usable(r) or not np.isfinite(q) or q <= 0 or (r["Found"] and not np.isfinite(v)):
                    missing("Blank contamination", f, c, "Check trace, internal standard, calibration and LOQ.")
                else:
                    v = float(v) if r["Found"] else 0.0
                    rows.append(_row("Blank contamination", f, c, v, f"< {R['blank_frac']:g} × LOQ ({R['blank_frac']*q:.3g})",
                                     v < R["blank_frac"] * q, "" if r["Found"] else "Acquired non-detection"))
                previous = by_key.get((files[i-1], c)) if i else None
                if i and previous is None:
                    missing("Carry-over", f, c, "Preceding file unavailable.")
                elif previous and ((previous["Type"] == "Standard" and previous["Nominal"] == top)
                                   or "above range" in str(previous["Flags"])):
                    a, b = previous["Response"], r["Response"] if r else np.nan
                    if not usable(previous) or not usable(r) or not (np.isfinite(a) and a > 0 and np.isfinite(b)):
                        missing("Carry-over", f, c, "Check both injection responses and traces.")
                    else:
                        pct = 100 * b / a
                        rows.append(_row("Carry-over", f, c, pct, f"< {R['carry']:g} % of {files[i-1]}", pct < R["carry"]))
            elif typ[f] == "QC":
                accuracy = r.get("Accuracy %", np.nan) if r else np.nan
                if usable(r) and np.isfinite(accuracy):
                    rows.append(_row("QC / check standard", f, c, float(accuracy), f"100 ± {R['qc_tol']:g} %",
                                     abs(accuracy - 100) <= R["qc_tol"]))
                else:
                    missing("QC / check standard", f, c, "No usable QC accuracy. Check nominal level and response.")
            elif typ[f] == "Standard" and (not usable(r) or not r.get("Standard eligible", True)):
                missing("Standard eligibility", f, c, "Excluded or unavailable standard. Inspect the curve.")
            elif r is None or not usable(r):
                missing("Sample availability", f, c, "Missing file, trace or usable response.")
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
        ref = is_refs.get(c, np.nan)
        if np.isfinite(ref) and ref > 0:
            for _, r in g[g["Type"] != "Blank"].iterrows():
                pct = 100 * float(r["Raw response"]) / ref
                rows.append(_row("Internal standard recovery", r["File"], c, pct,
                                 f"{R['is_min']:g}–{R['is_max']:g} %", R["is_min"] <= pct <= R["is_max"]))
        else:
            missing("Internal standard recovery", "", c, "No valid retained reference.")
    # spikes
    if {"Spike of", "Spike added"} <= set(samples.columns):
        sp = samples.dropna(subset=["Spike of"])
        sp = sp[sp["Spike of"].astype(str).str.strip() != ""]
        names = samples["Sample name"].astype(str).str.strip()
        for _, s in sp.iterrows():
            parents = samples.loc[names.eq(str(s["Spike of"]).strip()), "File"]
            added = pd.to_numeric(s["Spike added"], errors="coerce")
            for c in analytes:
                if (len(parents) != 1 or parents.iloc[0] == s["File"] or pd.isna(added)
                        or not np.isfinite(added) or added <= 0):
                    missing("Spike recovery", s["File"], c, "Choose one distinct parent and a positive spike level.")
                    continue
                pair = [by_key.get((file, c)) for file in (s["File"], parents.iloc[0])]
                if not all(usable(row) and row["Found"] and np.isfinite(row["Concentration"]) for row in pair):
                    missing("Spike recovery", s["File"], c, "Both injections need a measured concentration.")
                    continue
                rec = 100 * (pair[0]["Concentration"] - pair[1]["Concentration"]) / added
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
    return pd.DataFrame({"Checked": g.apply(lambda s: s.isin(["pass", "fail"]).sum()),
                         "Unavailable": g.apply(lambda s: (s == "unavailable").sum()),
                         "Failed": g.apply(lambda s: (s == "fail").sum())}).reset_index()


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
    if "Dilution factor" in d:
        q *= pd.to_numeric(d["Dilution factor"], errors="coerce")
    low = ~d["Found"] | d["Flags"].astype(str).str.contains("< LO")
    fill = {"0": 0.0, "LOQ/2": q / 2, "LOQ": q}[below]
    d["Value"] = np.where(low, fill, d["Concentration"])
    for field, minimum in (("Trace points", 3), ("Points in RT window", 2)):
        if field in d:
            d.loc[~d[field].ge(minimum), "Value"] = np.nan
    if "Blank correction status" in d:
        d.loc[d["Blank correction status"].str.startswith("Unavailable", na=False), "Value"] = np.nan
    if "Result status" in d:
        d.loc[d["Result status"].eq("Unavailable"), "Value"] = np.nan
    # Preserve the original scale for like units. Mixed mass/volume units use mg/L.
    factors = {"g/l": 1000., "mg/l": 1., "ug/l": 1e-3, "ng/l": 1e-6, "pg/l": 1e-9}
    records = {}
    for (file, name, group), part in d.groupby(["File", "Sample name", "Group"], sort=False, dropna=False):
        row = records.setdefault(file, {"File": file, "Sample name": name})
        values = part["Value"].astype(float)
        unit = "Unspecified"
        reason = ""
        if "Concentration units" in part:
            raw = part["Concentration units"].fillna("").astype(str).str.strip()
            units = raw.str.lower().str.replace("μ", "u").str.replace("µ", "u").str.replace(" ", "")
            if units.isin(factors).all():
                if units.nunique() == 1:
                    unit = raw.iloc[0]
                else:
                    values = values * units.map(factors)
                    unit = "mg/L"
            else:
                reason = "Check units"
        count = int(np.isfinite(values).sum())
        if count != int(grp.eq(group).sum()) or part["Compound"].duplicated().any():
            reason = reason or "Incomplete"
        row[f"Σ {group}"] = np.nan if reason else float(values.sum())
        row[f"Unit ({group})"] = unit
        row[f"n ({group})"] = count
        row[f"Status ({group})"] = reason or ("Units unspecified" if unit == "Unspecified" else "Complete")
    return pd.DataFrame(records.values())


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
    key = "Injection" if "Injection" in d else "File"
    index = ["Sample name", key] if key in d and d.duplicated(["Sample name", "Compound"]).any() else "Sample name"
    return d.pivot_table(index=index, columns="Compound", values="Mark", aggfunc="first", sort=False)
