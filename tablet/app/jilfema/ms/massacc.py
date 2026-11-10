"""Mass accuracy of chromatographic peaks, mass-accuracy reports and recalibration.

- Per peak: the intensity-weighted mean m/z over all scans of the peak (not one scan), the apex-scan m/z, the error
  against the theoretical m/z in ppm, and the spread (intensity-weighted SD, ppm) of the scan-by-scan m/z across the
  peak — a large spread or a trend from front to back points to an interference or a saturated detector.
- Batch report: mean, SD, RMS and the share within ±tolerance per compound and per injection; a linear model of the
  error against m/z, retention time and log10 intensity (which drift is significant).
- Recalibration from known compounds (internal standards, lock mass, confirmed suspects): constant shift, linear in
  m/z, or linear in m/z and RT (per injection or for the whole batch), with the leave-one-out error, applied to any
  measured m/z: m_corrected = m_measured / (1 + ppm_model(m, RT)·1e-6).
"""

import numpy as np
import pandas as pd

MODELS = ["Constant shift (ppm)", "Linear in m/z", "Linear in m/z and RT"]


def ppm(measured, theoretical):
    measured, theoretical = np.asarray(measured, float), np.asarray(theoretical, float)
    return (measured - theoretical) / theoretical * 1e6


def peak_mass(rt, y, mzs, start, end, theoretical=np.nan):
    """Accurate mass of one peak. rt, y: the XIC; mzs: the intensity-weighted m/z of each scan (nan where no ion);
    start, end: peak boundaries. Returns dict with Measured m/z, Apex m/z, Mass error (ppm), m/z spread (ppm),
    m/z trend (ppm) (back half minus front half) and Scans with m/z."""
    out = {"Measured m/z": np.nan, "Apex m/z": np.nan, "Mass error (ppm)": np.nan, "m/z spread (ppm)": np.nan,
           "m/z trend (ppm)": np.nan, "Scans with m/z": 0}
    rt, y, mzs = (np.asarray(a, float) for a in (rt, y, mzs))
    if not (np.isfinite(start) and np.isfinite(end)) or len(rt) == 0 or len(mzs) != len(rt):
        return out
    m = (rt >= start) & (rt <= end) & np.isfinite(mzs) & (y > 0)
    if not m.any():
        return out
    w, v, t = y[m], mzs[m], rt[m]
    mean = float(np.sum(w * v) / np.sum(w))
    apex = float(v[np.argmax(w)])
    out.update({"Measured m/z": mean, "Apex m/z": apex, "Scans with m/z": int(m.sum())})
    if m.sum() >= 2:
        sd = float(np.sqrt(np.sum(w * (v - mean) ** 2) / np.sum(w)))
        out["m/z spread (ppm)"] = sd / mean * 1e6
        tr = t[np.argmax(w)]
        front, back = t < tr, t > tr
        if front.any() and back.any():
            mf = np.sum(w[front] * v[front]) / np.sum(w[front])
            mb = np.sum(w[back] * v[back]) / np.sum(w[back])
            out["m/z trend (ppm)"] = float((mb - mf) / mean * 1e6)
    if np.isfinite(theoretical) and theoretical > 0:
        out["Mass error (ppm)"] = float((mean - theoretical) / theoretical * 1e6)
    return out


def scan_errors(rt, y, mzs, start, end, theoretical):
    """Scan-by-scan (RT, intensity, ppm error) inside the peak, for a plot of the error across the peak."""
    rt, y, mzs = (np.asarray(a, float) for a in (rt, y, mzs))
    m = (rt >= start) & (rt <= end) & np.isfinite(mzs) & (y > 0)
    return pd.DataFrame({"RT": rt[m], "Intensity": y[m], "Error (ppm)": ppm(mzs[m], theoretical)})


def summary(table, by="Compound", col="Mass error (ppm)", tol=5.0):
    """Mean, SD, RMS, min, max and % within ±tol of the mass error per group (compound or file)."""
    d = table.dropna(subset=[col])
    if d.empty:
        return pd.DataFrame()

    def agg(g):
        e = g[col].to_numpy(float)
        return pd.Series({"n": len(e), "Mean (ppm)": e.mean(), "SD (ppm)": e.std(ddof=1) if len(e) > 1 else np.nan,
                          "RMS (ppm)": np.sqrt(np.mean(e ** 2)), "Min (ppm)": e.min(), "Max (ppm)": e.max(),
                          f"Within ±{tol:g} ppm (%)": 100 * np.mean(np.abs(e) <= tol)})
    out = [agg(g).rename(k) for k, g in d.groupby(by, sort=False)]
    res = pd.DataFrame(out)
    res.index.name = by
    return res.reset_index()


def overall(table, col="Mass error (ppm)", tol=5.0):
    e = table[col].dropna().to_numpy(float)
    if not len(e):
        return {}
    return {"Peaks": len(e), "Mean (ppm)": float(e.mean()), "SD (ppm)": float(e.std(ddof=1)) if len(e) > 1 else np.nan,
            "RMS (ppm)": float(np.sqrt(np.mean(e ** 2))), "Median |error| (ppm)": float(np.median(np.abs(e))),
            f"Within ±{tol:g} ppm (%)": float(100 * np.mean(np.abs(e) <= tol))}


def drift(table, col="Mass error (ppm)"):
    """Linear model error ~ m/z + RT + log10(intensity) (ordinary least squares): coefficient, SE, p per term, and
    R². Shows whether the error depends on mass (calibration slope), time (drift) or intensity (detector)."""
    import statsmodels.api as sm
    need = [col, "m/z", "RT", "Height"]
    d = table.dropna(subset=[c for c in need if c in table]).copy()
    d = d[d["Height"] > 0] if "Height" in d else d
    if len(d) < 6:
        return None
    X = pd.DataFrame({"m/z (per 100)": d["m/z"] / 100, "RT (min)": d["RT"],
                      "log10 intensity": np.log10(d["Height"].astype(float))})
    X = X.loc[:, X.std() > 0]
    if X.empty:
        return None
    fit = sm.OLS(d[col].astype(float), sm.add_constant(X)).fit()
    tab = pd.DataFrame({"Coefficient (ppm)": fit.params, "SE": fit.bse, "p": fit.pvalues})
    tab.index.name = "Term"
    return {"table": tab.reset_index(), "r2": float(fit.rsquared), "n": int(fit.nobs)}


def _design(mz, rt, model):
    mz, rt = np.asarray(mz, float), np.asarray(rt, float)
    cols = [np.ones_like(mz)]
    if model in MODELS[1:]:
        cols.append(mz / 1000)
    if model == MODELS[2]:
        cols.append(rt / 10)
    return np.column_stack(cols)


def fit_recalibration(measured, theoretical, rt=None, model=MODELS[1], robust=True):
    """Error model (ppm) from reference ions. Returns dict(model, coef, n, rmse_before, rmse_after, loo_rmse, used)
    or raises ValueError when there are too few references (constant 1, linear 3, with RT 4)."""
    measured, theoretical = np.asarray(measured, float), np.asarray(theoretical, float)
    rt = np.zeros_like(measured) if rt is None else np.asarray(rt, float)
    ok = np.isfinite(measured) & np.isfinite(theoretical) & np.isfinite(rt)
    measured, theoretical, rt = measured[ok], theoretical[ok], rt[ok]
    need = {MODELS[0]: 1, MODELS[1]: 3, MODELS[2]: 4}[model]
    if len(measured) < need:
        raise ValueError(f"'{model}' needs at least {need} reference ions with a measured m/z ({len(measured)} found).")
    e = ppm(measured, theoretical)
    X = _design(theoretical, rt, model)
    used = np.ones(len(e), bool)
    for _ in range(3 if robust else 1):  # drop references > 3 robust SD from the model (wrong peak, interference)
        coef, *_ = np.linalg.lstsq(X[used], e[used], rcond=None)
        r = e - X @ coef
        s = 1.4826 * np.median(np.abs(r[used] - np.median(r[used]))) or np.std(r[used]) or 1.0
        new = np.abs(r) <= max(3 * s, 0.5)
        if new.sum() < need or (new == used).all():
            break
        used = new
    coef, *_ = np.linalg.lstsq(X[used], e[used], rcond=None)
    after = e[used] - X[used] @ coef
    loo = []
    idx = np.nonzero(used)[0]
    if len(idx) > need:
        for k in idx:
            keep = used.copy()
            keep[k] = False
            c, *_ = np.linalg.lstsq(X[keep], e[keep], rcond=None)
            loo.append(e[k] - X[k] @ c)
    return {"model": model, "coef": coef.tolist(), "n": int(used.sum()), "dropped": int((~used).sum()),
            "rmse_before": float(np.sqrt(np.mean(e[used] ** 2))), "rmse_after": float(np.sqrt(np.mean(after ** 2))),
            "loo_rmse": float(np.sqrt(np.mean(np.square(loo)))) if loo else np.nan, "used": used.tolist()}


def predicted_error(fit, mz, rt=None):
    mz = np.asarray(mz, float)
    rt = np.zeros_like(mz) if rt is None else np.asarray(rt, float)
    return _design(mz, rt, fit["model"]) @ np.asarray(fit["coef"], float)


def apply(fit, mz, rt=None):
    """Recalibrated m/z (the measured m/z corrected by the error model)."""
    mz = np.asarray(mz, float)
    return mz / (1 + predicted_error(fit, mz, rt) * 1e-6)


def recalibrate_table(table, fit, mz_col="mz", rt_col="rt"):
    """Copy of a feature table with corrected m/z (the original kept as 'mz (measured)')."""
    out = table.copy()
    out[mz_col + " (measured)"] = out[mz_col]
    out[mz_col] = apply(fit, out[mz_col].to_numpy(float), out[rt_col].to_numpy(float) if rt_col in out else None)
    return out


def references_from_features(table, compounds, polarity="positive", ppm_window=20.0, rt_tol=0.2):
    """Reference ions for recalibration from a feature table (mz, rt) and a list of known compounds (Name, Formula or
    Mass, optional RT): the nearest feature within ±ppm_window (and ±rt_tol when the RT is known) to each
    compound's [M+H]+ / [M-H]- ion. Returns DataFrame Name, Theoretical m/z, Measured m/z, RT, Error (ppm)."""
    from jilfema.ms import chem
    ad = chem.ADDUCTS["[M+H]+" if polarity == "positive" else "[M-H]-"]
    rows = []
    mz, rt = table["mz"].to_numpy(float), table["rt"].to_numpy(float)
    for _, c in compounds.iterrows():
        mass = c.get("Mass", np.nan)
        if not np.isfinite(pd.to_numeric(mass, errors="coerce")):
            f = c.get("Formula", "")
            if not isinstance(f, str) or not f:
                continue
            mass = chem.monoisotopic_mass(chem.parse_formula(f))
        theo = ad.mz(float(mass))
        e = ppm(mz, theo)
        ok = np.abs(e) <= ppm_window
        crt = pd.to_numeric(c.get("RT", np.nan), errors="coerce")
        if np.isfinite(crt):
            ok &= np.abs(rt - crt) <= rt_tol
        if not ok.any():
            continue
        j = np.nonzero(ok)[0][np.argmin(np.abs(e[ok]))]
        rows.append({"Name": c.get("Name", ""), "Theoretical m/z": theo, "Measured m/z": mz[j], "RT": rt[j],
                     "Error (ppm)": e[j]})
    return pd.DataFrame(rows, columns=["Name", "Theoretical m/z", "Measured m/z", "RT", "Error (ppm)"])


def figures(table, col="Mass error (ppm)", tol=5.0, by_file=True):
    """Plotly figures: error vs m/z, vs RT, vs intensity, and per injection (box)."""
    import plotly.express as px
    d = table.dropna(subset=[col]).copy()
    figs = {}
    if d.empty:
        return figs
    hover = [c for c in ("Compound", "File") if c in d]
    for x, title, logx in (("m/z", "Error vs m/z", False), ("RT", "Error vs retention time", False),
                           ("Height", "Error vs intensity", True)):
        if x in d:
            f = px.scatter(d, x=x, y=col, color="Compound" if "Compound" in d and d["Compound"].nunique() <= 30
                           else None, hover_data=hover, log_x=logx, title=title, template="plotly_white")
            for s in (-tol, 0, tol):
                f.add_hline(y=s, line_dash="dot" if s else "solid", line_color="#999" if s else "#555")
            f.update_layout(height=360, showlegend=False)
            figs[title] = f
    if by_file and "File" in d:
        f = px.box(d, x="File", y=col, points="outliers", title="Error per injection (drift over the batch)",
                   template="plotly_white")
        for s in (-tol, tol):
            f.add_hline(y=s, line_dash="dot", line_color="#999")
        f.update_layout(height=380, xaxis_tickangle=-60)
        figs["Per injection"] = f
    return figs
