"""Missing values and values below the detection/quantification limit.

Two different things, handled differently:
- **Missing** ("no measurement"): empty cells and codes such as NA, n.a., -, missing, not measured. These become
  empty when a file is loaded. Each analysis leaves out the rows it cannot use and says how many.
- **Below the limit** (left-censored, "<0.5", "n.d.", "<LOD", "<LOQ", "BDL"): the value is known to be below a
  limit. These are not missing: they carry information. They are kept as written, so the water-quality and
  ecotoxicology modules can read them, and can be summarised with methods for censored data:
  * ROS, robust regression on order statistics (Helsel & Cohn 1988; Helsel 2012, "Statistics for Censored
    Environmental Data", chapter 6; as in the R package NADA, function ros), with Hirsch-Stedinger plotting positions
    for several detection limits;
  * Kaplan-Meier for left-censored data (Helsel 2012, chapter 6), giving median, percentiles and the mean.
  They can also be converted into numbers for the other modules (LOQ/2, LOQ, 0, missing, or ROS values), always as
  new, clearly named columns.

Filling in missing values (imputation) for multivariate analysis: median, k nearest neighbours, or iterative PCA
(the EM-type algorithm of Josse & Husson 2012/2016, R package missMDA imputePCA, without regularisation). Filled
values are always reported.
"""

import re

import numpy as np
import pandas as pd
from scipy import stats

MISSING_CODES = {"", "na", "n/a", "n.a.", "n.a", "nan", "none", "null", "-", "--", "—", "–", "missing", "#n/a", "#na",
                 "not measured", "n.m.", "not analysed", "not analyzed", "not sampled", "n.s.", "no data", "?"}
CENSORED_WORDS = {"nd", "n.d.", "n.d", "<lod", "<loq", "<dl", "bdl", "<mdl", "not detected", "<rl"}
_NUM = re.compile(r"^[-+]?(\d+([.,]\d*)?|[.,]\d+)([eE][-+]?\d+)?$")


def _is_number(s):
    return bool(_NUM.match(s))


def _to_float(s):
    return float(s.replace(",", ".")) if s.count(",") == 1 and "." not in s else float(s.replace(",", ""))


def clean_codes(df):
    """Replace missing-value codes by empty cells and turn text columns that are then numeric into numbers.
    Below-limit entries ('<0.5', 'n.d.') are left as they are. Returns (DataFrame, {column: cells made empty})."""
    out = df.copy()
    report = {}
    for c in out.columns:
        if out[c].dtype != object and not pd.api.types.is_string_dtype(out[c]):
            continue
        s = out[c].astype("string").str.strip()
        low = s.str.lower()
        miss = low.isin(MISSING_CODES) & s.notna()
        if miss.any():
            report[c] = int(miss.sum())
            out.loc[miss, c] = np.nan
            s = s.mask(miss)
        rest = s.dropna()
        if len(rest) and rest.map(_is_number).all():
            out[c] = s.map(lambda v: _to_float(v) if isinstance(v, str) else np.nan).astype(float)
    return out, report


def censored_flags(series):
    """(value or limit, below-limit flag) for a column; numeric columns have no below-limit entries."""
    if pd.api.types.is_numeric_dtype(series):
        return series.astype(float).to_numpy(), np.zeros(len(series), bool)
    s = series.astype("string").str.strip()
    low = s.str.lower()
    cens = (s.str.match(r"^(<|≤|&lt;)") | low.isin(CENSORED_WORDS)).fillna(False).to_numpy(bool)
    num = pd.to_numeric(s.str.replace(r"^(<|≤|&lt;)\s*", "", regex=True).str.replace(",", ".", regex=False),
                        errors="coerce").to_numpy(float)
    return num, cens


def censored_columns(df, min_numeric=0.5):
    """Text columns that are numbers plus below-limit entries: {column: number below the limit}."""
    out = {}
    for c in df.columns:
        if pd.api.types.is_numeric_dtype(df[c]):
            continue
        v, cens = censored_flags(df[c])
        filled = df[c].notna().to_numpy()
        if cens.any() and filled.sum() and (np.isfinite(v) | cens)[filled].mean() >= min_numeric:
            out[c] = int(cens.sum())
    return out


def overview(df):
    """Per column: type, values, empty cells, % empty, below-limit entries. Also the number of complete rows."""
    cens = censored_columns(df)
    rows = []
    for c in df.columns:
        n_miss = int(df[c].isna().sum())
        kind = "number" if pd.api.types.is_numeric_dtype(df[c]) else ("number with <LOQ" if c in cens else "text")
        rows.append({"Column": c, "Type": kind, "Values": int(df[c].notna().sum()), "Empty": n_miss,
                     "% empty": 100 * n_miss / len(df) if len(df) else 0.0, "Below limit (<LOQ, n.d.)": cens.get(c, 0)})
    return pd.DataFrame(rows), int(df.notna().all(axis=1).sum())


def rows_used(df, cols):
    """Rows complete in `cols`, and a sentence saying how many were left out and why (or '' if none)."""
    cols = list(dict.fromkeys(cols))
    d = df[cols].dropna()
    left = len(df) - len(d)
    if not left:
        return d, ""
    by = df[cols].isna().sum()
    why = ", ".join(f"{c} ({int(n)})" for c, n in by[by > 0].items())
    return d, f"{len(d)} of {len(df)} rows used; {left} left out because of empty cells in: {why}."


# ---------------------------------------------------------------- filling in (imputation)

IMPUTE_METHODS = ["Median of the column", "Nearest neighbours (k = 5)", "Iterative PCA"]


def impute(X, method="Iterative PCA", n_components=2, k=5, max_iter=1000, tol=1e-8):
    """Fill the empty cells of a numeric DataFrame. Returns (filled DataFrame, mask of filled cells)."""
    X = X.astype(float)
    mask = X.isna().to_numpy()
    if not mask.any():
        return X.copy(), mask
    if mask.all(axis=0).any():
        raise ValueError("A column has no values at all: leave it out.")
    A = X.to_numpy()
    if method.startswith("Median"):
        med = np.nanmedian(A, axis=0)
        A = np.where(mask, med, A)
    elif method.startswith("Nearest"):
        from sklearn.impute import KNNImputer
        mu, sd = np.nanmean(A, axis=0), np.nanstd(A, axis=0, ddof=1)
        sd[~np.isfinite(sd) | (sd == 0)] = 1.0
        Z = KNNImputer(n_neighbors=min(k, max(1, len(A) - 1))).fit_transform((A - mu) / sd)
        A = Z * sd + mu
    else:
        A = _iterative_pca(A, mask, n_components, max_iter, tol)
    return pd.DataFrame(A, index=X.index, columns=X.columns), mask


def _iterative_pca(A, mask, ncp, max_iter, tol):
    """EM-type iterative PCA imputation: start from the column means, then repeat (standardise, PCA with ncp
    components, replace the missing cells by the reconstruction) until the filled values stop changing."""
    A = A.copy()
    A[mask] = np.take(np.nanmean(np.where(mask, np.nan, A), axis=0), np.nonzero(mask)[1])
    ncp = max(1, min(ncp, A.shape[1] - 1, A.shape[0] - 1))
    prev = A[mask].copy()
    for _ in range(max_iter):
        mu, sd = A.mean(axis=0), A.std(axis=0, ddof=1)
        sd[sd == 0] = 1.0
        Z = (A - mu) / sd
        U, s, Vt = np.linalg.svd(Z, full_matrices=False)
        R = (U[:, :ncp] * s[:ncp]) @ Vt[:ncp] * sd + mu
        A[mask] = R[mask]
        if np.sum((A[mask] - prev) ** 2) < tol * max(np.sum(prev ** 2), 1e-12):
            break
        prev = A[mask].copy()
    return A


# ---------------------------------------------------------------- below the limit: ROS and Kaplan-Meier

def _plotting_positions(x, cens):
    """Hirsch-Stedinger plotting positions for data with one or several detection limits (Helsel 2012, 6.2)."""
    x, cens = np.asarray(x, float), np.asarray(cens, bool)
    dls = np.unique(x[cens])
    bounds = np.r_[dls, np.inf]
    # exceedance probabilities PE_j of each detection limit, from the highest limit down (pe[m] = 0)
    m = len(dls)
    pe = np.zeros(m + 1)
    for j in range(m - 1, -1, -1):
        upper = bounds[j + 1]
        a = np.sum(~cens & (x >= dls[j]) & (x < upper))
        b = np.sum(~cens & (x < dls[j])) + np.sum(cens & (x <= dls[j]))
        pe[j] = pe[j + 1] + (a / (a + b) if a + b else 0.0) * (1 - pe[j + 1])
    pp = np.full(len(x), np.nan)
    # detects: in each interval between limits (and below the lowest limit), spread evenly
    edges = np.r_[-np.inf, dls, np.inf]
    pe_full = np.r_[1.0, pe]  # probability of exceeding the lower edge of each interval
    for j in range(len(edges) - 1):
        idx = np.nonzero(~cens & (x >= edges[j]) & (x < edges[j + 1]))[0]
        if not len(idx):
            continue
        idx = idx[np.argsort(x[idx], kind="stable")]
        p_lo, p_hi = 1 - pe_full[j], 1 - pe_full[j + 1]
        pp[idx] = p_lo + (p_hi - p_lo) * np.arange(1, len(idx) + 1) / (len(idx) + 1)
    # non-detects at each limit: spread below that limit's plotting position
    for j, dl in enumerate(dls):
        idx = np.nonzero(cens & (x == dl))[0]
        pp[idx] = (1 - pe[j]) * np.arange(1, len(idx) + 1) / (len(idx) + 1)
    return pp


def ros(x, cens, log=True):
    """Robust ROS. x: detected values and, for non-detects, their limit; cens: True for non-detects.
    Returns dict with the imputed full data set and summary statistics (in the original units). Estimates for
    non-detects are capped at their own limit."""
    x, cens = np.asarray(x, float), np.asarray(cens, bool)
    ok = np.isfinite(x)
    x, cens = x[ok], cens[ok]
    n_det = int((~cens).sum())
    if n_det < 3:
        raise ValueError("ROS needs at least 3 detected values.")
    if log and (x <= 0).any():
        raise ValueError("ROS on the log scale needs positive values and limits.")
    pp = _plotting_positions(x, cens)
    q = stats.norm.ppf(pp)
    y = np.log(x) if log else x
    slope, intercept, r, _, _ = stats.linregress(q[~cens], y[~cens])
    full = x.copy()
    imp = intercept + slope * q[cens]
    imp = np.exp(imp) if log else imp
    # an estimate cannot exceed the value's own limit (possible with several limits and few detects between them)
    full[cens] = np.minimum(imp, x[cens])
    return {"values": full, "censored": cens, "n": len(x), "n_censored": int(cens.sum()),
            "mean": float(full.mean()), "sd": float(full.std(ddof=1)), "median": float(np.median(full)),
            "p75": float(np.percentile(full, 75)), "p95": float(np.percentile(full, 95)),
            "slope": float(slope), "intercept": float(intercept), "r": float(r)}


def kaplan_meier(x, cens):
    """Kaplan-Meier estimate for left-censored data (Helsel 2012, 6.3). Returns dict with the distribution
    (value, cumulative probability), the mean (the probability at or below the lowest detected value is placed at
    that value, so the mean is an upper estimate when the lowest values are non-detects), median and percentiles."""
    x, cens = np.asarray(x, float), np.asarray(cens, bool)
    ok = np.isfinite(x)
    x, cens = x[ok], cens[ok]
    det = np.unique(x[~cens])[::-1]  # detected values, highest first
    if not len(det):
        raise ValueError("Kaplan-Meier needs detected values.")
    F, cdf = 1.0, []
    for t in det:
        n_at_risk = np.sum(x <= t)  # observations (detected or limits) at or below t
        d = np.sum(~cens & (x == t))
        cdf.append((t, F))
        F *= 1 - d / n_at_risk
    cdf = cdf[::-1]  # ascending: (t, P(X <= t))
    vals = np.array([c[0] for c in cdf])
    Fv = np.array([c[1] for c in cdf])
    jumps = np.diff(np.r_[0.0, Fv])  # the first jump holds all probability at or below the lowest detect
    mean = float(np.sum(vals * jumps))

    def q(p):
        return float(vals[np.searchsorted(Fv, p - 1e-12)]) if Fv[-1] >= p - 1e-12 else np.nan
    return {"n": len(x), "n_censored": int(cens.sum()), "mean": mean, "median": q(0.5), "p75": q(0.75),
            "p95": q(0.95), "cdf": pd.DataFrame({"Value": vals, "Cumulative probability": Fv})}


CONVERSIONS = ["LOQ/2", "LOQ", "0", "Empty (missing)", "ROS values"]


def convert(series, method="LOQ/2"):
    """Numbers for a column with below-limit entries, for the general modules. ROS values need ≥ 3 detects."""
    v, cens = censored_flags(series)
    out = v.copy()
    if method == "LOQ/2":
        out[cens] = v[cens] / 2
    elif method == "LOQ":
        pass
    elif method == "0":
        out[cens] = 0.0
    elif method.startswith("Empty"):
        out[cens] = np.nan
    else:
        ok = np.isfinite(v)
        r = ros(v[ok], cens[ok])
        out[ok] = r["values"]
    out[cens & ~np.isfinite(v)] = np.nan  # 'n.d.' without a number: no limit known
    return pd.Series(out, index=series.index, dtype=float)


def summary_table(df, cols):
    """ROS and Kaplan-Meier summary (and LOQ/2 substitution for comparison) for columns with below-limit values."""
    rows = []
    for c in cols:
        v, cens = censored_flags(df[c])
        ok = np.isfinite(v)
        v, cens = v[ok], cens[ok]
        row = {"Column": c, "n": int(len(v)), "Below limit": int(cens.sum()),
               "% below": 100 * cens.mean() if len(v) else np.nan}
        try:
            r = ros(v, cens)
            row.update({"ROS mean": r["mean"], "ROS SD": r["sd"], "ROS median": r["median"], "ROS P95": r["p95"]})
        except ValueError as e:
            row["ROS mean"] = np.nan
            row["Note"] = str(e)
        try:
            k = kaplan_meier(v, cens)
            row.update({"KM mean": k["mean"], "KM median": k["median"]})
        except ValueError:
            pass
        sub = np.where(cens, v / 2, v)
        row["LOQ/2 mean (for comparison)"] = float(np.mean(sub)) if len(sub) else np.nan
        if row.get("% below", 0) > 80:
            row["Note"] = "More than 80 % below the limit: report percentages above the limit, not means."
        rows.append(row)
    return pd.DataFrame(rows)
