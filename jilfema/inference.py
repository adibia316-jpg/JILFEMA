# Copyright (c) 2026 Adibia .U. Nathan. All rights reserved.
"""Explicit effect estimates, unequal-variance comparisons and multiplicity control."""

import itertools
import numpy as np
import pandas as pd
from scipy import stats
from scipy.special import gammaln
from statsmodels.stats.multitest import multipletests

ADJUSTMENTS = {"Holm (family-wise)": "holm", "Benjamini–Hochberg (FDR)": "fdr_bh", "None": None}


def sample(x):
    x = np.asarray(x, float)
    if x.ndim != 1 or len(x) < 2 or not np.isfinite(x).all():
        raise ValueError("Use at least two finite observations in each sample.")
    return x


def adjust(values, method="Holm (family-wise)"):
    p = np.asarray(values, float)
    out = np.full_like(p, np.nan)
    ok = np.isfinite(p)
    if method not in ADJUSTMENTS:
        raise ValueError("Choose Holm, BH or no adjustment.")
    if ((p[ok] < 0) | (p[ok] > 1)).any():
        raise ValueError("p-values must lie in [0, 1].")
    out[ok] = (
        multipletests(p[ok], method=ADJUSTMENTS[method])[1] if ok.any() and ADJUSTMENTS[method] else p[ok]
    )
    return out


def difference(a, b, equal=False, alpha=0.05):
    a, b = sample(a), sample(b)
    na, nb = len(a), len(b)
    va, vb = a.var(ddof=1), b.var(ddof=1)
    pooled = ((na - 1) * va + (nb - 1) * vb) / (na + nb - 2)
    variance = pooled * (1 / na + 1 / nb) if equal else va / na + vb / nb
    df = (
        na + nb - 2
        if equal
        else variance**2 / ((va / na) ** 2 / (na - 1) + (vb / nb) ** 2 / (nb - 1))
        if variance > 0
        else np.nan
    )
    se = np.sqrt(variance)
    mean = a.mean() - b.mean()
    half = stats.t.ppf(1 - alpha / 2, df) * se
    correction = np.exp(
        gammaln((na + nb - 2) / 2) - 0.5 * np.log((na + nb - 2) / 2) - gammaln((na + nb - 3) / 2)
    )
    return {
        "Mean difference (1 − 2)": mean,
        "SE": se,
        "df": df,
        "CI low": mean - half,
        "CI high": mean + half,
        "Hedges g (pooled SD)": correction * mean / np.sqrt(pooled) if pooled > 0 else np.nan,
    }


def reference_bias(values, reference, uncertainty, coverage=1.0, alpha=0.05):
    x = sample(values)
    if not np.isfinite([reference, uncertainty, coverage]).all() or uncertainty < 0 or coverage <= 0:
        raise ValueError(
            "Supply a finite reference, nonnegative certificate uncertainty and positive coverage factor."
        )
    u_mean = x.std(ddof=1) / np.sqrt(len(x))
    u_ref = uncertainty / coverage
    combined = np.hypot(u_mean, u_ref)
    bias = x.mean() - reference
    # ERM Application Note 1 uses k=2. Do not relabel this as an exact t-test p-value.
    return {
        "Bias": bias,
        "u(mean)": u_mean,
        "u(reference)": u_ref,
        "Combined u": combined,
        "Comparison limit (2·combined u)": 2 * combined,
        "Bias exceeds comparison limit": bool(abs(bias) > 2 * combined),
    }


def tost(a, b, margin, paired=False, alpha=0.05):
    a, b = sample(a), sample(b)
    if not np.isfinite(margin) or margin <= 0:
        raise ValueError(
            "Specify a positive equivalence margin in measurement units before inspecting results."
        )
    if paired:
        if a.shape != b.shape:
            raise ValueError("Paired samples must have matching rows.")
        d = a - b
        delta = d.mean()
        se = d.std(ddof=1) / np.sqrt(len(d))
        df = len(d) - 1
    else:
        result = difference(a, b, alpha=alpha)
        delta = result["Mean difference (1 − 2)"]
        se = result["SE"]
        df = result["df"]
    if not np.isfinite(se) or se <= 0:
        raise ValueError("TOST requires an estimable positive standard error.")
    p = max(stats.t.sf((delta + margin) / se, df), stats.t.cdf((delta - margin) / se, df))
    half = stats.t.ppf(1 - alpha, df) * se
    return {
        "Variance model": "Paired differences" if paired else "Welch",
        "Mean difference": delta,
        "p (TOST)": p,
        "Equivalence CI low": delta - half,
        "Equivalence CI high": delta + half,
        "Margin ±": margin,
        "df": df,
        "Equivalent": bool(p < alpha),
    }


def games_howell(groups, alpha=0.05):
    groups = {str(k): sample(v) for k, v in groups.items()}
    if len(groups) < 2:
        raise ValueError("Choose at least two groups.")
    rows = []
    k = len(groups)
    for (name, a), (other, b) in itertools.combinations(groups.items(), 2):
        estimate = difference(a, b)
        se = estimate["SE"]
        df = estimate["df"]
        delta = estimate["Mean difference (1 − 2)"]
        q = np.sqrt(2) * abs(delta) / se if se > 0 else np.nan
        critical = stats.studentized_range.ppf(1 - alpha, k, df) / np.sqrt(2) * se
        rows.append(
            {
                "Group 1": name,
                "Group 2": other,
                "Difference": delta,
                "df": df,
                "CI low": delta - critical,
                "CI high": delta + critical,
                "Adjusted p": stats.studentized_range.sf(q, k, df),
            }
        )
    return pd.DataFrame(rows)


def dunn(groups, method="Holm (family-wise)"):
    groups = {str(k): sample(v) for k, v in groups.items()}
    values = np.concatenate(list(groups.values()))
    n = len(values)
    rank = stats.rankdata(values)
    _, ties = np.unique(values, return_counts=True)
    variance = n * (n + 1) / 12 - np.sum(ties**3 - ties) / (12 * (n - 1))
    means = {}
    pos = 0
    for name, g in groups.items():
        means[name] = rank[pos : pos + len(g)].mean()
        pos += len(g)
    rows = []
    for a, b in itertools.combinations(groups, 2):
        se = np.sqrt(variance * (1 / len(groups[a]) + 1 / len(groups[b])))
        z = (means[a] - means[b]) / se if se > 0 else np.nan
        rows.append({"Group 1": a, "Group 2": b, "z": z, "Raw p": 2 * stats.norm.sf(abs(z))})
    out = pd.DataFrame(rows)
    if len(out):
        out["Adjusted p"] = adjust(out["Raw p"], method)
    return out


def rank_effect(a, b, paired=False):
    a, b = sample(a), sample(b)
    if paired:
        if a.shape != b.shape:
            raise ValueError("Paired samples must have matching rows.")
        d = a - b
        nonzero = d[d != 0]
        ranks = stats.rankdata(abs(nonzero))
        effect = np.sum(np.sign(nonzero) * ranks) / ranks.sum() if len(nonzero) else 0.0
        # Hodges–Lehmann one-sample pseudo-median: Walsh averages, including diagonal.
        if len(d) > 1500:
            raise ValueError("Exact Walsh averages limited to 1500 paired differences.")
        i, j = np.triu_indices(len(d))
        shift = np.median((d[i] + d[j]) / 2)
    else:
        if len(a) * len(b) > 2_000_000:
            raise ValueError("Exact pairwise shifts limited to two million pairs.")
        shift = np.median(a[:, None] - b[None, :])
        effect = 2 * stats.mannwhitneyu(a, b).statistic / (len(a) * len(b)) - 1
    return {"Hodges–Lehmann shift (1 − 2)": shift, "Rank-biserial r (positive: group 1 higher)": effect}


def anderson_normal_statistic(values):
    """Normal Anderson–Darling A² with fitted mean and sample SD (no p-value claim)."""
    x = sample(values)
    if x.std(ddof=1) == 0:
        return np.nan
    z = (np.sort(x) - x.mean()) / x.std(ddof=1)
    i = np.arange(1, len(x) + 1)
    return float(-len(x) - np.mean((2 * i - 1) * (stats.norm.logcdf(z) + stats.norm.logsf(z[::-1]))))


def dunnett(groups, control, alpha=0.05):
    """Normal equal-variance treatment/control contrasts via SciPy's Dunnett test."""
    if control not in groups or len(groups) < 2:
        raise ValueError("Choose a control and at least one treatment group.")
    labels = [label for label in groups if label != control]
    samples = [sample(groups[label]) for label in labels]
    result = stats.dunnett(
        *samples, control=sample(groups[control]), alternative="two-sided", rng=np.random.default_rng(42)
    )
    interval = result.confidence_interval(confidence_level=1 - alpha)
    return pd.DataFrame(
        {
            "Treatment": labels,
            "Control": str(control),
            "Difference (treatment − control)": [np.mean(x) - np.mean(groups[control]) for x in samples],
            "Statistic": result.statistic,
            "Adjusted p": result.pvalue,
            "CI low": interval.low,
            "CI high": interval.high,
        }
    )
