"""Method comparison and equivalence (as the R packages mcr and TOSTER; CLSI EP09-A3).

- Passing–Bablok regression (Passing & Bablok 1983, J. Clin. Chem. Clin. Biochem. 21:709): slope = shifted median of
  all pairwise slopes, intercept = median of y − b·x; robust, no assumption on the error distribution; 95 % CIs
  from the rank formula; linearity checked by the cusum test (Passing & Bablok 1983).
- Deming regression (Linnet 1990): errors in both methods with ratio λ of their variances (1 = equal); CIs by
  jackknife.
- Ordinary least squares, for reference.
- Bland–Altman (1986): mean difference (bias) with 95 % CI, limits of agreement ± 1.96 SD with their CIs, in units
  or %.
- TOST equivalence (Schuirmann 1987): two one-sided t-tests whether the mean difference (paired) lies within ±Δ.
"""

import numpy as np
from scipy import stats


def passing_bablok(x, y, alpha=0.05):
    x, y = np.asarray(x, float), np.asarray(y, float)
    ok = np.isfinite(x) & np.isfinite(y)
    x, y = x[ok], y[ok]
    n = len(x)
    if n < 5:
        raise ValueError("Passing–Bablok needs at least 5 pairs.")
    i, j = np.triu_indices(n, 1)
    dx, dy = x[j] - x[i], y[j] - y[i]
    keep = ~((dx == 0) & (dy == 0))
    dx, dy = dx[keep], dy[keep]
    with np.errstate(divide="ignore", invalid="ignore"):
        s = np.where(dx != 0, dy / dx, np.sign(dy) * np.inf)
    s = s[s != -1]  # slopes of exactly −1 are excluded
    s = np.sort(s)
    N = len(s)
    K = int(np.sum(s < -1))
    if N < 2:
        raise ValueError("Passing–Bablok needs pairs with different values.")
    clip = lambda k: int(min(max(k, 0), N - 1))  # noqa: E731 - many ties can push the shifted median off the end
    if N % 2:
        b = s[clip((N + 1) // 2 + K - 1)]
    else:
        b = 0.5 * (s[clip(N // 2 + K - 1)] + s[clip(N // 2 + K)])
    if not np.isfinite(b):
        raise ValueError("Passing–Bablok slope is undefined for these data (too many tied values).")
    a = float(np.median(y - b * x))
    w = stats.norm.ppf(1 - alpha / 2) * np.sqrt(n * (n - 1) * (2 * n + 5) / 18)
    m1 = int(round((N - w) / 2))
    m2 = N - m1 + 1
    lo_b, hi_b = s[clip(m1 + K - 1)], s[clip(m2 + K - 1)]
    lo_a, hi_a = float(np.median(y - hi_b * x)), float(np.median(y - lo_b * x))
    # cusum linearity test
    r = y - a - b * x
    rank = np.argsort(np.argsort((y + x / b - a / b) / np.sqrt(1 + 1 / b ** 2) if b else x))
    sign = np.sign(r)[np.argsort(rank)]
    lpos, lneg = int(np.sum(sign > 0)), int(np.sum(sign < 0))
    score = np.where(sign > 0, np.sqrt(lneg / max(lpos, 1)), np.where(sign < 0, -np.sqrt(lpos / max(lneg, 1)), 0))
    h = float(np.max(np.abs(np.cumsum(score))) / np.sqrt(lneg + 1))
    p_lin = float(np.clip(2 * np.sum([(-1) ** (k - 1) * np.exp(-2 * k * k * h * h) for k in range(1, 100)]), 0, 1))
    return {"method": "Passing–Bablok", "slope": float(b), "intercept": a, "slope CI": (float(lo_b), float(hi_b)),
            "intercept CI": (lo_a, hi_a), "n": n, "cusum p (linearity)": p_lin}


def deming(x, y, lam=1.0, alpha=0.05):
    x, y = np.asarray(x, float), np.asarray(y, float)
    ok = np.isfinite(x) & np.isfinite(y)
    x, y = x[ok], y[ok]
    n = len(x)
    if n < 4:
        raise ValueError("Deming regression needs at least 4 pairs.")

    def fit(xx, yy):
        mx, my = xx.mean(), yy.mean()
        sxx, syy, sxy = np.sum((xx - mx) ** 2), np.sum((yy - my) ** 2), np.sum((xx - mx) * (yy - my))
        b = (syy - lam * sxx + np.sqrt((syy - lam * sxx) ** 2 + 4 * lam * sxy ** 2)) / (2 * sxy)
        return b, my - b * mx
    b, a = fit(x, y)
    jb, ja = [], []
    for k in range(n):
        m = np.arange(n) != k
        bb, aa = fit(x[m], y[m])
        jb.append(bb)
        ja.append(aa)
    jb, ja = np.array(jb), np.array(ja)
    se_b = np.sqrt((n - 1) / n * np.sum((jb - jb.mean()) ** 2))
    se_a = np.sqrt((n - 1) / n * np.sum((ja - ja.mean()) ** 2))
    t = stats.t.ppf(1 - alpha / 2, n - 2)
    return {"method": f"Deming (λ = {lam:g})", "slope": float(b), "intercept": float(a),
            "slope CI": (float(b - t * se_b), float(b + t * se_b)),
            "intercept CI": (float(a - t * se_a), float(a + t * se_a)), "n": n}


def ols(x, y, alpha=0.05):
    r = stats.linregress(x, y)
    n = len(np.asarray(x))
    t = stats.t.ppf(1 - alpha / 2, n - 2)
    return {"method": "Ordinary least squares", "slope": float(r.slope), "intercept": float(r.intercept),
            "slope CI": (r.slope - t * r.stderr, r.slope + t * r.stderr),
            "intercept CI": (r.intercept - t * r.intercept_stderr, r.intercept + t * r.intercept_stderr), "n": n,
            "r": float(r.rvalue)}


def bland_altman(x, y, percent=False, alpha=0.05):
    x, y = np.asarray(x, float), np.asarray(y, float)
    ok = np.isfinite(x) & np.isfinite(y)
    x, y = x[ok], y[ok]
    mean = (x + y) / 2
    d = (y - x) / mean * 100 if percent else y - x
    n = len(d)
    bias, sd = float(d.mean()), float(d.std(ddof=1))
    t = stats.t.ppf(1 - alpha / 2, n - 1)
    se_b = sd / np.sqrt(n)
    se_l = sd * np.sqrt(3 / n)  # Bland & Altman 1986
    lo, hi = bias - 1.96 * sd, bias + 1.96 * sd
    return {"mean": mean, "diff": d, "bias": bias, "bias CI": (bias - t * se_b, bias + t * se_b), "sd": sd,
            "lower LoA": lo, "upper LoA": hi, "lower LoA CI": (lo - t * se_l, lo + t * se_l),
            "upper LoA CI": (hi - t * se_l, hi + t * se_l), "n": n, "percent": percent,
            "within LoA (%)": float(100 * np.mean((d >= lo) & (d <= hi)))}


def tost(x, y, delta, percent=False, alpha=0.05):
    """Paired TOST: equivalence when the mean difference (y − x, or in % of the mean) lies within ±delta."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    ok = np.isfinite(x) & np.isfinite(y)
    x, y = x[ok], y[ok]
    d = (y - x) / ((x + y) / 2) * 100 if percent else y - x
    n = len(d)
    m, se = d.mean(), d.std(ddof=1) / np.sqrt(n)
    t_lo = (m + delta) / se
    t_hi = (m - delta) / se
    p_lo = stats.t.sf(t_lo, n - 1)
    p_hi = stats.t.cdf(t_hi, n - 1)
    ci = stats.t.ppf(1 - alpha, n - 1) * se
    return {"mean difference": float(m), "90 % CI": (float(m - ci), float(m + ci)), "p (lower)": float(p_lo),
            "p (upper)": float(p_hi), "p (TOST)": float(max(p_lo, p_hi)), "equivalent": bool(max(p_lo, p_hi) < alpha),
            "delta": delta, "n": n}
