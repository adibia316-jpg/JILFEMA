"""Ecotoxicology calculations: dose-response (ECx), NOEC/LOEC, species sensitivity distributions (HC5),
PNEC by assessment factors, risk quotients for single substances and mixtures, and EU WFD EQS compliance.

References
- OECD (2006) Current approaches in the statistical analysis of ecotoxicity data, Series on Testing and
  Assessment No. 54 (dose-response models, Dunnett, Fisher, heterogeneity factor, MDD).
- Ritz C. et al. (2015) Dose-response analysis using R. PLoS ONE 10:e0146021 (log-logistic/Weibull models).
- ECHA (2008) Guidance on information requirements and CSA, Chapter R.10 (assessment factors, Tables R.10-4/5).
- EC (2018) WFD CIS Guidance Document No. 27, updated: deriving EQS (AA-QS, MAC-QS, SSD with AF 1–5).
- Aldenberg T. & Jaworska J.S. (2000) Ecotoxicol. Environ. Saf. 46:1–18 (HC5 confidence limits, log-normal).
- Hernando M.D. et al. (2006) Talanta 69:334–342 (RQ classes 0.1 and 1).
- Backhaus T. & Faust M. (2012) Environ. Sci. Technol. 46:2564–2573 (sum of RQs and sum of toxic units).
- Price P.S. & Han X. (2011) Int. J. Environ. Res. Public Health 8:4196 (maximum cumulative ratio, MCR).
- Directive 2008/105/EC as amended by 2013/39/EU, Annex I (EQS); Directive 2009/90/EC Art. 4–5 (LOQ rules).
"""

import os
import re

import numpy as np
import pandas as pd
from scipy import optimize, special, stats

# ---------------------------------------------------------------- dose-response models
# Every model is written as y = d + (c - d) * F(x), with F the fraction of the full effect (0 at the control,
# 1 at very high concentrations), F = G(b * (ln x - ln e)) and G a standard distribution function.
# d is the control level and c the level at very high concentration, so the same formulas work for responses
# that fall (growth, reproduction) and rise (mortality, % inhibition). ECx is where F = x/100.

MODELS = {
    "Log-logistic": (special.expit, lambda q: np.log(q / (1 - q))),
    "Log-normal (probit)": (stats.norm.cdf, stats.norm.ppf),
    "Weibull type 1": (lambda z: -np.expm1(-np.exp(z)), lambda q: np.log(-np.log1p(-q))),
    "Weibull type 2": (lambda z: np.exp(-np.exp(-z)), lambda q: -np.log(-np.log(q))),
}

PARAMS = ["b (slope)", "e", "c (high-conc. level)", "d (control level)"]


def fraction_affected(x, b, le, model):
    x = np.asarray(x, float)
    with np.errstate(divide="ignore", invalid="ignore"):
        z = b * (np.log(np.where(x > 0, x, np.nan)) - le)
    z = np.where(x > 0, z, -np.inf)
    return MODELS[model][0](z)


def ecx_log(theta, model, x):
    """ln ECx and its gradient with respect to (b, ln e)."""
    q = MODELS[model][1](x / 100.0)
    b, le = theta[0], theta[1]
    return le + q / b, np.array([-q / b ** 2, 1.0, 0.0, 0.0])


def _num_jac(fun, p, eps=1e-6):
    p = np.asarray(p, float)
    f0 = fun(p)
    J = np.empty((f0.size, p.size))
    for i in range(p.size):
        h = eps * max(1.0, abs(p[i]))
        dp = np.zeros_like(p)
        dp[i] = h
        J[:, i] = (fun(p + dp) - fun(p - dp)) / (2 * h)
    return J


def _num_hess(fun, p, h=1e-4):
    """Central-difference Hessian of a scalar function."""
    p = np.asarray(p, float)
    n = p.size
    H = np.empty((n, n))
    step = h * np.maximum(1.0, np.abs(p))
    for i in range(n):
        for j in range(i, n):
            ei, ej = np.zeros(n), np.zeros(n)
            ei[i], ej[j] = step[i], step[j]
            H[i, j] = H[j, i] = (fun(p + ei + ej) - fun(p + ei - ej) - fun(p - ei + ej) + fun(p - ei - ej)) / (
                4 * step[i] * step[j])
    return H


class DoseResponseFit:
    """Fitted model. theta = (b, ln e, c, d); free = which of them were estimated."""

    def __init__(self, model, kind, theta, free, cov, x, y, n=None, rss=None, loglik=None, df=None,
                 heterogeneity=1.0, gof_p=np.nan, lof_p=np.nan, success=True):
        self.model, self.kind, self.theta, self.free = model, kind, np.asarray(theta, float), np.asarray(free, bool)
        self.cov, self.x, self.y, self.n = cov, np.asarray(x, float), np.asarray(y, float), n
        self.rss, self.loglik, self.df = rss, loglik, df
        self.heterogeneity, self.gof_p, self.lof_p, self.success = heterogeneity, gof_p, lof_p, success

    @property
    def k(self):
        return int(self.free.sum())

    @property
    def aic(self):
        return -2 * self.loglik + 2 * (self.k + (self.kind == "continuous"))

    def predict(self, x, theta=None):
        b, le, c, d = self.theta if theta is None else theta
        return d + (c - d) * fraction_affected(x, b, le, self.model)

    def crit(self, level=0.95):
        """t quantile for continuous data or quantal data with extra variance, else normal quantile."""
        if self.kind == "continuous" or self.heterogeneity > 1:
            return stats.t.ppf(0.5 + level / 2, max(self.df, 1))
        return stats.norm.ppf(0.5 + level / 2)

    def ecx(self, x, level=0.95, scale="log"):
        """ECx with a delta-method confidence interval: on the log scale (asymmetric, always positive) or on the
        linear scale as R drc reports it by default. Returns (estimate, low, high, SE of the estimate)."""
        lx, g = ecx_log(self.theta, self.model, x)
        variance = float(g @ self.cov @ g)
        se = float(np.sqrt(variance)) if np.isfinite(variance) and variance >= 0 else np.nan
        t = self.crit(level)
        est = np.exp(lx)
        if scale == "linear":
            return est, est - t * est * se, est + t * est * se, est * se
        with np.errstate(over="ignore"):  # a badly determined ECx gives an infinite upper limit
            return est, np.exp(lx - t * se), np.exp(lx + t * se), est * se

    def band(self, xs, level=0.95):
        """Pointwise confidence band of the fitted curve (delta method)."""
        J = _num_jac(lambda p: self.predict(xs, p), self.theta)
        variance = np.einsum("ij,jk,ik->i", J, self.cov, J)
        se = np.sqrt(np.where(variance >= 0, variance, np.nan))
        mid = self.predict(xs)
        t = self.crit(level)
        return mid - t * se, mid + t * se

    def param_table(self):
        variance = np.diag(self.cov)
        se = np.sqrt(np.where(variance >= 0, variance, np.nan))
        rows = []
        for i, name in enumerate(PARAMS):
            est, s = self.theta[i], se[i]
            if i == 1:  # report e on the original scale
                est, s = np.exp(est), np.exp(est) * s
            rows.append({"Parameter": name, "Estimate": est, "SE": s if self.free[i] else np.nan,
                         "Fixed": not self.free[i]})
        return pd.DataFrame(rows)


def _start_values(x, y, w=None):
    """Control level, high-concentration level and a rough EC50 from (weighted) group means."""
    d = pd.DataFrame({"x": x, "y": y, "w": 1.0 if w is None else w})
    g = d.groupby("x").apply(lambda s: np.average(s["y"], weights=s["w"]), include_groups=False).sort_index()
    d0, c0 = g.iloc[0], g.iloc[-1]
    pos = g[g.index > 0]
    mid = (d0 + c0) / 2
    le0 = np.log(pos.index.to_numpy()).mean() if len(pos) else 0.0
    for (x1, y1), (x2, y2) in zip(pos.items(), list(pos.items())[1:]):
        if (y1 - mid) * (y2 - mid) <= 0 and y1 != y2:
            le0 = np.log(x1) + (mid - y1) / (y2 - y1) * (np.log(x2) - np.log(x1))
            break
    return d0, c0, le0


def _lof_p(x, y, rss, k):
    """Lack-of-fit F test against the one-way ANOVA (needs replicates)."""
    d = pd.DataFrame({"x": x, "y": y})
    sspe = ((d["y"] - d.groupby("x")["y"].transform("mean")) ** 2).sum()
    df_pe, df_lof = len(d) - d["x"].nunique(), d["x"].nunique() - k
    if df_pe <= 0 or df_lof <= 0 or sspe <= 0:
        return np.nan
    return float(stats.f.sf(((rss - sspe) / df_lof) / (sspe / df_pe), df_lof, df_pe))


def _dose_inputs(model, *arrays):
    if model not in MODELS:
        raise ValueError("Choose a supported dose-response model.")
    if any(a.ndim != 1 for a in arrays) or any(a.shape != arrays[0].shape for a in arrays):
        raise ValueError("Dose-response inputs must be matching one-dimensional arrays.")


def _dose_design(x, k):
    if len(x) <= k or len(np.unique(x)) < k:
        raise ValueError(f"This model needs more than {k} observations and at least {k} distinct concentrations.")
    if len(np.unique(x[x > 0])) < 2:
        raise ValueError("Include at least two distinct positive test concentrations to estimate slope and ECx.")


def fit_continuous(x, y, model="Log-logistic", fix_c=None, fix_d=None, start=None):
    """Least-squares fit for continuous responses (one row per replicate). fix_c / fix_d fix the levels."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    _dose_inputs(model, x, y)
    ok = np.isfinite(x) & np.isfinite(y) & (x >= 0)
    x, y = x[ok], y[ok]
    free = np.array([True, True, fix_c is None, fix_d is None])
    _dose_design(x, int(free.sum()))
    if np.ptp(y) <= 64 * np.finfo(float).eps * max(np.max(np.abs(y)), np.finfo(float).tiny):
        raise ValueError("The response is constant; an effect concentration cannot be identified from these data.")
    d0, c0, le0 = _start_values(x, y)
    base = np.array([1.0, le0, c0 if fix_c is None else fix_c, d0 if fix_d is None else fix_d])
    pos = x[x > 0]
    lo_le, hi_le = np.log(pos.min()) - 6, np.log(pos.max()) + 6

    def full(p):
        th = base.copy()
        th[free] = p
        return th

    def resid(p):
        th = full(p)
        return th[3] + (th[2] - th[3]) * fraction_affected(x, th[0], th[1], model) - y

    lower = np.array([0.05, lo_le, -np.inf, -np.inf])[free]
    upper = np.array([30.0, hi_le, np.inf, np.inf])[free]
    best = None
    starts = [start[free]] if start is not None else [np.r_[b, base[1:]][free] for b in (0.7, 1.5, 3.0, 6.0)]
    for s in starts:
        s = np.clip(s, lower + 1e-9, upper - 1e-9)
        try:
            r = optimize.least_squares(resid, s, bounds=(lower, upper), x_scale="jac")
        except ValueError:
            continue
        if best is None or r.cost < best.cost:
            best = r
    if best is None:
        raise ValueError("The model could not be fitted to these data.")
    theta = full(best.x)
    n, k = len(y), int(free.sum())
    rss = float(np.sum(best.fun ** 2))
    df = n - k
    s2 = rss / df if df > 0 else np.nan
    # observed information (Hessian of the residual sum of squares), as in R drc
    H = _num_hess(lambda p: np.sum(resid(p) ** 2), best.x)
    cov = np.zeros((4, 4))
    cov[np.ix_(free, free)] = s2 * np.linalg.pinv(H / 2)
    loglik = -n / 2 * (np.log(2 * np.pi * rss / n) + 1)
    return DoseResponseFit(model, "continuous", theta, free, cov, x, y, rss=rss, loglik=loglik, df=df,
                           lof_p=_lof_p(x, y, rss, k), success=bool(best.success))


def fit_quantal(x, affected, total, model="Log-logistic", background=False, start=None):
    """Binomial maximum-likelihood fit for quantal data (e.g. immobile / exposed).
    Upper level c is 1; with background=True the control response d is estimated (Abbott correction).
    Extra-binomial variation (Pearson χ² p < 0.05) inflates the covariance by the heterogeneity factor."""
    x, r, n = (np.asarray(v, float) for v in (x, affected, total))
    _dose_inputs(model, x, r, n)
    complete = np.isfinite(x) & np.isfinite(r) & np.isfinite(n) & (x >= 0)
    if np.any(complete & ((n <= 0) | (r < 0) | (r > n) | (r != np.floor(r)) | (n != np.floor(n)))):
        raise ValueError("Affected and exposed counts must be whole numbers with 0 ≤ affected ≤ exposed and exposed > 0.")
    ok = np.isfinite(x) & np.isfinite(r) & np.isfinite(n) & (n > 0) & (x >= 0)
    x, r, n = x[ok], r[ok], n[ok]
    _dose_design(x, 3 if background else 2)
    if np.all(r == 0) or np.all(r == n):
        raise ValueError("All organisms show the same outcome (0% or 100% affected); a finite ECx is not identifiable. Review a concentration bound instead.")
    p_obs = r / n
    _, _, le0 = _start_values(x, p_obs, n)
    free = np.array([True, True, False, background])
    d_start = min(max(p_obs[x == x.min()].mean(), 0.01), 0.5) if background else 0.0
    base = np.array([1.0, le0, 1.0, d_start])
    pos = x[x > 0]
    lo_le, hi_le = np.log(pos.min()) - 6, np.log(pos.max()) + 6

    def full(p):
        th = base.copy()
        th[free] = p
        return th

    def prob(p):
        th = full(p)
        return np.clip(th[3] + (1 - th[3]) * fraction_affected(x, th[0], th[1], model), 1e-10, 1 - 1e-10)

    def nll(p):
        pr = prob(p)
        return -np.sum(r * np.log(pr) + (n - r) * np.log1p(-pr))

    bounds = [(0.05, 30.0), (lo_le, hi_le), None, (0.0, 0.95)]
    bounds = [b for b, f in zip(bounds, free) if f]
    best = None
    starts = [start[free]] if start is not None else [np.r_[b, base[1:]][free] for b in (0.7, 1.5, 3.0, 6.0)]
    for s in starts:
        r_ = optimize.minimize(nll, s, method="L-BFGS-B", bounds=bounds)
        if best is None or r_.fun < best.fun:
            best = r_
    theta = full(best.x)
    pr = prob(best.x)
    info = _num_hess(nll, best.x)  # observed information, as in R drc
    k = int(free.sum())
    df = len(x) - k
    chi2 = float(np.sum((r - n * pr) ** 2 / (n * pr * (1 - pr))))
    gof_p = float(stats.chi2.sf(chi2, df)) if df > 0 else np.nan
    h = chi2 / df if df > 0 and gof_p < 0.05 else 1.0
    cov = np.zeros((4, 4))
    cov[np.ix_(free, free)] = h * np.linalg.pinv(info)
    loglik = float(-best.fun + np.sum(special.gammaln(n + 1) - special.gammaln(r + 1) - special.gammaln(n - r + 1)))
    fit = DoseResponseFit(model, "quantal", theta, free, cov, x, p_obs, n=n, loglik=loglik, df=df,
                          heterogeneity=h, gof_p=gof_p, success=bool(best.success))
    fit.affected = r
    return fit


def bootstrap_ecx(fit, xs, n_boot=500, seed=1, level=0.95):
    """Bootstrap confidence intervals for ECx: residual resampling (continuous) or parametric binomial
    resampling (quantal), refitting from the original estimates. Returns {x: (low, high, n_ok)}."""
    rng = np.random.default_rng(seed)
    out = {x: [] for x in xs}
    mu = fit.predict(fit.x)
    for _ in range(n_boot):
        try:
            if fit.kind == "continuous":
                res = fit.y - mu
                yb = mu + rng.choice(res - res.mean(), res.size)
                fb = fit_continuous(fit.x, yb, fit.model, None if fit.free[2] else fit.theta[2],
                                    None if fit.free[3] else fit.theta[3], start=fit.theta)
            else:
                rb = rng.binomial(fit.n.astype(int), np.clip(mu, 0, 1))
                fb = fit_quantal(fit.x, rb, fit.n, fit.model, background=bool(fit.free[3]), start=fit.theta)
        except (ValueError, np.linalg.LinAlgError):
            continue
        for x in xs:
            out[x].append(np.exp(ecx_log(fb.theta, fit.model, x)[0]))
    a = (1 - level) / 2
    return {x: (np.quantile(v, a), np.quantile(v, 1 - a), len(v)) if len(v) > 20 else (np.nan, np.nan, len(v))
            for x, v in out.items()}


def growth_rate(biomass_end, biomass_start, days):
    """Average specific growth rate μ = (ln X_end − ln X_start) / t (per day), OECD 201."""
    with np.errstate(divide="ignore", invalid="ignore"):
        return (np.log(np.asarray(biomass_end, float)) - np.log(np.asarray(biomass_start, float))) / days


# ---------------------------------------------------------------- NOEC / LOEC

def holm(p):
    p = np.asarray(p, float)
    order = np.argsort(p)
    adj = np.empty_like(p)
    running = 0.0
    for rank, i in enumerate(order):
        running = max(running, min(1.0, (p.size - rank) * p[i]))
        adj[i] = running
    return adj


def dunnett_critical(n0, ns, df, alpha=0.05, seed=1):
    """One-sided Dunnett critical value from the multivariate t distribution (exact up to numerical integration)."""
    ns = np.asarray(ns, float)
    lam = np.sqrt(ns / (ns + n0))
    R = np.outer(lam, lam)
    np.fill_diagonal(R, 1.0)
    dist = stats.multivariate_t(loc=np.zeros(len(ns)), shape=R, df=df, seed=seed)
    f = lambda c: dist.cdf(np.full(len(ns), c), maxpts=200000) - (1 - alpha)
    return float(optimize.brentq(f, 0.5, 10.0, xtol=1e-4))


def _williams_tbar(means, n, s, n0):
    """Williams statistics t̄_i for i = 1..k: the order-restricted (non-decreasing) estimate of dose i, computed
    from doses 1..i only, minus the control mean. means/n include the control in column 0."""
    m, w = means[..., 1:], n[1:]
    k = m.shape[-1]
    cw = np.cumsum(w)
    cs = np.cumsum(m * w, axis=-1)
    out = np.empty(m.shape)
    for i in range(k):
        # max over u <= i of the weighted mean of doses u..i (isotonic estimate at the end of the prefix)
        tot_w = cw[i] - np.r_[0, cw[:i]]
        tot_s = cs[..., i:i + 1] - np.concatenate([np.zeros(m.shape[:-1] + (1,)), cs[..., :i]], axis=-1)
        out[..., i] = (tot_s / tot_w).max(axis=-1)
    return (out - means[..., :1]) / (s[..., None] * np.sqrt(1 / w + 1 / n0))


def williams_test(groups, alternative="less", alpha=0.05, n_sim=None, seed=1):
    """Williams (1971, 1972) step-down trend test against the control (groups[0]). Critical values and p-values
    by Monte Carlo simulation under H0 for the actual group sizes. Returns per-dose t̄, critical value, p."""
    if n_sim is None:
        from jilfema.platform import IS_BROWSER
        n_sim = 50000 if IS_BROWSER else 200000
    sign = -1.0 if alternative == "less" else 1.0
    n = np.array([len(g) for g in groups], float)
    means = np.array([np.mean(g) for g in groups]) * sign
    df = int(n.sum() - len(n))
    s = np.sqrt(sum(((np.asarray(g) - np.mean(g)) ** 2).sum() for g in groups) / df)
    tobs = _williams_tbar(means[None, :], n, np.array([s]), n[0])[0]
    rng = np.random.default_rng(seed)
    sim_means = rng.normal(0, 1, (n_sim, len(n))) / np.sqrt(n)
    sim_s = np.sqrt(rng.chisquare(df, n_sim) / df)
    tsim = _williams_tbar(sim_means, n, sim_s, n[0])
    # each t̄_i is referred to its own null distribution (i doses), as in the step-down procedure
    crit = np.quantile(tsim, 1 - alpha, axis=0)
    p = (tsim >= tobs).mean(axis=0)
    crit[0], p[0] = stats.t.ppf(1 - alpha, df), stats.t.sf(tobs[0], df)  # one dose: Student's t exactly
    return tobs, crit, p


def jonckheere(groups, alternative="increasing"):
    """Jonckheere-Terpstra trend test (normal approximation with tie correction). Returns (z, one-sided p)."""
    J = 0.0
    for a in range(len(groups)):
        for b in range(a + 1, len(groups)):
            x, y = np.asarray(groups[a])[:, None], np.asarray(groups[b])[None, :]
            J += (y > x).sum() + 0.5 * (y == x).sum()
    n = np.array([len(g) for g in groups], float)
    N = n.sum()
    allv = np.concatenate([np.asarray(g, float) for g in groups])
    t = np.unique(allv, return_counts=True)[1].astype(float)
    mean = (N ** 2 - (n ** 2).sum()) / 4
    var = ((N * (N - 1) * (2 * N + 5) - (n * (n - 1) * (2 * n + 5)).sum() - (t * (t - 1) * (2 * t + 5)).sum()) / 72
           + (n * (n - 1) * (n - 2)).sum() * (t * (t - 1) * (t - 2)).sum() / (36 * N * (N - 1) * (N - 2))
           + (n * (n - 1)).sum() * (t * (t - 1)).sum() / (8 * N * (N - 1)))
    z = (J - mean) / np.sqrt(var)
    return z, float(stats.norm.sf(z) if alternative == "increasing" else stats.norm.cdf(z))


def cochran_armitage(r, n, scores=None):
    """Cochran-Armitage test for a trend in proportions. Returns (z, one-sided p for an increase)."""
    r, n = np.asarray(r, float), np.asarray(n, float)
    d = np.arange(len(r), dtype=float) if scores is None else np.asarray(scores, float)
    pbar = r.sum() / n.sum()
    dbar = (n * d).sum() / n.sum()
    num = (r * (d - dbar)).sum()
    den = np.sqrt(pbar * (1 - pbar) * (n * (d - dbar) ** 2).sum())
    z = num / den if den > 0 else 0.0
    return z, float(stats.norm.sf(z))


NOEC_TESTS = ["Dunnett", "Williams (step-down)", "Jonckheere-Terpstra (step-down)", "Mann-Whitney (Holm)", "Dunn (Holm)", "Welch (Holm)"]
NOEC_TESTS_QUANTAL = ["Fisher exact (Holm)", "Cochran-Armitage (step-down)"]


def _step_down(pvals_high_to_low, alpha):
    """Significance flags of a step-down procedure: test from the highest dose down, stop at the first
    non-significant result. Input and output ordered from the lowest to the highest dose."""
    sig = np.zeros(len(pvals_high_to_low), bool)
    for i in range(len(sig) - 1, -1, -1):
        if pvals_high_to_low[i] < alpha:
            sig[i] = True
        else:
            break
    return sig


def noec_continuous(x, y, direction="decrease", method="Dunnett", alpha=0.05):
    """Each concentration against the control (lowest concentration, normally 0), one-sided, by Dunnett,
    Williams or Jonckheere-Terpstra (both step-down, for monotone responses) or Mann-Whitney with Holm.
    Returns (table, info) with LOEC, NOEC, MATC and assumption checks (OECD 2006, No. 54)."""
    if method not in NOEC_TESTS:
        raise ValueError(f"Unknown continuous NOEC test: {method}")
    if direction not in ("decrease", "increase") or not 0 < alpha < 1:
        raise ValueError("Choose decrease/increase and an alpha between 0 and 1.")
    d = pd.DataFrame({"x": np.asarray(x, float), "y": np.asarray(y, float)}).dropna()
    if not np.isfinite(d.to_numpy()).all() or len(d) == 0:
        raise ValueError("NOEC analysis needs finite concentrations and responses.")
    concs = np.sort(d["x"].unique())
    if len(concs) < 2 or concs[0] < 0:
        raise ValueError("Include a control and at least one higher, nonnegative concentration.")
    if d.groupby("x").size().min() < 2:
        raise ValueError("Include at least two independent replicates per concentration, including control.")
    ctrl = d.loc[d["x"] == concs[0], "y"].to_numpy()
    groups = [d.loc[d["x"] == c, "y"].to_numpy() for c in concs[1:]]
    alt = "less" if direction == "decrease" else "greater"
    resid = d["y"] - d.groupby("x")["y"].transform("mean")
    df_e = len(d) - len(concs)
    mse = float(np.sum(resid ** 2) / df_e) if df_e > 0 else np.nan
    if (method == "Dunnett" or method.startswith("Williams")) and (not np.isfinite(mse) or mse <= 0):
        raise ValueError("Dunnett and Williams tests need within-group response variation.")
    if method == "Welch (Holm)" and any(ctrl.var(ddof=1) + g.var(ddof=1) <= 0 for g in groups):
        raise ValueError("Welch comparisons need variance in at least one group of each comparison.")
    extra = {}
    if method == "Dunnett":
        p = stats.dunnett(*groups, control=ctrl, alternative=alt).pvalue
        sig = p < alpha
    elif method.startswith("Williams"):
        tb, crit, p = williams_test([ctrl, *groups], alt, alpha)
        sig = _step_down(np.where(tb > crit, 0.0, 1.0), 0.5)
        extra = {"Williams t̄": tb, "Critical t̄": crit}
    elif method.startswith("Jonckheere"):
        trend = "increasing" if direction == "increase" else "decreasing"
        p = np.array([jonckheere([ctrl, *groups[:i + 1]], trend)[1] for i in range(len(groups))])
        sig = _step_down(p, alpha)
    elif method == "Welch (Holm)":
        # PMCMRplus::welchManyOneTTest, p.adjust.method="holm": independent
        # Welch comparisons sharing the control, with familywise Holm correction.
        p = holm([stats.ttest_ind(g, ctrl, equal_var=False, alternative=alt).pvalue for g in groups])
        sig = p < alpha
    elif method == "Dunn (Holm)":
        # PMCMRplus::kwManyOneDunnTest: rank ALL groups together, correct
        # the pooled rank variance for ties, then adjust one-sided normal p-values.
        all_groups = [ctrl, *groups]
        values = np.concatenate(all_groups)
        ranks = stats.rankdata(values)
        counts = np.unique(values, return_counts=True)[1]
        n = len(values)
        variance = n * (n + 1) / 12 - np.sum(counts**3 - counts) / (12 * (n - 1))
        if variance <= 0:
            raise ValueError("Dunn comparisons need variation in the responses.")
        means = [a.mean() for a in np.split(ranks, np.cumsum([len(g) for g in all_groups])[:-1])]
        z = np.array([(means[i + 1] - means[0]) / np.sqrt(variance * (1 / len(ctrl) + 1 / len(g)))
                      for i, g in enumerate(groups)])
        p = holm(stats.norm.cdf(z) if alt == "less" else stats.norm.sf(z))
        sig = p < alpha
    else:  # Mann-Whitney U for each concentration, Holm-adjusted
        p = holm([stats.mannwhitneyu(g, ctrl, alternative=alt).pvalue for g in groups])
        sig = p < alpha
    try:  # exact one-sided Dunnett critical value for the minimum detectable difference
        tcrit = dunnett_critical(ctrl.size, [g.size for g in groups], df_e, alpha) if df_e > 0 and method == "Dunnett" else np.nan
    except (ValueError, RuntimeError):
        tcrit = stats.t.ppf(1 - alpha / max(len(groups), 1), df_e) if df_e > 0 else np.nan
    cm = ctrl.mean()
    rows = [{"Concentration": concs[0], "n": ctrl.size, "Mean": cm, "SD": ctrl.std(ddof=1) if ctrl.size > 1 else np.nan,
             "Effect vs control (%)": 0.0, "p (one-sided)": np.nan, "Significant": False, "MDD (%)": np.nan}]
    for i, (c, g, pv, sg) in enumerate(zip(concs[1:], groups, p, sig)):
        mdd = tcrit * np.sqrt(mse * (1 / ctrl.size + 1 / g.size))
        row = {"Concentration": c, "n": g.size, "Mean": g.mean(), "SD": g.std(ddof=1) if g.size > 1 else np.nan,
               "Effect vs control (%)": 100 * (cm - g.mean()) / abs(cm) * (1 if direction == "decrease" else -1) if cm != 0 else np.nan,
               "p (one-sided)": pv, "Significant": bool(sg), "MDD (%)": 100 * mdd / abs(cm) if cm != 0 else np.nan}
        for k, v in extra.items():
            row[k] = v[i]
        rows.append(row)
    table = pd.DataFrame(rows)
    info = _noec_from(table, concs)
    info["shapiro_p"] = float(stats.shapiro(resid).pvalue) if len(resid) >= 3 else np.nan
    info["levene_p"] = float(stats.levene(ctrl, *groups).pvalue) if all(g.size > 1 for g in [ctrl, *groups]) else np.nan
    info["dunnett_critical"] = tcrit
    info["control_concentration"] = float(concs[0])
    info["p_adjustment"] = "Holm" if "(Holm)" in method else ("Dunnett simultaneous" if method == "Dunnett" else "step-down")
    return table, info


def noec_quantal(x, affected, total, alpha=0.05, method="Fisher exact (Holm)"):
    """Fisher's exact test (one-sided, more affected than control) with Holm, or the step-down Cochran-Armitage
    trend test (OECD 54) for each concentration."""
    d = pd.DataFrame({"x": x, "r": affected, "n": total}).dropna().groupby("x")[["r", "n"]].sum().sort_index()
    concs = d.index.to_numpy(float)
    r0, n0 = d.iloc[0]
    if method.startswith("Cochran"):
        rr, nn = d["r"].to_numpy(), d["n"].to_numpy()
        p = np.array([cochran_armitage(rr[:i + 2], nn[:i + 2])[1] for i in range(len(d) - 1)])
        sig = _step_down(p, alpha)
    else:
        raw = [stats.fisher_exact([[r, n - r], [r0, n0 - r0]], alternative="greater").pvalue
               for r, n in d.iloc[1:].to_numpy()]
        p = holm(raw) if raw else np.array([])
        sig = p < alpha
    rows = [{"Concentration": concs[0], "Affected": int(r0), "Exposed": int(n0), "Effect (%)": 100 * r0 / n0,
             "p": np.nan, "Significant": False}]
    for (c, (r, n)), pv, sg in zip(d.iloc[1:].iterrows(), p, sig):
        rows.append({"Concentration": c, "Affected": int(r), "Exposed": int(n), "Effect (%)": 100 * r / n,
                     "p": pv, "Significant": bool(sg)})
    table = pd.DataFrame(rows)
    return table, _noec_from(table, concs)


def _noec_from(table, concs):
    sig = table.loc[table["Significant"], "Concentration"]
    loec = float(sig.min()) if len(sig) else np.nan
    below = concs[(concs < loec) & (concs > concs[0])] if np.isfinite(loec) else concs[1:]
    noec = float(below.max()) if len(below) else np.nan
    return {"LOEC": loec, "NOEC": noec, "MATC": float(np.sqrt(loec * noec)) if np.isfinite(loec) and np.isfinite(noec)
            else np.nan, "non_monotonic": bool(len(sig) and not table.loc[table["Concentration"] >= loec,
                                                                             "Significant"].all())}


# ---------------------------------------------------------------- species sensitivity distributions

# Distributions of the Canadian/Australian SSD guidance (BCANZ), as in the R package ssdtools (Apache-2.0):
# fitted by maximum likelihood; model-averaged HCp from the AICc-weighted mixture of the fitted distributions.
SSD_MODELS = ["Log-normal", "Log-logistic", "Weibull", "Gamma", "Log-Gumbel", "Log-normal mixture"]
SSD_DEFAULT = SSD_MODELS
_LOG_DISTS = {"Log-normal": stats.norm, "Log-logistic": stats.logistic, "Log-Gumbel": stats.gumbel_r}
_POS_DISTS = {"Weibull": stats.weibull_min, "Gamma": stats.gamma}


def _fit_lnorm_mix(L):
    """Two-component log-normal mixture by maximum likelihood, as in ssdtools: the start splits the sorted data in
    halves, and the mixing proportion is kept within [m, 1 − m], m = max(min(3/n, 0.5), 0.1)."""
    L = np.sort(L)
    n = L.size
    lo, hi = L[: n // 2], L[n // 2:]
    m = max(min(3 / n, 0.5), 0.1)

    def nll(p):
        m1, ls1, m2, ls2, w = p
        dens = w * stats.norm.pdf(L, m1, np.exp(ls1)) + (1 - w) * stats.norm.pdf(L, m2, np.exp(ls2))
        return -np.sum(np.log(np.clip(dens, 1e-300, None)))

    start = [lo.mean(), np.log(max(lo.std(), 1e-3)), hi.mean(), np.log(max(hi.std(), 1e-3)), 0.5]
    with np.errstate(all="ignore"):
        r = optimize.minimize(nll, start, method="L-BFGS-B",
                              bounds=[(None, None), (-20, 10), (None, None), (-20, 10), (m, 1 - m)])
    m1, ls1, m2, ls2, w = r.x
    return (m1, np.exp(ls1), m2, np.exp(ls2), w)


class SSDFit:
    """One species sensitivity distribution fitted by maximum likelihood to positive toxicity values."""

    def __init__(self, model, values):
        self.model = model
        self.values = np.sort(np.asarray(values, float))
        self.n = self.values.size
        L = np.log(self.values)
        if model in _LOG_DISTS:
            self.params = _LOG_DISTS[model].fit(L)
        elif model in _POS_DISTS:
            self.params = _POS_DISTS[model].fit(self.values, floc=0)
        else:
            self.params = _fit_lnorm_mix(L)

    @property
    def npars(self):
        return 5 if self.model == "Log-normal mixture" else 2

    def cdf(self, conc):
        conc = np.asarray(conc, float)
        if self.model in _LOG_DISTS:
            return _LOG_DISTS[self.model].cdf(np.log(conc), *self.params)
        if self.model in _POS_DISTS:
            return _POS_DISTS[self.model].cdf(conc, *self.params)
        m1, s1, m2, s2, w = self.params
        L = np.log(conc)
        return w * stats.norm.cdf(L, m1, s1) + (1 - w) * stats.norm.cdf(L, m2, s2)

    def hc(self, p=0.05):
        if self.model in _LOG_DISTS:
            return float(np.exp(_LOG_DISTS[self.model].ppf(p, *self.params)))
        if self.model in _POS_DISTS:
            return float(_POS_DISTS[self.model].ppf(p, *self.params))
        return _root_cdf(self.cdf, p, self.values)

    def sample(self, rng):
        if self.model in _LOG_DISTS:
            return np.exp(_LOG_DISTS[self.model].rvs(*self.params, size=self.n, random_state=rng))
        if self.model in _POS_DISTS:
            return _POS_DISTS[self.model].rvs(*self.params, size=self.n, random_state=rng)
        m1, s1, m2, s2, w = self.params
        first = rng.random(self.n) < w
        return np.exp(np.where(first, rng.normal(m1, s1, self.n), rng.normal(m2, s2, self.n)))

    @property
    def loglik(self):
        x = self.values
        if self.model in _LOG_DISTS:  # density of the concentration itself: f(ln x) / x
            return float((_LOG_DISTS[self.model].logpdf(np.log(x), *self.params) - np.log(x)).sum())
        if self.model in _POS_DISTS:
            return float(_POS_DISTS[self.model].logpdf(x, *self.params).sum())
        m1, s1, m2, s2, w = self.params
        L = np.log(x)
        dens = w * stats.norm.pdf(L, m1, s1) + (1 - w) * stats.norm.pdf(L, m2, s2)
        return float((np.log(dens) - L).sum())

    @property
    def aic(self):
        return 2 * self.npars - 2 * self.loglik

    @property
    def aicc(self):
        k = self.npars
        return self.aic + 2 * k * (k + 1) / max(self.n - k - 1, 1)

    def boot_hc(self, p=0.05, n_boot=1000, seed=1, grid=None):
        """Parametric bootstrap: HCp of refits to samples from this distribution (and their curves)."""
        rng = np.random.default_rng(seed)
        hcs, curves = [], []
        for _ in range(n_boot):
            try:
                f = SSDFit(self.model, self.sample(rng))
                h = f.hc(p)
            except (ValueError, RuntimeError, FloatingPointError):
                continue
            if np.isfinite(h):
                hcs.append(h)
                if grid is not None:
                    curves.append(f.cdf(grid))
        return np.array(hcs), np.array(curves)

    def bootstrap(self, p=0.05, n_boot=1000, seed=1, grid=None):
        hcs, curves = self.boot_hc(p, n_boot, seed, grid)
        band = (np.quantile(curves, 0.025, axis=0), np.quantile(curves, 0.975, axis=0)) if len(curves) else None
        return np.quantile(hcs, 0.025), np.quantile(hcs, 0.975), band

    def goodness_of_fit(self, n_mc=499, seed=1):
        """Anderson-Darling test with a Monte-Carlo p-value (parameters re-estimated in each simulation)."""
        try:
            if self.model in _POS_DISTS:
                r = stats.goodness_of_fit(_POS_DISTS[self.model], self.values, known_params={"loc": 0},
                                          statistic="ad", n_mc_samples=n_mc, rng=seed)
            elif self.model in _LOG_DISTS:
                r = stats.goodness_of_fit(_LOG_DISTS[self.model], np.log(self.values), statistic="ad",
                                          n_mc_samples=n_mc, rng=seed)
            else:
                return np.nan, np.nan
            return float(r.statistic), float(r.pvalue)
        except (ValueError, RuntimeError, TypeError):
            return np.nan, np.nan


def _root_cdf(cdf, p, values):
    lo, hi = values.min() / 1e6, values.max() * 1e6
    return float(np.exp(optimize.brentq(lambda lx: cdf(np.exp(lx)) - p, np.log(lo), np.log(hi), xtol=1e-10)))


def ssd_weights(fits):
    """Akaike weights from AICc (ssdtools default)."""
    a = np.array([f.aicc for f in fits])
    w = np.exp(-(a - a.min()) / 2)
    return w / w.sum()


def ssd_average(fits, p=0.05, n_boot=1000, seed=1, grid=None):
    """Model-averaged HCp: the concentration where the AICc-weighted mixture of the fitted SSDs equals p
    (ssdtools 'multi' estimate). CI from the pooled parametric bootstraps of each distribution, drawing a number
    of samples proportional to its weight (ssdtools 'weighted samples'). Returns dict with est, lcl, ucl, band."""
    w = ssd_weights(fits)
    cdf = lambda c: sum(wi * f.cdf(c) for wi, f in zip(w, fits))
    est = _root_cdf(cdf, p, fits[0].values)
    pooled, curves = [], []
    for i, (wi, f) in enumerate(zip(w, fits)):
        nb = int(round(n_boot * wi))
        if nb:
            h, c = f.boot_hc(p, nb, seed + i, grid)
            pooled.append(h)
            if grid is not None and len(c):
                curves.append(c)
    pooled = np.concatenate(pooled) if pooled else np.array([np.nan])
    band = None
    if curves:
        cc = np.concatenate(curves)
        band = (np.quantile(cc, 0.025, axis=0), np.quantile(cc, 0.975, axis=0))
    return {"est": est, "lcl": float(np.quantile(pooled, 0.025)), "ucl": float(np.quantile(pooled, 0.975)),
            "weights": w, "cdf": cdf, "band": band}


def aldenberg_jaworska(values, p=0.05):
    """HC_p from a log-normal SSD: median estimate and lower 95 % confidence limit (one-sided tolerance
    factors from the non-central t distribution; Aldenberg & Jaworska 2000)."""
    L = np.log10(np.asarray(values, float))
    n, m, s = L.size, L.mean(), L.std(ddof=1)
    zp = stats.norm.ppf(1 - p)
    k = {g: stats.nct.ppf(g, n - 1, zp * np.sqrt(n)) / np.sqrt(n) for g in (0.5, 0.95)}
    return 10 ** (m - k[0.5] * s), 10 ** (m - k[0.95] * s), k


def plotting_positions(n):
    return (np.arange(1, n + 1) - 0.5) / n  # Hazen


def species_means(df, species_col, value_col, group_col=None):
    """One value per species: the geometric mean of the endpoints reported for it (ECHA R.10)."""
    d = df[[species_col, value_col] + ([group_col] if group_col else [])].copy()
    d[value_col] = pd.to_numeric(d[value_col], errors="coerce")
    d = d[d[value_col] > 0]
    agg = {value_col: lambda v: float(np.exp(np.log(v).mean())), species_col: "size"}
    out = d.groupby(species_col).agg(**{"Value": (value_col, agg[value_col]), "Records": (value_col, "size")})
    if group_col:
        out["Group"] = d.groupby(species_col)[group_col].agg(lambda s: s.mode().iloc[0])
    return out.sort_values("Value").reset_index().rename(columns={species_col: "Species"})


# ---------------------------------------------------------------- PNEC by assessment factors

TROPHIC = ["Algae / aquatic plants", "Invertebrates", "Fish", "Other"]
DURATIONS = ["Short-term (L(E)C50)", "Long-term (EC10 / NOEC)"]
BASE_SET = TROPHIC[:3]


def derive_pnec(data, marine=False):
    """Freshwater PNEC by the ECHA R.10 (Table R.10-4) / WFD TGD 27 assessment factors.
    data: DataFrame with columns Species, Trophic level, Duration, Value. Returns a dict."""
    d = data.dropna(subset=["Value"]).copy()
    d["Value"] = pd.to_numeric(d["Value"], errors="coerce")
    d = d[d["Value"] > 0]
    acute = d[d["Duration"] == DURATIONS[0]]
    chronic = d[d["Duration"] == DURATIONS[1]]
    a_levels = set(acute["Trophic level"]) & set(BASE_SET)
    c_levels = set(chronic["Trophic level"]) & set(BASE_SET)
    notes, cands = [], []
    sens = acute.loc[acute["Value"].idxmin(), "Trophic level"] if len(acute) else None
    low_a = acute.loc[acute["Value"].idxmin()] if len(acute) else None
    low_c = chronic.loc[chronic["Value"].idxmin()] if len(chronic) else None

    def cand(af, row, why):
        cands.append({"AF": af, "Critical value": row["Value"], "Species": row.get("Species", ""),
                      "Trophic level": row["Trophic level"], "Basis": why, "PNEC": row["Value"] / af})

    if len(c_levels) >= 3:
        cand(10, low_c, "long-term EC10/NOEC for three trophic levels")
    elif len(c_levels) == 2:
        cand(50, low_c, "long-term EC10/NOEC for two trophic levels")
        if sens and sens not in c_levels:
            cand(100, low_a, "the most sensitive group in short-term tests has no long-term result")
            notes.append(f"The most sensitive group in short-term tests ({sens}) is not covered by long-term data; "
                         "the more protective value is used (ECHA R.10, Table R.10-4 footnotes).")
    elif len(c_levels) == 1:
        cand(100, low_c, "one long-term EC10/NOEC")
        if sens and sens not in c_levels:
            cand(1000, low_a, "the single long-term result is not from the most sensitive group in short-term tests")
            notes.append(f"The only long-term result is not from the most sensitive group ({sens}); "
                         "AF 1000 on the lowest short-term value is also applied and the lower PNEC kept.")
    if len(acute):
        if not cands:
            cand(1000, low_a, "short-term L(E)C50 values")
        if len(a_levels) < 3:
            notes.append("Base set incomplete: short-term data should cover algae, invertebrates (e.g. Daphnia) and fish.")
    if not cands:
        return {"PNEC": np.nan, "notes": ["Enter at least one toxicity value."], "candidates": pd.DataFrame()}
    c = pd.DataFrame(cands)
    if marine:
        c["AF"] *= 10
        c["PNEC"] /= 10
        notes.append("Marine waters: freshwater factors × 10 (Table R.10-5); they may be lowered when marine taxa "
                     "such as echinoderms or molluscs are tested.")
    best = c.loc[c["PNEC"].idxmin()]
    out = {"PNEC": best["PNEC"], "AF": best["AF"], "basis": best["Basis"], "critical": best["Critical value"],
           "species": best["Species"], "candidates": c, "notes": notes}
    if len(a_levels) == 3:
        out["MAC-QS"] = acute["Value"].min() / (1000 if marine else 100)  # TGD 27: AF 100 (may be lowered to 10)
    # acute-to-chronic ratios per trophic level
    acr = []
    for lvl in BASE_SET:
        a, ch = acute[acute["Trophic level"] == lvl]["Value"], chronic[chronic["Trophic level"] == lvl]["Value"]
        if len(a) and len(ch):
            acr.append({"Trophic level": lvl, "Lowest L(E)C50": a.min(), "Lowest EC10/NOEC": ch.min(),
                        "Acute-to-chronic ratio": a.min() / ch.min()})
    out["acr"] = pd.DataFrame(acr)
    return out


# ---------------------------------------------------------------- risk quotients and mixtures

RQ_CLASSES = [(0.1, "Low"), (1.0, "Medium"), (np.inf, "High")]  # Hernando et al. 2006


def rq_class(rq):
    rq = np.asarray(rq, float)
    return np.select([np.isnan(rq), rq < 0.1, rq < 1], ["", "Low", "Medium"], "High")


def mixture_summary(rq, planned=None):
    """Per sample: sum of RQs (concentration addition), maximum RQ, driver and maximum cumulative ratio,
    with the WHO/IPCS tiered grouping (Price & Han 2011)."""
    rq = rq.where(np.isfinite(rq) & (rq >= 0))
    n = rq.notna().sum(axis=1)
    planned = len(rq.columns) if planned is None else planned
    s = rq.sum(axis=1, min_count=1)
    mx = rq.max(axis=1)
    driver = np.full(len(rq), "", dtype=object)
    valid = n.to_numpy() > 0
    if valid.any():
        driver[valid] = rq.loc[valid].idxmax(axis=1).to_numpy()
    mcr = s / mx.where(mx > 0)
    group = np.select([mx >= 1, s < 1, mcr < 2], ["I: a single substance is of concern",
                                                 "II: low concern for the mixture",
                                                 "IIIA: mixture of concern, dominated by one substance"],
                      "IIIB: mixture of concern from several substances together")
    group = np.where(n < planned, "Partial assessment", group)
    group = np.where(n == 0, "Unavailable", group)
    classification = np.where(n == 0, "Unavailable", np.where(n < planned, "Partial", rq_class(s)))
    return pd.DataFrame({"Sum RQ": s, "Max RQ": mx, "Driver": driver, "MCR": mcr, "Mixture class": classification,
                         "Assessed": n, "Planned": planned,
                         "WHO/IPCS group": group})


UNITS_TO_UG = {"ng/L": 1e-3, "µg/L": 1.0, "mg/L": 1e3}


# ---------------------------------------------------------------- EU WFD environmental quality standards

# Directive 2008/105/EC as amended by 2013/39/EU, Annex I Part A, inland surface waters, µg/L.
# AA = annual average, MAC = maximum allowable concentration; None = not applicable / biota standard only.
EQS = [
    (1, "Alachlor", "15972-60-8", 0.3, 0.7, ""),
    (2, "Anthracene", "120-12-7", 0.1, 0.1, ""),
    (3, "Atrazine", "1912-24-9", 0.6, 2.0, ""),
    (4, "Benzene", "71-43-2", 10, 50, ""),
    (5, "Brominated diphenylethers", "", None, 0.14, "Sum of BDE 28, 47, 99, 100, 153, 154; biota EQS 0.0085 µg/kg"),
    (6, "Cadmium", "7440-43-9", 0.08, 0.45, "Dissolved; depends on water hardness (see hardness class)"),
    (7, "Carbon tetrachloride", "56-23-5", 12, None, ""),
    (8, "C10-13 Chloroalkanes", "85535-84-8", 0.4, 1.4, ""),
    (9, "Chlorfenvinphos", "470-90-6", 0.1, 0.3, ""),
    (10, "Chlorpyrifos", "2921-88-2", 0.03, 0.1, ""),
    (11, "Cyclodiene pesticides", "", 0.01, None, "Sum of aldrin, dieldrin, endrin, isodrin"),
    (12, "DDT total", "", 0.025, None, "Sum of p,p'-DDT, o,p'-DDT, p,p'-DDE, p,p'-DDD"),
    (13, "p,p'-DDT", "50-29-3", 0.01, None, ""),
    (14, "1,2-Dichloroethane", "107-06-2", 10, None, ""),
    (15, "Dichloromethane", "75-09-2", 20, None, ""),
    (16, "DEHP", "117-81-7", 1.3, None, "Di(2-ethylhexyl)phthalate"),
    (17, "Diuron", "330-54-1", 0.2, 1.8, ""),
    (18, "Endosulfan", "115-29-7", 0.005, 0.01, ""),
    (19, "Fluoranthene", "206-44-0", 0.0063, 0.12, "Biota EQS 30 µg/kg"),
    (20, "Hexachlorobenzene", "118-74-1", None, 0.05, "Biota EQS 10 µg/kg"),
    (21, "Hexachlorobutadiene", "87-68-3", None, 0.6, "Biota EQS 55 µg/kg"),
    (22, "Hexachlorocyclohexane", "608-73-1", 0.02, 0.04, "Sum of HCH isomers incl. lindane"),
    (23, "Isoproturon", "34123-59-6", 0.3, 1.0, ""),
    (24, "Lead", "7439-92-1", 1.2, 14, "Dissolved; AA refers to the bioavailable concentration"),
    (25, "Mercury", "7439-97-6", None, 0.07, "Biota EQS 20 µg/kg"),
    (26, "Naphthalene", "91-20-3", 2, 130, ""),
    (27, "Nickel", "7440-02-0", 4, 34, "Dissolved; AA refers to the bioavailable concentration"),
    (28, "Nonylphenol", "84852-15-3", 0.3, 2.0, "4-Nonylphenol"),
    (29, "Octylphenol", "140-66-9", 0.1, None, "4-(1,1',3,3'-tetramethylbutyl)phenol"),
    (30, "Pentachlorobenzene", "608-93-5", 0.007, None, ""),
    (31, "Pentachlorophenol", "87-86-5", 0.4, 1, ""),
    (32, "Benzo(a)pyrene", "50-32-8", 1.7e-4, 0.27, "Marker for PAHs; biota EQS 5 µg/kg"),
    (33, "Benzo(b)fluoranthene", "205-99-2", None, 0.017, ""),
    (34, "Benzo(k)fluoranthene", "207-08-9", None, 0.017, ""),
    (35, "Benzo(g,h,i)perylene", "191-24-2", None, 8.2e-3, ""),
    (36, "Simazine", "122-34-9", 1, 4, ""),
    (37, "Tetrachloroethylene", "127-18-4", 10, None, ""),
    (38, "Trichloroethylene", "79-01-6", 10, None, ""),
    (39, "Tributyltin compounds", "36643-28-4", 2e-4, 1.5e-3, "Tributyltin cation"),
    (40, "Trichlorobenzenes", "12002-48-1", 0.4, None, ""),
    (41, "Trichloromethane", "67-66-3", 2.5, None, ""),
    (42, "Trifluralin", "1582-09-8", 0.03, None, ""),
    (43, "Dicofol", "115-32-2", 1.3e-3, None, "Biota EQS 33 µg/kg"),
    (44, "PFOS", "1763-23-1", 6.5e-4, 36, "Perfluorooctane sulfonic acid and derivatives; biota EQS 9.1 µg/kg"),
    (45, "Quinoxyfen", "124495-18-7", 0.15, 2.7, ""),
    (46, "Aclonifen", "74070-46-5", 0.12, 0.12, ""),
    (47, "Bifenox", "42576-02-3", 0.012, 0.04, ""),
    (48, "Cybutryne", "28159-98-0", 0.0025, 0.016, "Irgarol"),
    (49, "Cypermethrin", "52315-07-8", 8e-5, 6e-4, ""),
    (50, "Dichlorvos", "62-73-7", 6e-4, 7e-4, ""),
    (51, "Hexabromocyclododecane", "", 0.0016, 0.5, "HBCDD; biota EQS 167 µg/kg"),
    (52, "Heptachlor and heptachlor epoxide", "", 2e-7, 3e-4, "Biota EQS 0.0067 µg/kg"),
    (53, "Terbutryn", "886-50-0", 0.065, 0.34, ""),
]
EQS_SOURCE = ("Directive 2008/105/EC as amended by 2013/39/EU, Annex I, inland surface waters (µg/L). "
              "A later revision of the priority-substance lists adds substances such as PFAS and pharmaceuticals and "
              "changes some values: check the current Official Journal and edit or add rows as needed.")

ALIASES = {
    "DEHP": ["diethylhexylphthalate", "bis2ethylhexylphthalate"],
    "Hexachlorocyclohexane": ["hch", "lindane", "gammahch"],
    "Nonylphenol": ["4nonylphenol", "np"],
    "Octylphenol": ["4tertoctylphenol", "op"],
    "Tributyltin compounds": ["tbt", "tributyltin"],
    "PFOS": ["perfluorooctanesulfonate", "perfluorooctanesulfonicacid"],
    "Cybutryne": ["irgarol"],
    "Hexabromocyclododecane": ["hbcdd", "hbcd"],
    "Benzo(a)pyrene": ["bap"],
    "Brominated diphenylethers": ["pbde", "bde"],
    "Trichloromethane": ["chloroform"],
    "Tetrachloroethylene": ["perchloroethylene", "pce"],
    "Trichloroethylene": ["tce"],
    "Dichloromethane": ["methylenechloride", "dcm"],
    "Carbon tetrachloride": ["tetrachloromethane"],
    "Lead": ["pb"], "Nickel": ["ni"], "Cadmium": ["cd"], "Mercury": ["hg"],
}

# Cadmium EQS by water hardness class (mg CaCO3/L): (upper bound of class, AA, MAC)
CADMIUM = [(40, 0.08, 0.45), (50, 0.08, 0.45), (100, 0.09, 0.6), (200, 0.15, 0.9), (np.inf, 0.25, 1.5)]
CD_CLASSES = ["Class 1: < 40", "Class 2: 40 to < 50", "Class 3: 50 to < 100", "Class 4: 100 to < 200", "Class 5: ≥ 200"]


EQS_COLUMNS = ["No.", "Substance", "CAS", "AA-EQS (µg/L)", "MAC-EQS (µg/L)", "Note"]
BUILT_IN = "EU WFD 2013/39/EU (built in)"
LIMITS_DIR = os.path.join(os.path.expanduser("~"), ".jilfema", "limits")


def eqs_table(name=None):
    """The built-in EU list, or a list saved by the user (imported, downloaded or edited)."""
    if name and name != BUILT_IN:
        return standardise_limits(pd.read_csv(os.path.join(LIMITS_DIR, _safe(name) + ".csv")))
    return pd.DataFrame(EQS, columns=EQS_COLUMNS)


def _safe(name):
    return re.sub(r"[^A-Za-z0-9 ._()-]", "_", str(name)).strip()[:80] or "limits"


def saved_limits():
    try:
        return sorted(f[:-4] for f in os.listdir(LIMITS_DIR) if f.endswith(".csv"))
    except OSError:
        return []


def standardise_limits(df):
    """A limit-value table with the standard columns: Substance (required), CAS, AA-EQS and MAC-EQS in µg/L
    (columns in ng/L or mg/L are converted), Note."""
    low = {str(c).lower().strip(): c for c in df.columns}

    def find(*keys):
        for c_low, c in low.items():
            if any(k in c_low for k in keys):
                return c
        return None
    sub = find("substance", "name", "parameter", "compound")
    if sub is None:
        raise ValueError("The list needs a Substance (or Name) column.")
    out = pd.DataFrame({"Substance": df[sub].astype(str).str.strip()})
    cas = find("cas")
    out["CAS"] = df[cas].astype(str) if cas else ""
    for kind, keys in (("AA-EQS (µg/L)", ("aa", "annual")), ("MAC-EQS (µg/L)", ("mac", "maximum"))):
        c = find(*keys)
        vals = pd.to_numeric(df[c], errors="coerce") if c else np.nan
        if c is not None:
            unit = 1e-3 if "ng" in str(c).lower() else 1e3 if "mg" in str(c).lower() else 1.0
            vals = vals * unit
        out[kind] = vals
    note = find("note", "comment", "remark")
    out["Note"] = df[note].fillna("").astype(str) if note else ""
    out.insert(0, "No.", range(1, len(out) + 1))
    out = out[out["Substance"].str.len() > 0]
    return out[EQS_COLUMNS].reset_index(drop=True)


def save_limits(df, name):
    os.makedirs(LIMITS_DIR, exist_ok=True)
    path = os.path.join(LIMITS_DIR, _safe(name) + ".csv")
    standardise_limits(df).to_csv(path, index=False)
    return path


def fetch_limits(url, name):
    """Download a current limit list (CSV) from an approved HTTPS site and save it under name."""
    import tempfile
    from jilfema import online, security
    if not online.enabled("limits"):
        raise online.OnlineOff("Fetching limit lists is switched off (⚙️ Settings → Online services).")
    path, _ = security.download(url, tempfile.mkdtemp(), allowed_ext=(".csv",), max_bytes=20 * 1024 ** 2)
    return save_limits(pd.read_csv(path, sep=None, engine="python"), name)


def _norm(s):
    s = re.sub(r"\(.*?(ng|µg|ug|mg)\s*/\s*l.*?\)|\[.*?\]", "", str(s).lower())
    s = re.sub(r"\b(ng|µg|ug|mg)/l\b|\bconc(entration)?\b|\btotal\b|\bdissolved\b", "", s)
    return re.sub(r"[^a-z0-9]", "", s)


def match_substance(column, names):
    """Match a column header such as 'Diuron (ng/L)' or 'Pb_diss' to one of the substance names."""
    key = _norm(column)
    if not key:
        return None
    for n in names:
        if _norm(n) == key or key in [_norm(a) for a in ALIASES.get(n, [])]:
            return n
    for n in names:
        nn = _norm(n)
        if len(nn) >= 5 and (key.startswith(nn) or nn.startswith(key) and len(key) >= 5):
            return n
    return None


def cadmium_eqs(hardness_class):
    i = CD_CLASSES.index(hardness_class)
    return CADMIUM[i][1], CADMIUM[i][2]


def eqs_assess(values, censored, aa=None, mac=None):
    """Annual-average and maximum checks following Directive 2009/90/EC Art. 5: results below the LOQ count as
    LOQ/2 in the mean, and a mean below the LOQ is reported as '< LOQ'. values hold the LOQ for censored results."""
    v = np.asarray(values, float)
    c = np.asarray(censored, bool)
    ok = np.isfinite(v)
    v, c = v[ok], c[ok]
    if not v.size:
        return {}
    used = np.where(c, v / 2, v)
    mean = used.mean()
    loq = np.nanmax(v[c]) if c.any() else np.nan
    detected = v[~c]
    mx = detected.max() if detected.size else np.nan
    out = {"n": v.size, "Below LOQ (%)": 100 * c.mean(), "Annual mean": mean,
           "Mean below LOQ": bool(c.any() and mean < loq), "Maximum detected": mx, "Highest LOQ": loq}
    if aa is not None and np.isfinite(aa) and aa > 0:
        out["AA ratio"] = mean / aa
        out["AA-EQS met"] = bool(mean <= aa)
        out["LOQ ≤ 30 % of EQS"] = bool(not c.any() or loq <= 0.3 * aa)
    if mac is not None and np.isfinite(mac) and mac > 0:
        exceeded = np.isfinite(mx) and mx > mac
        uncertain = c.any() and loq > mac and not exceeded
        out["MAC ratio"] = mx / mac if np.isfinite(mx) else np.nan
        out["MAC-EQS met"] = None if uncertain else bool(not exceeded)
        out["MAC assessment"] = "Indeterminate" if uncertain else ("Exceeded" if exceeded else "Within bound")
    return out


# ---------------------------------------------------------------- examples (simulated)

def example_algae(seed=3):
    """72 h algal growth inhibition test (OECD 201), simulated: biomass from a log-logistic effect on growth rate."""
    r = np.random.default_rng(seed)
    concs = [0, 0.32, 1.0, 3.2, 10, 32, 100]
    rows = []
    for c in concs:
        for rep in range(6 if c == 0 else 3):
            mu = 1.45 * (1 - fraction_affected(c, 1.8, np.log(6.5), "Log-logistic")) + r.normal(0, 0.04)
            rows.append({"Concentration_mg_L": c, "Replicate": rep + 1, "Biomass_0h_cells_mL": 1.0e4,
                         "Biomass_72h_cells_mL": round(1.0e4 * np.exp(3 * max(mu, -0.2)), -2)})
    return pd.DataFrame(rows)


def example_daphnia(seed=5):
    """48 h Daphnia magna immobilisation test (OECD 202), simulated: 4 replicates of 5 animals."""
    r = np.random.default_rng(seed)
    rows = []
    for c in [0, 0.56, 1.0, 1.8, 3.2, 5.6, 10]:
        p = 0.02 + 0.98 * fraction_affected(c, 3.2, np.log(2.4), "Log-normal (probit)")
        for rep in range(4):
            rows.append({"Concentration_mg_L": c, "Replicate": rep + 1, "Immobile": int(r.binomial(5, p)), "Exposed": 5})
    return pd.DataFrame(rows)


def example_ssd(seed=11):
    """Chronic NOEC/EC10 values (µg/L) for 16 species of an illustrative substance (simulated, not real data)."""
    species = [("Raphidocelis subcapitata", "Algae"), ("Desmodesmus subspicatus", "Algae"),
               ("Anabaena flos-aquae", "Cyanobacteria"), ("Navicula pelliculosa", "Diatoms"),
               ("Lemna minor", "Macrophytes"), ("Myriophyllum spicatum", "Macrophytes"),
               ("Daphnia magna", "Crustaceans"), ("Ceriodaphnia dubia", "Crustaceans"),
               ("Hyalella azteca", "Crustaceans"), ("Chironomus riparius", "Insects"),
               ("Lymnaea stagnalis", "Molluscs"), ("Brachionus calyciflorus", "Rotifers"),
               ("Danio rerio", "Fish"), ("Pimephales promelas", "Fish"), ("Oncorhynchus mykiss", "Fish"),
               ("Xenopus laevis", "Amphibians")]
    r = np.random.default_rng(seed)
    vals = 10 ** r.normal(1.6, 0.65, len(species))
    rows = [{"Species": s, "Taxonomic group": g, "Endpoint": "NOEC/EC10", "Value_ug_L": round(v, 2)}
            for (s, g), v in zip(species, vals)]
    rows.append({"Species": "Daphnia magna", "Taxonomic group": "Crustaceans", "Endpoint": "NOEC/EC10",
                 "Value_ug_L": round(vals[6] * 1.8, 2)})
    return pd.DataFrame(rows)


def example_monitoring(seed=21):
    """Two years of monthly surface-water monitoring at three sites (ng/L), simulated, with '<LOQ' entries."""
    r = np.random.default_rng(seed)
    subs = {"Diuron": (60, 0.8, 10), "Isoproturon": (40, 1.0, 10), "Nonylphenol": (150, 0.6, 50),
            "Fluoranthene": (4, 0.7, 2), "Benzo(a)pyrene": (0.5, 0.8, 0.1), "Nickel": (2500, 0.4, 500),
            "Cypermethrin": (0.05, 1.2, 0.03), "Terbutryn": (25, 0.9, 5)}
    site_factor = {"Upstream": 0.4, "WWTP outlet": 2.5, "Downstream": 1.2}
    rows = []
    for date in pd.date_range("2024-01-01", periods=24, freq="MS") + pd.Timedelta(days=14):
        season = 1 + 0.6 * np.sin(2 * np.pi * (date.month - 3) / 12)
        for site, f in site_factor.items():
            row = {"Date": date.strftime("%d/%m/%Y"), "Site": site}
            for name, (med, sd, loq) in subs.items():
                v = med * f * season * r.lognormal(0, sd)
                row[f"{name} (ng/L)"] = f"<{loq:g}" if v < loq else round(v, 3 if v < 1 else 1)
            rows.append(row)
    return pd.DataFrame(rows)


# Boron chronic toxicity data (mg/L) for 28 freshwater species, Canadian Council of Ministers of the Environment
# (2009) water quality guideline for boron; the reference dataset of the R packages ssddata/ssdtools.
CCME_BORON = [
    ("Oncorhynchus mykiss", "Fish", 2.1),
    ("Ictalurus punctatus", "Fish", 2.4),
    ("Micropterus salmoides", "Fish", 4.1),
    ("Brachydanio rerio", "Fish", 10),
    ("Carassius auratus", "Fish", 15.6),
    ("Pimephales promelas", "Fish", 18.3),
    ("Daphnia magna", "Invertebrate", 6),
    ("Opercularia bimarginata", "Invertebrate", 10),
    ("Ceriodaphnia dubia", "Invertebrate", 13.4),
    ("Entosiphon sulcatum", "Invertebrate", 15),
    ("Chironomus decorus", "Invertebrate", 20),
    ("Paramecium caudatum", "Invertebrate", 20),
    ("Rana pipiens", "Amphibian", 20.4),
    ("Bufo fowleri", "Amphibian", 48.6),
    ("Bufo americanus", "Amphibian", 50),
    ("Ambystoma jeffersonianum", "Amphibian", 70.7),
    ("Ambystoma maculatum", "Amphibian", 70.7),
    ("Rana sylvatica", "Amphibian", 70.7),
    ("Elodea canadensis", "Plant", 1),
    ("Spirodella polyrrhiza", "Plant", 1.8),
    ("Chlorella pyrenoidosa", "Plant", 2),
    ("Phragmites australis", "Plant", 4),
    ("Chlorella vulgaris", "Plant", 5.2),
    ("Selenastrum capricornutum", "Plant", 12.3),
    ("Scenedesmus subspicatus", "Plant", 30),
    ("Myriophyllum spicatum", "Plant", 34.2),
    ("Anacystis nidulans", "Plant", 50),
    ("Lemna minor", "Plant", 60),
]


def example_boron():
    return pd.DataFrame(CCME_BORON, columns=["Species", "Taxonomic group", "Value_mg_L"])
