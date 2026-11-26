"""Power and sample-size planning: how many replicates or samples are needed to detect an effect, or what an
existing design can detect. t-tests, ANOVA and proportions use statsmodels (results agree with G*Power); correlation
uses Fisher's z; the minimum detectable difference (MDD) of a NOEC design uses the exact Dunnett critical value
(OECD 2006); the precision of an EC50 is estimated by simulating the planned design and fitting it."""

import math

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.power import FTestAnovaPower, NormalIndPower, TTestIndPower, TTestPower
from statsmodels.stats.proportion import proportion_effectsize

from jilfema import ecotox as E


def _ceil(v):
    return int(math.ceil(v - 1e-9))


# ------------------------------------------------------------------------------------------------ effect sizes
def cohen_d(diff, sd):
    return abs(diff) / sd


def cohen_f(means, sd):
    m = np.asarray(means, float)
    return float(np.sqrt(np.mean((m - m.mean()) ** 2)) / sd)


# ------------------------------------------------------------------------------------------------ t, ANOVA, prop.
def two_groups(d, alpha=0.05, power=None, n=None, paired=False, alternative="two-sided"):
    """n per group (or pairs) for effect size d, or the power for n."""
    an = TTestPower() if paired else TTestIndPower()
    if n is None:
        return _ceil(an.solve_power(d, alpha=alpha, power=power, alternative=alternative))
    return float(an.power(d, n, alpha, alternative=alternative))


def anova(f, k, alpha=0.05, power=None, n=None):
    """n per group for Cohen's f and k groups, or the power for n per group."""
    an = FTestAnovaPower()
    if n is None:
        return _ceil(an.solve_power(f, alpha=alpha, power=power, k_groups=k) / k)
    return float(an.power(f, n * k, alpha, k_groups=k))


def proportions(p1, p2, alpha=0.05, power=None, n=None):
    """n per group to detect p1 vs p2 (arcsine effect size h), or the power for n per group."""
    h = abs(proportion_effectsize(p1, p2))
    an = NormalIndPower()
    if n is None:
        return _ceil(an.solve_power(h, alpha=alpha, power=power))
    return float(an.power(h, n, alpha))


def correlation(r, alpha=0.05, power=None, n=None):
    """n to detect a correlation r (two-sided, Fisher z), or the power for n."""
    from scipy.optimize import brentq
    r, alpha = float(r), float(alpha)
    if not np.isfinite(r) or abs(r) >= 1 or not 0 < alpha < 1:
        raise ValueError("Use a finite correlation strictly between −1 and 1 and alpha between 0 and 1.")
    z = np.arctanh(abs(r))
    za = stats.norm.ppf(1 - alpha / 2)
    def achieved(count):
        delta = z * np.sqrt(count - 3)
        return float(stats.norm.sf(za - delta) + stats.norm.cdf(-za - delta))
    if n is not None:
        if not np.isfinite(n) or n <= 3:
            raise ValueError("Fisher-z planning requires more than three pairs.")
        return achieved(n)
    if power is None or not alpha < power < 1 or r == 0:
        raise ValueError("Sample-size planning needs a nonzero effect and target power between alpha and 1.")
    if achieved(4) >= power:
        return 4
    if z*z == 0:
        raise ValueError("This effect is too small for numerical sample-size planning.")
    upper = max(8., ((za + stats.norm.ppf(power)) / z)**2 + 4)
    if not np.isfinite(upper):
        raise ValueError("This effect is too small for numerical sample-size planning.")
    while achieved(upper) < power:
        upper *= 2
    return _ceil(brentq(lambda count: achieved(count) - power, 4., upper))


def curve(fn, ns, **kw):
    """Power for each n (for a power curve)."""
    return [fn(n=int(n), **kw) for n in ns]


# ------------------------------------------------------------------------------------------------ NOEC design
def mdd(n_rep, k_treat, cv, alpha=0.05, power=0.5, n_ctrl=None):
    """Minimum detectable difference (% of the control) of a Dunnett test with k_treat treatments of n_rep
    replicates and the control (n_ctrl, default n_rep) at coefficient of variation cv (%). power = 0.5 gives the
    MDD as defined in OECD (2006); higher power adds the t quantile for the power."""
    n0 = n_ctrl or n_rep
    df = n0 + k_treat * n_rep - (k_treat + 1)
    t_crit = E.dunnett_critical(n0, [n_rep] * k_treat, df, alpha)
    t_pow = stats.t.ppf(power, df) if power != 0.5 else 0.0
    return float((t_crit + t_pow) * cv * np.sqrt(1 / n0 + 1 / n_rep))


def reps_for_mdd(target, k_treat, cv, alpha=0.05, power=0.5, max_n=50):
    """Smallest number of replicates per treatment (and control) for an MDD ≤ target (% of control)."""
    for n in range(2, max_n + 1):
        if mdd(n, k_treat, cv, alpha, power) <= target:
            return n
    return None


# ------------------------------------------------------------------------------------------------ EC50 precision
def ec50_precision(concs, n_rep, ec50, slope, cv, n_ctrl=None, model="Log-logistic", n_sim=200, seed=1,
                   limits="3", progress=None, alpha=0.05):
    """Simulate the planned design (continuous response, control level 100, residual SD = cv % of the control)
    and fit it: median ratio of the (1 − alpha) CI limits of the EC50, share of designs with a ratio ≤ 2 and ≤ 4, the
    coverage of the true EC50 and the share of fits that failed."""
    rng = np.random.default_rng(seed)
    concs = np.asarray([c for c in concs if c > 0], float)
    x = np.r_[np.zeros(n_ctrl or n_rep), np.repeat(concs, n_rep)]
    truth = np.where(x > 0, 100 / (1 + (np.where(x > 0, x, 1) / ec50) ** slope), 100.0)
    fix_c = 0.0 if limits == "3" else None
    ratios, cover, failed = [], 0, 0
    for i in range(n_sim):
        y = truth + rng.normal(0, cv, len(x))
        try:
            f = E.fit_continuous(x, y, model, fix_c=fix_c)
            est, lo, hi, _ = f.ecx(50, level=1 - alpha)
            if not (np.isfinite(lo) and np.isfinite(hi) and lo > 0):
                raise ValueError
            ratios.append(hi / lo)
            cover += lo <= ec50 <= hi
        except (ValueError, np.linalg.LinAlgError):
            failed += 1
        if progress and (i + 1) % 10 == 0:
            progress((i + 1) / n_sim)
    r = np.array(ratios)
    ok = max(len(r), 1)
    return {"Median CI ratio (upper/lower)": float(np.median(r)) if len(r) else np.nan,
            "Share with ratio ≤ 2 (%)": 100 * float(np.mean(r <= 2)) if len(r) else 0.0,
            "Share with ratio ≤ 4 (%)": 100 * float(np.mean(r <= 4)) if len(r) else 0.0,
            "Coverage of the true EC50 (%)": 100 * cover / ok, "Failed fits (%)": 100 * failed / n_sim,
            "Simulations": n_sim}


def table_of(results):
    return pd.DataFrame([{"Quantity": k, "Value": v} for k, v in results.items()])
