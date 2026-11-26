"""Model fitting shared by the DoE tabs: factor coding, term building, reduction and diagnostics tests.

Factors are renamed F0, F1, … internally so names such as "C" or "I" never clash with
patsy's C() and I() functions. Numeric factors are coded to −1…+1 from the data range;
text factors (or numbers marked categorical) enter the model as categorical terms.
"""

import itertools
import re

import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy import stats

ORDERS = ["Linear (main effects)", "Linear + interactions", "Quadratic (full response surface)"]

TRANSFORMS = {
    "None": (lambda y, lam: y, lambda z, lam: z),
    "log10": (lambda y, lam: np.log10(y), lambda z, lam: 10 ** z),
    "ln": (lambda y, lam: np.log(y), lambda z, lam: np.exp(z)),
    "Square root": (lambda y, lam: np.sqrt(y), lambda z, lam: z ** 2),
    "Inverse (1/y)": (lambda y, lam: 1 / y, lambda z, lam: 1 / z),
    "Box-Cox (λ)": (lambda y, lam: np.log(y) if lam == 0 else (y ** lam - 1) / lam,
                    lambda z, lam: np.exp(z) if lam == 0 else np.power(np.clip(lam * z + 1, 1e-12, None), 1 / lam)),
}


class Coding:
    """Maps real factor columns to model variables F0, F1, … and back."""

    def __init__(self, d, factors, categorical=()):
        self.factors = list(factors)
        self.var = {f: f"F{i}" for i, f in enumerate(self.factors)}
        self.cat = [f for f in self.factors if f in categorical or not pd.api.types.is_numeric_dtype(d[f])]
        self.num = [f for f in self.factors if f not in self.cat]
        self.lo = {f: float(d[f].min()) for f in self.num}
        self.hi = {f: float(d[f].max()) for f in self.num}
        self.levels = {f: sorted(d[f].dropna().astype(str).unique().tolist()) for f in self.cat}
        self.n_levels = {f: d[f].nunique() for f in self.num}

    def mid(self, f):
        return (self.lo[f] + self.hi[f]) / 2

    def half(self, f):
        return (self.hi[f] - self.lo[f]) / 2 or 1.0

    def encode(self, d):
        out = pd.DataFrame(index=d.index)
        for f in self.factors:
            if f in self.cat:
                out[self.var[f]] = d[f].astype(str)
            else:
                out[self.var[f]] = (d[f].astype(float) - self.mid(f)) / self.half(f)
        return out

    def to_actual(self, f, coded):
        return self.mid(f) + np.asarray(coded) * self.half(f)

    def term(self, f):
        v = self.var[f]
        return f"C({v})" if f in self.cat else v

    def terms(self, order):
        main = [self.term(f) for f in self.factors]
        out = list(main)
        if order != ORDERS[0]:
            out += [f"{a}:{b}" for a, b in itertools.combinations(main, 2)]
        if order == ORDERS[2]:
            out += [f"I({self.var[f]}**2)" for f in self.num if self.n_levels[f] >= 3]
        return out

    def pretty(self, text):
        """Turn model term / parameter names back into the user's factor names."""
        names = {v: f for f, v in self.var.items()}
        names["BLK"] = "Block"

        def sub(m):
            if m.group(1):
                return f"{names[m.group(1)]}²"
            if m.group(2):
                lvl = f"[{m.group(3)}]" if m.group(3) is not None else ""
                return f"{names[m.group(2)]}{lvl}"
            return names[m.group(4)]

        pat = r"I\(\s*(F\d+)\s*\*\*\s*2\s*\)|C\((F\d+|BLK)\)(?:\[T\.([^\]]*)\])?|\b(F\d+|BLK)\b"
        return re.sub(pat, sub, text).replace(":", " × ")


def term_vars(term):
    return set(re.findall(r"F\d+", term))


def is_parent_of(t, o):
    """True when term t is contained in the higher-order term o (e.g. A in A:B, or A in A²)."""
    vt, vo = term_vars(t), term_vars(o)
    return vt <= vo and (len(vo) > len(vt) or ("**" in o and "**" not in t))


def hierarchical_backward(data, y, terms, alpha=0.10, extra=""):
    """Remove the least significant term (p > alpha) one at a time, never dropping a term
    that is contained in a higher-order term still in the model."""
    terms = list(terms)
    removed = []
    while len(terms) > 1:
        model = fit(data, y, terms, extra)
        if model.df_resid <= 0:
            break
        an = anova(model)
        candidates = []
        for t in terms:
            if t not in an.index:
                continue
            if not any(o != t and is_parent_of(t, o) for o in terms):
                candidates.append((an.loc[t, "PR(>F)"], t))
        if not candidates:
            break
        p, worst = max(candidates)
        if p <= alpha:
            break
        terms.remove(worst)
        removed.append((worst, p))
    return terms, removed


def formula(y, terms, extra=""):
    rhs = " + ".join(terms) if terms else "1"
    return f"{y} ~ {rhs}{extra}"


def fit(data, y, terms, extra=""):
    return smf.ols(formula(y, terms, extra), data=data).fit()


def anova(model):
    import statsmodels.api as sm
    return sm.stats.anova_lm(model, typ=2)


def predicted_r2(model):
    h = model.get_influence().hat_matrix_diag
    y = model.model.endog
    if not np.isfinite(h).all() or np.any(1 - h <= 1e-10) or np.ptp(y) == 0:
        return np.nan  # leave-one-out prediction cannot be estimated for saturated/high-leverage designs
    press = np.sum((model.resid / (1 - h)) ** 2)
    return 1 - press / np.sum((y - y.mean()) ** 2)


def lack_of_fit(model, design_cols):
    """Lack-of-fit F test using replicated design points as pure error."""
    d = pd.DataFrame(model.model.data.frame)[design_cols].round(8).astype(str)
    key = d.apply(lambda r: "|".join(r), axis=1)
    y = pd.Series(model.model.endog, index=d.index)
    groups = y.groupby(key)
    n, m = len(y), groups.ngroups
    ss_pe = float(sum(((g - g.mean()) ** 2).sum() for _, g in groups))
    df_pe = n - m
    df_lof = m - len(model.params)
    if df_pe <= 0 or df_lof <= 0 or ss_pe <= 0:
        return None
    ss_lof = model.ssr - ss_pe
    tolerance = 20 * np.finfo(float).eps * n * max(abs(model.ssr), ss_pe, np.finfo(float).tiny)
    if ss_lof < -tolerance:
        return None  # replication grouping is not nested in this fitted model
    ss_lof = max(0., ss_lof)
    f = (ss_lof / df_lof) / (ss_pe / df_pe)
    return {"F": f, "p": stats.f.sf(f, df_lof, df_pe), "df_lof": df_lof, "df_pe": df_pe}


def curvature_test(coded, y, num_vars):
    """Centre-point curvature test for 2-level designs (Montgomery): compares the mean of the
    factorial points with the mean of the centre points, using centre replicates as pure error."""
    X = coded[num_vars].to_numpy(float)
    centre = np.all(np.isclose(X, 0, atol=1e-6), axis=1)
    corner = np.all(np.isclose(np.abs(X), 1, atol=1e-6), axis=1)
    y = np.asarray(y, float)
    nc, nf = centre.sum(), corner.sum()
    if nc < 2 or nf < 2 or (nc + nf) != len(y):
        return None
    yc, yf = y[centre], y[corner]
    ss = nf * nc * (yf.mean() - yc.mean()) ** 2 / (nf + nc)
    ms_pe = yc.var(ddof=1)
    if ms_pe <= 0:
        return None
    f = ss / ms_pe
    return {"F": f, "p": stats.f.sf(f, 1, nc - 1), "diff": yc.mean() - yf.mean(), "n_centre": int(nc)}


def boxcox_profile(data, y_name, terms, extra=""):
    """Box-Cox profile for a regression model (Box & Draper): SSE of the geometric-mean-scaled
    transformed response over a λ grid, with the approximate 95 % confidence interval."""
    y = data[y_name].to_numpy(float)
    if np.any(y <= 0):
        return None
    gm = np.exp(np.mean(np.log(y)))
    lams = np.round(np.linspace(-3, 3, 121), 3)
    sse = []
    for lam in lams:
        z = gm * np.log(y) if lam == 0 else (y ** lam - 1) / (lam * gm ** (lam - 1))
        sse.append(fit(data.assign(**{y_name: z}), y_name, terms, extra).ssr)
    sse = np.array(sse)
    df = fit(data, y_name, terms, extra).df_resid
    if df <= 0:
        return None
    best = lams[np.argmin(sse)]
    limit = sse.min() * (1 + stats.t.ppf(0.975, df) ** 2 / df)
    inside = lams[sse <= limit]
    lo_ci, hi_ci = inside.min(), inside.max()
    if lo_ci <= 1 <= hi_ci:
        rec = "None"
    else:
        named = {-1: "Inverse (1/y)", 0: "ln", 0.5: "Square root"}
        rec = next((named[v] for v in sorted(named, key=lambda v: abs(v - best)) if lo_ci <= v <= hi_ci),
                   "Box-Cox (λ)")
    return {"lams": lams, "sse": sse, "best": float(best), "ci": (float(lo_ci), float(hi_ci)),
            "limit": limit, "recommend": rec}


def lenth_pse(effects):
    e = np.abs(np.asarray(effects, float))
    s0 = 1.5 * np.median(e)
    trimmed = e[e < 2.5 * s0]
    return 1.5 * np.median(trimmed) if trimmed.size else s0


def dong_critical(effects, alpha=0.05):
    """Dong's algorithm (as used in robustness testing): critical effect from negligible effects."""
    e = np.abs(np.asarray(effects, float))
    s0 = 1.5 * np.median(e)
    small = e[e <= 2.5 * s0]
    m = len(small)
    if m == 0:
        return np.nan, np.nan
    s1 = np.sqrt(np.sum(small ** 2) / m)
    return stats.t.ppf(1 - alpha / 2, m) * s1, s1


def posterior_draws(model, n, rng):
    """Draws of (beta, sigma) from the posterior predictive under a non-informative prior,
    used for Monte Carlo design-space probabilities."""
    df = model.df_resid
    sigma2 = model.ssr / rng.chisquare(df, n)
    L = np.linalg.cholesky(model.normalized_cov_params + 1e-12 * np.eye(len(model.params)))
    z = rng.standard_normal((len(model.params), n))
    beta = model.params.to_numpy()[:, None] + (L @ z) * np.sqrt(sigma2)
    return beta, np.sqrt(sigma2)


def design_matrix(model, grid):
    """Model matrix for new settings (works with statsmodels' older `design_info` and newer `model_spec`)."""
    from patsy import build_design_matrices
    data = model.model.data
    spec = getattr(data, "model_spec", None) or getattr(data, "design_info")
    return np.asarray(build_design_matrices([spec], grid)[0])
