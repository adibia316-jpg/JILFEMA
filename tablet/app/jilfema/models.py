"""Linear mixed-effects models (repeated measures, random batches/plates/subjects) and generalised linear models
(counts, proportions, positive skewed data), with statsmodels. Results agree with R lme4 (REML) and R glm."""

import re
import warnings

import numpy as np
import pandas as pd
import statsmodels.api as sm
import statsmodels.formula.api as smf
from scipy import stats

FAMILIES = {
    "Poisson (counts)": (sm.families.Poisson, "log"),
    "Negative binomial (over-dispersed counts)": (sm.families.NegativeBinomial, "log"),
    "Binomial (proportions, yes/no)": (sm.families.Binomial, "logit"),
    "Gamma (positive, skewed: concentrations, times)": (sm.families.Gamma, "log"),
    "Gaussian (normal; same as regression)": (sm.families.Gaussian, "identity"),
}
LINKS = {"log": sm.families.links.Log, "logit": sm.families.links.Logit, "identity": sm.families.links.Identity,
         "probit": sm.families.links.Probit, "inverse": sm.families.links.InversePower}


def q(name):
    """A column name usable in a model formula."""
    return f'Q("{name}")' if not re.fullmatch(r"[A-Za-z_][A-Za-z0-9_]*", str(name)) else str(name)


def rhs(fixed, categorical=(), interactions=False):
    terms = [f"C({q(f)})" if f in categorical else q(f) for f in fixed]
    if not terms:
        return "1"
    return " * ".join(terms) if interactions and len(terms) > 1 else " + ".join(terms)


def _clean_names(index):
    out = []
    for n in index:
        n = re.sub(r'Q\("([^"]*)"\)', r"\1", str(n))
        n = re.sub(r"C\(([^)]*)\)\[T\.([^\]]*)\]", r"\1 = \2", n)
        out.append(n)
    return out


def coef_table(res, exp=False, level=0.95):
    ci = res.conf_int(alpha=1 - level)
    tab = pd.DataFrame({"Term": _clean_names(res.params.index), "Estimate": res.params.values,
                        "SE": res.bse.values, "CI low": ci.iloc[:, 0].values, "CI high": ci.iloc[:, 1].values,
                        "p-value": res.pvalues.values})
    if exp:
        tab["exp(Estimate)"] = np.exp(tab["Estimate"])
        tab["exp CI low"] = np.exp(tab["CI low"])
        tab["exp CI high"] = np.exp(tab["CI high"])
    return tab


# ------------------------------------------------------------------------------------------------ GLM
def glm(df, response, fixed, family="Poisson (counts)", categorical=(), interactions=False, trials=None,
        offset=None, link=None):
    """Generalised linear model. Binomial: response = successes with `trials` column, or 0/1 values.
    offset: column whose log is used as offset (e.g. volume or time observed, for rates).
    Returns (result, summary dict)."""
    fam_cls, default_link = FAMILIES[family]
    lk = LINKS[link or default_link]()
    cols = [response] + list(fixed) + [c for c in (trials, offset) if c]
    d = df[cols].dropna()
    kw = {"offset": np.log(d[offset].astype(float))} if offset else {}
    resp = q(response)
    if family.startswith("Binomial") and trials:  # successes out of trials, as R's cbind(successes, failures)
        d = d[d[trials] > 0].copy()
        d["_prop"] = d[response] / d[trials]
        kw["var_weights"] = d[trials].astype(float)
        resp = "_prop"
    formula = f"{resp} ~ {rhs(fixed, categorical, interactions)}"
    if family.startswith("Negative"):
        # NB2 with the dispersion estimated by maximum likelihood (as R MASS::glm.nb, theta = 1/alpha)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            nb = smf.negativebinomial(formula, d, **kw).fit(disp=0, maxiter=500)
        alpha = float(nb.params["alpha"])
        res = _NB(nb)
        mu = nb.predict(d, **({"offset": kw["offset"]} if "offset" in kw else {}))
        y = d[response].astype(float)
        pearson = float(np.sum((y - mu) ** 2 / (mu + alpha * mu ** 2)))
        dfr = float(nb.df_resid)
        info = {"n": int(nb.nobs), "Log-likelihood": float(nb.llf), "AIC": float(nb.aic), "df residual": dfr,
                "Dispersion α (NB2; θ = 1/α)": alpha, "Pearson χ²/df (dispersion)": pearson / dfr}
        return res, info
    res = smf.glm(formula, d, family=fam_cls(link=lk), **kw).fit()
    disp = float(res.pearson_chi2 / res.df_resid) if res.df_resid > 0 else np.nan
    info = {"n": int(res.nobs), "Deviance": float(res.deviance), "df residual": float(res.df_resid),
            "AIC": float(res.aic), "Pearson χ²/df (dispersion)": disp}
    if family.startswith(("Poisson", "Binomial")) and disp > 1.5:
        info["Note"] = ("over-dispersion (χ²/df > 1.5): standard errors are too small — use the negative binomial "
                        "(counts) or check for missing predictors" if family.startswith("Poisson") else
                        "over-dispersion (χ²/df > 1.5): standard errors are too small — consider a quasi-binomial "
                        "approach or a random effect for the replicate")
    return res, info


class _NB:
    """Negative-binomial result without the dispersion row, with Pearson residuals and fitted means."""

    def __init__(self, r):
        self._r = r
        keep = [k for k in r.params.index if k != "alpha"]
        self.params, self.bse, self.pvalues = r.params[keep], r.bse[keep], r.pvalues[keep]
        self._keep = keep
        mu = r.predict()
        a = float(r.params["alpha"])
        self.fittedvalues = mu
        self.resid_pearson = (r.model.endog - mu) / np.sqrt(mu + a * mu ** 2)

    def conf_int(self, alpha=0.05):
        return self._r.conf_int(alpha).loc[self._keep]


# ------------------------------------------------------------------------------------------------ mixed model
def mixed(df, response, fixed, group, categorical=(), interactions=False, random_slope=None, reml=True):
    """Linear mixed model: fixed effects + random intercept per `group` (optionally a random slope for one
    continuous variable). Returns (result, summary dict, fixed-effects table, variance table)."""
    cols = [response] + list(fixed) + [group] + ([random_slope] if random_slope and random_slope not in fixed else [])
    d = df[cols].dropna().copy()
    d["_grp"] = d[group].astype(str)
    if d["_grp"].nunique() < 2:
        raise ValueError("A mixed model needs at least two independent random groups.")
    re_formula = f"~{q(random_slope)}" if random_slope else "1"
    model = smf.mixedlm(f"{q(response)} ~ {rhs(fixed, categorical, interactions)}", d, groups=d["_grp"],
                        re_formula=re_formula)
    res, fallback = None, None
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")  # convergence status is reported below
        for method in ("lbfgs", "bfgs", "powell", "nm"):
            try:
                fitted = model.fit(reml=reml, method=method)
                if not (np.isfinite(fitted.llf) and np.isfinite(fitted.fe_params).all()
                        and np.isfinite(np.asarray(fitted.cov_re)).all() and np.isfinite(fitted.scale)):
                    continue
                if fallback is None or fitted.llf > fallback.llf:
                    fallback = fitted
                if fitted.converged:
                    res = fitted
                    break
            except (np.linalg.LinAlgError, ValueError):
                continue
    if res is None:
        res = fallback
    if res is None:
        raise ValueError("The mixed model could not be fitted (too few groups or observations per group?).")
    k_fe = len(res.fe_params)
    ci = res.conf_int().iloc[:k_fe]
    fe = pd.DataFrame({"Term": _clean_names(res.fe_params.index), "Estimate": res.fe_params.values,
                       "SE": res.bse_fe.values, "CI low": ci.iloc[:, 0].values, "CI high": ci.iloc[:, 1].values,
                       "p-value": res.pvalues.iloc[:k_fe].values})
    cov = res.cov_re
    var_rows = [{"Component": f"{group}: intercept", "Variance": float(cov.iloc[0, 0]),
                 "SD": float(np.sqrt(cov.iloc[0, 0]))}]
    if random_slope:
        var_rows.append({"Component": f"{group}: slope of {random_slope}", "Variance": float(cov.iloc[1, 1]),
                         "SD": float(np.sqrt(cov.iloc[1, 1]))})
        var_rows.append({"Component": "Correlation intercept–slope",
                         "Variance": float(cov.iloc[0, 1] / np.sqrt(cov.iloc[0, 0] * cov.iloc[1, 1])),
                         "SD": np.nan})
    var_rows.append({"Component": "Residual", "Variance": float(res.scale), "SD": float(np.sqrt(res.scale))})
    icc = float(cov.iloc[0, 0] / (cov.iloc[0, 0] + res.scale))
    info = {"n": int(res.nobs), "Groups": int(d["_grp"].nunique()), "ICC (share of variance between groups)": icc,
            "Method": "REML" if reml else "ML", "Converged": bool(res.converged)}
    if not reml:
        info["AIC"] = float(res.aic)
        info["Log-likelihood"] = float(res.llf)
    notes = []
    if d["_grp"].nunique() < 5:
        notes.append("fewer than 5 groups: the between-group variance is poorly estimated")
    if not res.converged:
        notes.append("the fit did not fully converge — simplify the random part (e.g. drop the random slope)")
    if cov.iloc[0, 0] < 1e-8 * max(res.scale, 1e-300):
        notes.append("the between-group variance is estimated as 0: the groups do not differ beyond the residual "
                     "variation")
    if notes:
        info["Note"] = "; ".join(notes)
    return res, info, fe, pd.DataFrame(var_rows)


def lr_test_random(df, response, fixed, group, categorical=(), interactions=False):
    """Likelihood-ratio test of the random intercept (ML fits; p halved for the boundary, Self & Liang 1987)."""
    _, info_m, _, _ = mixed(df, response, fixed, group, categorical, interactions, reml=False)
    d = df[[response] + list(fixed) + [group]].dropna()
    ols = smf.ols(f"{q(response)} ~ {rhs(fixed, categorical, interactions)}", d).fit()
    if not np.isfinite(info_m["Log-likelihood"]) or not np.isfinite(ols.llf):
        raise ValueError("The likelihood-ratio test requires finite fitted log-likelihoods.")
    lr = max(2 * (info_m["Log-likelihood"] - ols.llf), 0.0)
    return lr, 1.0 if lr == 0 else 0.5 * stats.chi2.sf(lr, 1)


def example_repeated(seed=6):
    """Algal growth (OD) in 4 treatments × 4 replicate flasks measured on days 0–4."""
    rng = np.random.default_rng(seed)
    rows = []
    for t, rate in [("Control", 0.45), ("Low", 0.40), ("Medium", 0.30), ("High", 0.15)]:
        for r in range(1, 5):
            flask = rng.normal(0, 0.05)
            for day in range(5):
                rows.append({"Treatment": t, "Flask": f"{t[:3]}-{r}", "Day": day,
                             "log_OD": np.log(0.02) + (rate + flask * 0.3) * day + rng.normal(0, 0.06)})
    return pd.DataFrame(rows)


def example_counts(seed=9):
    """Invertebrate counts in kick samples: 3 sites × 2 seasons × 6 samples, sampled area varies (offset)."""
    rng = np.random.default_rng(seed)
    rows = []
    for site, base in [("Upstream", 3.4), ("Outfall", 2.6), ("Downstream", 3.0)]:
        for season, s in [("Spring", 0.3), ("Autumn", 0.0)]:
            for k in range(6):
                area = rng.choice([0.5, 1.0, 1.5])
                mu = area * np.exp(base + s)
                rows.append({"Site": site, "Season": season, "Sample": f"{site[:2]}-{season[:2]}-{k + 1}",
                             "Area_m2": area, "Count": int(rng.negative_binomial(8, 8 / (8 + mu)))})
    return pd.DataFrame(rows)
