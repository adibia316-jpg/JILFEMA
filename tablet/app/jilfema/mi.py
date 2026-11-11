"""Multiple imputation of missing values, as the R package mice: missing-data patterns (md.pattern), Little's MCAR
test, multiple imputation by chained equations with predictive mean matching (mice's algorithm, written here in
numpy), convergence traces, and pooling of results over the imputations with Rubin's rules (mice::pool)."""

import numpy as np
import pandas as pd
from scipy import stats


# ------------------------------------------------------------------------------------------------ patterns
def patterns(df):
    """Missing-data patterns as mice::md.pattern: one row per pattern (1 = observed, 0 = missing), its number of
    rows and number of missing columns; the last row gives the number of missing values per column. Columns are
    ordered from fewest to most missing."""
    order = df.isna().sum().sort_values(kind="stable").index
    obs = df[order].notna().astype(int)
    key = obs.astype(str).agg("".join, axis=1)
    rows = []
    for k, idx in key.groupby(key).groups.items():
        pat = obs.loc[idx[0]]
        rows.append({**{c: int(pat[c]) for c in order}, "Rows": len(idx), "Missing in pattern": int((pat == 0).sum())})
    tab = pd.DataFrame(rows).sort_values(["Missing in pattern", "Rows"], ascending=[True, False])
    tot = {c: int(df[c].isna().sum()) for c in order}
    tot.update({"Rows": len(df), "Missing in pattern": int(df.isna().sum().sum())})
    tab = pd.concat([tab, pd.DataFrame([tot], index=["Missing per column"])])
    tab.index = [f"Pattern {i + 1}" for i in range(len(tab) - 1)] + ["Missing per column"]
    return tab


# ------------------------------------------------------------------------------------------------ Little's test
def em_mvn(X, max_iter=500, tol=1e-8):
    """Maximum-likelihood mean and covariance of multivariate-normal data with missing values (EM algorithm)."""
    X = np.asarray(X, float)
    n, p = X.shape
    miss = np.isnan(X)
    mu = np.nanmean(X, axis=0)
    S = np.diag(np.nanvar(X, axis=0))
    for _ in range(max_iter):
        T1, T2 = np.zeros(p), np.zeros((p, p))
        for i in range(n):
            m, o = miss[i], ~miss[i]
            x = X[i].copy()
            C = np.zeros((p, p))
            if m.any():
                Soo_inv = np.linalg.pinv(S[np.ix_(o, o)])
                Smo = S[np.ix_(m, o)]
                x[m] = mu[m] + Smo @ Soo_inv @ (x[o] - mu[o])
                C[np.ix_(m, m)] = S[np.ix_(m, m)] - Smo @ Soo_inv @ Smo.T
            T1 += x
            T2 += np.outer(x, x) + C
        mu_new = T1 / n
        S_new = T2 / n - np.outer(mu_new, mu_new)
        done = np.max(np.abs(mu_new - mu)) < tol and np.max(np.abs(S_new - S)) < tol
        mu, S = mu_new, S_new
        if done:
            break
    return mu, S


def little_mcar(df):
    """Little's (1988) test that values are missing completely at random (MCAR). Returns chi², df, p and the
    number of patterns. A small p means the missingness depends on the observed values (not MCAR)."""
    X = df.to_numpy(float)
    X = X[~np.isnan(X).all(axis=1)]
    n, p = X.shape
    mu, S = em_mvn(X)
    miss = np.isnan(X)
    keys = ["".join("1" if v else "0" for v in row) for row in miss]
    d2, dof = 0.0, 0
    groups = pd.Series(range(n)).groupby(keys)
    for k, idx in groups.groups.items():
        o = ~miss[idx[0]]
        if not o.any():
            continue
        xbar = X[np.ix_(list(idx), o)].mean(axis=0)
        diff = xbar - mu[o]
        d2 += len(idx) * diff @ np.linalg.pinv(S[np.ix_(o, o)]) @ diff
        dof += int(o.sum())
    dof -= p
    pval = float(stats.chi2.sf(d2, dof)) if dof > 0 else np.nan
    return {"chi²": float(d2), "df": dof, "p-value": pval, "patterns": len(groups.groups)}


# ------------------------------------------------------------------------------------------------ imputation
def _pmm_draw(y_obs, X_obs, X_mis, rng, k=5, ridge=1e-5):
    """One imputation step of mice's "pmm" method (van Buuren 2018, algorithms 3.1 and 3.3): draw regression
    coefficients from their posterior, predict the missing rows with the drawn coefficients and the observed rows
    with the fitted ones (type-1 matching), and take the observed value of one of the k closest donors."""
    Xo = np.column_stack([np.ones(len(X_obs)), X_obs])
    Xm = np.column_stack([np.ones(len(X_mis)), X_mis])
    xtx = Xo.T @ Xo
    V = np.linalg.inv(xtx + np.diag(ridge * np.diag(xtx)))
    beta = V @ Xo.T @ y_obs
    resid = y_obs - Xo @ beta
    dof = max(len(y_obs) - Xo.shape[1], 1)
    sigma = np.sqrt(resid @ resid / rng.chisquare(dof))
    L = np.linalg.cholesky((V + V.T) / 2 + 1e-12 * np.eye(len(V)))
    beta_star = beta + sigma * L @ rng.standard_normal(len(beta))
    yhat_obs = Xo @ beta
    yhat_mis = Xm @ beta_star
    k = min(k, len(y_obs))
    out = np.empty(len(X_mis))
    for a in range(0, len(X_mis), 500):  # in blocks, to keep memory small for large tables
        d = np.abs(yhat_mis[a:a + 500, None] - yhat_obs[None, :])
        near = np.argpartition(d, k - 1, axis=1)[:, :k]
        pick = near[np.arange(len(near)), rng.integers(0, k, len(near))]
        out[a:a + 500] = y_obs[pick]
    return out


def mice(df, m=5, iters=10, seed=1, k_pmm=5, progress=None):
    """m imputed copies of the numeric DataFrame df by chained equations with predictive mean matching (k_pmm
    donors), as mice's default for numeric data. Each copy comes from its own chain of `iters` iterations, started
    from random draws of the observed values. Returns (list of DataFrames, traces): traces[column] is an array
    (iters × m) of the mean of the imputed values, to check convergence."""
    cols = list(df.columns)
    A0 = df.to_numpy(float)
    miss = np.isnan(A0)
    if (~miss).sum(axis=0).min() < 3:
        raise ValueError("Each column needs at least 3 observed values.")
    targets = [j for j in range(len(cols)) if miss[:, j].any()]
    if not targets:
        raise ValueError("No empty cells in the chosen columns.")
    rng = np.random.default_rng(seed)
    imps, traces = [], {cols[j]: np.zeros((iters, m)) for j in targets}
    for c in range(m):
        A = A0.copy()
        for j in targets:  # start: random draws from the observed values (mice's default)
            A[miss[:, j], j] = rng.choice(A0[~miss[:, j], j], miss[:, j].sum())
        for it in range(iters):
            for j in targets:
                o, mrows = ~miss[:, j], miss[:, j]
                others = [q for q in range(len(cols)) if q != j]
                A[mrows, j] = _pmm_draw(A[o, j], A[np.ix_(o, others)], A[np.ix_(mrows, others)], rng, k_pmm)
                traces[cols[j]][it, c] = A[mrows, j].mean()
            if progress:
                progress((c * iters + it + 1) / (m * iters))
        imps.append(pd.DataFrame(A, index=df.index, columns=cols))
    return imps, traces


def complete_long(imps):
    """All imputations stacked, as mice::complete(action = "long"): column .imp = 1…m."""
    return pd.concat([d.assign(**{".imp": k + 1}) for k, d in enumerate(imps)]).reset_index(names=".id")


# ------------------------------------------------------------------------------------------------ pooling
def rubin(estimates, variances, dfcom=np.inf):
    """Rubin's rules for one parameter: estimates and their squared standard errors from m imputations.
    Degrees of freedom as Barnard & Rubin (1999), as in mice::pool."""
    q = np.asarray(estimates, float)
    u = np.asarray(variances, float)
    m = len(q)
    qbar, ubar = q.mean(), u.mean()
    b = q.var(ddof=1) if m > 1 else 0.0
    t = ubar + (1 + 1 / m) * b
    lam = (1 + 1 / m) * b / t if t > 0 else 0.0
    if lam <= 0:
        dfp = dfcom
    else:
        df_old = (m - 1) / lam ** 2
        if np.isfinite(dfcom):
            df_obs = (dfcom + 1) / (dfcom + 3) * dfcom * (1 - lam)
            dfp = df_old * df_obs / (df_old + df_obs)
        else:
            dfp = df_old
    r = (1 + 1 / m) * b / ubar if ubar > 0 else 0.0
    fmi = (r + 2 / (dfp + 3)) / (r + 1) if np.isfinite(dfp) else lam
    se = np.sqrt(t)
    tq = stats.t.ppf(0.975, dfp) if np.isfinite(dfp) else stats.norm.ppf(0.975)
    p = 2 * (stats.t.sf(abs(qbar) / se, dfp) if np.isfinite(dfp) else stats.norm.sf(abs(qbar) / se)) if se > 0 else 0.0
    return {"Estimate": qbar, "SE": se, "CI low": qbar - tq * se, "CI high": qbar + tq * se, "df": dfp, "p-value": p,
            "Within variance": ubar, "Between variance": b, "FMI": fmi}


def pool_means(imps, cols):
    """Pooled mean of each column with its 95 % CI (Rubin's rules)."""
    rows = []
    for c in cols:
        est = [d[c].mean() for d in imps]
        var = [d[c].var(ddof=1) / len(d) for d in imps]
        rows.append({"Column": c, **rubin(est, var, dfcom=len(imps[0]) - 1)})
    return pd.DataFrame(rows)


def pool_regression(imps, y, xs):
    """Least-squares regression of y on xs in every imputation, pooled with Rubin's rules (mice::pool)."""
    import statsmodels.api as sm
    fits = []
    for d in imps:
        X = sm.add_constant(d[xs].astype(float), has_constant="add")
        fits.append(sm.OLS(d[y].astype(float), X).fit())
    names = fits[0].params.index
    dfcom = fits[0].df_resid
    rows = []
    for nm in names:
        r = rubin([f.params[nm] for f in fits], [f.bse[nm] ** 2 for f in fits], dfcom)
        rows.append({"Term": "Intercept" if nm == "const" else nm, **r})
    r2 = np.mean([f.rsquared for f in fits])
    return pd.DataFrame(rows), r2


def complete_case_regression(df, y, xs):
    import statsmodels.api as sm
    d = df[[y] + xs].dropna().astype(float)
    f = sm.OLS(d[y], sm.add_constant(d[xs], has_constant="add")).fit()
    ci = f.conf_int()
    out = pd.DataFrame({"Term": ["Intercept" if n == "const" else n for n in f.params.index],
                        "Estimate": f.params.values, "SE": f.bse.values, "CI low": ci[0].values,
                        "CI high": ci[1].values, "p-value": f.pvalues.values})
    return out, len(d)
