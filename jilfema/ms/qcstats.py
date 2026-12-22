"""Methods from Bioconductor packages for LC-MS data, re-implemented from their publications (no R code used).

- **QC-based signal-drift and batch correction** (statTarget QC-RLSC, Luan et al. 2018; pmp QC-RSC, Kirwan et al.
  2013; Dunn et al. 2011): for every feature, a smooth curve of log intensity against injection order is fitted
  through the pooled QC injections of each batch (LOWESS, or linear with few QCs) and every injection is divided by
  the curve and multiplied by the median of the QCs; batches are aligned to the overall QC median. QC RSD before
  and after shows the gain.
- **Moderated t-test** (limma, Smyth 2004): feature variances are shrunk towards a common prior estimated from all
  features (empirical Bayes), which makes tests with few replicates more reliable.
- **PLS-DA and OPLS-DA** (ropls, Thévenot et al. 2015; Trygg & Wold 2002): one predictive and orthogonal
  components, R²X, R²Y, Q² (cross-validated), VIP, and a permutation test of R²Y and Q².
- **Precursor ion purity** (msPurity, Lawson et al. 2017): the share of the intensity in the isolation window of
  an MS/MS scan (from the MS1 scan before it) that belongs to the precursor and its isotopes; a low purity means a
  chimeric spectrum.
- **Automatic settings** (AutoTuner, McLean & Kujawinski 2020; IPO, Libiseller et al. 2015): mass deviation and peak
  width estimated from the data of one injection.
- **Run quality metrics** (MsQuality, Naake et al. 2023): per injection TIC, scans, scan interval, MS/MS count,
  features, retention time of the TIC median, with outliers flagged (robust z > 3).
"""

import numpy as np
import pandas as pd
from scipy import special, stats

C13 = 1.003355


# ------------------------------------------------------------------------------------------------ drift correction
DRIFT_METHODS = ["LOWESS (QC-RLSC)", "Cubic smoothing spline (notame)"]


def _fit_curve(order_qc, y_qc, order_all, frac=0.75, method=DRIFT_METHODS[0]):
    ok = np.isfinite(y_qc)
    x, y = order_qc[ok], y_qc[ok]
    if len(x) < 2:
        return np.full(len(order_all), np.nanmedian(y) if len(y) else np.nan)
    if len(x) < 5:
        b = np.polyfit(x, y, 1)
        return np.polyval(b, order_all)
    if method == DRIFT_METHODS[1]:
        from scipy.interpolate import make_smoothing_spline
        o = np.argsort(x)
        xs, ys = x[o], y[o]
        xs, first = np.unique(xs, return_index=True)
        ys = np.array([np.mean(y[o][x[o] == v]) for v in xs])
        if len(xs) < 5:
            return np.polyval(np.polyfit(xs, ys, 1), order_all)
        # smoothing chosen by generalised cross-validation (as smooth.spline in notame)
        spl = make_smoothing_spline(xs, ys)
        return spl(np.clip(order_all, xs.min(), xs.max()))
    from statsmodels.nonparametric.smoothers_lowess import lowess
    f = lowess(y, x, frac=frac, it=1, return_sorted=True)
    gx, idx = np.unique(f[:, 0], return_index=True)
    gy = f[idx, 1]
    fit = np.interp(order_all, gx, gy)
    # outside the QC range: hold the end values (no extrapolation)
    return fit


def drift_correct(table, info, samples, frac=0.75, min_qc=3, method=DRIFT_METHODS[0]):
    """QC-based correction of the sample columns of a feature table. info: DataFrame with Sample, Type (QC …),
    Order (injection order) and optional Batch. Returns (corrected table, report DataFrame per feature with QC RSD
    before/after)."""
    inf = info.set_index("Sample").loc[[s for s in samples if s in set(info["Sample"])]]
    order = pd.to_numeric(inf["Order"], errors="coerce") if "Order" in inf else \
        pd.Series(np.arange(len(inf), dtype=float), index=inf.index)
    batch = inf["Batch"].astype(str) if "Batch" in inf else pd.Series("1", index=inf.index)
    qc = inf.index[inf["Type"] == "QC"]
    if len(qc) < min_qc:
        raise ValueError(f"Drift correction needs at least {min_qc} pooled QC injections ({len(qc)} found).")
    A = table[list(inf.index)].astype(float)
    L = np.log(A.where(A > 0))
    out = L.copy()
    for b in batch.unique():
        cols = batch.index[batch == b]
        qcb = [c for c in cols if c in qc]
        if len(qcb) < 2:
            continue
        xo = order[cols].to_numpy(float)
        xq = order[qcb].to_numpy(float)
        for f in L.index:
            yq = L.loc[f, qcb].to_numpy(float)
            curve = _fit_curve(xq, yq, xo, frac, method)
            # hold the curve flat outside the QC range
            curve = np.where(xo < xq.min(), _fit_curve(xq, yq, np.array([xq.min()]), frac, method)[0], curve)
            curve = np.where(xo > xq.max(), _fit_curve(xq, yq, np.array([xq.max()]), frac, method)[0], curve)
            out.loc[f, cols] = L.loc[f, cols].to_numpy(float) - curve + np.nanmedian(yq)
    # align batches to the overall QC median
    overall = out[list(qc)].median(axis=1)
    for b in batch.unique():
        cols = batch.index[batch == b]
        qcb = [c for c in cols if c in qc]
        if qcb:
            out[cols] = out[cols].sub(out[qcb].median(axis=1) - overall, axis=0)
    corrected = table.copy()
    corrected[list(inf.index)] = np.exp(out)

    def rsd(T):
        q = T[list(qc)].astype(float)
        return 100 * q.std(axis=1, ddof=1) / q.mean(axis=1)
    rep = pd.DataFrame({"QC RSD before %": rsd(table), "QC RSD after %": rsd(corrected)})
    return corrected, rep


# ------------------------------------------------------------------------------------------------ moderated t
def _trigamma_inverse(x):
    """Solve trigamma(y) = x (Newton, as in limma)."""
    x = np.asarray(x, float)
    y = 0.5 + 1 / x
    for _ in range(50):
        tri = special.polygamma(1, y)
        dif = tri * (1 - tri / x) / special.polygamma(2, y)
        y = y + dif
        if np.all(np.abs(dif / y) < 1e-8):
            break
    return y


def squeeze_var(s2, df):
    """Empirical-Bayes prior (s0², d0) and posterior variances (Smyth 2004, fitFDist)."""
    s2 = np.asarray(s2, float)
    ok = np.isfinite(s2) & (s2 > 0)
    z = np.log(s2[ok])
    e = z - special.digamma(df / 2) + np.log(df / 2)
    emean = e.mean()
    evar = np.var(e, ddof=1) - special.polygamma(1, df / 2)
    if evar > 0:
        d0 = 2 * _trigamma_inverse(evar)
        s02 = np.exp(emean + special.digamma(d0 / 2) - np.log(d0 / 2))
    else:
        d0, s02 = np.inf, np.exp(emean)
    post = (d0 * s02 + df * s2) / (d0 + df) if np.isfinite(d0) else np.full_like(s2, s02)
    return s02, d0, post


def moderated_t(La, Lb):
    """limma-style moderated t-test of two groups (rows = features, log scale). Returns (t, p, d0)."""
    La, Lb = np.asarray(La, float), np.asarray(Lb, float)
    na, nb = np.sum(np.isfinite(La), axis=1), np.sum(np.isfinite(Lb), axis=1)
    ma, mb = np.nanmean(La, axis=1), np.nanmean(Lb, axis=1)
    ss = np.nansum((La - ma[:, None]) ** 2, axis=1) + np.nansum((Lb - mb[:, None]) ** 2, axis=1)
    df = (na + nb - 2).astype(float)
    s2 = np.where(df > 0, ss / np.maximum(df, 1), np.nan)
    dfm = float(np.median(df[df > 0])) if np.any(df > 0) else 1.0
    s02, d0, post = squeeze_var(s2, dfm)
    se = np.sqrt(post * (1 / np.maximum(na, 1) + 1 / np.maximum(nb, 1)))
    t = (mb - ma) / se
    dft = df + (d0 if np.isfinite(d0) else 1e6)
    p = 2 * stats.t.sf(np.abs(t), dft)
    return t, p, d0


# ------------------------------------------------------------------------------------------------ OPLS-DA
def _scale(X):
    mu, sd = X.mean(axis=0), X.std(axis=0, ddof=1)
    sd[sd == 0] = 1
    return (X - mu) / sd, mu, sd


def opls_fit(X, y, n_ortho=1):
    """OPLS with one predictive component (Trygg & Wold 2002). X, y already scaled. Returns dict."""
    X = X.copy()
    y = y.reshape(-1, 1)
    Wo, Po, To = [], [], []
    for _ in range(n_ortho):
        w = X.T @ y / (y.T @ y).item()
        w /= np.linalg.norm(w)
        t = X @ w
        p = X.T @ t / (t.T @ t).item()
        wo = p - (w.T @ p).item() / (w.T @ w).item() * w
        wo /= np.linalg.norm(wo)
        to = X @ wo
        po = X.T @ to / (to.T @ to).item()
        X = X - to @ po.T
        Wo.append(wo), Po.append(po), To.append(to)
    w = X.T @ y / (y.T @ y).item()
    w /= np.linalg.norm(w)
    t = X @ w
    c = ((y.T @ t) / (t.T @ t)).item()
    p = X.T @ t / (t.T @ t).item()
    return {"w": w, "t": t, "c": c, "p": p, "Wo": Wo, "Po": Po, "To": To}


def opls_predict(m, X):
    X = X.copy()
    for wo, po in zip(m["Wo"], m["Po"]):
        to = X @ wo
        X = X - to @ po.T
    return (X @ m["w"]).ravel() * m["c"], X @ m["w"]


def pls_fit(X, y, n_comp=2):
    from sklearn.cross_decomposition import PLSRegression
    return PLSRegression(n_components=n_comp, scale=False).fit(X, y)


def _impute_log(train, other):
    # Minimum positive area divided by two is log2(minimum) - 1.
    observed = np.where(np.isfinite(train), train, np.inf)
    fill = np.min(observed, axis=0) - 1
    if not np.isfinite(fill).all():
        raise ValueError("A feature has no observed training values. Filter sparse features before fitting.")
    return np.where(np.isfinite(train), train, fill), np.where(np.isfinite(other), other, fill)


def _q2(make_pred, X, y, folds=7):
    n = len(y)
    k = min(folds, n)
    # Distribute both classes over folds, with all rows held out exactly once.
    idx = np.empty(n, int)
    idx[np.argsort(y, kind="stable")] = np.arange(n) % k
    press = 0.0
    for f in range(k):
        te, tr = idx == f, idx != f
        if tr.sum() < 3 or len(np.unique(y[tr])) < 2:
            raise ValueError("Insufficient independent training observations in a validation fold.")
        train, test = _impute_log(X[tr], X[te])
        Xs, mu, sd = _scale(train)
        ys = (y[tr] - y[tr].mean()) / (y[tr].std(ddof=1) or 1)
        pred = make_pred(Xs, ys, (test - mu) / sd)
        if not np.isfinite(pred).all():
            raise ValueError("A held-out prediction is unavailable. Check sample and feature variation.")
        press += np.sum((pred * (y[tr].std(ddof=1) or 1) + y[tr].mean() - y[te]) ** 2)
    return 1 - press / np.sum((y - y.mean()) ** 2)


def plsda(L, labels, method="OPLS-DA", n_comp=2, n_ortho=1, permutations=100, seed=0):
    """PLS-DA or OPLS-DA of samples (rows of L, log-scaled features as columns) between two groups (labels).
    Returns scores, VIP, R²X, R²Y, Q² and the permutation p-values."""
    labels = np.asarray(labels)
    lev = list(dict.fromkeys(labels))
    if len(lev) != 2:
        raise ValueError("PLS-DA / OPLS-DA here compares exactly two groups.")
    y = (labels == lev[1]).astype(float)
    X = np.asarray(L, float)
    if X.ndim != 2 or len(X) != len(y) or len(y) < 4 or np.bincount(y.astype(int)).min() < 2:
        raise ValueError("Cross-validation needs at least two independent samples per group.")
    limit = min(X.shape[1], len(y) - int(np.ceil(len(y) / 7)) - 1)
    components = n_ortho + 1 if method == "OPLS-DA" else n_comp
    if components < 1 or components > limit:
        raise ValueError(f"Use at most {limit} total components for these training folds.")
    Xs, _, _ = _scale(_impute_log(X, X)[0])

    def fit_and_stats(yv):
        yvs = (yv - yv.mean()) / yv.std(ddof=1)
        if method == "OPLS-DA":
            m = opls_fit(Xs, yvs, n_ortho)
            yhat = m["t"].ravel() * m["c"]

            def pred(Xtr, ytr, Xte):
                mm = opls_fit(Xtr, ytr, n_ortho)
                return opls_predict(mm, Xte)[0]
        else:
            m = pls_fit(Xs, yvs, n_comp)
            yhat = m.predict(Xs).ravel()

            def pred(Xtr, ytr, Xte):
                return pls_fit(Xtr, ytr, n_comp).predict(Xte).ravel()
        r2y = 1 - np.sum((yvs - yhat) ** 2) / np.sum(yvs ** 2)
        q2 = _q2(pred, X, yv)
        return m, r2y, q2
    m, r2y, q2 = fit_and_stats(y)
    rng = np.random.default_rng(seed)
    perm = []
    for _ in range(int(permutations)):
        yp = rng.permutation(y)
        _, a, b = fit_and_stats(yp)
        perm.append((a, b))
    perm = np.array(perm) if perm else np.zeros((0, 2))
    if method == "OPLS-DA":
        t, w = m["t"].ravel(), m["w"].ravel()
        to = m["To"][0].ravel() if m["To"] else np.zeros_like(t)
        ssx = np.sum(Xs ** 2)
        r2x = float(np.sum((m["t"] @ m["p"].T) ** 2) / ssx)
        vip = np.abs(w) * np.sqrt(len(w))  # one predictive component
        scores = pd.DataFrame({"t (predictive)": t, "t (orthogonal)": to})
    else:
        T, W, Q = m.x_scores_, m.x_weights_, m.y_loadings_
        ssy = np.sum(T ** 2, axis=0) * Q.ravel() ** 2
        vip = np.sqrt(W.shape[0] * (W ** 2 @ ssy) / ssy.sum())
        r2x = float(np.sum((T @ m.x_loadings_.T) ** 2) / np.sum(Xs ** 2))
        scores = pd.DataFrame({f"t{k + 1}": T[:, k] for k in range(T.shape[1])})
    scores["Group"] = labels
    return {"method": method, "scores": scores, "vip": vip, "R2X": r2x, "R2Y": float(r2y), "Q2": float(q2),
            "p R2Y": float((np.sum(perm[:, 0] >= r2y) + 1) / (len(perm) + 1)) if len(perm) else np.nan,
            "p Q2": float((np.sum(perm[:, 1] >= q2) + 1) / (len(perm) + 1)) if len(perm) else np.nan,
            "permutations": perm, "groups": lev}


# ------------------------------------------------------------------------------------------------ precursor purity
def precursor_purity(run, scan_index, ppm=10.0, window=None):
    """Share of the MS1 intensity in the isolation window that belongs to the precursor (and its 13C isotopes),
    from the last MS1 scan before the MS/MS scan. window: (low, high) m/z, else the scan's isolation window or
    precursor ± 0.5. Returns (purity 0–1, number of other ions above 5 % of the precursor)."""
    spectra = run.spectra
    s = spectra[scan_index]
    prec = s.precursor_mz
    if not np.isfinite(prec):
        return np.nan, 0
    iso = window or (s.meta.get("isolation") if getattr(s, "meta", None) else None) or (prec - 0.5, prec + 0.5)
    k = scan_index - 1
    while k >= 0 and spectra[k].ms_level != 1:
        k -= 1
    if k < 0:
        return np.nan, 0
    ms1 = spectra[k]
    mz, it = np.asarray(ms1.mz, float), np.asarray(ms1.intensity, float)
    m = (mz >= iso[0]) & (mz <= iso[1])
    if not m.any() or it[m].sum() <= 0:
        return np.nan, 0
    own = np.zeros(m.sum(), bool)
    for n in range(0, 4):
        for z in (1, 2):
            target = prec + n * C13 / z
            own |= np.abs(mz[m] - target) <= target * ppm * 1e-6
    tot = it[m].sum()
    p_int = it[m][own].sum()
    main = it[m][np.abs(mz[m] - prec) <= prec * ppm * 1e-6].sum()
    others = int(np.sum(~own & (it[m] >= 0.05 * max(main, 1e-9))))
    return float(p_int / tot), others


# ------------------------------------------------------------------------------------------------ auto settings
def estimate_parameters(run, n_ions=40, min_scans=5):
    """Mass deviation (ppm), peak width (FWHM, min) and points per peak from one injection (an intense QC).
    Uses the most intense ions: their scan-to-scan m/z scatter across the peak gives the mass deviation, their
    chromatographic profiles give the width. Returns dict with suggested settings."""
    from jilfema.ms import chromqc
    from jilfema.ms import features as F
    fn = F.main_function(run)
    ms1 = [s for s in run.spectra if s.ms_level == 1 and (fn is None or s.function == fn)]
    if len(ms1) < 20:
        raise ValueError("Too few MS1 scans to estimate settings.")
    rt = np.array([s.rt for s in ms1])
    dt = float(np.median(np.diff(rt)))
    # most intense ions: base peaks of the scans
    bp = sorted(((float(s.intensity.max()), float(s.mz[np.argmax(s.intensity)]), i) for i, s in enumerate(ms1)
                 if len(s.intensity)), reverse=True)
    chosen = []
    for inten, mz, i in bp:
        if all(abs(mz - c[0]) / mz * 1e6 > 20 or abs(rt[i] - rt[c[1]]) > 0.5 for c in chosen):
            chosen.append((mz, i))
        if len(chosen) >= n_ions:
            break
    dev, widths, points = [], [], []
    for mz, i in chosen:
        lo, hi = max(0, i - 200), min(len(ms1), i + 200)
        y, m_obs = [], []
        for s in ms1[lo:hi]:
            sel = np.abs(s.mz - mz) <= mz * 30e-6
            if sel.any():
                k = np.argmax(np.where(sel, s.intensity, -1))
                y.append(float(s.intensity[k]))
                m_obs.append(float(s.mz[k]))
            else:
                y.append(0.0)
                m_obs.append(np.nan)
        y, m_obs, t = np.array(y), np.array(m_obs), rt[lo:hi]
        apex = int(np.argmax(y))
        sh = chromqc.shape(t, y, apex)
        if np.isfinite(sh["FWHM (min)"]):
            widths.append(sh["FWHM (min)"])
            inside = (y >= 0.1 * y[apex]) & np.isfinite(m_obs)
            points.append(int(inside.sum()))
            if inside.sum() >= 3:
                dev.append(np.std((m_obs[inside] - mz) / mz * 1e6, ddof=1))
    if not widths:
        raise ValueError("No clear peaks found to estimate the settings.")
    ppm_sd = float(np.median(dev)) if dev else np.nan
    fwhm = float(np.median(widths))
    pts = int(np.median(points)) if points else min_scans
    return {"Mass deviation (ppm, SD)": ppm_sd, "Peak width FWHM (min)": fwhm, "Scan interval (s)": dt * 60,
            "Points per peak": pts, "Ions used": len(widths),
            "Suggested trace tolerance (ppm)": float(np.clip(np.ceil(3 * ppm_sd), 2, 50)) if np.isfinite(ppm_sd)
            else 5.0,
            "Suggested min scans": int(np.clip(pts // 2, 3, 20)),
            "Suggested alignment RT tolerance (min)": float(np.clip(round(1.5 * fwhm, 3), 0.02, 1.0)),
            "Suggested alignment tolerance (ppm)": float(np.clip(np.ceil(5 * ppm_sd), 3, 50)) if np.isfinite(ppm_sd)
            else 10.0}


# ------------------------------------------------------------------------------------------------ run quality
def run_metrics(runs, names=None, features=None, types=None):
    """Quality metrics per injection with robust outlier flags (MsQuality-style). types: {injection: type}; the
    flags then compare each injection with the others of its type (blanks with blanks, QCs with QCs …)."""
    rows = []
    for n in names or list(runs):
        r = runs[n]
        ms1 = [s for s in r.spectra if s.ms_level == 1 and np.isfinite(s.rt)]
        ms2 = sum(1 for s in r.spectra if s.ms_level >= 2)
        if not ms1:
            continue
        rt = np.array([s.rt for s in ms1])
        tic = np.array([float(s.tic) if np.isfinite(getattr(s, "tic", np.nan)) else float(np.sum(s.intensity))
                        for s in ms1])
        c = np.cumsum(tic)
        rows.append({"Injection": n, "MS1 scans": len(ms1), "MS/MS scans": ms2,
                     "Scan interval (s)": float(np.median(np.diff(rt)) * 60) if len(rt) > 1 else np.nan,
                     "Total ion current": float(tic.sum()), "Median TIC": float(np.median(tic)),
                     "RT of TIC median (min)": float(rt[np.searchsorted(c, c[-1] / 2)]) if c[-1] > 0 else np.nan,
                     "RT range (min)": f"{rt.min():.2f}–{rt.max():.2f}",
                     "Features": int(features.get(n, 0)) if features else np.nan})
    d = pd.DataFrame(rows)
    d["Type"] = [types.get(n, "") if types else "" for n in d["Injection"]]
    flags = {i: [] for i in d.index}
    for _, part in d.groupby("Type"):
        _flag(part, flags)
    d["Outlier"] = [", ".join(flags[i]) for i in d.index]
    return d


def _flag(d, flags):
    # (column, log scale, smallest difference from the median that matters: log10 units, fraction or minutes)
    for col, logscale, minimum in (("Total ion current", True, 0.1), ("MS1 scans", False, 0.05),
                                   ("RT of TIC median (min)", False, 0.5), ("Features", False, 0.2),
                                   ("MS/MS scans", False, 0.2)):
        if col not in d or d[col].isna().all() or len(d) < 4:
            continue
        v = np.log10(d[col].astype(float).clip(lower=1e-12)) if logscale else d[col].astype(float)
        med = np.nanmedian(v)
        mad = 1.4826 * np.nanmedian(np.abs(v - med))
        z = (v - med) / mad if mad else np.where(np.abs(v - med) > 0, np.sign(v - med) * np.inf, 0.0)
        diff = np.abs(v - med) if logscale or col.startswith("RT") else np.abs(v - med) / max(abs(med), 1e-12)
        for i, zi, di in zip(d.index, z, diff):
            if not np.isnan(zi) and abs(zi) > 3 and di >= minimum:
                flags[i].append(f"{col} ({'high' if zi > 0 else 'low'})")


# ------------------------------------------------------------------------------------------------ missing values
IMPUTE = ["Half of the feature minimum", "k-nearest neighbours (impute.knn)", "Random forest (missForest)",
          "QRILC, left-censored (imputeLCMD)", "Mixed: below detection → half minimum, random → random forest (MAI)"]


def _knn(L, k=5):
    """kNN over features (rows), as Bioconductor impute.knn: each missing value from the k most similar features."""
    from sklearn.impute import KNNImputer
    filled = KNNImputer(n_neighbors=min(k, max(1, L.shape[0] - 1)),
                        keep_empty_features=True).fit_transform(L.T).T
    # features missing everywhere stay missing; fill them with the column minimum
    empty = np.isnan(L).all(axis=1)
    filled[empty] = np.nanmin(L)  # features missing everywhere: the lowest value of the data
    return filled


def _missforest(L, seed=0, max_features=1000):
    from sklearn.ensemble import ExtraTreesRegressor
    from sklearn.experimental import enable_iterative_imputer  # noqa: F401
    from sklearn.impute import IterativeImputer
    if L.shape[0] > max_features:
        return _knn(L)
    import warnings
    imp = IterativeImputer(estimator=ExtraTreesRegressor(n_estimators=30, min_samples_leaf=2, random_state=seed,
                                                         n_jobs=1),
                           max_iter=4, random_state=seed, n_nearest_features=min(40, L.shape[0] - 1),
                           initial_strategy="median", keep_empty_features=True)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        out = imp.fit_transform(L.T).T
    out[np.isnan(L).all(axis=1)] = np.nanmin(L)
    return out


def _qrilc(L, seed=0, tune_sigma=1.0):
    """Quantile regression imputation of left-censored data (Lazar et al. 2016, imputeLCMD): per sample, a normal
    distribution is fitted to the observed quantiles (assuming the missing values are the lowest ones), and the
    missing values are drawn from its left tail below the censoring point."""
    from scipy.stats import norm, truncnorm
    rng = np.random.default_rng(seed)
    out = L.copy()
    for j in range(L.shape[1]):
        col = L[:, j]
        miss = np.isnan(col)
        p = miss.mean()
        if not miss.any() or p >= 0.99:
            if p >= 0.99:
                out[miss, j] = np.nanmin(L)
            continue
        obs = np.sort(col[~miss])
        probs = p + (1 - p) * (np.arange(1, len(obs) + 1) - 0.5) / len(obs)
        z = norm.ppf(np.clip(probs, 1e-6, 1 - 1e-6))
        sd, mu = np.polyfit(z, obs, 1) if len(obs) >= 3 else (np.std(obs) or 1.0, np.mean(obs))
        sd = abs(sd) * tune_sigma or 1.0
        upper = mu + sd * norm.ppf(max(p, 1e-6))
        b = (upper - mu) / sd
        out[miss, j] = truncnorm.rvs(-np.inf, b, loc=mu, scale=sd, size=miss.sum(), random_state=rng)
    return out


def impute(A, method=IMPUTE[0], seed=0):
    """log2 matrix (features × samples) with the missing / zero values imputed by the chosen method."""
    idx, cols = A.index, A.columns
    X = A.astype(float).to_numpy()
    L = np.log2(np.where(X > 0, X, np.nan))
    if method == IMPUTE[0] or not np.isnan(L).any():
        with np.errstate(all="ignore"), __import__("warnings").catch_warnings():
            __import__("warnings").simplefilter("ignore")
            lo = np.nanmin(L, axis=1, keepdims=True) - 1  # half of the minimum = minimum − 1 on log2
        out = np.where(np.isnan(L), np.where(np.isfinite(lo), lo, np.nanmin(L)), L)
    elif method == IMPUTE[1]:
        out = _knn(L)
    elif method == IMPUTE[2]:
        out = _missforest(L, seed)
    elif method == IMPUTE[3]:
        out = _qrilc(L, seed)
    else:
        out = impute_mixed(L, seed)
    return pd.DataFrame(out, index=idx, columns=cols)


def impute_mixed(L, seed=0, low_quantile=0.25):
    """Missing values classified as missing-not-at-random (feature with a low mean intensity, below the
    low_quantile of the feature means: probably below the detection limit) or missing-at-random (otherwise), then
    imputed with half of the feature minimum and with random forest respectively (the idea of MAI, Dekermanjian et
    al. 2022, with a simple classification rule)."""
    counts = np.sum(np.isfinite(L), axis=1)
    means = np.divide(np.nansum(L, axis=1), counts, out=np.full(len(L), np.nan), where=counts > 0)
    thr = np.nanquantile(means, low_quantile) if np.isfinite(means).any() else np.nan
    mnar_rows = means <= thr
    rf = _missforest(L, seed)
    with np.errstate(all="ignore"), __import__("warnings").catch_warnings():
        __import__("warnings").simplefilter("ignore")
        lo = np.nanmin(L, axis=1, keepdims=True) - 1
    lo = np.where(np.isfinite(lo), lo, np.nanmin(L))
    out = np.where(np.isnan(L), np.where(mnar_rows[:, None], lo, rf), L)
    return out


# ------------------------------------------------------------------------------------------------ notame QC flags
def qc_quality(table, info, samples):
    """Feature quality metrics of notame (Klåvus et al. 2020; Broadhurst et al. 2018): RSD and robust RSD* of the QCs
    (MAD / median), D-ratio (SD of QCs / SD of samples: the share of the variation that is technical) and its robust
    version D-ratio* (MAD-based), detection rate in the QCs. Returns a DataFrame per feature."""
    inf = info.set_index("Sample")
    qc = [x for x in samples if inf.at[x, "Type"] == "QC"]
    smp = [x for x in samples if inf.at[x, "Type"] == "Sample"]
    A = table[samples].astype(float).where(lambda d: d > 0)
    out = pd.DataFrame(index=table.index)
    if len(qc) >= 2:
        q = A[qc]
        out["RSD (%)"] = 100 * q.std(axis=1, ddof=1) / q.mean(axis=1)
        med = q.median(axis=1)
        mad = 1.4826 * q.sub(med, axis=0).abs().median(axis=1)
        out["RSD* (%)"] = 100 * mad / med
        out["QC detection (%)"] = 100 * q.notna().mean(axis=1)
        if len(smp) >= 2:
            sm = A[smp]
            out["D-ratio (%)"] = 100 * q.std(axis=1, ddof=1) / sm.std(axis=1, ddof=1)
            smad = 1.4826 * sm.sub(sm.median(axis=1), axis=0).abs().median(axis=1)
            out["D-ratio* (%)"] = 100 * mad / smad.replace(0, np.nan)
    return out


def qc_flags(quality, rsd_max=20.0, dratio_max=40.0, detect_min=70.0, robust=True):
    """notame's default flagging: poor when RSD* > 20 % or D-ratio* > 40 % (robust versions), or the feature is
    detected in < 70 % of the QCs. Returns a Series of flag text ('' = good)."""
    r = quality.get("RSD* (%)" if robust else "RSD (%)")
    d = quality.get("D-ratio* (%)" if robust else "D-ratio (%)")
    det = quality.get("QC detection (%)")
    flags = []
    for f in quality.index:
        x = []
        if r is not None and np.isfinite(r[f]) and r[f] > rsd_max:
            x.append("RSD")
        if d is not None and np.isfinite(d[f]) and d[f] > dratio_max:
            x.append("D-ratio")
        if det is not None and np.isfinite(det[f]) and det[f] < detect_min:
            x.append("QC detection")
        flags.append(", ".join(x))
    return pd.Series(flags, index=quality.index, name="QC flag")


def cohens_d(La, Lb):
    """Cohen's d (pooled SD) per feature on log values: effect size of group B vs A (notameStats)."""
    La, Lb = np.asarray(La, float), np.asarray(Lb, float)
    na, nb = np.sum(np.isfinite(La), 1), np.sum(np.isfinite(Lb), 1)
    va, vb = np.nanvar(La, 1, ddof=1), np.nanvar(Lb, 1, ddof=1)
    sp = np.sqrt(((na - 1) * va + (nb - 1) * vb) / np.maximum(na + nb - 2, 1))
    return (np.nanmean(Lb, 1) - np.nanmean(La, 1)) / np.where(sp > 0, sp, np.nan)


# ------------------------------------------------------------------------------------------------ POMA / structToolbox
def pqn(A, reference=None):
    """Probabilistic quotient normalisation (Dieterle et al. 2006): each sample is divided by the median of its
    quotients to a reference spectrum (the median sample, or the mean of the QCs). A: features × samples."""
    X = A.astype(float).where(lambda d: d > 0)
    ref = X[reference].median(axis=1) if reference else X.median(axis=1)
    q = X.div(ref, axis=0)
    f = q.median(axis=0)
    return A.astype(float).div(f, axis=1), f


def glog(X, lam=None):
    """Generalised log transform (structToolbox / PMP): log2((x + sqrt(x² + λ)) / 2); λ from the QC variance if not
    given (here the squared 5th percentile of the positive values): behaves like log for large values and stays
    finite near zero."""
    X = np.asarray(X, float)
    pos = X[X > 0]
    lam = lam if lam is not None else (np.percentile(pos, 5) ** 2 if len(pos) else 1.0)
    X = np.where(np.isfinite(X), X, 0.0)
    return np.log2((X + np.sqrt(X ** 2 + lam)) / 2)


def sample_outliers(L, n_comp=2, alpha=0.05):
    """Samples that are outliers in a PCA (POMA): Hotelling T² in the model plane and the distance to the model
    (Q residuals / DModX), with 95 % limits. L: samples × features (log, imputed). Returns a DataFrame."""
    from sklearn.decomposition import PCA
    Z = (L - L.mean(0)) / np.where(L.std(0, ddof=1) > 0, L.std(0, ddof=1), 1)
    n = Z.shape[0]
    k = min(n_comp, n - 1, Z.shape[1])
    p = PCA(n_components=k).fit(Z)
    T = p.transform(Z)
    lam = p.explained_variance_
    t2 = np.sum(T ** 2 / lam, axis=1)
    lim_t2 = k * (n - 1) * (n + 1) / (n * (n - k)) * stats.f.ppf(1 - alpha, k, max(n - k, 1)) if n > k else np.inf
    resid = Z - T @ p.components_
    q = np.sum(resid ** 2, axis=1)
    # Jackson–Mudholkar approximation by the scaled chi-square (Box)
    m, v = q.mean(), q.var(ddof=1)
    lim_q = v / (2 * m) * stats.chi2.ppf(1 - alpha, 2 * m * m / v) if v > 0 else np.inf
    return pd.DataFrame({"Hotelling T²": t2, "T² limit": lim_t2, "Q residual": q, "Q limit": lim_q,
                         "Outlier": [", ".join(x for x, c in (("T²", a > lim_t2), ("Q", b > lim_q)) if c)
                                     for a, b in zip(t2, q)]})


def feature_selection(L, labels, method="Elastic net (logistic)", folds=5, seed=0):
    """Features that best separate two or more groups (POMA): elastic-net logistic regression (coefficients ≠ 0) or
    random forest (permutation-free impurity importance), with the cross-validated accuracy. L: samples × features."""
    from sklearn.model_selection import StratifiedKFold, cross_val_score
    from sklearn.pipeline import make_pipeline
    from sklearn.preprocessing import StandardScaler
    y = np.asarray(labels)
    k = int(min(folds, np.min(np.unique(y, return_counts=True)[1])))
    if k < 2:
        raise ValueError("Each group needs at least 2 samples.")
    cv = StratifiedKFold(k, shuffle=True, random_state=seed)
    if method.startswith("Elastic"):
        from sklearn.linear_model import LogisticRegressionCV
        # the inner cross-validation (choice of the penalty) runs inside each outer training split
        from inspect import signature
        minimum = int(np.unique(y, return_counts=True)[1].min())
        inner = min(5, minimum - int(np.ceil(minimum / k)))
        if inner < 2:
            raise ValueError("Elastic net needs at least two samples per class in every training fold.")
        settings = ({"alphas": 10} if "alphas" in signature(LogisticRegressionCV).parameters
                    and "penalty" not in signature(LogisticRegressionCV).parameters
                    else {"Cs": 10, "penalty": "elasticnet"})
        model = make_pipeline(StandardScaler(), LogisticRegressionCV(
            **settings, solver="saga", scoring="accuracy", l1_ratios=[0.5],
            cv=inner, max_iter=5000, random_state=seed))
    else:
        from sklearn.ensemble import RandomForestClassifier
        model = make_pipeline(StandardScaler(), RandomForestClassifier(n_estimators=500, random_state=seed))
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")  # scikit-learn deprecation and convergence notices
        acc = cross_val_score(model, L, y, cv=cv, error_score="raise")
        model.fit(L, y)
    est = model[-1]
    if method.startswith("Elastic"):
        imp = np.abs(est.coef_).max(axis=0)
    else:
        imp = est.feature_importances_
    return {"importance": imp, "accuracy": float(acc.mean()), "accuracy_sd": float(acc.std()), "folds": k,
            "selected": int(np.sum(imp > 0)) if method.startswith("Elastic") else int(len(imp))}
