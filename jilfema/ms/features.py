"""Non-target LC-HRMS across many samples: feature detection, retention-time alignment, grouping into one feature
table, gap filling, blank / QC / frequency filters, isotope and adduct annotation, and statistics (PCA, volcano).

The steps follow the established open workflows (XCMS centWave, MZmine): mass traces of consecutive scans within a
ppm window (regions of interest), chromatographic peaks on each trace, alignment of features across samples by m/z
and corrected retention time, re-integration of missing values from the raw data. Checked on simulated studies with
known features, areas, fold changes and retention-time drift (tests/test_features.py)."""

import bisect

import numpy as np
import pandas as pd
from scipy import signal, stats

C13 = 1.0033548
ADDUCT_DIFFS = {  # m/z difference to [M+H]+ / [M-H]- (singly charged)
    "positive": {"[M+Na]+": 21.981943, "[M+NH4]+": 17.026549, "[M+K]+": 37.955882},
    "negative": {"[M+Cl]-": 35.976678, "[M+FA-H]-": 46.005480},
}


# ------------------------------------------------------------------------------------------------ detection
def main_function(run, ms_level=1, polarity=None):
    """The survey function to use when a file has several MS1 functions (MSᴱ low/high energy, a second full-scan
    function, lock mass): the lowest-numbered function among those with at least half as many scans as the
    largest (lock-mass functions have few scans; MSᴱ low energy is function 1). None if there is only one."""
    counts = {}
    for s in run.spectra:
        if s.ms_level == ms_level and (polarity is None or s.polarity == polarity):
            counts[s.function] = counts.get(s.function, 0) + 1
    if len(counts) <= 1:
        return None
    top = max(counts.values())
    return min(f for f, n in counts.items() if n >= 0.5 * top)


def _ms1(run, ms_level=1, function=None, polarity=None):
    if function is None:
        function = main_function(run, ms_level, polarity)
    sp = [s for s in run.spectra if s.ms_level == ms_level and (function is None or s.function == function)
          and (polarity is None or s.polarity == polarity) and np.isfinite(s.rt)]
    return sorted(sp, key=lambda s: s.rt)


def mass_traces(scans, ppm=5.0, noise=0.0, min_scans=5, max_gap=2):
    """Regions of interest: peaks of consecutive scans within ±ppm of the trace's mean m/z (centWave-like).
    Returns a list of (scan indices, m/z values, intensities)."""
    if not np.isfinite(ppm) or ppm<=0 or not np.isfinite(noise) or noise<0:raise ValueError('ROI tolerance must be positive and noise must be nonnegative.')
    if min_scans<2 or int(min_scans)!=min_scans or max_gap<0 or int(max_gap)!=max_gap:raise ValueError('ROI minimum scans must be a whole number ≥2 and maximum gap a nonnegative whole number.')
    active_mz, active = [], []   # sorted mean m/z of the open traces, and the traces themselves
    done = []
    for i, s in enumerate(scans):
        mz, it = np.asarray(s.mz, float), np.asarray(s.intensity, float)
        keep = np.isfinite(mz)&np.isfinite(it)&(mz>0)&(it>noise)
        mz, it = mz[keep], it[keep]
        taken = set()
        for j in np.argsort(-it):  # most intense first, so the main peak claims the trace
            m = mz[j]
            k = bisect.bisect_left(active_mz, m)
            best, bestd = None, None
            for c in (k - 1, k):
                if 0 <= c < len(active_mz) and c not in taken:
                    d = abs(active_mz[c] - m) / m * 1e6
                    if d <= ppm and (bestd is None or d < bestd):
                        best, bestd = c, d
            if best is None:
                active_mz.insert(k, m)
                active.insert(k, {"idx": [i], "mz": [m], "it": [it[j]], "w": it[j], "wm": m * it[j], "last": i})
                taken = {t + 1 if t >= k else t for t in taken} | {k}
            else:
                t = active[best]
                t["idx"].append(i)
                t["mz"].append(m)
                t["it"].append(it[j])
                t["w"] += it[j]
                t["wm"] += m * it[j]
                t["last"] = i
                active_mz[best] = t["wm"] / t["w"]
                taken.add(best)
        # the means can move slightly: keep the list sorted, and close traces with a long gap
        order = np.argsort(active_mz, kind="stable")
        active_mz = [active_mz[o] for o in order]
        active = [active[o] for o in order]
        still = [n for n, t in enumerate(active) if i - t["last"] <= max_gap]
        for n, t in enumerate(active):
            if i - t["last"] > max_gap and len(t["idx"]) >= 2:
                done.append(t)
        active_mz = [active_mz[n] for n in still]
        active = [active[n] for n in still]
    done += [t for t in active if len(t["idx"]) >= 2]
    return _merge_traces([(np.array(t["idx"]), np.array(t["mz"]), np.array(t["it"])) for t in done
                          if len(t["idx"]) >= 2], ppm, max_gap, min_scans)


def _merge_traces(traces, ppm, max_gap, min_scans):
    """Join pieces of one ion's trace: a point slightly outside the ppm window starts a new trace, so traces with
    the same mean m/z (within ppm) that overlap or touch in time are merged (per scan the more intense point)."""
    traces = sorted(traces, key=lambda t: np.average(t[1], weights=t[2]))
    merged = True
    while merged:
        merged = False
        out = []
        for t in traces:
            if out:
                p = out[-1]
                mp, mt = np.average(p[1], weights=p[2]), np.average(t[1], weights=t[2])
                touch = t[0].min() <= p[0].max() + max_gap + 1 and p[0].min() <= t[0].max() + max_gap + 1
                if abs(mt - mp) / mp * 1e6 <= ppm and touch:
                    idx = np.r_[p[0], t[0]]
                    mz, it = np.r_[p[1], t[1]], np.r_[p[2], t[2]]
                    o = np.lexsort((-it, idx))
                    idx, mz, it = idx[o], mz[o], it[o]
                    first = np.r_[True, idx[1:] != idx[:-1]]
                    out[-1] = (idx[first], mz[first], it[first])
                    merged = True
                    continue
            out.append(t)
        traces = out
    return [t for t in traces if len(t[0]) >= min_scans]


def _smooth(y, w=7):
    """Savitzky-Golay smoothing (window w scans, quadratic); short traces get a moving average."""
    if len(y) >= w and w >= 5:
        return np.clip(signal.savgol_filter(y, w, 2), 0, None)
    if len(y) >= 3:
        return np.convolve(y, np.ones(3) / 3, mode="same")
    return y


def _merge_split(ys, peaks, valley=0.5):
    """Merge neighbouring maxima of one chromatographic peak: when the lowest point between them is above
    `valley` × the smaller apex, they are one peak (noise on top), kept at the higher apex."""
    peaks = sorted(peaks)
    out = []
    for p in peaks:
        if out and ys[out[-1]:p + 1].min() > valley * min(ys[out[-1]], ys[p]):
            if ys[p] > ys[out[-1]]:
                out[-1] = p
            continue
        out.append(p)
    return out


PEAK_METHODS = ["Local maxima of the smoothed trace", "Wavelet (CWT, MassSpecWavelet / centWave)"]


def _cwt_peaks(y, min_scans, sn_min, max_width=60):
    """Peak apices by the continuous wavelet transform with ridge-line search (Du et al. 2006, MassSpecWavelet;
    SciPy's implementation): robust for noisy and wide peaks. Scales 1 … 3 × the minimum scans per peak; short
    traces are padded with zeros so that peaks near their ends are found."""
    whi = int(min(max_width, max(15, 3 * min_scans)))
    widths = np.arange(1, whi + 1)
    pad = 3 * whi
    yy = np.r_[np.zeros(pad), np.asarray(y, float), np.zeros(pad)]
    pk = signal.find_peaks_cwt(yy, widths, min_snr=max(sn_min, 1.0), noise_perc=10)
    out = []
    for p in pk:  # move to the local maximum near the ridge position
        p -= pad
        a, b = max(0, p - min_scans), min(len(y), p + min_scans + 1)
        if b > a:
            out.append(a + int(np.argmax(y[a:b])))
    return np.array(sorted(set(out)), int)


def peaks_in_trace(rt_all, idx, mz, it, min_height=0.0, min_scans=5, sn_min=3.0, smooth=7, method=PEAK_METHODS[0]):
    """Chromatographic peaks on one mass trace: apex, boundaries (5 % of apex, or a clear minimum), area, S/N.
    method: local maxima of the Savitzky-Golay-smoothed trace, or the wavelet ridge-line search."""
    lo, hi = idx.min(), idx.max()
    n = hi - lo + 1
    y = np.zeros(n)
    m = np.full(n, np.nan)
    y[idx - lo] = it
    m[idx - lo] = mz
    t = rt_all[lo:hi + 1]
    ys = _smooth(y, smooth)
    mad = np.median(np.abs(np.diff(y))) * 1.4826 / np.sqrt(2) if n > 3 else 0.0
    mad = mad or (np.median(y[y > 0]) if (y > 0).any() else 1.0)
    if method == PEAK_METHODS[1]:
        pk = _cwt_peaks(y, min_scans, sn_min)
        pk = pk[ys[pk] >= max(min_height, 0)] if len(pk) else pk
    else:
        pk, _ = signal.find_peaks(ys, height=max(min_height, 0),
                                  prominence=max(min_height / 3, mad * sn_min, 1e-12))
    out = []
    for p in _merge_split(ys, list(pk)):
        apex = ys[p]
        tol = 0.05 * apex + mad  # small bumps on the flanks are noise, not the end of the peak

        def walk(k, step):
            while 0 <= k + step < n and ys[k + step] > 0.03 * apex:
                nxt = ys[k + step]
                if nxt > ys[k] + tol:  # a real rise: the next peak starts
                    break
                k += step
            return k
        a, b = walk(p, -1), walk(p, 1)
        sel = slice(a, b + 1)
        if b - a + 1 < min_scans:
            continue
        area = float(np.sum((y[sel][1:] + y[sel][:-1]) / 2 * np.diff(t[sel])))
        w = y[sel]
        mzs = m[sel]
        ok = np.isfinite(mzs) & (w > 0)
        if not ok.any():
            continue
        height = float(y[sel].max())
        outside = np.r_[y[max(0, a - 15):a], y[b + 1:b + 16]]
        base = np.median(outside) if len(outside) else 0.0
        sn = height / max(mad, base, 1e-12)
        if height < min_height or sn < sn_min:
            continue
        out.append({"mz": float(np.average(mzs[ok], weights=w[ok])), "rt": float(t[sel][np.argmax(ys[sel])]),
                    "rt_start": float(t[a]), "rt_end": float(t[b]), "height": height, "area": area, "sn": float(sn),
                    "n_scans": int(b - a + 1)})
    # overlapping duplicates (two maxima walking to the same boundaries): keep the larger
    out.sort(key=lambda r: -r["area"])
    kept = []
    for r in out:
        if all(r["rt_end"] < k["rt_start"] or r["rt_start"] > k["rt_end"] for k in kept):
            kept.append(r)
    return kept


def detect(run, ppm=5.0, min_height=1000.0, min_scans=5, max_gap=2, sn_min=3.0, noise=None, function=None,
           progress=None, method=PEAK_METHODS[0], polarity=None):
    """Features (m/z, RT, area, height, S/N) of one run, from MS1 survey scans."""
    scans = _ms1(run, function=function, polarity=polarity)
    if not scans:
        raise ValueError(f"{run.name}: no MS1 scans.")
    rt_all = np.array([s.rt for s in scans])
    traces = mass_traces(scans, ppm, min_height / 10 if noise is None else noise, min_scans, max_gap)
    rows = []
    for k, (idx, mz, it) in enumerate(traces):
        if it.max() < min_height:
            continue
        rows += peaks_in_trace(rt_all, idx, mz, it, min_height, min_scans, sn_min, method=method)
        if progress and k % 200 == 0:
            progress(k / max(len(traces), 1))
    df = pd.DataFrame(rows, columns=["mz", "rt", "rt_start", "rt_end", "height", "area", "sn", "n_scans"])
    return df.sort_values(["mz", "rt"]).reset_index(drop=True)


# ------------------------------------------------------------------------------------------------ alignment
def _ppm(a, b):
    return abs(a - b) / b * 1e6


def group_features(feats, ppm=10.0, rt_tol=0.2, rt_col="rt"):
    """Group features of all samples (one DataFrame with a 'sample' column) by m/z and RT: chains of m/z within ppm,
    then gaps in RT larger than rt_tol. Returns a group id per row."""
    f = feats.sort_values("mz").reset_index()
    gid = np.zeros(len(f), int)
    cluster = 0
    mz = f["mz"].to_numpy()
    starts = [0] + [i for i in range(1, len(f)) if _ppm(mz[i], mz[i - 1]) > ppm] + [len(f)]
    for a, b in zip(starts[:-1], starts[1:]):
        sub = f.iloc[a:b].sort_values(rt_col)
        rts = sub[rt_col].to_numpy()
        breaks = np.r_[0, np.nonzero(np.diff(rts) > rt_tol)[0] + 1, len(rts)]
        for c0, c1 in zip(breaks[:-1], breaks[1:]):
            gid[sub.index[c0:c1]] = cluster
            cluster += 1
    out = np.zeros(len(feats), int)
    out[f["index"].to_numpy()] = gid
    return out


def rt_correction(feats, samples, ppm=10.0, rt_tol=0.3, min_frac=0.8, frac=0.6):
    """Retention-time drift of each sample against the median of shared features (landmarks present once in at
    least min_frac of the samples), smoothed with LOWESS. Returns {sample: (rt grid, deviation)}."""
    from statsmodels.nonparametric.smoothers_lowess import lowess
    f = feats.copy()
    f["g"] = group_features(f, ppm, rt_tol)
    counts = f.groupby("g")["sample"].agg(["nunique", "size"])
    land = counts[(counts["nunique"] >= max(2, min_frac * len(samples))) & (counts["size"] == counts["nunique"])].index
    lm = f[f["g"].isin(land)]
    ref = lm.groupby("g")["rt"].median()
    model = {}
    for s in samples:
        d = lm[lm["sample"] == s]
        if len(d) < 4:
            model[s] = (np.array([0.0, 1e6]), np.zeros(2))
            continue
        x = d["rt"].to_numpy()
        dev = x - ref.loc[d["g"]].to_numpy()
        fit = lowess(dev, x, frac=min(1.0, max(frac, 4 / len(x))), return_sorted=True)
        model[s] = (fit[:, 0], fit[:, 1])
    return model


def apply_rt(model, sample, rt):
    gx, gy = model.get(sample, (np.array([0.0, 1e6]), np.zeros(2)))
    return np.asarray(rt) - np.interp(rt, gx, gy)


def align(per_sample, ppm=10.0, rt_tol=0.15, correct_rt=True, progress=None):
    """One feature table from per-sample feature lists {sample: DataFrame}. Returns (table, long, rt model):
    table = one row per aligned feature with m/z, RT, and the area in every sample (NaN = not found)."""
    samples = list(per_sample)
    long = pd.concat([d.assign(sample=s) for s, d in per_sample.items()], ignore_index=True)
    model = rt_correction(long, samples, ppm, max(rt_tol * 2, 0.3)) if correct_rt and len(samples) > 2 else {}
    long["rt_corr"] = [float(apply_rt(model, s, r)) if model else r for s, r in zip(long["sample"], long["rt"])]
    long["feature"] = group_features(long, ppm, rt_tol, "rt_corr")
    # one value per sample and feature: the most intense
    best = long.sort_values("area", ascending=False).drop_duplicates(["feature", "sample"])
    area = best.pivot(index="feature", columns="sample", values="area").reindex(columns=samples)
    meta = best.groupby("feature").agg(mz=("mz", "median"), rt=("rt_corr", "median"),
                                       rt_width=("rt_end", "median"), n_found=("sample", "nunique"),
                                       max_height=("height", "max"))
    meta["rt_width"] = (best.groupby("feature")["rt_end"].median() - best.groupby("feature")["rt_start"].median())
    table = meta.join(area).sort_values(["rt", "mz"])
    table.index = [f"F{i + 1:05d}" for i in range(len(table))]
    table.index.name = "Feature"
    return table, long, model


def gap_fill(table, runs, samples, model=None, ppm=10.0, function=None, progress=None, polarity=None):
    """Integrate the raw signal for features not detected in a sample (at its m/z and expected RT).
    Returns (filled table, mask of filled cells)."""
    from jilfema.ms.acquisition import integrate
    t = table.copy()
    filled = pd.DataFrame(False, index=t.index, columns=samples)
    for k, s in enumerate(samples):
        run = runs.get(s)
        if run is None:
            continue
        miss = t.index[t[s].isna()]
        if not len(miss):
            continue
        gx, gy = (model or {}).get(s, (np.array([0.0, 1e6]), np.zeros(2)))
        for f in miss:
            mz, rt = t.at[f, "mz"], t.at[f, "rt"]
            half = max(float(t.at[f, "rt_width"]) / 2 if np.isfinite(t.at[f, "rt_width"]) else 0.1, 0.05)
            raw_rt = rt + np.interp(rt, gx, gy)
            x, y = run.xic(mz, ppm, function=function if function is not None else main_function(run, polarity=polarity), polarity=polarity, exact=True, rt_range=(raw_rt-half*1.5, raw_rt+half*1.5))
            sel = (x >= raw_rt - half * 1.5) & (x <= raw_rt + half * 1.5)
            if sel.sum() >= 3:  # same convention as detection: intensity × min, no baseline subtraction
                t.at[f, s] = integrate(x[sel], y[sel], baseline="none")["Area (×min)"]
                filled.at[f, s] = True
        if progress:
            progress((k + 1) / len(samples))
    return t, filled


# ------------------------------------------------------------------------------------------------ filters
def filters(table, sample_info, blank_ratio=3.0, qc_rsd=30.0, min_frac=0.5):
    """Flags per feature: blank (sample mean < blank_ratio × blank mean), qc_rsd (RSD in QC samples, %),
    frequency (largest share of samples detected in any group). Returns a DataFrame of flags and a 'keep' column.
    sample_info: DataFrame with columns Sample, Type (Sample / Blank / QC), Group."""
    info = sample_info.set_index("Sample")
    smp = [s for s in info.index if info.at[s, "Type"] == "Sample" and s in table]
    blk = [s for s in info.index if info.at[s, "Type"] == "Blank" and s in table]
    qcs = [s for s in info.index if info.at[s, "Type"] == "QC" and s in table]
    A = table[smp].fillna(0)
    out = pd.DataFrame(index=table.index)
    mean_s = A.mean(axis=1)
    if blk:
        mean_b = table[blk].fillna(0).mean(axis=1)
        out["Sample/blank ratio"] = mean_s / mean_b.replace(0, np.nan)
        out["Blank"] = mean_s < blank_ratio * mean_b
    else:
        out["Blank"] = False
    if len(qcs) >= 2:
        q = table[qcs]
        out["QC RSD %"] = 100 * q.std(axis=1, ddof=1) / q.mean(axis=1)
        out["QC unstable"] = out["QC RSD %"] > qc_rsd
    else:
        out["QC unstable"] = False
    groups = info.loc[smp, "Group"].astype(str) if smp else pd.Series(dtype=str)
    det = table[smp].notna() & (table[smp] > 0)
    freq = pd.concat([det[groups.index[groups == g]].mean(axis=1) for g in groups.unique()], axis=1).max(axis=1) \
        if len(groups) else pd.Series(0.0, index=table.index)
    out["Detected (best group) %"] = 100 * freq
    out["Rare"] = freq < min_frac
    out["keep"] = ~(out["Blank"] | out["QC unstable"] | out["Rare"])
    return out


# ------------------------------------------------------------------------------------------------ annotation
def annotate(table, samples, polarity="positive", ppm=10.0, rt_tol=0.03, min_corr=0.7):
    """Isotopes (+1.00335 / z) and adducts of the same compound: co-eluting features with the matching m/z
    difference and correlated areas across samples. Adds 'Isotope', 'Adduct' and 'Compound group' columns."""
    t = table.sort_values("rt").copy()
    t["Isotope"], t["Adduct"], t["Compound group"] = "", "", 0
    idx = list(t.index)
    mz, rt = t["mz"].to_numpy(), t["rt"].to_numpy()
    X = t[samples].fillna(0).to_numpy(float)
    parent = {f: f for f in idx}

    def find(f):
        while parent[f] != f:
            f = parent[f]
        return f
    diffs = ADDUCT_DIFFS.get(polarity, {})
    for i in range(len(idx)):
        j = i + 1
        while j < len(idx) and rt[j] - rt[i] <= rt_tol:
            a, b = (i, j) if mz[i] < mz[j] else (j, i)
            d = mz[b] - mz[a]
            corr = np.corrcoef(X[a], X[b])[0, 1] if X.shape[1] > 2 and X[a].std() > 0 and X[b].std() > 0 else 1.0
            if corr >= min_corr:
                for z in (1, 2):
                    if abs(d - C13 / z) <= mz[b] * ppm * 1e-6 * 2 and X[b].sum() < X[a].sum():
                        t.at[idx[b], "Isotope"] = f"M+1 of {idx[a]}" + (f" (z={z})" if z > 1 else "")
                        parent[find(idx[b])] = find(idx[a])
                for name, delta in diffs.items():
                    if abs(d - delta) <= mz[b] * ppm * 1e-6 * 2:
                        t.at[idx[b], "Adduct"] = f"{name} of {idx[a]}"
                        parent[find(idx[b])] = find(idx[a])
            j += 1
    roots = {r: n + 1 for n, r in enumerate(dict.fromkeys(find(f) for f in idx))}
    t["Compound group"] = [roots[find(f)] for f in t.index]
    return t.loc[table.index]


# ------------------------------------------------------------------------------------------------ statistics
NORMALISATIONS = ["None", "Total area per sample", "Median per sample", "PQN (probabilistic quotient)"]


def normalise(table, samples, method="None"):
    A = table[samples].astype(float)
    if method.startswith("PQN"):
        from jilfema.ms import qcstats
        return qcstats.pqn(A)[0]
    if method.startswith("Total"):
        s = A.sum(axis=0)
        A = A / s * s.median()
    elif method.startswith("Median"):
        m = A.median(axis=0)
        A = A / m * m.median()
    return A


def log_matrix(A, impute=None):
    """log2 of the areas; missing/zero values replaced by half of the smallest positive value of the feature, or by
    another method of jilfema.ms.qcstats.IMPUTE (k-nearest neighbours, random forest, QRILC, MNAR/MCAR mixed)."""
    if impute and impute != "Half of the feature minimum":
        from jilfema.ms import qcstats
        return qcstats.impute(A, impute)
    B = A.copy()
    for f in B.index:
        pos = B.loc[f][B.loc[f] > 0]
        fill = pos.min() / 2 if len(pos) else 1.0
        B.loc[f] = B.loc[f].where(B.loc[f] > 0, fill)
    return np.log2(B)


def bh(p):
    p = np.asarray(p, float)
    n = np.isfinite(p).sum()
    order = np.argsort(np.where(np.isfinite(p), p, np.inf))
    q = np.full_like(p, np.nan)
    prev = 1.0
    for rank in range(n, 0, -1):
        i = order[rank - 1]
        prev = min(prev, p[i] * n / rank)
        q[i] = prev
    return q


TESTS = ["Welch t-test", "Moderated t-test (limma, empirical Bayes)"]


def volcano(table, sample_info, group_a, group_b, norm="None", test=TESTS[0], impute=None):
    """log2 fold change (B / A), Welch or moderated t-test on log2 areas, Benjamini-Hochberg FDR, per feature."""
    info = sample_info.set_index("Sample")
    sa = [s for s in info.index if str(info.at[s, "Group"]) == str(group_a) and info.at[s, "Type"] == "Sample"]
    sb = [s for s in info.index if str(info.at[s, "Group"]) == str(group_b) and info.at[s, "Type"] == "Sample"]
    L = log_matrix(normalise(table, sa + sb, norm), impute)
    fc = L[sb].mean(axis=1) - L[sa].mean(axis=1)
    if test == TESTS[1]:
        from jilfema.ms import qcstats
        _, p, _ = qcstats.moderated_t(L[sa].to_numpy(), L[sb].to_numpy())
    else:
        _, p = stats.ttest_ind(L[sb], L[sa], axis=1, equal_var=False)
    from jilfema.ms import qcstats as _q
    out = pd.DataFrame({"mz": table["mz"], "rt": table["rt"], "log2 fold change": fc, "p-value": p,
                        "Cohen's d": _q.cohens_d(L[sa].to_numpy(), L[sb].to_numpy())}, index=table.index)
    out["FDR (BH)"] = bh(out["p-value"].to_numpy())
    return out


def pca_scores(table, samples, norm="None", n=3, impute=None, transform="log2"):
    from sklearn.decomposition import PCA
    A = normalise(table, samples, norm)
    if str(transform).startswith("glog"):
        from jilfema.ms import qcstats
        L = pd.DataFrame(qcstats.glog(A.to_numpy(float)), index=A.index, columns=A.columns).T
    else:
        L = log_matrix(A, impute).T
    Z = (L - L.mean()) / L.std(ddof=1).replace(0, 1)
    k = min(n, len(samples) - 1, Z.shape[1])
    p = PCA(n_components=k).fit(Z.fillna(0))
    sc = pd.DataFrame(p.transform(Z.fillna(0)), index=samples, columns=[f"PC{i + 1}" for i in range(k)])
    return sc, p.explained_variance_ratio_


def suspects(table, compounds, polarity="positive", ppm=5.0):
    """Match feature m/z to a suspect list (columns Name and Formula or Monoisotopic mass) as [M+H]+/[M+Na]+ or
    [M-H]-. Returns a DataFrame of matches."""
    from jilfema.ms import chem
    H = 1.007276
    adducts = {"[M+H]+": H, "[M+Na]+": 22.989218, "[M+NH4]+": 18.033823} if polarity == "positive" else \
        {"[M-H]-": -H, "[M+Cl]-": 34.969402}
    rows = []
    for _, c in compounds.iterrows():
        m = c.get("Monoisotopic mass", c.get("Mass"))
        m = float(m) if m not in (None, "") and pd.notna(m) else None
        if (m is None or not np.isfinite(m)) and isinstance(c.get("Formula"), str) and c.get("Formula"):
            try:
                m = chem.monoisotopic_mass(chem.parse_formula(c["Formula"]))
            except Exception:  # noqa: BLE001
                continue
        if m is None or not np.isfinite(m):
            continue
        for ad, delta in adducts.items():
            target = m + delta
            hit = table[np.abs(table["mz"] - target) / target * 1e6 <= ppm]
            for f, r in hit.iterrows():
                rows.append({"Feature": f, "mz": r["mz"], "rt": r["rt"], "Suspect": c.get("Name", ""),
                             "Formula": c.get("Formula", ""), "Adduct": ad,
                             "Error (ppm)": (r["mz"] - target) / target * 1e6,
                             "Evidence": "Mass match only", "Level": "5 (exact mass)"})
    return pd.DataFrame(rows)


# ------------------------------------------------------------------------------------------------ example study
def simulate_study(n_per_group=4, n_blanks=2, n_qc=3, n_features=40, seed=11, drift=0.12, scan_dt=0.01,
                   rt_range=(1.0, 14.0)):
    """Simulated LC-HRMS study (centroided MS1): two groups (Control, Treated), blanks and pooled QCs, compounds
    with [M+H]+ and 13C isotope peaks (some also [M+Na]+), 8 up- and 6 down-regulated in Treated, 6 blank
    contaminants, random noise peaks and a retention-time drift per sample.
    Returns (runs {name: Run}, sample table, truth table)."""
    from jilfema.ms.io import Run, Spectrum
    rng = np.random.default_rng(seed)
    comp = pd.DataFrame({"mz": rng.uniform(120, 750, n_features), "rt": rng.uniform(rt_range[0] + 0.5,
                                                                                    rt_range[1] - 0.5, n_features),
                         "area": rng.lognormal(np.log(2e5), 0.8, n_features), "sigma": rng.uniform(0.025, 0.05,
                                                                                                     n_features)})
    comp["fold"] = 1.0
    comp.loc[:7, "fold"] = rng.uniform(3, 6, 8)
    comp.loc[8:13, "fold"] = 1 / rng.uniform(3, 6, 6)
    comp["blank"] = False
    comp.loc[n_features - 6:, "blank"] = True
    comp["na"] = rng.random(n_features) < 0.3
    # a few known compounds (from the example suspect list), measured with a small mass-dependent error
    # (+3 ppm − 4 ppm per 1000 m/z), for the suspect screening and the m/z recalibration
    from jilfema.ms import chem
    comp["name"] = ""
    known = [("Caffeine", "C8H10N4O2"), ("Carbamazepine", "C15H12N2O"), ("Atrazine", "C8H14ClN5"),
             ("Sulfamethoxazole", "C10H11N3O3S"), ("Diclofenac", "C14H11Cl2NO2"), ("Metoprolol", "C15H25NO3")]
    for k, (nm, f) in zip(range(14, min(20, n_features - 6)), known):
        theo = chem.ADDUCTS["[M+H]+"].mz(chem.monoisotopic_mass(chem.parse_formula(f)))
        comp.loc[k, ["mz", "name"]] = [theo * (1 + (3.0 - 4.0 * theo / 1000) * 1e-6), nm]
    names, info = [], []
    for g in ("Control", "Treated"):
        for r in range(n_per_group):
            names.append((f"{g[:4]}_{r + 1}", "Sample", g))
    names += [(f"Blank_{r + 1}", "Blank", "Blank") for r in range(n_blanks)]
    names += [(f"QC_{r + 1}", "QC", "QC") for r in range(n_qc)]
    times = np.arange(rt_range[0], rt_range[1], scan_dt)
    runs = {}
    for name, typ, grp in names:
        shift = rng.normal(0, drift / 2)
        slope = rng.normal(0, drift / 20)
        ions = []
        for _, c in comp.iterrows():
            if typ == "Blank" and not c["blank"]:
                continue
            level = c["area"] * (1.0 if c["blank"] else (c["fold"] if grp == "Treated" else
                                                         (np.sqrt(c["fold"]) if typ == "QC" else 1.0)))
            if typ == "Blank":
                level = c["area"]
            level *= rng.lognormal(0, 0.08)
            rt_s = c["rt"] + shift + slope * (c["rt"] - 7)
            ions.append((c["mz"], rt_s, level, c["sigma"]))
            ions.append((c["mz"] + C13, rt_s, level * 0.25, c["sigma"]))
            if c["na"]:
                ions.append((c["mz"] + ADDUCT_DIFFS["positive"]["[M+Na]+"], rt_s, level * 0.4, c["sigma"]))
        ions = np.array(ions)
        spectra = []
        for t in times:
            h = ions[:, 2] / (ions[:, 3] * np.sqrt(2 * np.pi)) * np.exp(-0.5 * ((t - ions[:, 1]) / ions[:, 3]) ** 2)
            on = h > 50
            mz = ions[on, 0] * (1 + rng.normal(0, 2e-6, on.sum()))
            it = h[on] * rng.lognormal(0, 0.05, on.sum())
            nmz = rng.uniform(100, 800, 30)
            nit = rng.exponential(150, 30)
            mz, it = np.r_[mz, nmz], np.r_[it, nit]
            o = np.argsort(mz)
            spectra.append(Spectrum(mz=mz[o], intensity=it[o], ms_level=1, rt=float(t), polarity="positive"))
        runs[name] = Run(name, spectra, "simulated")
    info = pd.DataFrame(names, columns=["Sample", "Type", "Group"])
    return runs, info, comp


# ------------------------------------------------------------------------------------------------ large studies
class FolderRuns:
    """Runs of a folder, read from disk only when used and kept for the last `keep` files — so studies with hundreds
    of files need memory for a few files only. Behaves like a read-only dict {name: Run}."""

    def __init__(self, paths, keep=2):
        import os
        self.paths = {os.path.splitext(os.path.basename(str(p).rstrip("/\\")))[0]: p for p in paths}
        self.keep = keep
        self._cache = {}

    def __getitem__(self, name):
        from jilfema.ms import io as msio
        if name in self._cache:
            run = self._cache.pop(name)
        else:
            run = msio.read_any(self.paths[name], name=name, lazy=False)
        self._cache[name] = run
        while len(self._cache) > self.keep:
            self._cache.pop(next(iter(self._cache)))
        return run

    def get(self, name, default=None):
        return self[name] if name in self.paths else default

    def __iter__(self):
        return iter(self.paths)

    def __len__(self):
        return len(self.paths)

    def __contains__(self, name):
        return name in self.paths

    def keys(self):
        return self.paths.keys()

    def values(self):
        return (self[n] for n in self.paths)

    def items(self):
        return ((n, self[n]) for n in self.paths)


def _detect_path(args):
    path, kw = args
    from jilfema.ms import io as msio
    try:
        return detect(msio.read_any(path, lazy=False), **kw), None
    except Exception as e:  # noqa: BLE001
        return None, str(e)


def detect_many(runs, names, workers=1, progress=None, **kw):
    """detect() for many runs: {name: features}, {name: error}. With FolderRuns and workers > 1, files are read
    and processed in separate processes (desktop/browser builds: one by one)."""
    from jilfema.ms.quant import can_use_processes
    out, errors = {}, {}
    names = list(names)
    if isinstance(runs, FolderRuns) and workers > 1 and can_use_processes() and len(names) > 1:
        import multiprocessing as mp
        import os
        from concurrent.futures import ProcessPoolExecutor
        ctx = mp.get_context("fork" if hasattr(os, "fork") and os.name != "nt" else "spawn")
        with ProcessPoolExecutor(max_workers=workers, mp_context=ctx) as ex:
            for k, (n, (df, err)) in enumerate(zip(names, ex.map(_detect_path, [(runs.paths[n], kw) for n in names]))):
                if err:
                    errors[n] = err
                else:
                    out[n] = df
                if progress:
                    progress((k + 1) / len(names), n)
        return out, errors
    for k, n in enumerate(names):
        try:
            out[n] = detect(runs[n], **kw)
        except Exception as e:  # noqa: BLE001
            errors[n] = str(e)
        if progress:
            progress((k + 1) / len(names), n)
    return out, errors
