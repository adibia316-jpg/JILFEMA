"""Diversity of communities from a samples × taxa count table (OTU/ASV tables, species counts): alpha diversity,
rarefaction, beta diversity (distances), PCoA and PERMANOVA. The definitions follow scikit-bio and the R package
vegan, and the results are checked against scikit-bio (tests/test_seq.py)."""

import numpy as np
import pandas as pd
from scipy import stats
from scipy.special import gammaln
from scipy.spatial.distance import pdist, squareform

ALPHA = ["Observed taxa", "Chao1", "Shannon (ln)", "Simpson (1 − D)", "Inverse Simpson", "Pielou evenness",
         "Good's coverage", "Reads"]
BETA = ["Bray-Curtis", "Jaccard (presence/absence)", "Aitchison (CLR, Euclidean)", "Euclidean"]


def _counts(X):
    A = np.asarray(X, float)
    if np.any(A < 0):
        raise ValueError("Counts must not be negative.")
    return np.nan_to_num(A)


def alpha(X):
    """Alpha-diversity table (one row per sample). X: samples × taxa counts (DataFrame)."""
    A = _counts(X)
    rows = []
    for c in A:
        n = c.sum()
        s = int((c > 0).sum())
        p = c[c > 0] / n if n > 0 else np.array([])
        h = float(-(p * np.log(p)).sum()) if n > 0 else np.nan
        d = float((p ** 2).sum()) if n > 0 else np.nan
        f1, f2 = int(np.isclose(c, 1).sum()), int(np.isclose(c, 2).sum())
        rows.append({"Observed taxa": s,
                     "Chao1": s + f1 * (f1 - 1) / (2 * (f2 + 1)),  # bias-corrected (Chao 1987; scikit-bio default)
                     "Shannon (ln)": h,
                     "Simpson (1 − D)": 1 - d if n > 0 else np.nan,
                     "Inverse Simpson": 1 / d if n > 0 and d > 0 else np.nan,
                     "Pielou evenness": h / np.log(s) if s > 1 else np.nan,
                     "Good's coverage": 1 - f1 / n if n > 0 else np.nan,
                     "Reads": n})
    return pd.DataFrame(rows, index=getattr(X, "index", None))


def rarefaction_curve(counts, depths):
    """Expected number of taxa in random subsamples of each depth, without replacement (exact formula, Hurlbert
    1971; as vegan::rarefy)."""
    c = _counts(counts)
    c = c[c > 0]
    n = c.sum()
    out = []
    for m in depths:
        if m > n:
            out.append(np.nan)
            continue
        # 1 − C(n − c_i, m) / C(n, m), with log-gamma for large numbers
        with np.errstate(invalid="ignore"):
            lp = gammaln(n - c + 1) - gammaln(n - c - m + 1) - gammaln(n + 1) + gammaln(n - m + 1)
        absent = np.where(n - c >= m, np.exp(lp), 0.0)
        out.append(float((1 - absent).sum()))
    return np.array(out)


def rarefy(X, depth, seed=0):
    """Random subsample of each sample to `depth` reads (samples with fewer reads are dropped)."""
    A = _counts(X).round().astype(int)
    rng = np.random.default_rng(seed)
    keep = A.sum(axis=1) >= depth
    out = np.zeros_like(A[keep])
    for k, c in enumerate(A[keep]):
        pool = np.repeat(np.arange(len(c)), c)
        pick = rng.choice(pool, int(depth), replace=False)
        out[k] = np.bincount(pick, minlength=len(c))
    return pd.DataFrame(out, index=np.asarray(X.index)[keep], columns=X.columns)


def clr(X):
    A = _counts(X)
    pos = A[A > 0]
    pseudo = pos.min() / 2 if pos.size else 0.5
    L = np.log(A + pseudo * (A == 0))  # only zeros are replaced
    return L - L.mean(axis=1, keepdims=True)


def beta(X, metric="Bray-Curtis"):
    """Distance matrix (DataFrame) between samples."""
    A = _counts(X)
    if metric.startswith("Bray"):
        d = pdist(A, "braycurtis")
    elif metric.startswith("Jaccard"):
        d = pdist(A > 0, "jaccard")
    elif metric.startswith("Aitchison"):
        d = pdist(clr(A), "euclidean")
    else:
        d = pdist(A, "euclidean")
    d = np.nan_to_num(d)
    names = list(getattr(X, "index", range(len(A))))
    return pd.DataFrame(squareform(d), index=names, columns=names)


def pcoa(D, k=3):
    """Principal coordinates analysis (classical scaling) of a distance DataFrame.
    Returns (coordinates DataFrame, proportion explained per axis) as scikit-bio."""
    d = D.to_numpy(float)
    n = len(d)
    A = -0.5 * d ** 2
    J = np.eye(n) - np.ones((n, n)) / n
    B = J @ A @ J
    w, v = np.linalg.eigh(B)
    order = np.argsort(w)[::-1]
    w, v = w[order], v[:, order]
    k = min(k, n - 1)
    coords = v[:, :k] * np.sqrt(np.clip(w[:k], 0, None))
    prop = w[:k] / w[w > 0].sum()  # as scikit-bio: share of the sum of the positive eigenvalues
    cols = [f"PC{i + 1}" for i in range(k)]
    return pd.DataFrame(coords, index=D.index, columns=cols), pd.Series(prop, index=cols)


def permanova(D, groups, permutations=999, seed=0):
    """PERMANOVA (Anderson 2001): pseudo-F and permutation p-value of differences between groups."""
    d = D.to_numpy(float)
    g = np.asarray(groups)
    labels, gi = np.unique(g, return_inverse=True)
    n, a = len(g), len(labels)
    if a < 2 or a >= n:
        raise ValueError("Need at least 2 groups and more samples than groups.")
    d2 = d ** 2
    sst = d2[np.triu_indices(n, 1)].sum() / n

    def f_stat(idx):
        ssw = 0.0
        for k in range(a):
            m = idx == k
            nk = m.sum()
            ssw += d2[np.ix_(m, m)][np.triu_indices(nk, 1)].sum() / nk
        return ((sst - ssw) / (a - 1)) / (ssw / (n - a)), ssw

    f, ssw = f_stat(gi)
    rng = np.random.default_rng(seed)
    perm = np.array([f_stat(rng.permutation(gi))[0] for _ in range(permutations)])
    p = (np.sum(perm >= f - 1e-12) + 1) / (permutations + 1)
    return {"pseudo-F": float(f), "p-value": float(p), "R²": float(1 - ssw / sst), "groups": a, "samples": n,
            "permutations": permutations}


def permdisp(D, groups):
    """Test of equal spread within groups (Anderson 2006, as vegan betadisper with type = "centroid"): distances to
    the group centroid in PCoA space (negative eigenvalues included), compared with ANOVA. A significant result
    means PERMANOVA differences may be due to spread."""
    d = D.to_numpy(float)
    n = len(d)
    A = -0.5 * d ** 2
    J = np.eye(n) - np.ones((n, n)) / n
    w, v = np.linalg.eigh(J @ A @ J)
    pos, neg = w > 1e-10, w < -1e-10
    Xp, Xn = v[:, pos] * np.sqrt(w[pos]), v[:, neg] * np.sqrt(-w[neg])
    g = np.asarray(groups)
    dist = np.zeros(n)
    for lab in np.unique(g):
        m = g == lab
        dp = ((Xp[m] - Xp[m].mean(axis=0)) ** 2).sum(axis=1)
        dn = ((Xn[m] - Xn[m].mean(axis=0)) ** 2).sum(axis=1) if Xn.shape[1] else 0
        dist[m] = np.sqrt(np.clip(dp - dn, 0, None))
    f, p = stats.f_oneway(*[dist[g == lab] for lab in np.unique(g)])
    return {"F": float(f), "p-value": float(p)}, pd.Series(dist, index=D.index)


def group_tests(adiv, groups):
    """Kruskal-Wallis test of each alpha index between groups."""
    g = pd.Series(np.asarray(groups), index=adiv.index)
    rows = []
    for col in adiv.columns:
        if col == "Reads":
            continue
        parts = [adiv.loc[g == lab, col].dropna() for lab in g.unique()]
        parts = [x for x in parts if len(x)]
        if len(parts) >= 2 and sum(len(x) for x in parts) > len(parts):
            try:
                h, p = stats.kruskal(*parts)
            except ValueError:  # all values equal
                h, p = 0.0, 1.0
            rows.append({"Index": col, "Kruskal-Wallis H": h, "p-value": p})
    return pd.DataFrame(rows)


def example(seed=3):
    """Simulated counts: 3 habitats × 6 samples, 60 taxa with habitat-specific abundances and uneven depth."""
    rng = np.random.default_rng(seed)
    taxa = [f"ASV{i + 1}" for i in range(60)]
    base = rng.lognormal(0, 1.5, 60)
    rows, names, groups = [], [], []
    for h, hab in enumerate(["Influent", "Activated sludge", "Effluent"]):
        w = base * np.exp(rng.normal(0, 1.2, 60))
        w[rng.choice(60, 15 + 10 * h, replace=False)] = 0  # fewer taxa downstream
        for r in range(6):
            p = w * np.exp(rng.normal(0, 0.3, 60))
            rows.append(rng.multinomial(int(rng.integers(3000, 9000)), p / p.sum()))
            names.append(f"{hab[:3].upper()}-{r + 1}")
            groups.append(hab)
    df = pd.DataFrame(rows, columns=taxa)
    df.insert(0, "Habitat", groups)
    df.insert(0, "Sample", names)
    return df
