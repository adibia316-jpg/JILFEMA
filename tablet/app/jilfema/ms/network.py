"""Ion identity, molecular networking and comparison with other software.

Ion identity (after MZmine ion identity networking, Schmid et al. 2021, Nat. Commun. 12:3832):
features of one compound co-elute with the same peak shape. Pairs of features within the RT tolerance are
linked when (1) their chromatographic peak shapes correlate (Pearson r of the extracted-ion traces in the samples
where both are most intense), (2) their areas correlate across samples, and (3) their m/z difference is explained
by two ion species of the same neutral mass M ([M+H]+, [M+Na]+, [M+NH4]+, [M+K]+, [M+H−H2O]+, [M+H−NH3]+,
[2M+H]+, [2M+Na]+, [M+2H]2+ … or the negative-mode equivalents). Each group gets its neutral mass and every
feature its ion identity; isotopes (+1.00336/z) are marked too.

Molecular networking (feature-based molecular networking, Nothias et al. 2020, Nat. Methods 17:905; GNPS,
Wang et al. 2016): the best MS/MS spectrum of every feature is compared with every other by the modified cosine
(fragments match directly or shifted by the precursor m/z difference). Edges need a score ≥ min_score and ≥
min_peaks matched fragments; each node keeps its top_k best edges, and clusters larger than max_cluster are split
by raising the threshold, as GNPS does. Structurally related compounds (a parent and its transformation products,
homologues) end up connected, so one identified node helps to annotate its neighbours.

Comparison: a feature table exported by MZmine, MS-DIAL, XCMS or another tool (or a vendor quantitation report)
is matched to JILFEMA's features (m/z within ppm, RT within tolerance) or results (compound and sample names):
counts found by both or one only, and the agreement of the areas or concentrations (log–log correlation, slope,
median ratio, Bland–Altman limits).
"""

import numpy as np
import pandas as pd

PROTON = 1.007276
NA, NH4, K = 22.989218, 18.033823, 38.963158
H2O, NH3 = 18.010565, 17.026549
# ion species: name -> (multiplier of M, charge, mass added) so that m/z = (k·M + add) / z
IONS = {
    "positive": {"[M+H]+": (1, 1, PROTON), "[M+Na]+": (1, 1, NA), "[M+NH4]+": (1, 1, NH4), "[M+K]+": (1, 1, K),
                 "[M+H-H2O]+": (1, 1, PROTON - H2O), "[M+H-NH3]+": (1, 1, PROTON - NH3),
                 "[2M+H]+": (2, 1, PROTON), "[2M+Na]+": (2, 1, NA), "[M+2H]2+": (1, 2, 2 * PROTON)},
    "negative": {"[M-H]-": (1, 1, -PROTON), "[M+Cl]-": (1, 1, 34.969402 + 0.000549),
                 "[M+FA-H]-": (1, 1, 46.005480 - PROTON), "[M-H-H2O]-": (1, 1, -PROTON - H2O),
                 "[2M-H]-": (2, 1, -PROTON), "[M-2H]2-": (1, 2, -2 * PROTON)},
}
C13 = 1.003355


def neutral(mz, ion, polarity="positive"):
    k, z, add = IONS[polarity][ion]
    return (mz * z - add) / k


def ion_mz(M, ion, polarity="positive"):
    k, z, add = IONS[polarity][ion]
    return (k * M + add) / z


def _shape_r(runs, samples, a, b, table, tol_ppm=10.0, top=3):
    """Median Pearson r of the XIC shapes of features a and b in the samples where a is most intense."""
    if not runs:
        return np.nan
    order = table.loc[a, samples].astype(float).sort_values(ascending=False).index[:top]
    rs = []
    for s in order:
        run = runs.get(s) if hasattr(runs, "get") else runs[s]
        if run is None:
            continue
        rt = table.at[a, "rt"]
        try:
            ta, ya = run.xic(table.at[a, "mz"], tol_ppm)
            tb, yb = run.xic(table.at[b, "mz"], tol_ppm)
        except Exception:  # noqa: BLE001
            continue
        m = (ta > rt - 0.15) & (ta < rt + 0.15)
        if m.sum() < 5:
            continue
        yb2 = np.interp(ta[m], tb, yb)
        if np.std(ya[m]) > 0 and np.std(yb2) > 0:
            rs.append(np.corrcoef(ya[m], yb2)[0, 1])
    return float(np.median(rs)) if rs else np.nan


def ion_identity(table, samples, polarity="positive", ppm=5.0, rt_tol=0.05, min_area_r=0.6, min_shape_r=0.8,
                 runs=None, max_pairs=200000):
    """Ion identities of the features. Returns a copy of table with 'Ion', 'Neutral mass', 'IIN group',
    'Isotope of' and 'Shape r' columns, and the edge list (DataFrame a, b, kind, ion_a, ion_b, shape_r, area_r)."""
    pol = polarity if polarity in IONS else "positive"
    t = table.copy()
    t["Ion"], t["Neutral mass"], t["IIN group"], t["Isotope of"], t["Shape r"] = "", np.nan, 0, "", np.nan
    order = t.sort_values("rt").index.to_list()
    mz, rt = t.loc[order, "mz"].to_numpy(float), t.loc[order, "rt"].to_numpy(float)
    X = np.log1p(t.loc[order, samples].fillna(0).to_numpy(float)) if samples else np.zeros((len(order), 0))
    ions = list(IONS[pol])
    edges = []
    n_pairs = 0
    for i in range(len(order)):
        j = i + 1
        while j < len(order) and rt[j] - rt[i] <= rt_tol and n_pairs < max_pairs:
            n_pairs += 1
            a, b = order[i], order[j]
            ar = np.corrcoef(X[i], X[j])[0, 1] if X.shape[1] > 2 and X[i].std() > 0 and X[j].std() > 0 else 1.0
            if ar < min_area_r:
                j += 1
                continue
            lo, hi = (i, j) if mz[i] < mz[j] else (j, i)
            found = None
            for z in (1, 2):  # isotope
                if abs(mz[hi] - mz[lo] - C13 / z) <= mz[hi] * ppm * 2e-6:
                    found = ("isotope", "", "")
            if found is None:
                for p in ions:
                    Mp = neutral(mz[i], p, pol)
                    for q in ions:
                        if q == p:
                            continue
                        if abs(ion_mz(Mp, q, pol) - mz[j]) <= mz[j] * ppm * 1e-6:
                            found = ("ion", p, q)
                            break
                    if found:
                        break
            if found:
                sr = _shape_r(runs, samples, a, b, t) if runs else np.nan
                if np.isfinite(sr) and sr < min_shape_r:
                    j += 1
                    continue
                edges.append({"a": a, "b": b, "kind": found[0], "ion_a": found[1], "ion_b": found[2],
                              "shape_r": sr, "area_r": ar})
            j += 1
    E = pd.DataFrame(edges, columns=["a", "b", "kind", "ion_a", "ion_b", "shape_r", "area_r"])
    # groups: connected components of the edges; ion assignment by vote (most-supported hypothesis per feature)
    parent = {f: f for f in t.index}

    def find(f):
        while parent[f] != f:
            parent[f] = parent[parent[f]]
            f = parent[f]
        return f
    votes = {}
    for _, e in E.iterrows():
        parent[find(e["b"])] = find(e["a"])
        if e["kind"] == "ion":
            for f, ion in ((e["a"], e["ion_a"]), (e["b"], e["ion_b"])):
                votes.setdefault(f, {}).setdefault(ion, 0)
                votes[f][ion] += 1
        else:
            lo, hi = (e["a"], e["b"]) if t.at[e["a"], "mz"] < t.at[e["b"], "mz"] else (e["b"], e["a"])
            t.at[hi, "Isotope of"] = str(lo)
        if np.isfinite(e["shape_r"]):
            for f in (e["a"], e["b"]):
                t.at[f, "Shape r"] = max(t.at[f, "Shape r"], e["shape_r"]) if np.isfinite(t.at[f, "Shape r"]) \
                    else e["shape_r"]
    for f, v in votes.items():
        best = max(v.items(), key=lambda kv: (kv[1], kv[0] in ("[M+H]+", "[M-H]-")))[0]
        t.at[f, "Ion"] = best
        t.at[f, "Neutral mass"] = neutral(t.at[f, "mz"], best, pol)
    comps = {}
    for f in t.index:
        comps.setdefault(find(f), []).append(f)
    n = 0
    for members in comps.values():
        if len(members) > 1:
            n += 1
            t.loc[members, "IIN group"] = n
            m = t.loc[members, "Neutral mass"].dropna()
            if len(m):
                t.loc[members, "Group neutral mass"] = float(m.median())
    return t, E


# ------------------------------------------------------------------------------------------------ MS/MS network
def _clean(mz, it, prec, top=50, min_rel=0.01):
    mz, it = np.asarray(mz, float), np.asarray(it, float)
    keep = (mz < prec - 0.5) & (it >= min_rel * (it.max() if len(it) else 0))
    mz, it = mz[keep], it[keep]
    if len(mz) > top:
        o = np.argsort(it)[::-1][:top]
        mz, it = mz[o], it[o]
    o = np.argsort(mz)
    it = np.sqrt(it[o])
    norm = np.linalg.norm(it)
    return mz[o], it / norm if norm > 0 else it


def modified_cosine(a, b, tol=0.02):
    """Modified cosine of two cleaned spectra (mz, sqrt-normalised intensity, precursor): fragments match directly or
    shifted by the precursor difference; greedy one-to-one assignment by product. Returns (score, matched)."""
    (am, ai, ap), (bm, bi, bp) = a, b
    shift = ap - bp
    cand = []
    for s in (0.0, shift) if abs(shift) > tol else (0.0,):
        for i, m in enumerate(am):
            lo, hi = np.searchsorted(bm, [m - s - tol, m - s + tol])
            for j in range(lo, hi):
                cand.append((ai[i] * bi[j], i, j))
    cand.sort(reverse=True)
    used_a, used_b, score, n = set(), set(), 0.0, 0
    for p, i, j in cand:
        if i in used_a or j in used_b:
            continue
        used_a.add(i)
        used_b.add(j)
        score += p
        n += 1
    return float(score), n


def molecular_network(spectra, min_score=0.7, min_peaks=4, top_k=10, max_cluster=100, tol=0.02):
    """spectra: {feature: (mz array, intensity array, precursor m/z)}. Returns the edge DataFrame (source, target,
    weight = cosine, matched, delta m/z) after the top-k and cluster-size rules."""
    keys = list(spectra)
    cl = {k: (*_clean(*spectra[k]), spectra[k][2]) for k in keys}
    cl = {k: v for k, v in cl.items() if len(v[0]) >= min_peaks}
    keys = list(cl)
    rows = []
    for x in range(len(keys)):
        for y in range(x + 1, len(keys)):
            s, n = modified_cosine(cl[keys[x]], cl[keys[y]], tol)
            if s >= min_score and n >= min_peaks:
                rows.append((keys[x], keys[y], s, n, cl[keys[y]][2] - cl[keys[x]][2]))
    E = pd.DataFrame(rows, columns=["source", "target", "weight", "matched", "delta m/z"])
    if E.empty:
        return E
    # top-k per node (an edge stays when it is in the top k of both nodes)
    rank = {}
    for node in set(E["source"]) | set(E["target"]):
        m = E[(E["source"] == node) | (E["target"] == node)].sort_values("weight", ascending=False)
        rank[node] = set(m.index[:top_k])
    E = E[[i in rank[s] and i in rank[t] for i, s, t in zip(E.index, E["source"], E["target"])]]
    # split clusters above max_cluster by removing their weakest edges
    while True:
        comp = components(E)
        big = [c for c in comp if len(c) > max_cluster]
        if not big:
            break
        for c in big:
            inside = E[E["source"].isin(c)]
            E = E.drop(inside["weight"].idxmin())
    return E.reset_index(drop=True)


def components(E):
    parent = {}

    def find(f):
        parent.setdefault(f, f)
        while parent[f] != f:
            parent[f] = parent[parent[f]]
            f = parent[f]
        return f
    for s, t in zip(E["source"], E["target"]):
        parent[find(s)] = find(t)
    groups = {}
    for f in list(parent):
        groups.setdefault(find(f), set()).add(f)
    return list(groups.values())


def feature_spectra(table, runs, features=None, ppm=10.0, rt_tol=0.1, polarity=None):
    """Best MS/MS spectrum of each feature from the runs (DDA / PRM scans with a precursor)."""
    from jilfema.ms import annotate as A
    idx = A.ms2_index(runs)
    out = {}
    for f in features if features is not None else table.index:
        s = A.best_ms2(runs, idx, float(table.at[f, "mz"]), float(table.at[f, "rt"]), ppm, rt_tol,polarity=polarity)
        if s is not None and len(s.mz):
            out[f] = (np.asarray(s.mz, float), np.asarray(s.intensity, float), float(table.at[f, "mz"]))
    return out


def to_cytoscape(E, nodes):
    """Edge and node tables (CSV) for Cytoscape or Gephi."""
    return E.rename(columns={"weight": "cosine"}), nodes


# ------------------------------------------------------------------------------------------------ comparison
FORMATS = {
    "MZmine": {"mz": ["row m/z"], "rt": ["row retention time"], "area": [" peak area", ":area", ".mzml area",
                                                                          " area"]},
    "MS-DIAL": {"mz": ["average mz"], "rt": ["average rt(min)"], "area": []},
    "XCMS": {"mz": ["mzmed", "mz"], "rt": ["rtmed", "rt"], "area": []},
}


def read_external(df, rt_unit="auto"):
    """Standardise an external feature table: mz, rt (minutes) and sample columns. Detects MZmine, MS-DIAL,
    XCMS and generic tables (columns mz / m/z and rt / retention time)."""
    low = {str(c).lower().strip(): c for c in df.columns}

    def find(names):
        for n in names:
            if n in low:
                return low[n]
        return None
    mzc = find(["row m/z", "average mz", "mzmed", "mz", "m/z", "precursor m/z"])
    rtc = find(["row retention time", "average rt(min)", "rtmed", "rt", "rt (min)", "retention time"])
    if mzc is None or rtc is None:
        raise ValueError("No m/z and retention-time columns found (MZmine, MS-DIAL, XCMS or mz / rt).")
    out = pd.DataFrame({"mz": pd.to_numeric(df[mzc], errors="coerce"), "rt": pd.to_numeric(df[rtc], errors="coerce")})
    rt = out["rt"]
    if rt_unit == "seconds" or (rt_unit == "auto" and rt.max() > 90):  # XCMS reports seconds
        out["rt"] = rt / 60
    samples = {}
    for c in df.columns:
        cl = str(c).lower()
        if c in (mzc, rtc) or not pd.api.types.is_numeric_dtype(df[c]):
            continue
        name = None
        for suf in (" peak area", ":area", " area"):
            if cl.endswith(suf):
                name = str(c)[: -len(suf)]
                break
        if name is None and not any(k in cl for k in ("id", "rt", "mz", "m/z", "fill", "s/n", "height",
                                                      "charge", "isotope", "npeaks", "into", "maxo", "min", "max")):
            name = str(c)
        if name:
            name = name.replace(".mzML", "").replace(".mzXML", "").replace(".raw", "").strip()
            samples[name] = pd.to_numeric(df[c], errors="coerce")
    for k, v in samples.items():
        out[k] = v.values
    return out.dropna(subset=["mz", "rt"]).reset_index(drop=True)


def match_features(mine, other, ppm=10.0, rt_tol=0.2):
    """One-to-one matches (nearest by a combined m/z–RT distance) between two feature tables (mz, rt)."""
    a_mz, a_rt = mine["mz"].to_numpy(float), mine["rt"].to_numpy(float)
    b_mz, b_rt = other["mz"].to_numpy(float), other["rt"].to_numpy(float)
    order = np.argsort(b_mz)
    bs = b_mz[order]
    cand = []
    for i in range(len(a_mz)):
        tol = a_mz[i] * ppm * 1e-6
        lo, hi = np.searchsorted(bs, [a_mz[i] - tol, a_mz[i] + tol])
        for k in range(lo, hi):
            j = order[k]
            if abs(b_rt[j] - a_rt[i]) <= rt_tol:
                d = ((b_mz[j] - a_mz[i]) / tol) ** 2 + ((b_rt[j] - a_rt[i]) / rt_tol) ** 2
                cand.append((d, i, j))
    cand.sort()
    ua, ub, rows = set(), set(), []
    for d, i, j in cand:
        if i in ua or j in ub:
            continue
        ua.add(i)
        ub.add(j)
        rows.append({"mine": mine.index[i], "other": other.index[j],
                     "Δm/z (ppm)": (b_mz[j] - a_mz[i]) / a_mz[i] * 1e6, "ΔRT (min)": b_rt[j] - a_rt[i]})
    return pd.DataFrame(rows, columns=["mine", "other", "Δm/z (ppm)", "ΔRT (min)"])


def agreement(x, y):
    """Agreement of two sets of positive values (areas, concentrations): n, Pearson r of log10, slope of log10 y on
    log10 x, median ratio y/x, and Bland–Altman bias and limits of agreement of the log10 ratio (as %)."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    ok = np.isfinite(x) & np.isfinite(y) & (x > 0) & (y > 0)
    x, y = x[ok], y[ok]
    if len(x) < 3:
        return {"n": int(len(x))}
    lx, ly = np.log10(x), np.log10(y)
    d = ly - lx
    slope = np.polyfit(lx, ly, 1)[0] if np.std(lx) > 0 else np.nan
    return {"n": int(len(x)), "r (log)": float(np.corrcoef(lx, ly)[0, 1]) if np.std(lx) > 0 and np.std(ly) > 0
            else np.nan, "Slope (log)": float(slope), "Median ratio": float(np.median(y / x)),
            "Bias (%)": float((10 ** d.mean() - 1) * 100),
            "95 % limits (%)": f"{(10 ** (d.mean() - 1.96 * d.std(ddof=1)) - 1) * 100:.0f} to "
                               f"{(10 ** (d.mean() + 1.96 * d.std(ddof=1)) - 1) * 100:.0f}"}


def compare_features(mine, other, samples=None, ppm=10.0, rt_tol=0.2):
    """Summary and per-sample agreement of the areas between JILFEMA's feature table and an external one."""
    m = match_features(mine, other, ppm, rt_tol)
    common = [s for s in (samples or []) if s in other.columns]
    summary = {"JILFEMA features": len(mine), "Other features": len(other), "Found by both": len(m),
               "Only JILFEMA": len(mine) - len(m), "Only other": len(other) - len(m),
               "Median Δm/z (ppm)": float(m["Δm/z (ppm)"].median()) if len(m) else np.nan,
               "Median ΔRT (min)": float(m["ΔRT (min)"].median()) if len(m) else np.nan}
    per = []
    for s in common:
        per.append({"Sample": s, **agreement(mine.loc[m["mine"], s].values, other.loc[m["other"], s].values)})
    return summary, m, pd.DataFrame(per)


def compare_results(mine, other, value="Concentration"):
    """Quantitation results vs a vendor report. Both tables need Compound and a sample column (Sample name or
    File); the other table's value column is the first numeric column named like the value, area or amount."""
    def key_col(d):
        for c in ("Sample name", "File", "Sample", "Name", "Sample Name", "Data File", "Filename"):
            if c in d:
                return c
        raise ValueError("No sample column (Sample, Sample name, File …).")
    oc = next((c for c in other.columns if str(c).lower() in ("compound", "name", "analyte", "compound name")), None)
    if oc is None:
        raise ValueError("The other table needs a Compound (or Name / Analyte) column.")
    nums = [c for c in other.columns if pd.api.types.is_numeric_dtype(other[c])]
    wanted = (("concentration", "conc", "amount", "calculated") if value.lower().startswith("conc") else
              ("area", "resp")) + (value.lower(),)
    vc = next((c for k in wanted for c in nums if k in str(c).lower()), None)
    if vc is None:
        raise ValueError("No numeric concentration / amount / area column in the other table.")
    a = mine[["Compound", key_col(mine), value]].rename(columns={key_col(mine): "Sample", value: "JILFEMA"})
    b = other[[oc, key_col(other), vc]].rename(columns={oc: "Compound", key_col(other): "Sample", vc: "Other"})
    for d in (a, b):
        d["Sample"] = d["Sample"].astype(str).str.replace(r"\.(mzML|mzXML|raw|d)$", "", regex=True).str.strip()
        d["Compound"] = d["Compound"].astype(str).str.strip()
    j = a.merge(b, on=["Compound", "Sample"])
    rows = [{"Compound": c, **agreement(g["JILFEMA"], g["Other"])} for c, g in j.groupby("Compound")]
    return j, pd.DataFrame(rows)
