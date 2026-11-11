"""Combining two feature tables measured with different methods, batches or laboratories (after metabCombiner,
Habra et al. 2021, Anal. Chem. 93:5028).

1. Anchors: features that match uniquely by m/z (± ppm) and have a similar intensity rank in both tables (the most
   abundant features, mutual best matches).
2. Retention-time mapping: a smooth monotone curve (LOWESS, as jilfema.ms.rtpredict.projection) from the anchors
   maps table X's retention times onto table Y's, so different gradients or columns can be combined.
3. Scoring of every candidate pair within ± ppm: exp(−(Δm/z / ppm)²) · exp(−(ΔRT after mapping / RT tolerance)²) ·
   exp(−(Δ intensity quantile / 0.3)²) (similarity of the intensity ranks); one-to-one pairs are chosen greedily by
   score.
4. The combined table holds the matched features (with both m/z and RT and the sample columns of both tables), and
   optionally the unmatched ones of either table.
"""

import numpy as np
import pandas as pd

from jilfema.ms import rtpredict


def _quantile(table, samples):
    m = table[samples].astype(float).where(lambda d: d > 0).median(axis=1) if samples else \
        pd.Series(1.0, index=table.index)
    return m.rank(pct=True).fillna(0).to_numpy()


def anchors(x, y, xs, ys, ppm=10.0, top=0.5, max_q_diff=0.2):
    """Mutual best m/z matches among the more abundant features with similar intensity ranks."""
    qx, qy = _quantile(x, xs), _quantile(y, ys)
    ymz = y["mz"].to_numpy(float)
    order = np.argsort(ymz)
    sy = ymz[order]
    pairs = []
    for i, (m, q) in enumerate(zip(x["mz"].to_numpy(float), qx)):
        if q < 1 - top:
            continue
        tol = m * ppm * 1e-6
        lo, hi = np.searchsorted(sy, [m - tol, m + tol])
        cand = [order[k] for k in range(lo, hi) if qy[order[k]] >= 1 - top and abs(qy[order[k]] - q) <= max_q_diff]
        if len(cand) == 1:
            pairs.append((i, cand[0]))
    # keep mutual (each y used once)
    used = {}
    for i, j in pairs:
        used.setdefault(j, []).append(i)
    return [(v[0], j) for j, v in used.items() if len(v) == 1]


def combine(x, y, xs=None, ys=None, ppm=10.0, rt_tol=0.3, keep_unmatched=False, frac=0.5):
    """Combine feature tables x and y (columns mz, rt and sample columns xs, ys). Returns (combined DataFrame,
    report dict with anchors, RT-map error and counts)."""
    xs, ys = list(xs or []), list(ys or [])
    a = anchors(x, y, xs, ys, ppm)
    if len(a) < 5:
        raise ValueError(f"Only {len(a)} anchor features found; at least 5 are needed to map the retention times. "
                         "Widen the m/z tolerance or check that the tables are from the same kind of samples.")
    ax = x["rt"].to_numpy(float)[[i for i, _ in a]]
    ay = y["rt"].to_numpy(float)[[j for _, j in a]]
    rtmap = rtpredict.projection(ax, ay, frac)
    x_rt_mapped = rtpredict.project(rtmap, x["rt"].to_numpy(float))
    qx, qy = _quantile(x, xs), _quantile(y, ys)
    ymz, yrt = y["mz"].to_numpy(float), y["rt"].to_numpy(float)
    order = np.argsort(ymz)
    sy = ymz[order]
    cand = []
    for i, m in enumerate(x["mz"].to_numpy(float)):
        tol = m * ppm * 1e-6
        lo, hi = np.searchsorted(sy, [m - tol, m + tol])
        for k in range(lo, hi):
            j = order[k]
            drt = yrt[j] - x_rt_mapped[i]
            if abs(drt) > 3 * rt_tol:
                continue
            score = np.exp(-((ymz[j] - m) / tol) ** 2) * np.exp(-(drt / rt_tol) ** 2) * \
                np.exp(-((qy[j] - qx[i]) / 0.3) ** 2)
            cand.append((score, i, j, drt))
    cand.sort(reverse=True)
    ui, uj, rows = set(), set(), []
    for score, i, j, drt in cand:
        if i in ui or j in uj or score < 0.05:
            continue
        ui.add(i)
        uj.add(j)
        r = {"Feature X": x.index[i], "Feature Y": y.index[j], "mz X": x["mz"].iat[i], "mz Y": ymz[j],
             "rt X": x["rt"].iat[i], "rt Y": yrt[j], "rt X mapped": x_rt_mapped[i], "Score": score}
        r.update({f"X: {c}": x[c].iat[i] for c in xs})
        r.update({f"Y: {c}": y[c].iat[j] for c in ys})
        rows.append(r)
    out = pd.DataFrame(rows)
    if keep_unmatched:
        extra = []
        for i in set(range(len(x))) - ui:
            extra.append({"Feature X": x.index[i], "mz X": x["mz"].iat[i], "rt X": x["rt"].iat[i],
                          "rt X mapped": x_rt_mapped[i], **{f"X: {c}": x[c].iat[i] for c in xs}})
        for j in set(range(len(y))) - uj:
            extra.append({"Feature Y": y.index[j], "mz Y": ymz[j], "rt Y": yrt[j],
                          **{f"Y: {c}": y[c].iat[j] for c in ys}})
        out = pd.concat([out, pd.DataFrame(extra)], ignore_index=True)
    rep = {"Anchors": len(a), "RT map error (min, LOO)": rtmap["rmse_cv"], "Matched": len(rows),
           "Only in X": len(x) - len(ui), "Only in Y": len(y) - len(uj), "map": rtmap,
           "anchor_rt": (ax, ay)}
    return out, rep
