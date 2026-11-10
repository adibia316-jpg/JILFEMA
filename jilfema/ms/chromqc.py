"""Chromatographic peak quality: widths, tailing, plate number, resolution and peak purity.

Definitions (USP <621>, Ph. Eur. 2.2.46):
- FWHM: width at half height (W½); W0.05 and W0.10: widths at 5 % and 10 % of the height.
- USP tailing factor T = W0.05 / (2 f), f = front half-width at 5 % (1 = symmetric, > 1 tailing, < 1 fronting).
- Asymmetry factor As = b / a at 10 % of the height (b back half-width, a front half-width).
- Plate number N = 5.54 (tR / W½)² (retention time from the injection; the hold-up time is not subtracted).
- Resolution Rs = 1.18 (t₂ − t₁) / (W½,₁ + W½,₂) to the nearest neighbouring peak in the window.
- Purity (co-elution check): Pearson r between the quantifier and qualifier traces across the peak, and the spread
  of the measured m/z across the peak (an interfering ion of a slightly different mass shifts the m/z on one side).
Widths are found by linear interpolation between the points where the baseline-corrected, lightly smoothed trace
crosses the fraction of the height; when the trace does not fall that low (a neighbour) the width is not given.
"""

import numpy as np

NAN = float("nan")
COLUMNS = ["FWHM (min)", "Width 5% (min)", "Tailing (USP)", "Asymmetry (10%)", "Plates", "Resolution"]


def _cross(t, y, apex, level, step):
    """Time where y falls below level walking from apex in direction step (interpolated), or nan."""
    i = apex
    while 0 <= i + step < len(y):
        j = i + step
        if y[j] <= level:
            if y[i] == y[j]:
                return float(t[j])
            return float(t[j] + (level - y[j]) * (t[i] - t[j]) / (y[i] - y[j]))
        if y[j] > y[apex]:  # rises above the apex: another, larger peak
            return NAN
        i = j
    return NAN


def widths(t, y, apex, frac):
    """(front time, back time) where y crosses frac × y[apex] around apex."""
    lvl = frac * y[apex]
    return _cross(t, y, apex, lvl, -1), _cross(t, y, apex, lvl, 1)


def shape(t, net, apex):
    """Shape metrics of one peak: t times (min), net baseline-corrected intensities, apex index."""
    t, net = np.asarray(t, float), np.asarray(net, float)
    out = dict.fromkeys(COLUMNS, NAN)
    if len(t) < 3 or not 0 <= apex < len(t) or net[apex] <= 0:
        return out
    tr = float(t[apex])
    l50, r50 = widths(t, net, apex, 0.5)
    l05, r05 = widths(t, net, apex, 0.05)
    l10, r10 = widths(t, net, apex, 0.10)
    if np.isfinite(l50) and np.isfinite(r50) and r50 > l50:
        w = r50 - l50
        out["FWHM (min)"] = w
        out["Plates"] = 5.54 * (tr / w) ** 2 if tr > 0 else NAN
    if np.isfinite(l05) and np.isfinite(r05):
        out["Width 5% (min)"] = r05 - l05
        f = tr - l05
        out["Tailing (USP)"] = (r05 - l05) / (2 * f) if f > 0 else NAN
    if np.isfinite(l10) and np.isfinite(r10) and tr - l10 > 0:
        out["Asymmetry (10%)"] = (r10 - tr) / (tr - l10)
    return out


def half_width(t, y, i):
    """Width at half height of the peak at index i of a trace, allowing the trace to stop at a valley (then the
    half-width on that side is taken as twice the distance from the other side)."""
    lo, hi = widths(t, y, i, 0.5)
    if np.isfinite(lo) and np.isfinite(hi):
        return hi - lo
    if np.isfinite(lo):
        return 2 * (t[i] - lo)
    if np.isfinite(hi):
        return 2 * (hi - t[i])
    return NAN


def resolution(t, y, apex, others):
    """Rs between the peak at apex and the nearest of the other maxima (indices) in a smoothed trace."""
    others = [o for o in others if o != apex]
    if not others:
        return NAN
    o = min(others, key=lambda k: abs(t[k] - t[apex]))
    base = float(np.min(y[min(o, apex):max(o, apex) + 1])) if abs(o - apex) > 1 else 0.0
    yy = np.clip(np.asarray(y, float) - min(base, float(np.min(y))), 0, None)
    w1, w2 = half_width(t, yy, apex), half_width(t, yy, o)
    if not (np.isfinite(w1) and np.isfinite(w2)) or w1 + w2 <= 0:
        return NAN
    return float(1.18 * abs(t[o] - t[apex]) / (w1 + w2))


def purity_r(t1, y1, t2, y2, start, end):
    """Pearson r between two traces (quantifier, qualifier) inside [start, end]; nan with fewer than 5 points."""
    t1, y1, t2, y2 = (np.asarray(a, float) for a in (t1, y1, t2, y2))
    m = (t1 >= start) & (t1 <= end)
    if m.sum() < 5 or len(t2) < 2:
        return NAN
    q = np.interp(t1[m], t2, y2)
    a = y1[m]
    if np.std(a) == 0 or np.std(q) == 0:
        return NAN
    return float(np.corrcoef(a, q)[0, 1])


def system_suitability(peaks, limits=None):
    """Pass / fail of the usual system-suitability limits per peak row (dict-like): tailing ≤ 2, plates ≥ 2000,
    resolution ≥ 1.5, purity r ≥ 0.9 (limits can be changed). Returns a list of failed checks."""
    lim = {"Tailing (USP)": 2.0, "Plates": 2000.0, "Resolution": 1.5, "Purity (qualifier r)": 0.9}
    lim.update(limits or {})
    bad = []
    v = peaks.get("Tailing (USP)", NAN)
    if np.isfinite(v) and v > lim["Tailing (USP)"]:
        bad.append(f"tailing {v:.2f}")
    v = peaks.get("Plates", NAN)
    if np.isfinite(v) and v < lim["Plates"]:
        bad.append(f"plates {v:.0f}")
    v = peaks.get("Resolution", NAN)
    if np.isfinite(v) and v < lim["Resolution"]:
        bad.append(f"Rs {v:.2f}")
    v = peaks.get("Purity (qualifier r)", NAN)
    if np.isfinite(v) and v < lim["Purity (qualifier r)"]:
        bad.append(f"purity r {v:.2f}")
    return bad


def peak_table(rt, y, smooth=5, min_rel=0.02, min_sn=3.0):
    """All peaks of a single trace (e.g. a TIC, BPC or EIC) with RT, height, area and the shape metrics."""
    from jilfema.ms import quant as Q
    rt, y = np.asarray(rt, float), np.asarray(y, float)
    if len(rt) < 5:
        return []
    ys = Q._smooth(y, smooth)
    noise = 1.4826 * np.median(np.abs(np.diff(y))) / np.sqrt(2) or 1.0
    floor = np.percentile(ys, 5)
    top = ys.max()
    maxima = [i for i in range(1, len(ys) - 1) if ys[i] >= ys[i - 1] and ys[i] > ys[i + 1]
              and ys[i] - floor >= max(min_rel * (top - floor), min_sn * noise)]
    rows = []
    for i in maxima:
        i0, i1 = Q._bounds(ys - floor, i, ys[i] - floor)
        seg_t = rt[i0:i1 + 1]
        seg = ys[i0:i1 + 1]
        base = np.interp(seg_t, [seg_t[0], seg_t[-1]], [seg[0], seg[-1]])
        net = np.clip(seg - base, 0, None)
        raw = np.clip(y[i0:i1 + 1] - base, 0, None)
        area = float(np.sum((raw[1:] + raw[:-1]) / 2 * np.diff(seg_t)) * 60) if len(seg_t) > 1 else 0.0
        s = shape(seg_t, net, i - i0)
        s["Resolution"] = resolution(rt, ys, i, maxima)
        rows.append({"RT": float(rt[i]), "Height": float(net[i - i0]), "Area": area, "S/N": float(net[i - i0] / noise),
                     "Start": float(rt[i0]), "End": float(rt[i1]), **s})
    return rows
