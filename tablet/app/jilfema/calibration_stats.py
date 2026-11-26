# Copyright (c) 2026 Adibia .U. Nathan. All rights reserved.
"""Shared residual-based calibration diagnostics; these are screening detection estimates."""

import numpy as np


def diagnostics(x, y, predicted, weights, n_params, slope_low, through_origin=False):
    x, y, predicted, w = map(lambda a: np.asarray(a, float), (x, y, predicted, weights))
    if not (x.shape == y.shape == predicted.shape == w.shape) or not all(np.isfinite(a).all() for a in (x, y, predicted, w)) or (w <= 0).any():
        raise ValueError("Diagnostics require matching finite observations and positive weights.")
    residual = y - predicted
    dof = len(x) - n_params
    ss = np.sum(w * residual**2)
    ybar = np.average(y, weights=w)
    total = np.sum(w * (y if through_origin else y - ybar) ** 2)
    syx = np.sqrt(np.sum(residual**2) / dof) if dof > 0 else np.nan
    wlow = w[np.flatnonzero(x == x.min())[0]]
    sd_low = np.sqrt(ss / dof / wlow) if dof > 0 else np.nan
    slope_magnitude = abs(float(slope_low))
    usable_slope = np.isfinite(slope_magnitude) and slope_magnitude > 0
    return {
        "R²": float(1 - ss / total) if total > 0 else np.nan,
        "Sy/x": float(syx),
        "SD at lowest standard": float(sd_low),
        "LOD": float(3.3 * sd_low / slope_magnitude) if usable_slope else np.nan,
        "LOQ": float(10 * sd_low / slope_magnitude) if usable_slope else np.nan,
    }


def inverse_interval(result, concentration, repetitions, model, origin, weight_at_unknown, alpha=0.05):
    """First-order delta inverse-prediction interval, conditional on fixed WLS weights.

    Includes coefficient covariance and new-response variance / replicate count.
    Not a full uncertainty budget, Fieller interval, or uncertainty of estimated weights.
    """
    from scipy.stats import t

    x = float(concentration)
    if not np.isfinite(x) or repetitions < 1 or not np.isfinite(weight_at_unknown) or weight_at_unknown <= 0:
        return np.nan, np.nan, np.nan
    p = result.params
    b = p[0] if origin else p[1]
    slope = b + (2 * p[-1] * x if model == "Quadratic" else 0)
    if slope == 0 or not np.isfinite(slope):
        return np.nan, np.nan, np.nan
    g = [x] if model == "Linear" else [x, x * x]
    if not origin:
        g = [1.0] + g
    g = np.asarray(g)
    variance = (
        float(g @ result.cov_params() @ g) + result.scale / weight_at_unknown / repetitions
    ) / slope**2
    se = np.sqrt(max(0.0, variance))
    half = t.ppf(1 - alpha / 2, result.df_resid) * se
    return float(se), float(x - half), float(x + half)
