# Copyright (c) 2026 Adibia .U. Nathan. All rights reserved.
"""Conditional first-order MS uncertainty with explicit input contributions.

No method is declared validated by calculating a budget. Covariances between
calibration coefficients are retained; other components are assumed independent.
"""

import numpy as np
from scipy.stats import t


def calibration_component(fit, response):
    """Uncertainty of one independently measured unknown; fixed WLS weights.

    The residual component already contains injection/response variation; do not
    add the same repeatability or internal-standard noise a second time.
    """
    from jilfema.ms.quant import inverse

    if fit is None or "Coefficient covariance" not in fit:
        raise ValueError(
            "A measured-standard linear/quadratic fit with residual degrees of freedom is required."
        )
    x = float(inverse(fit, float(response)))
    if not np.isfinite(x) or not fit["Min std"] <= x <= fit["Max std"]:
        raise ValueError(
            "Uncertainty requires an invertible result within the measured calibration range."
        )
    slope = fit["b"] + 2 * fit["c"] * x
    if not np.isfinite(slope) or slope == 0:
        raise ValueError("The local calibration slope is zero or nonfinite.")
    weight = fit["Weighting"]
    divisor = x if weight in ("1/x", "1/x²") else float(response)
    if weight != "None" and divisor <= 0:
        raise ValueError(
            "The weighting model requires a positive unknown concentration/response."
        )
    w = 1.0 if weight == "None" else 1 / divisor ** (2 if "²" in weight else 1)
    basis = np.array([1.0, x, x * x])
    covariance = np.asarray(fit["Coefficient covariance"], float)
    variance_fit = float(basis @ covariance @ basis) / slope**2
    variance_response = float(fit["Weighted residual variance"]) / w / slope**2
    if (
        not np.isfinite([variance_fit, variance_response]).all()
        or min(variance_fit, variance_response) < -1e-12
    ):
        raise ValueError("Invalid calibration variance.")
    return (
        x,
        max(0.0, variance_fit),
        max(0.0, variance_response),
        float(fit["Residual df"]),
    )


def result_budget(
    fit,
    response,
    dilution=1.0,
    recovery=1.0,
    dilution_u_rel=0.0,
    recovery_u_rel=0.0,
    standard_u_rel=0.0,
    additional_u_rel=0.0,
    input_df=np.inf,
    coverage=0.95,
):
    """y = inverse(response) * dilution / recovery, relative u inputs as fractions.

    Standard-assignment uncertainty is a common multiplicative scale component.
    Additional u must cover only independent contributions not already counted.
    Blank-corrected results need a joint model and are deliberately unsupported.
    """
    inputs = np.array(
        [
            dilution,
            recovery,
            dilution_u_rel,
            recovery_u_rel,
            standard_u_rel,
            additional_u_rel,
        ],
        float,
    )
    if (
        not np.isfinite(inputs).all()
        or min(dilution, recovery) <= 0
        or (inputs[2:] < 0).any()
    ):
        raise ValueError(
            "Use positive dilution/recovery and finite nonnegative relative standard uncertainties."
        )
    if not 0 < coverage < 1 or np.isnan(input_df) or input_df <= 0:
        raise ValueError(
            "Use 0 < coverage < 1 and positive uncertainty degrees of freedom."
        )
    x, var_fit, var_response, residual_df = calibration_component(fit, response)
    factor = dilution / recovery
    value = x * factor
    contributions = [
        ("Calibration coefficients", var_fit * factor**2, residual_df),
        ("Independent unknown response", var_response * factor**2, residual_df),
    ]
    for label, relative in zip(
        ("Dilution", "Recovery", "Standard assignment", "Other independent inputs"),
        inputs[2:],
    ):
        contributions.append((label, float((value * relative) ** 2), float(input_df)))
    variance = sum(v for _, v, _ in contributions)
    # Both calibration terms use the same residual-variance estimate: combine
    # them before Welch–Satterthwaite, rather than falsely treating them independent.
    calibration_variance = contributions[0][1] + contributions[1][1]
    denominator = calibration_variance**2 / residual_df
    denominator += sum(v**2 / df for _, v, df in contributions[2:])
    df = variance**2 / denominator if denominator > 0 else np.inf
    k = float(t.ppf((1 + coverage) / 2, df))
    u = float(np.sqrt(variance))
    if fit["c"] != 0:
        turning = -fit["b"] / (2 * fit["c"])
        half_raw = k * u / factor
        if x - half_raw <= turning <= x + half_raw:
            raise ValueError(
                "The first-order interval reaches a quadratic turning point; use a nonlinear joint model."
            )
    summary = {
        "Concentration (budget)": value,
        "Standard uncertainty": u,
        "Effective df": df,
        "Coverage": coverage,
        "Coverage factor": k,
        "Expanded uncertainty": k * u,
        "Interval low": value - k * u,
        "Interval high": value + k * u,
    }
    rows = [
        {
            "Component": label,
            "Standard contribution": float(np.sqrt(v)),
            "DoF": df,
            "Share of variance (%)": 100 * v / variance if variance else 0.0,
        }
        for label, v, df in contributions
    ]
    return summary, rows
