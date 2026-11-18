# Copyright (c) 2026 Adibia .U. Nathan. All rights reserved.
"""Gaussian mixed-model fixed-term parametric-bootstrap likelihood-ratio test.

Uses ML and simulates under the reduced model. This is a simulation-based
alternative, not Satterthwaite or Kenward–Roger degrees of freedom.
"""

import warnings

import numpy as np
from statsmodels.regression.mixed_linear_model import MixedLM


def _fit(y, x, groups, random):
    for method in ("lbfgs", "bfgs", "powell"):
        try:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                result = MixedLM(y, x, groups=groups, exog_re=random).fit(
                    reml=False, method=method, disp=False
                )
            if result.converged and np.isfinite(result.llf) and result.scale > 0:
                return result
        except (ValueError, np.linalg.LinAlgError):
            continue
    raise ValueError(
        "A mixed-model ML fit did not converge; simplify the model or add independent groups."
    )


def design_info(fitted):
    data = fitted.model.data
    design = getattr(data, "design_info", None)
    if design is None:
        design = getattr(data.orig_exog, "design_info", None)
    if design is None:
        raise ValueError(
            "This fit does not retain a formula design; refit from the Mixed models page."
        )
    return design


def fixed_term_bootstrap(fitted, term, repetitions=199, seed=42):
    """Test one design term, preserving the fitted random intercept/slope structure.

    Every simulated fit must succeed: failed replicates do not disappear from
    the p-value denominator. Monte Carlo SE accompanies the corrected p-value.
    """
    if int(repetitions) != repetitions or not 19 <= repetitions <= 999:
        raise ValueError(
            "Use 19–999 bootstrap repetitions (at least 199 recommended for exploration)."
        )
    design = design_info(fitted)
    if term not in design.term_name_slices or term == "Intercept":
        raise ValueError("Choose a fixed-effect design term other than the intercept.")
    selected = next(t for t in design.terms if t.name() == term)
    selected_factors = set(selected.factors)
    if any(selected_factors < set(t.factors) for t in design.terms):
        raise ValueError(
            "A higher-order interaction contains this term. Test/remove that interaction first."
        )
    model = fitted.model
    y, full = np.asarray(model.endog, float), np.asarray(model.exog, float)
    random = np.asarray(model.exog_re, float)
    groups = np.asarray(model.groups)
    if len(np.unique(groups)) < 4:
        raise ValueError(
            "Use at least four independent groups; a bootstrap does not repair insufficient replication."
        )
    keep = np.ones(full.shape[1], dtype=bool)
    keep[design.term_name_slices[term]] = False
    reduced = full[:, keep]
    if not reduced.shape[1] or np.linalg.matrix_rank(full) < full.shape[1]:
        raise ValueError(
            "The fixed-effect design is rank deficient or the reduced model has no intercept."
        )
    null = _fit(y, reduced, groups, random)
    alternative = _fit(y, full, groups, random)
    observed = 2 * (alternative.llf - null.llf)
    if observed < -1e-5:
        raise ValueError(
            "The full model has a worse optimum; no bootstrap inference is reported."
        )
    observed = max(0.0, float(observed))
    covariance = np.asarray(null.cov_re, float)
    eigenvalues, eigenvectors = np.linalg.eigh(covariance)
    if eigenvalues.min() < -1e-10 * max(1.0, abs(eigenvalues).max()):
        raise ValueError(
            "The fitted random-effect covariance is not positive semidefinite."
        )
    root = eigenvectors @ np.diag(np.sqrt(np.maximum(0, eigenvalues)))
    ids, index = np.unique(groups, return_inverse=True)
    rng = np.random.default_rng(seed)
    statistics = []
    failures = 0
    for _ in range(int(repetitions)):
        effects = rng.standard_normal((len(ids), random.shape[1])) @ root.T
        simulated = reduced @ np.asarray(null.fe_params) + np.sum(
            random * effects[index], axis=1
        )
        simulated += rng.normal(0, np.sqrt(null.scale), len(y))
        try:
            a = _fit(simulated, full, groups, random)
            n = _fit(simulated, reduced, groups, random)
            lr = 2 * (a.llf - n.llf)
            if lr < -1e-5:
                raise ValueError("Non-nested numerical optima.")
            statistics.append(max(0.0, float(lr)))
        except ValueError:
            failures += 1
    p = (
        (1 + np.count_nonzero(np.asarray(statistics) >= observed)) / (repetitions + 1)
        if not failures
        else np.nan
    )
    return {
        "Term": term,
        "ML likelihood ratio": observed,
        "Bootstrap p-value": float(p),
        "Monte Carlo SE": float(np.sqrt(p * (1 - p) / repetitions)),
        "Requested repetitions": int(repetitions),
        "Successful repetitions": len(statistics),
        "Failed repetitions": failures,
        "Seed": int(seed),
    }, statistics
