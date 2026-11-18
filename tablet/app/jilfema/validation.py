# Copyright (c) 2026 Adibia .U. Nathan. All rights reserved.
"""Interface-independent validation tools; no paid services or optional runtime packages."""

import numpy as np
from scipy import stats
from sklearn.cross_decomposition import PLSRegression
from sklearn.decomposition import PCA
from sklearn.model_selection import GroupKFold, KFold, cross_val_predict
from sklearn.pipeline import Pipeline

from jilfema.chemometrics import Preprocess


def _matrix(values, name):
    values = np.asarray(values, float)
    if values.ndim != 2 or not values.size or not np.isfinite(values).all():
        raise ValueError(f"{name} must be a nonempty finite numeric matrix.")
    return values


def nested_pls(
    X, y, max_components=5, how="Autoscale (unit variance)", log=False, groups=None
):
    """Tune components inside each outer training fold; return untouched outer predictions.

    Whole-group folds are used at both levels when group IDs are supplied.
    This estimates this particular tuning procedure, not a final independently validated model.
    """
    X = _matrix(X, "Predictors")
    y = np.asarray(y, float)
    if y.shape != (len(X),) or not np.isfinite(y).all() or np.ptp(y) == 0 or len(X) < 8:
        raise ValueError(
            "Use at least eight samples with matching finite, nonconstant responses."
        )
    if int(max_components) != max_components or max_components < 1:
        raise ValueError("The maximum component count must be a positive integer.")
    if groups is not None:
        groups = np.asarray(groups)
        if groups.shape != y.shape or len(np.unique(groups)) < 4:
            raise ValueError(
                "Nested grouped validation needs matching IDs and at least four independent groups."
            )
        outer = GroupKFold(min(5, len(np.unique(groups)))).split(X, groups=groups)
    else:
        outer = KFold(min(5, len(X)), shuffle=True, random_state=42).split(X)
    prediction = np.full(len(y), np.nan)
    folds = []
    for fold, (train, test) in enumerate(outer, 1):
        if np.ptp(y[train]) == 0:
            raise ValueError(
                "An outer training response is constant; validation is not estimable."
            )
        if groups is None:
            inner = list(
                KFold(min(5, len(train)), shuffle=True, random_state=142 + fold).split(
                    X[train]
                )
            )
        else:
            ids = groups[train]
            inner = list(
                GroupKFold(min(5, len(np.unique(ids)))).split(X[train], groups=ids)
            )
        limit = min(int(max_components), X.shape[1], min(len(a) - 1 for a, _ in inner))
        if limit < 1 or any(np.ptp(y[train][a]) == 0 for a, _ in inner):
            raise ValueError(
                "An inner training fold is too small or has a constant response."
            )
        losses = []
        for count in range(1, limit + 1):
            model = Pipeline(
                [
                    ("preprocess", Preprocess(how, log)),
                    ("pls", PLSRegression(n_components=count, scale=False)),
                ]
            )
            cv = cross_val_predict(model, X[train], y[train], cv=inner).ravel()
            losses.append(float(np.mean((cv - y[train]) ** 2)))
        count = int(np.argmin(losses)) + 1  # smallest count wins exact ties
        model = Pipeline(
            [
                ("preprocess", Preprocess(how, log)),
                ("pls", PLSRegression(n_components=count, scale=False)),
            ]
        )
        model.fit(X[train], y[train])
        prediction[test] = model.predict(X[test]).ravel()
        folds.append(
            {
                "Outer fold": fold,
                "Training n": len(train),
                "Test n": len(test),
                "Selected components": count,
                "Inner RMSECV": float(np.sqrt(min(losses))),
            }
        )
    if not np.isfinite(prediction).all():
        raise ValueError("Nested validation produced nonfinite predictions.")
    metrics = {
        "n": len(y),
        "Nested RMSECV": float(np.sqrt(np.mean((prediction - y) ** 2))),
        "Nested Q²": float(
            1 - np.sum((prediction - y) ** 2) / np.sum((y - y.mean()) ** 2)
        ),
    }
    return prediction, folds, metrics


def pca_monitor(
    training,
    calibration,
    evaluation,
    components=2,
    how="Autoscale (unit variance)",
    log=False,
    alpha=0.05,
):
    """Training-only PCA and separate split-conformal limits for T² and residual Q.

    Each limit is marginal, not a simultaneous familywise guarantee. Calibration
    and future samples must be exchangeable and independent of model selection.
    Small calibration sets honestly give infinite limits when required.
    """
    train, cal, test = (
        _matrix(a, n)
        for a, n in (
            (training, "Training"),
            (calibration, "Calibration"),
            (evaluation, "Evaluation"),
        )
    )
    if train.shape[1] != cal.shape[1] or train.shape[1] != test.shape[1]:
        raise ValueError(
            "All three matrices must use the same predictor columns in the same order."
        )
    if len(train) < 4 or len(cal) < 2 or not 0 < alpha < 1:
        raise ValueError(
            "Use at least four training and two calibration samples, with 0 < alpha < 1."
        )
    if int(components) != components or not 1 <= components <= min(
        train.shape[1], len(train) - 1
    ):
        raise ValueError("Choose an estimable integer PCA component count.")
    prep = Preprocess(how, log).fit(train)
    ztrain = prep.transform(train)
    if np.linalg.matrix_rank(ztrain - ztrain.mean(axis=0)) < components:
        raise ValueError(
            "Retained PCA components are rank deficient; choose fewer components."
        )
    model = PCA(n_components=int(components)).fit(ztrain)
    eigen = model.explained_variance_
    tolerance = (
        np.finfo(float).eps
        * max(ztrain.shape)
        * max(float(eigen[0]), np.finfo(float).tiny)
    )
    if (eigen <= tolerance).any():
        raise ValueError(
            "Retained PCA components are rank deficient; choose fewer components."
        )

    def distances(values):
        z = prep.transform(values)
        score = model.transform(z)
        # A complete PCA basis has no residual subspace. Roundoff is not Q evidence.
        residual = (
            np.zeros(len(z))
            if int(components) == train.shape[1]
            else np.sum((z - model.inverse_transform(score)) ** 2, axis=1)
        )
        return np.sum(score**2 / eigen, axis=1), residual

    ct, cq = distances(cal)
    t2, residual = distances(test)
    rank = int(np.ceil((len(cal) + 1) * (1 - alpha)))

    def limit(values):
        return float(np.sort(values)[rank - 1]) if rank <= len(values) else np.inf

    limits = {
        "T² limit": limit(ct),
        "Q limit": limit(cq),
        "Calibration n": len(cal),
        "Alpha per distance": alpha,
    }
    rows = [
        {
            "T²": float(t),
            "Q": float(q),
            "T² above limit": bool(t > limits["T² limit"]),
            "Q above limit": bool(q > limits["Q limit"]),
        }
        for t, q in zip(t2, residual)
    ]
    return rows, limits


def left_censored_logrank(values_a, censored_a, values_b, censored_b):
    """Two-sided logrank test after a common reflection of left-censored values.

    Tests distributions, not means; requires independent observations and
    non-informative censoring within groups. No LOQ/2 substitution is used.
    """
    pairs = []
    for values, censored in ((values_a, censored_a), (values_b, censored_b)):
        values, censored = np.asarray(values, float), np.asarray(censored)
        if (
            values.ndim != 1
            or censored.shape != values.shape
            or censored.dtype.kind != "b"
        ):
            raise ValueError(
                "Supply one-dimensional values/limits and matching Boolean censoring flags."
            )
        if (
            len(values) < 3
            or not np.isfinite(values).all()
            or (values < 0).any()
            or censored.all()
        ):
            raise ValueError(
                "Each group needs at least three finite nonnegative observations and one detection."
            )
        pairs.append((values, censored))
    ceiling = max(float(v.max()) for v, _ in pairs)
    samples = [stats.CensoredData.right_censored(ceiling - v, c) for v, c in pairs]
    result = stats.logrank(*samples)
    if not np.isfinite(result.statistic) or not np.isfinite(result.pvalue):
        raise ValueError(
            "No informative event-time variance; the censored comparison is not estimable."
        )
    return {
        "z": float(result.statistic),
        "p-value (two-sided)": float(result.pvalue),
        "Group A n": len(pairs[0][0]),
        "Group B n": len(pairs[1][0]),
        "Group A censored": int(pairs[0][1].sum()),
        "Group B censored": int(pairs[1][1].sum()),
    }
