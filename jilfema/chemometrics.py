"""PLS validation with training-only preprocessing and optional group-held-out folds."""

import numpy as np
from sklearn.base import BaseEstimator, TransformerMixin
from sklearn.cross_decomposition import PLSRegression
from sklearn.model_selection import KFold, GroupKFold, cross_val_predict
from sklearn.pipeline import Pipeline


class Preprocess(BaseEstimator, TransformerMixin):
    def __init__(self, how="Autoscale (unit variance)", log=False):
        self.how = how
        self.log = log

    def fit(self, X, y=None):
        X = np.asarray(X, float)
        if not np.isfinite(X).all():
            raise ValueError("PLS requires finite, complete predictor values.")
        if self.log and (X <= 0).any():
            raise ValueError(
                "Log10 preprocessing requires strictly positive predictors; resolve zeros and below-limit values explicitly."
            )
        Z = np.log10(X) if self.log else X
        self.mean_ = Z.mean(axis=0) if self.how != "None" else np.zeros(Z.shape[1])
        sd = Z.std(axis=0, ddof=1)
        self.divisor_ = (
            sd
            if self.how == "Autoscale (unit variance)"
            else np.sqrt(sd)
            if self.how == "Pareto"
            else np.ones(Z.shape[1])
        )
        self.divisor_ = np.where(self.divisor_ > 0, self.divisor_, 1.0)
        return self

    def transform(self, X):
        X = np.asarray(X, float)
        if self.log and (X <= 0).any():
            raise ValueError("Log10 preprocessing requires strictly positive predictors.")
        return ((np.log10(X) if self.log else X) - self.mean_) / self.divisor_


def validation_splits(X, groups=None):
    if len(X) < 4:
        raise ValueError("PLS cross-validation needs at least four complete samples.")
    if groups is None:
        return list(KFold(n_splits=min(10, len(X)), shuffle=True, random_state=42).split(X))
    if len(np.unique(groups)) < 2:
        raise ValueError("Grouped validation requires at least two distinct groups.")
    splits = list(GroupKFold(n_splits=min(10, len(np.unique(groups)))).split(X, groups=groups))
    if min(len(train) for train, _ in splits) < 2:
        raise ValueError("Each training fold needs at least two samples; add more independent groups.")
    return splits


def fit_pls(X, y, n_components=2, how="Autoscale (unit variance)", log=False, groups=None):
    X, y = np.asarray(X, float), np.asarray(y, float)
    if not np.isfinite(X).all() or not np.isfinite(y).all():
        raise ValueError("PLS requires finite, complete predictors and measured responses.")
    if np.ptp(y) == 0:
        raise ValueError("The response is constant; predictive performance cannot be estimated.")
    splits = validation_splits(X, groups)
    limit = min(X.shape[1], min(len(train) - 1 for train, _ in splits))
    if not 1 <= n_components <= limit:
        raise ValueError(f"Choose between 1 and {limit} latent variables for these validation folds.")
    model = Pipeline(
        [("preprocess", Preprocess(how, log)), ("pls", PLSRegression(n_components=n_components, scale=False))]
    )
    cv = cross_val_predict(model, X, y, cv=splits).ravel()
    model.fit(X, y)
    return model, model.predict(X).ravel(), cv


def component_validation(
    X, y, max_components=5, how="Autoscale (unit variance)", log=False, groups=None, repeats=3
):
    """Fixed component counts; no best-model performance claim from tuning folds."""
    from sklearn.base import clone

    X, y = np.asarray(X, float), np.asarray(y, float)
    if X.ndim != 2 or y.ndim != 1 or len(X) != len(y):
        raise ValueError("Use a predictor matrix and matching one-dimensional response.")
    if not 1 <= repeats <= 10:
        raise ValueError("Use 1–10 validation repetitions.")
    if groups is not None and repeats != 1:
        raise ValueError(
            "Grouped component curves use the fixed whole-group partition; repeated group splitting is not implied."
        )
    base = validation_splits(X, groups)
    limit = min(X.shape[1], min(len(train) - 1 for train, _ in base))
    max_components = min(int(max_components), limit)
    if max_components < 1:
        raise ValueError("Insufficient training observations for a component curve.")
    if not np.isfinite(y).all() or np.ptp(y) == 0:
        raise ValueError("Use finite, nonconstant measured responses.")
    rows = []
    for repeat in range(repeats):
        splits = (
            base
            if groups is not None
            else list(KFold(n_splits=min(10, len(X)), shuffle=True, random_state=42 + repeat).split(X))
        )
        for count in range(1, max_components + 1):
            model = Pipeline(
                [
                    ("preprocess", Preprocess(how, log)),
                    ("pls", PLSRegression(n_components=count, scale=False)),
                ]
            )
            prediction = cross_val_predict(clone(model), X, y, cv=splits).ravel()
            rows.append(
                {
                    "Components": count,
                    "Repeat": repeat + 1,
                    "Q²": float(1 - np.sum((y - prediction) ** 2) / np.sum((y - y.mean()) ** 2)),
                    "RMSECV": float(np.sqrt(np.mean((y - prediction) ** 2))),
                }
            )
    return rows


def external_pls(
    X,
    y,
    test_X,
    test_y,
    n_components=2,
    how="Autoscale (unit variance)",
    log=False,
    groups=None,
    test_groups=None,
):
    """Fit once on training data only; evaluate an explicitly designated holdout."""
    X, y, test_X, test_y = map(lambda a: np.asarray(a, float), (X, y, test_X, test_y))
    if (
        X.ndim != 2
        or y.ndim != 1
        or test_y.ndim != 1
        or test_X.ndim != 2
        or X.shape[1] != test_X.shape[1]
        or len(y) != len(X)
        or len(test_y) != len(test_X)
    ):
        raise ValueError("Training/test predictors and responses must have matching rows and columns.")
    if len(X) < 3 or len(test_X) < 2 or not all(np.isfinite(a).all() for a in (X, y, test_X, test_y)):
        raise ValueError("Use at least three complete training and two complete holdout samples.")
    if (groups is None) != (test_groups is None):
        raise ValueError("Supply group IDs for both training and holdout sets.")
    if groups is not None and (len(groups) != len(X) or len(test_groups) != len(test_X)):
        raise ValueError("Group IDs must match predictor rows.")
    if groups is not None and test_groups is not None and set(groups) & set(test_groups):
        raise ValueError("A related-sample group appears in both training and holdout sets.")
    if np.ptp(y) == 0 or not 1 <= n_components <= min(X.shape[1], len(X) - 1):
        raise ValueError("Use a nonconstant training response and an estimable component count.")
    model = Pipeline(
        [("preprocess", Preprocess(how, log)), ("pls", PLSRegression(n_components=n_components, scale=False))]
    )
    model.fit(X, y)
    prediction = model.predict(test_X).ravel()
    denominator = np.sum((test_y - test_y.mean()) ** 2)
    metrics = {
        "Training n": len(X),
        "Holdout n": len(test_X),
        "RMSEP": float(np.sqrt(np.mean((test_y - prediction) ** 2))),
        "MAE": float(np.mean(np.abs(test_y - prediction))),
        "Holdout R²": float(1 - np.sum((test_y - prediction) ** 2) / denominator)
        if denominator > 0
        else np.nan,
    }
    return model, prediction, metrics
