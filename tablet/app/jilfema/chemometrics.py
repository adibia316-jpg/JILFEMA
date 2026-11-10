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
            raise ValueError("Log10 preprocessing requires strictly positive predictors; resolve zeros and below-limit values explicitly.")
        Z = np.log10(X) if self.log else X
        self.mean_ = Z.mean(axis=0) if self.how != "None" else np.zeros(Z.shape[1])
        sd = Z.std(axis=0, ddof=1)
        self.divisor_ = sd if self.how == "Autoscale (unit variance)" else np.sqrt(sd) if self.how == "Pareto" else np.ones(Z.shape[1])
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
    model = Pipeline([("preprocess", Preprocess(how, log)),
                      ("pls", PLSRegression(n_components=n_components, scale=False))])
    cv = cross_val_predict(model, X, y, cv=splits).ravel()
    model.fit(X, y)
    return model, model.predict(X).ravel(), cv
