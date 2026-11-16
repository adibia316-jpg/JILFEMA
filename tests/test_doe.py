"""Independent reference checks for designs, response surfaces and DOE inference."""

import inspect
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import numpy as np
import pandas as pd
from scipy.stats import f
from jilfema.modules.doe import full_factorial, fractional, plackett_burman, ccd, box_behnken
from jilfema import doe_model as D


def test_design_balance_orthogonality_and_aliases():
    for k in range(2, 7):
        X = full_factorial(k)
        assert len(np.unique(X, axis=0)) == 2**k
        np.testing.assert_array_equal(X.sum(axis=0), 0)
        np.testing.assert_array_equal(X.T @ X, len(X) * np.eye(k))
    for k in [3, 7, 8, 11, 12, 15, 16, 19, 20, 23]:
        X = plackett_burman(k)
        np.testing.assert_array_equal(X.sum(axis=0), 0)
        np.testing.assert_array_equal(X.T @ X, len(X) * np.eye(k))
        assert np.linalg.matrix_rank(np.column_stack([np.ones(len(X)), X])) == k + 1
    X = fractional(4, 1)
    np.testing.assert_array_equal(X[:, 3], X[:, 0] * X[:, 1] * X[:, 2])
    np.testing.assert_array_equal(X.T @ X, len(X) * np.eye(4))
    X, alpha = ccd(3, "Rotatable")
    assert len(X) == 14 and np.isclose(alpha, 8**0.25)
    assert box_behnken(3).shape == (12, 3)


def test_model_coefficients_predictions_and_anova_reference():
    X = np.repeat(full_factorial(3), 3, axis=0).astype(float)
    noise = np.tile([-0.2, 0.05, 0.15], 8)
    response = 10 + 2 * X[:, 0] - 3 * X[:, 1] + 0.7 * X[:, 2] + 1.5 * X[:, 0] * X[:, 1] + noise
    data = pd.DataFrame(X, columns=["C", "I", "temperature"])
    data["response"] = response
    coding = D.Coding(data, ["C", "I", "temperature"])
    encoded = coding.encode(data)
    encoded["Y"] = response
    terms = coding.terms(D.ORDERS[1])
    model = D.fit(encoded, "Y", terms)
    Z = np.column_stack([np.ones(len(X)), X, X[:, 0] * X[:, 1], X[:, 0] * X[:, 2], X[:, 1] * X[:, 2]])
    beta = np.linalg.lstsq(Z, response, rcond=None)[0]
    np.testing.assert_allclose(model.params, beta, atol=1e-12)
    np.testing.assert_allclose(model.fittedvalues, Z @ beta, atol=1e-12)
    sse = np.sum((response - Z @ beta) ** 2)
    mse = sse / (len(X) - Z.shape[1])
    an = D.anova(model)
    np.testing.assert_allclose(an.loc["F0:F1", "F"], len(X) * beta[4] ** 2 / mse, rtol=1e-10)
    np.testing.assert_allclose(
        an.loc["F0:F1", "PR(>F)"], f.sf(len(X) * beta[4] ** 2 / mse, 1, len(X) - Z.shape[1]), rtol=1e-10
    )
    assert "C × I" == coding.pretty("F0:F1")
    assert not any("**2" in term for term in coding.terms(D.ORDERS[2]))


def test_quadratic_surface_and_coding():
    X = np.array([(a, b) for a in [-1.0, 0.0, 1.0] for b in [-1.0, 0.0, 1.0] for _ in range(3)])
    noise = np.tile([-0.1, 0.02, 0.08], 9)
    y = 5 + 2 * X[:, 0] - X[:, 1] + 0.4 * X[:, 0] * X[:, 1] + 0.8 * X[:, 0] ** 2 + 0.3 * X[:, 1] ** 2 + noise
    raw = pd.DataFrame({"flow": 5 + 2 * X[:, 0], "temp": 30 + 10 * X[:, 1]})
    coding = D.Coding(raw, raw.columns)
    encoded = coding.encode(raw)
    encoded["Y"] = y
    model = D.fit(encoded, "Y", coding.terms(D.ORDERS[2]))
    np.testing.assert_allclose(model.params, [5, 2, -1, 0.4, 0.8, 0.3], atol=1e-12)
    np.testing.assert_allclose(coding.to_actual("flow", encoded.F0), raw.flow)
    assert np.linalg.matrix_rank(model.model.exog) == 6
    # PRESS independently refits every leave-one-out dataset.
    predictions = [
        D.fit(encoded.drop(i), "Y", coding.terms(D.ORDERS[2])).predict(encoded.iloc[[i]]).iloc[0]
        for i in encoded.index
    ]
    expected = 1 - np.sum((y - predictions) ** 2) / np.sum((y - y.mean()) ** 2)
    np.testing.assert_allclose(D.predicted_r2(model), expected, rtol=1e-10)


if __name__ == "__main__":
    for name, function in list(globals().items()):
        if name.startswith("test_") and inspect.isfunction(function):
            function()
            print("passed:", name)
