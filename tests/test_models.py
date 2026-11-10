"""Checks of GLMs and mixed models against R. Run with:  python tests/test_models.py"""

import os
import sys
import warnings

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from jilfema import models as M  # noqa: E402

warnings.filterwarnings("ignore")
DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")


def test_poisson_glm_equals_r_dobson():
    """R ?glm example (Dobson 1990): coefficients 3.0445, -0.4543, -0.2930, 0, 0; deviance 5.129 on 4 df, AIC 56.76."""
    d = pd.DataFrame({"counts": [18, 17, 15, 20, 10, 20, 25, 13, 12], "outcome": [1, 2, 3] * 3,
                      "treatment": [1, 1, 1, 2, 2, 2, 3, 3, 3]})
    r, info = M.glm(d, "counts", ["outcome", "treatment"], "Poisson (counts)", categorical=["outcome", "treatment"])
    assert np.allclose(r.params.values, [3.044522, -0.454255, -0.292987, 0, 0], atol=1e-5)
    assert abs(info["Deviance"] - 5.129141) < 1e-5 and info["df residual"] == 4 and abs(info["AIC"] - 56.76132) < 1e-4


def test_binomial_glm_equals_r_budworm():
    """Venables & Ripley, MASS (budworm): -2.9935, 0.1750, 0.9060, 0.3529; residual deviance 4.994 on 8 df."""
    b = pd.DataFrame({"ldose": list(range(6)) * 2, "numdead": [1, 4, 9, 13, 18, 20, 0, 2, 6, 10, 12, 16],
                      "sex": ["M"] * 6 + ["F"] * 6, "n": [20] * 12})
    r, info = M.glm(b, "numdead", ["sex", "ldose"], "Binomial (proportions, yes/no)", categorical=["sex"],
                    interactions=True, trials="n")
    assert np.allclose(r.params.values, [-2.9935, 0.1750, 0.9060, 0.3529], atol=1e-4)
    assert abs(info["Deviance"] - 4.9937) < 1e-3 and info["df residual"] == 8


def test_mixed_model_equals_r_lme4_dietox():
    """lmer(Weight ~ Time + (1 | Pig), REML): 15.7235, 6.9425; Pig variance 40.39, residual 11.37.
    With (Time | Pig): 15.7387, 6.9390; variances 19.50 (intercept), 0.416 (slope), residual 6.04."""
    d = pd.read_csv(os.path.join(DATA, "dietox.csv"))
    _, info, fe, var = M.mixed(d, "Weight", ["Time"], "Pig")
    assert np.allclose(fe["Estimate"], [15.7235, 6.9425], atol=1e-3)
    assert abs(var["Variance"].iloc[0] - 40.39) < 0.05 and abs(var["Variance"].iloc[-1] - 11.367) < 0.01
    _, _, fe, var = M.mixed(d, "Weight", ["Time"], "Pig", random_slope="Time")
    assert np.allclose(fe["Estimate"], [15.7387, 6.9390], atol=2e-3)
    assert abs(var["Variance"].iloc[0] - 19.50) < 0.1 and abs(var["Variance"].iloc[1] - 0.416) < 0.005


def test_negative_binomial_estimates_dispersion():
    rng = np.random.default_rng(0)
    x = rng.normal(size=3000)
    mu = np.exp(1 + 0.5 * x)
    y = rng.negative_binomial(1 / 0.4, 1 / (1 + 0.4 * mu))
    r, info = M.glm(pd.DataFrame({"y": y, "x": x}), "y", ["x"], "Negative binomial (over-dispersed counts)")
    assert abs(r.params["x"] - 0.5) < 0.05 and abs(info["Dispersion α (NB2; θ = 1/α)"] - 0.4) < 0.05


if __name__ == "__main__":
    for name, fn in list(globals().items()):
        if name.startswith("test_"):
            fn()
            print("passed:", name)
