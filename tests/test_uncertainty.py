"""Checks of measurement uncertainty (GUM budget, Monte Carlo, Nordtest). Run with:  python tests/test_uncertainty.py"""

import math
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from jilfema import uncertainty as U  # noqa: E402


def _inputs(rows):
    return pd.DataFrame(rows, columns=["Name", "Value", "Uncertainty", "Type", "k", "DoF"])


def test_eurachem_cg4_example_a1():
    """Cadmium calibration standard (Eurachem/CITAC CG4, 3rd ed., Example A1): c = 1000·m·P/V = 1002.7 mg/L,
    u_c = 0.9 mg/L (0.86 before rounding), U = 1.7–1.8 mg/L (k = 2)."""
    inp = _inputs([["m", 100.28, 0.05, "Standard uncertainty u", 2, None],
                   ["P", 0.9999, 0.000058, "Standard uncertainty u", 2, None],
                   ["V", 100.0, 0.07, "Standard uncertainty u", 2, None]])
    r, tab = U.budget("1000*m*P/V", inp)
    rel = math.sqrt((0.05 / 100.28) ** 2 + (0.000058 / 0.9999) ** 2 + (0.07 / 100) ** 2)
    assert abs(r["y"] - 1002.7) < 0.05 and abs(r["u_c"] - r["y"] * rel) < 1e-6 and round(r["u_c"], 1) == 0.9
    assert tab.set_index("Input").loc["V", "Share of variance (%)"] > 60  # the volume dominates
    mc, _ = U.monte_carlo("1000*m*P/V", inp, n=100_000)
    assert abs(mc["u"] - r["u_c"]) / r["u_c"] < 0.02


def test_distributions_and_welch_satterthwaite():
    assert abs(U.standard_u(0.1, "Rectangular ± a (e.g. tolerance, certificate without k)") - 0.1 / math.sqrt(3)) < 1e-12
    assert abs(U.standard_u(0.1, "Triangular ± a (e.g. volumetric glassware)") - 0.1 / math.sqrt(6)) < 1e-12
    assert abs(U.standard_u(0.4, "Expanded uncertainty U (give k)", 2) - 0.2) < 1e-12
    assert abs(U.standard_u(0.3, "Standard deviation of n repeats (mean of n)", 9) - 0.1) < 1e-12
    # y = a + b, both u = 1: one input with 4 DoF, the other infinite → ν_eff = 4·(√2)^4 / 1 = 16
    r, _ = U.budget("a + b", _inputs([["a", 10, 1, "Standard uncertainty u", 2, 4],
                                      ["b", 5, 1, "Standard uncertainty u", 2, None]]))
    assert abs(r["nu_eff"] - 16) < 1e-6 and abs(r["k"] - 2.1199) < 1e-3


def test_nordtest():
    ub, rms = U.u_bias([2.0, -3.5, 1.0], 1.5)
    assert abs(rms - math.sqrt((4 + 12.25 + 1) / 3)) < 1e-12 and abs(ub - math.sqrt(rms ** 2 + 2.25)) < 1e-12
    res = U.nordtest(3.0, 4.0)
    assert abs(res["u_c %"] - 5.0) < 1e-12 and abs(res["U %"] - 10.0) < 1e-12
    assert abs(U.u_cref_from_pt(10.0, 25) - 2.0) < 1e-12
    urw, n = U.u_rw([10, 11, 9, 10, 10])
    assert n == 5 and abs(urw - 100 * np.std([10, 11, 9, 10, 10], ddof=1) / 10) < 1e-12


def test_formulas_are_safe():
    for bad in ["__import__('os')", "m.__class__", "open('x')", "(lambda: 1)()", "[1, 2]", "'text'"]:
        try:
            U.compile_model(bad)
        except (ValueError, SyntaxError):
            continue
        raise AssertionError(f"accepted: {bad}")
    tree, names = U.compile_model("sqrt(a)^2 + log10(b) - exp(c)*pi")
    assert names == ["a", "b", "c"]
    assert abs(U.evaluate(tree, {"a": 4.0, "b": 100.0, "c": 0.0}) - (4 + 2 - math.pi)) < 1e-12


if __name__ == "__main__":
    for name, fn in list(globals().items()):
        if name.startswith("test_"):
            fn()
            print("passed:", name)
