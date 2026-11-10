"""Checks of the algal/cyanobacterial growth calculations (OECD 201). Run with:  python tests/test_growth.py"""

import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from jilfema import growth as g  # noqa: E402


def test_calibration_inverts_exactly():
    cells = np.array([5e4, 1e5, 2e5, 4e5, 8e5, 1.6e6])
    for model, f in (("Linear", lambda x: 12 + 4e-4 * x), ("Linear through origin", lambda x: 4e-4 * x),
                     ("Quadratic", lambda x: 0.002 + 1.1e-8 * x - 2e-16 * x ** 2),
                     ("Log-log (power)", lambda x: 3e-5 * x ** 0.95)):
        cal = g.BiomassCalibration(cells, f(cells), model)
        np.testing.assert_allclose(cal.to_cells(f(cells)), cells, rtol=1e-6)


def test_mandel_detects_curvature():
    cells = np.repeat([0.5, 1, 2, 4, 8, 16, 32, 64], 2) * 1e5
    rng = np.random.default_rng(0)
    curved = 1.1e-8 * cells * (1 - cells / 2.5e7) + rng.normal(0, 0.001, cells.size)
    straight = 1.1e-8 * cells + rng.normal(0, 0.001, cells.size)
    assert g.mandel_test(cells, curved)[1] < 0.05
    assert g.mandel_test(cells, straight)[1] > 0.05


def test_growth_rate_and_validity():
    """Exact exponential growth: mu recovered, 16-fold criterion at mu = ln(16)/3 per day."""
    rows = []
    for c, mu in ((0, 1.0), (1, 0.5)):
        for rep in (1, 2, 3):
            for t in (0, 1, 2, 3):
                rows.append({"c": c, "r": rep, "t": t, "x": 1e4 * np.exp(mu * t)})
    table, sections = g.growth_table(pd.DataFrame(rows), "c", "r", "t", "x")
    np.testing.assert_allclose(table.groupby("Concentration")["Growth rate µ"].mean(), [1.0, 0.5], rtol=1e-12)
    inh = g.inhibition(table)
    np.testing.assert_allclose(inh["Inhibition of growth rate Ir (%)"], [0, 50], atol=1e-9)
    crit = {name: met for name, _, _, met in g.validity(table)}
    assert all(crit.values())  # exp(3) = 20-fold > 16, CVs 0


if __name__ == "__main__":
    for name, fn in list(globals().items()):
        if name.startswith("test_"):
            fn()
            print("passed:", name)
