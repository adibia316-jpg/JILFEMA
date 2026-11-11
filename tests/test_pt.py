"""Checks of proficiency-test scores (ISO 13528) and precision experiments (ISO 5725-2). Run with:
python tests/test_pt.py"""

import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from jilfema import pt as P  # noqa: E402


def test_algorithm_a_is_robust_and_consistent():
    rng = np.random.default_rng(1)
    x = rng.normal(10, 2, 20000)
    xs, ss, _ = P.algorithm_a(x)
    assert abs(xs - 10) < 0.05 and abs(ss - 2) < 0.05  # = mean and SD for normal data
    d = P.example_pt()
    xs, ss, _ = P.algorithm_a(d["Result"])
    w = np.clip(d["Result"], xs - 1.5 * ss, xs + 1.5 * ss)
    assert abs(w.mean() - xs) < 1e-5 and abs(1.134 * w.std(ddof=1) - ss) < 1e-5  # its defining fixed point
    assert ss < d["Result"].std() * 0.75  # the two gross errors barely matter


def test_critical_values_equal_iso_5725_tables():
    assert round(P.mandel_h_crit(8, 0.05), 2) == 1.75 and round(P.mandel_h_crit(8, 0.01), 2) == 2.06
    assert round(P.mandel_k_crit(8, 2, 0.05), 2) == 1.88 and round(P.mandel_k_crit(8, 2, 0.01), 2) == 2.26
    _, c5, c1 = P.cochran(np.ones(12), 3)
    assert round(c5, 3) == 0.392 and round(c1, 3) == 0.475


def test_precision_experiment_recovers_sr_and_sl():
    rng = np.random.default_rng(3)
    rows = [(f"L{lab}", 50 + b + rng.normal(0, 1.0)) for lab, b in enumerate(rng.normal(0, 2.0, 400))
            for _ in range(4)]
    s, tab = P.precision(pd.DataFrame(rows, columns=["lab", "v"]), "lab", "v")
    assert abs(s["s_r (repeatability SD)"] - 1.0) < 0.05 and abs(s["s_L (between-lab SD)"] - 2.0) < 0.2
    assert abs(s["r = 2.8·s_r"] - 2.8 * s["s_r (repeatability SD)"]) < 1e-12 and len(tab) == 400


def test_scores():
    t = P.scores([10.0, 12.5, 7.0], 10.0, 1.0, u_xpt=0.3, U_lab=[1.0, 1.0, 1.0], U_xpt=0.6)
    assert np.allclose(t["z"], [0, 2.5, -3]) and list(t["Evaluation (z)"]) == ["satisfactory", "questionable",
                                                                                "unsatisfactory"]
    assert np.isclose(t["z′"][1], 2.5 / np.sqrt(1 + 0.09))
    assert np.isclose(t["Eₙ"][1], 2.5 / np.sqrt(1 + 0.36))
    assert P.assigned_value_ok(0.29, 1.0) and not P.assigned_value_ok(0.31, 1.0)


if __name__ == "__main__":
    for name, fn in list(globals().items()):
        if name.startswith("test_"):
            fn()
            print("passed:", name)
