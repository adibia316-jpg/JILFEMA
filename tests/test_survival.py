"""Checks of survival analysis and GUTS-RED. Run with:  python tests/test_survival.py"""

import os
import sys
import warnings

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from jilfema import survival as V  # noqa: E402

warnings.filterwarnings("ignore")


def test_kaplan_meier_and_logrank_equal_scipy():
    rng = np.random.default_rng(0)
    t, e = rng.exponential(5, 40).round(1), (rng.random(40) < 0.7).astype(int)
    t2, e2 = rng.exponential(8, 40).round(1), (rng.random(40) < 0.7).astype(int)
    km = V.kaplan_meier(t, e)
    sf = stats.ecdf(stats.CensoredData(uncensored=t[e == 1], right=t[e == 0])).sf
    assert np.allclose(km["Survival"].iloc[1:], sf.evaluate(km["Time"].iloc[1:].to_numpy()))
    ev = pd.DataFrame({"Time": np.r_[t, t2], "Event": np.r_[e, e2], "Group": ["a"] * 40 + ["b"] * 40})
    ref = stats.logrank(stats.CensoredData(uncensored=t[e == 1], right=t[e == 0]),
                        stats.CensoredData(uncensored=t2[e2 == 1], right=t2[e2 == 0]))
    lr = V.logrank(ev)
    assert np.isclose(lr["chi²"], ref.statistic ** 2) and np.isclose(lr["p-value"], ref.pvalue)


def test_counts_become_events():
    d = pd.DataFrame({"Day": [0, 1, 2, 0, 1, 2], "Alive": [10, 8, 5, 10, 10, 9], "C": [1, 1, 1, 0, 0, 0]})
    ev = V.counts_to_events(d, "Day", "Alive", "C")
    a = ev[ev["Group"] == 1]
    assert (a["Event"] == 1).sum() == 5 and (a["Event"] == 0).sum() == 5 and (a.loc[a["Event"] == 1, "Time"] == 1).sum() == 2


def test_guts_recovers_parameters_and_lc50():
    for model in ("SD", "IT"):
        est = []
        for seed in range(6):
            df, truth = V.example(seed=seed, model=model)
            f = V.fit_guts(df, "Day", "Concentration_mg_L", "Alive", model)
            est.append(list(f["params"].values()))
        med = np.median(est, axis=0)
        true = np.array(list(truth.values()))
        assert np.all(np.abs(med[:3] / true[:3] - 1) < 0.25), (model, med, true)
        true_fit = {"params": truth, "predict": (lambda t, c, tr=truth, m=model: V.survival_sd(t, c, **tr) if m == "SD"
                                                 else V.survival_it(t, c, **tr))}
        lc_true = V.lc_x_time(true_fit, [2, 4])
        lc_est = V.lc_x_time(f, [2, 4])
        assert np.all(np.abs(lc_est / lc_true - 1) < 0.35), (model, lc_est, lc_true)
        assert lc_true[1] < lc_true[0]  # toxicity increases with exposure time


if __name__ == "__main__":
    for name, fn in list(globals().items()):
        if name.startswith("test_"):
            fn()
            print("passed:", name)
