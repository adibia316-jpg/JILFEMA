"""Checks of missing-value and below-limit handling. Run with:  python tests/test_missing.py"""

import os
import sys

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from jilfema import missing as M  # noqa: E402


def test_codes_become_empty_but_below_limit_entries_stay():
    raw = pd.DataFrame({"a": ["1,5", "2", "n.a.", "-", "3"], "b": ["<0.5", "n.d.", "0.7", "1.2", "NA"],
                        "c": ["x", "y", "z", "w", "v"]})
    df, rep = M.clean_codes(raw)
    assert rep == {"a": 2, "b": 1}
    assert df["a"].tolist()[:2] == [1.5, 2.0] and df["a"].isna().sum() == 2
    assert df["b"].tolist()[:2] == ["<0.5", "n.d."]  # below the limit: kept, not missing
    assert M.censored_columns(df) == {"b": 2}


def test_complete_data_are_unchanged():
    df = pd.DataFrame({"x": [1.0, 2.0, 3.0], "t": ["a", "b", "c"]})
    out, rep = M.clean_codes(df)
    assert rep == {} and out.equals(df)
    d, msg = M.rows_used(df, ["x"])
    assert msg == "" and len(d) == 3


def test_rows_used_message():
    df = pd.DataFrame({"x": [1, np.nan, 3, 4], "y": [1, 2, np.nan, np.nan]})
    d, msg = M.rows_used(df, ["x", "y"])
    assert len(d) == 1 and "1 of 4 rows used; 3 left out" in msg and "y (2)" in msg


def test_ros_and_km_without_censoring_equal_plain_statistics():
    x = np.random.default_rng(1).lognormal(1, 0.8, 40)
    c = np.zeros(40, bool)
    assert np.isclose(M.ros(x, c)["mean"], x.mean()) and np.isclose(M.kaplan_meier(x, c)["mean"], x.mean())


def test_ros_mean_unbiased_on_simulated_censored_data():
    """Log-normal data (true mean e^1.5), 30 % below one detection limit: the ROS mean is within 3 %."""
    rng = np.random.default_rng(2)
    dl = np.exp(1 + stats.norm.ppf(0.3))
    means = []
    for _ in range(800):
        x = rng.lognormal(1, 1, 30)
        cens = x < dl
        if (~cens).sum() >= 3:
            means.append(M.ros(np.where(cens, dl, x), cens)["mean"])
    assert abs(np.mean(means) / np.exp(1.5) - 1) < 0.03


def test_plotting_positions_with_several_limits():
    rng = np.random.default_rng(3)
    x = rng.lognormal(1, 1, 60)
    dls = np.where(np.arange(60) % 2 == 0, np.exp(0.6), np.exp(1.2))
    cens = x < dls
    pp = M._plotting_positions(np.where(cens, dls, x), cens)
    det = np.where(cens, dls, x)[~cens]
    assert np.all((pp > 0) & (pp < 1)) and np.all(np.diff(pp[~cens][np.argsort(det)]) > 0)


def test_imputation_iterative_pca_beats_median():
    rng = np.random.default_rng(3)
    X = rng.normal(size=(60, 2)) @ rng.normal(size=(2, 6)) + 0.15 * rng.normal(size=(60, 6)) + 5
    holes = rng.random(X.shape) < 0.1
    df = pd.DataFrame(X).mask(holes)
    err = {}
    for m in M.IMPUTE_METHODS:
        f, mask = M.impute(df, m, n_components=2)
        assert mask.sum() == holes.sum() and not f.isna().any().any()
        err[m] = np.sqrt(np.mean((f.to_numpy()[mask] - X[mask]) ** 2))
    assert err["Iterative PCA"] < err["Nearest neighbours (k = 5)"] < err["Median of the column"]
    assert err["Iterative PCA"] < 0.3


def test_conversion_methods():
    s = pd.Series(["<0.5", "1.0", "2.0", "<0.2", "3.0", "4.0"])
    assert M.convert(s, "LOQ/2").tolist() == [0.25, 1.0, 2.0, 0.1, 3.0, 4.0]
    assert M.convert(s, "Empty (missing)").isna().sum() == 2
    r = M.convert(s, "ROS values")
    assert (r[[0, 3]] <= pd.Series([0.5, 0.2], index=[0, 3])).all() and (r > 0).all()


def test_patterns_and_little_mcar_match_r():
    """R's airquality data: md.pattern (mice) gives 111/35/5/2 rows; naniar::mcar_test gives χ² 35.1, df 14,
    p 0.00142, 4 patterns. Data from R datasets (via Rdatasets), tests/data/airquality.csv."""
    from jilfema import mi
    d = pd.read_csv(os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "airquality.csv"))
    d = d.drop(columns="rownames")
    pat = mi.patterns(d)
    assert pat["Rows"].tolist() == [111, 35, 5, 2, 153]
    assert pat.loc["Missing per column", "Ozone"] == 37 and pat.loc["Missing per column", "Solar.R"] == 7
    r = mi.little_mcar(d)
    assert round(r["chi²"], 1) == 35.1 and r["df"] == 14 and round(r["p-value"], 5) == 0.00142 and r["patterns"] == 4


def test_rubins_rules():
    from jilfema import mi
    r = mi.rubin([1.0, 2.0, 3.0], [0.5, 0.5, 0.5])
    t = 0.5 + (4 / 3) * 1.0
    lam = (4 / 3) / t
    assert np.isclose(r["Estimate"], 2) and np.isclose(r["SE"], np.sqrt(t)) and np.isclose(r["df"], 2 / lam ** 2)
    same = mi.rubin([2.0] * 5, [0.25] * 5, dfcom=20)  # identical imputations: no extra uncertainty
    assert np.isclose(same["SE"], 0.5) and same["df"] == 20


def test_multiple_imputation_removes_bias_of_complete_rows():
    """y is more often missing when x is high (missing at random): the mean of the complete rows is biased,
    the pooled mean after multiple imputation is not."""
    from jilfema import mi
    rng = np.random.default_rng(0)
    n = 200
    x = rng.normal(size=n)
    y = 1 + 2 * x + rng.normal(size=n)
    df = pd.DataFrame({"x": x, "z": 0.6 * x + rng.normal(scale=0.8, size=n), "y": y})
    df.loc[(x > 0.3) & (rng.random(n) < 0.7), "y"] = np.nan
    imps, traces = mi.mice(df, m=5, iters=8, seed=3)
    pooled = mi.pool_means(imps, ["y"]).iloc[0]
    assert abs(pooled["Estimate"] - y.mean()) < 0.15 < abs(df["y"].mean() - y.mean())
    assert pooled["CI low"] < y.mean() < pooled["CI high"]
    assert all(not d.isna().any().any() for d in imps) and traces["y"].shape == (8, 5)
    # predictive mean matching: every imputed value is one of the observed values
    obs = set(df["y"].dropna().round(12))
    assert set(imps[0]["y"][df["y"].isna()].round(12)) <= obs
    coef = mi.pool_regression(imps, "y", ["x"])[0].set_index("Term")
    assert abs(coef.loc["x", "Estimate"] - 2) < 0.3
    assert len(mi.complete_long(imps)) == 5 * n


if __name__ == "__main__":
    for name, fn in list(globals().items()):
        if name.startswith("test_"):
            fn()
            print("passed:", name)
