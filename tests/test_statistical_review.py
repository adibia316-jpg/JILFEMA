"""Local-only regression references for statistical review; no online/R runtime required."""

import inspect
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.weightstats import CompareMeans, DescrStatsW, ttost_ind, ttost_paired
from jilfema import inference as I, water
from jilfema.modules import calibration as C, qc
from jilfema.ms import quant as Q
from jilfema.calibration_stats import diagnostics, inverse_interval
from jilfema.modules.descriptive import quantile_interval, summarize


def test_shared_weighted_detection_and_inverse_intervals():
    rng = np.random.default_rng(31)
    x = np.repeat([0.5, 1, 2, 5, 10, 20, 50, 100.0], 3)
    y = 2 + 5 * x + rng.normal(size=len(x)) * (0.03 * 5 * x)
    for model in ["Linear", "Quadratic"]:
        for weighting in C.WEIGHTS:
            res, _ = C.fit(x, y, model, weighting, False)
            w = np.ones_like(x) if weighting == "None" else C.WEIGHTS[weighting](x, y)
            slope = res.params[1] + (2 * res.params[2] * x.min() if model == "Quadratic" else 0)
            report = diagnostics(x, y, res.fittedvalues, w, len(res.params), slope)
            target = Q.fit_curve(x, y, model, weighting)
            assert target is not None
            for name in report:
                np.testing.assert_allclose(report[name], target[name], rtol=1e-8)
            result = inverse_interval(
                res,
                10.0,
                3,
                model,
                False,
                1.0
                if weighting == "None"
                else C.WEIGHTS[weighting](10.0, res.predict(C.design(np.array([10.0]), model, False))[0]),
            )
            assert np.isfinite(result).all()
    res, _ = C.fit(x, y, "Linear", "None", False)
    c0 = 10.0
    sxx = np.sum((x - x.mean()) ** 2)
    old_se = (
        np.sqrt(res.ssr / res.df_resid)
        / res.params[1]
        * np.sqrt(1 / 3 + 1 / len(x) + (c0 - x.mean()) ** 2 / sxx)
    )
    np.testing.assert_allclose(inverse_interval(res, c0, 3, "Linear", False, 1.0)[0], old_se)
    # No numerical result is asserted to be the true analytical LOD.


def test_mann_kendall_sorting_and_hamed_rao_reference():
    dates = pd.date_range("2000-01-01", periods=60, freq="MS")
    for seed, expected in [(0, 0.016859001837650656), (4, 0.9542254857425665), (17, 0.41951276627406475)]:
        rng = np.random.default_rng(seed)
        x = np.zeros(60)
        for k in range(1, len(x)):
            x[k] = 0.6 * x[k - 1] + rng.normal()
        result = water.mann_kendall(dates, x, correction="Hamed–Rao")
        # Independent reference: pyMannKendall 1.4.3 hamed_rao_modification_test.
        np.testing.assert_allclose(result["p"], expected, atol=1e-12)
        shuffle = rng.permutation(len(x))
        got = water.mann_kendall(dates[shuffle], x[shuffle], correction="Hamed–Rao")
        np.testing.assert_allclose(got["p"], result["p"])
        season = water.seasonal_kendall(dates, x)
        shuffled = water.seasonal_kendall(dates[shuffle], x[shuffle])
        np.testing.assert_allclose(season["p"], shuffled["p"])
    assert water.mann_kendall(dates, np.ones(60))["p"] == 1


def test_qc_order_baseline_and_invalid_scale():
    df = pd.DataFrame({"Run": [3, 1, 4, 2], "Value": [2.3, 0.0, 2.4, 2.2]})
    ordered = qc.ordered_qc(df, "Value", "Run")
    assert list(ordered.Run) == [1, 2, 3, 4]
    assert "2-2s" in qc.westgard(ordered.Value.to_numpy())[2]
    target, sd = qc.control_limits(np.array([1.0, 2.0, 3.0, 100.0]), 3)
    assert target == 2 and sd == 1
    np.testing.assert_allclose(qc.control_limits(np.array([1.0, 2.0, 3.0, 100.0]), 3, True)[1], 1 / 1.128)
    try:
        qc.control_limits(np.ones(10), 5)
    except ValueError:
        pass
    else:
        raise AssertionError("Zero baseline SD accepted")


def test_effect_ci_bias_and_tost_references():
    a = np.array([1.0, 2.0, 2.0, 4.0, 7.0, 9.0])
    b = np.array([1.0, 3.0, 3.0, 5.0, 6.0, 7.0, 8.0, 12.0])
    result = I.difference(a, b)
    reference = CompareMeans(DescrStatsW(a), DescrStatsW(b)).tconfint_diff(usevar="unequal")
    np.testing.assert_allclose([result["CI low"], result["CI high"]], reference)
    np.testing.assert_allclose(I.tost(a, b, 5)["p (TOST)"], ttost_ind(a, b, -5, 5, usevar="unequal")[0])
    np.testing.assert_allclose(
        I.tost(a, a + 0.2, 1, paired=True)["p (TOST)"], ttost_paired(a, a + 0.2, -1, 1)[0]
    )
    bias = I.reference_bias(a, 4.0, 0.4, 2.0)
    np.testing.assert_allclose(bias["Combined u"], np.hypot(a.std(ddof=1) / np.sqrt(len(a)), 0.2))
    assert I.rank_effect(a, b)["Hodges–Lehmann shift (1 − 2)"] == np.median(a[:, None] - b)
    assert I.rank_effect(a, a, paired=True)["Rank-biserial r (positive: group 1 higher)"] == 0
    np.testing.assert_allclose(
        I.adjust([0.01, 0.04, np.nan, 0.03]), [0.03, 0.06, np.nan, 0.06], equal_nan=True
    )


def test_games_howell_and_dunn_reference():
    groups = {
        "A": np.array([1.0, 2.0, 2.5, 4.0]),
        "B": np.array([2.0, 4.0, 5.0, 7.0, 8.0]),
        "C": np.array([0.0, 0.5, 1.0, 1.5]),
    }
    got = I.games_howell(groups)
    # SciPy 1.17 Games–Howell reference, also usable when testing SciPy 1.15.
    np.testing.assert_allclose(
        got["Adjusted p"], [0.1318301364946729, 0.153787847120059, 0.026233327009410945], atol=1e-12
    )
    np.testing.assert_allclose(
        got["CI low"], [-6.579925497945254, -0.7586599308438129, 0.7400050689033857], atol=1e-12
    )
    result = I.dunn(groups)
    # scikit-posthocs independently generated tie-corrected Holm reference.
    np.testing.assert_allclose(
        result["Adjusted p"], [0.2893674864218079, 0.2893674864218079, 0.011470805766671699], atol=1e-12
    )
    assert len(result) == 3 and (result["Adjusted p"] >= result["Raw p"]).all()


def test_descriptive_geometric_and_order_statistic_intervals():
    result = summarize(pd.Series([1.0, 2.0, 4.0, 8.0]), 0.95)
    np.testing.assert_allclose(result["Geometric mean"], np.sqrt(8))
    np.testing.assert_allclose(result["Geometric SD (factor)"], np.exp(np.std(np.log([1, 2, 4, 8]), ddof=1)))
    assert np.isnan(summarize(pd.Series([0.0, 2.0, 4.0]), 0.95)["Geometric mean"])
    low, high = quantile_interval(np.arange(1, 101), 0.5, 0.95)
    assert low <= 50 <= high
    assert np.isinf(quantile_interval(np.arange(1, 11), 0.95, 0.95)[1])


def test_anderson_statistic_and_report_method_names():
    import warnings
    from jilfema import methods

    x = np.array([1.0, 2.0, 3.0, 4.0, 6.0, 8.0, 9.0, 10.0])
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", FutureWarning)
        reference = stats.anderson(x).statistic
    np.testing.assert_allclose(I.anderson_normal_statistic(x), reference)
    text, refs = methods._module(
        "Hypothesis tests",
        {"ht_test": "One-way ANOVA + pairwise comparisons", "ht_variance": "Welch + Games–Howell"},
        [],
    )
    assert "Games–Howell" in text and "Tukey" not in text
    assert "gameshowell" in refs


def test_all_hypothesis_views_and_weighted_calibration_ui():
    from streamlit.testing.v1 import AppTest
    from jilfema.modules.tests import TESTS

    source = """
import numpy as np,pandas as pd
from jilfema.modules.tests import render
rng=np.random.default_rng(18)
df=pd.DataFrame({'Value':rng.normal(5,1,24)+np.repeat([0,1,2],8),
                 'Other':rng.normal(4,1,24), 'Group':np.repeat(['A','B','C'],8),
                 'Batch':np.tile(['Low','High'],12)})
render(df)
"""
    app = AppTest.from_string(source).run(timeout=90)
    app.number_input(key="ht_reference").set_value(6.0).run(timeout=60)
    app.checkbox(key="ht_ref_unc").check().run(timeout=60)
    app.number_input(key="ht_ref_u").set_value(0.4).run(timeout=60)
    assert not app.exception, app.exception
    assert any("Combined u" in item.value.columns for item in app.dataframe)
    for choice in TESTS:
        app.selectbox(key="ht_test").set_value(choice).run(timeout=90)
        assert not app.exception, (choice, app.exception)
        if choice.startswith("One-way"):
            app.radio(key="ht_variance").set_value("Equal variance + Tukey").run(timeout=90)
            assert not app.exception, app.exception
            app.radio(key="ht_control_posthoc").set_value("Treatments vs control (Dunnett)").run(timeout=90)
            assert not app.exception, app.exception
        if choice.startswith("Two-way"):
            app.selectbox(key="ht_ss").set_value("Type III (sum contrasts)").run(timeout=90)
            assert not app.exception, app.exception
        if choice.startswith("Non-parametric"):
            from jilfema.modules.tests import NONPAR

            for test in NONPAR:
                app.radio(key="ht_np").set_value(test).run(timeout=90)
                assert not app.exception, (test, app.exception)
    app = AppTest.from_string("""
import numpy as np,pandas as pd
from jilfema.modules.calibration import calibration
x=np.repeat([1.,2.,5.,10.,20.],3)
y=1+4*x+np.tile([-.1,0,.1],5)*x
calibration(pd.DataFrame({'Concentration':x,'Response':y}))
""").run(timeout=60)
    weighting = [s for s in app.selectbox if s.label == "Weighting"][0]
    weighting.set_value("1/x²").run(timeout=60)
    assert not app.exception, app.exception
    assert any(item.label == "Weighted R²" for item in app.metric)
    tables = [d.value for d in app.dataframe if "95 % CI low" in d.value.columns]
    assert tables and np.isfinite(tables[-1]["95 % CI low"]).all()


def test_dunnett_matches_scipy_and_keeps_direction():
    groups = {"control": [1.0, 2.0, 3.0, 4.0, 5.0], "treated": [2.0, 3.0, 4.0, 5.0, 7.0]}
    result = I.dunnett(groups, "control")
    ref = stats.dunnett(groups["treated"], control=groups["control"], rng=np.random.default_rng(42))
    np.testing.assert_allclose(result["Adjusted p"], ref.pvalue, atol=1e-12)
    assert result.iloc[0]["Difference (treatment − control)"] > 0


if __name__ == "__main__":
    for name, fn in list(globals().items()):
        if name.startswith("test_") and inspect.isfunction(fn):
            fn()
            print("passed:", name, flush=True)
