"""Numerical checks for independent validation, censoring and conditional MS budgets."""

import inspect
import sys
from pathlib import Path
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy import stats
from sklearn.cross_decomposition import PLSRegression
from sklearn.decomposition import PCA
from sklearn.model_selection import KFold, cross_val_predict
from sklearn.pipeline import Pipeline

from jilfema import validation as V
from jilfema.chemometrics import Preprocess
from jilfema.ms import quant as Q
from jilfema.ms.uncertainty import result_budget


def test_nested_pls_matches_separate_reference_and_group_isolation():
    rng = np.random.default_rng(2026)
    x = rng.normal(size=(30, 4))
    y = x @ np.array([2.0, -1.0, 0.4, 0.0]) + rng.normal(0, 0.4, 30)
    prediction, folds, metrics = V.nested_pls(x, y, 3)
    reference = np.zeros(len(y))
    for fold, (train, test) in enumerate(
        KFold(5, shuffle=True, random_state=42).split(x), 1
    ):
        splits = list(KFold(5, shuffle=True, random_state=142 + fold).split(x[train]))
        errors = []
        for n in (1, 2, 3):
            p = Pipeline(
                [
                    ("prep", Preprocess()),
                    ("pls", PLSRegression(n_components=n, scale=False)),
                ]
            )
            cv = cross_val_predict(p, x[train], y[train], cv=splits).ravel()
            errors.append(np.mean((cv - y[train]) ** 2))
        count = np.argmin(errors) + 1
        p = Pipeline(
            [
                ("prep", Preprocess()),
                ("pls", PLSRegression(n_components=count, scale=False)),
            ]
        )
        p.fit(x[train], y[train])
        reference[test] = p.predict(x[test]).ravel()
        assert folds[fold - 1]["Selected components"] == count
    np.testing.assert_allclose(prediction, reference)
    assert np.isclose(metrics["Nested RMSECV"], np.sqrt(np.mean((reference - y) ** 2)))
    groups = np.repeat(np.arange(10), 3)
    original = V.GroupKFold.split
    seen = []

    def checked(self, X, y=None, groups=None):
        for a, b in original(self, X, y, groups):
            assert not set(groups[a]) & set(groups[b])
            seen.append((len(a), len(b)))
            yield a, b

    with patch.object(V.GroupKFold, "split", checked):
        grouped, _, _ = V.nested_pls(x, y, 3, groups=groups)
    assert len(seen) > 5 and np.isfinite(grouped).all()


def test_pca_distances_and_finite_sample_limits():
    rng = np.random.default_rng(7)
    train, cal, test = (rng.normal(size=(n, 4)) for n in (30, 25, 3))
    test[-1] *= 100
    rows, limits = V.pca_monitor(train, cal, test, 2)
    prep = Preprocess().fit(train)
    pca = PCA(2).fit(prep.transform(train))
    transformed = prep.transform(test)
    scores = pca.transform(transformed)
    np.testing.assert_allclose(
        [r["T²"] for r in rows], np.sum(scores**2 / pca.explained_variance_, axis=1)
    )
    np.testing.assert_allclose(
        [r["Q"] for r in rows],
        np.sum((transformed - pca.inverse_transform(scores)) ** 2, axis=1),
    )
    cs = pca.transform(prep.transform(cal))
    expected = np.sort(np.sum(cs**2 / pca.explained_variance_, axis=1))[24]
    assert np.isclose(limits["T² limit"], expected)
    assert rows[-1]["T² above limit"] and rows[-1]["Q above limit"]
    _, tiny = V.pca_monitor(train, cal[:2], test, 2)
    assert np.isinf(tiny["T² limit"]) and np.isinf(tiny["Q limit"])
    complete, complete_limits = V.pca_monitor(train, cal, test, 4)
    assert complete_limits["Q limit"] == 0
    assert all(row["Q"] == 0 and not row["Q above limit"] for row in complete)
    changed, _ = V.pca_monitor(train, cal + 500, test, 2)
    np.testing.assert_allclose([r["T²"] for r in changed], [r["T²"] for r in rows])


def test_reverse_logrank_against_event_table_and_uncensored_reference():
    a, b = np.array([1.0, 2.0, 2.0, 4.0, 7.0]), np.array([2.0, 3.0, 5.0, 6.0, 8.0])
    ca, cb = (
        np.array([True, False, True, False, False]),
        np.array([True, False, False, False, False]),
    )
    ta, tb = 8 - a, 8 - b
    observed_minus_expected, variance = 0.0, 0.0
    for event in np.unique(np.r_[ta[~ca], tb[~cb]]):
        na, nb = np.count_nonzero(ta >= event), np.count_nonzero(tb >= event)
        da, db = (
            np.count_nonzero((ta == event) & ~ca),
            np.count_nonzero((tb == event) & ~cb),
        )
        n, d = na + nb, da + db
        observed_minus_expected += da - d * na / n
        if n > 1:
            variance += na * nb * d * (n - d) / (n * n * (n - 1))
    result = V.left_censored_logrank(a, ca, b, cb)
    assert np.isclose(result["z"], observed_minus_expected / np.sqrt(variance))
    assert np.isclose(
        result["p-value (two-sided)"], 2 * stats.norm.sf(abs(result["z"]))
    )
    swapped = V.left_censored_logrank(b, cb, a, ca)
    assert np.isclose(result["z"], -swapped["z"])


def test_ms_covariance_and_budget_against_wls_reference():
    x = np.repeat([1.0, 2.0, 5.0, 10.0, 20.0], 2)
    y = 2 + 4 * x + np.array([0.1, -0.1, 0.3, -0.1, 0.5, -0.3, 1.0, -0.7, 1.3, -0.8])
    for weight in ("None", "1/x", "1/x²", "1/y", "1/y²"):
        fit = Q.fit_curve(x, y, weight=weight)
        w = Q._weights(x, y, weight)
        reference = sm.WLS(y, sm.add_constant(x), weights=w).fit()
        np.testing.assert_allclose(
            np.asarray(fit["Coefficient covariance"])[:2, :2],
            reference.cov_params(),
            rtol=1e-10,
        )
        response = 26.0
        c = (response - reference.params[0]) / reference.params[1]
        v = np.array([1.0, c])
        unknown_weight = (
            1.0
            if weight == "None"
            else 1 / (c if "x" in weight else response) ** (2 if "²" in weight else 1)
        )
        expected = (
            v @ reference.cov_params() @ v + reference.scale / unknown_weight
        ) / reference.params[1] ** 2
        out, components = result_budget(
            fit,
            response,
            dilution=5,
            recovery=0.8,
            dilution_u_rel=0.01,
            recovery_u_rel=0.02,
            standard_u_rel=0.03,
        )
        value = c * 5 / 0.8
        variance_cal = expected * (5 / 0.8) ** 2
        variance = variance_cal + value**2 * (0.01**2 + 0.02**2 + 0.03**2)
        assert np.isclose(out["Standard uncertainty"] ** 2, variance)
        expected_df = variance**2 / (variance_cal**2 / reference.df_resid)
        assert np.isclose(out["Effective df"], expected_df)
        assert np.isclose(
            out["Expanded uncertainty"],
            stats.t.ppf(0.975, expected_df) * np.sqrt(variance),
        )
        assert np.isclose(sum(r["Share of variance (%)"] for r in components), 100.0)
    for model in ("Linear", "Quadratic"):
        fit = Q.fit_curve(x, y, model=model, origin="Force through zero")
        assert np.asarray(fit["Coefficient covariance"])[0].sum() == 0
    artificial = Q.fit_curve(x, y, origin="Include origin as a point")
    assert "Coefficient covariance" not in artificial


def test_validation_rejects_invalid_designs():
    cases = [
        lambda: V.nested_pls(
            np.ones((8, 2)), np.arange(8.0), groups=np.repeat([1, 2], 4)
        ),
        lambda: V.pca_monitor(np.ones((10, 3)), np.ones((20, 3)), np.ones((2, 3))),
        lambda: V.left_censored_logrank([1, 2, 3], [True] * 3, [2, 3, 4], [False] * 3),
        lambda: result_budget(Q.fit_curve([1, 2, 3], [2, 4, 6]), 100.0),
    ]
    for run in cases:
        try:
            run()
        except ValueError:
            pass
        else:
            raise AssertionError("Invalid design accepted")


def test_bootstrap_real_model_and_failure_reporting():
    from jilfema import mixed_inference as MI
    from jilfema.models import mixed

    rng = np.random.default_rng(24)
    groups = np.repeat(np.arange(8), 5)
    x = np.tile(np.arange(5), 8)
    y = 1 + 0.8 * x + np.repeat(rng.normal(0, 1, 8), 5) + rng.normal(0, 0.4, 40)
    fitted, _, _, _ = mixed(
        pd.DataFrame({"x": x, "y": y, "group": groups}), "y", ["x"], "group"
    )
    result, draws = MI.fixed_term_bootstrap(fitted, "x", 19, seed=42)
    assert result["Failed repetitions"] == 0 and len(draws) == 19, result
    assert result["Bootstrap p-value"] == 0.05
    assert result["ML likelihood ratio"] > max(draws)
    original = MI._fit
    calls = []

    def fail_one(*args):
        calls.append(1)
        if len(calls) == 3:
            raise ValueError("Synthetic simulated fit failure")
        return original(*args)

    with patch.object(MI, "_fit", fail_one):
        failed, _ = MI.fixed_term_bootstrap(fitted, "x", 19)
    assert failed["Failed repetitions"] == 1 and np.isnan(failed["Bootstrap p-value"])


def test_uncertainty_project_inputs_restore_without_cross_project_widgets():
    from jilfema import project

    state = {
        "ms_uncertainty_inputs": {"A": {"Recovery u (%)": 2.0}},
        "validation_method_keys": ["gum", "nestedcv"],
        project.STORE: {},
    }
    restored = project.read(project.build(state))
    target = {
        "msu_editor_A": {"edited_rows": {0: {"Recovery u (%)": 99}}},
        "ms_uncertainty_inputs": {"OLD": {}},
        "validation_method_keys": ["old"],
    }
    project.apply(target, restored)
    assert target["ms_uncertainty_inputs"] == state["ms_uncertainty_inputs"]
    assert "msu_editor_A" not in target
    empty = project.read(project.build({project.STORE: {}}))
    project.apply(target, empty)
    assert (
        "ms_uncertainty_inputs" not in target and "validation_method_keys" not in target
    )


def test_new_panels_render_without_paid_dependencies():
    from streamlit.testing.v1 import AppTest

    app = AppTest.from_string("""
import numpy as np
import pandas as pd
from jilfema.modules.validation_tools import pca_panel, nested_panel, censored_panel
df = pd.DataFrame({'x':range(10),'z':np.arange(10.)**2,'y':np.arange(10.)+.1,'split':['Train']*4+['Cal']*3+['Test']*3})
pca_panel(df,['x','z'],'Autoscale (unit variance)',False)
nested_panel(df,['x','z'],'y','Autoscale (unit variance)',False,None)
censored_panel(pd.DataFrame({'Value':['<1','2','3','<2','4','5'],'Group':['A']*3+['B']*3}))
""").run(timeout=60)
    assert not app.exception, app.exception
    app = AppTest.from_string("""
import numpy as np
import pandas as pd
from jilfema.ms.quant import fit_curve
from jilfema.modules.ms_uncertainty_page import render
fit=fit_curve([1,2,3,4],[2.1,3.8,6.2,7.9])
render(pd.DataFrame([{'File':'sample','Compound':'A','Type':'Sample','Found':True,'Response':5.,'Concentration':2.5,'Dilution factor':1.}]),{'A':fit},['A'])
""").run(timeout=60)
    assert not app.exception, app.exception
    assert len(app.dataframe) >= 2
    app.number_input[0].set_value(12).run(timeout=60)
    assert not app.exception, app.exception
    assert app.session_state["ms_uncertainty_inputs"]["A"]["Input df"] == 12


if __name__ == "__main__":
    for name, fn in list(globals().items()):
        if name.startswith("test_") and inspect.isfunction(fn):
            fn()
            print("passed:", name, flush=True)
