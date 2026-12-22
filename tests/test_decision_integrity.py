"""Review regressions for independent evidence, measurements, and report-ready values."""

import io
import json
import os
from pathlib import Path
import sys
import tempfile
from unittest.mock import patch

import numpy as np
import pandas as pd
from PIL import Image
import plotly.graph_objects as go
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from jilfema import common, ecotox, growth, project, report, review, state, workspaces
from jilfema.modules import calibration
from jilfema.ms import batch_evidence as evidence, io as ms, qaqc, quant, transform


def batch():
    method = quant.prepare_method(
        pd.DataFrame(
            [
                {
                    "Compound": "A",
                    "m/z": 296.024,
                    "Group": "Total",
                    "Concentration units": "mg/L",
                    "Qualifier m/z": 155,
                }
            ]
        )
    )
    files = ["s1", "s2", "s3", "s4", "b", "qc", "u"]
    samples = pd.DataFrame(
        {
            "File": files,
            "Sample name": files,
            "Type": ["Standard"] * 4 + ["Blank", "QC", "Sample"],
            "Level": [1, 2, 3, 4, np.nan, 2, np.nan],
        }
    )
    peaks = pd.DataFrame(
        {
            "File": files,
            "Compound": "A",
            "Found": [True] * 4 + [False, False, True],
            "RT": 5.0,
            "Area": [102.0, 199.0, 304.0, 401.0, 0.0, 0.0, 216.0],
            "Trace points": [50] * 4 + [0, 0, 50],
            "S/N": 12.0,
            "Signal scans": [6] * 4 + [0, 0, 6],
        }
    )
    return method, samples, peaks


def test_unavailable_traces_and_failed_files_never_pass():
    method, samples, peaks = batch()
    peaks["Ion ratio"] = 0.0
    cal, results, _ = quant.quantify(peaks, samples, method)
    for data in (results, results[~results.File.isin(["b", "qc"])]):
        checks = qaqc.check(data, cal, method, samples)
        bad = checks.loc[checks.Injection.isin(["b", "qc"])]
        assert set(bad.Rule) == {"Blank contamination", "Carry-over", "QC / check standard"}
        assert bad.Result.eq("unavailable").all() and bad.Value.isna().all()
    results.loc[results.File == "b", "Trace points"] = 50
    checks = qaqc.check(results, cal, method, samples)
    assert checks.loc[checks.Rule == "Blank contamination", "Result"].tolist() == ["pass"]
    samples.loc[6, ["Spike of", "Spike added"]] = ["qc", 2.0]
    checks = qaqc.check(results, cal, method, samples)
    assert checks.loc[checks.Rule == "Spike recovery", "Result"].tolist() == ["unavailable"]


def test_rt_exception_is_specific_and_manually_excludable():
    method, samples, peaks = batch()
    peaks["RT outside expected"] = peaks["RT fallback used"] = False
    peaks.loc[3, ["RT outside expected", "RT fallback used", "Area", "RT"]] = [True, True, 800.0, 8.0]
    candidates = evidence.rt_candidates(peaks, samples, method, "revision1")
    (key,) = candidates
    decisions = {key: {"accepted": True, "reason": " "}}
    assert not evidence.accepted_keys(candidates, decisions)
    decisions[key]["reason"] = "Example confirmed by analyst"
    accepted = evidence.accepted_keys(candidates, decisions)
    assert accepted == {("s4", "A")}
    for options, n in [
        ({}, 3),
        ({"rt_accepted": accepted}, 4),
        ({"rt_accepted": accepted, "excluded": accepted}, 3),
    ]:
        cal, results, _ = quant.quantify(peaks, samples, method, **options)
        assert cal.n.iloc[0] == n
        if n == 3:
            assert np.isclose(results.loc[results.File == "u", "Concentration"].iloc[0], 2.14285714)
    assert not evidence.accepted_keys(evidence.rt_candidates(peaks, samples, method, "revision2"), decisions)
    peaks.loc[3, "RT"] += 0.01
    assert not evidence.accepted_keys(evidence.rt_candidates(peaks, samples, method, "revision1"), decisions)


def test_group_sums_use_injections_units_and_diluted_loq():
    method = pd.DataFrame({"Compound": ["A", "B"], "Group": "G"})
    cal = pd.DataFrame({"Compound": ["A", "B"], "LOQ": [2.0, 1.0]})
    d = pd.DataFrame(
        {
            "File": ["f1", "f2", "f3", "f3", "f4", "f5"],
            "Sample name": "same",
            "Type": "Sample",
            "Compound": ["A", "A", "A", "B", "A", "A"],
            "Found": [True] * 5 + [False],
            "Flags": ["", "", "", "", "< LOQ", "not found"],
            "Concentration": [4.0, 6.0, 1.0, 1000.0, 5.0, np.nan],
            "Concentration units": ["mg/L"] * 3 + ["µg/L", "mg/L", "mg/L"],
            "Dilution factor": [1.0, 1.0, 1.0, 1.0, 10.0, 1.0],
            "Trace points": [50] * 5 + [0],
        }
    )
    totals = qaqc.group_totals(d, method, cal).set_index("File")
    assert totals.loc["f3", "Σ G"] == 2 and totals.loc["f3", "Unit (G)"] == "mg/L"
    assert np.isnan(totals.loc["f1", "Σ G"])
    single = qaqc.group_totals(d, method.iloc[:1], cal, "LOQ/2").set_index("File")
    assert single.loc[["f1", "f2", "f4"], "Σ G"].tolist() == [4.0, 6.0, 10.0]
    assert np.isnan(single.loc["f5", "Σ G"])
    d.loc[3, "Concentration units"] = "unknown"
    assert qaqc.group_totals(d, method, cal)["Σ G"].isna().all()
    screen = d.iloc[:2].rename(columns={"File": "Injection"}).assign(Result=["not found", "confirmed"])
    assert len(qaqc.screening_matrix(screen)) == 2


def test_export_tracks_controls_withholds_and_redacts():
    method, samples, peaks = batch()
    cal, results, _ = quant.quantify(peaks, samples, method)
    checks = qaqc.check(results, cal, method, samples)
    results["Review decision"] = "Reviewed"
    results.loc[results.File == "u", "Flags"] = ""
    test = evidence.screened_results(results, checks)
    assert test["Screened concentration"].isna().all()
    assert test["Next check"].tolist() == ["Check QA/QC"]
    assert evidence.screened_results(results, checks, method.assign(**{"Is internal standard": True})).empty
    screened = evidence.screened_results(results, checks[checks.Result == "pass"])
    assert screened["Screened concentration"].notna().all()
    assert evidence.screened_results(results, checks.iloc[:0])["Screened concentration"].isna().all()
    s = {
        "qb_revision": "new",
        "qb_smooth": 3,
        "qb_errors": {"extra": "/private/path"},
        "qb_source_signatures": {"u": ["file", "/private/path", "example"]},
    }
    before = evidence.result_revision(s, method, samples, results, {}, ["qb_smooth"])
    s["qb_smooth"] = 5
    assert before != evidence.result_revision(s, method, samples, results, {}, ["qb_smooth"])
    payload = evidence.processing_record(s, method, samples, cal, results, checks, {}, ["qb_smooth"])
    assert b"/private/path" not in payload and b"NaN" not in payload
    assert len(json.loads(payload)["planned_samples"]) == len(samples)


def test_private_settings_and_trace_origin_roundtrip():
    s = {
        state.STORE: {
            "os_api_key": "do-not-export",
            "qb_result_revision": "old",
            "qb_folder": "/private/dir",
            "qb_smooth": 3,
        },
        "qb_source_signatures": {"u": ["file", "/private/dir/u", "abc"]},
        "qb_xics": {"u": {("A", "quant"): (np.arange(5.0), np.arange(5.0))}},
    }
    restored = project.read(project.build(s))
    assert restored["settings"]["kept"] == {"qb_smooth": 3}
    after = restored["quant"]["qb_source_signatures"]
    assert "/private" not in str(after)
    overview = pd.DataFrame({"File": ["u"], "Compound": ["A"]})

    def fingerprint(source):
        return review.annotate_reviews(overview, pd.DataFrame(), source, [])[1]

    assert fingerprint(after) == fingerprint(s["qb_source_signatures"])


def test_newest_save_autosave_opt_out_and_manual_bounds():
    with tempfile.TemporaryDirectory() as home, patch.dict(os.environ, {"JILFEMA_PROJECT_HOME": home}):
        s = {}
        workspaces.ensure(s)
        assert not project.autosave(s, 0)
        s = {"df": pd.DataFrame({"value": [1.0]}), "data_version": 1}
        workspaces.ensure(s)
        project.autosave(s, 0)
        s.update(df=pd.DataFrame({"value": [2.0]}), data_version=2)
        workspaces.save(s)
        new = {}
        workspaces.open_saved(new, s["project_id"])
        assert new["df"].value.iloc[0] == 2.0
        s = {"df": pd.DataFrame({"value": [10]}), "proj_autosave": False}
        workspaces.ensure(s)
        path = workspaces.autosave_file(s)
        workspaces.new(s)
        assert not path.exists()
        s = {"qb_xics": {"u": {("A", "quant"): (np.arange(5.0), np.arange(5.0))}}}
        workspaces.ensure(s)
        assert project.autosave(s, 0)
        s["qb_override"] = {("u", "A"): (1.0, 3.0)}
        assert project.autosave(s, 0)
        data = project.read(workspaces.autosave_file(s).read_bytes())
        assert data["quant"]["qb_override"] == s["qb_override"]


def test_growth_and_environmental_data_gaps():
    assert ecotox.eqs_assess([5.0, 5.0], [True, True], mac=1.0)["MAC-EQS met"] is None
    mix = ecotox.mixture_summary(pd.DataFrame([[0.2, np.nan], [np.nan, np.nan]], columns=["A", "B"]))
    assert mix["Mixture class"].tolist() == ["Partial", "Unavailable"]
    assert np.isnan(mix.iloc[1]["Sum RQ"])
    d = pd.DataFrame(
        [(0, i, t, 3.0**t) for i in range(1, 7) for t in (range(4) if i != 6 else [0, 3])]
        + [(1, 1, t, 3.0**t) for t in range(3)]
        + [(1, 2, t, 0.0 if t == 1 else 3.0**t) for t in range(4)],
        columns=["c", "rep", "t", "y"],
    )
    table, _ = growth.growth_table(d, *d.columns)
    assert len(table) == 7 and len(table.attrs["excluded"]) == 1
    assert not all(row[-1] for row in growth.validity(table, False))
    inh = growth.inhibition(table)
    assert inh["Inhibition of yield Iy (%)"].isna().all() and inh["Inhibition of AUC (%)"].isna().all()


def test_weighted_pure_error_matches_independent_calculation():
    x = np.repeat([1.0, 2.0, 5.0, 10.0], 3)
    y = 10 * x + np.repeat([0.0, 3.0, 0.0, 0.0], 3) + np.tile([-0.5, 0.0, 0.5], 4) * x
    fit, _ = calibration.fit(x, y, "Linear", "1/x²", False)
    f, p = calibration.lack_of_fit(x, y, fit, 2)
    pure = sum(np.sum(((y[x == level] - y[x == level].mean()) / level) ** 2) for level in np.unique(x))
    expected = ((fit.ssr - pure) / 2) / (pure / 8)
    np.testing.assert_allclose([f, p], [expected, stats.f.sf(expected, 2, 8)])


def test_identifiers_and_single_column_files():
    for text, values in [
        ("Compound\nClarithromycin\nDiclofenac\n", ["Clarithromycin", "Diclofenac"]),
        ("Sample;Value\n0001;5,2\n0002;6,1\n", ["0001", "0002"]),
    ]:
        data = io.BytesIO(text.encode())
        data.name = "data.csv"
        parsed = common.read_table(data)
        assert parsed.iloc[:, 0].tolist() == values
    np.testing.assert_allclose(parsed["Value"], [5.2, 6.1])
    excel = io.BytesIO()
    pd.DataFrame({"Sample": ["0001", "0002"], "Value": [5.2, 6.1]}).to_excel(excel, index=False)
    excel.name = "data.xlsx"
    assert common.read_table(excel)["Sample"].tolist() == ["0001", "0002"]


def test_survey_and_mass_window_consistency():
    target, tol = 296.024, 0.05
    method = quant.prepare_method(pd.DataFrame([{"Compound": "A", "m/z": target, "Tolerance (Da)": tol}]))
    spec = ms.Spectrum(
        np.array([target - tol, target, target + tol]),
        np.array([10.0, 20.0, 30.0]),
        1,
        rt=2.0,
        function=1,
        polarity="positive",
    )
    run = ms.Run("probe", [spec], "synthetic")
    assert run.xic(target, tol_abs=tol)[1][0] == quant.extract(run, method)[("A", "quant")][1][0] == 60.0
    spectra = [
        ms.Spectrum(np.array([target]), np.array([t]), 1, rt=t, function=1, polarity="positive")
        for t in (0.0, 1.0)
    ]
    for t in np.arange(0, 1.01, 0.01):
        signal = 100 * np.exp(-(((t - 0.5) / 0.04) ** 2))
        spectra.append(
            ms.Spectrum(np.array([target]), np.array([signal]), 1, rt=t, function=2, polarity="positive")
        )
    run = ms.Run("probe", spectra, "synthetic")
    table = pd.DataFrame([{"ID": "A", "Formula": "C1", "[M+H]+ m/z": target}])
    for function in (None, 2):
        assert len(transform.screen({"test": run}, table, ["[M+H]+"], function=function)) == 1


def test_horizontal_bar_fallback_600_dpi():
    fig = go.Figure(go.Bar(orientation="h", x=[1, 2], y=["A", "B"], error_x={"array": [0.1, 0.2]}))
    data = report.mpl_image(fig, 384, 192, 600)
    with Image.open(io.BytesIO(data)) as png:
        assert png.size == (2400, 1200) and abs(png.info["dpi"][0] - 600) < 0.1
        assert png.convert("L").getextrema()[0] < 128


def test_pls_rejects_infeasible_splits_and_excess_components():
    from jilfema.ms.qcstats import plsda, _impute_log

    X = np.random.default_rng(42).normal(size=(6, 3))
    for labels, count in [(["a"] * 5 + ["b"], 1), (["a"] * 3 + ["b"] * 3, 5)]:
        try:
            plsda(X, labels, method="PLS-DA", n_comp=count, permutations=0)
        except ValueError as exc:
            assert "components" in str(exc) or "independent" in str(exc)
        else:
            raise AssertionError("Invalid validation returned a score.")
    train, test = _impute_log(np.array([[6.0], [7.0], [np.nan]]), np.array([[-10.0], [np.nan]]))
    assert train[2, 0] == test[1, 0] == 5.0


def test_one_injection_overlay_and_empty_filter():
    from streamlit.testing.v1 import AppTest

    code = """
import streamlit as st
import pandas as pd
from jilfema.modules.quant_page import comparative_view
st.session_state["qb_xics"] = {}
method = pd.DataFrame({"Compound": ["A"], "RT (min)": [1.]})
result = pd.DataFrame({"Compound": ["A"], "File": ["f"], "Type": ["Sample"], "Sample name": ["n"]})
comparative_view(method, result, ["A"])
"""
    app = AppTest.from_string(code, default_timeout=90).run()
    assert not app.exception and app.number_input(key="qb_cv_max").value == 1
    assert "traces" in app.info[0].value
    app.multiselect(key="qb_cv_types").set_value([]).run()
    assert not app.exception and "injection type" in app.info[0].value


def test_local_installation_check_and_simplified_mode():
    from streamlit.testing.v1 import AppTest

    code = """
from unittest.mock import patch
from jilfema.modules.help_page import _installation_check
with patch("jilfema.report.chart_engine_status", return_value=(False, "Unavailable")):
    _installation_check()
"""
    app = AppTest.from_string(code, default_timeout=90).run()
    app.button(key="help_check_device").click().run()
    assert not app.exception
    checks = app.session_state["_device_checks"][1]
    assert "simplified" in checks["Chart rendering"] and "Python" in checks


if __name__ == "__main__":
    for name, run in list(globals().items()):
        if name.startswith("test_"):
            run()
            print("passed", name)
