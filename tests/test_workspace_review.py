"""Project isolation, review freshness, evidence identity and held-out model checks."""

import sys, inspect, json, tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import numpy as np
import pandas as pd
from unittest.mock import patch
from sklearn.pipeline import Pipeline
from sklearn.cross_decomposition import PLSRegression
from jilfema import project, review, chemometrics as C


def test_project_worksheet_notes_and_evidence_roundtrip():
    record = {
        "Compound": "A",
        "Property": "Log Kow",
        "Value": 2.001234567890123,
        "Provider": "Source A",
        "Record URL": "https://example.org/a",
    }
    state = {
        "mv_worksheet_records": [
            {"Study": "Matrix effect", "Compound": "A", "Measured": 9.125, "Reference": 10.0, "Factor": 1}
        ],
        "compound_review_notes": {"A": "Keep salt identity separate"},
        "batch_review_records": [
            {"File": "sample", "Compound": "A", "Decision": "Reviewed", "Snapshot": "abc", "Note": "Checked"}
        ],
        "ep_base": pd.DataFrame({"Compound": ["A"], "Property evidence": [json.dumps([record])]}),
        project.STORE: {},
    }
    restored = project.read(project.build(state))
    target = {
        "mv_worksheet_records": [{"Compound": "old"}],
        "compound_review_notes": {"old": "old"},
        "mv_editor_saved_0": {},
        "dossier_note_old": "old",
        "ep_base": pd.DataFrame({"Compound": ["OLD"]}),
    }
    project.apply(target, restored)
    assert target["mv_worksheet_records"][0]["Measured"] == 9.125
    assert target["compound_review_notes"] == state["compound_review_notes"]
    assert "mv_editor_saved_0" not in target and "dossier_note_old" not in target
    assert target["ep_base"].iloc[0]["Compound"] == "A"
    assert target["compound_evidence_records"][0]["Value"] == record["Value"]
    again = project.read(project.build(target))
    project.apply(target, again)
    assert len(target["compound_evidence_records"]) == 1
    empty = project.read(project.build({project.STORE: {}}))
    project.apply(target, empty)
    assert "mv_worksheet_records" not in target and "compound_review_notes" not in target
    assert "ep_base" not in target


def test_autosave_detects_worksheet_only_edits():
    with (
        tempfile.TemporaryDirectory() as folder,
        patch.object(project, "autosave_path", lambda: str(Path(folder) / "autosave.jilfema")),
    ):
        state = {"mv_worksheet_records": [{"Compound": "A", "Measured": 1.0}], project.STORE: {}}
        assert project.autosave(state, min_interval=0)
        assert not project.autosave(state, min_interval=0)
        state["mv_worksheet_records"][0]["Measured"] = 2.0
        assert project.autosave(state, min_interval=0)


def test_autosave_tracks_actual_property_inputs():
    with tempfile.TemporaryDirectory() as folder,patch.object(project,'autosave_path',lambda:str(Path(folder)/'autosave.jilfema')):
        frame=pd.DataFrame({'Compound':['A'],'Log Kow':[2.001234567890123]})
        state={'ep_base':frame,project.STORE:{}}
        assert project.autosave(state,min_interval=0)
        assert not project.autosave(state,min_interval=0)
        frame.loc[0,'Log Kow']=3.001234567890123
        assert project.autosave(state,min_interval=0)
        restored=project.read(Path(project.autosave_path()).read_bytes())
        assert restored['property_tables']['ep_base'].iloc[0]['Log Kow']==frame.iloc[0]['Log Kow']


def test_decisions_and_reports_invalidate():
    rows = [{"File": "s", "Compound": "A", "Snapshot": "v1", "Decision": "Reviewed", "Note": "checked"}]
    assert review.review_state(rows, "s", "A", "v1") == "Reviewed"
    assert review.review_state(rows, "s", "A", "v2") == "Changed since review"
    assert review.review_state(rows, "s", "B", "v1") == "Unreviewed"
    results = pd.DataFrame({"File": ["s"], "Compound": ["A"], "Concentration": [1.0]})
    samples = pd.DataFrame({"File": ["s"]})
    method = pd.DataFrame({"Compound": ["A"], "m/z": [100.0]})
    traces = {"s": {("A", "quant"): (np.array([1.0, 2.0, 3.0]), np.array([0.0, 10.0, 0.0]))}}
    signature = review.report_snapshot(results, samples, method, traces, ["s"], ["lab", "method"], [])
    traces["s"][("A", "quant")][1][1] = 20.0
    assert signature != review.report_snapshot(results, samples, method, traces, ["s"], ["lab", "method"], [])
    assert signature != review.report_snapshot(
        results, samples, method, traces, ["s"], ["other lab", "method"], []
    )


def test_dossier_keeps_alternatives_and_context():
    observations = [
        {
            "Compound": "A",
            "Endpoint": "LC50",
            "Value": 2.0,
            "Units": "mg/L",
            "Source": "Study 1",
            "Group": "Fish",
        },
        {
            "Compound": "A",
            "Endpoint": "EC50",
            "Value": 2.0,
            "Units": "mg/L",
            "Source": "Study 2",
            "Group": "Cyanobacteria",
        },
    ]
    table = review.dossier({"ec_extra_records": observations})
    assert set(table.Property) == {"LC50", "EC50"} and len(table) == 2
    saved = table.astype(object).where(table.notna(), None).to_dict("records")
    assert len(review.dossier({"compound_evidence_records": saved, "ec_extra_records": observations})) == 2


def test_external_pls_and_component_curves_are_training_only():
    rng = np.random.default_rng(17)
    X = rng.normal(size=(32, 4))
    y = X[:, 0] * 3 - X[:, 1] + rng.normal(0, 0.1, 32)
    model, pred, metrics = C.external_pls(X[:24], y[:24], X[24:] + 2, y[24:], 2)
    np.testing.assert_allclose(model.named_steps["preprocess"].mean_, X[:24].mean(axis=0))
    ref = Pipeline([("preprocess", C.Preprocess()), ("pls", PLSRegression(n_components=2, scale=False))]).fit(
        X[:24], y[:24]
    )
    np.testing.assert_allclose(pred, ref.predict(X[24:] + 2).ravel())
    assert metrics["Holdout n"] == 8
    try:
        C.external_pls(X[:24], y[:24], X[24:], y[24:], 2, groups=["g"] * 24, test_groups=["g"] * 8)
    except ValueError as exc:
        assert "both" in str(exc)
    else:
        raise AssertionError("Related-group leakage accepted")
    curve = C.component_validation(X, y, 3, repeats=2)
    assert len(curve) == 6 and set(r["Repeat"] for r in curve) == {1, 2}
    repeated = C.component_validation(X, y, 3, repeats=2)
    assert [(r["Components"], r["Repeat"]) for r in repeated] == [(r["Components"], r["Repeat"]) for r in curve]
    actual = np.array([[r["Q²"], r["RMSECV"]] for r in repeated])
    expected = np.array([[r["Q²"], r["RMSECV"]] for r in curve])
    print("Maximum repeated PLS metric difference:", np.max(np.abs(actual - expected)), flush=True)
    np.testing.assert_allclose(actual, expected, rtol=1e-12, atol=1e-12)
    from sklearn.model_selection import KFold
    for row in curve:
        estimate = np.zeros(len(y))
        for train, test in KFold(10, shuffle=True, random_state=41 + row["Repeat"]).split(X):
            reference = Pipeline([("preprocess", C.Preprocess()),
                                  ("pls", PLSRegression(n_components=row["Components"], scale=False))])
            reference.fit(X[train], y[train])
            estimate[test] = reference.predict(X[test]).ravel()
        np.testing.assert_allclose([row["Q²"], row["RMSECV"]],
                                   [1 - np.sum((y-estimate)**2)/np.sum((y-y.mean())**2),
                                    np.sqrt(np.mean((y-estimate)**2))], rtol=1e-12, atol=1e-12)


def test_review_queue_shared_context_is_hashed_once():
    method = pd.DataFrame({"Compound": ["A"], "m/z": [200.0]})
    overview = pd.DataFrame(
        [{"File": str(i), "Compound": "A", "Review status": "Detected"} for i in range(100)]
    )
    with patch.object(method, "to_csv", wraps=method.to_csv) as convert:
        table, snapshots = review.annotate_reviews(overview, method, {}, [])
        assert convert.call_count == 1
    assert len(snapshots) == 100 and (table["Review decision"] == "Unreviewed").all()
    records = [{"File": "0", "Compound": "A", "Snapshot": snapshots[0], "Decision": "Reviewed"}]
    assert review.annotate_reviews(overview, method, {}, records)[0].loc[0, "Review decision"] == "Reviewed"


def test_spectral_channel_scope_and_ms2_precursor():
    from jilfema.ms.io import Run, Spectrum
    from jilfema.ms.inspection import apex_scan_candidates

    def scan(level, function, polarity, precursor, rt=1.0):
        return Spectrum(
            np.array([100.0, 200.0]),
            np.array([10.0, 20.0]),
            ms_level=level,
            function=function,
            polarity=polarity,
            precursor_mz=precursor,
            rt=rt,
        )

    survey = scan(1, 1, "positive", np.nan)
    wanted = scan(2, 4, "positive", 300.0)
    others = [
        scan(2, 4, "negative", 300.0),
        scan(2, 2, "positive", 300.0),
        scan(2, 4, "positive", 200.0),
        scan(2, 4, "positive", np.nan),
    ]
    run = Run("test", [survey, wanted] + others, "synthetic")
    a, b, precursor = apex_scan_candidates(
        run, {"MS level": 2, "Function": 4, "Polarity": "Positive", "Precursor m/z": 300.0, "m/z": 200.0}, 1.0
    )
    assert precursor == 300.0 and len(a) == 1 and len(b) == 1 and b[0] is wanted


def test_worksheet_and_dossier_ui():
    from streamlit.testing.v1 import AppTest

    app = AppTest.from_string("""
import streamlit as st
st.session_state.setdefault('mv_worksheet_records',[{'Study':'Matrix effect','Compound':'A','Measured':8.,'Reference':10.,'Factor':1.}])
from jilfema.modules.method_validation_page import render
render()
""").run(timeout=60)
    assert not app.exception, app.exception
    assert app.session_state["mv_worksheet_records"][0]["Measured"] == 8.0
    app = AppTest.from_string("""
import streamlit as st
st.session_state['ec_extra_records']=[{'Compound':'A','Endpoint':'EC50','Value':2.,'Units':'mg/L','Source':'Synthetic'}]
from jilfema.modules.dossier_page import render
render()
""").run(timeout=60)
    assert not app.exception, app.exception


if __name__ == "__main__":
    for name, fn in list(globals().items()):
        if name.startswith("test_") and inspect.isfunction(fn):
            fn()
            print("passed:", name, flush=True)
