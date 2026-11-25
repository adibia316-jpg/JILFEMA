"""Independent projects, dataset roundtrips, audited ECx exclusions and navigation."""

import os
import sys
import tempfile
from pathlib import Path
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import pandas as pd

from jilfema import ecotox_exclusions as E
from jilfema import project
from jilfema import workspaces as W


def test_project_switch_keeps_raw_objects_and_isolates_data():
    with (
        tempfile.TemporaryDirectory() as directory,
        patch.dict(os.environ, {"JILFEMA_PROJECT_HOME": directory}),
    ):
        state = {}
        W.ensure(state)
        assert state["proj_name"] == "Project 1"
        first = state["project_id"]
        raw = object()
        state.update(
            ms_runs={"sample": raw},
            df=pd.DataFrame({"MS": [1, 2]}),
            data_name="chemistry",
        )
        W.switch_data(state, "🧬 MS identification")
        W.switch_data(state, "🐟 Ecotoxicology")
        state.update(df=pd.DataFrame({"Ecotox": [3, 4]}), data_name="growth")
        W.switch_data(state, "🧬 MS identification")
        assert list(state["df"]) == ["MS"]
        W.new(state)
        assert state["proj_name"] == "Project 2"
        assert "df" not in state and "ms_runs" not in state
        second = state["project_id"]
        W.open_saved(state, first)
        assert state["ms_runs"]["sample"] is raw
        assert list(state["df"]) == ["MS"]
        W.switch_data(state, "🐟 Ecotoxicology")
        assert list(state["df"]) == ["Ecotox"]
        W.save(state)
        parsed = project.read(W.project_file(state).read_bytes())
        restored = {}
        project.apply(restored, parsed)
        W.switch_data(restored, "🧬 MS identification")
        assert list(restored["df"]) == ["MS"]
        # Independent named projects share a chosen directory without overwriting each other.
        W.open_saved(state, second)
        state["proj_name"] = "Project 1"
        W.use_folder(state, str(Path(directory) / "shared"))
        path2 = W.save(state)
        W.open_saved(state, first)
        W.use_folder(state, str(Path(directory) / "shared"))
        assert W.save(state) != path2
        assert path2.exists()
        # Reload from disk without the live in-memory cache.
        fresh = {}
        W.open_saved(fresh, first)
        assert fresh["project_id"] == first
        assert (
            "ms_runs" not in fresh
        )  # original vendor files deliberately aren't embedded


def test_failed_new_destination_does_not_clear_current_project():
    with (
        tempfile.TemporaryDirectory() as directory,
        patch.dict(os.environ, {"JILFEMA_PROJECT_HOME": directory}),
    ):
        state = {}
        W.ensure(state)
        identity = state["project_id"]
        blocked = Path(directory) / "not-a-folder"
        blocked.write_text("file")
        try:
            W.new(state, folder=str(blocked))
        except OSError:
            pass
        else:
            raise AssertionError("Invalid directory accepted")
        assert state["project_id"] == identity


def test_exclusions_are_reversible_audited_and_sheet_specific():
    frame = pd.DataFrame(
        {"Concentration": [0.0, 1.0, 2.0], "Response": [100.0, 70.0, 10.0]},
        index=[0, 0, 0],
    )
    original = frame.copy()
    state = {
        "project_id": "a" * 32,
        "data_name": "book.xlsx",
        "_ec_sheet_context": {"Worksheet": "A"},
    }
    first = E.identity(state, frame)
    decisions = E.validate(
        [{"Row": 2, "Exclude": True, "Reason": "documented pipetting error"}], 3
    )
    assert E.mask(3, decisions).tolist() == [True, False, True]
    assert E.mask(3, []).all()
    for reason in ["", "  ", "nan"]:
        try:
            E.validate([{"Row": 1, "Exclude": True, "Reason": reason}], 3)
        except ValueError:
            pass
        else:
            raise AssertionError("Exclusion without reason accepted")
    state["_ec_sheet_context"]["Worksheet"] = "B"
    assert E.identity(state, frame) != first
    state["ecotox_exclusion_records"] = {first: decisions}
    loaded = project.read(project.build(state))
    assert loaded["settings"]["extra"]["ecotox_exclusion_records"][first] == decisions
    pd.testing.assert_frame_equal(frame, original)
    from jilfema import ecotox_workbook as WB

    assert not any("exclusion" in k for k in WB.settings(state))


def test_ui_navigation_and_named_projects():
    from streamlit.testing.v1 import AppTest

    with (
        tempfile.TemporaryDirectory() as directory,
        patch.dict(os.environ, {"JILFEMA_PROJECT_HOME": directory}),
    ):
        at = AppTest.from_file(
            str(Path(__file__).resolve().parents[1] / "app.py"), default_timeout=90
        ).run()
        assert not at.exception
        first = at.session_state["project_id"]
        at.session_state["df"] = pd.DataFrame({"Chemistry": [1.0, 2.0]})
        at.button(key="start_Target analysis").click().run()
        at.session_state["ms_runs"] = {"test": object()}
        at.selectbox(key="nav_workflow").select("Chemical & biological analysis").run()
        at.radio(key="nav_page").set_value("🐟 Ecotoxicology").run()
        at.session_state["df"] = pd.DataFrame(
            {
                "Concentration": [0.0, 1.0, 3.0, 10.0],
                "Response": [100.0, 75.0, 30.0, 5.0],
            }
        )
        at.selectbox(key="nav_workflow").select("Start & data").run()
        next(b for b in at.button if b.label == "New project").click().run()
        assert not at.exception
        assert at.session_state["project_id"] != first
        assert "ms_runs" not in at.session_state
        at.selectbox(key="saved_project_choice").select(first).run()
        next(b for b in at.button if b.label == "Open saved project").click().run()
        assert not at.exception
        assert at.session_state["project_id"] == first
        assert "test" in at.session_state["ms_runs"]


def test_ecx_fit_uses_same_exclusions_for_ec10_and_ec50():
    from streamlit.testing.v1 import AppTest

    app = AppTest.from_string(
        """
import numpy as np
import pandas as pd
import streamlit as st
from jilfema import i18n, ecotox_exclusions as E
from jilfema.modules.ecotox import dose_response_page
i18n.install()
st.session_state['_seq'] = 0
x = np.repeat([0., .1, .3, 1., 3., 10.], 3)
y = 100 / (1 + (x / 2)**1.5) + np.random.default_rng(4).normal(0, .2, len(x))
y[5] = 900
frame = pd.DataFrame({'Concentration':x,'Response':y,'Substance':'A'})
other = pd.DataFrame({'Concentration':x,'Response':100 / (1 + (x / 2)**1.5),'Substance':'B'})
frame = pd.concat([frame, other],ignore_index=True)
if 'configured' not in st.session_state:
    st.session_state['configured'] = True
    st.session_state.update(dr_x='Concentration',dr_y='Response',dr_models=['Log-logistic'],
                            dr_lim='4 parameters: estimate both levels',dr_ecx='10, 50',dr_group='Substance')
    st.session_state['ecotox_exclusion_records'] = {E.identity(st.session_state,frame):
        [{'Row':6,'Exclude':True,'Reason':'Documented synthetic dispensing error'}]}
st.session_state['raw_test_frame'] = frame.copy()
result = dose_response_page(frame)
st.session_state['ecx_test_result'] = result
""",
        default_timeout=90,
    ).run()
    assert not app.exception
    result = app.session_state["ecx_test_result"]
    assert set(result["Endpoint"]) == {"EC10", "EC50"}
    a = result[result['Group'] == 'A']
    b = result[result['Group'] == 'B']
    assert (a["Observations retained"] == 17).all()
    assert (a["Observations excluded by review"] == 1).all()
    assert (b["Observations retained"] == 18).all()
    assert (b["Observations excluded by review"] == 0).all()
    assert app.session_state["raw_test_frame"]["Response"].iloc[5] == 900
    ec50 = a.loc[a["Endpoint"] == "EC50", "Estimate (mg/L)"].iloc[0]
    assert abs(ec50 - 2) < 0.05


if __name__ == "__main__":
    for name, function in list(globals().items()):
        if name.startswith("test_"):
            function()
            print("passed:", name)
