"""Workbook identity, selective settings transfer, independent edits and actual UI switching."""

import copy
import inspect
import io
import sys
import tempfile
from pathlib import Path
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np
import pandas as pd

from jilfema import ecotox_workbook as W
from jilfema import project
from jilfema.file_exports import write_csv


def book():
    x = np.repeat([0.0, 0.1, 0.3, 1.0, 3.0, 10.0], 3)
    frame = pd.DataFrame(
        {
            "Concentration": x,
            "Response": 100 / (1 + (x / 2) ** 1.5)
            + np.random.default_rng(1).normal(0, 0.3, len(x)),
        }
    )
    output = io.BytesIO()
    with pd.ExcelWriter(output, engine="openpyxl") as writer:
        for name, factor in [
            ("Compound A", 1.0),
            ("Compound B", 0.8),
            ("Compound C", 0.6),
        ]:
            changed = frame.copy()
            changed["Response"] *= factor
            changed.to_excel(writer, sheet_name=name, index=False)
        pd.DataFrame({"Instructions": ["Not an assay"]}).to_excel(
            writer, sheet_name="Read me", index=False
        )
    return output.getvalue()


def configured():
    return {
        "dr_x": "Concentration",
        "dr_y": "Response",
        "dr_kind": "Continuous (growth, reproduction, % effect…)",
        "dr_how": "Use a column as is",
        "dr_group": "(none)",
        "dr_unit": "mg/L",
        "dr_models": ["Log-logistic"],
        "dr_ecx": "10, 50",
        "dr_lim": "4 parameters: estimate both levels",
    }


def test_selective_copy_preserves_data_and_independent_settings():
    workspace = W.load(book(), "assays.xlsx")
    original = copy.deepcopy(workspace["Frames"])
    values = configured()
    workspace["Settings"]["Compound C"] = {"dr_unit": "ng/L"}
    result = W.apply_all(workspace, values, ["Compound A", "Compound B", "Read me"])
    assert result.Status.tolist()[:2] == ["Settings applied"] * 2
    assert "Missing mapped" in result.Status.iloc[2]
    assert workspace["Settings"]["Compound C"] == {"dr_unit": "ng/L"}
    workspace["Settings"]["Compound B"]["dr_ecx"] = "20, 50"
    workspace["Settings"]["Compound B"]["dr_models"].append("Weibull (type 1)")
    assert workspace["Settings"]["Compound A"]["dr_ecx"] == "10, 50"
    assert values["dr_models"] == ["Log-logistic"]
    assert workspace["Frames"] == original


def test_workbook_project_roundtrip_and_isolation():
    workspace = W.load(book(), "assays.xlsx")
    W.apply_all(workspace, configured(), ["Compound A"])
    state = {"ec_workbook": workspace, project.STORE: {}}
    loaded = project.read(project.build(state))
    target = {
        "ec_workbook": {"old": True},
        "ecwb_active_old": "old",
        "_ec_wb_live": "old",
    }
    project.apply(target, loaded)
    assert target["ec_workbook"] == workspace
    assert "ecwb_active_old" not in target and "_ec_wb_live" not in target
    project.apply(target, project.read(project.build({project.STORE: {}})))
    assert "ec_workbook" not in target


def test_workbook_only_autosave_detects_setting_edits():
    state = {"ec_workbook": W.load(book(), "assays.xlsx"), project.STORE: {}}
    with (
        tempfile.TemporaryDirectory() as folder,
        patch.object(
            project, "autosave_path", lambda: str(Path(folder) / "autosave.jilfema")
        ),
    ):
        assert project.autosave(state, min_interval=0)
        assert not project.autosave(state, min_interval=0)
        state["ec_workbook"]["Settings"]["Compound A"] = configured()
        assert project.autosave(state, min_interval=0)
        restored = project.read(Path(project.autosave_path()).read_bytes())
        assert (
            restored["settings"]["extra"]["ec_workbook"]["Settings"]["Compound A"][
                "dr_ecx"
            ]
            == "10, 50"
        )


def test_oversized_project_is_not_exported_or_substituted_for_autosave():
    state = {"ec_workbook": W.load(book(), "assays.xlsx"), project.STORE: {}}
    with (
        tempfile.TemporaryDirectory() as folder,
        patch.object(
            project, "autosave_path", lambda: str(Path(folder) / "autosave.jilfema")
        ),
    ):
        path = Path(project.autosave_path())
        path.write_bytes(b"previous autosave")
        with patch.object(project, "MAX_UNPACKED", 128):
            try:
                project.build(state)
            except ValueError:
                pass
            else:
                raise AssertionError("Unopenable project export accepted")
            assert not project.autosave(state, min_interval=0)
        assert path.read_bytes() == b"previous autosave"
        assert not Path(str(path) + ".tmp").exists()
        assert "1 GB" in state["_autosave_error"]


def test_local_export_roundtrip_and_failure_preserves_existing_file():
    frame = pd.DataFrame({"Compound": ["α", "β"], "Value": [1.25, 2.5]})
    with tempfile.TemporaryDirectory() as folder:
        path = Path(folder) / "results.csv"
        saved = write_csv(frame, path)
        pd.testing.assert_frame_equal(pd.read_csv(path), frame)
        assert saved["Bytes"] == path.stat().st_size
        original = path.read_bytes()
        try:
            write_csv(frame, path, max_bytes=5, overwrite=True)
        except ValueError:
            pass
        else:
            raise AssertionError("Oversized export accepted")
        assert path.read_bytes() == original and not list(Path(folder).glob("*.part"))


def test_actual_sheet_switching_selective_apply_and_independent_edit():
    from streamlit.testing.v1 import AppTest

    workspace = W.load(book(), "assays.xlsx")
    workspace["Selected"] = list(workspace["Frames"])
    workspace["Settings"]["Compound A"] = configured()
    code = """
import streamlit as st
from jilfema.modules.ecotox import dose_response_page
from jilfema.modules.ecotox_workbook_page import render
render(None,dose_response_page)
"""
    app = AppTest.from_string(code)
    app.session_state["ec_workbook"] = workspace
    app.run(timeout=90)
    assert not app.exception, app.exception
    identity = workspace["Fingerprint"][:16]
    app.multiselect(key="ecwb_targets_" + identity).set_value(
        ["Compound B", "Read me"]
    ).run(timeout=90)
    app.text_input(key="dr_ecx").set_value("15, 50")
    app.button(key="ecwb_apply").click().run(timeout=90)
    assert not app.exception, app.exception
    applied = app.session_state["ec_workbook"]
    assert (
        "Compound B" in applied["Settings"] and "Compound C" not in applied["Settings"]
    )
    assert any(
        "Missing mapped" in row["Status"]
        for row in app.session_state["_ec_wb_apply_status"]
    )
    app.selectbox(key="ecwb_active_" + identity).select("Compound B").run(timeout=90)
    assert not app.exception, app.exception
    app.text_input(key="dr_ecx").set_value("20, 50").run(timeout=90)
    assert (
        app.session_state["ec_workbook"]["Settings"]["Compound B"]["dr_ecx"] == "20, 50"
    )
    app.selectbox(key="ecwb_active_" + identity).select("Compound A").run(timeout=90)
    assert not app.exception, app.exception
    assert app.text_input(key="dr_ecx").value == "15, 50"
    results = project.df_from_json(
        app.session_state["ec_workbook"]["Results"]["Compound B"]
    )
    assert set(results["Worksheet"]) == {"Compound B"} and set(results.Endpoint) == {
        "EC20",
        "EC50",
    }


if __name__ == "__main__":
    for name, fn in list(globals().items()):
        if name.startswith("test_") and inspect.isfunction(fn):
            fn()
            print("passed:", name, flush=True)
