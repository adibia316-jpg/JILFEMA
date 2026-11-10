"""Checks of project files and the activity log. Run with:  python tests/test_project.py"""

import datetime as dt
import io
import json
import os
import sys
import zipfile

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from jilfema import activity, project  # noqa: E402


def _session():
    df = pd.DataFrame({"Sample": ["a", "b", "c"], "Date": pd.to_datetime(["2024-01-02", "2024-02-03", None]),
                       "Conc": [1.5, np.nan, 3.25], "n": [1, 2, 3], "<LOQ": ["<0.5", "1.2", "n.d."]})
    return {"df": df, "data_name": "test data", "data_version": 3,
            project.STORE: {"dr_models": ["LL.4", "W1.4"], "dr_ci": "log", "rep_date": dt.date(2025, 3, 1)},
            "report_items": [{"id": "1", "kind": "table", "title": "Fit", "data": df.head(2), "note": "n",
                              "module": "Ecotoxicology", "added": "10:00"},
                             {"id": "2", "kind": "text", "title": "Aim", "data": "text", "note": "", "module": "",
                              "added": "10:01"}],
            "seq_records": [("s1", "desc", "ACGT"), ("s2", "", "ACGA")],
            activity.KEY: [{"Time": "t", "Page": "p", "Action": "x", "Detail": ""}]}


def test_round_trip_keeps_data_settings_and_report():
    S = _session()
    proj = project.read(project.build(S, "demo"))
    pd.testing.assert_frame_equal(proj["df"], S["df"])
    assert proj["settings"]["kept"]["rep_date"] == dt.date(2025, 3, 1)
    assert proj["settings"]["kept"]["dr_models"] == ["LL.4", "W1.4"]
    pd.testing.assert_frame_equal(proj["report"][0]["data"], S["df"].head(2))
    T = {}
    project.apply(T, proj)
    assert T["data_name"] == "test data" and T["dr_ci"] == "log" and T["seq_records"][0] == ("s1", "desc", "ACGT")
    assert [e["Action"] for e in T[activity.KEY]][-2:] == ["Project opened", "Data checked"]
    assert "identical" in T[activity.KEY][-1]["Detail"]


def test_bad_files_are_refused():
    def zipped(files):
        b = io.BytesIO()
        with zipfile.ZipFile(b, "w") as z:
            for n, t in files.items():
                z.writestr(n, t)
        return b.getvalue()
    for bad in [b"plain text", zipped({"data.json": "{}"}), zipped({"manifest.json": "{}", "run.py": "x"}),
                zipped({"manifest.json": json.dumps({"format": project.FORMAT + 1})})]:
        try:
            project.read(bad)
        except ValueError:
            continue
        raise AssertionError("a bad project file was accepted")


def test_fingerprint_changes_with_data():
    a = pd.DataFrame({"x": [1.0, 2.0]})
    assert activity.fingerprint(a) == activity.fingerprint(a.copy())
    assert activity.fingerprint(a) != activity.fingerprint(pd.DataFrame({"x": [1.0, 2.0001]}))


def test_methods_paragraph_follows_what_was_used():
    from jilfema import methods
    S = {"report_items": [{"module": "Ecotoxicology", "title": "Dose-response EC50", "note": ""},
                          {"module": "Ecotoxicology", "title": "NOEC table", "note": ""}],
         project.STORE: {"dr_models": ["Log-logistic"], "nc_method": "Williams (step-down)", "nc_alpha": 0.01}}
    text, refs = methods.write(S)
    assert "log-logistic models" in text and "step-down Williams test (α = 0.01)" in text
    assert any("Ritz" in r for r in refs) and any("OECD" in r for r in refs)
    assert "Mann-Kendall" not in text  # pages not used are not described
    text, refs = methods.write({"mi_result": ((("a", "b"), 20, 10, 1, 0), [], {})})
    assert "m = 20 imputations" in text and any("van Buuren" in r for r in refs)



def test_methods_paragraph_covers_the_newer_analyses():
    from jilfema import methods
    items = [{"module": "Calibration & validation", "title": "Measurement uncertainty nordtest", "note": ""},
             {"module": "Calibration & validation", "title": "Proficiency test scores", "note": ""},
             {"module": "Ecotoxicology", "title": "Survival summary", "note": ""},
             {"module": "MS identification", "title": "Feature table", "note": ""},
             {"module": "Spatial analysis", "title": "Hotspots gi star", "note": ""},
             {"module": "Chart builder", "title": "Result by Lab<br><sup>F_Welch(3, 24.2) = 7.25", "note": ""}]
    S = {"report_items": items, "sv_fits": (10, "t", "c", "a", {"SD": None, "IT": None}),
         project.STORE: {"mu_how": "Top-down from QC and bias data (Nordtest TR 537)", "sp_wkind": "k nearest",
                         "sp_k": 5, "gv_pv": "All pairs", "gv_pm": "t.test (Welch)", "gv_pa": "holm"}}
    text, refs = methods.write(S)
    for phrase in ("Nordtest TR 537", "ISO 13528", "Kaplan-Meier", "GUTS-RED-SD and GUTS-RED-IT",
                   "centWave-type", "5 nearest neighbours", "Getis-Ord Gi*", "Games-Howell", "Holm adjustment"):
        assert phrase in text, phrase
    for author in ("Magnusson", "ISO 13528", "Kaplan", "Jager", "Tautenhahn", "Moran", "Getis", "Anselin",
                   "Games", "Benjamini"):
        assert any(author in r for r in refs), author
    assert len(refs) == len(set(refs))
    text, refs = methods.write({"report_items": [{"module": "Calibration & validation", "title": "Calibration "
                                                  "parameters", "note": ""}]})
    assert "ICH Q2(R2)" in text and not any("Nordtest" in r for r in refs)  # only what was used


if __name__ == "__main__":
    for name, fn in list(globals().items()):
        if name.startswith("test_"):
            fn()
            print("passed:", name)
