"""Independent ratio examples, explicit missingness, and batch PDF review integrity."""

import inspect
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import numpy as np
import pandas as pd
import pypdfium2 as pdfium
from streamlit.testing.v1 import AppTest
from jilfema import method_validation as V
from jilfema.ms import batch_summary as B


def test_validation_ratios_and_invalid_rows():
    rows = [
        ["Matrix effect", "A", "matrix/solvent", 1, 80.0, 100.0, None],
        ["Absolute recovery", "A", "pre/post", 1, 70.0, 100.0, None],
        ["Relative recovery", "A", "matched IS ratios", 1, 0.9, 1.0, None],
        ["Spike recovery", "A", "spike delta", 1, 9.0, 10.0, None],
        ["Dilution integrity", "A", "1:5", 1, 1.9, 10.0, 5.0],
        ["Bench-top stability", "A", "6 h 20 C", 1, 95.0, 100.0, None],
        ["Freeze-thaw stability", "A", "3 cycles", 1, 90.0, 100.0, None],
        ["Autosampler stability", "A", "24 h 4 C", 1, 98.0, 100.0, None],
        ["Carry-over", "A", "blank after high", 1, 0.5, 100.0, None],
    ]
    table = pd.DataFrame(rows, columns=V.COLUMNS)
    result = V.evaluate(table)
    np.testing.assert_allclose(result["Ratio %"], [80, 70, 90, 90, 95, 95, 90, 98, 0.5])
    assert np.isnan(result.iloc[-1]["Change %"])
    assert result.iloc[0]["Change %"] == -20
    for column, value in [
        ("Reference", 0),
        ("Measured", "bad"),
        ("Reference", np.inf),
        ("Compound", None),
        ("Study", "other"),
        ("Study", pd.NA),
    ]:
        bad = table.astype(object).copy()
        bad.loc[0, column] = value
        checked = V.evaluate(bad)
        assert np.isnan(checked.iloc[0]["Ratio %"])
        assert not checked.iloc[0]["Review"].startswith("Calculated")
    bad = table.copy()
    bad.loc[4, "Factor"] = 0.5
    assert np.isnan(V.evaluate(bad).iloc[4]["Ratio %"])


def test_batch_summary_missing_checks_and_one_page():
    checks = pd.DataFrame(
        [{"Rule": "Calibration R²", "Result": "pass"}, {"Rule": "QC / check standard", "Result": "fail"}]
    )
    result = pd.DataFrame({"Compound": ["A", "B"], "Flags": [None, "RT shift"]})
    samples = pd.DataFrame({"File": ["1.mzML", "2.mzML"]})
    rules = {"r2_min": 0.99, "qc_tol": 20.0}
    summary = B.summarize(checks).set_index("Check")
    assert summary.loc["Blank contamination", "Review"] == "Not evaluated"
    assert summary.loc["QC / check standard", "Failed"] == 1
    assert summary.loc["Calibration R²", "Evaluated"] == 1
    doc = pdfium.PdfDocument(B.pdf(checks, result, samples, rules, label="<lab & batch>"))
    assert len(doc) == 1
    text = doc[0].get_textpage().get_text_range()
    assert "Not evaluated" in text and "Flagged result rows: 1" in text
    assert "<lab & batch>" in text
    first = B.fingerprint(checks, result, samples, rules)
    assert first != B.fingerprint(checks, result, samples, {"r2_min": 0.98})
    assert first != B.fingerprint(checks, result, samples, rules, audit=[{"action": "integrate"}])
    empty = B.summarize(pd.DataFrame())
    assert (empty.Review == "Not evaluated").all()


def test_empty_validation_editor_and_uploaded_review():
    app = AppTest.from_string("""
from jilfema.modules.method_validation_page import render
render()
""").run(timeout=60)
    assert not app.exception
    assert any("Add a study" in item.value for item in app.info)


if __name__ == "__main__":
    for name, function in list(globals().items()):
        if name.startswith("test_") and inspect.isfunction(function):
            function()
            print("passed:", name)
