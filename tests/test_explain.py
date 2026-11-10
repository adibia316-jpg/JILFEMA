"""Checks of "Explain this result" (built-in summaries and what is given to the AI). Run with:
python tests/test_explain.py"""

import os
import sys
import warnings

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from jilfema import batch as B  # noqa: E402
from jilfema import explain as X  # noqa: E402

warnings.filterwarnings("ignore")


def test_builtin_summary_reads_the_key_numbers():
    t, _ = B.dose_response(B.example_dose_response(), "Compound", "Conc_ug_L", "Inhibition_pct", ecx=(50,),
                           limits="2 parameters: % effect from 0 to 100")
    s = X.builtin("table", t)
    assert "EC50 95 % intervals" in s and "Diuron: EC50" in s and "no evidence that the model fits badly" in s
    tests = pd.DataFrame({"Term": ["A", "B", "C"], "Estimate": [1.0, -0.2, 0.3], "CI low": [0.5, -0.6, -0.1],
                          "CI high": [1.5, 0.2, 0.7], "p-value": [0.001, 0.3, 0.12]})
    s = X.builtin("table", tests)
    assert "1 of 3 below 0.05 (A)" in s and "include 0" in s and "B, C" in s
    assert "upper/lower ratio" not in s  # ratios are only given for positive quantities (ECx, concentrations)


def test_what_the_ai_is_given():
    df = pd.DataFrame({"Analyte": ["x"] * 40, "Concentration": range(40)})
    d = X.describe("table", df)
    assert "Table with 40 rows" in d and "15 more rows" in d and "median" in d
    m = X.messages("table", df, "Quantified samples", "Calibration & validation",
                   {"rp_m": 3, "ce_chart_1_x": "hidden"}, "check sample 7")
    sys_msg = m[0]["content"]
    assert "use ONLY the numbers in the RESULT" in sys_msg and "rp_m = 3" in sys_msg and "ce_chart" not in sys_msg
    assert "check sample 7" in sys_msg and m[1]["content"].startswith("Explain this result")


def test_fingerprint_is_cheap_and_changes_with_content():
    a = pd.DataFrame({"x": [1.0, 2.0]})
    assert X.content_hash("table", a) == X.content_hash("table", a.copy())
    assert X.content_hash("table", a) != X.content_hash("table", a.assign(x=[1.0, 2.5]))
    from jilfema import help_demos as D
    f = D.batch_curves()
    h = X.content_hash("figure", f)
    f.update_layout(title="other")
    assert X.content_hash("figure", f) != h


if __name__ == "__main__":
    for name, fn in list(globals().items()):
        if name.startswith("test_"):
            fn()
            print("passed:", name)
