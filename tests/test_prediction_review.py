"""Independent prediction comparisons must never score measured overrides as predictions."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import numpy as np
import pandas as pd

from jilfema import ecopredict as E
from jilfema import prediction_review as R
from jilfema.ms import props as P


def test_comparison_recomputes_without_measured_override():
    row = P.finish(P.properties("Benzene", "c1ccccc1", 7, libraries=[]), 7)
    independent = E.predict(row)["Fish 96 h LC50 (mg/L)"]
    row["Fish 96 h LC50 measured (mg/L)"] = independent / 10
    before = dict(row)
    records, pairs, errors = R.review(pd.DataFrame([row]))
    assert errors.empty and len(records) == 3 and len(pairs) == 1
    assert row == before
    assert np.isclose(pairs.iloc[0]["Independent prediction (mg/L)"], independent)
    assert np.isclose(pairs.iloc[0]["Log10 prediction/measured"], 1)
    assert np.isclose(pairs.iloc[0]["Absolute fold difference"], 10)
    summary = R.agreement(pairs).iloc[0]
    assert summary["Exact pairs"] == 1
    assert np.isclose(summary["RMSE (log10 units)"], 1)
    assert records.iloc[0]["Displayed endpoint basis"] == "Experimental value used"


def test_context_warnings_and_qualified_values():
    row = P.finish(P.properties("Example", "CC(=O)O.[Na+]", 7, libraries=[]), 7)
    row["Category/Use"] = "antibiotic"
    row["Fish 96 h LC50 measured (mg/L)"] = "<1"
    records, pairs, errors = R.review(pd.DataFrame([row]))
    assert errors.empty and pairs.empty
    assert records.Reasons.str.contains("specific biological activity").all()
    assert records.Reasons.str.contains("disconnected fragments").all()
    assert records.Uncertainty.str.contains("Not quantified").all()
    assert not records["Assumption review"].str.contains("validated domain").any()
    assert R.agreement(pairs).empty


def test_panel_runs_and_exports_review_without_external_requests():
    from streamlit.testing.v1 import AppTest

    app = AppTest.from_string(
        """
import streamlit as st
import pandas as pd
from jilfema import i18n
i18n.install()
st.session_state['_seq']=0
from jilfema.ms import props as P
from jilfema.modules.prediction_review_page import render
row=P.finish(P.properties('Benzene','c1ccccc1',7,libraries=[]),7)
row['Fish 96 h LC50 measured (mg/L)']=1.
render(pd.DataFrame([row]))
""",
        default_timeout=60,
    ).run()
    app.checkbox(key="ep_review_predictions").set_value(True).run()
    assert not app.exception
    assert len(app.dataframe) >= 2


if __name__ == "__main__":
    for name, function in list(globals().items()):
        if name.startswith("test_"):
            function()
            print("passed:", name)
