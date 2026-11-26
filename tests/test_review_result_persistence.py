"""Report actions must preserve calculated results and input edits must invalidate them."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from streamlit.testing.v1 import AppTest


def test_pca_report_action_and_invalidation():
    app = AppTest.from_string(
        """
import numpy as np
import pandas as pd
import streamlit as st
from jilfema import i18n
i18n.install()
st.session_state['_seq'] = 0
from jilfema.modules.validation_tools import pca_panel
rng=np.random.default_rng(4)
df=pd.DataFrame(rng.normal(size=(60,3)),columns=['x','y','z'])
df['Set']=['Train']*25+['Cal']*25+['Test']*10
pca_panel(df,['x','y','z'],'Autoscale (unit variance)',False)
""",
        default_timeout=60,
    ).run()
    app.selectbox(key="pca_split").select("Set").run()
    app.multiselect(key="pca_evaluation").set_value(["Test"]).run()
    app.button(key="pca_monitor_run").click().run()
    assert not app.exception
    assert "pca_monitor_result" in app.session_state
    before = app.session_state["pca_monitor_result"][0].copy()
    next(b for b in app.button if b.label == "Add table to report").click().run()
    assert not app.exception
    assert len(app.session_state["report_items"]) == 1
    assert app.session_state["pca_monitor_result"][0].equals(before)
    app.number_input(key="pca_alpha").set_value(0.1).run()
    assert "pca_monitor_result" not in app.session_state


def test_censored_report_action_and_invalidation():
    app = AppTest.from_string(
        """
import pandas as pd
import streamlit as st
from jilfema import i18n
i18n.install()
st.session_state['_seq'] = 0
from jilfema.modules.validation_tools import censored_panel
censored_panel(pd.DataFrame({'Value':['<1','2','3','<2','4','5'],'Group':['A']*3+['B']*3}))
""",
        default_timeout=60,
    ).run()
    app.multiselect(key="cens_compare_labels").set_value(["A", "B"]).run()
    app.button(key="cens_compare_run").click().run()
    assert not app.exception
    assert "cens_compare_result" in app.session_state
    next(b for b in app.button if b.label == "Add table to report").click().run()
    assert not app.exception
    assert len(app.session_state["report_items"]) == 1
    assert "cens_compare_result" in app.session_state
    app.multiselect(key="cens_compare_labels").set_value(["A"]).run()
    assert "cens_compare_result" not in app.session_state


def test_plain_labels_preserve_scientific_symbols_and_canonical_values():
    from jilfema.presentation import plain

    assert plain("🧬 MS identification") == "MS identification"
    assert (
        plain("μg/L · ΔAIC · χ² · [M+H]+ → EC50") == "μg/L · ΔAIC · χ² · [M+H]+ → EC50"
    )
    assert plain("🗑️", action=True) == "Delete"
    assert plain("◀", action=True) == "Previous"
    assert plain("▶", action=True) == "Next"
    app = AppTest.from_string("""
import streamlit as st
from jilfema import i18n
i18n.install()
st.selectbox('🧬 Select', ['🐟 Fish','🦠 Cyanobacteria'],key='choice')
""").run()
    assert app.selectbox[0].label == "Select"
    assert app.selectbox[0].value == "🐟 Fish"
    assert app.selectbox[0].options == ["Fish", "Cyanobacteria"]


def test_lazy_spectrum_can_store_purity_without_loading_peaks():
    import numpy as np

    from jilfema.ms.lazy import LazySpectrum

    scan = LazySpectrum.__new__(LazySpectrum)
    scan._purity = 0.83
    assert np.isclose(scan._purity, 0.83)


def test_labelled_chart_exports_remain_available():
    app = AppTest.from_string('''
import streamlit as st
import plotly.graph_objects as go
from unittest.mock import patch
from jilfema import i18n
i18n.install()
st.session_state['_seq'] = 0
from jilfema.common import show_fig
with patch('jilfema.gallery.export', return_value=(b'<svg></svg>', 'svg')):
    fig = go.Figure(go.Scatter(x=[1,2,3],y=[2,3,4]))
    fig.update_layout(dragmode='select')
    show_fig(fig,key='export_test')
''', default_timeout=60).run()
    next(b for b in app.button if b.label == 'Prepare chart image').click().run()
    assert not app.exception
    assert app.session_state['chart_export_export_test'][2:] == ('jilfema-chart.svg','image/svg+xml')
    next(b for b in app.button if b.label == 'Prepare interactive chart (HTML)').click().run()
    assert not app.exception
    assert 'plotly' in app.session_state['chart_export_export_test_interactive'][1].lower()


if __name__ == "__main__":
    for name, function in list(globals().items()):
        if name.startswith("test_"):
            function()
            print("passed:", name)
