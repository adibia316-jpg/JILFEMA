"""Workflow navigation, chemistry shortcuts and selected multivariate view smoke checks."""
import sys
import io
from pathlib import Path
import numpy as np
import pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from streamlit.testing.v1 import AppTest
from jilfema.common import read_table


def test_workflow_shortcuts_and_views():
    at = AppTest.from_file(str(Path(__file__).resolve().parents[1] / 'app.py'), default_timeout=60).run()
    assert not at.exception
    at.button(key='start_Target analysis').click().run()
    assert at.radio(key='nav_page').value == '🧬 MS identification'
    assert at.selectbox(key='ms_function').value.startswith('📊 Quantitation batch')
    at.selectbox(key='nav_workflow').select('Start & data').run()
    next(b for b in at.button if b.label == 'Cyanobacteria ecotoxicity · OECD 201').click().run()
    assert at.selectbox(key='et_function').value == '🦠 Algae & cyanobacteria growth (OECD 201)'
    assert not at.exception
    at.session_state['df'] = pd.DataFrame({'Concentration':[1.0]*8, 'Replicate':[1]*4+[2]*4,
                                           'Time':[0,1,2,3]*2, 'Biomass':[1,3,9,27]*2})
    at.session_state['data_version'] = 1
    at.run()
    assert any('zero-concentration control' in e.value for e in at.error)
    assert not at.exception
    at.selectbox(key='nav_workflow').select('Statistics & modelling').run()
    at.session_state['df'] = pd.DataFrame(np.random.default_rng(8).uniform(1,20,(16,4)), columns=['A','B','C','Y'])
    at.session_state['data_version'] = 1
    at.radio(key='nav_page').set_value('🔬 Multivariate (PCA, HCA, PLS)').run()
    assert not at.exception
    for view in ['Clustering & heatmap', 'PLS regression', 'PCA']:
        at.segmented_control(key='mv_view').set_value(view).run()
        assert not at.exception, (view, [e.message for e in at.exception])
    at.selectbox(key='nav_workflow').select('Help & guidance').run()
    assert at.radio(key='nav_page').value == '❓ Help'
    assert not at.exception


def test_excel_sheet_selection():
    data = io.BytesIO()
    with pd.ExcelWriter(data, engine='openpyxl') as writer:
        pd.DataFrame({'Signal':[10]}).to_excel(writer, sheet_name='Standards', index=False)
        pd.DataFrame({'Signal':[25]}).to_excel(writer, sheet_name='Samples', index=False)
    data.name = 'batch.xlsx'
    assert read_table(data, 'Standards').Signal.iloc[0] == 10
    data.seek(0)
    assert read_table(data, 'Samples').Signal.iloc[0] == 25


if __name__ == '__main__':
    for name, fn in list(globals().items()):
        if name.startswith('test_'):
            fn()
            print('passed:', name)
