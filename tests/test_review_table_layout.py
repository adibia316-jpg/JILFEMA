# Copyright (c) 2026 Adibia .U. Nathan. All rights reserved.
"""Review layouts retain injection identity, values and editor data across views."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import pandas as pd
from streamlit.testing.v1 import AppTest


def test_review_columns_keep_identity():
    from jilfema.modules.quant_page import _review_columns
    data = pd.DataFrame({'▶': [True, False], 'Filename': ['a', 'b'],
                         'Sample name': ['repeat', 'repeat'], 'Concentration': [1., 2.],
                         'Flags': ['', 'review'], 'Excluded': [False, True]})
    original = data.copy(deep=True)
    assert 'Filename' in _review_columns(data, 'Essential')
    assert 'Excluded' in _review_columns(data, 'Calibration')
    assert _review_columns(data, 'All columns') == list(data)
    pd.testing.assert_frame_equal(data, original)


def test_display_switch_preserves_results():
    root = Path(__file__).resolve().parents[1]
    script = f'''
import sys
sys.path.insert(0, {str(root)!r})
import streamlit as st
from jilfema.ms import quant as Q
from jilfema.modules import quant_page as P
S=st.session_state
S['_seq']=0
if 'demo' not in S:
    runs,samples,raw,_=Q.simulate_batch(n_samples=2,n_compounds=2)
    meth=Q.prepare_method(raw)
    xics,_=Q.extract_many(runs,meth)
    pk=Q.peaks(xics,meth,samples)
    cal,res,fits=Q.quantify(pk,samples,meth)
    S['demo']=(meth,cal,res,fits)
    S['qb_dr_cmp']=meth['Compound'].iloc[0]
    S['qb_dr_ver']=0
    S.update(qb_sources=runs,qb_xics=xics,qb_method=raw,qb_meth_used=meth,qb_samples=samples)
meth,cal,res,fits=S['demo']
P.data_review(meth,cal,res,fits,list(meth.loc[~meth['Is internal standard'],'Compound']))
'''
    at = AppTest.from_string(script, default_timeout=120).run()
    assert not at.exception, at.exception
    original = at.session_state['demo'][2].copy(deep=True)
    for view in ('Calibration', 'Peak and IS', 'Blank correction', 'All columns', 'Custom', 'Essential'):
        at.selectbox(key='qb_dr_table_view').select(view).run()
        assert not at.exception, at.exception
        pd.testing.assert_frame_equal(at.session_state['demo'][2], original)
    # Failed correction must still expose the raw result and reason for review.
    from unittest.mock import patch
    from jilfema.modules import quant_page as QP
    raw = original[original['Compound'] == original['Compound'].iloc[0]].reset_index(drop=True).copy()
    raw['Before blank'] = 1.25
    raw['Blank subtracted'] = float('nan')
    raw['Blank correction status'] = 'unavailable: blank missing'
    with patch.object(QP, 'S', {}):
        review = QP._dr_table(raw, raw['Compound'].iloc[0])
    assert review['Before blank'].eq(1.25).all()
    assert review['Blank correction status'].eq('unavailable: blank missing').all()
    # The editor retains hidden fields needed for edits and injection selection.
    table = next(x.value for x in at.dataframe if 'Filename' in x.value and '▶' in x.value)
    assert {'Filename', 'ISTD', 'Excluded', 'Level', 'Sample type'}.issubset(table.columns)
    compound = at.session_state['qb_dr_cmp']
    sample_index = next(i for i, kind in enumerate(table['Sample type']) if kind == 'Sample')
    key = f"qb_dr_tab_{compound}_{at.session_state['qb_dr_ver']}"
    at.session_state[key] = {'edited_rows': {sample_index: {'▶': True}}, 'added_rows': [], 'deleted_rows': []}
    at.run()
    assert not at.exception, at.exception
    assert at.session_state['qb_dr_file'] == table.iloc[sample_index]['Filename']
    at.selectbox(key='qb_dr_table_view').select('Calibration').run()
    standard_index = next(i for i, kind in enumerate(table['Sample type']) if kind == 'Standard')
    key = f"qb_dr_tab_{compound}_{at.session_state['qb_dr_ver']}"
    at.session_state[key] = {'edited_rows': {standard_index: {'Excluded': True}}, 'added_rows': [], 'deleted_rows': []}
    at.run()
    assert not at.exception, at.exception
    assert (table.iloc[standard_index]['Filename'], compound) in at.session_state['qb_excl']


if __name__ == '__main__':
    test_review_columns_keep_identity()
    test_display_switch_preserves_results()
    print('passed: identity and values retained across six review layouts')
