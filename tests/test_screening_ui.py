"""TP handoff to the production suspect-annotation UI and target review filters."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from streamlit.testing.v1 import AppTest


def test_tp_to_annotation_handoff_ui():
    source='''
import numpy as np
import pandas as pd
import streamlit as st
from jilfema.modules import ms_tp, nontarget_page as N
page=st.radio('View',['TPs','Annotation'],key='demo_page')
table=pd.DataFrame({'ID':['Parent','TP1'],'Known as':['Parent standard',''],
                    'Formula':['C10H10','C10H10O'],'Monoisotopic mass':[130.078250,146.073165],
                    'Generation':[0,1],'Likelihood':[1.,.4]})
if page=='TPs':
 ms_tp._screen_ui(table,['[M+H]+'])
else:
 feats=pd.DataFrame({'mz':[147.0804414666],'rt':[4.2],'s':[100.]},index=['F1'])
 N.annotation_tab(feats,pd.Series(True,index=feats.index),['s'],None,'positive')
'''
    at=AppTest.from_string(source,default_timeout=60).run()
    at.button(key='tp_to_annotation').click().run()
    assert not at.exception and len(at.session_state['tp_annotation_suspects'])==2
    at.radio(key='demo_page').set_value('Annotation').run()
    at.multiselect(key='nt_ann_dbs').set_value([])
    at.checkbox(key='nt_ann_tp').set_value(True).run()
    at.button(key='nt_ann_go').click().run()
    assert not at.exception,str(at.exception)
    ann=at.session_state['nt_ann']
    assert len(ann) and ann['Candidate origin'].str.contains('Predicted').all()
    assert ann.Level.str.startswith('5').all()
    at.number_input(key='nt_ann_ppm').set_value(10.).run()
    assert not at.exception
    assert any('settings or candidate lists changed' in x.value for x in at.info)


def test_target_review_filter_ui():
    at=AppTest.from_file(str(Path(__file__).resolve().parents[1]/'app.py'),default_timeout=180).run()
    at.selectbox(key='nav_workflow').select('MS · targets & screening').run()
    at.radio(key='ms_step').set_value('2 · Quantify target compounds').run()
    opts=at.radio(key='qb_src').options
    at.radio(key='qb_src').set_value(next(o for o in opts if 'imulated' in o and 'MRM' not in o)).run()
    at.button(key='qb_example').click().run()
    at.button(key='qb_go').click().run()
    assert not at.exception,str(at.exception)
    for choice in ['Needs review','Not found','Manual integrations','All results']:
        at.selectbox(key='qb_dr_review_filter').set_value(choice).run()
        assert not at.exception,str(at.exception)


if __name__=='__main__':
    for name,fn in list(globals().items()):
        if name.startswith('test_'):
            fn();print('passed:',name,flush=True)
