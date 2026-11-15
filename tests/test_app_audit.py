"""Independent edge cases from the combined application review."""
import io, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import numpy as np
import pandas as pd
from jilfema.common import read_table
from jilfema.modules import kinetics as K, calibration as C, descriptive as D, tests as H
from streamlit.testing.v1 import AppTest


def test_mixed_decimal_import_and_excel_header():
    file=io.BytesIO(b'Compound;Count;Value\nA;1;0,25\nB;2;1,50\n');file.name='mixed.csv'
    data=read_table(file)
    np.testing.assert_allclose(data.Value,[.25,1.5]);assert data.Count.tolist()==[1,2]
    file=io.BytesIO()
    with pd.ExcelWriter(file) as writer:
        pd.DataFrame({'Compound':['A'],'Value':[.5]}).to_excel(writer,sheet_name='Evidence',index=False,startrow=2)
    file.name='evidence.xlsx';file.seek(0)
    assert read_table(file,'Evidence',header=2).Compound.tolist()==['A']


def test_consecutive_kinetics_equal_rate_limit():
    t=np.linspace(0,10,40);k=.3;a0=10;f=.8
    expected=f*k*a0*t*np.exp(-k*t)
    for other in [k,k+1e-12,k-1e-12]:
        out=K.parent_tp(np.r_[t,t],a0,k,other,f)
        np.testing.assert_allclose(out[len(t):],expected,atol=1e-10,rtol=1e-10)
    assert not K.valid_data(pd.DataFrame({'t':[0,1,np.inf],'c':[1,2,3]}))
    assert np.isnan(K.r2(np.ones(3),np.ones(3)))


def test_calibration_inverse_and_invalid_inputs():
    y=np.array([1.,2.,3.]);np.testing.assert_allclose(C.inverse(y,[0.,2.,1e-18],'Quadratic',False),y/2)
    for x,signal,weight in [([0,1,2],[1,1,1],'None'),([0,1],[1,2],'None'),([0,1,2],[1,-2,3],'1/y')]:
        try:C.fit(np.array(x,float),np.array(signal,float),'Linear',weight,False)
        except ValueError:pass
        else:raise AssertionError('Invalid calibration accepted')
    assert np.isnan(D.summarize(pd.Series([1.,1.,1.]),.95)['Shapiro-Wilk p'])
    try:H.grubbs([1,1,1],.05)
    except ValueError:pass
    else:raise AssertionError('Constant Grubbs data accepted')


def test_regression_and_kinetics_ui_guards():
    code="""import streamlit as st, pandas as pd, numpy as np
from jilfema.modules import regression,kinetics
regression.render(pd.DataFrame({'x':[0.,1.,np.nan], 'y':[np.nan,2.,3.]}))
kinetics.render(pd.DataFrame({'Time':[0.,1.,2.], 'Parent':[np.nan]*3}))
"""
    at=AppTest.from_string(code,default_timeout=30).run()
    assert not at.exception,[e.message for e in at.exception]
    assert at.warning


def test_report_draft_and_stale_downloads():
    from unittest.mock import patch
    code="""import streamlit as st, pandas as pd
from jilfema import report
from jilfema.modules.report_page import render
if not report.items(): report.add('table','Synthetic table',pd.DataFrame({'Compound':['Demo'],'EC50':[1.]}))
st.session_state.setdefault('df',pd.DataFrame({'Value':[1.]}))
render(st.session_state['df'])
"""
    at=AppTest.from_string(code,default_timeout=45).run()
    assert not at.exception,[e.message for e in at.exception]
    assert any(e.label=='Review draft before building files' for e in at.expander)
    from jilfema import report
    with patch.object(report,'build_docx',return_value=b'docx'), patch.object(report,'build_pdf',return_value=b'pdf'), patch.object(report,'build_excel',return_value=b'excel'), patch('jilfema.modules.report_page._pdf_pages',return_value=None):
        next(b for b in at.button if 'Build report files' in b.label).click().run()
        assert not at.exception,[e.message for e in at.exception]
        assert at.session_state['built']['docx']==b'docx'
        at.session_state['df']=pd.DataFrame({'Value':[2.]})
        at.run()
        assert any('changed since the files were built' in c.value for c in at.caption)
        at.text_input(key='rep_title').set_value('Changed title').run()
        assert not at.exception
        assert any('changed since the files were built' in c.value for c in at.caption)


if __name__=='__main__':
    for name,fn in list(globals().items()):
        if name.startswith('test_'):fn();print('passed:',name)
