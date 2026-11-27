"""Regression checks for existing integration, dose-response and TP evidence workflows."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import numpy as np
from jilfema import ecotox as E
from jilfema.ms import acquisition as A


def rejects(fn, message):
    try:
        fn()
    except ValueError as exc:
        assert message in str(exc), str(exc)
    else:
        raise AssertionError('Invalid inputs accepted')


def test_one_sided_integration_keeps_the_requested_boundary():
    t=np.arange(5.)
    y=np.ones(5)
    assert A.integrate(t,y,lo=2,baseline='none')['Area (×min)']==2
    assert A.integrate(t,y,hi=2,baseline='none')['Area (×min)']==2
    assert A.integrate(t,y,baseline='none')['Area (×min)']==4
    rejects(lambda:A.integrate(t,y,lo=np.nan),'finite')


def test_dose_response_rejects_invalid_counts_and_shapes():
    for affected,total in [([0,2,6],[5,5,5]),([0,-1,4],[5,5,5]),([0,1.5,4],[5,5,5]),([0,1,4],[5,0,5])]:
        rejects(lambda:E.fit_quantal([0,1,2],affected,total),'whole numbers')
    rejects(lambda:E.fit_continuous([1,2],[2]),'matching')
    rejects(lambda:E.fit_continuous([0,0,0,0],[1,2,3,4]),'distinct')
    rejects(lambda:E.fit_quantal([0,0,0],[0,1,2],[5,5,5]),'distinct')
    rejects(lambda:E.fit_quantal([0,0,1,1],[0,0,2,3],[5]*4),'two distinct positive')
    rejects(lambda:E.fit_continuous([0,1,2,3],[100,70,20,0],model='invalid'),'supported')
    rejects(lambda:E.fit_continuous([0,1,2,3,4],[10]*5),'constant')
    rejects(lambda:E.fit_quantal([0,1,2],[0,0,0],[5,5,5]),'not identifiable')
    rejects(lambda:E.fit_quantal([0,1,2],[5,5,5],[5,5,5]),'not identifiable')


def test_negative_endpoint_variance_does_not_become_zero_width_ci():
    f=E.DoseResponseFit('Log-logistic','continuous',[1.,0.,0.,100.],
                        [True,True,False,False],np.diag([0.,-1.,0.,0.]),[0.,1.,2.],[100.,50.,25.],df=10)
    estimate,low,high,se=f.ecx(50)
    assert estimate==1 and np.isnan([low,high,se]).all()
    lo,hi=f.band(np.array([.5,1.,2.]))
    assert np.isnan(lo).all() and np.isnan(hi).all()
    assert np.isnan(f.param_table().loc[1,'SE'])


def test_ecx_editor_and_failed_group_do_not_crash_other_curves():
    from streamlit.testing.v1 import AppTest
    code = """
import numpy as np
import pandas as pd
import streamlit as st
from jilfema.modules.ecotox import dose_response_page
x=np.repeat([0.,.1,.3,1.,3.,10.],3)
y=100/(1+(x/2)**1.5)+np.random.default_rng(1).normal(0,.3,len(x))
df=pd.DataFrame({'Concentration':np.r_[x,[0.,0.,0.,0.]],'Response':np.r_[y,[10.,11.,9.,10.]],'Compound':['Good']*len(x)+['Bad']*4})
st.session_state.setdefault('dr_models',['Log-logistic'])
st.session_state.setdefault('dr_group','Compound')
dose_response_page(df)
"""
    at=AppTest.from_string(code,default_timeout=120).run()
    assert not at.exception, at.exception
    assert any('No fitted curve' in x.value and 'Bad' in x.value for x in at.info)
    at.text_input(key='dr_ecx').set_value('10, unfinished').run()
    assert not at.exception, at.exception
    assert any('numbers separated' in x.value for x in at.warning)
    at.text_input(key='dr_ecx').set_value('10, 50, 50').run()
    assert not at.exception, at.exception
    endpoints=next(item.value for item in at.dataframe if 'Endpoint' in item.value.columns)
    assert len(endpoints)==2 and set(endpoints['Endpoint'])=={'EC10','EC50'}


if __name__=='__main__':
    for name,fn in list(globals().items()):
        if name.startswith('test_'):
            fn()
            print('passed:',name,flush=True)
