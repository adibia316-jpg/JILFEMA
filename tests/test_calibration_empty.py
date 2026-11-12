"""The calibration review must remain usable without nominated standards."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import numpy as np
import pandas as pd
from jilfema.modules import quant_page as P


def test_calibration_without_usable_standards():
    original=P.S
    try:
        P.S={}
        base={"Compound":"A","File":"S1","Type":"Sample","Nominal":np.nan,
              "Response":100.,"Sample name":"Sample 1","IS response":np.nan,
              "IS used":"","Calculated":np.nan,"Found":True}
        cases=[pd.DataFrame([base]),
               pd.DataFrame([dict(base,Type="Standard")]),
               pd.DataFrame([base]).iloc[:0],
               pd.DataFrame([dict(base,**{"IS used":"IS1","Type":"Standard","Nominal":1.})])]
        for res in cases:
            fig=P.calibration_fig("A",None,res,is_used="",highlight="S1")
            assert any("No usable standards" in a.text for a in fig.layout.annotations)
            assert len(fig.data[0].x)==0
            assert not any(t.name=="Fit" for t in fig.data)
        # The neighbouring model/weighting comparison used the same empty-mask pattern.
        P._weighting_table("A",pd.DataFrame([base]),"")
    finally:
        P.S=original


def test_standard_exclusion_keeps_points_in_the_correct_trace():
    original=P.S
    try:
        P.S={"qb_excl":{("Std2","A")}}
        res=pd.DataFrame([{"Compound":"A","File":f,"Type":"Standard","Nominal":x,
                           "Response":x*100.,"Sample name":f,"IS response":np.nan,"Calculated":x}
                          for f,x in [("Std1",1.),("Std2",2.)]])
        fig=P.calibration_fig("A",None,res)
        assert list(fig.data[0].x)==[1.]
        assert list(fig.data[1].x)==[2.]
        P.S["qb_excl"]={("Std1","A"),("Std2","A")}
        fig=P.calibration_fig("A",None,res)
        assert len(fig.data[0].x)==0 and len(fig.data[1].x)==2
        assert any("No usable standards" in a.text for a in fig.layout.annotations)
    finally:
        P.S=original


def test_calibration_summary_for_small_and_changed_batches():
    from streamlit.testing.v1 import AppTest
    source = """
import pandas as pd
import numpy as np
import streamlit as st
from jilfema.modules import quant_page as P
P.S=st.session_state
P.show_fig=lambda fig, **kw: st.write('drawn '+str(len(fig.data)))
n=st.session_state.get('test_count',0)
cs=[f'A{i}' for i in range(n)]
cal=pd.DataFrame({'Compound':cs,'Role':['Analyte']*n})
res=pd.DataFrame([{'Compound':c,'File':'S1','Type':'Sample','Nominal':np.nan,
                  'Response':100.,'Sample name':'S1','IS response':np.nan,
                  'IS used':'','Calculated':np.nan} for c in cs],
                 columns=['Compound','File','Type','Nominal','Response','Sample name',
                          'IS response','IS used','Calculated'])
P.calibration_summary(cal,res,{},cs)
"""
    at=AppTest.from_string(source,default_timeout=30)
    for count in (0,1,5,6,21,6,1,0):
        at.session_state['test_count']=count
        if count==21:
            at.session_state['qb_cal_n']=20
        at.run()
        assert not at.exception, str(at.exception)
        assert len(at.slider)==(1 if count>5 else 0)
        if count>5:
            assert 1<=at.slider[0].value<=count


def test_internal_standard_stability_numeric_and_empty_string_mapping():
    from jilfema.ms import quant as Q
    method=pd.DataFrame({'Compound':['IS1'],'Is internal standard':[True]})
    def results(names,types,values):
        n=len(names)
        return pd.DataFrame({'Compound':pd.Series(names,dtype='string[pyarrow]'),
                             'Type':types,'Raw response':values,'File':[str(i) for i in range(n)],
                             'Sample name':['s']*n,'RT':[1.]*n,'Flags':['']*n})
    no_is=results(['A'],['Sample'],[100.])
    out=Q.is_stability(no_is,method)
    assert out.empty and pd.api.types.is_float_dtype(out['% of standards'])
    no_stds=results(['IS1'],['Sample'],[100.])
    assert Q.is_stability(no_stds,method)['% of standards'].isna().all()
    r=results(['IS1']*4,['Standard','Standard','Sample','Sample'],['100','200','75','bad'])
    out=Q.is_stability(r,method)
    np.testing.assert_allclose(out['% of standards'][:3],[200/3,400/3,50.])
    assert np.isnan(out['% of standards'].iloc[3])
    for v in (0.,np.inf,np.nan):
        r=results(['IS1','IS1'],['Standard','Sample'],[v,50.])
        assert Q.is_stability(r,method)['% of standards'].isna().all()


if __name__=="__main__":
    for name,fn in list(globals().items()):
        if name.startswith("test_"):
            fn();print("passed:",name)
