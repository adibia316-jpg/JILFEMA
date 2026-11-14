"""Minimal name/mass methods and typed checkbox regression, including real Streamlit editors."""
import sys
from pathlib import Path
from types import SimpleNamespace
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import numpy as np
import pandas as pd
from jilfema.ms import quant as Q
from jilfema.ms.io import Spectrum


def test_checkbox_imports_are_explicit_and_editor_compatible():
    flags=Q.checkbox_values(pd.Series([np.nan,None,pd.NA,'',0.,1.,'False','TRUE','No','Yes','0','1','analyte','ISTD']),'Is internal standard')
    assert flags.dtype==bool and flags.tolist()==[False]*5+[True,False,True,False,True,False,True,False,True]
    for bad in ['untrue','not yes',10.,'1abc',-1.,'maybe']:
        try:Q.checkbox_values(pd.Series([bad]),'Is internal standard')
        except ValueError as exc:assert 'Is internal standard' in str(exc)
        else:raise AssertionError('Invalid flag silently accepted: '+str(bad))
    assert Q.checkbox_values(pd.Series([np.nan]),'Subtract blank',True).tolist()==[True]
    assert Q.method_editor_table(pd.DataFrame(columns=Q.METHOD_COLUMNS))['Is internal standard'].dtype==bool


def test_minimal_method_extracts_peak_without_optional_fields():
    method=Q.prepare_method(pd.DataFrame({'Compound':['Demo analyte'],'m/z':['296,0240']}))
    r=method.iloc[0]
    assert r['m/z']==296.024 and pd.isna(r['RT (min)'])
    assert r['MS level']==1 and r['Tolerance (ppm)']==5 and not r['Is internal standard'] and r['Internal standard']==''
    rt=np.linspace(0,12,601);signal=10000*np.exp(-.5*((rt-10.6)/.08)**2)
    spectra=[Spectrum(np.array([296.024]),np.array([v]),ms_level=1,rt=t,polarity='positive',function=1) for t,v in zip(rt,signal)]
    trace=Q.extract(SimpleNamespace(spectra=spectra,chromatograms=[]),method)
    peaks=Q.peaks({'demo.mzML':trace},method,min_sn=0)
    assert len(peaks)==1 and bool(peaks.iloc[0]['Found']) and peaks.iloc[0]['Area']>0
    assert abs(peaks.iloc[0]['RT']-10.6)<.03
    samples=pd.DataFrame({'File':['demo.mzML'],'Sample name':['Demo'],'Type':['Sample'],'Level':[''],'Dilution factor':[1.]})
    _,results,_=Q.quantify(peaks,samples,method)
    assert results.iloc[0]['Response']>0 and pd.isna(results.iloc[0]['Calculated'])
    for bad in [0.,-1.,'bad']:
        try:Q.prepare_method(pd.DataFrame({'Compound':['Demo'],'m/z':[bad]}))
        except ValueError:pass
        else:raise AssertionError('Invalid mass accepted')


def test_float_checkbox_import_and_optional_columns_in_real_editor():
    from streamlit.testing.v1 import AppTest
    code="""
import streamlit as st,pandas as pd,numpy as np
from jilfema.modules import quant_page as P
P.S=st.session_state
st.session_state.setdefault('qb_method',pd.DataFrame({'Compound':['Demo A','Demo IS'],'m/z':[296.024,300.], 'Is internal standard':[np.nan,1.], 'Adduct':[np.nan,np.nan]}))
method=P._method_box()
if method is not None:st.session_state['accepted_method']=method
"""
    at=AppTest.from_string(code,default_timeout=45).run()
    assert not at.exception and not at.error,(at.exception,at.error)
    assert at.session_state['accepted_method']['Is internal standard'].tolist()==[False,True]
    assert at.multiselect(key='qb_method_visible_optional').value==[]
    at.multiselect(key='qb_method_visible_optional').set_value(['Is internal standard','RT (min)','Tolerance (Da)']).run()
    assert not at.exception and not at.error,(at.exception,at.error)
    assert at.session_state['qb_method']['Is internal standard'].dtype==bool
    # Numeric-looking blank columns in old methods must not break the sample editor either.
    code="""
import streamlit as st,pandas as pd,numpy as np
from jilfema.modules import quant_page as P
P.S=st.session_state
st.session_state.setdefault('qb_method',pd.DataFrame({'Compound':['A','B'],'Is internal standard':['False','True']}))
st.session_state.setdefault('qb_samples',pd.DataFrame({'File':['a.mzML'],'Sample name':['a'],'Type':['Sample'],'Level':[''],'Dilution factor':[1.], 'Internal standard':[''],'Subtract blank':[np.nan]}))
P._sample_box(['a.mzML'])
assert P._is_names()==['B']
"""
    at=AppTest.from_string(code,default_timeout=45).run()
    assert not at.exception and not at.error,(at.exception,at.error)
    assert at.session_state['qb_samples']['Subtract blank'].tolist()==[True]


def test_wrong_rt_fallback_extracts_full_run_and_flags_candidate():
    from jilfema.ms.quant_review import method_changes
    rt=np.linspace(0,12,601);signal=10000*np.exp(-.5*((rt-10.6)/.08)**2)
    source=SimpleNamespace(spectra=[Spectrum(np.array([296.024]),np.array([v]),ms_level=1,rt=t,polarity='positive',function=1) for t,v in zip(rt,signal)],chromatograms=[])
    raw=pd.DataFrame({'Compound':['Demo'],'m/z':[296.024],'RT (min)':[1.],'RT window (min)':[.1]})
    strict=Q.prepare_method(raw);trace=Q.extract(source,strict)
    assert not bool(Q.peaks({'demo.mzML':trace},strict).iloc[0]['Found'])
    raw['Full-run RT fallback']=True;method=Q.prepare_method(raw)
    assert not method_changes(strict,method).empty
    trace=Q.extract(source,method);assert len(trace[('Demo','quant')][0])==601
    pk=Q.peaks({'demo.mzML':trace},method)
    assert bool(pk.iloc[0]['Found']) and bool(pk.iloc[0]['RT fallback used']) and bool(pk.iloc[0]['RT outside expected'])
    assert abs(pk.iloc[0]['RT']-10.6)<.03
    samples=pd.DataFrame({'File':['demo.mzML'],'Sample name':['demo'],'Type':['Sample'],'Level':[''],'Dilution factor':[1.]})
    _,results,_=Q.quantify(pk,samples,method)
    assert 'review identity' in results.iloc[0]['Flags'] and results.iloc[0]['Confirm']=='RT review'
    # Correct expected RT remains preferred; manual boundaries are not overridden.
    method['RT (min)']=10.6
    normal=Q.peaks({'demo.mzML':trace},method,min_sn=0).iloc[0]
    assert bool(normal['Found']) and not bool(normal['RT fallback used']) and not bool(normal['RT outside expected'])
    method['RT (min)']=1.
    manual=Q.peaks({'demo.mzML':trace},method,overrides={('demo.mzML','Demo'):(10.4,10.8)},min_sn=0).iloc[0]
    assert bool(manual['Manual']) and not bool(manual['RT fallback used']) and bool(manual['RT outside expected'])
    # No source signal must stay missing instead of manufacturing a candidate.
    blank={('Demo','quant'):(rt,np.zeros_like(rt))}
    assert not bool(Q.peaks({'demo.mzML':blank},method).iloc[0]['Found'])


if __name__=='__main__':
    for name,fn in list(globals().items()):
        if name.startswith('test_'):fn();print('passed:',name,flush=True)
