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


def test_quan_tolerance_switch_clears_override_and_preserves_other_targets():
    raw=pd.DataFrame({'Compound':['A','B'],'m/z':[200.,300.],
                      'Tolerance (ppm)':pd.Series(['5','10'],dtype='string'),
                      'Tolerance (Da)':pd.Series(['',''],dtype='string')})
    changed=Q.set_mass_tolerance(raw,'A',.02,'Da')
    assert float(changed.loc[0,'Tolerance (Da)'])==.02
    assert abs(float(changed.loc[0,'Tolerance (ppm)'])-100)<1e-10
    assert float(changed.loc[1,'Tolerance (ppm)'])==10 and pd.isna(changed.loc[1,'Tolerance (Da)'])
    ppm=Q.set_mass_tolerance(changed,'A',5,'ppm')
    assert pd.isna(ppm.loc[0,'Tolerance (Da)']) and ppm.loc[0,'Tolerance (ppm)']==5
    assert raw.loc[0,'Tolerance (Da)']==''
    for value,unit in [(0,'Da'),(-1,'ppm'),(float('inf'),'Da'),(1,'unknown')]:
        try:Q.set_mass_tolerance(raw,'A',value,unit)
        except ValueError:pass
        else:raise AssertionError('Invalid tolerance accepted')


def test_quan_peak_tolerance_editor_reextracts_and_keeps_saved_traces_honest():
    from streamlit.testing.v1 import AppTest
    from jilfema.modules import quant_page as P
    code="""
import streamlit as st,numpy as np,pandas as pd
from types import SimpleNamespace
from jilfema.ms import quant as Q
from jilfema.ms.io import Spectrum
from jilfema.modules import quant_page as P
P.S=st.session_state
st.session_state.setdefault('qb_method',pd.DataFrame({'Compound':['Demo'],'m/z':[200.]}))
if 'qb_sources' not in st.session_state and not st.session_state.get('offline_demo'):
 st.session_state['qb_sources']={'demo.mzML':SimpleNamespace(spectra=[Spectrum(np.array([200.,200.008]),np.array([10.,50.]),ms_level=1,rt=t,polarity='positive',function=1) for t in np.linspace(0,1,11)],chromatograms=[])}
st.session_state.setdefault('qb_samples',pd.DataFrame({'File':['demo.mzML'],'Type':['Sample']}))
st.session_state.setdefault('qb_meth_used',Q.prepare_method(st.session_state['qb_method']))
P._quan_tolerance_box('Demo',st.session_state['qb_meth_used'].iloc[0],'test')
"""
    at=AppTest.from_string(code,default_timeout=45).run();assert not at.exception,at.exception
    at.selectbox[0].set_value('Da').run()
    at.number_input[0].set_value(.02).run()
    at.button(key='qb_qtol_test_Demo_reprocess').click().run();assert not at.exception,at.exception
    assert np.allclose(at.session_state['qb_xics']['demo.mzML'][('Demo','quant')][1],60.)
    assert at.session_state['qb_method'].loc[0,'Tolerance (Da)']==.02
    at.selectbox[0].set_value('ppm').run()
    at.number_input[0].set_value(5.).run()
    at.button(key='qb_qtol_test_Demo_apply').click().run();assert not at.exception,at.exception
    assert pd.isna(at.session_state['qb_method'].loc[0,'Tolerance (Da)'])
    assert at.session_state['qb_meth_used'].loc[0,'Tolerance (Da)']==.02
    assert np.allclose(at.session_state['qb_xics']['demo.mzML'][('Demo','quant')][1],60.)
    # Stored traces are not presented as if re-extracted when only the method was edited.
    assert P._needs_reprocess(at.session_state['qb_meth_used'],Q.prepare_method(at.session_state['qb_method']))
    at.session_state['offline_demo']=True;del at.session_state['qb_sources'];at.run()
    assert at.button(key='qb_qtol_test_Demo_reprocess').disabled
    assert not at.button(key='qb_qtol_test_Demo_apply').disabled


def test_quan_zoom_uses_actual_peak_and_original_scan_support():
    from unittest.mock import patch
    from jilfema.ms.quant_review import peak_view_range,peak_scan_support
    from jilfema.modules import quant_page as P
    rt=np.linspace(0,17,1701);y=100*np.exp(-.5*((rt-7.98)/.04)**2)
    y[100]=1e6  # Unrelated, intense signal elsewhere must not flatten the zoomed peak.
    row={'Found':True,'RT':7.98,'Start':7.85,'End':8.1,'Area':673.4,'Manual':False}
    limits=peak_view_range(rt,row,expected_rt=1.,window=.2)
    assert limits[0]<7.85 and limits[1]>8.1 and limits[1]-limits[0]<1
    with patch.object(P,'S',{'qb_xics':{'demo':{('A','quant'):(rt,y)}}}):
        zoom=P._dr_peak_fig('A','demo',row,237.102239,view='Peak zoom',expected_rt=1.)
        full=P._dr_peak_fig('A','demo',row,237.102239,view='Full run')
    assert len(zoom.data[0].x)<len(full.data[0].x)==len(rt)
    assert max(zoom.data[0].y)<=100.1 and max(full.data[0].y)==1e6
    assert '237.102239' in zoom.layout.title.text
    assert zoom.layout.xaxis.range[0]<row['RT']<zoom.layout.xaxis.range[1]
    np.testing.assert_array_equal(y[np.isin(rt,zoom.data[0].x)],zoom.data[0].y)
    support=peak_scan_support([7.9,7.98,8.05],[0,343.2,0],row)
    assert support=={'Scans':3,'With signal':1}
    assert peak_view_range([],row) is None
    assert peak_scan_support(rt,y,{'Found':False}) is None
    assert peak_view_range(rt,{'Found':False},expected_rt=2.,window=.3)==(1.7,2.3)


if __name__=='__main__':
    for name,fn in list(globals().items()):
        if name.startswith('test_'):fn();print('passed:',name,flush=True)
