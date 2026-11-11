"""Peak detection diagnostics, scale independence and weak-ion extraction precision."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import numpy as np
import pandas as pd
from jilfema.ms import quant as Q
from jilfema.ms.io import Run, Spectrum


def method():
    return Q.prepare_method(pd.DataFrame({'Compound':['A'],'m/z':[200.], 'RT (min)':[1.],
                                         'RT window (min)':[.2]}))


def test_weak_and_strong_identical_shapes_have_consistent_area_and_detection():
    m=method()
    t=np.array([.9,1.,1.1])
    areas=[]
    for amplitude in (1e-5,1.,1e6):
        pk=Q.peaks({'S':{('A','quant'):(t,np.array([0.,amplitude,0.]))}},m,smooth=1)
        assert pk.Found.iloc[0]
        assert 'S/N unavailable' in pk['Detection status'].iloc[0]
        assert np.isnan(pk['S/N'].iloc[0])
        areas.append(pk.Area.iloc[0]/amplitude)
    np.testing.assert_allclose(areas,[6.,6.,6.],rtol=1e-12)


def test_missed_peak_reasons_and_threshold_keep_measured_area():
    m=method()
    t=np.linspace(0,2,201)
    noise=.05*np.sin(np.arange(len(t))*2.2)
    y=1+noise+.1*np.exp(-.5*((t-1)/.04)**2)
    x={'empty':{},'zero':{('A','quant'):(t,np.zeros(len(t)))},
       'outside':{('A','quant'):(np.array([3.,4.,5.]),np.array([0.,10.,0.]))},
       'weak':{('A','quant'):(t,y)}}
    pk=Q.peaks(x,m,smooth=1,min_sn=100).set_index('File')
    assert 'No extracted trace' in pk.loc['empty','Detection status']
    assert 'No positive XIC' in pk.loc['zero','Detection status']
    assert 'RT window' in pk.loc['outside','Detection status']
    assert pk.loc['weak','Detection status']=='Below minimum S/N'
    assert not pk.loc['weak','Found'] and pk.loc['weak','Area']>0


def test_weak_mass_window_after_intense_ion_is_not_cancelled():
    run=Run('synthetic',[Spectrum(mz=np.array([100.,200.]),intensity=np.array([1e20,.125]),
                                rt=1.,ms_level=1)],'synthetic')
    trace=Q.extract(run,method())
    np.testing.assert_allclose(trace[('A','quant')][1],[.125],rtol=0,atol=0)
    np.testing.assert_allclose(trace[('A','mz')][1],[200.],rtol=0,atol=0)


def test_rt_setting_changes_recompute_cached_peak():
    from jilfema.modules import quant_page as P
    original=P.S
    try:
        m=method();t=np.linspace(0,3,301)
        y=10*np.exp(-.5*((t-1)/.04)**2)+30*np.exp(-.5*((t-2)/.04)**2)
        P.S={'qb_xics':{'S':{('A','quant'):(t,y)}}}
        samples=pd.DataFrame({'File':['S']})
        first=P._peak_table(m,samples,1,0)
        m.loc[0,'RT (min)']=2.
        second=P._peak_table(m,samples,1,0)
        assert abs(first.RT.iloc[0]-1)<.02 and abs(second.RT.iloc[0]-2)<.02
    finally:
        P.S=original


def test_extraction_settings_invalidate_stored_traces():
    from jilfema.modules.quant_page import _needs_reprocess
    m=method()
    for col,val in [('m/z',200.00001),('Function',3.),('MS level',2),('Qualifier m/z',150.),
                    ('Precursor m/z',300.),('Q1 (MRM/SIR)',200.),('More qualifier m/z','100;120')]:
        changed=m.copy();changed.loc[0,col]=val
        assert _needs_reprocess(m,changed),col
    same=m.copy();same.loc[0,'RT (min)']=1.1
    assert not _needs_reprocess(m,same)
    same.loc[0,'RT (min)']=np.nan
    assert _needs_reprocess(m,same)


def test_diagnostics_survive_quantification_and_review_table():
    from jilfema.modules import quant_page as P
    m=method();t=np.linspace(0,2,201)
    x={'S':{('A','quant'):(t,np.zeros(len(t)))}}
    samples=pd.DataFrame({'File':['S'],'Sample name':['S'],'Type':['Sample'],
                          'Level':[np.nan],'Dilution factor':[1.]})
    pk=Q.peaks(x,m)
    _,res,_=Q.quantify(pk,samples,m)
    table=P._dr_table(res,'A')
    assert 'No positive XIC' in table['Detection status'].iloc[0]
    assert table['Trace points'].iloc[0]==201


if __name__=='__main__':
    for name,fn in list(globals().items()):
        if name.startswith('test_'):
            fn();print('passed:',name)
