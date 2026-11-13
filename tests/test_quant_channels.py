"""Opposite-polarity injections and extraction invalidation regressions."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import numpy as np
import pandas as pd
from types import SimpleNamespace
from jilfema.ms import quant as Q
from jilfema.ms.io import Spectrum
from jilfema.ms.quant_review import method_changes


def test_channels():
    scans=[Spectrum(np.array([200.]),np.array([v]),ms_level=1,rt=1.,polarity=p,function=f)
           for p,v,f in [('positive',10,1),('negative',90,3),('',500,1)]]
    m=Q.prepare_method(pd.DataFrame({'Compound':['P','N','U'],'m/z':[200.]*3,
                                    'Adduct':['[M+H]+','[M-H]-','[M+H]+'],
                                    'Polarity':['From adduct','From adduct','Positive']}))
    x=Q.extract(SimpleNamespace(spectra=scans,chromatograms=[]),m)
    for name,value in [('P',10),('N',90),('U',10)]:
        np.testing.assert_allclose(x[(name,'quant')][1],[value])
    fallback=Q.extract(SimpleNamespace(spectra=scans[2:],chromatograms=[]),m)
    np.testing.assert_allclose(fallback[('P','quant')][1],[500])
    assert len(fallback[('U','quant')][1])==0


def test_stored_transition_channels():
    from jilfema.ms.io import Chromatogram
    chroms=[Chromatogram('p','MRM',[1.],[10.],q1=200.,q3=100.,polarity='positive'),
            Chromatogram('n','MRM',[1.],[90.],q1=200.,q3=100.,polarity='negative')]
    m=Q.prepare_method(pd.DataFrame({'Compound':['P','N'],'Q1 (MRM/SIR)':[200.]*2,
                                    'Q3 (MRM)':[100.]*2,'Polarity':['Positive','Negative']}))
    out=Q.extract(SimpleNamespace(spectra=[],chromatograms=chroms),m)
    np.testing.assert_allclose(out[('P','quant')][1],[10.])
    np.testing.assert_allclose(out[('N','quant')][1],[90.])
    # An unrelated documented channel cannot suppress an unknown-metadata target trace.
    chroms=[Chromatogram('unknown','MRM',[1.],[7.],q1=200.,q3=100.),
            Chromatogram('other','MRM',[1.],[10.],q1=400.,q3=300.,polarity='positive')]
    m['Polarity']='From adduct';m['Adduct']='[M+H]+'
    out=Q.extract(SimpleNamespace(spectra=[],chromatograms=chroms),m)
    np.testing.assert_allclose(out[('P','quant')][1],[7.])


def test_method_changes():
    m=Q.prepare_method(pd.DataFrame({'Compound':['A','B'],'m/z':[200.,300.]}))
    assert method_changes(m,m.iloc[::-1]).empty
    new=m.copy();new.loc[0,'Polarity']='Negative'
    assert 'Polarity policy' in set(method_changes(m,new)['Changed setting'])
    new=m.copy();new.loc[0,'RT (min)']=1.
    assert method_changes(m,new).empty  # full-run cache can be narrowed
    assert not method_changes(new,m).empty
    assert not method_changes(m,m.iloc[:1]).empty
    runs,samples,method,truth=Q.simulate_batch(n_samples=1,n_compounds=2)
    x,_=Q.extract_many(runs,method)
    _,results,_=Q.quantify(Q.peaks(x,method),samples,method)
    assert results.columns.is_unique and 'Points' in results


def test_batch_completeness():
    from jilfema.ms.quant_review import batch_overview
    samples=pd.DataFrame({'File':['ok','failed','pending'],'Type':['Sample']*3})
    method=pd.DataFrame({'Compound':['A']})
    results=pd.DataFrame([{'File':'ok','Compound':'A','Found':True,'Area':12.,'Flags':''}])
    traces={'ok':{('A','quant'):(np.array([1.]),np.array([12.]))}}
    out=batch_overview(samples,method,results,traces,{'failed':'cannot read'})
    assert list(out['Review status'])==['Detected','File error','Not processed']
    assert out.Area.iloc[0]==12 and out.Area.iloc[1:].isna().all()
    stale=batch_overview(samples,method,results,traces,stale=True)
    assert stale.Area.isna().all()


if __name__=='__main__':
    test_channels();test_stored_transition_channels();test_method_changes();test_batch_completeness();print('passed: polarity and method-change regressions')
