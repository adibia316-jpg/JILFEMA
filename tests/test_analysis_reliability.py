"""Independent edge-case checks for calibration, function roles, fragments and growth data."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import numpy as np
import pandas as pd
from jilfema.ms import quant as Q, acquisition as A
from jilfema.ms.io import Run, Spectrum
from jilfema.ms.inspection import inspect_fragments, peak_preserving_indices, precursor_for_scan
from jilfema.ms.demo import peak_inspection_run
from jilfema import growth as G


def rejects(fn):
    try: fn()
    except ValueError: return
    raise AssertionError('Invalid scientific input was accepted')


def test_calibration_does_not_modify_standards():
    for y in ([10,30,20],[10,10,30]):
        assert Q.fit_curve([1,2,3],y,'Point to point') is None
    f=Q.fit_curve([1,2,3],[30,20,10],'Point to point')
    assert f['pts'][1]==[30.,20.,10.]
    np.testing.assert_allclose(Q.inverse(f,[35,25,15,5]),[.5,1.5,2.5,3.5])
    assert Q.fit_curve([1,2,3,4], [3,4,3,0],'Quadratic') is None
    assert np.isnan(Q.fit_curve([1],[100])['LOD'])


def test_quadratic_inverse_is_stable_and_uses_calibration_branch():
    xs=np.array([0.,.1,1.,10.])
    for b,c in [(1.,1e-16),(1.,-1e-16),(-1.,1e-16),(-1.,-1e-16),(2.,.05),(-2.,-.05)]:
        f={'a':3.,'b':b,'c':c,'Min std':0.,'Max std':10.}
        np.testing.assert_allclose(Q.inverse(f,3+b*xs+c*xs**2),xs,atol=1e-12,rtol=1e-12)
    assert np.isnan(Q.inverse({'a':0.,'b':4.,'c':-1.,'Min std':0.,'Max std':4.},[3.])).all()
    boundary={'a':0.,'b':4.,'c':-1.,'Min std':0.,'Max std':2.}
    np.testing.assert_allclose(Q.inverse(boundary,[4.]),[2.])
    assert np.isnan(Q.inverse(boundary,[4.01])).all()


def test_exact_fragment_evidence_keeps_weak_ions():
    class Cached(Spectrum):
        def cached_peaks(self):
            return np.array([500.]),np.array([1000.])
    scans=[]
    for rt in np.linspace(1,2,11):
        g=np.exp(-.5*((rt-1.5)/.15)**2)
        scans += [Cached(mz=np.array([300.,500.]),intensity=np.array([100*g,1000.]),rt=rt,ms_level=1,function=1,polarity='positive'),
                  Cached(mz=np.array([100.,500.]),intensity=np.array([50*g,1000.]),rt=rt,ms_level=2,function=2,precursor_mz=300.,polarity='positive')]
    run=Run('weak precursor and fragments',scans,'synthetic')
    source=A.fragment_sources(run,300.,1,2,mse_functions=[],polarity='positive')[0]
    out=A.fragment_check(run,300.,1.5,.5,source=(source[1],source[0]),survey_function=1,polarity='positive')
    assert np.max(out['ms1'][1])==100.
    assert out['table']['Co-elutes'].all()
    assert np.isclose(out['table']['Fragment m/z'],100.).any()
    assert A._trace([scans[0]],300.,.01,exact=False)[1][0]==0  # Demonstrate why a cached overview cannot prove absence.


def test_explicit_functions_and_polarity_are_separate():
    scans=[]
    for fn,level,pol,prec in [(1,1,'positive',np.nan),(2,1,'positive',np.nan),
                              (3,2,'positive',300.),(3,2,'negative',300.)]:
        for rt in [1.,1.5,2.]:
            scans.append(Spectrum(mz=np.array([100.]),intensity=np.array([10.]),rt=rt,ms_level=level,
                                  function=fn,polarity=pol,precursor_mz=prec))
    run=Run('separate surveys',scans,'synthetic')
    sources=A.fragment_sources(run,300.,1,2,survey_function=1,mse_functions=[],polarity='positive')
    assert len(sources)==1 and all(s.function==3 and s.polarity=='positive' for s in sources[0][1])
    selected=A.fragment_sources(run,300.,1,2,survey_function=1,mse_functions=[2],polarity='positive')
    assert len(selected)==2
    assert all(s.function==2 for label,sp in selected if 'selected function' in label for s in sp)
    rejects(lambda:A.fragment_sources(run,300.,1,2,survey_function=1,mse_functions=[1]))
    assert all(s.function==2 for s in A.survey_scans(run,1,2,function=2,polarity='positive'))


def test_selected_empty_scan_does_not_borrow_apex_fragments():
    empty=Spectrum(mz=np.array([]),intensity=np.array([]),rt=1.5,ms_level=2,precursor_mz=300.,polarity='positive')
    other=Spectrum(mz=np.array([100.]),intensity=np.array([100.]),rt=1.6,ms_level=2,precursor_mz=300.,polarity='positive')
    run=Run('empty selected spectrum',[empty,other],'synthetic')
    result=inspect_fragments(run,300.,1.5,.2,10,('MS/MS',[empty,other]),polarity='positive')
    assert result['actual_rt']==1.5 and result['table'].empty and not len(result['spectrum'].mz)
    assert not result['traces']


def test_fragment_scan_mode_and_precursor_tracking():
    run=peak_inspection_run()
    source=A.fragment_sources(run,450.2,3.85,4.35,mse_functions=[],polarity='positive')[0]
    front=inspect_fragments(run,450.2,4.1,.25,10,source,polarity='positive')
    apex=inspect_fragments(run,450.2,4.1,.25,10,source,mode='apex',polarity='positive')
    assert abs(front['actual_rt']-4.1)<1e-10 and abs(apex['actual_rt']-4.2)<1e-10
    assert front['table'].loc[np.isclose(front['table']['Fragment m/z'],180.08),'Relative intensity (%)'].iloc[0] < apex['table'].loc[np.isclose(apex['table']['Fragment m/z'],180.08),'Relative intensity (%)'].iloc[0]
    ms2=Spectrum(mz=np.array([100.]),intensity=np.array([10.]),ms_level=2,precursor_mz=450.2)
    assert precursor_for_scan(ms2,100.)==450.2
    ms2.precursor_mz=np.nan
    assert precursor_for_scan(ms2,100.) is None
    from jilfema.peak_ui import valid_pick
    event=valid_pick({'context':'x','rt':4.2,'point_index':17,'event_id':'click'},'x',1,6)
    assert event['point_index']==17


def test_overview_keeps_narrow_peaks_and_bounds_payload():
    y=np.zeros(100000);y[65432]=100.;y[22222]=-5.
    indices=peak_preserving_indices(y)
    assert len(indices)<=4000 and 65432 in indices and 22222 in indices
    assert indices[0]==0 and indices[-1]==len(y)-1 and np.all(np.diff(indices)>0)


def test_growth_rejects_duplicate_times_and_missing_controls():
    d=pd.DataFrame({'c':[0,0,0,1,1,1],'r':[1]*6,'t':[0,1,2]*2,'x':[1,3,9,1,2,4]})
    rejects(lambda:G.growth_table(pd.concat([d,d.iloc[:1]]),'c','r','t','x'))
    table,_=G.growth_table(d,'c','r','t','x')
    no_control=table[table.Concentration!=0]
    rejects(lambda:G.inhibition(no_control))
    rejects(lambda:G.validity(no_control))
    shortened=table.copy();shortened['Duration']=1.;shortened['Fold increase']=3.
    checks=G.validity(shortened)
    assert checks[0][-1] == False
    assert any('duration' in row[0].lower() and not row[-1] for row in checks)
    bad=d.astype({'x':float});bad.loc[0,'x']=np.inf
    rejects(lambda:G.growth_table(bad,'c','r','t','x'))


if __name__=='__main__':
    for name,fn in list(globals().items()):
        if name.startswith('test_'):
            fn();print('passed:',name)
