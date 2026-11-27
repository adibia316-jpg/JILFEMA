"""Vendor-inspired review and conservative suspect/TP evidence."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import numpy as np
import pandas as pd
from jilfema.ms import annotate as A,transform as T,features as F,review as R,seqimport as SI
from jilfema.ms.io import Run,Spectrum


def test_confidence_requires_explicit_verification():
    base={'Library score':.95,'RT score':.95,'RT source':'measured'}
    assert A.level(base).startswith('2a')
    for false in (False,'False','no',np.nan,None):
        assert A.level(dict(base,**{'Reference standard verified':false})).startswith('2a')
    assert A.level(dict(base,**{'Reference standard verified':True})).startswith('1')
    assert not A.level(dict(base,**{'Reference standard verified':True,'RT source':'predicted'})).startswith('1')
    assert A.level({'Unique formula':True,'Isotope score':.99}).startswith('5')
    assert A.level({'Formula verified':True,'Isotope score':.99}).startswith('4')


def test_review_filter_does_not_treat_expected_blank_as_problem():
    d=pd.DataFrame({'Type':['Sample','Sample','Blank','QC'], 'Found':[True,False,False,True],
                    'Flags':['','not found','not found',''], 'Manual':[False,False,False,True]})
    assert list(R.mask(d,'Needs review'))==[False,True,False,True]
    assert R.mask(d,'All results').all()
    assert R.mask(d,'Not found').sum()==2
    assert R.mask(d,'Manual integrations').sum()==1


def test_function_and_polarity_isolation_in_features_and_tp_screen():
    t=np.linspace(0,2,101);y=1000*np.exp(-.5*((t-1)/.07)**2)
    scans=[]
    for f,p,m in [(1,'positive',200.),(2,'positive',300.),(3,'negative',400.)]:
        scans.extend(Spectrum(mz=np.array([m]),intensity=np.array([v]),rt=float(rt),function=f,
                              polarity=p,ms_level=1) for rt,v in zip(t,y))
    run=Run('synthetic',scans,'synthetic')
    assert {s.function for s in F._ms1(run,polarity='negative')}=={3}
    out=F.detect(run,min_height=1,min_scans=3,sn_min=0,function=2,polarity='positive')
    assert len(out) and np.allclose(out.mz,300.)
    table=pd.DataFrame({'ID':['TP'],'Formula':['C10H10'],'[M+H]+ m/z':[300.], 'Likelihood':[.4]})
    hit=T.screen({'s':run},table,['[M+H]+'],min_sn=0,function=2,polarity='positive')
    assert len(hit)==1 and hit.Function.iloc[0]==2
    assert 'unconfirmed' in hit.Evidence.iloc[0]
    assert 'not a calibrated' in hit['Score interpretation'].iloc[0]
    assert 'unconfirmed' in hit['Evidence type'].iloc[0]
    flat=Run('flat',[Spectrum(mz=np.array([300.]),intensity=np.array([100.]),rt=float(rt),
                             function=2,polarity='positive',ms_level=1) for rt in t],'synthetic')
    assert T.screen({'s':flat},table,['[M+H]+'],min_sn=0,function=2).empty
    assert T.screen({'s':run},table,['[M+H]+'],min_sn=0,function=1).empty
    assert T.screen({'s':run},table,['[M+H]+'],min_sn=0,polarity='negative').empty
    negative=table.rename(columns={'[M+H]+ m/z':'[M-H]- m/z'}).copy()
    negative['[M-H]- m/z']=400.
    neg=T.screen({'s':run},negative,['[M-H]-'],min_sn=0)
    assert len(neg)==1 and neg.Function.iloc[0]==3 and neg.Polarity.iloc[0]=='negative'


def test_tp_handoff_preserves_predicted_origin_and_parent():
    table=pd.DataFrame({'ID':['Parent','TP1'],'Known as':['Diclo',''], 'Formula':['C14H11Cl2NO2','C14H11Cl2NO3'],
                        'Monoisotopic mass':[295.0167,311.0116], 'Generation':[0,1], 'Likelihood':[1.,.4]})
    suspects=T.annotation_suspects(table)
    assert list(suspects.Name)==['Diclo','TP1'] and list(suspects.Parent)==['Diclo','Diclo']
    multi=table.drop(columns=['ID','Known as']).assign(Name=['Parent A','Parent A TP1'],Parent=['Parent A']*2)
    multi_out=T.annotation_suspects(multi)
    assert list(multi_out.Name)==['Parent A','Parent A TP1']
    assert list(multi_out.Parent)==['Parent A','Parent A']
    assert not suspects['Reference standard verified'].any()
    assert suspects['Candidate origin'].str.contains('Predicted').all()
    # The same suspect table goes through feature annotation; no spectra cannot establish identity.
    feats=pd.DataFrame({'mz':[311.0116+1.0072764666],'rt':[4.2],'s':[100.]},index=['F1'])
    out=A.annotate(feats,['s'],dbs=[suspects],use_insilico=False)
    assert len(out) and out['Candidate origin'].str.contains('Predicted').all()
    assert out.Level.str.startswith('5').all()


def test_vendor_report_preserves_integration_metadata_and_commas():
    text='Compound 4: Diclofenac\n\t#\tName\tRT\tArea\tIS Area\tResponse\tPrimary Flags\tS/N\tQuan Trace\tIS#\n'
    text+='1\t1\tSample, A\t10.60\t123.4\t45.6\t2.7\tMM\t100\t296.02\t18\n'
    d=SI.parse_targetlynx(text)
    assert d.Sample.iloc[0]=='Sample, A' and d.Area.iloc[0]==123.4
    assert d['IS Area'].iloc[0]==45.6 and d['Primary Flags'].iloc[0]=='MM'
    assert d['Quan Trace'].iloc[0]=='296.02' and d['IS#'].iloc[0]=='18'


def test_aligned_feature_opens_at_raw_rt_and_selected_function():
    from jilfema.modules import nontarget_page as N
    original=N.S
    try:
        N.S={'nt_result':{'model':{'s':(np.array([0.,10.]),np.array([.12,.12]))},
                          'survey_function':2,'survey_polarity':'positive'}}
        run=Run('s',[],'synthetic')
        N._open_feature_workspace({'s':run},'s',300.,4.2)
        assert np.isclose(N.S['ws_rt_s'],4.32) and N.S['ws_func_s']==2
        assert N.S['ws_evidence_pol_s']=='positive'
    finally:N.S=original


def test_indexed_xic_reads_only_selected_polarity_and_rt_range():
    import tempfile
    from jilfema.ms import io as I
    scans=[Spectrum(mz=np.array([200.]),intensity=np.array([float(i+1)]),rt=i/10,
                    polarity=pol,ms_level=1) for pol in ['positive','negative'] for i in range(21)]
    run=Run('synthetic',scans,'synthetic')
    with tempfile.TemporaryDirectory() as folder:
        path=str(Path(folder)/'bounded.mzML');I.write_mzml(run,path)
        with I.read_run(path,lazy=True) as lazy:
            loaded=[];original=lazy.load
            def counted(scan_id):
                loaded.append(scan_id);return original(scan_id)
            lazy.load=counted
            x,y=lazy.xic(200.,exact=True,polarity='positive',rt_range=(.8,1.2))
            fx,fy=run.xic(200.,polarity='positive',rt_range=(.8,1.2))
            np.testing.assert_allclose(x,fx);np.testing.assert_allclose(y,fy)
            assert len(loaded)==len(x)==5
        assert lazy._reader is None
        moved=Path(path).with_name('closed.mzML')
        Path(path).rename(moved)  # Windows rejects this if the source handle is still open.
        moved.unlink()


def test_screening_unknown_noise_requires_review_instead_of_absence():
    from jilfema.ms import quant as Q,qaqc as QA
    m=Q.prepare_method(pd.DataFrame({'Compound':['A'],'m/z':[200.],'RT (min)':[1.]}))
    r=pd.DataFrame({'File':['s1','s2','s3'],'Sample name':['s1','s2','s3'],'Type':['Sample']*3,
                    'Compound':['A']*3,'Found':[True,True,False],'S/N':[np.nan,10.,0.],
                    'RT':[1.,1.,np.nan],'Concentration':[1.,1.,np.nan]})
    out=QA.screening(r,pd.DataFrame(),m)
    assert list(out.Result)==['review required','review required','not found']
    assert list(out.Identified)==[False,False,False]
    assert out['Detected (S/N)'].iloc[0]=='–'
    matrix=QA.screening_matrix(out)
    assert matrix.at['s1','A']=='?'


if __name__=='__main__':
    for name,fn in list(globals().items()):
        if name.startswith('test_'):
            fn();print('passed:',name)
