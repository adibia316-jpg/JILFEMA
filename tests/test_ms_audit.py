"""Independent scientific edge cases found in the MS workflow audit; synthetic data only."""
import io,json,sys,tempfile,zipfile
from pathlib import Path
from unittest.mock import patch
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import numpy as np
import pandas as pd
from jilfema.ms import quant as Q,annotate as A,tools as T,library as L,acquisition as AC,qaqc as QA
from jilfema.ms.io import Spectrum,Run


def rejects(fn):
    try:fn()
    except ValueError:return
    raise AssertionError('Invalid data were silently accepted')


def batch():
    method=Q.prepare_method(pd.DataFrame({'Compound':['A'],'m/z':[200.],'Qualifier m/z':[150.],'RT (min)':[1.]}))
    samples=pd.DataFrame({'File':['s1','s2','sample'],'Sample name':['s1','s2','sample'],'Type':['Standard','Standard','Sample'],'Level':['1','2',''],'Dilution factor':[1.]*3})
    peaks=pd.DataFrame({'File':samples.File,'Compound':['A']*3,'Found':[True]*3,'Area':[100.,200.,150.],'Height':[50.,100.,75.],
                        'RT':[1.]*3,'S/N':[20.]*3,'Ion ratio':[.5]*3,'Signal scans':[10]*3})
    return method,samples,peaks


def test_strict_method_and_sample_inputs():
    raw=pd.DataFrame({'Compound':['A'],'m/z':[200.]})
    for field,value in [('MS level',1.5),('Function',2.5),('Function',0),('RT window (min)',-1),('Qualifier m/z',0),('RT (min)',-1)]:
        bad=raw.copy();bad[field]=value;rejects(lambda:Q.prepare_method(bad))
    bad=raw.copy();bad['Internal standard']='A';rejects(lambda:Q.prepare_method(bad))
    bad=pd.DataFrame({'Compound':['A','B'],'m/z':[200.,300.],'Internal standard':['B','']});rejects(lambda:Q.prepare_method(bad))
    method,samples,pk=batch()
    duplicate=pd.concat([samples,samples.iloc[:1]]);rejects(lambda:Q.quantify(pk,duplicate,method))
    samples.loc[0,'Dilution factor']=0;rejects(lambda:Q.quantify(pk,samples,method))


def test_explicit_level_table_is_authoritative():
    method,samples,_=batch()
    levels=pd.DataFrame({1:['0,5'],2:[2.]},index=['A'])
    nominal=Q.standard_levels(samples,method,levels)
    assert nominal.Nominal.tolist()==[.5,2.]
    levels=pd.DataFrame({'other':[25.]},index=['A'])
    assert Q.standard_levels(samples,method,levels).Nominal.isna().all()
    levels=pd.DataFrame([[1.,2.]],index=['A'],columns=['1','1.0'])
    rejects(lambda:Q.standard_levels(samples,method,levels))


def test_calibration_scaling_flat_response_and_actual_model():
    assert Q.fit_curve([1,2,3],[100,100,100]) is None
    assert Q.fit_curve([1],[0]) is None
    x=np.array([1,2,3,4])*1e-12;y=4+2e14*x
    fit=Q.fit_curve(x,y)
    np.testing.assert_allclose([fit['a'],fit['b']],[4.,2e14],rtol=1e-10)
    np.testing.assert_allclose(Q.inverse(fit,y),x,rtol=1e-10)
    method,samples,pk=batch()
    cal,res,fits=Q.quantify(pk,samples,method,model='Quadratic')
    assert cal.iloc[0]['Model']=='Linear' and cal.iloc[0]['Requested model']=='Quadratic'
    assert res.loc[res.File.eq('sample'),'Confirm'].iloc[0]=='✓'
    assert Q.fit_curve([1,2],[100,200],origin='Include origin as a point')['Min std']==1.


def test_confirmations_need_retained_references_and_scan_support():
    method,samples,pk=batch()
    _,res,_=Q.quantify(pk.iloc[[2]],samples.iloc[[2]],method)
    assert res.iloc[0]['Confirm']=='Reference missing' and 'reference missing' in res.iloc[0]['Flags']
    outlier=pk.iloc[[0]].copy();outlier['File']='bad';outlier['RT']=8.;outlier['Ion ratio']=9.
    sample=samples.iloc[[0]].copy();sample['File']='bad';sample['Level']='3'
    _,res,_=Q.quantify(pd.concat([pk,outlier],ignore_index=True),pd.concat([samples,sample],ignore_index=True),method,excluded={('bad','A')})
    assert res.loc[res.File.eq('sample'),'Confirm'].iloc[0]=='✓'
    assert 'RT shift' not in res.loc[res.File.eq('sample'),'Flags'].iloc[0]
    pk.loc[2,'Signal scans']=1
    _,res,_=Q.quantify(pk,samples,method)
    assert res.loc[res.File.eq('sample'),'Confirm'].iloc[0]=='Peak review'
    assert 'sparse peak' in res.loc[res.File.eq('sample'),'Flags'].iloc[0]
    screened=QA.screening(res,pd.DataFrame(),method)
    assert not screened.loc[screened.Injection.eq('sample'),'Identified'].iloc[0]


def test_missing_internal_standard_is_flagged_and_never_zero_filled():
    method=Q.prepare_method(pd.DataFrame({'Compound':['A','IS'],'m/z':[200.,210.],'Is internal standard':[False,True],'Internal standard':['IS','']}))
    _,samples,pk=batch();samples=samples.iloc[[2]].copy();pk=pk.iloc[[2]].copy()
    missing=pk.copy();missing['Compound']='IS';missing['Found']=False;missing['Area']=0.
    combined=pd.concat([pk,missing],ignore_index=True)
    combined['File']=combined['File'].astype('string[pyarrow]')
    samples['File']=samples['File'].astype('string[pyarrow]')
    _,res,_=Q.quantify(combined,samples,method)
    analyte=res[res.Compound.eq('A')].iloc[0]
    assert np.isnan(analyte.Response) and np.isnan(analyte.Calculated)
    assert 'internal standard missing' in analyte.Flags


def test_expected_rt_does_not_integrate_rising_tail():
    rt=np.linspace(0,3,601);y=1000*np.exp(-.5*((rt-2.)/.3)**2)
    assert not Q.integrate(rt,y,1.2,.05)['Found']
    assert Q.integrate(rt,y,2.,.1)['Found']


def test_spectra_library_and_source_matching():
    mz,it=T.clean_spectrum([100,np.nan,120,np.inf],[10,3,np.inf,2],tol=10,unit='mDa')
    assert mz.tolist()==[100.] and it.tolist()==[1.]
    rejects(lambda:T.clean_spectrum([100],[1,2]))
    rejects(lambda:T.clean_spectrum([100],[1],tol=0))
    with tempfile.TemporaryDirectory() as folder:
        path=Path(folder)/'library.msp'
        path.write_text('Name: A\nPrecursorMZ: 200\nNum Peaks: 1\n100 10\nName: B\nPrecursorMZ: 201\nNum Peaks: 1\n110 20\n')
        assert len(list(L.iter_msp(path)))==2
    lib=object.__new__(L.Library);lib.prec=np.array([199.,200.,201.]);lib.pol=np.array([1,1,1])
    assert lib.candidates(200,1).tolist()==[0,1,2]
    run=Run('demo',[Spectrum(np.array([100.]),np.array([100.]),rt=1,precursor_mz=200,polarity='negative'),Spectrum(np.array([110.]),np.array([10.]),rt=1,precursor_mz=200,polarity='positive')],'synthetic')
    index=A.ms2_index({'demo':run})
    assert A.best_ms2({'demo':run},index,200,1,polarity='positive').polarity=='positive'
    db=A._db_table([pd.DataFrame({'Name':['given','formula'],'Formula':['H2O','C2H6O'],'Mass':[18.010565,np.nan]})])
    assert len(db)==2 and db['_mass_source'].eq('Calculated from formula').sum()==1


def test_chromatogram_edges_and_diagnostic_zip():
    assert AC.integrate([],[])['Points']==0
    assert AC.integrate([np.nan],[100])['Points']==0
    rejects(lambda:AC.integrate([0,1],[1]))
    run=Run('demo',[Spectrum(np.array([200.]),np.array([1.]),rt=0,ms_level=1,function=f) for f in (0,1)],'synthetic')
    assert len(AC.describe(run))==2
    from jilfema.ms.diagnostics import peak_zip
    blob=peak_zip({('A','quant'):(np.array([0.,1.]),np.array([0.,3.])),('B','quant'):([0],[999])},'A','sample',{'m/z':200},{'m/z':201},{'Calculated':np.nan},{'model':'Linear'})
    with zipfile.ZipFile(io.BytesIO(blob)) as z:
        assert set(z.namelist())=={'quant.csv','metadata.json','README.txt'}
        meta=json.loads(z.read('metadata.json'));assert meta['Result']['Calculated'] is None
        assert meta['Processed method']['m/z']==200 and meta['Requested method']['m/z']==201
        assert '999' not in z.read('quant.csv').decode()


def test_data_viewer_shared_rt_and_functions():
    from streamlit.testing.v1 import AppTest
    code="""
import streamlit as st,numpy as np
from jilfema.ms.io import Spectrum,Run
from jilfema.modules import ms_ident as M
st.session_state.setdefault('ms_runs',{'Demo':Run('Demo',[Spectrum(np.array([200.]),np.array([10.]),rt=1.,ms_level=1,function=1),Spectrum(np.array([200.]),np.array([20.]),rt=1.,ms_level=1,function=1)],'synthetic')})
M.viewer_page()
"""
    at=AppTest.from_string(code,default_timeout=60).run()
    assert not at.exception,at.exception
    assert at.number_input(key='ms_scan_index').max==2
    assert at.selectbox(key='ms_spectrum_function').value=='All functions'


def test_owned_readers_close_and_nested_source_changes_invalidate_caches():
    import os
    from unittest.mock import Mock
    from jilfema.ms import io as I,waters_run as W
    method=Q.prepare_method(pd.DataFrame({'Compound':['A'],'m/z':[200.]}))
    source=Run('demo',[Spectrum(np.array([200.]),np.array([10.]),ms_level=1,rt=1.)],'synthetic')
    source.close=Mock()
    with patch.object(I,'vendor_kind',return_value='waters'),patch.object(I,'read_any',return_value=source) as read:
        assert Q.extract('demo.raw',method)[('A','quant')][1].tolist()==[10.]
        read.assert_called_once_with('demo.raw',lazy=True);source.close.assert_called_once()
        source.close.reset_mock()
        with patch.object(Q,'_extract_source',side_effect=ValueError('synthetic damaged file')):
            rejects(lambda:Q.extract('demo.raw',method))
        source.close.assert_called_once()
    source.close.reset_mock();Q.extract(source,method);source.close.assert_not_called()
    with tempfile.TemporaryDirectory() as folder:
        path=Path(folder);raw=path/'a.raw';raw.mkdir();data=raw/'_FUNC001.DAT';data.write_bytes(b'one')
        stamp=(data.stat().st_mtime_ns//10**9)*10**9+100_000_000
        os.utime(data,ns=(stamp,stamp));first=W._cache_path(str(raw))
        data.write_bytes(b'two');os.utime(data,ns=(stamp+100_000_000,stamp+100_000_000))
        assert W._cache_path(str(raw))!=first
        directory=path/'vendor.d';nested=directory/'nested';nested.mkdir(parents=True)
        data=nested/'data.bin';data.write_bytes(b'one');first=I.source_metadata_key(directory)
        data.write_bytes(b'changed')
        assert I.source_metadata_key(directory)!=first


if __name__=='__main__':
    for name,fn in list(globals().items()):
        if name.startswith('test_'):fn();print('passed:',name,flush=True)
