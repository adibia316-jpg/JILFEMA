"""Regression checks for fragment source isolation, peak selection and sequence ambiguity."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import numpy as np
import pandas as pd
from jilfema.ms.demo import peak_inspection_run
from jilfema.ms import acquisition as A, seqimport as SI
from jilfema.ms.tools import _centroid
from jilfema.peak_ui import valid_pick


def test_fragment_source_and_spectrum_normalisation():
    run=peak_inspection_run()
    src=A.fragment_sources(run,450.2,3.95,4.45)
    assert src and all(abs(s.precursor_mz-450.2)<.01 for _, scans in src for s in scans)
    label,scans=src[0]
    result=A.fragment_check(run,450.2,4.2,.25,10,'ppm',8,source=(scans,label))
    assert result['table']['Co-elutes'].all()
    assert np.isclose(result['table']['Neutral loss (Da)'],18.010565,atol=1e-5).any()
    mz,inten=_centroid(*result['apex_spectrum'][:2],10,'ppm')
    assert len(mz)==3 and np.isclose((100*inten/inten.max()).max(),100)
    assert not A.fragment_sources(run,999.,3.95,4.45)


def test_stale_or_out_of_range_clicks_rejected():
    e={'rt':4.2,'mz':450.2,'context':'file1','event_id':'a'}
    assert valid_pick(e,'file1',1,6)['rt']==4.2
    assert valid_pick(e,'file2',1,6) is None
    assert valid_pick(dict(e,rt=99),'file1',1,6) is None
    assert valid_pick(dict(e,rt=float('nan')),'file1',1,6) is None


def test_sequence_preview_cross_platform_and_invalid_inputs():
    seq=b'Sample Type,File Name,Sample ID,Level,Dil Factor\nCal Std,C:\\Data\\Std1.raw,standard,1,1\nUnknown,C:\\Data\\S1.raw,sample,,2\n'
    parsed=SI.parse_sample_list(seq,'sequence.csv')
    batch=pd.DataFrame({'File':['Std1.mzML','S1.mzML'],'Type':['Sample']*2,'Level':['']*2,'Dilution factor':[1.,1.]})
    new,n,missing=SI.apply_sample_list(batch,parsed)
    assert n==2 and not missing and new.Type.tolist()==['Standard','Sample']
    assert new['Dilution factor'].tolist()==[1.,2.]
    for invalid in [seq.replace(b'S1.raw',b'Std1.raw'),seq.replace(b'Unknown',b'Unrecognised'),seq.replace(b',,2',b',,-2')]:
        try: SI.parse_sample_list(invalid,'sequence.csv')
        except ValueError: pass
        else: raise AssertionError('Ambiguous or invalid sequence accepted')


def test_more_than_ten_functions_and_missing_dda_metadata():
    from jilfema.ms.io import Spectrum, Run
    scans=[]
    for f in range(1,15):
        scans.append(Spectrum(mz=np.array([100.,200.]),intensity=np.array([10.,20.]),
                              rt=2.,ms_level=2,function=f,precursor_mz=450.2,collision_energy=float(f)))
    run=Run('many functions',scans,'synthetic')
    assert len(A.describe(run))==14
    assert len(A.fragment_sources(run,450.2,1.9,2.1))==14
    unknown=Spectrum(mz=np.array([100.]),intensity=np.array([20.]),rt=2.,ms_level=2,function=15,
                     meta={'scan_type':'MS/MS'})
    run.spectra.append(unknown)
    assert len(A.fragment_sources(run,450.2,1.9,2.1))==14
    assert 'metadata missing' in A.describe(run).iloc[-1]['Mode']
    assert not A.fragment_sources(Run('unknown DDA',[unknown],'synthetic'),450.2,1.9,2.1)


if __name__=='__main__':
    for name,fn in list(globals().items()):
        if name.startswith('test_'):
            fn(); print('passed:',name)
