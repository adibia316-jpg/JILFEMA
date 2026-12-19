# Copyright (c) 2026 Adibia .U. Nathan. All rights reserved.
"""Independent checks of plotted integration, lossless projects and content identity."""
import io
import json
import os
from pathlib import Path
import sys
import tempfile
from unittest.mock import patch
import zipfile
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import numpy as np
import pandas as pd
import plotly.graph_objects as go
from jilfema.ms import quant as Q
from jilfema.ms.peak_display import add_integration
from jilfema.ms.source_identity import content_signatures
from jilfema.ms.quant_review import source_signatures, batch_overview
from jilfema import project, review


def test_baselines_and_plot_use_the_same_signal():
    t = np.linspace(0, 2, 101)
    y = 10 + 3*t + 100*np.exp(-.5*((t-1)/.15)**2)
    for baseline in Q.BASELINES:
        row = Q.integrate(t, y, start=0, end=2, baseline=baseline, smooth=1)
        fig = go.Figure()
        profile = add_integration(fig, t, y, row)
        expected = np.zeros_like(y) if baseline == Q.BASELINES[2] else np.full_like(y, min(y[0], y[-1])) if baseline == Q.BASELINES[1] else np.linspace(y[0], y[-1], len(t))
        np.testing.assert_allclose(next(x for x in fig.data if x.name == 'Integration baseline').y, expected, rtol=2e-15, atol=1e-14)
        net = np.maximum(y - expected, 0)
        reference = np.sum((net[1:]+net[:-1])/2*np.diff(t))*60
        np.testing.assert_allclose(row['Area'], reference, rtol=1e-14)
        np.testing.assert_allclose(profile['area'], row['Area'], rtol=1e-14)


def test_fitted_area_and_fallback_are_explicit():
    t = np.linspace(0, 2, 101)
    y = Q.gaussian(t, 100, 1, .1)
    row = Q.integrate(t, y, start=0, end=2, baseline=Q.BASELINES[2], model=Q.PEAK_MODELS[1])
    np.testing.assert_allclose(row['Area'], 100*.1*np.sqrt(2*np.pi)*60, rtol=1e-6)
    fig = go.Figure(); profile = add_integration(fig, t, y, row)
    assert any(trace.name == 'Accepted peak fit' for trace in fig.data)
    assert 'full model tails' in profile['status']
    with patch.object(Q, '_fit_model', return_value=None):
        fallback = Q.integrate(t,y,start=0,end=2,baseline=Q.BASELINES[2],model=Q.PEAK_MODELS[1])
        assert fallback['Integration used'] == Q.PEAK_MODELS[0]
        assert 'fallback' in fallback['Integration status']
        fig=go.Figure();add_integration(fig,t,y,fallback)
        assert not any(trace.name == 'Accepted peak fit' for trace in fig.data)


def test_project_preserves_exact_intensities_and_detects_payload_changes():
    times=np.array([.1,.10000000000001,.2])
    intensity=np.array([np.nextafter(1.,2.),1e-160,123456789.12345679])
    state={'qb_xics':{'sample':{('A','quant'):(times,intensity)}},'qb_source_content':{'sample':{'sha256':'example'}},'df':pd.DataFrame({'value':[1.25]}), 'qb_samples':pd.DataFrame({'File':['sample'], 'Dilution factor':[np.nextafter(1.,2.)]})}
    data=project.build(state,'roundtrip')
    loaded=project.read(data)
    np.testing.assert_array_equal(loaded['quant']['qb_xics']['sample'][('A','quant')][1],intensity)
    assert loaded['quant']['qb_source_content']==state['qb_source_content']
    np.testing.assert_array_equal(loaded['quant']['qb_samples']['Dilution factor'], state['qb_samples']['Dilution factor'])
    assert loaded['integrity']=='Payload checksums verified'
    assert 'numpy' in loaded['manifest']['runtime_versions']
    output=io.BytesIO()
    with zipfile.ZipFile(io.BytesIO(data)) as original, zipfile.ZipFile(output,'w') as changed:
        for name in original.namelist():
            value=original.read(name)
            if name=='data.json':value=value.replace(b'1.25',b'1.75')
            changed.writestr(name,value)
    try:project.read(output.getvalue())
    except ValueError as exc:assert 'checksum' in str(exc)
    else:raise AssertionError('Changed project payload accepted')
    # Old projects remain readable and explicitly lack checksum verification.
    legacy=io.BytesIO()
    with zipfile.ZipFile(io.BytesIO(data)) as original, zipfile.ZipFile(legacy,'w') as changed:
        for name in original.namelist():
            value=original.read(name)
            if name=='manifest.json':
                manifest=json.loads(value);manifest.pop('payload_sha256');manifest['format']=2;value=json.dumps(manifest).encode()
            changed.writestr(name,value)
    assert project.read(legacy.getvalue())['integrity'].startswith('Legacy')


def test_printed_eic_and_sample_report_use_actual_baseline():
    from jilfema.ms import eicprint, sample_report
    import matplotlib.pyplot as plt
    t=np.linspace(0,2,101);y=10+3*t+100*np.exp(-.5*((t-1)/.15)**2)
    row=Q.integrate(t,y,start=0,end=2,baseline=Q.BASELINES[1])
    trace={'label':'Demo','rt':t,'y':y,'start':0.,'end':2.,'integration':row}
    figure=eicprint.figures([trace])[0]
    np.testing.assert_array_equal(figure.axes[0].lines[1].get_ydata(),np.full(len(t),min(y[0],y[-1])))
    plt.close(figure)
    row.update(File='sample',Compound='A',Concentration=1.5,**{'Concentration units':'µg/L','Flags':''})
    samples=pd.DataFrame({'File':['sample'],'Sample name':['Sample'],'Type':['Sample']})
    data=sample_report.pdf(pd.DataFrame([row]),{'sample':{('A','quant'):(t,y)}},samples)
    assert data.startswith(b'%PDF-')
    import pypdfium2 as pdfium
    document=pdfium.PdfDocument(data)
    assert len(document)==2
    page=document[0];page.close();document.close()


def test_legacy_float32_batch_and_invalid_index():
    meta={'index':[['sample','A','quant',0,3]], 'tables':{}}
    buffer=io.BytesIO()
    np.savez_compressed(buffer,t=np.arange(3,dtype=float),y=np.array([1,2,3],np.float32),meta=np.frombuffer(json.dumps(meta).encode(),np.uint8))
    assert Q.batch_from_bytes(buffer.getvalue())['qb_xics']['sample'][('A','quant')][1].tolist()==[1.,2.,3.]
    meta['index'][0][3]=1
    buffer=io.BytesIO()
    np.savez_compressed(buffer,t=np.arange(3,dtype=float),y=np.ones(3),meta=np.frombuffer(json.dumps(meta).encode(),np.uint8))
    try:Q.batch_from_bytes(buffer.getvalue())
    except ValueError as exc:assert 'index' in str(exc)
    else:raise AssertionError('Invalid trace offsets accepted')


def test_content_check_detects_preserved_size_and_timestamp():
    with tempfile.TemporaryDirectory() as folder:
        path=Path(folder)/'sample.mzML';path.write_bytes(b'AAAA')
        stat=path.stat();fast=source_signatures([path]);full=content_signatures([path])
        path.write_bytes(b'BBBB');os.utime(path,ns=(stat.st_atime_ns,stat.st_mtime_ns))
        assert source_signatures([path])==fast
        assert content_signatures([path])!=full
        raw=Path(folder)/'run.raw';raw.mkdir();(raw/'a.dat').write_bytes(b'abc');(raw/'b.dat').write_bytes(b'def')
        signature=content_signatures([raw]);assert signature['run.raw']['files']==2
        (raw/'a.dat').rename(raw/'c.dat')
        assert content_signatures([raw])!=signature


def test_units_are_labels_and_dilution_changes_invalidate_review():
    run=__import__('runpy').run_path(str(Path(__file__).with_name('test_quant_processing_quality.py')))
    method,samples,peaks=run['batch']()
    before=Q.quantify(peaks,samples,method)[1]
    method['Concentration units']='µg/L'
    after=Q.quantify(peaks,samples,method)[1]
    np.testing.assert_array_equal(after['Concentration'],before['Concentration'])
    assert after['Concentration units'].eq('µg/L').all()
    traces={file:{('A','quant'):(np.arange(3),np.ones(3))} for file in samples['File']}
    overview=batch_overview(samples,method,after,traces)
    _,snapshots=review.annotate_reviews(overview,method,{},[])
    idx=overview.index[overview['File'].eq('Sample') & overview['Compound'].eq('A')][0]
    records=[{'File':'Sample','Compound':'A','Decision':'Reviewed','Snapshot':snapshots[idx]}]
    overview.loc[idx,'Concentration']*=2
    reviewed,_=review.annotate_reviews(overview,method,{},records)
    assert reviewed.loc[idx,'Review decision']=='Changed since review'


if __name__=='__main__':
    for name,fn in list(globals().items()):
        if name.startswith('test_'):fn();print('passed:',name,flush=True)
