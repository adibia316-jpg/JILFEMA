"""Scientific display checks: unchanged measured values, filters, zero signal and scan linking."""
import io,sys,tempfile
from pathlib import Path
from unittest.mock import patch
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import numpy as np
from jilfema.ms.io import Spectrum,Run
from jilfema.ms import display,library as L
from jilfema.modules import ms_ident as P
from streamlit.testing.v1 import AppTest


def test_spectrum_scaling_zoom_and_nonfinite_display():
    s=Spectrum(np.array([200.,100.,150.,np.nan,250.,300.]),np.array([1000.,100.,10.,50.,np.inf,-3.]),precursor_mz=200.)
    before=s.intensity.copy();fig=P.spectrum_fig(s,'Measured',top=2,rel=True,mz_range=(90.,160.))
    peaks=fig.data[1]
    np.testing.assert_allclose(peaks.x,[100,150,200]);np.testing.assert_allclose(peaks.y,[10,1,100])
    assert list(fig.layout.xaxis.range)==[90.,160.]
    np.testing.assert_allclose(fig.layout.yaxis.range,[0.,12.])
    assert {a.text for a in fig.layout.annotations}=={'100.00000','150.00000'}
    np.testing.assert_array_equal(s.intensity,before)
    zero=Spectrum(np.array([100.,101.]),np.array([0.,0.]))
    fig=P.spectrum_fig(zero,'Zero');assert any('No positive' in a.text for a in fig.layout.annotations)
    assert not any(a.text in ('100.00000','101.00000') for a in fig.layout.annotations)
    assert P.quick_cosine(zero,zero)==(0.,0)
    assert P.quick_cosine(s,s)[0]>0.999
    ref=Spectrum(np.array([100.]),np.array([500.]))
    mirror=P.spectrum_fig(s,'Measured',mirror=ref,mirror_title='Reference',rel=True)
    np.testing.assert_allclose(mirror.data[3].y,[-100.])
    assert mirror.data[3].customdata[0][0]==500 and mirror.data[3].customdata[0][1]==100
    assert 'customdata' in mirror.data[3].hovertemplate
    assert P.spectrum_fig(s,'Same',mz_range=(90,160)).layout.uirevision != P.spectrum_fig(s,'Same',mz_range=(90,210)).layout.uirevision


def test_massbank_reference_metadata_survives_import():
    content='''ACCESSION: TEST0001
RECORD_TITLE: Example
AUTHORS: Example author
LICENSE: CC BY 4.0
PUBLICATION: Example DOI
CH$NAME: Synthetic
CH$FORMULA: C2H6O
AC$MASS_SPECTROMETRY: MS_TYPE MS2
AC$MASS_SPECTROMETRY: ION_MODE POSITIVE
MS$FOCUSED_ION: PRECURSOR_M/Z 47.0491
PK$PEAK: m/z int. rel.int.
  20 100 999
//
'''
    with tempfile.TemporaryDirectory() as tmp,patch.object(L,'LIB_DIR',tmp):
        path=Path(tmp)/'record.txt';path.write_text(content)
        name=L.build_index(str(path),'Synthetic')
        lib=L.Library(name)
        meta=lib.metadata[0] if hasattr(lib,'metadata') else lib.meta[0]
        assert meta['Licence']=='CC BY 4.0' and meta['Reference']=='Example DOI'
        assert meta['Source']=='MassBank' and 'TEST0001' in meta['Source URL']


def test_viewer_scan_link_and_function_polarity_filters():
    code="""import streamlit as st,numpy as np
from jilfema.ms.io import Spectrum,Run
from jilfema.modules import ms_ident as P
sp=[]
for rt in [1.,2.,3.]:
 sp.append(Spectrum(np.array([100.,150.]),np.array([rt*10,rt*20]),ms_level=1,rt=rt,function=1,polarity='positive',scan_id='ms'+str(rt)))
 sp.append(Spectrum(np.array([50.,75.]),np.array([rt*5,rt*10]),ms_level=2,rt=rt+.01,precursor_mz=150.,function=2,polarity='positive',scan_id='p'+str(rt)))
 sp.append(Spectrum(np.array([40.,80.]),np.array([rt*50,rt*100]),ms_level=2,rt=rt+.02,precursor_mz=150.,function=3,polarity='negative',scan_id='n'+str(rt)))
P.runs=lambda:{'Demo':Run('Demo',sp,'synthetic')}
P.viewer_page()
"""
    at=AppTest.from_string(code,default_timeout=45).run();assert not at.exception,[e.message for e in at.exception]
    at.selectbox(key='ms_spectrum_function').set_value(2).run()
    at.selectbox(key='ms_spectrum_polarity').set_value('positive').run()
    at.session_state['ms_view_rt_request']={'Run':'Demo','RT':2.0}
    at.run();assert not at.exception,[e.message for e in at.exception]
    selected=at.session_state['ms_current_spectrum'];assert selected.scan_id=='p2.0' and selected.function==2
    at.run();assert at.session_state['ms_current_spectrum'].scan_id=='p2.0'
    at.selectbox(key='ms_spectrum_function').set_value(3).run()
    # Positive polarity is no longer a matching function-3 scan: the viewer must not borrow it.
    assert not at.exception,[e.message for e in at.exception]
    at.selectbox(key='ms_spectrum_polarity').set_value('negative').run()
    assert at.session_state['ms_current_spectrum'].polarity=='negative'
    assert not at.exception


if __name__=='__main__':
    for name,fn in list(globals().items()):
        if name.startswith('test_'):fn();print('passed:',name,flush=True)
