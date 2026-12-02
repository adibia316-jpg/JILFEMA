"""Print-resolution checks: read exported pixels/metadata, cache changes and compact UI."""
import io
import sys
import zipfile
from pathlib import Path
from unittest.mock import patch
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import numpy as np
import plotly.graph_objects as go
from PIL import Image
from jilfema import gallery as G, report as R
from jilfema.image_export import geometry, raster_bytes


def inspect_png(data, size):
    with Image.open(io.BytesIO(data)) as image:
        assert image.size==size,(image.size,size)
        assert abs(image.info['dpi'][0]-600)<.1,image.info
        assert image.getextrema()!=((255,255),)*len(image.getbands())


def test_exact_pixel_geometry_and_limits():
    w,h,px,py=geometry(5.08,2.54,600)
    assert (w,h,px,py)==(192,96,1200,600)
    for args in [(100,100,1200),(np.nan,1,600),(1,1,-1)]:
        try:geometry(*args)
        except ValueError:pass
        else:raise AssertionError('Invalid/excessive raster request accepted')


def test_fallback_pixels_dpi_and_report_cache_follow_settings():
    import streamlit as st
    f=go.Figure(go.Scatter(x=[0,1,2],y=[0,2,1]))
    with patch.object(R,'chart_engine_status',return_value=(False,'No engine')):
        data,ext=G._export(f,'PNG',5.08,2.54,600)
        assert ext=='png'
        inspect_png(data,(1200,600))
        st.session_state['_img_cache']={}
        small=R.render_images([f],width=192,height=96,dpi=150)[0]
        large=R.render_images([f],width=192,height=96,dpi=600)[0]
        wider=R.render_images([f],width=240,height=96,dpi=600)[0]
        assert Image.open(io.BytesIO(small)).size==(300,150)
        inspect_png(large,(1200,600))
        inspect_png(wider,(1500,600))
        assert R.render_images([f],width=192,height=96,dpi=600)[0]==large


def test_raster_formats_preserve_resolution_and_alpha_handling():
    original=Image.new('RGBA',(120,60),(0,128,255,128))
    b=io.BytesIO();original.save(b,format='PNG')
    for fmt in ['PNG','JPEG','WEBP']:
        result=raster_bytes(b.getvalue(),600,fmt)
        image=Image.open(io.BytesIO(result))
        assert image.size==(120,60)
        if fmt=='WEBP':
            assert image.getexif()[282]==600 and image.getexif()[296]==2
        else:assert abs(image.info['dpi'][0]-600)<.1
        if fmt=='JPEG':assert image.mode=='RGB'


def test_eic_and_overlay_zip_use_selected_dpi():
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from jilfema.ms import eicprint as E
    from jilfema.modules.quant_page import _overlay_files
    def figures(*args,**kwargs):
        fig,ax=plt.subplots(figsize=(2,1));ax.plot([0,1],[0,1]);return [fig]
    traces=[{'label':'Test','rt':[0,1],'y':[0,1]}]
    with patch.object(E,'figures',side_effect=figures):
        for data in [E.to_png_zip(traces,dpi=600),_overlay_files(E,{'Test':traces},'PNG images (zip)',dpi=600)]:
            with zipfile.ZipFile(io.BytesIO(data)) as z:
                assert len(z.namelist())==1
                inspect_png(z.read(z.namelist()[0]),(1200,600))


def test_compact_chart_has_600dpi_export_and_invalidates_old_download():
    from streamlit.testing.v1 import AppTest
    code='''
import streamlit as st
import plotly.graph_objects as go
from unittest.mock import patch
from jilfema.common import show_fig
from jilfema import i18n
i18n.install()
st.session_state['_seq']=0
f=go.Figure(go.Scatter(x=[0,1,2],y=[0,2,1])).update_layout(width=192,height=96)
with patch('jilfema.report.chart_engine_status',return_value=(False,'No engine')):
    show_fig(f,key='compact_test',compact=True)
'''
    at=AppTest.from_string(code,default_timeout=120).run()
    assert not at.exception,at.exception
    at.button(key='chart_export_compact_test_dpi_600').click().run()
    assert at.number_input(key='chart_export_compact_test_dpi').value==600
    at.button(key='chart_export_compact_test_prepare').click().run()
    assert not at.exception,at.exception
    inspect_png(at.session_state['chart_export_compact_test'][1],(1200,600))
    assert len(at.session_state['_gallery'])==1
    at.number_input(key='chart_export_compact_test_dpi').set_value(300).run()
    assert 'chart_export_compact_test' not in at.session_state
    at.session_state['export_screen_dpi']=600
    at.run()
    assert at.number_input(key='chart_export_compact_test_dpi').value==600
    assert not at.exception,at.exception
    at.session_state['export_size']='Fixed size (cm, dpi)'
    at.session_state['export_w_cm']=17.0
    at.session_state['export_h_cm']=10.0
    at.session_state['export_dpi']=600
    at.run()
    assert at.number_input(key='chart_export_compact_test_width').value==17.0
    assert at.number_input(key='chart_export_compact_test_height').value==10.0


def test_property_table_png_and_vector_fallback_guard():
    import pandas as pd
    from jilfema.ms import props_export as P
    image=Image.open(io.BytesIO(P.to_png(pd.DataFrame({'Compound':['Test']}),['Compound'],dpi=600)))
    assert abs(image.info['dpi'][0]-600)<.1
    f=go.Figure().add_layout_image(source='data:image/svg+xml;base64,PHN2Zy8+',xref='paper',yref='paper',x=0,y=1,sizex=1,sizey=1)
    assert R.mpl_image(f,width=192,height=96,dpi=600) is None  # never export a blank substitute for embedded SVG


def test_real_browser_export_when_available():
    from jilfema.image_export import svg_png
    browser=R.find_browser()
    if not browser:
        print('SKIP real browser check: no configured Chrome/Edge; fallback checks still run',flush=True)
        return
    import os
    ok,message=R.chart_engine_status()
    if not ok:
        if os.environ.get('BROWSER_PATH'):
            raise AssertionError(message)
        print('SKIP optional default browser engine unavailable: '+message,flush=True)
        return
    f=go.Figure(go.Scatter(x=[0,1,2],y=[0,2,1]))
    with patch.object(R,'mpl_image',side_effect=AssertionError('Primary export unexpectedly used the fallback')):
        for fmt in ['PNG','JPEG','WEBP']:
            data,ext=G._export(f,fmt,5.08,2.54,600)
            image=Image.open(io.BytesIO(data))
            assert image.size==(1200,600)
            if fmt=='WEBP':assert image.getexif()[282]==600
            else:assert abs(image.info['dpi'][0]-600)<.1
        data=R.render_images([f],width=192,height=96,dpi=600)[0]
        inspect_png(data,(1200,600))
        svg='<svg xmlns="http://www.w3.org/2000/svg" width="200" height="100"><rect width="200" height="100" fill="white"/><path d="M10 80 L100 10 L190 80" stroke="black" fill="none" stroke-width="3"/></svg>'
        inspect_png(svg_png(svg,5.08,2.54,600),(1200,600))


def test_zip_dpi_override_does_not_change_individual_settings():
    import streamlit as st
    f=go.Figure(go.Scatter(x=[0,1,2],y=[0,2,1]))
    item={'id':'dpi_zip_test','title':'Example','fig':f,'page':'Test'}
    st.session_state['_gallery_sizes']={item['id']:{'w_cm':5.08,'h_cm':2.54,'dpi':150,'fmt':'PNG'}}
    with patch.object(R,'chart_engine_status',return_value=(False,'No engine')):
        data,errors=G.zip_all([item],dpi=600)
        assert not errors
        with zipfile.ZipFile(io.BytesIO(data)) as z:
            inspect_png(z.read(z.namelist()[0]),(1200,600))
        assert G.size_of(item['id'])['dpi']==150


def test_gallery_zip_ui_invalidates_changed_resolution():
    from streamlit.testing.v1 import AppTest
    code="""
import io
import streamlit as st
import plotly.graph_objects as go
from PIL import Image
from unittest.mock import patch
from jilfema import gallery as G,i18n
i18n.install()
from jilfema.modules.gallery_page import render
G.register(go.Figure(go.Scatter(x=[0,1],y=[0,1])).update_layout(title='ZIP example'),key='zip_case')
item=G.charts()[0]
G.size_of(item['id']).setdefault('_initial',True)
if not st.session_state.get('_seeded'):
    G.size_of(item['id'])['dpi']=150
    st.session_state['_seeded']=True
b=io.BytesIO();Image.new('RGB',(2,2),'white').save(b,format='PNG')
def export(*args,**kwargs):
    st.session_state['_last_dpi']=args[4]
    return b.getvalue(),'png'
with patch.object(G,'export',side_effect=export):
    render()
"""
    at=AppTest.from_string(code,default_timeout=120).run()
    assert not at.exception,at.exception
    at.checkbox(key='gal_zip_same_dpi').set_value(True).run()
    at.button(key='gal_zip_dpi_600').click().run()
    at.button(key='gal_zip_go').click().run()
    assert not at.exception,at.exception
    assert at.session_state['_last_dpi']==600
    assert at.session_state['gal_zip'][0]
    assert next(iter(at.session_state['_gallery_sizes'].values()))['dpi']==150
    at.number_input(key='gal_zip_dpi').set_value(300).run()
    assert not at.exception,at.exception
    assert 'gal_zip' not in at.session_state


if __name__=='__main__':
    for name,fn in list(globals().items()):
        if name.startswith('test_'):
            fn();print('passed:',name,flush=True)
