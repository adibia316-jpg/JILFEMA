"""Live-record regression: EPI clarithromycin classes, provenance and chart labels."""
import io,json,sys,tempfile,urllib.parse
from pathlib import Path
from unittest.mock import patch
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import numpy as np
import pandas as pd
from jilfema import episuite as E,online,project
from jilfema.ms import props as P

FIXTURE=Path(__file__).parent/'data'/'episuite'/'clarithromycin.json'


def base():return P.table(['clarithromycin'],7,[])[0]


def saved():return E.envelope(json.loads(FIXTURE.read_text()),base().iloc[0],E.BASE+'/api/submit?cas=81103-11-9','1.1.0','2026-11-14T01:00:00+00:00')


def test_four_classes_reproduce_user_screenshot_and_keep_endpoints():
    rec=saved();d=E.toxicity([rec])
    fish=d[(d.Organism=='Fish') & (d.Duration=='96-hr') & (d.Endpoint=='LC50')]
    assert set(fish['ECOSAR class'])=={'Aliphatic Amines','Esters','Neutral Organics','Ketone alcohols'}
    np.testing.assert_allclose(fish['Concentration (mg/L)'],[24.85,18.,55.81,5.13],atol=.005)
    assert fish.Warnings.str.contains('solubility').all()
    assert 'ChV' in set(d.Endpoint) and '14-day' in set(d.Duration)
    assert '72-hr' not in set(d.Duration)  # no renaming 96h algae to 72h
    assert not fish['Model alerts'].eq('[]').all()
    props=E.properties([rec]);lk=props[(props.Property=='Log Kow') & (props.Role=='Selected')].iloc[0]
    assert lk.Value==3.16 and lk['Evidence type']=='EXPERIMENTAL' and lk.Reference
    assert 'BIOWIN' in ' '.join(props.Property).upper()


def test_opt_in_cas_override_identity_and_cache_transport():
    row=base().iloc[0];payload=json.loads(FIXTURE.read_text());calls=[]
    def fetch(url,**kw):
        calls.append(url)
        return payload if '/submit?' in url else {'info':{'version':'1.1.0'}}
    with patch.object(online,'fetch',side_effect=fetch):
        r=E.lookup(row);q=urllib.parse.parse_qs(urllib.parse.urlparse(calls[0]).query)
        assert q['cas']==['81103-11-9'] and 'logKow' not in q and 'smiles' not in q
        calls.clear();E.lookup(row,prefer_cas=False,overrides=True,extended=True)
        q=urllib.parse.parse_qs(urllib.parse.urlparse(calls[0]).query)
        assert 'smiles' in q and float(q['logKow'][0])==row['Log Kow']
        assert 'physicalProperties' in q['modules'][0]
    assert E.matched([r],base())
    altered=base();altered['SMILES']='c1ccccc1'
    assert not E.matched([r],altered)
    try:E.envelope(payload,altered.iloc[0])
    except ValueError:pass
    else:raise AssertionError('wrong chemical attached')
    with patch.object(online,'enabled',return_value=False):
        try:E.lookup(row)
        except online.OnlineOff:pass
        else:raise AssertionError('online request allowed while disabled')


def test_json_csv_and_project_roundtrip():
    r=saved();out=E.import_json(json.dumps([r]),base())
    pd.testing.assert_frame_equal(E.toxicity(out),E.toxicity([r]))
    csv=pd.DataFrame({'SMILES':[r['payload']['chemicalProperties']['smiles']], 'QSAR Class':['Esters'],
        'Organism':['Fish'],'Duration':['96-hr'],'Endpoint':['LC50'],'Concentration (mg/L)':[18.],
        'Max Log Kow':[5.],'Flags':['aboveWaterSolubility']})
    out=E.import_csv(csv.to_csv(index=False).encode(),base())
    assert E.toxicity(out)['Concentration (mg/L)'].iloc[0]==18.
    assert E.toxicity(out)['Import note'].str.contains('import time').all()
    state={'ep_epi_records':[r],'ep_chart_labels':{'Clarithromycin':'Clarithromycin'}}
    loaded=project.read(project.build(state,'EPI evidence'))
    out={};project.apply(out,loaded)
    assert out['ep_epi_records']==[r] and out['ep_chart_labels']==state['ep_chart_labels']
    project.apply(out,project.read(project.build({},'Empty')))
    assert 'ep_epi_records' not in out and 'ep_chart_labels' not in out


def test_bcf_alternatives_and_extended_fate_properties():
    p=E.properties([saved()])
    bcf=p[(p.Property=='BCF') & (p.Role=='Estimated')].iloc[0]
    assert bcf.Value==56.49 and bcf.Units=='L/kg'
    variants=p[p['Model / source']=='BCFBAF / Arnot–Gobas']
    assert len(variants)>=12
    assert variants.Property.str.contains('trophic').any()
    assert variants.Property.str.contains('zero').any()
    extended=json.loads((FIXTURE.parent/'clarithromycin-extended.json').read_text())
    ext=E.properties([E.envelope(extended,base().iloc[0])])
    for field in ['Melting point','Boiling point','Vapour pressure',"Henry's law constant",'Log Koa','Atmospheric half-life','Model-river volatilisation half-life']:
        assert field in set(ext.Property),field
    assert ext.loc[(ext.Property=='Melting point') & (ext.Role=='Selected'),'Value'].iloc[0]==220.
    assert 'Hydrolysis half-life' not in set(ext.Property)  # source only detected a group; no valid rate


def test_uploaded_name_is_not_replaced_by_smiles():
    from jilfema.modules.props_page import uploaded_compounds,_apply_upload_columns
    smi=base().SMILES.iloc[0]
    upload=pd.DataFrame({'Compound name':['Clarithromycin'],'SMILES':[smi],'CAS':['81103-11-9']})
    resolved=uploaded_compounds(upload,'Compound name','SMILES')
    computed,missing=P.table(resolved,7,[])
    computed=_apply_upload_columns(computed,upload.set_index('Compound name'),resolved)
    assert not missing and computed.Compound.tolist()==['Clarithromycin']
    assert computed.SMILES.iloc[0] and computed['CAS No'].iloc[0]=='81103-11-9'


def test_epi_ui_colours_keep_compound_axis():
    from streamlit.testing.v1 import AppTest
    rec=saved()
    with tempfile.TemporaryDirectory() as folder:
        file=Path(folder)/'app.py'
        file.write_text("import json,streamlit as st\nfrom jilfema.modules.episuite_page import render\nfrom jilfema.ms import props as P\n"+
                        f"st.session_state.setdefault('ep_epi_records',json.loads({json.dumps([rec])!r}))\n"+
                        "render(P.table(['clarithromycin'],7,[])[0])\n")
        at=AppTest.from_file(str(file),default_timeout=90).run()
        assert not at.exception,at.exception
        at.radio(key='ep_epi_colour_mode').set_value('Custom colours').run()
        assert at.color_picker
        at.color_picker[0].set_value('#123456').run()
        assert not at.exception,at.exception
        gallery=at.session_state['_gallery']
        figure=next(v['fig'] for v in gallery.values() if 'ECOSAR fish' in v['title'])
        assert figure.data[0].marker.color=='#123456'
        assert list(figure.data[0].x)==['Clarithromycin']


def test_raw_smiles_chart_name_and_local_colours():
    from streamlit.testing.v1 import AppTest
    raw=base().iloc[0].to_dict();raw['Compound']=raw['SMILES']
    # Production page with a structure-only input: chart defaults to a short editable label.
    code="import streamlit as st,pandas as pd\nfrom jilfema.modules import ecopredict_page as P\n"
    code+="from jilfema.ms import props\n"
    code+=f"base=props.table([{raw['SMILES']!r}],7,[])[0]\n"
    code+="st.session_state.setdefault('ep_base',base)\nP.S=st.session_state\nP.page()\n"
    at=AppTest.from_string(code,default_timeout=90).run()
    assert not at.exception,at.exception
    gallery=at.session_state['_gallery']
    fig=next(v['fig'] for v in gallery.values() if 'Aquatic effect concentrations' in v['title'])
    assert list(fig.data[0].y)==['Compound 1']
    assert fig.data[0].orientation=='h' and fig.layout.xaxis.type=='log'
    at.radio(key='ep_endpoint_colour_mode').set_value('Custom colours').run()
    picker=next(p for p in at.color_picker if p.label=='Fish')
    picker.set_value('#654321').run()
    assert not at.exception,at.exception
    fig=next(v['fig'] for v in at.session_state['_gallery'].values() if 'Aquatic effect concentrations' in v['title'])
    assert fig.data[0].marker.color=='#654321'


def test_exact_inputs_refresh_comparison_and_other_organisms():
    record=saved();inputs=E.inputs_table([record]).iloc[0]
    assert inputs['Identity input']=='CAS' and inputs['Selected log Kow']==3.16
    assert np.isclose(inputs['EPI molecular weight (g/mol)'],747.9727172851562)
    nullable=json.loads(json.dumps(record));nullable['payload']['logKow']['selectedValue']=None
    nullable['payload']['waterSolubilityFromLogKow']=None
    assert pd.isna(E.inputs_table([nullable]).iloc[0]['Selected log Kow'])
    assert not E.toxicity([nullable]).empty
    calls=[]
    payload=json.loads(FIXTURE.read_text())
    def fetch(url,**kw):
        calls.append((url,kw));return payload if '/submit?' in url else {'info':{'version':'fixture'}}
    with patch.object(online,'fetch',side_effect=fetch):fresh=E.lookup(base().iloc[0],refresh=True)
    assert all(kw['cache_days']==0 for _,kw in calls)
    assert fresh['Request inputs']['cas']=='81103-11-9' and fresh['Cache policy'].startswith('Bypass')
    changed=json.loads(json.dumps(record));target=changed['payload']['ecosar']['modelResults'][0]
    target['concentration']=float(target['concentration'])*1.02
    compared=E.compare_results([changed],[record])
    differences=compared['Difference (% of reference)']
    assert np.isclose(differences.max(),2.) and np.isclose(differences.min(),0.)
    assert E.toxicity([record]).iloc[0]['Concentration (mg/L)']!=E.toxicity([changed]).iloc[0]['Concentration (mg/L)']
    from jilfema.modules.episuite_page import endpoint_figure
    table=E.toxicity([record]);daph=table[table.Organism.eq('Daphnid') & table.Duration.eq('48-hr')]
    fig=endpoint_figure(daph,{'Clarithromycin':'Clarithromycin'},{},'Horizontal')
    assert fig.layout.xaxis.type=='log' and 'daphnid' in fig.layout.title.text
    assert all(trace.orientation=='h' for trace in fig.data)
    algae=table[table.Organism.eq('Green Algae') & table.Duration.eq('96-hr')]
    assert len(endpoint_figure(algae,{},{}).data)>0
    mixed=endpoint_figure(pd.concat([algae,daph]),{},{});assert all(' · ' in trace.name for trace in mixed.data)


if __name__=='__main__':
    for name,fn in list(globals().items()):
        if name.startswith('test_'):fn();print('passed:',name,flush=True)
