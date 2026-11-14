"""Separate cyanobacteria/AR/ER endpoint contexts and user table/chart filters."""
import json,sys,tempfile
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import pandas as pd
import numpy as np
from jilfema import ecotox_endpoints as E,ecopredict,project
from jilfema.ms import props as P


def base():return pd.DataFrame([P.properties('Demo A','c1ccccc1',7,[]),P.properties('Demo B','CCO',7,[])])


def evidence():
    return pd.DataFrame([
        {'Compound':'Demo A','Group':'Cyanobacteria','Endpoint':'EC50','Value':20.,'Units':'µg/L','Qualifier':'=','Species / strain':'Synthetic cyanobacterium','Duration (h)':72.,'Evidence type':'Measured','Reference':'Synthetic test only','Source':'Synthetic study'},
        {'Compound':'Demo A','Group':'Cyanobacteria','Endpoint':'EC10','Value':2.,'Units':'µg/L','Qualifier':'=','Species / strain':'Synthetic cyanobacterium','Duration (h)':72.,'Reference':'Synthetic test only','Source':'Synthetic study'},
        {'Compound':'Demo B','Group':'AR','Endpoint':'EC50','Value':.5,'Units':'µM','Qualifier':'=','Assay mode':'Agonist','Receptor subtype':'AR','Reference':'Synthetic test only','Source':'Synthetic assay'},
        {'Compound':'Demo B','Group':'ER','Endpoint':'EC50','Value':8.,'Units':'pEC50','Qualifier':'=','Assay mode':'Agonist','Receptor subtype':'ERα / ESR1','Reference':'Synthetic test only','Source':'Synthetic assay'},
        {'Compound':'Demo B','Group':'ER','Endpoint':'IC50','Value':.3,'Units':'µM','Qualifier':'<','Assay mode':'Antagonist','Receptor subtype':'ERβ / ESR2','Reference':'Synthetic antagonist test','Source':'Synthetic assay'}])


def test_unit_conversion_endpoint_separation_and_no_synthetic_predictions():
    records=E.import_rows(evidence(),base())
    assert records[0]['Concentration']==.02 and records[0]['Concentration units']=='mg/L'
    assert records[2]['Concentration']==500 and records[2]['Concentration units']=='nM'
    assert records[3]['Concentration']==10.
    assert records[4]['Endpoint']=='IC50' and records[4]['Normalised qualifier']=='<'
    local=ecopredict.table(base())
    table=E.combined(base(),local,records)
    assert E.filtered(table,['Demo A'],['Cyanobacteria'],[50],['EC']).Concentration.tolist()==[.02]
    assert E.filtered(table,['Demo A'],['Cyanobacteria'],[10],['EC']).Concentration.tolist()==[.002]
    assert E.filtered(E.local_rows(local),['Demo A'],['Cyanobacteria','AR','ER'],[10,50],['EC']).empty
    assert E.filtered(E.local_rows(local),['Demo A'],['Fish'],[50],['LC']).Endpoint.tolist()==['LC50']
    assert E.filtered(E.local_rows(local),['Demo A'],['Fish'],[10],['LC']).empty
    # Additional assay values do not feed a local aquatic minimum or PNEC.
    assert all(local['Lowest L(E)C50 (mg/L)']==ecopredict.table(base())['Lowest L(E)C50 (mg/L)'])


def test_qualifiers_dedup_and_project_source_identity():
    data=evidence().iloc[[3]].copy();data['Qualifier']='<'
    records=E.import_rows(data,base());assert records[0]['Normalised qualifier']=='>'
    assert len(E.merge(records,E.import_rows(data,base())))==1
    wrong=evidence().iloc[[2]].copy();wrong['Receptor subtype']='ERα / ESR1'
    try:E.import_rows(wrong,base())
    except ValueError:pass
    else:raise AssertionError('ER subtype assigned to AR')
    data['Endpoint']='IC50'
    try:E.import_rows(data,base())
    except ValueError:pass
    else:raise AssertionError('pEC50 applied to IC50')
    changed=base();changed.loc[0,'SMILES']='CCC'
    cyano=E.import_rows(evidence().iloc[:2],base());assert not E.current(cyano,changed)
    loaded=project.read(project.build({'ec_extra_records':cyano},'Endpoint test'));out={};project.apply(out,loaded)
    assert out['ec_extra_records']==cyano
    project.apply(out,project.read(project.build({},'Empty')));assert 'ec_extra_records' not in out


def test_explicit_toolbox_mapping_preserves_type_and_rejects_ranges():
    source={'Compound':'Demo A','Kind':'QSAR prediction','Endpoint':'Source model EC50','Value':'.7','Unit':'mg/L','Qualifier':'<','MinValue':None,'MaxValue':None,'Source URL':'http://127.0.0.1:61410/api/v6/example','MetaData':'Source strain, 72 h','Reference':'Synthetic reference','Domain check':'Outside','DataType':'Predicted'}
    records=E.toolbox_entry(source,base(),'Cyanobacteria','EC50','Synthetic strain',72,'Growth inhibition')
    assert records[0]['Qualifier']=='<' and records[0]['Evidence type']=='Predicted'
    assert 'Outside' in records[0]['Notes'] and 'Source strain' in records[0]['Reference']
    try:E.toolbox_entry(source,base(),'Cyanobacteria','EC10')
    except ValueError:pass
    else:raise AssertionError('EC50 relabelled EC10')
    source['MinValue']='.3'
    try:E.toolbox_entry(source,base(),'Cyanobacteria','EC50')
    except ValueError:pass
    else:raise AssertionError('range recast as point')


def test_filters_and_cyano_only_chart():
    from streamlit.testing.v1 import AppTest
    records=E.import_rows(evidence(),base())
    with tempfile.TemporaryDirectory() as folder:
        path=Path(folder)/'app.py'
        code="import json,streamlit as st,pandas as pd\nfrom jilfema.modules.ecotox_endpoints_page import render\nfrom jilfema import ecopredict\nfrom jilfema.ms import props as P\n"
        code+="base=pd.DataFrame([P.properties('Demo A','c1ccccc1',7,[]),P.properties('Demo B','CCO',7,[])])\n"
        code+=f"st.session_state.setdefault('ec_extra_records',json.loads({json.dumps(records)!r}))\n"
        code+="render(base,ecopredict.table(base),{'Demo A':'Demo A','Demo B':'Demo B'})\n"
        path.write_text(code)
        at=AppTest.from_file(str(path),default_timeout=90).run()
        assert not at.exception,at.exception
        at.multiselect(key='ep_endpoint_plot_groups').set_value(['Cyanobacteria']).run()
        assert not at.exception,at.exception
        figure=next(v['fig'] for k,v in at.session_state['_gallery'].items() if k.endswith('|ep_endpoint_plot_mg_L'))
        assert len(figure.data)==1 and 'Cyanobacteria' in figure.data[0].name
        assert list(figure.data[0].y)==['Demo A'] and list(figure.data[0].x)==[.02]
        assert figure.layout.xaxis.type=='log' and figure.data[0].orientation=='h'
        at.radio(key='ep_endpoint_chart_layout').set_value('Vertical').run()
        assert not at.exception,at.exception
        vertical=next(v['fig'] for k,v in at.session_state['_gallery'].items() if k.endswith('|ep_endpoint_plot_mg_L'))
        assert list(vertical.data[0].x)==['Demo A'] and list(vertical.data[0].y)==[.02] and vertical.layout.yaxis.type=='log'
        at.radio(key='ep_endpoint_chart_layout').set_value('Horizontal').run()
        at.selectbox(key='ep_endpoint_level').set_value('10%').run()
        table=at.session_state['ep_endpoint_table']
        assert set(table['Effect level (%)'])=={10} and table.Compound.tolist()==['Demo A']
        at.selectbox(key='ep_endpoint_compound_mode').set_value('Select compounds').run()
        at.multiselect(key='ep_endpoint_compounds').set_value(['Demo B']).run()
        assert at.session_state['ep_endpoint_table'].empty
        at.selectbox(key='ep_endpoint_level').set_value('50%').run()
        at.multiselect(key='ep_endpoint_groups').set_value(['AR','ER']).run()
        at.multiselect(key='ep_endpoint_plot_groups').set_value(['AR','ER']).run()
        assert not at.exception,at.exception
        figure=next(v['fig'] for k,v in at.session_state['_gallery'].items() if k.endswith('|ep_endpoint_plot_nM'))
        assert len(figure.data)==2 and {float(t.x[0]) for t in figure.data}=={500.,10.}
        assert all('Antagonist' not in t.name for t in figure.data)  # qualified IC50 excluded from exact bars


if __name__=='__main__':
    for name,fn in list(globals().items()):
        if name.startswith('test_'):fn();print('passed:',name,flush=True)
