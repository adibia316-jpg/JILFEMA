"""MoA identity, provenance and separation from EC50/structural alerts."""
import json,sys
from pathlib import Path
from unittest.mock import patch
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import pandas as pd
from jilfema import moa as M,online,project
from jilfema.ms import props as P


def base():return P.table(['clarithromycin','diclofenac'],7,[])[0]


def test_curated_structure_identity_and_unknown_fallback():
    b=base();records=M.offline(b)
    assert len(records)==2
    clar=next(r for r in records if r['Compound']=='Clarithromycin')
    assert '50S' in clar['Target'] and 'Bacterial' in clar['Biological context'] and clar['Source URL'].startswith('https://')
    assert 'EC50' in clar['Biological context'] or 'species' in clar['Biological context'] or 'organism' in clar['Biological context']
    alias=b.iloc[:1].copy();alias['Compound']='My compound label'
    assert M.offline(alias)[0]['Target']==clar['Target']
    altered=b.iloc[:1].copy();altered['SMILES']='CCO'
    assert not M.offline(altered)
    missing=M.table(altered,records)
    assert missing['Evidence type'].iloc[0]=='Not available' and 'No referenced' in missing.Mechanism.iloc[0]


def test_online_exact_identity_and_original_reference():
    row=base().iloc[0];ik=M.key(row)
    hits=[{'InChIKey':ik,'Identifier':'PubChem CID 84029'}]
    observation={'texts':['Synthetic database description of a mechanism.'],'Reference':json.dumps({'SourceName':'Synthetic source','SourceID':'test','URL':'https://example.org/test'})}
    with patch.object(online,'_pubchem_props',return_value=hits),patch.object(online,'_pug_observations',return_value=[observation]):
        records=M.online_mechanisms(row)
        assert records[0]['Evidence type'].startswith('Database-reported')
        assert 'Synthetic source' in records[0]['Reference']
        assert 'not inferred from EC50' in records[0]['Action type']
    with patch.object(online,'_pubchem_props',return_value=[{'InChIKey':'WRONG','Identifier':'PubChem CID 1'}]):
        try:M.online_mechanisms(row)
        except ValueError:pass
        else:raise AssertionError('wrong identity assigned')
    with patch.object(online,'enabled',return_value=False):
        try:M.online_mechanisms(row)
        except online.OnlineOff:pass
        else:raise AssertionError('online disabled ignored')


def test_manual_context_dedup_and_project_clear():
    b=base();entry=pd.DataFrame([{'Compound':'Clarithromycin','Mechanism':'Synthetic hypothesis, not a measured finding','Biological context':'Synthetic cyanobacteria test context','Target':'Unknown','Evidence type':'Hypothesis','Reference':'Synthetic test reference'}])
    records=M.import_rows(entry,b)
    assert len(M.merge(records,M.import_rows(entry,b)))==1
    again=M.import_rows(pd.DataFrame(records),b)
    assert again[0]['Accessed (UTC)']==records[0]['Accessed (UTC)']
    incomplete=entry.copy();incomplete['Biological context']=''
    try:M.import_rows(incomplete,b)
    except ValueError:pass
    else:raise AssertionError('context omitted')
    out={};project.apply(out,project.read(project.build({'moa_records':records},'Moa')))
    assert out['moa_records']==records
    project.apply(out,project.read(project.build({},'Empty')))
    assert 'moa_records' not in out
    wrong=entry.copy();wrong['InChIKey']='WRONG'
    try:M.import_rows(wrong,b)
    except ValueError:pass
    else:raise AssertionError('CSV identity mismatch ignored')
    changed=b.copy();changed.loc[0,'SMILES']='CCO'
    assert not M.current(records,changed)
    endpoint=pd.DataFrame({'Compound':['Clarithromycin'],'Endpoint':['EC50'],'Concentration':[1.]})
    assert M.linked_endpoints(endpoint,b,b).shape[0]==1
    assert M.linked_endpoints(endpoint,b,changed).empty


def test_ui_offline_does_not_infer_mechanism_from_endpoint():
    from streamlit.testing.v1 import AppTest
    code="import streamlit as st\nfrom jilfema.ms import props as P\nfrom jilfema.modules.moa_page import render\nrender(P.table(['clarithromycin'],7,[])[0],'test_moa')\n"
    with patch.object(online,'enabled',return_value=False):
        at=AppTest.from_string(code,default_timeout=90).run()
        assert not at.exception,at.exception
        assert at.button(key='test_moa_online').disabled
        assert '50S' in at.session_state['moa_table'].Target.iloc[0]
        at.checkbox(key='test_moa_structural').set_value(True).run()
        assert not at.exception,at.exception
        assert '50S' in at.session_state['moa_table'].Target.iloc[0]  # structural screen did not replace the mechanism


if __name__=='__main__':
    for name,fn in list(globals().items()):
        if name.startswith('test_'):fn();print('passed:',name,flush=True)
