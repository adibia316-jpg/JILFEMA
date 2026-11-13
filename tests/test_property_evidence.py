"""Synthetic provider fixtures: preferred source first, referenced gaps and explicit choices."""
import io,json,sys,tempfile
from pathlib import Path
from unittest.mock import patch
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import numpy as np
import pandas as pd
from jilfema import property_evidence as E,online
from jilfema.ms import props as P


def test_pka_does_not_mislabel_pkb():
    assert online.parse_pka(['pKb = 4.2'])==[]
    assert online.parse_pka(['pKa1 = 2.4; pKa2 = 7.4'])==[2.4,7.4]


def base():
    return pd.DataFrame([P.properties('Synthetic benzene example','c1ccccc1',7,[])])


def test_preferred_complete_avoids_other_provider_and_missing_fields_fall_back():
    pub={'CID':1,'Log Kow':2.1,'Water solubility (mol/L)':.01}
    ctx={'DTXSID':'SYNTHETIC_TEST','Log Kow':9.,'Water solubility (mol/L)':.02,'Water solubility (mol/L) source':'CompTox experimental'}
    with patch.object(online,'settings',return_value={'comptox_key':'fixture'}), \
         patch.object(online,'pubchem_details',return_value=pub),patch.object(online,'comptox_properties',return_value=ctx) as secondary:
        out,msg=E.enrich(base(),7,fragments=False)
        secondary.assert_not_called();assert not msg and out['Log Kow'].iloc[0]==2.1
    with patch.object(online,'settings',return_value={'comptox_key':'fixture'}), \
         patch.object(online,'pubchem_details',return_value={'CID':1,'Log Kow':2.1}),patch.object(online,'comptox_properties',return_value=ctx) as secondary:
        out,msg=E.enrich(base(),7,fragments=False)
        assert secondary.call_count==1 and out['Log Kow'].iloc[0]==2.1
        assert out['Water solubility (mol/L)'].iloc[0]==.02
        assert 'PubChem' in out['Log Kow source'].iloc[0] and 'CompTox' in out['Water solubility (mol/L) source'].iloc[0]
        ledger=E.records(out[E.LEDGER].iloc[0]);assert len([r for r in ledger if r['Property']=='Log Kow'])==3
    with patch.object(online,'settings',return_value={'comptox_key':'fixture'}), \
         patch.object(online,'pubchem_details',return_value=pub) as fallback,patch.object(online,'comptox_properties',return_value=ctx):
        out,_=E.enrich(base(),7,fragments=False,preferred='CompTox')
        fallback.assert_not_called();assert out['Log Kow'].iloc[0]==9.


def test_multiple_references_same_value_and_no_silent_average():
    row=base().iloc[0].to_dict();ledger=E.seed(row)
    a=E.evidence(row['Compound'],'Log Kow',2.5,'Source A',url='https://example.org/a',reference='Synthetic study A')
    b=E.evidence(row['Compound'],'Log Kow',2.5,'Source B',url='https://example.org/b',reference='Synthetic study B')
    for r in ledger:
        if r['Property']=='Log Kow':r['Selected']=False
    a['Selected']=b['Selected']=True
    out=E.apply(row,ledger+[a,b])
    assert out['Log Kow']==2.5 and 'example.org/a' in out[E.SUMMARY] and 'example.org/b' in out[E.SUMMARY]
    b['Value']=4.
    try:E.apply(row,ledger+[a,b])
    except ValueError as exc:assert 'one value' in str(exc)
    else:raise AssertionError('Conflicting values were combined')


def test_normalization_import_pins_bounds_and_unknown_reference_parameters():
    table=base();name=table['Compound'].iloc[0]
    values=pd.DataFrame([{'Compound':name,'Property':'Water solubility (mol/L)','Value':100,'Units':'mg/L','Provider':'Synthetic source',
                          'Record URL':'https://example.org/study','Reference':'Synthetic only'},
                         {'Compound':name,'Property':'Melting point','Value':5.5,'Units':'deg C','Provider':'Synthetic source',
                          'Record URL':'https://example.org/study'}])
    out=E.import_evidence(table,values);ledger=E.records(out[E.LEDGER].iloc[0])
    item=next(r for r in ledger if r['Provider']=='Synthetic source' and r['Property']=='Water solubility (mol/L)')
    assert np.isclose(item['Value'],.1/table['Molecular weight (g/mol)'].iloc[0])
    assert '100' in item['Conditions / original text'] and 'mg/L' in item['Conditions / original text']
    assert any(r['Property']=='Melting point' for r in ledger)
    assert E.normalized('Water solubility (mol/L)',-3,'log10(mol/L)',78)==.001
    assert np.isclose(E.normalized('Fish 96 h LC50 measured (mg/L)',2,'uM',78),.156)
    edited=table[['Log Kow']].copy();edited['Log Kow']=1.7
    changed=E.capture_edits(table,edited,['Log Kow'])
    current=E.seed(changed.iloc[0]);assert any(r['Pinned'] and r['Selected'] and r['Value']==1.7 for r in current)
    for r in current:
        if r['Selected'] and r['Property']=='Log Kow':r['Qualifier']='<'
    try:E.apply(changed.iloc[0],current)
    except ValueError:pass
    else:raise AssertionError('A bound became an exact value')


def test_official_comptox_schema_units_individual_records_and_references():
    payloads=[[{'dtxsid':'SYNTHETIC_TEST','casrn':'','preferredName':'Synthetic','smiles':'c1ccccc1'}],
              [{'propName':'LogKow','propValue':2.1,'propUnit':'dimensionless','lsCitation':'Synthetic paper','lsDoi':'10.0000/test'},
               {'propName':'LogKow','propValue':2.3,'propUnit':'dimensionless','sourceName':'Second synthetic paper'}],
              [{'propName':'Water Solubility','propValue':-3,'propUnit':'log10(mol/L)','modelName':'Synthetic model','modelId':1},
               {'propName':'Water Solubility','propValue':1,'propUnit':'unsupported unit'}]]
    with patch.object(online,'settings',return_value={'comptox_key':'fixture'}),patch.object(online,'fetch',side_effect=payloads) as fetch:
        data=online.comptox_properties('Synthetic')
    entries=data['Property observations'];assert len(entries)==3 and data['Warnings']
    assert data['Log Kow']==2.1 and data['Water solubility (mol/L)']==.001
    assert '10.0000/test' in entries[0]['Reference'] and entries[2]['Evidence type']=='Predicted'
    assert '/property/experimental/' in fetch.call_args_list[1].args[0]
    assert '/property/predicted/' in fetch.call_args_list[2].args[0]


def test_shared_ui_preferred_gap_fill_and_library_roundtrip():
    from streamlit.testing.v1 import AppTest
    from jilfema.ms import compounds as C
    from jilfema import security
    with tempfile.TemporaryDirectory() as home,patch.object(C,'DB_DIR',home),patch.object(security,'HOME',home), \
         patch.object(security,'LOG',home+'/log'),patch.object(online,'enabled',return_value=True), \
         patch.object(online,'settings',return_value={'comptox_key':'synthetic fixture'}), \
         patch.object(online,'pubchem_details',return_value={'CID':1,'Log Kow':1.88,'pKa values':[9.7]}), \
         patch.object(online,'comptox_properties',return_value={'DTXSID':'SYNTHETIC_TEST','Water solubility (mol/L)':.02}):
        at=AppTest.from_string('from jilfema.modules.props_page import render\nrender()',default_timeout=120).run()
        at.text_area(key='pp_text').input('Metoprolol').run()
        at.button(key='pp_go').click().run()
        at.button(key='pp_full').click().run()
        assert not at.exception,at.exception
        table=at.session_state['pp_table']
        assert table['Log Kow'].iloc[0]==1.88 and table['Water solubility (mol/L)'].iloc[0]==.02
        assert 'PubChem' in table['Log Kow source'].iloc[0] and 'CompTox' in table['Water solubility (mol/L) source'].iloc[0]
        at.button(key='pp_sources_save_library').click().run()
        assert 'Referenced compounds' in C.installed()
        again,missing=P.table(['Metoprolol'],7,[])
        assert not missing and again['Log Kow'].iloc[0]==1.88 and again['Water solubility (mol/L)'].iloc[0]==.02
        assert E.records(again[E.LEDGER].iloc[0])


if __name__=='__main__':
    for name,fn in list(globals().items()):
        if name.startswith('test_'):fn();print('passed:',name,flush=True)
