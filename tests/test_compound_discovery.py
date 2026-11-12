"""Online discovery controls and traceable offline structures; no network in tests."""
import os
import sys
import tempfile
from pathlib import Path
from unittest.mock import patch
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import numpy as np
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors
from jilfema import compound_search as S, online, ecopredict
from jilfema.ms import compounds as C, props as P, chem

ROW = {'Name':'Caffeine', 'Formula':'C8H10N4O2', 'SMILES':'Cn1c(=O)c2c(ncn2C)n(C)c1=O',
       'Identifier':'PubChem CID 2519','InChIKey':'RYYVLZVUVIJVGH-UHFFFAOYSA-N','Source':'PubChem'}


def test_offline_never_requests():
    with patch.object(online, 'enabled', return_value=False), patch.object(online, 'pubchem_name') as net:
        try:
            S.search('Caffeine')
        except online.OnlineOff:
            pass
        else:
            raise AssertionError('Disabled lookup was accepted')
        net.assert_not_called()


def test_name_cid_formula_mass_and_references():
    with patch.object(online,'enabled',return_value=True), patch.object(S.time,'sleep'), \
         patch.object(online,'pubchem_name',return_value=[ROW]) as name, \
         patch.object(online,'_pubchem_props',return_value=[ROW]) as cid, \
         patch.object(online,'pubchem_formula',return_value=[ROW]) as formula, \
         patch.object(online,'pubchem_mass',return_value=[ROW]) as mass:
        rows, notes = S.search('Caffeine\n58-08-2\nCID 2519\nCaffeine')
        assert len(rows)==1 and not notes and name.call_count==2
        cid.assert_called_once_with('compound/cid/2519')
        assert rows[0]['Source URL'].endswith('/2519') and rows[0]['Accessed (UTC)'] in rows[0]['Reference']
        S.search('C8H10N4O2','Formula',3)
        formula.assert_called_once_with('C8H10N4O2',max_records=3)
        S.search('194.0804','Neutral mass',4,ppm=10)
        mass.assert_called_once_with(194.0804,ppm=10.0,max_records=4)
        base, missing=P.table(S.resolved_frame(rows),7,[])
        assert not missing and base['Reference'].iloc[0]==rows[0]['Reference']
        predicted=ecopredict.table(base)
        assert rows[0]['Source URL'] in predicted['Sources'].iloc[0]
        assert 'narcosis QSARs' in predicted['Sources'].iloc[0]


def test_random_bounded_and_not_local_examples():
    with patch.object(online,'enabled',return_value=True), patch.object(S.time,'sleep'), \
         patch.object(online,'_pubchem_props',return_value=[]) as fetch:
        rows,msgs=S.search('', 'Random examples', count=3, seed=42)
        assert rows==[] and msgs and fetch.call_count==9
        ids=[int(c.args[0].rsplit('/',1)[1]) for c in fetch.call_args_list]
        assert len(set(ids))==9 and min(ids)>0 and max(ids)<=1_000_000


def test_offline_reference_structures_and_saved_reuse():
    data=C.extended_compounds()
    assert len(data)>=60 and data['Name'].is_unique
    antibiotic=data[data['Category'].str.startswith('Antibiotic')]
    assert len(antibiotic)>=35 and antibiotic['Category'].nunique()>=10
    for row in data.to_dict('records'):
        mol=Chem.MolFromSmiles(row['SMILES'])
        assert mol is not None,row['Name']
        assert chem.parse_formula(rdMolDescriptors.CalcMolFormula(mol))==chem.parse_formula(row['Formula']),row['Name']
        assert row['Identifier'].split()[-1] in row['Source URL']
        assert row['Source URL'] in row['Reference'] and row['Accessed (UTC)']
    sample=data.loc[data['Name']=='Ceftriaxone'].to_dict('records')
    with tempfile.TemporaryDirectory() as home, patch.object(C,'DB_DIR',home):
        C.add_compounds(sample,'Online compounds')
        loaded=C.load('Online compounds')
        assert loaded['Reference'].iloc[0]==sample[0]['Reference']
        frame=S.resolved_frame(loaded.to_dict('records'))
        base,missing=P.table(frame,7,[])
        assert not missing and base['Source URL'].iloc[0]==sample[0]['Source URL']
        assert base['Category/Use'].iloc[0].startswith('Antibiotic')


def test_online_prediction_and_offline_class_input():
    from streamlit.testing.v1 import AppTest
    import pandas as pd
    from jilfema import security
    with tempfile.TemporaryDirectory() as home, patch.object(C,'DB_DIR',home), \
         patch.object(security,'HOME',home), patch.object(security,'LOG',os.path.join(home,'log.txt')), \
         patch.object(online,'SETTINGS',os.path.join(home,'online.json')), \
         patch.object(online,'CACHE',os.path.join(home,'cache')), \
         patch.object(online,'enabled',return_value=True), \
         patch.object(online,'pubchem_name',return_value=[ROW]):
        script = "from jilfema.modules.ecopredict_page import page\npage()"
        at=AppTest.from_string(script,default_timeout=120).run()
        at.radio(key='pp_how').set_value('Find compounds online').run()
        at.text_area(key='pp_online_query').input('Caffeine').run()
        at.button(key='pp_online_go').click().run()
        assert not at.exception, at.exception
        at.button(key='pp_online_save').click().run()
        assert 'Online compounds' in C.installed()
        at.button(key='ep_go').click().run()
        assert not at.exception, at.exception
        result=at.session_state['ep_result']
        assert len(result)==1 and result['Source URL'].iloc[0].endswith('/2519')
        assert result['Reference'].iloc[0] in result['Sources'].iloc[0]
        at.radio(key='pp_how').set_value('Saved compound list').run()
        at.selectbox(key='pp_saved_list').set_value(C.EXTENDED_NAME).run()
        at.selectbox(key='pp_class').set_value('Antibiotic / cephalosporin').run()
        at.button(key='ep_go').click().run()
        assert not at.exception, at.exception
        assert len(at.session_state['ep_result'])==6
        assert at.session_state['ep_result']['Reference'].str.contains('PubChem').all()


def test_online_finder_without_sample_data():
    from streamlit.testing.v1 import AppTest
    with patch.object(online,'enabled',return_value=False):
        at=AppTest.from_string("from jilfema.modules.ecotox import render\nrender(None)",default_timeout=120).run()
        at.selectbox(key='et_function').set_value('🌐 Find compounds online').run()
        assert not at.exception, at.exception
        assert any('Enable Online look-ups' in x.value for x in at.info)


if __name__=='__main__':
    for name, fn in list(globals().items()):
        if name.startswith('test_'):
            fn()
            print('passed:',name)
