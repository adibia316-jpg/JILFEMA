"""Provider fixtures and reviewed endpoint transfer; no live service dependency."""
import io,json,sys,tempfile,hashlib
from pathlib import Path
from unittest.mock import patch
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import pandas as pd
import numpy as np
from jilfema import ecotox_sources as X,ecotox_endpoints as E,online,project,bibliography as B,security
from jilfema.ms import sources as M,compounds as C,library as L


def base():
    return pd.DataFrame([{'Compound':'Demo','SMILES':'CCO','Molecular weight (g/mol)':46.07,'CAS No':'64-17-5'}])


def reject(fn):
    try:fn()
    except ValueError:return
    raise AssertionError('Invalid evidence accepted')


def test_connectors_keep_reported_context_and_bounded_requests():
    candidate={'molecules':[{'molecule_chembl_id':'CHEMBL1','pref_name':'Demo','molecule_structures':{'canonical_smiles':'CCO','standard_inchi_key':'DEMO'}}]}
    activity={'activities':[{'activity_id':123,'standard_type':'IC50','standard_value':'25','standard_units':'nM','standard_relation':'<',
               'assay_chembl_id':'CHEMBL2','assay_organism':'Homo sapiens','target_chembl_id':'CHEMBL3','assay_description':'Estrogen receptor assay',
               'document_chembl_id':'CHEMBL4','data_validity_comment':'Review required'}],'page_meta':{'total_count':999}}
    with patch.object(online,'fetch',return_value=candidate):assert X.chembl_molecules('Demo')[0]['SMILES']=='CCO'
    with patch.object(online,'fetch',return_value=activity) as fetch:
        rows,total=X.chembl_activities(base().iloc[0],'CHEMBL1',10)
        assert 'limit=10' in fetch.call_args.args[0] and total==999
    r=rows[0]
    assert r['Endpoint']=='IC50' and r['Qualifier']=='<' and 'Group' not in r
    assert r['Duration (h)'] is None and r['Evidence type']=='Unspecified'
    assert 'CHEMBL4' in r['Reference'] and json.loads(r['Original record'])['activity_id']==123
    context={'Group':'ER','Evidence type':'Measured','Assay mode':'Antagonist','Qualifier':'<','Receptor subtype':'ERα / ESR1'}
    result=X.confirmed(r,base(),context)[0]
    assert result['Endpoint']=='IC50' and result['Normalised qualifier']=='<' and np.isclose(result['Concentration'],25)
    assert 'Original source record: 123' in result['Notes']
    changed=base();changed['SMILES']='CCC';reject(lambda:X.confirmed(r,changed,context))
    unknown={**r,'Qualifier':''};reject(lambda:X.confirmed(unknown,base(),{k:v for k,v in context.items() if k!='Qualifier'}))
    reject(lambda:X.confirmed(r,base(),{**context,'Endpoint':'EC50'}))
    reject(lambda:X.confirmed(r,base(),{**context,'Qualifier':'='}))
    assert len(X.merge(rows,rows))==1
    assert len(X.merge(rows,[{**r,'Source':'Other provider'}]))==2
    reject(lambda:X.chembl_activities(base().iloc[0],'CHEMBL1&limit=999'))


def test_literature_is_not_an_effect_measurement():
    payload={'hitCount':10,'resultList':{'result':[{'id':'123','source':'MED','title':'Synthetic paper','authorString':'Example, A.',
               'pubYear':'2024','doi':'10.0000/synthetic','journalInfo':{'journal':{'title':'Synthetic journal'}},'abstractText':'EC50 is discussed.'}]}}
    with patch.object(online,'fetch',return_value=payload):rows,total=X.literature(base().iloc[0],'Demo AND EC50')
    assert total==10 and rows[0]['DOI']=='10.0000/synthetic' and 'Value' not in rows[0]
    reject(lambda:X.confirmed(rows[0],base(),{'Group':'Fish','Endpoint':'EC50','Value':1,'Units':'mg/L'}))
    with patch.object(online,'fetch',return_value={'version':'6.9'}):reject(lambda:X.literature(base().iloc[0],'Demo'))
    with patch('jilfema.bio_online.search_literature',return_value=([{'PMID':'456','Source':'PubMed','Reference':'Synthetic paper'}],1)):
        rows,total=X.literature(base().iloc[0],'Demo','PubMed');assert rows[0]['Source record ID']=='456'


def test_norman_thresholds_are_not_ec50():
    payload={'NORMAN SusDat ID':'NS00000001','Compound name':'Demo','CAS RN':'64-17-5','Lowest PNEC Freshwater [µg/l]':'0.02'}
    with patch.object(online,'fetch',return_value=payload):rows=X.norman_thresholds(base().iloc[0],'NS00000001')
    assert rows[0]['Reported value']=='0.02' and 'Endpoint' not in rows[0]
    reject(lambda:X.confirmed(rows[0],base(),{'Group':'Fish','Endpoint':'EC50','Value':.02,'Units':'mg/L'}))
    payload['CAS RN']='different'
    with patch.object(online,'fetch',return_value=payload):reject(lambda:X.norman_thresholds(base().iloc[0],'NS00000001'))


def test_mapped_exports_keep_provenance_and_project_references():
    table=pd.DataFrame({'Compound':['Demo'],'Endpoint':['EC50'],'Value':[.2],'Units':['mg/L'],'Reference':['Original study'],
                        'Qualifier':['>'],'Source record ID':['Study-1'],'Notes':['Reliability 2; OECD guideline']})
    rows=X.import_staged(table,base(),'ECHA CHEM','study.xlsx',{'Source URL':'https://example.org/record'})
    assert 'OECD guideline' in rows[0]['Notes'] and 'Original record' in rows[0]
    several=pd.concat([table,table.assign(Endpoint='LC50',Value=1.3)],ignore_index=True)
    observations=X.import_staged(several,base(),'ECHA CHEM','study.xlsx')
    assert len(X.merge([],observations))==2 and len(X.merge(observations,observations))==2
    assert observations[0]['Source record ID']==observations[1]['Source record ID']
    assert observations[0]['Source observation ID']!=observations[1]['Source observation ID']
    result=X.confirmed(rows[0],base(),{'Group':'Daphnia','Evidence type':'Measured'})[0]
    assert result['Concentration']==.2 and result['Normalised qualifier']=='>' and result['Source']=='ECHA CHEM'
    assert result['Reference']=='Original study' and 'Reliability 2' in result['Notes']
    added=X.import_staged(table.drop(columns='Reference'),base(),'ECOTOX','export.csv')
    assert X.confirmed(added[0],base(),{'Group':'Fish','Evidence type':'Measured','Reference':'Added verified study','Source URL':'https://example.org/study'})[0]['Reference']=='Added verified study'
    state={};project.apply(state,project.read(project.build({'ec_source_records':rows},'Demo')))
    assert state['ec_source_records']==rows
    assert any(r['Original reference']=='Original study' for r in B.collect(state))
    project.apply(state,project.read(project.build({},'Empty')));assert 'ec_source_records' not in state


def test_susdat_metadata_and_verified_import_preserve_predicted_fields():
    payload={'id':2,'doi':'10.0000/susdat','metadata':{'title':'S0 SUSDAT merged NORMAN list','version':'v-test','license':{'id':'cc-by-4.0'}},
             'files':[{'key':'susdat.csv','size':25,'checksum':''},{'key':'susdat_metadata.csv','size':1},{'key':'../../susdat.csv','size':1}]}
    with patch.object(online,'fetch',return_value=payload):release=M.norman_release('2')
    assert len(release['Files'])==1 and release['Licence']=='cc-by-4.0'
    rows=pd.DataFrame({'Norman SusDat ID':['NS00000001'],'Name':['Demo'],'Molecular Formula':['C2H6O'],'SMILES':['CCO'],
                       'CAS RN':['64-17-5'],'Source':['S1; S2'],'Pred_RTI_Positive_ESI':[510.],'Lowest P-PNEC (QSAR) [ug/L]':[.02]})
    std=C.standardise(rows)
    partial=rows.copy();partial.loc[0,'Molecular Formula']=None
    mixed=pd.concat([rows,partial],ignore_index=True)
    assert len(C.standardise(mixed))==2
    assert std.iloc[0]['Identifier']=='NS00000001' and std.iloc[0]['NORMAN ID']=='NS00000001'
    assert std.iloc[0]['Predicted RTI positive']==510 and 'RT' not in std
    assert std.iloc[0]['Reported P-PNEC (QSAR)']==.02 and 'EC50' not in std
    with tempfile.TemporaryDirectory() as tmp:
        path=Path(tmp)/'susdat.csv';rows.to_csv(path,index=False)
        digest=hashlib.sha256(path.read_bytes()).hexdigest();release['Files'][0]['Provider checksum']='sha256:'+digest
        with patch.object(online,'enabled',return_value=True),patch.object(security,'download',return_value=(str(path),digest)),patch.object(C,'DB_DIR',str(Path(tmp)/'db')):
            assert M.install_norman(release,release['Files'][0])==1
            result=C.load('NORMAN SusDat').iloc[0]
            assert result['Source']=='NORMAN SusDat' and result['Contributor lists']=='S1; S2'
            assert result['Source checksum (SHA-256)']==digest and '10.0000/susdat' in result['Reference']
            release['Files'][0]['Provider checksum']='sha256:bad'
            reject(lambda:M.install_norman(release,release['Files'][0]))
    with patch.object(online,'fetch',return_value={'id':2,'metadata':{'title':'Other data'}}):reject(lambda:M.norman_release('2'))
    assert security.host_allowed('https://www.ebi.ac.uk/chembl/api/data/')
    assert not security.host_allowed('https://www.ebi.ac.uk.attacker.example/data')
    assert len(X.directory())>=20 and len(M.directory())>=15


def test_primary_abstracts_study_metadata_and_incompatible_quantities():
    xml='<PubmedArticleSet><PubmedArticle><MedlineCitation><PMID>123</PMID><Article><Abstract><AbstractText Label="RESULTS">Synthetic <i>algae</i> study.</AbstractText><CopyrightInformation>Original author</CopyrightInformation></Abstract><PublicationTypeList><PublicationType>Journal Article</PublicationType></PublicationTypeList></Article></MedlineCitation></PubmedArticle></PubmedArticleSet>'
    with patch('jilfema.bio_online._get',return_value=xml):
        result=X.pubmed_abstracts(['123'])['123']
    assert result['Abstract']=='RESULTS: Synthetic algae study.' and result['Abstract copyright']=='Original author'
    doc={'document_chembl_id':'CHEMBL4','title':'Synthetic primary study','authors':'Example, A.','year':2024,'doi':'10.0000/demo','pubmed_id':123}
    record={**base().iloc[0].to_dict(),'Source':'ChEMBL','Document ID':'CHEMBL4','Reference':'Original activity record'}
    with patch.object(online,'fetch',return_value=doc):updated=X.chembl_study(record)
    assert 'Original activity record' in updated['Reference'] and updated['DOI']=='10.0000/demo'
    r={**record,'Source record ID':'1','Endpoint':'EC50','Value':1.,'Units':'mg/L','Qualifier':'=','Evidence type':'Predicted'}
    reject(lambda:X.confirmed(r,base(),{'Group':'Fish','Evidence type':'Measured'}))
    reject(lambda:X.confirmed({**r,'Endpoint':'PNEC'},base(),{'Group':'Fish','Endpoint':'EC50'}))


if __name__=='__main__':
    for name,fn in list(globals().items()):
        if name.startswith('test_'):fn();print('passed:',name,flush=True)
