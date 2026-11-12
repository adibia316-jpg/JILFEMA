"""Bounded biology retrieval, original endpoints, source references and local handoff."""
import io,json,sys,tempfile,types
from pathlib import Path
from unittest.mock import patch
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import pandas as pd
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.SeqFeature import SeqFeature, FeatureLocation
from Bio import SeqIO
from jilfema import bio_online as B, online, security, project


def genbank():
    r=SeqRecord(Seq('ACGTACGTACGT'),id='TEST0001.1',name='TEST0001',description='Synthetic test marker')
    r.annotations.update({'molecule_type':'DNA','organism':'Synthetic test organism'})
    r.features=[SeqFeature(FeatureLocation(0,12),type='source',qualifiers={'strain':['Test strain']})]
    out=io.StringIO();SeqIO.write([r],out,'genbank');return out.getvalue()


def test_sequences_accessions_metadata_and_bounds():
    replies=[{'esearchresult':{'count':'4','idlist':['123']}},
             {'result':{'123':{'accessionversion':'TEST0001.1','title':'Synthetic marker','slen':12,'taxid':1}}}]
    with patch.object(online,'enabled',return_value=True),patch.object(online,'fetch',side_effect=replies) as fetch:
        rows,info=B.search_sequences('test organism',limit=2,max_length=100)
        assert rows[0]['Accession']=='TEST0001.1' and info['Total matching records']==4
        assert '1%3A100%5BSLEN%5D' in fetch.call_args_list[0].args[0]
    with patch.object(online,'enabled',return_value=True),patch.object(online,'fetch',return_value=genbank()) as fetch:
        data=B.fetch_sequences(['123'])
        assert data['records'][0][0]=='TEST0001.1'
        assert data['metadata'][0]['Strain']=='Test strain'
        assert data['metadata'][0]['Source URL'] in data['metadata'][0]['Reference']
        assert fetch.call_args.kwargs['response_format']=='text'
        assert 'TEST0001.1' in data['fasta']
    for ids in ([],['x/../../evil'],['1']*0,list(map(str,range(21)))):
        try:B.fetch_sequences(ids)
        except ValueError:pass
        else:raise AssertionError('Invalid identifiers accepted')




def test_rna_normalization_and_protein_transport():
    r=SeqRecord(Seq('AUGCUUAGC'),id='TESTRNA.1',description='Synthetic RNA')
    r.annotations['molecule_type']='RNA'
    out=io.StringIO();SeqIO.write([r],out,'genbank')
    with patch.object(online,'enabled',return_value=True),patch.object(online,'fetch',return_value=out.getvalue()):
        data=B.fetch_sequences(['123'])
        assert data['records'][0][2]=='ATGCTTAGC'
        assert 'U converted' in data['metadata'][0]['Analysis normalization']
        assert data['genbank']==out.getvalue()
    r=SeqRecord(Seq('MUKLPEPTIDE'),id='TESTPROT.1',description='Synthetic protein')
    r.annotations['molecule_type']='protein'
    out=io.StringIO();SeqIO.write([r],out,'genbank')
    with patch.object(online,'enabled',return_value=True),patch.object(online,'fetch',return_value=out.getvalue()) as fetch:
        data=B.fetch_sequences(['123'],database='protein')
        assert data['records'][0][2]=='MUKLPEPTIDE'
        assert 'rettype=gp' in fetch.call_args.args[0]

def test_offline_gate_empty_assays_and_sequence_size_limit():
    import urllib.error
    with patch.object(online,'enabled',return_value=False),patch.object(online.urllib.request,'build_opener') as request:
        for action in (lambda:B.search_sequences('test'),lambda:B.fetch_sequences(['123']),lambda:B.assay_observations(20)):
            try:action()
            except online.OnlineOff:pass
            else:raise AssertionError('Offline request accepted')
        request.assert_not_called()
    error=urllib.error.HTTPError('https://pubchem.ncbi.nlm.nih.gov',404,'Not found',{},None)
    with patch.object(online,'fetch',side_effect=error):
        assert B.assay_observations(20).empty
    r=SeqRecord(Seq('A'*100001),id='TESTLONG.1',description='Synthetic oversized test')
    r.annotations['molecule_type']='DNA'
    out=io.StringIO();SeqIO.write([r],out,'genbank')
    with patch.object(online,'enabled',return_value=True),patch.object(online,'fetch',return_value=out.getvalue()):
        try:B.fetch_sequences(['123'])
        except ValueError as exc:assert 'limit' in str(exc)
        else:raise AssertionError('Oversized sequence accepted')

def test_assay_original_values_and_literature_provenance():
    js={'Table':{'Columns':{'Column':['AID','CID','Activity Outcome','Activity Value [uM]','Assay Name']},
                 'Row':[{'Cell':['10','20','Active','<2','Synthetic growth assay']},
                        {'Cell':['11','20','Inactive','','Synthetic enzyme assay']}]}}
    with patch.object(online,'fetch',return_value=js):
        table=B.assay_observations(20)
    assert table['Activity Value [uM]'].tolist()==['<2','']
    assert table['Source URL'].iloc[0].endswith('/10')
    assert table['Accessed (UTC)'].iloc[0] in table['Reference'].iloc[0]
    assert 'inspect protocol' in table['Record context'].iloc[0]
    replies=[{'esearchresult':{'count':'1','idlist':['101']}}, {'result':{'101':{
        'title':'Synthetic paper','authors':[{'name':'Test A'}],'pubdate':'2020','fulljournalname':'Test journal',
        'articleids':[{'idtype':'doi','value':'10.0000/test'}]}}}]
    with patch.object(online,'enabled',return_value=True),patch.object(online,'fetch',side_effect=replies):
        rows,total=B.search_literature('cyanobacteria growth')
    assert total==1 and rows[0]['DOI']=='10.0000/test'
    assert rows[0]['Source URL']=='https://pubmed.ncbi.nlm.nih.gov/101/'
    assert 'not extracted' in rows[0]['Evidence type']



def test_detailed_readouts_keep_endpoint_qualifier_units_and_selected_sid():
    raw={'PC_AssaySubmit':{'assay':{'descr':{'name':'Synthetic assay','aid_source':{'db':{'name':'Test depositor','source_id':{'str':'TEST-A'}}},
          'results':[{'tid':1,'name':'Standard Type'},{'tid':2,'name':'Standard Relation'},
                     {'tid':3,'name':'Standard Value'},{'tid':4,'name':'Standard Units'}],
          'comment':['DOI: 10.0000/test'],'xref':[{'xref':{'pmid':101}}]}},
          'data':[{'sid':100,'data':[{'tid':1,'value':{'sval':'MIC'}},{'tid':2,'value':{'sval':'<'}},
                                    {'tid':3,'value':{'fval':0.25}},{'tid':4,'value':{'sval':'ug.mL-1'}}]},
                  {'sid':999,'data':[{'tid':3,'value':{'fval':999}}]}]}}
    with patch.object(online,'fetch',return_value=raw) as fetch:
        data=B.assay_readouts(10,100)
    assert len(data['rows'])==4 and set(r['SID'] for r in data['rows'])=={'100'}
    assert [r['Reported text'] for r in data['rows']]==['MIC','<','0.25','ug.mL-1']
    assert data['rows'][2]['Numeric value']==0.25
    assert data['rows'][0]['Numeric value'] is None
    assert data['rows'][0]['Study PMIDs']=='101' and data['rows'][0]['Study DOI']=='10.0000/test'
    assert '?sid=100' in fetch.call_args.args[0]
    assert data['raw']==raw

def test_project_keeps_sequence_provenance_and_clears_old():
    state={'seq_records':[('TEST0001.1','','ACGT')],'seq_source_metadata':[{'Accession':'TEST0001.1','Reference':'Source citation'}],
           'seq_online_reference_fasta':'>ref\nACGT\n','seq_online_reference_metadata':[{'Reference':'Ref citation'}]}
    loaded=project.read(project.build(state,'Biology test'))
    out={};project.apply(out,loaded)
    assert out['seq_source_metadata']==state['seq_source_metadata']
    assert out['seq_online_reference_fasta']==state['seq_online_reference_fasta']
    empty=project.read(project.build({},'Empty'))
    project.apply(out,empty)
    assert 'seq_source_metadata' not in out and 'seq_online_reference_fasta' not in out
    assert 'seq_records' not in out and 'seq_aln' not in out


def test_browser_transport_and_text_cache():
    class Request:
        status=200;statusText='OK';responseURL=online.PUBCHEM+'/test';responseText='plain sequence'
        def __init__(self):self.headers={}
        def open(self,*args):self.args=args
        def setRequestHeader(self,k,v):self.headers[k]=v
        def send(self,data):self.data=data
    req=Request()
    fake=types.SimpleNamespace(XMLHttpRequest=types.SimpleNamespace(new=lambda:req))
    with patch.dict(sys.modules,{'js':fake}):
        body=online._browser_read(req.responseURL,None,{'User-Agent':'test','Accept':'text/plain'})
        assert body==b'plain sequence' and 'User-Agent' not in req.headers
        req.responseURL='https://unapproved.invalid/'
        try:online._browser_read(online.PUBCHEM+'/test',None,{})
        except security.DownloadRefused:pass
        else:raise AssertionError('Unapproved redirect accepted')
    class Response(io.BytesIO):
        def __enter__(self):return self
        def __exit__(self,*args):self.close()
    class Opener:
        def open(self,req,timeout):return Response(b'"sequence"')
    with tempfile.TemporaryDirectory() as home,patch.object(online,'enabled',return_value=True), \
         patch.object(online,'CACHE',home),patch.object(security,'log'):
        url=online.PUBCHEM+'/test'
        assert online.fetch(url,opener=Opener())=='sequence'
        assert online.fetch(url,opener=Opener(),response_format='text')=='"sequence"'
        assert online.fetch(url,response_format='text')=='"sequence"'  # text cache, no request


def test_biology_ui_handoffs_and_protocol():
    from streamlit.testing.v1 import AppTest
    meta={'Accession':'TEST0001.1','Source URL':'https://www.ncbi.nlm.nih.gov/nuccore/TEST0001.1',
          'Accessed (UTC)':'2026-01-01T00:00:00+00:00','Reference':'Synthetic test source'}
    data={'records':[('TEST0001.1','Synthetic marker','ACGTACGTACGT')], 'metadata':[meta],
          'genbank':genbank(),'fasta':'>TEST0001.1 Synthetic marker\nACGTACGTACGT\n'}
    with patch.object(online,'enabled',return_value=True):
        at=AppTest.from_string('from jilfema.modules.biology_online import sequences_page\nsequences_page()',default_timeout=60)
        at.session_state['bio_seq_download']=data
        at.run();assert not at.exception,at.exception
        at.button(key='bio_seq_use').click().run()
        assert at.session_state['seq_records']==data['records'] and at.session_state['seq_source_metadata']==[meta]
        at.button(key='bio_seq_reference').click().run()
        assert at.session_state['seq_online_reference_fasta']==data['fasta']
        identify=AppTest.from_string('from jilfema.modules.genomics import identify_page\nidentify_page()',default_timeout=60)
        identify.session_state['seq_records']=data['records']
        identify.session_state['seq_online_reference_fasta']=data['fasta']
        identify.session_state['seq_online_reference_metadata']=[meta]
        identify.run();identify.button(key='seq_id_go').click().run()
        assert not identify.exception,identify.exception
        assert identify.session_state['seq_ident']['Source reference'].iloc[0]==meta['Reference']
        table=pd.DataFrame({'AID':['10'],'SID':['100'],'Activity Outcome':['Active'],'Activity Value [uM]':['<2'],
                            'Reference':['Synthetic test source']})
        ph=AppTest.from_string('from jilfema.modules.biology_online import phenotype_page\nphenotype_page()',default_timeout=60)
        ph.session_state['bio_ph_assays']=table
        ph.session_state['bio_ph_assay_cid']='20'
        with patch.object(B,'assay_description',return_value={'Reference':'Synthetic protocol citation','description':{'protocol':'Synthetic test'}}):
            ph.run();ph.button(key='bio_ph_protocol_go').click().run()
            assert not ph.exception,ph.exception
            assert ph.session_state['bio_ph_protocol']['Reference']=='Synthetic protocol citation'
            ph.button(key='bio_ph_use').click().run()
            assert ph.session_state['df']['Activity Value [uM]'].iloc[0]=='<2'
            readout={'rows':[{'AID':'10','SID':'100','Result name':'Standard Value','Reported text':'0.25',
                              'Numeric value':0.25,'Reference':'Synthetic numeric source'}],
                     'raw':{'test':'Synthetic only'},'Reference':'Synthetic numeric source'}
            with patch.object(B,'assay_readouts',return_value=readout):
                ph.button(key='bio_ph_readouts_go').click().run()
                assert not ph.exception,ph.exception
                ph.button(key='bio_ph_readouts_use').click().run()
                assert ph.session_state['df']['Numeric value'].iloc[0]==0.25


def test_new_routes_without_data_or_optional_biology_packages():
    from streamlit.testing.v1 import AppTest
    with patch.object(online,'enabled',return_value=False):
        for module,key,label in [('genomics','seq_function','🌐 Find sequences online (NCBI)'),
                                 ('genomics','seq_function','🌐 Phenotype & observed effects'),
                                 ('ecotox','et_function','🌐 Phenotype & observed effects')]:
            at=AppTest.from_string(f'from jilfema.modules.{module} import render\nrender(None)',default_timeout=60)
            at.session_state[key]=label
            at.run();assert not at.exception,at.exception
            assert any('Enable Online look-ups' in v.value for v in at.info)


if __name__=='__main__':
    for name,fn in list(globals().items()):
        if name.startswith('test_'):
            fn();print('passed:',name,flush=True)
