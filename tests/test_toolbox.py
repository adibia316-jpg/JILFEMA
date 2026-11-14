"""Supplied-contract Toolbox adapter tests; the HTTP service here is synthetic, not the user's laptop."""
import json,sys,tempfile,threading,urllib.parse
from pathlib import Path
from http.server import BaseHTTPRequestHandler,ThreadingHTTPServer
from unittest.mock import patch
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import pandas as pd
from jilfema import toolbox as T,project

CHEM='11111111-1111-1111-1111-111111111111'
CALC='22222222-2222-2222-2222-222222222222'
MODEL='33333333-3333-3333-3333-333333333333'
ROW={'Compound':'Demo benzene','SMILES':'c1ccccc1'}


class Handler(BaseHTTPRequestHandler):
    seen=[]
    def log_message(self,*args):pass
    def do_GET(self):
        parsed=urllib.parse.urlsplit(self.path);p=parsed.path;q=urllib.parse.parse_qs(parsed.query)
        self.seen.append((p,q,self.headers.get('Cookie','')))
        value=None
        if p=='/redirect':
            self.send_response(302);self.send_header('Location','http://example.org/');self.end_headers();return
        if p.endswith('/session/open'):value='test-session'
        elif p.endswith('/about/toolbox/version'):value='4.9-test'
        elif p.endswith('/about/webapi/version'):value='6.0-test'
        elif '/search/smiles/' in p:
            assert '/false/' in p
            value=[{'ChemId':CHEM,'Smiles':'c1ccccc1','Names':['Benzene'],'Cas':71432},
                   {'ChemId':MODEL,'Smiles':'CCO','Names':['Wrong identity']}]
        elif p.endswith('/calculation'):value=[{'Caption':'Demo BCF','Guid':CALC,'Units':'L/kg','IsExperimental':False}]
        elif '/calculation/'+CALC+'/' in p:value={'Value':'12.5','Qualifier':'<','Unit':'L/kg'}
        elif p.endswith('/data/endpointtree'):value=['Ecotoxicity']
        elif p.endswith('/data/endpoint'):value=['Fish LC50']
        elif '/data/'+CHEM in p:
            assert q['includeMetadata']==['true']
            value=[{'Endpoint':'Fish LC50','DataType':'Experimental (synthetic fixture)', 'Value':'0.5','Qualifier':'<','Unit':'mg/L',
                    'MetaData':['Synthetic organism','96 h','Synthetic citation']}]
        elif '/qsar/list/' in p:value=[{'Guid':MODEL,'Caption':'Demo QSAR'}]
        elif '/qsar/domain/' in p:value='Outside domain (synthetic)'
        elif '/qsar/apply/' in p:value={'Value':'0.04','Unit':'mg/L','DomainResult':'Outside','DomainExplain':['Synthetic training-set mismatch']}
        elif '/about/object/' in p:value={'Authors':'Synthetic author','Url':'https://example.org/fixture','Description':'Synthetic fixture only'}
        if value is None:self.send_error(404);return
        body=json.dumps(value).encode()
        self.send_response(200);self.send_header('Content-Type','application/json')
        if p.endswith('/session/open'):self.send_header('Set-Cookie','Toolbox=test; Path=/')
        self.send_header('Content-Length',str(len(body)));self.end_headers();self.wfile.write(body)


def server():
    s=ThreadingHTTPServer(('127.0.0.1',0),Handler)
    threading.Thread(target=s.serve_forever,daemon=True).start()
    return s,'http://127.0.0.1:'+str(s.server_port)


def test_loopback_transport_and_contract():
    for value in ['http://example.org:61410','http://127.0.0.1.evil.test:61410','http://user@127.0.0.1:61410','http://127.0.0.1:61410/a','file:///tmp/a']:
        try:T.origin(value)
        except ValueError:pass
        else:raise AssertionError(value)
    assert T.origin('http://127.0.0.1:61410/swagger/index.html')==T.DEFAULT
    try:T.Client(enabled=False)
    except ValueError:pass
    else:raise AssertionError('opt-in bypass')
    s,address=server()
    try:
        c=T.Client(address,enabled=True)
        assert c.connect()['WebAPI']=='6.0-test'
        assert Handler.seen[-1][2]=='Toolbox=test'
        hits=c.match(ROW);assert len(hits)==1 and hits[0]['ChemId']==CHEM
        try:c.get('/api/v6/search/smiles/{registerUnknown}/{ignoreStereo}',{'registerUnknown':True,'ignoreStereo':False},{'smiles':'CCO'})
        except ValueError:pass
        else:raise AssertionError('database write enabled')
        try:c.get('/arbitrary')
        except ValueError:pass
        else:raise AssertionError('unknown endpoint accepted')
        # Direct opener redirects must be blocked even when a local response points elsewhere.
        try:c.opener.open(address+'/redirect')
        except ValueError:pass
        else:raise AssertionError('redirect allowed')
    finally:s.shutdown();s.server_close()


def test_calculations_database_and_domain_preserve_source():
    s,address=server()
    try:
        c=T.Client(address,enabled=True);c.connect();chem=c.match(ROW)[0]
        catalog=c.get('/api/v6/calculation');meta=c.get('/api/v6/about/object/{objectGuid}',{'objectGuid':CALC})
        result=c.get('/api/v6/calculation/{calculatorGuid}/{chemId}',{'calculatorGuid':CALC,'chemId':CHEM})
        record=c.record(ROW,chem,'Calculator',result,'/api/v6/calculation/'+CALC+'/'+CHEM,catalog[0],meta)
        table=T.records_table([record]);assert table.Value.iloc[0]=='12.5' and table.Qualifier.iloc[0]=='<'
        assert 'measured' not in table['Evidence type'].iloc[0]
        result=c.get('/api/v6/data/{chemId}',{'chemId':CHEM},{'position':'Ecotoxicity','endpoint':'Fish LC50','includeMetadata':True})
        data=c.record(ROW,chem,'Database',result,'unused')
        assert 'includeMetadata=true' in data['Source URL']
        table=T.records_table([data]);assert '96 h' in table.MetaData.iloc[0] and table.Qualifier.iloc[0]=='<'
        params={'qsarGuid':MODEL,'chemId':CHEM}
        domain=c.get('/api/v6/qsar/domain/{qsarGuid}/{chemId}',params)
        result=c.get('/api/v6/qsar/apply/{qsarGuid}/{chemId}',params)
        rec=c.record(ROW,chem,'QSAR prediction',result,'unused',domain=domain)
        assert 'Outside' in T.records_table([rec]).DomainResult.iloc[0]
        state={'tb_records':[rec]};out={};project.apply(out,project.read(project.build(state,'Toolbox')))
        assert out['tb_records']==[rec]
        project.apply(out,project.read(project.build({},'Empty')));assert 'tb_records' not in out
    finally:s.shutdown();s.server_close()


def test_ui_batch_and_endpoint_retrieval():
    from streamlit.testing.v1 import AppTest
    s,address=server()
    try:
        c=T.Client(address,enabled=True);c.connect()
        with tempfile.TemporaryDirectory() as folder:
            f=Path(folder)/'app.py'
            f.write_text("import streamlit as st,pandas as pd\nfrom jilfema.modules.toolbox_page import render\nrender(pd.DataFrame([{'Compound':'Demo benzene','SMILES':'c1ccccc1'}]))\n")
            at=AppTest.from_file(str(f),default_timeout=60)
            at.session_state['tb_client']=c;at.session_state['tb_enabled']=True;at.session_state['tb_address']=address
            at.run();assert not at.exception,at.exception
            at.button(key='tb_match').click().run();assert not at.exception,at.exception
            at.button(key='tb_load_calculators').click().run()
            at.multiselect(key='tb_calculator_choice').set_value([CALC]).run()
            at.button(key='tb_run_calculators').click().run();assert not at.exception,at.exception
            assert at.session_state['tb_records'][0]['Result']['Value']=='12.5'
            at.button(key='tb_load_endpoints').click().run()
            at.button(key='tb_load_endpoint_names').click().run()
            at.button(key='tb_run_data').click().run();assert not at.exception,at.exception
            at.button(key='tb_load_models').click().run()
            at.button(key='tb_run_model').click().run();assert not at.exception,at.exception
            records=at.session_state['tb_records']
            assert {r['Kind'] for r in records}=={'Calculator','Database','QSAR prediction'}
    finally:s.shutdown();s.server_close()


def test_ms_property_page_exposes_local_connector_without_auto_requests():
    from streamlit.testing.v1 import AppTest
    code="import streamlit as st\nfrom jilfema.ms import props as P\nfrom jilfema.modules import props_page as PP\n"
    code+="st.session_state.setdefault('pp_table',P.table(['clarithromycin'],7,[])[0])\nPP.S=st.session_state\nPP.render()\n"
    with patch.object(T.Client,'connect',side_effect=AssertionError('unexpected connection')):
        at=AppTest.from_string(code,default_timeout=90).run()
        assert not at.exception,at.exception
        at.checkbox(key='pp_toolbox_visible').set_value(True).run()
        assert not at.exception,at.exception
        assert at.button(key='tb_connect').disabled


def test_empty_response_does_not_offer_an_empty_csv():
    from streamlit.testing.v1 import AppTest
    code="import streamlit as st,pandas as pd\nfrom jilfema.modules.toolbox_page import render\n"
    code+="st.session_state.setdefault('tb_records',[{'Compound':'Demo','SMILES':'CCO','Kind':'Database','Result':[]}])\n"
    code+="render(pd.DataFrame([{'Compound':'Demo','SMILES':'CCO'}]))\n"
    at=AppTest.from_string(code,default_timeout=30).run()
    assert not at.exception,at.exception
    assert any('no tabular evidence rows' in w.value for w in at.warning)
    buttons=at.get('download_button')
    assert len(buttons)==1 and buttons[0].label=='Save full Toolbox evidence JSON'


if __name__=='__main__':
    for name,fn in list(globals().items()):
        if name.startswith('test_'):fn();print('passed:',name,flush=True)
