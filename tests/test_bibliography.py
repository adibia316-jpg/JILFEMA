"""Source-credit provenance, missing APA metadata, inclusion choices and report/project persistence."""
import sys
from pathlib import Path
from unittest.mock import patch
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from jilfema import bibliography as B,project


def test_drafts_preserve_known_metadata_and_never_invent_authors():
    r=B.source({'Compound':'Synthetic compound','Reference':'Synthetic original reference','Source':'Synthetic provider','Source URL':'https://example.org/study','Accessed (UTC)':'2026-11-14'})
    citation=B.format_reference(r)
    assert r['Author']=='' and r['Year']=='' and '(n.d.)' in citation
    assert 'Synthetic original reference' in citation and 'https://example.org/study' in citation
    specified=B.record(Author='Example, A.',Year='2020',Title='Synthetic title',DOI='doi:10.0000/example',Include=True)
    assert 'https://doi.org/10.0000/example' in B.format_reference(specified)
    rows=B.merge([r],[r]);assert len(rows)==1
    rows[0]['Include']=False;assert B.bibliography(rows)==''
    assert not B.merge(rows,[r])[0]['Include']
    numbered=B.bibliography([specified],'Numbered reference list');assert numbered.startswith('1.')


def test_collection_and_project_round_trip():
    rows=[{'Compound':'Demo','Reference':'Synthetic retained source','Source':'Test provider','Source URL':'https://example.org/record'}]
    with patch('jilfema.methods.write',return_value=('Methods',['Synthetic method citation'])):
        collected=B.collect({'ec_extra_records':rows,'bio_literature':([{'Title':'Synthetic paper','Reference':'Synthetic PubMed citation','Source URL':'https://example.org/paper'}],1,'synthetic')})
    assert any(r['Original reference']=='Synthetic retained source' for r in collected)
    assert any(r['Title']=='Synthetic paper' for r in collected)
    assert any(r['Type']=='Method reference' for r in collected)
    assert not any(r['Title']=='EPA ECOTOX Knowledgebase' for r in collected)  # available link is not evidence used
    state={};project.apply(state,project.read(project.build({'bibliography_records':collected},'Synthetic references')))
    assert state['bibliography_records']==collected
    project.apply(state,project.read(project.build({},'Empty')));assert 'bibliography_records' not in state


def test_editor_collect_preview_and_add_to_report():
    from streamlit.testing.v1 import AppTest
    code="from jilfema.modules.bibliography_page import panel\npanel()"
    with patch('jilfema.methods.write',return_value=('Methods',['Synthetic source citation'])):
        at=AppTest.from_string(code,default_timeout=45).run()
        assert not at.exception,at.exception
        at.button(key='bib_collect').click().run();assert not at.exception,at.exception
        assert 'Synthetic source citation' in at.text_area[0].value
        at.button(key='bib_report').click().run();assert not at.exception,at.exception
        assert any(r['title']=='Source bibliography' for r in at.session_state['report_items'])
        at.selectbox(key='bib_style').set_value('Numbered reference list').run()
        assert not at.exception,at.exception
        # Style changes must regenerate the preview, not retain a stale text widget value.
        assert any(t.value.startswith('1.') for t in at.text_area)


if __name__=='__main__':
    for name,fn in list(globals().items()):
        if name.startswith('test_'):fn();print('passed:',name,flush=True)
