"""Compact view: source selection, no implicit pooling, missing data and project persistence."""
import io,sys,tempfile
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import pandas as pd
from jilfema import endpoint_display as D,project


def fixture():
    base=pd.DataFrame([{'Compound':'Demo A','SMILES':'CCO','CAS No':'demo-only'},{'Compound':'Demo B','SMILES':'CCC','CAS No':''}])
    rows=pd.DataFrame([{'Compound':'Demo A','Group':'Fish','Endpoint':'LC50','Concentration':2.,'Concentration units':'mg/L','Normalised qualifier':'=','Duration (h)':96.,'Species / strain':'Synthetic fish','Source':'Synthetic source','Evidence type':'Measured','Reference':'Synthetic study A'},
                      {'Compound':'Demo A','Group':'Fish','Endpoint':'LC50','Concentration':7.,'Concentration units':'mg/L','Normalised qualifier':'>','Duration (h)':48.,'Species / strain':'Other synthetic fish','Source':'Synthetic model','Evidence type':'Predicted','Reference':'Synthetic model B'}])
    return base,rows


def test_alternatives_are_not_averaged_or_mislabeled():
    base,rows=fixture();table=D.candidates(rows,base)
    selected=D.select(table,{})
    assert selected.empty
    compact=D.matrix(table,selected,base,base.Compound.tolist(),['Fish','Cyanobacteria'],[50])
    assert compact.iloc[0]['Fish LC50 (mg/L)']=='Choose result'
    assert compact.iloc[1]['Fish LC50 (mg/L)']=='No data'
    assert compact.iloc[0]['Cyanobacteria EC50 (mg/L)']=='No data'
    assert not any('Fish EC50' in c for c in compact)
    choices={table.iloc[0]['_cell']:table.iloc[1]['_choice']}
    selected=D.select(table,choices);assert selected.Concentration.tolist()==[7.]
    compact=D.matrix(table,selected,base,base.Compound.tolist(),['Fish'],[50])
    assert compact.iloc[0]['Fish LC50 (mg/L)']=='>7 · 48 h · Predicted'
    assert 'Synthetic model' in compact.iloc[0]['Data Source']
    book=D.workbook(compact,selected,rows)
    sheets=pd.read_excel(io.BytesIO(book),sheet_name=None)
    assert set(sheets)=={'Comparison','Selected evidence','All filtered evidence'}
    assert len(sheets['All filtered evidence'])==2 and len(sheets['Selected evidence'])==1
    assert sheets['Comparison'].iloc[0]['Fish LC50 (mg/L)']=='>7 · 48 h · Predicted'
    import openpyxl
    injection=D.workbook(pd.DataFrame({'Compound':['=1+1']}),selected,rows)
    assert openpyxl.load_workbook(io.BytesIO(injection)).worksheets[0]['A2'].data_type=='s'
    # A changed structure/value must not reuse a reviewed choice.
    changed=base.copy();changed.loc[0,'SMILES']='CCN'
    assert D.select(D.candidates(rows,changed),choices).empty
    changed_rows=rows.copy();changed_rows.loc[1,'Concentration']=9.
    assert D.select(D.candidates(changed_rows,base),choices).empty
    # Filtering a reviewed source away does not silently select its alternative.
    assert D.select(table.iloc[:1],choices).empty
    assert len(D.candidates(pd.concat([rows,rows]),base))==2
    loaded=project.read(project.build({'ep_endpoint_choices':choices},'Synthetic'))
    state={};project.apply(state,loaded);assert state['ep_endpoint_choices']==choices
    project.apply(state,project.read(project.build({},'Empty')));assert 'ep_endpoint_choices' not in state


def test_app_columns_choices_and_excel():
    from streamlit.testing.v1 import AppTest
    with tempfile.TemporaryDirectory() as folder:
        app=Path(folder)/'app.py'
        app.write_text("from jilfema.modules.endpoint_display import render\nfrom tests_placeholder import fixture\nbase,rows=fixture()\nrender(rows,base,base.Compound.tolist(),['Fish','Cyanobacteria'],[50])\n".replace('from tests_placeholder import fixture',"import runpy\nfixture=runpy.run_path("+repr(str(Path(__file__).resolve()))+")[\"fixture\"]"))
        at=AppTest.from_file(str(app),default_timeout=30).run();assert not at.exception,at.exception
        assert 'Choose result' in at.session_state['ep_compact_table'].iloc[0].tolist()
        base,rows=fixture()
        choice=D.candidates(rows,base).iloc[0]["_choice"]
        next(widget for widget in at.selectbox if widget.key.startswith("ep_compact_pick_")).set_value(choice).run();assert not at.exception,at.exception
        assert at.session_state['ep_compact_selected'].Concentration.tolist()==[2.]
        at.multiselect(key='ep_compact_columns').set_value(['Compound Name','Fish LC50 (mg/L)']).run()
        assert list(at.session_state['ep_compact_table'])==['Compound Name','Fish LC50 (mg/L)']
        assert len(at.get('download_button'))==2
        before=at.session_state['ep_compact_selected'].copy()
        at.checkbox(key='ep_compact_inline_source').set_value(True).run()
        assert 'Synthetic source' in at.session_state['ep_compact_table'].iloc[0]['Fish LC50 (mg/L)']
        assert before.equals(at.session_state['ep_compact_selected'])


if __name__=='__main__':
    for name,fn in list(globals().items()):
        if name.startswith('test_'):fn();print('passed:',name,flush=True)
