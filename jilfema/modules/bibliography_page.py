# Copyright (c) 2026 Adibia .U. Nathan. All rights reserved.
"""Shared source-credit registry within the report workflow."""
import pandas as pd
import streamlit as st
from jilfema import bibliography as B,report


def panel():
    S=st.session_state
    with st.expander('Credits & references · bibliography'):
        st.caption('Collect saved source evidence and method references, then review the citation metadata. APA output is a draft: authors/dates are never guessed. Available websites and installed packages are not automatically claimed as sources used in your analysis. Bibliography inclusion is independent of selecting an analytical value.')
        if st.button('Collect references from current evidence',key='bib_collect'):
            try:
                S['bibliography_records']=B.merge(S.get('bibliography_records',[]),B.collect(S))
                S['bib_version']=S.get('bib_version',0)+1
            except (ValueError,TypeError,KeyError) as exc:st.error('Could not collect all records: '+str(exc))
        if st.button('Include installed software credits',key='bib_software'):
            S['bibliography_records']=B.merge(S.get('bibliography_records',[]),B.software())
            S['bib_version']=S.get('bib_version',0)+1
        st.caption('Add other sources below, including papers, manuals, instrument workflow references and acknowledgements. Use Author as it should appear in your bibliography; keep original reference text when metadata are incomplete.')
        records=S.get('bibliography_records',[])
        frame=pd.DataFrame(records,columns=['ID']+B.FIELDS)
        frame['Include']=frame['Include'].fillna(True).astype(bool)
        edited=st.data_editor(frame.drop(columns='ID'),num_rows='dynamic',hide_index=True,key='bib_editor_'+str(S.get('bib_version',0)),
                              column_config={'Include':st.column_config.CheckboxColumn(),'Type':st.column_config.SelectboxColumn(options=['Data / model source','Method reference','Software','Installed software','Reference site (user-selected)','Acknowledgement','Other'])})
        if st.button('Save reference edits',key='bib_save'):
            new=[]
            for index,series in edited.iterrows():
                r=series.to_dict()
                if any(B.text(r.get(k)) for k in ['Title','URL','DOI','Original reference']):
                    entry=B.record(**r)
                    if index in frame.index:entry['ID']=frame.at[index,'ID']
                    new.append(entry)
            S['bibliography_records']=B.merge([],new);S['bib_version']=S.get('bib_version',0)+1;st.rerun()
        style=st.selectbox('Bibliography style',['APA-style draft','Numbered reference list'],key='bib_style')
        output=B.bibliography(records,style)
        if output:
            st.text_area('Bibliography preview · saved references',output,height=220,key='bib_preview_'+str(S.get('bib_version',0))+'_'+style)
            st.download_button('Download bibliography · text',output,'jilfema_bibliography.txt','text/plain',key='bib_txt')
            from jilfema.endpoint_display import spreadsheet_safe
            st.download_button('Download source metadata · CSV',spreadsheet_safe(frame).to_csv(index=False).encode('utf-8-sig'),'jilfema_references.csv','text/csv',key='bib_csv')
            if st.button('Add bibliography to report',key='bib_report'):
                items=report.items();items[:]=[r for r in items if r.get('title')!='Source bibliography']
                report.add('text','Source bibliography',output);st.success('Bibliography added to the report; included in report exports.')
        else:st.info('Collect references or add a source row, then save it to preview and export the bibliography.')
