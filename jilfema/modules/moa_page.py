"""Mechanism evidence panel shared by chemical properties and ecotoxicology."""
from jilfema.streamlit_compat import responsive

import json
import pandas as pd
import streamlit as st
from jilfema import moa as M,online


def render(base,prefix):
    if base is None or base.empty:return
    S=st.session_state
    with st.expander('Mode of action · mechanisms, targets and biological context'):
        st.caption('Mode of action describes how an effect is produced; EC50 describes potency for a defined assay. '
                   'Pharmacological targets, structural screening alerts and ecotoxicological mechanisms are distinct evidence. '
                   'An antibiotic mechanism may be relevant to cyanobacteria but does not supply a cyanobacteria EC50.')
        st.caption('Agonist: activates a receptor. Antagonist: blocks receptor activation. Inhibitor: reduces target activity.')
        selected=st.multiselect('Compounds for mechanism review',base.Compound.tolist(),default=base.Compound.tolist(),key=prefix+'_compounds')
        if not online.enabled():st.caption('Offline mechanisms and saved annotations are available. Enable Online look-ups for an optional PubChem mechanism search.')
        if st.button('Retrieve PubChem mechanism references for selected compounds',disabled=not online.enabled() or not selected,key=prefix+'_online'):
            records=S.get('moa_records',[]);messages=[]
            bar=st.progress(0.)
            subset=base[base.Compound.isin(selected)]
            for i,(_,row) in enumerate(subset.iterrows()):
                try:
                    new=M.online_mechanisms(row)
                    records=M.merge(records,new)
                    if not new:messages.append(row['Compound']+': no mechanism description returned; no mechanism guessed.')
                except Exception as exc:messages.append(f'{row["Compound"]}: {exc}')
                bar.progress((i+1)/len(subset))
            bar.empty();S['moa_records']=records
            for msg in messages:st.warning(msg)
        table=M.table(base,S.get('moa_records',[]))
        table=table[table.Compound.isin(selected)]
        kinds=list(dict.fromkeys(table['Evidence type']))
        kinds=st.multiselect('Mechanism evidence types',kinds,default=kinds,key=prefix+'_evidence_types')
        shown=table[table['Evidence type'].isin(kinds)]
        front=['Compound','Target','Mechanism','Biological context','Action type','Evidence type','Source','Source URL','Reference','Confidence / notes']
        responsive(st.dataframe, shown[[c for c in front if c in shown]+[c for c in shown if c not in front]],hide_index=True,stretch=True,
                     column_config={'Source URL':st.column_config.LinkColumn('Mechanism source')})
        if not shown.empty:
            detail=st.selectbox('Read the mechanism for a compound',list(dict.fromkeys(shown.Compound)),key=prefix+'_read')
            for i,(_,entry) in enumerate(shown[shown.Compound==detail].iterrows(),1):
                st.markdown('**'+str(entry.get('Target') or 'Target not established')+'** · '+str(entry.get('Action type','')))
                st.write(entry['Mechanism'])
                st.caption(str(entry['Biological context'])+' | '+str(entry['Evidence type']))
                if str(entry.get('Source URL','')).startswith('https://'):st.link_button('Open mechanism source '+str(i),entry['Source URL'])
        S['moa_table']=table
        st.download_button('Download mechanism table CSV',shown.to_csv(index=False).encode('utf-8-sig'),'mode_of_action.csv','text/csv',key=prefix+'_csv')
        if st.checkbox('Show structural screening classes separately',False,key=prefix+'_structural'):
            from jilfema.ecopredict import verhaar_class
            rows=[{'Compound':r['Compound'],'Screening class':verhaar_class(r['SMILES']),
                   'Meaning':'1: baseline narcosis fallback; 2: polar-narcosis alert; 3: reactive/specific structural alert',
                   'Status':'Heuristic structural screen; not confirmation of the actual biological mechanism'}
                  for _,r in base[base.Compound.isin(selected)].iterrows()]
            st.dataframe(pd.DataFrame(rows),hide_index=True)
        endpoint=S.get('ep_endpoint_table')
        if isinstance(endpoint,pd.DataFrame) and not endpoint.empty:
            linked=M.linked_endpoints(endpoint,S.get('ep_base'),base)
            if len(linked):linked=linked[linked.Compound.isin(selected)]
            if len(linked):
                st.caption('Endpoint records for the same compound, linked by identity only. Their EC50 does not establish this mechanism or receptor selectivity.')
                cols=[c for c in ('Compound','Group','Endpoint','Concentration','Concentration units','Assay mode','Receptor subtype','Source') if c in linked]
                st.dataframe(linked[cols],hide_index=True)
        st.markdown('**Add a referenced mechanism or hypothesis**')
        blank=pd.DataFrame(columns=M.FIELDS)
        edited=st.data_editor(blank,num_rows='dynamic',hide_index=True,key=prefix+'_entry',
                 column_config={'Compound':st.column_config.SelectboxColumn(options=base.Compound.tolist()),
                 'Evidence type':st.column_config.SelectboxColumn(options=['Reported mechanism','Hypothesis','Prediction','Uncertain / partial']),
                 'Action type':st.column_config.SelectboxColumn(options=['Agonist','Antagonist','Inhibitor','Other / unspecified'])})
        if st.button('Save referenced mechanism entries',key=prefix+'_save'):
            try:
                S['moa_records']=M.merge(S.get('moa_records',[]),M.import_rows(edited,base))
                st.success('Mechanism evidence saved with its biological context.');st.rerun()
            except (ValueError,TypeError,KeyError) as exc:st.error(str(exc))
        upload=st.file_uploader('Mechanism CSV or JILFEMA mechanism JSON',type=['csv','json'],key=prefix+'_upload')
        if upload is not None and st.button('Import mechanism evidence',key=prefix+'_import'):
            try:
                if upload.name.lower().endswith('.json'):
                    rows=json.loads(upload.getvalue())
                    if not isinstance(rows,list):raise ValueError('Use a JILFEMA mechanism evidence JSON.')
                    rows=M.current(rows,base)
                    if not rows:raise ValueError('No mechanism records match the current names and structures.')
                    frame=pd.DataFrame(rows)
                else:frame=pd.read_csv(upload)
                S['moa_records']=M.merge(S.get('moa_records',[]),M.import_rows(frame,base))
                st.success('Mechanism evidence imported.');st.rerun()
            except (ValueError,TypeError,KeyError) as exc:st.error(str(exc))
        st.download_button('Download mechanism CSV template',blank.to_csv(index=False).encode('utf-8-sig'),'mechanism_template.csv','text/csv',key=prefix+'_template')
        saved=M.current(S.get('moa_records',[]),base)
        if saved:st.download_button('Save mechanism evidence JSON',json.dumps(saved,indent=2,ensure_ascii=False),'mechanism_evidence.json','application/json',key=prefix+'_json')
