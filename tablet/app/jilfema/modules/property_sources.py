"""Shared property-source preferences, review and citable evidence imports."""
import hashlib
import json
import pandas as pd
import streamlit as st
from jilfema import property_evidence as E


def preferences(key):
    with st.expander('Property lookup preference · preferred source first'):
        preferred=st.selectbox('Preferred automated provider', ['PubChem','CompTox'],key=key+'_provider')
        alternatives=st.checkbox('Also collect alternative-provider values for comparison',False,key=key+'_alternatives')
        st.caption('First try the preferred provider for the required properties. Other providers fill gaps. '
                   'Alternative observations are retained with their own citations; they are not averaged. '
                   'CompTox needs your EPA API key and the desktop transport. Referenced ECHA/EPI Suite/QSAR results can be imported below.')
    return preferred,alternatives


def panel(table,ph,key):
    from jilfema.ms import props
    if table is None or table.empty:return table
    current=pd.DataFrame([props.finish(E.apply(row,E.seed(row)),ph) for _,row in table.iterrows()])
    with st.expander('Property evidence · values, references and selected inputs'):
        st.caption('Each compound/property can have several records. Select one value per property, or several '
                   'references reporting the identical value. Different conditions or rounded values can explain '
                   'differences; no average is calculated. Primary pKa fields concern the strongest modeled sites; '
                   'other ionisation sites can remain model estimates.')
        all_records=[]
        for _,row in current.iterrows():all_records+=E.seed(row)
        if all_records:
            evidence=pd.DataFrame(all_records)
            different=evidence.groupby(['Compound','Property'])['Value'].nunique()
            n=int((different>1).sum())
            if n:st.info(f'{n} compound/property group(s) contain different values. Review conditions, source type and model applicability before selecting.')
            front=['Selected','Compound','Property','Value','Units','Provider','Evidence type','Record URL','Reference','Conditions / original text']
            evidence=evidence[[c for c in front if c in evidence]+[c for c in evidence if c not in front]]
            version=hashlib.sha256(evidence.to_json().encode()).hexdigest()[:10]
            edited=st.data_editor(evidence,hide_index=True,disabled=[c for c in evidence if c!='Selected'],
                                  key=f'{key}_evidence_{version}',
                                  column_config={'Record URL':st.column_config.LinkColumn('Source record')})
            if st.button('Apply selected property values and references',key=key+'_apply'):
                try:
                    selected={str(r['Evidence ID']):bool(r['Selected']) for _,r in edited.iterrows()}
                    updates=[]
                    for _,base in current.iterrows():
                        ledger=E.seed(base)
                        for prop in dict.fromkeys(r['Property'] for r in ledger):
                            group=[r for r in ledger if r['Property']==prop]
                            old={r['Evidence ID'] for r in group if r.get('Selected')}
                            new={r['Evidence ID'] for r in group if selected.get(r['Evidence ID'])}
                            if old and not new:raise ValueError(f'{base["Compound"]} / {prop}: choose a value before applying.')
                            for record in group:
                                record['Selected']=record['Evidence ID'] in new
                                if new!=old and record['Selected']:record['Pinned']=True
                        updates.append(props.finish(E.apply(base,ledger),ph))
                    current=pd.DataFrame(updates)
                    st.success('Selected values and their references applied. Derived properties use these inputs.')
                    st.session_state[key+'_needs_rerun']=True
                except ValueError as exc:st.error(str(exc))
            # Export includes selected and alternative references, not only a provider name.
            extra=sorted(set(evidence['Property'])-set(E.UNITS))
            if extra:st.caption('Reference-only parameters: '+', '.join(extra)+'. They are retained without overriding calculation inputs.')
            parameter=st.selectbox('Evidence parameter to use as a data table',sorted(evidence['Property'].unique()),key=key+'_data_property')
            subset=evidence.loc[evidence['Property']==parameter].copy()
            if subset['Units'].nunique()>1:st.info('This parameter has mixed units; normalize them before statistical use.')
            if st.button('Use this parameter evidence as data table',key=key+'_to_data',disabled=subset['Units'].nunique()>1):
                st.session_state['df']=subset
                st.session_state['data_name']='Property evidence: '+parameter
                st.session_state['data_version']=st.session_state.get('data_version',0)+1
                st.success('Loaded the evidence records and references as the current data table.')
            st.caption('Evidence rows can include alternative values or several citations for one observation; citations are not independent experimental replicates.')
            st.download_button('Download all property evidence (CSV)',evidence.to_csv(index=False).encode(),
                               'property_evidence.csv','text/csv',key=key+'_download')
        if st.button('Save referenced compounds to the local library',key=key+'_save_library',
                     help='Saves structures and all property evidence in Referenced compounds. Same-name entries in this managed list are updated.'):
            from jilfema.ms import compounds
            saved=[]
            for _,row in current.iterrows():
                saved.append({'Name':row['Compound'],'Formula':row['Chemical formula'],'SMILES':row['SMILES'],
                              'InChIKey':row.get('InChIKey',''),'CAS':row.get('CAS No',''),
                              'Category':row.get('Category/Use',''),'Property evidence':json.dumps(E.seed(row),ensure_ascii=False),
                              'Property sources':row.get(E.SUMMARY,''),'Source':row.get('Source',''),
                              'Source URL':row.get('Source URL',''),'Reference':row.get('Reference',''),
                              'Accessed (UTC)':row.get('Accessed (UTC)','')})
            compounds.add_compounds(saved,'Referenced compounds')
            st.success('Saved in Referenced compounds. The same structures and evidence are available offline in other chemical workflows.')
        st.markdown('**Add referenced values from another site or study**')
        columns=['Compound','Property','Value','Units','Provider','Evidence type','Record URL','Reference',
                 'Model / version','Conditions / original text','Qualifier']
        blank={c:'' for c in columns};blank.update({'Compound':current['Compound'].iloc[0],'Property':'Log Kow',
                  'Value':None,'Units':'dimensionless','Evidence type':'User-entered / existing','Qualifier':'='})
        manual=st.data_editor(pd.DataFrame([blank]),hide_index=True,num_rows='dynamic',key=key+'_manual',
                             column_config={'Compound':st.column_config.SelectboxColumn(options=list(current['Compound'].unique())),
                                            'Property':st.column_config.TextColumn(help='Calculation input names: '+', '.join(E.UNITS)+'. Other numeric parameters are retained as reference-only records.'),
                                            'Value':st.column_config.NumberColumn(),
                                            'Evidence type':st.column_config.SelectboxColumn(options=['Experimental (reported)','Reported (review)','Predicted','User-entered / existing'])})
        upload=st.file_uploader('Import property evidence (CSV / Excel)',type=['csv','tsv','xlsx'],key=key+'_upload')
        frame = manual
        import_error = False
        if upload is not None:
            try:
                from jilfema.common import read_table
                sheet = None
                if upload.name.lower().endswith('.xlsx'):
                    book = pd.ExcelFile(upload)
                    sheet = st.selectbox('Worksheet', book.sheet_names, key=key+'_sheet')
                header = st.number_input('Header row (1 = first row)', min_value=1, value=1, step=1, key=key+'_header')
                upload.seek(0)
                frame = read_table(upload, sheet_name=sheet, header=int(header)-1)
                if frame.empty:
                    raise ValueError('The selected table has no data rows. Choose another worksheet/header or export populated records.')
                st.caption(f'Import preview · {len(frame)} rows · {len(frame.columns)} columns')
                st.dataframe(frame.head(100), hide_index=True)
                st.caption('Required evidence columns: Compound, Property, Value and Units. Keep Provider, Record URL and Reference for attribution.')
            except Exception as exc:
                import_error = True
                st.error(f'Cannot preview evidence: {exc}')
        if st.button('Add imported / entered evidence for review', key=key+'_import', disabled=import_error):
            try:
                current=E.import_evidence(current,frame)
                st.success('Evidence added for review. Select the values to use.')
                st.session_state[key+'_needs_rerun']=True
            except Exception as exc:st.error(f'Evidence import failed: {exc}')
        st.download_button('Download blank evidence template',pd.DataFrame(columns=columns).to_csv(index=False).encode(),
                           'property_evidence_template.csv','text/csv',key=key+'_template')
        st.caption('Use exact displayed compound names and explicit units. Water solubility is normalized to mol/L; '
                   'measured toxicity inputs to mg/L. The original value/unit text and references remain in the ledger. '
                   'Bounds are retained but cannot be applied as exact values. Predicted toxicity cannot populate measured-value inputs.')
    return current
