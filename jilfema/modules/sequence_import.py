"""Sample-list driven local import shared by MS browsing and target quantitation."""
import hashlib
import os
import pandas as pd
import streamlit as st
from jilfema.ms.sequence import resolve_sequence
from jilfema.common import download_df

S=st.session_state
QUANT_SOURCE='A sample list on this computer (linked data files)'


def signature(plan):
    paths,samples=plan.batch()
    stats=[]
    for path in paths:
        info=os.stat(path)
        stats.append((path,info.st_size,info.st_mtime_ns))
    payload=repr((plan.sha256,stats))+samples.to_json(orient='records')
    return hashlib.sha256(payload.encode()).hexdigest()


def activate(plan):
    paths,samples=plan.batch()
    current_signature=signature(plan)
    for key in ['qb_xics','qb_errors','qb_pk','qb_pk_key','qb_override','qb_excl','qb_is_ov',
                'qb_restored','qb_levels','qb_truth','qb_meth_used']:
        S.pop(key,None)
    S['qb_sources']=paths
    S['qb_samples']=samples
    S['qb_samples_ver']=S.get('qb_samples_ver',0)+1
    S['qb_sequence_signature']=current_signature
    S['qb_sequence_path']=plan.list_path
    from jilfema import activity
    activity.log('Sample list linked',f'{plan.list_path} · SHA-256 {plan.sha256} · {len(paths)} injections')


def _activate_and_navigate():
    try:
        plan=resolve_sequence(S.get('seq_list_path',''),S.get('seq_data_folder',''))
        activate(plan)
    except (ValueError,OSError,ImportError) as exc:
        S['_sequence_error']=str(exc)
        return
    S['ms_function']='📊 Quantitation batch (many samples & compounds)'
    S['qb_src']=QUANT_SOURCE


def tool(for_quant=False):
    st.subheader('Sample list → linked data files')
    if S.get('_sequence_error'):
        st.error(S.pop('_sequence_error'))
    st.caption('Enter the exported sample-list path. Relative filenames resolve beside the list or in a Data folder; '
               'an optional data-folder override handles moved runs. Raw files stay on disk. CSV, TXT, TSV and XLSX exports are supported.')
    st.download_button('Download sample-list CSV template',
                       'File Name,Sample Type,Sample ID,Level,Dil Factor,Group,Batch\nSample01.raw,Standard,Standard 1,1,1,standards,1\nSample02.raw,QC,Pooled QC,1,1,QC,1\nSample03.raw,Sample,Effluent,,5,treated,1\n',
                       'sample_list_template.csv','text/csv',key='seq_template_dl')
    path=st.text_input('Sample list on this computer',key='seq_list_path',
                       placeholder=r'C:\Data\Project\sample_list.csv')
    folder=st.text_input('Data folder override (optional)',key='seq_data_folder',
                         placeholder=r'C:\Data\Project\Data')
    st.caption('Example: sample_list.csv and Sample01.raw / Sample02.raw in the same folder. '
               'The File Name column can contain Sample01.raw, a relative path, or a full path.')
    if not path.strip():
        return None
    try:
        plan=resolve_sequence(path,folder)
        current_signature=signature(plan) if plan.ready else None
    except (ValueError,OSError,ImportError) as exc:
        st.error(str(exc))
        return None
    table=plan.rows
    st.dataframe(table[['Source file','Sample name','Type','Level','Dilution factor','Status','Resolved path','Resolution']],
                 hide_index=True,height=min(360,90+35*len(table)))
    counts=table.Status.value_counts().to_dict()
    st.caption(' · '.join(f'{name}: {counts.get(name,0)}' for name in ['Found','Missing','Ambiguous','Skipped']))
    download_df(table,'sample_list_file_preview','Download file-link preview',key='seq_preview_dl')
    if not plan.ready:
        st.warning('Resolve missing/ambiguous active entries before loading. Skip rows are not loaded. '
                   'If raw and converted files share a stem, specify the extension in the sample list.')
        return None
    st.caption('Found means present on disk; the data reader validates each run when opened. '
               'Compound-specific standard concentrations still need the batch level table.')
    if for_quant:
        if st.button('Use sample list and linked files',key='seq_use_quant',type='primary'):
            activate(plan)
            st.rerun()
        if S.get('qb_sequence_signature')!=current_signature:
            st.info('Apply this list to initialise the batch. This resets previous batch results and integration overrides.')
            return None
        st.success(f'{len(plan.batch()[0])} linked injections ready. Files are read during batch processing.')
        return plan
    left,right=st.columns(2)
    if left.button('Open listed runs for browsing',key='seq_open_runs',type='primary'):
        from jilfema.ms import io as msio
        from jilfema.modules.ms_ident import add_run
        paths,_=plan.batch()
        opened=0
        bar=st.progress(0.)
        metadata=S.setdefault("ms_sequence_metadata",{})
        active=plan.rows[plan.rows.Type!='Skip'].reset_index(drop=True)
        for index,file in enumerate(paths):
            try:
                existing=next((name for name,run in S.get('ms_runs',{}).items()
                               if getattr(run,'_sequence_source',None)==file),None)
                if existing is None:
                    run=msio.read_any(file,lazy='auto')
                    run._sequence_source=file
                    existing=add_run(run)
                row=active.iloc[index]
                study_type='Skip' if row.Type=='Standard' else row.Type
                metadata[existing]={'Type':study_type,'Group':row.get('Group',''),
                                    'Use':study_type!='Skip','Order':int(row['Order']),
                                    'Batch':row.get('Batch','') or '1'}
                opened+=1
            except Exception as exc:
                st.error(f'{os.path.basename(file)}: {exc}')
            bar.progress((index+1)/len(paths))
        bar.empty()
        S['_sequence_study_refresh']=True
        st.success(f'Opened {opened} of {len(paths)} listed runs.')
    right.button('Use list for target quantitation',key='seq_to_quant',on_click=_activate_and_navigate)
    return plan
