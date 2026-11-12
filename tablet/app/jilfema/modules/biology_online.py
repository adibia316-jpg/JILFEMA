"""Optional online sequence and phenotype evidence workflows; results can be exported locally."""
import json
import pandas as pd
import streamlit as st
from jilfema import bio_online as B, online
from jilfema.common import download_df

SEQUENCES='🌐 Find sequences online (NCBI)'
PHENOTYPE='🌐 Phenotype & observed effects'
S=st.session_state


def _enabled():
    if online.enabled():
        return True
    st.info('Enable Online look-ups in sidebar → Online services to search. Previously downloaded records remain available below.')
    return False


def sequences_page():
    st.subheader(SEQUENCES)
    st.caption('Search public NCBI records by organism, marker/gene or accession. Review the record, locus and '
               'sequence type before alignment. Search terms and selected accession IDs are sent; loaded sample sequences stay local.')
    enabled=_enabled()
    database=st.selectbox('Sequence database',list(B.DATABASES),key='bio_seq_db')
    query=st.text_input('Organism, gene/marker or accession',key='bio_seq_query',
                        placeholder='Microcystis aeruginosa[Organism] AND 16S ribosomal RNA')
    c1,c2=st.columns(2)
    limit=c1.number_input('Search results',1,50,20,key='bio_seq_limit')
    length=c2.number_input('Maximum record length',1,100000,10000,key='bio_seq_length')
    if st.button('Search NCBI sequences',key='bio_seq_go',disabled=not enabled):
        try:
            with st.spinner('Searching NCBI…'):
                rows,info=B.search_sequences(query,B.DATABASES[database],limit,length)
            S['bio_seq_search']=(rows,info)
            S['bio_seq_search_ver']=S.get('bio_seq_search_ver',0)+1
        except Exception as exc:
            S.pop('bio_seq_search',None)
            st.error(f'Search failed: {exc}')
    stored=S.get('bio_seq_search')
    if stored:
        rows,info=stored
        st.caption(f"{info['Total matching records']:,} matching records; query: {info['Effective query']}")
        if rows:
            frame=pd.DataFrame(rows);frame.insert(0,'Use',False)
            chosen=st.data_editor(frame,disabled=list(frame.columns[1:]),hide_index=True,
                                  key=f"bio_seq_pick_{S.get('bio_seq_search_ver',0)}",
                                  column_config={'Source URL':st.column_config.LinkColumn('Source record')})
            selection=chosen.loc[chosen['Use']]
            if st.button('Download selected sequence records',key='bio_seq_fetch',disabled=not enabled or selection.empty):
                try:
                    databases=selection['Database'].unique()
                    if len(databases)!=1:
                        raise ValueError('Select records from one sequence database.')
                    with st.spinner('Downloading sequence records and source metadata…'):
                        S['bio_seq_download']=B.fetch_sequences(selection['UID'],databases[0])
                except Exception as exc:
                    st.error(f'Download failed: {exc}')
        else:
            st.info('No sequence records matched. Check spelling, marker and maximum length.')
    data=S.get('bio_seq_download')
    if data:
        st.success(f"{len(data['records'])} downloaded sequences retained locally in this session.")
        st.dataframe(pd.DataFrame(data['metadata']),hide_index=True,
                     column_config={'Source URL':st.column_config.LinkColumn('NCBI source',display_text='NCBI record')})
        a,b=st.columns(2)
        a.download_button('Save FASTA',data['fasta'],'ncbi_sequences.fasta','text/plain',key='bio_seq_fasta')
        b.download_button('Save GenBank records',data['genbank'],'ncbi_sequences.gb','text/plain',key='bio_seq_gb')
        download_df(pd.DataFrame(data['metadata']),'ncbi_sequence_references',key='bio_seq_refs_download')
        a,b=st.columns(2)
        if a.button('Use for alignment and phylogeny',key='bio_seq_use'):
            from jilfema.modules.genomics import _set_records
            _set_records(data['records'],'NCBI downloaded records')
            S['seq_source_metadata']=data['metadata']
            st.success('Loaded. Choose Alignment, then Phylogenetic tree in Sequences & phylogeny.')
        if b.button('Use as identification reference set',key='bio_seq_reference'):
            S['seq_online_reference_fasta']=data['fasta']
            S['seq_online_reference_metadata']=data['metadata']
            S.pop('seq_ident',None)
            st.success('Reference set ready in Identify sequences (reference set).')
        st.caption('Save FASTA/GenBank and the references CSV to keep records across sessions. Downloaded sequences '
                   'need homologous loci and suitable alignment; database membership does not establish phenotype.')


def phenotype_page():
    st.subheader(PHENOTYPE)
    st.caption('Find published assay observations and phenotype literature. Keep the organism/strain, endpoint, '
               'exposure conditions, units and protocol together when interpreting a phenotype. These records '
               'are separate from structure-based toxicity predictions.')
    enabled=_enabled()
    mode=st.radio('Evidence source',['PubChem assay observations','Phenotype literature (PubMed)'],key='bio_ph_source')
    if mode.startswith('PubChem'):
        cid=st.text_input('Compound PubChem CID',key='bio_ph_cid',placeholder='2244')
        st.caption('Find a CID using Find compounds online. Assay summaries may include cell, enzyme or organism '
                   'studies; the summary alone does not identify an assay as a whole-organism phenotype.')
        if st.button('Find assay observations',key='bio_ph_go',disabled=not enabled):
            try:
                with st.spinner('Retrieving PubChem assay observations…'):
                    S['bio_ph_assays']=B.assay_observations(cid)
                    S['bio_ph_assay_cid']=cid
            except Exception as exc:
                S.pop('bio_ph_assays',None)
                st.error(f'Lookup failed: {exc}')
        table=S.get('bio_ph_assays')
        if table is not None:
            st.caption(f"Saved search: CID {S.get('bio_ph_assay_cid','')}; {len(table):,} assay rows.")
            if not table.empty:
                query=st.text_input('Filter assay text (organism, growth, endpoint, resistance…)',key='bio_ph_filter')
                view=table.loc[table.astype(str).apply(lambda c:c.str.contains(query,case=False,regex=False)).any(axis=1)] if query else table
                st.caption(f'{len(view):,} rows after filtering. Activity fields retain their original reported strings and units.')
                front=[c for c in ['AID','Assay Name','Activity Outcome','Activity Name','Activity Value [uM]','CID','Source URL'] if c in view]
                display=view[front+[c for c in view if c not in front]]
                st.dataframe(display,hide_index=True,column_config={'Source URL':st.column_config.LinkColumn('Assay source',display_text='BioAssay record'),
                                                                    'Assay Name':st.column_config.TextColumn(width='large')})
                download_df(view,'phenotype_assay_observations',key='bio_ph_assay_dl')
                if st.button('Use filtered observations as data table',key='bio_ph_use',disabled=view.empty):
                    S['df']=view.copy();S['data_name']='PubChem assay observations'
                    S['data_version']=S.get('data_version',0)+1
                    st.success('Loaded as the current table. Select appropriate comparable endpoints before analysis.')
                if 'AID' in view and not view.empty:
                    aids=list(dict.fromkeys(view['AID'].astype(str)))
                    aid=st.selectbox('Assay protocol to inspect',aids,key='bio_ph_aid')
                    if st.button('Fetch assay description and protocol',key='bio_ph_protocol_go',disabled=not enabled):
                        try:
                            S['bio_ph_protocol']=B.assay_description(aid)
                        except Exception as exc:
                            st.error(f'Protocol lookup failed: {exc}')
                    if 'SID' in view:
                        substances=list(dict.fromkeys(view.loc[view['AID'].astype(str)==str(aid),'SID'].astype(str)))
                        sid=st.selectbox('Substance record for detailed readouts',substances,key='bio_ph_sid')
                        if st.button('Fetch detailed reported assay readouts',key='bio_ph_readouts_go',disabled=not enabled):
                            try:
                                with st.spinner('Retrieving reported result fields, qualifiers and units…'):
                                    S['bio_ph_readouts']=B.assay_readouts(aid,sid)
                            except Exception as exc:
                                st.error(f'Readout retrieval failed: {exc}')
            else:
                st.info('No assay observations returned for this compound.')
        protocol=S.get('bio_ph_protocol')
        if isinstance(protocol,dict):
            with st.expander('Downloaded assay description and source',expanded=True):
                st.write(protocol['Reference'])
                st.json(protocol['description'])
                st.download_button('Save assay protocol with reference',json.dumps(protocol,ensure_ascii=False,indent=2),
                                   'assay_protocol.json','application/json',key='bio_ph_protocol_dl')
        readouts=S.get('bio_ph_readouts')
        if readouts:
            st.subheader('Downloaded reported result fields')
            st.caption(readouts['Reference'])
            if readouts['rows']:
                values=pd.DataFrame(readouts['rows'])
                front=[c for c in ['Result name','Reported text','Numeric value','AID','SID','Study PMIDs','Study DOI','Source URL'] if c in values]
                st.dataframe(values[front+[c for c in values if c not in front]],hide_index=True,
                             column_config={'Source URL':st.column_config.LinkColumn('Source record')})
                download_df(values,'phenotype_reported_readouts',key='bio_ph_readouts_dl')
                if st.button('Use reported readouts as data table',key='bio_ph_readouts_use'):
                    S['df']=values.copy();S['data_name']='PubChem reported assay readouts'
                    S['data_version']=S.get('data_version',0)+1
                    st.success('Loaded the reported fields and their source references as the current data table.')
            else:
                st.info('No detailed result fields were returned for the selected substance.')
            st.caption('Read the endpoint/type, relation, value and units together with the protocol. Provider fields '
                       'are preserved in long format; missing numeric values remain missing.')
            st.download_button('Save raw assay data and source reference',json.dumps(readouts,ensure_ascii=False,indent=2),
                               'assay_readouts_with_reference.json','application/json',key='bio_ph_raw_dl')
        st.caption('Active/inactive is an assay-specific outcome, not a resistance classification or '
                   'OECD validity result. Missing activity values remain missing; values are not automatically '
                   'treated as EC50, LC50 or MIC. Studies with different organisms, durations or endpoints must not be pooled automatically.')
    else:
        query=st.text_input('Organism and phenotype/effect query',key='bio_lit_query',
                            placeholder='cyanobacteria growth inhibition antibiotics')
        limit=st.number_input('Literature results',1,50,20,key='bio_lit_limit')
        if st.button('Search phenotype literature',key='bio_lit_go',disabled=not enabled):
            try:
                with st.spinner('Searching PubMed…'):
                    rows,count=B.search_literature(query,limit)
                S['bio_literature']=(rows,count,query)
            except Exception as exc:
                S.pop('bio_literature',None)
                st.error(f'Literature lookup failed: {exc}')
        stored=S.get('bio_literature')
        if stored:
            rows,count,term=stored
            st.caption(f'{count:,} literature matches; showing {len(rows)} for: {term}')
            if rows:
                frame=pd.DataFrame(rows)
                st.dataframe(frame,hide_index=True,column_config={'Source URL':st.column_config.LinkColumn('PubMed record')})
                download_df(frame,'phenotype_literature_references',key='bio_lit_dl')
                with st.expander('Copy source references'):
                    st.code('\n\n'.join(r['Reference'] for r in rows),language=None)
            else:
                st.info('No PubMed records matched.')
        st.caption('Literature hits identify papers to review. The app does not infer observed traits or extract '
                   'experimental concentrations from a paper title.')
