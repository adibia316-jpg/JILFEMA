"""Official reference destinations. Links are separate from automated data connectors."""
SITES = [
 ('CompTox Chemicals Dashboard','https://comptox.epa.gov/dashboard/','Chemical identities, properties, bioactivity and exposure; CTX property connector requires your EPA API key.','chemical,ms,ecotox,prediction'),
 ('ECHA CHEM','https://chem.echa.europa.eu/','Regulatory substance and endpoint records; browse or import referenced values.','chemical,ms,ecotox,prediction'),
 ('EPA EPI Web Suite (beta)','https://episuite.dev/','Direct property/ECOSAR retrieval in Fate & toxicity prediction; preserve inputs, references and applicability.','chemical,ms,ecotox,prediction'),
 ('EPA EPI Suite documentation','https://www.epa.gov/tsca-screening-tools/epi-suitetm-estimation-program-interface','Official model guidance and access to the EPA-linked web beta.','chemical,ms,ecotox,prediction'),
 ('EPA ECOSAR','https://www.epa.gov/tsca-screening-tools/ecological-structure-activity-relationships-ecosar-predictive-model','Aquatic-toxicity model documentation, applicability and EPI Web Suite access.','ecotox,prediction'),
 ('OECD QSAR Toolbox','https://www.oecd.org/en/data/tools/oecd-qsar-toolbox.html','Chemical categories, read-across and model documentation; external tool.','chemical,ms,ecotox,prediction'),
 ('EPA ECOTOX Knowledgebase','https://www.epa.gov/comptox-tools/ecotoxicology-ecotox-knowledgebase-resource-hub','Ecological toxicity study records; retain organism, endpoint, duration and original study citation.','ecotox,prediction,biology'),
 ('PubChem','https://pubchem.ncbi.nlm.nih.gov/','Built-in identity/property connector; original provider and record references accompany observations.','chemical,ms,ecotox,prediction'),
 ('PubChem BioAssay','https://pubchem.ncbi.nlm.nih.gov/','Built-in assay summary, protocol and reported-readout retrieval by CID/AID/SID.','ecotox,biology'),
 ('MassBank','https://massbank.eu/','Experimental mass spectra and accession references; existing spectrum/fragment connector.','ms,chemical'),
 ('NCBI nucleotide and protein records','https://www.ncbi.nlm.nih.gov/nuccore/','Built-in accession-referenced sequence search/retrieval for local analysis.','biology'),
 ('PubMed','https://pubmed.ncbi.nlm.nih.gov/','Built-in literature search; retain PMID/DOI and original study context.','ecotox,biology'),
]


def panel(context,key):
    import pandas as pd
    import streamlit as st
    with st.expander('Online reference sites · data sources and model documentation'):
        all_sites=st.checkbox('Show reference sites for every workflow',False,key=key+'_all')
        rows=[r for r in SITES if all_sites or context in r[3].split(',')]
        for name,url,note,_ in rows:
            st.markdown(f'[{name}]({url}) — {note}')
        st.caption('Links open in your browser when clicked. Automated lookups use the Online look-ups switch. '
                   'A reference link does not mean its models run inside JILFEMA. Cite the specific record/study, '
                   'model/version and access date for a value; a directory link alone is not its evidence.')
        credit=st.multiselect('Reference sites to credit', [r[0] for r in rows],key=key+'_credit_sites')
        if st.button('Add selected sites to bibliography',disabled=not credit,key=key+'_credit_add'):
            from jilfema import bibliography as B
            incoming=[B.record(Title=name,URL=url,Context=note,Type='Reference site (user-selected)') for name,url,note,_ in rows if name in credit]
            st.session_state['bibliography_records']=B.merge(st.session_state.get('bibliography_records',[]),incoming)
            st.session_state['bib_version']=st.session_state.get('bib_version',0)+1
            st.success('Added to Report → Credits & references. Review metadata before citing.')
        frame=pd.DataFrame([{'Source':r[0],'URL':r[1],'Use / access':r[2]} for r in rows])
        st.download_button('Download reference-site directory',frame.to_csv(index=False).encode(),
                           'reference_sites.csv','text/csv',key=key+'_directory')
