"""Official reference destinations. Links are separate from automated data connectors."""
SITES = [
 ('OPERA (NIEHS)', 'https://github.com/NIEHS/OPERA', 'Published physicochemical/fate and selected toxicity models, including model applicability information; external software, not an installed JILFEMA engine.', 'chemical,ecotox,prediction'),
 ('Chemprop', 'https://github.com/chemprop/chemprop', 'Published molecular machine-learning framework; endpoint-specific trained models and validation data are still required.', 'chemical,prediction'),
 ('matchms', 'https://github.com/matchms/matchms', 'Published MS/MS processing and similarity-scoring reference; not an additional installed dependency.', 'ms'),
 ('BioTransformer', 'https://github.com/Wishartlab-openscience/Biotransformer', 'Published metabolism and TP prediction reference; external model, not the JILFEMA rule engine.', 'ms,prediction'),
 ('SyGMa', 'https://github.com/3D-e-Chem/sygma', 'Published phase I/II metabolism reference; separate software, not an installed JILFEMA engine.', 'ms,prediction'),
 ('enviPath', 'https://envipath.org/', 'Environmental microbial biotransformation data and pathway prediction; retain dataset, model and source terms.', 'ms,ecotox,prediction'),
 ("TRIDENT", "https://trident.serve.scilifelab.se/", "External EC10/EC50 predictions. Preserve organism/effect, duration, model version and publication; not an installed model or confirmed bundling licence.", "ecotox,prediction"),
 ('MZmine raw data overview', 'https://mzmine.github.io/mzmine_documentation/latest/visualization_modules/raw_data_overview/raw_data_overview.html', 'Linked chromatogram/spectrum interface reference; not an executed dependency.', 'ms'),
 ('Agilent MassHunter quantitative review', 'https://www.agilent.com/en/p/software-informatics/mass-spectrometry/quantitative-analysis', 'Batch and exception review interface reference.', 'ms'),
 ('Thermo TraceFinder 5.0 user guide', 'https://documents.thermofisher.com/TFS-Assets/CMD/manuals/man-xcali-97863-tracefinder-50-user-efs-manxcali97863-en.pdf', 'Quantitation-review layout reference; no vendor equivalence claimed.', 'ms'),
 ('jamovi results and annotations', 'https://www.jamovi.org/getting-started.html', 'Interface reference for editable results, notes and sharing.', 'statistics,report'),
 ('JASP analysis and export guide', 'https://jasp-stats.org/wp-content/uploads/2020/11/Statistical-Analysis-in-JASP-A-Students-Guide-v14-Nov2020.pdf', 'Results/export interface reference.', 'statistics,report'),

 ('R stats weighted least squares reference','https://search.r-project.org/R/refmans/stats/html/lm.html','Method reference only: JILFEMA uses Python weighted least squares and numerical cross-checks; R is not required.','ms'),
 ('XCMS preprocessing reference','https://bioconductor.org/packages/release/bioc/vignettes/xcms/inst/doc/xcms.html','Reference for ROI, peak detection and preprocessing concepts. JILFEMA does not run XCMS or claim identical output.','ms'),
 ('CAMERA annotation reference','https://bioconductor.org/packages/release/bioc/manuals/CAMERA/man/CAMERA.pdf','Reference for isotope/adduct annotation concepts, not an executed R dependency.','ms'),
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


from jilfema.ecotox_sources import SOURCES as _ECOTOX_SOURCES
SITES += [(name,url,access+': '+note,'ecotox,prediction,biology') for name,url,access,note in _ECOTOX_SOURCES
          if url not in {r[1] for r in SITES}]

from jilfema.ms.sources import RESOURCES as _MS_RESOURCES
SITES += [(name,url,access+': '+note,'ms,chemical') for name,kind,access,url,note in _MS_RESOURCES
          if url not in {r[1] for r in SITES}]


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
