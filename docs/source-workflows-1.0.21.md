# JILFEMA 1.0.21 · Source workflows and spectrum review

### Ecotoxicity sources, regional dossiers and spectrum review (1.0.21)
In Fate & toxicity prediction, expand Find endpoint evidence · databases, literature and imports. The existing endpoint table is retained. The source directory distinguishes direct retrieval, existing connectors, tabular imports, external tools and websites; a link is not an automated connector. Sources cover EU ECHA/IUCLID/EFSA, Swiss Ecotox Centre/FOEN, Danish EPA/DTU, German UBA ETOX, Japanese NITE-CHRIP/J-CHECK, ECOTOX, EnviroTox, NORMAN and other resources. Some dossiers or exports require provider access; native IUCLID .i6z, PDFs and raw ECOTOX ZIP databases are not automatically parsed.

Search ChEMBL identities first and verify structure/salt/stereochemistry before retrieving reported EC10/EC50/LC/IC/AC/growth endpoints. Review organism/receptor, qualifier, units, exposure, evidence type and source citation before adding a record. ChEMBL target descriptions do not automatically become fish, Daphnia, cyanobacteria, AR or ER classifications. Original activity JSON is retained; the selected record can retrieve its original study citation. Europe PMC and PubMed retrieve paper metadata and abstracts where available; a paper hit does not supply a verified numerical EC50. Abstract publication types are retained so reviews are not automatically labelled primary experiments.

NORMAN's NSID service retrieves PNEC reference thresholds. These remain reference records, not experimental EC50. Source rows persist in the project and can be exported or collected into the bibliography. Source records from different databases may describe the same study; they are not automatically counted as independent replicates or pooled. Keep dossier evidence level, region, study reliability, test guideline and underlying original study citation when available.

Use Import source export for CSV/TSV/XLSX worksheet/header preview and explicit field mapping. Current compound names must match. Stage records, then review them individually before transferring to the existing endpoint table. Original rows and references remain available. Predictions/read-across cannot be relabelled as measured, and PNEC/EQS/NOEC/Ki/Kd cannot be relabelled as EC50. Native provider formats need a suitable export or manual extraction with a source citation.

In MS, NORMAN, MassBank and other MS resources appears in the existing spectral/compound managers and non-target workflow. Review SusDat Zenodo release metadata, file size, version and licence before requesting its download. Provider checksum verification precedes local import; the installed list retains source, DOI/version/licence and SHA-256. It is then available offline to suspect screening and annotation. SusDat contributor IDs, CAS, predicted RTI and predicted P-PNEC stay labelled metadata; RTI does not become measured RT and PNEC does not become EC50. Suspect-list membership alone does not confirm a structure. Spectra use the existing MSP/MGF/MassBank importers. mzCloud/mzVault and other restricted resources use their provider website or permitted exports; their proprietary native formats and private APIs are not fabricated as public connectors. Japanese resources include MassBank Japan/MSSJ, RIKEN/MS-DIAL and ReSpect compatible exports.

The spectrum viewer links actual chromatogram points to the nearest matching scan after MS-level/function/polarity/precursor filtering. A selected table row leaves chromatogram focus. It draws finite nonnegative signal points without altering the source arrays, exposes absolute/relative intensity, six-decimal hover masses, full/custom m/z range, recorded/profile/stick drawing and measured/reference colours. A drawing change does not centroid or smooth data. Relative scaling uses each spectrum's full-scan base peak and does not change with zoom. Mirror reference peaks are drawn below zero but hover reports their original positive intensity. Zero-signal cosine comparisons return zero with no matched peaks rather than NaN. Invalid excluded display-point counts are disclosed; original peak rows remain exportable.

EPI Web Suite now exposes organism, duration, endpoint, compound and class plot selection, multi-context comparisons, vertical/horizontal charts and log/linear concentration axes. The former chart was fixed to fish 96-hour LC50; it is now selectable. Every class and endpoint context remains separate. Only source-returned organisms are available: green algae are not relabelled cyanobacteria. Disable the LC50/EC50-only table filter to access returned chronic quantities.

For EPI discrepancies, choose CAS versus SMILES explicitly and inspect property overrides, selected log Kow/solubility, molecular weight/formula, source versions and cache policy. Set EPI default inputs sets CAS preferred with no property overrides; Fetch is a separate explicit action. Refresh can bypass the local 30-day response cache. Compare a saved website JSON/ECOSAR CSV against the current run without changing either set of values. Inputs and percentage differences can be exported. A screenshot alone cannot establish the original model inputs or full precision.

## Clarithromycin comparison

A live CAS-based request for 81103-11-9 with no overrides returned Aliphatic Amines fish 96-h LC50 24.846529 mg/L, Daphnid 48-h LC50 3.389577 mg/L and green-algae 96-h EC50 2.141716 mg/L, matching the provided EPI screenshot after rounding. Selected log Kow was 3.16 (packaged experimental source) and EPI molecular weight 747.972717 g/mol. JILFEMA preserves the returned concentrations without rescaling them. The older app screenshot values 24.19 / 3.307 / 2.081 were not reproduced by this default request; their exact cause remains unverified without the original output/inputs. A live structure-only variant returned HTTP 503 during checking. Current local-property overrides produced different values as expected; they are not used to force a screenshot match.

## Source documentation consulted

- ChEMBL web services: https://chembl.gitbook.io/chembl-interface-documentation/web-services/chembl-data-web-services
- Europe PMC API: https://dev.europepmc.org/RestfulWebService
- PubMed/NCBI E-utilities: https://www.ncbi.nlm.nih.gov/books/NBK25501/
- EPA ECOTOX resource hub: https://www.epa.gov/comptox-tools/ecotoxicology-ecotox-knowledgebase-resource-hub
- IUCLID public API documentation: https://iuclid6.echa.europa.eu/public-api
- NORMAN source API: https://www.norman-network.com/nds/api/
- NORMAN SLE: https://www.norman-network.com/nds/SLE/
- SusDat source release: https://zenodo.org/records/15741861
- Swiss Ecotox Centre: https://www.ecotoxcentre.ch/expert-service/quality-criteria/quality-criteria-for-surface-waters
- Danish QSAR: https://qsardb.food.dtu.dk/database/index.html
- German ETOX: https://recherche.chemikalieninfo.de/etox
- Japanese NITE-CHRIP: https://www.chem-info.nite.go.jp/en/chem/chrip/chrip_search/srhInput
- J-CHECK: https://www.nite.go.jp/chem/jcheck/top.action?request_locale=en
- MassBank API: https://massbank.eu/MassBank-api/ui/
- MassBank Japan/MSSJ: https://www.mssj.jp/english/massbank/index.html
- MS-DIAL/RIKEN: https://systemsomicslab.github.io/compms/msdial/main.html
- MoNA/ReSpect downloads: https://mona.fiehnlab.ucdavis.edu/downloads
- mzCloud: https://www.mzcloud.org/

These directory references can be added through the existing bibliography choices. Cite the particular record/study/model/version used for a result; a website directory entry is not proof it supplied a measured value. External providers retain their own rights and access conditions. No large third-party libraries are redistributed in this ZIP.

## Review and verification

- [Final ecotoxicity/MS review, next priorities and screenshots](ecotox-ms-review-1.0.21.md)
- [Validation results and limits](validation-1.0.21.md)
- [Ecotoxicity source directory (CSV)](ecotox-source-directory.csv)
- [MS resource directory (CSV)](ms-resource-directory.csv)
