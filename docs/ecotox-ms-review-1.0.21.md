# Ecotoxicity and MS review · JILFEMA 1.0.21

## Completed in this update

- Source access is explicit: 30 ecotoxicity resources and 21 MS resources, distinguishing direct APIs, existing connectors, reviewed imports, websites and licensed tools. This is not a claim of 51 automatic public connectors.
- Direct ChEMBL activity/identity retrieval, source-study citation enrichment, Europe PMC/PubMed paper metadata and available abstracts, and NORMAN NSID PNEC retrieval feed one staged source-evidence workflow. Observations require explicit biological/endpoint review before entering the existing endpoint table.
- EU/Swiss/Danish/German/Japanese sources include ECHA/EFSA/IUCLID, Swiss Ecotox Centre/FOEN, Danish EPA/DTU, German UBA ETOX, NITE-CHRIP/J-CHECK and Japanese MS resources. Dossier provenance, study reliability, guideline and original-study reference can be retained. Publication type/abstract copyright are retained where returned.
- Imported observations sharing a study identifier remain distinct when their original source rows differ; reimporting identical rows does not discard other species/endpoints.
- Missing optional EPI property metadata is displayed as missing rather than crashing or changing returned concentrations.
- Source effect types and qualifiers are protected: LC50/EC50/IC50 cannot be substituted for each other, bounds remain bounds, predictions/read-across cannot become measured results, and thresholds/ChV/NOEC/binding constants cannot become EC50.
- NORMAN SusDat has a reviewed, versioned, checksummed download/import path with retained source licence/version/DOI/SHA-256. Offline compound search/suspect annotation can use the installed database. Predicted RTI and P-PNEC stay metadata, not measured RT or EC50.
- Spectrum review now links real chromatogram points to nearest filtered scans, handles zero/invalid signal display, preserves source intensities during zoom, exposes spectrum range/style/colour controls and retains licence/study fields from MassBank reference records.
- ECOSAR charts are no longer fish-only: organism, exposure, endpoint, compounds, chemical classes, multiple contexts and orientation are selectable. Source-returned contexts remain separate and no green-algae-to-cyanobacteria relabelling is performed.
- EPI request inputs, selected properties, cache policy and model versions can be inspected/exported; cache bypass and comparison with saved provider exports are available. CAS-default clarithromycin results reproduced the website screenshot after rounding without recalibrating the returned values.

## Further improvements worth prioritising

1. **Cross-source study grouping:** use DOI/PMID plus species, exposure and assay conditions to help reviewers identify the same experiment appearing in several sources. Current provider-record deduplication is not a claim of independent study counts; values are not pooled automatically.
2. **Native dossier adapters:** dedicated, schema/version-tested IUCLID and ECOTOX database imports would reduce manual column mapping. They need representative exports and, for installation-specific APIs, actual endpoint/authentication information. PDF/abstract extraction should remain reviewable rather than inventing a concentration from free text.
3. **Library evidence classification:** explicit experimental/predicted/library-origin tagging can further strengthen confidence reporting across heterogeneous imported collections. For now, use source/licence/collection metadata and original records; a high similarity or predicted spectrum alone is not reference-standard confirmation.
4. **Real instrument benchmarks:** compare integration areas, precursor/function/polarity handling and fragment selection with representative vendor-exported results under identical settings. Synthetic/display tests do not establish agreement for the user's Waters/Agilent files or all acquisition types.
5. **Study-quality review:** structured CRED/guideline and applicability review would help source selection. This version retains those fields as reported and does not invent an automatic reliability score or regulatory acceptance.

## Clarithromycin classification

Clarithromycin is a macrolide antibiotic. ECOSAR functional-group classes describe different substructures in the same molecule; they are not alternative standards or purity grades. A literature source lists Aliphatic Amines, Esters and ketone-alcohol models together. The reviewed material does not establish one of these as the most frequently reported ECOSAR class. Keep class-specific predictions and domain warnings separate, and compare reliable organism-matched experimental results.

- ECOSAR multi-class literature example, Table 5: https://uvadoc.uva.es/bitstream/handle/10324/16198/Tesis813-160222.pdf
- Primary experimental study, *Aquatic toxicity of the macrolide antibiotic clarithromycin and its metabolites*: https://www.sciencedirect.com/science/article/abs/pii/S0045653514007413

## Running-app screenshots

- [Daphnid source predictions with horizontal chart](progress/1.0.21-epi-daphnid-chart.png)
- [Green algae source predictions](progress/1.0.21-epi-algae-chart.png)
- [Linked spectrum and custom m/z view — synthetic scan](progress/1.0.21-linked-spectrum-zoom.png)
- [Source access directory](progress/1.0.21-source-access-directory.png)
- [Excel source import/review — synthetic observations](progress/1.0.21-dossier-import-review.png)

[Detailed workflow and source documentation](source-workflows-1.0.21.md).

[Validation record: local tests, full cross-platform run, final regression run and live-check limits](validation-1.0.21.md).
