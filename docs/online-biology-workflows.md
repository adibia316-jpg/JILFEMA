# Online phylogeny and phenotype evidence (1.0.11)

The app runs locally. Online look-ups are optional and requests require an explicit
button press. Loaded sequences are not submitted to a remote alignment or BLAST
service. Public search terms, accession identifiers, CIDs or assay IDs are queried.

## Phylogeny / reference sequences

Search NCBI nuccore or protein using Entrez organism/gene/accession terms. The
maximum record length is included explicitly in the displayed effective query.
Searches return at most 50 hits; downloads accept 1–20 records, at most 100,000
symbols each and 500,000 total. Download full GenBank/GenPept records, parse the
accession.version and source annotations, and export FASTA plus metadata CSV.
Choose homologous loci, inspect source annotations and perform appropriate QC.
RNA U is converted to T for the local nucleotide analysis, matching the existing
import workflow; normalization is recorded and the original GenBank text is retained.

Downloaded sequences can become the active local alignment/phylogeny dataset or a
local identification reference set. Uploaded/path references take precedence over
the online set. Identification results retain record links and source references.
Active sequence provenance and online reference FASTA/metadata survive project
save/reopen. Save downloaded GenBank and CSV separately to preserve the full raw
record; the project keeps the active analysis sequences and reference provenance.

## Phenotype / observed effects

PubChem compound assay summaries preserve provider field names, activity outcome,
activity strings, qualifiers, units, assay IDs and assay names. Users filter rows
and can fetch the full assay description/protocol JSON with source references.
When the summary omits numerical data, select the assay (AID) and substance record
(SID) to retrieve detailed reported result fields. The endpoint/type, relation,
value and units remain separate provider fields in long format, with a numeric
column only for explicitly numeric results. Depositor IDs and reported study
PMIDs/DOIs are retained; raw JSON plus citations can be downloaded. These fields
are not automatically normalized or pooled.

A summary may describe enzyme, cell or organism experiments: no phenotype or
resistance classification is inferred automatically. Missing values stay missing.
Reported concentrations are not automatically reinterpreted as EC50, LC50 or MIC.
Pooling incompatible species, strains, endpoints or durations is not automated.

PubMed searches return paper metadata, PMID, DOI and source URLs for organism/
phenotype queries (including growth inhibition or resistance). These are literature
hits, not automatically extracted or verified traits. Source references and assay
protocols can be exported for offline review. Filtered observations can become the
current data table, preserving source fields. Structure-based toxicity predictions
remain separate from retrieved observations and literature records.

## Services and verification

- [NCBI E-utilities](https://www.ncbi.nlm.nih.gov/books/NBK25501/)
- [NCBI usage guidance](https://www.ncbi.nlm.nih.gov/books/NBK25497/)
- [PubChem PUG REST](https://pubchem.ncbi.nlm.nih.gov/docs/pug-rest)
- Record-specific accession, AID and PMID links are included in downloads.

NCBI calls are spaced by at least 0.4 seconds per process (no API key required).
Existing request size/time limits, approved-host checks and 30-day cache apply.
Text and JSON cache entries are separated. Browser workers use public XMLHttpRequest
under normal browser TLS/CORS rules; authenticated browser calls are refused. Service
rate limits can still apply to shared outbound addresses. Errors are shown for retry.

Tests use synthetic sequence/assay/literature fixtures, verify original activity
strings and provenance, browser request/redirect checks, project roundtrips and
local analysis/reference handoffs. Live smoke checks retrieved Microcystis 16S
records, PubMed results, PubChem assay summaries and a protocol. Physical iPad
execution has not been validated. The managed Chromium direct-API probe was blocked
by its certificate trust (ERR_CERT_AUTHORITY_INVALID); desktop backend HTTPS
retrieval succeeded with normal CA verification. Sequence processing requires Biopython; phenotype
and literature table browsing does not require RDKit.
