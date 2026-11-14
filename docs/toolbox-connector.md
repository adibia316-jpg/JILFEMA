# Local Toolbox connector and MS cache review · 1.0.14

This update includes all local 1.0.13 EPI/ECOSAR, BCF/fate, chart-label and colour changes. It is developed/tested without GitHub Actions.

## Connect to the supplied Toolbox instance

1. On your Windows laptop, keep **QSAR Toolbox WebSuite** running. Your screenshot shows port **61410** and the Swagger index is http://127.0.0.1:61410/swagger/index.html.
2. Run the updated desktop JILFEMA on that same laptop. In Ecotoxicology → Fate & toxicity prediction, enter/resolve your compounds with Predict.
3. Choose **Prediction results source → OECD QSAR Toolbox (local)**.
4. Keep the service address **http://127.0.0.1:61410**, tick **Enable local Toolbox requests**, and click **Connect and check Toolbox versions**. The actual server and WebAPI versions are displayed. Change the port if WebSuite changes it.
The same connector is also available on MS → Compound property table: create the property table and tick **Show local QSAR Toolbox property connector**. Showing the panel does not start a connection or replace selected property evidence.

The same connector is also available on MS → Compound property table: create the property table and tick **Show local QSAR Toolbox property connector**. Showing the panel does not start a connection or replace selected property evidence.

5. Select compounds and click **Match selected compounds in Toolbox**. Matching is by supplied SMILES with returned structures verified. Exact stereochemistry is the default. Enable the explicit stereochemistry option only if a same-connectivity/unspecified-stereo match is appropriate. If several matches remain, choose the returned ChemID explicitly.
6. Click **Load available property calculators**, then select the BCF, partitioning or other calculators actually returned by your installation. Click **Run selected calculators for matched compounds**. Calculator GUIDs, descriptions, observed/calculated flags and object references come from your running service; none are guessed.
7. For database records, expand **Retrieve database endpoint records**, load endpoint positions, choose a position and load its endpoints. Retrieve the selected endpoint with metadata. The app preserves the source's DataType, RigidPath, qualifiers, bounds, original units and metadata (including species, duration or citations where supplied).
8. In the same section, load QSAR models at a selected endpoint position, choose a returned model, then click **Check domain and run selected QSAR model**. The separate domain-check response, prediction DomainResult/DomainExplain and object reference are retained, including out-of-domain results. These are not automatically treated as validated or measured values.
9. Download the combined CSV or full JSON. Projects retain source evidence; opening another project clears the old connection/catalogs/evidence. Import a JILFEMA Toolbox JSON to review evidence without a running service.

The connector follows the supplied **Toolbox WebAPI 6.0** OpenAPI 3.0.4 definition. This API version is distinct from the Toolbox application version 4.9 shown in the installation screenshot. The original contract is bundled as `jilfema/assets/toolbox-openapi-v6.json` and is used to validate route names and parameter types. Read-only catalogs and selected computations use documented GET routes. Sessions retain server-issued cookies; no undocumented authentication headers are invented. Automatic `registerUnknown=true` requests are blocked; add unknown structures in Toolbox itself before retrying. IUCLID submission, database editing, workflow execution and report generation are not part of this connector.

## Connection scope and limits

Local requests are explicit and independent of the internet Online look-ups switch. Only localhost/127.0.0.1/::1 with an explicit port is accepted. The client maps localhost to a loopback IP, bypasses environment HTTP proxies and blocks redirects. Remote hosts, arbitrary URL paths and undocumented operations are rejected. HTTPS, if used locally, retains normal certificate verification. The public-internet download allowlist is unchanged. Responses have a timeout and a 30 MB limit; use narrower endpoint retrieval for large data sets.

The cloud development workspace cannot access your laptop's loopback interface. Tests use a synthetic loopback HTTP server implementing the supplied response schemas, cookies and endpoints; **a live connection to your actual installation remains unverified until you click Connect there**. If it fails, retain the displayed error and check the port, running WebSuite and actual service version. No public firewall exposure is needed. Live access requires desktop Python on the Toolbox computer. Tablet clients can review imported evidence; they do not connect to a laptop merely by using 127.0.0.1.

Toolbox records are source evidence, not automatically independent experimental replicates. Numeric units, exposure durations, species and qualifiers are not guessed. The connector does not silently average records, substitute a range bound as an exact input, or overwrite the local property/measured-value ledger. Inspect methods, metadata, applicability domains and references before downstream calculations.

## MS improvements

- Target extraction rejects duplicate injection filenames (including case-only duplicates) that could otherwise overwrite cached traces. Use unique filenames or separate batches.
- Cached results are checked against the current raw-source path, size and modification metadata. Vendor-folder checks include contained file metadata. Replacing a loaded run object or selecting another same-named file now hides old numeric results and asks for reprocessing.
- These are metadata checks, not a full content checksum. An external tool that changes data while preserving size and timestamps may evade the check; explicitly reprocess after such changes.
- Peak recalculation now uses only the active injections. Removing/skipping injections no longer leaves their cached peak rows in the result table. If every injection is Skip, the app stops review and explains how to activate an injection.
- Reopened project batches remain reviewable without raw files. Choosing raw sources again requires a verified extraction source/reprocessing. Existing method-change checks, function/polarity settings and editable Da/ppm remain available.

These changes concern source identity and active-sample accounting. They do not establish numerical agreement with vendor peak integration. Original acquisition data and matched method settings are still needed for that comparison.

## Validation

Tests cover loopback restrictions, redirect refusal, opt-in, cookie sessions, route/parameter validation, blocked automatic registration, structure matching, calculator/endpoint/model UI flows, metadata and qualifier preservation, domain explanations, project evidence clearing, raw-source replacement, vendor-folder changes, duplicate filenames and inactive sample filtering. The broader local suite covers existing MS, ecotoxicology, EPI, help and tablet paths. No physical Windows/iPad execution or actual Toolbox-laptop connection is claimed by the development tests.
