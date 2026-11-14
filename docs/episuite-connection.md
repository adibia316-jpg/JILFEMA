# Direct EPI Web Suite / ECOSAR results · JILFEMA 1.0.13

This update is developed and tested locally; it does not require GitHub or GitHub Actions.

## Use the EPI source

1. Open Ecotoxicology → Fate & toxicity prediction. Enter compound names, CAS identifiers or structures, or upload a table with **separate Name and SMILES columns**. Click Predict to resolve the compound structures.
2. Under **Prediction results source**, select **EPI Web Suite / ECOSAR**. Enable Online look-ups in Online services, select the compounds, then click **Fetch EPI Suite / ECOSAR predictions**.
3. The default identity choice uses a valid CAS number when available; otherwise it uses the supplied SMILES. The returned structure is checked against the current compound connectivity. Missing/different stereochemistry is disclosed. A different connectivity is rejected.
4. Leave explicit property overrides off to use EPI’s own property selection. Turning them on sends current log Kow and solubility to the model; log D is not substituted for log Kow. Structure-only requests can produce different values because EPI’s CAS record may contain experimental inputs, melting point and other evidence.
5. Review each ECOSAR class, organism, duration, endpoint, concentration, cutoff, warning and source input. Chronic ChV values and 14-day endpoints remain distinct from acute LC50/EC50; green-algae predictions are not cyanobacteria-specific tests. Do not average chemical classes or reinterpret 96-hour algae as 72-hour results.
6. Open the property-evidence section for EPI-selected, estimated and packaged experimental log Kow/solubility/Koc, BCF/BAF and BIOWIN outputs. These remain separate from the local-model summary. The raw JSON retains model outputs and original property references.
7. BCF and BAF summary cards are shown above the detailed fate evidence table. Regression and Arnot–Gobas variants (including trophic levels and zero-biotransformation assumptions) remain separate. Fish biotransformation half-life is explicitly a fish-model result, not an environmental persistence half-life.
8. Enable **Also retrieve physical properties and additional fate models** for melting/boiling point, vapour pressure, Henry’s law constant, log Koa, atmospheric and model-river/lake volatilisation estimates and available hydrolysis information. A detected hydrolysable group does not imply the service can calculate a rate; unavailable hydrolysis half-lives remain unavailable.
9. Download the full evidence JSON and endpoint/property CSVs. The JSON can be imported without internet, and saved projects retain EPI records. After reopening a project, resolve the same compound list to review the saved results. Changed names/structures hide incompatible saved results.

The request uses the public HTTPS `/api/submit` and `/api` interfaces linked by EPI Web Suite, through the app’s existing opt-in, allowed-host, TLS-verified, bounded and cached network transport. It sends CAS or SMILES and optional property inputs; it does not send sample names or acquisition files. EPI’s public interface is external and may change or become unavailable. Failures are reported; local estimates never masquerade as fetched ECOSAR values. The current public API reports version 1.1.0 and degraded availability; inspect individual module failures. API version is not claimed to be the scientific ECOSAR model version; where the source does not supply a model version, the app explicitly says so.

## Clarithromycin comparison

A live request for CAS **81103-11-9**, with EPI default inputs on 14 November 2026, reproduced the submitted screenshot to displayed precision:

| ECOSAR class | Fish 96-hour LC50, mg/L |
|---|---:|
| Aliphatic Amines | 24.85 |
| Esters | 18.00 |
| Neutral Organics | 55.81 |
| Ketone alcohols | 5.13 |

These values carry source solubility warnings. EPI’s selected log Kow is 3.16; source-estimated and other packaged values are retained separately. The live record is also used as a parser/regression fixture in tests/data/episuite/clarithromycin.json. Original model alerts, including baseline-model limitations, are retained and displayed.

The old local summary’s repeated **1,000 mg/L** was an artificial cap on its narcosis estimates, not an EPI/ECOSAR result. Local baseline values are now uncapped and explicitly labelled. A high baseline estimate or a value above solubility is not evidence that an antibiotic is harmless; specific modes of action require suitable empirical data and model applicability review. No new GHS/PNEC/PBT assessment is automatically manufactured by combining incompatible ECOSAR classes or durations.

## Names and colours

Uploaded names remain compound names when SMILES is supplied. SMILES determines the structure. The Name and SMILES fields no longer replace one another. For structure-only input, charts use an editable short name (Compound 1, etc.); edit it under **Compound names on charts**. Labels must be unique and nonempty.

Expand **Chart colours · palettes, shades and custom colours**. Choose a qualitative palette, a continuous palette for shades, or custom colour pickers. Controls are available for local toxicity endpoints, local compound scatter markers and ECOSAR class bars. Edited colours also flow through the existing chart gallery and export tools.

## Offline import

Import either the app’s full EPI evidence JSON, a canonical aggregate EPI JSON response, or the **ECOSAR CSV exported from EPI Web Suite**. Match by structure, not a guessed name. EPI CSV retains classes, organism, duration, endpoint, concentration, flags and available selected input values; it cannot reconstruct missing citations, original access dates or model versions. CSV timestamps are explicitly import times. JSON is preferred for complete provenance. The general JILFEMA summary CSV is not an ECOSAR CSV.

## Sources and checks

- [EPA EPI Suite documentation and web access](https://www.epa.gov/tsca-screening-tools/epi-suitetm-estimation-program-interface)
- [EPA ECOSAR documentation](https://www.epa.gov/tsca-screening-tools/ecological-structure-activity-relationships-ecosar-predictive-model)
- [EPI Web Suite](https://episuite.dev/), [current public API document](https://episuite.dev/api)

Tests cover class-specific screenshot values, identities, explicit overrides, opt-out refusal, CSV/JSON roundtrips, project evidence encoding, name-plus-SMILES uploads and chart label/custom-colour interactions. The real connector was exercised against the public service. Physical Windows and iPad execution of this update was not tested; the Windows launcher is unchanged. A local Windows source ZIP is provided without a GitHub push, merge, publication or Actions run.

For the separately installed OECD QSAR Toolbox 4.9, see [local WebAPI setup and current integration limits](qsar-toolbox-local-connection.md).
