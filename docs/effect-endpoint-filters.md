# Cyanobacteria, AR/ER and EC10/EC50 filters · 1.0.15

Open **Ecotoxicology → Fate & toxicity prediction**, resolve your compound list with Predict, then use **EC10 / EC50 endpoint table and plots**.

## Filter the table and chart

- **Effect level to show:** 50%, 10% or all available levels. The 50% view retains source-labelled EC50, LC50, IC50, AC50, ErC50 or EyC50; these names are not interchangeable.
- **Compounds to show:** all compounds with data, or select individual compounds.
- **Organisms / targets in the table:** Fish, Daphnia, Green algae, Cyanobacteria, AR and ER.
- **Measure:** choose EC and 50% for exactly EC50; choose EC and 10% for EC10. Leave LC selected to include fish LC50 without renaming it EC50. ErC/EyC denote growth rate/yield; they do not mean estrogen receptor.
- **Endpoint sources:** compare local summary values, retrieved EPI/ECOSAR values and additional referenced records. Source/model classes and exposure contexts remain separate; no average is calculated.
- **Plot only these organisms / targets:** choose only Cyanobacteria, Fish or Daphnia, or a combination. These plot choices further filter the selected table view. AR/ER can be selected too; receptor concentration units use a separate chart from aquatic mg/L values.
- Download the filtered endpoint table. To hide the older wide fate/persistence table and its PBT plot, untick **Show the fate/PBT summary and its exports** in the local source view.

The chart keeps repeated observations separate and never silently averages them. Bounds such as < and > remain in the table but are excluded from exact-value bars. Original assay values and units remain in exports alongside explicitly normalised concentrations.

## Add cyanobacteria and receptor data

Expand **Add or import cyanobacteria, AR/ER and other endpoint evidence**. Add one row per compound, organism/target, endpoint and assay. Choose the compound from the current list, a biological Group, endpoint, original Value/Units/Qualifier and evidence type. Give a source record URL or study/sample reference.

For **cyanobacteria**, retain species/strain and exposure duration in hours, plus the endpoint definition. Cyanobacteria are not renamed green algae. EC50, growth-rate ErC50 and yield EyC50 remain distinct. Existing growth-rate/yield dose–response tools are unchanged.

For **AR**, record androgen-receptor activity and the assay mode (agonist, antagonist or binding). For **ER**, record estrogen-receptor activity, the mode and subtype (ERα/ESR1, ERβ/ESR2 or explicitly unspecified). AR/ER potency values are not aquatic lethality or cyanobacteria growth endpoints. IC50/AC50 values are preserved under their actual names, not relabelled EC50. A pEC50 value can only represent EC50; the conversion is 10^(-pEC50) mol/L. Inequality directions reverse when converting from pEC50 to concentration.

Use the CSV template to import several compounds and endpoints together. Supported concentration units are mg/L, µg/L, ng/L, M, mM, µM, nM and pM, with common mol/L aliases. Mass/molar conversion uses that compound's molecular weight. Cyanobacteria/aquatic concentrations normalise to mg/L; receptor concentrations to nM. No units or exposure duration are guessed. Duplicate source records are deduplicated rather than treated as additional replicates.

JSON evidence export/import and projects preserve additional records. Evidence is linked to both the compound name and current structure; records for another structure are hidden. Opening a different project clears previous endpoint evidence. A source reference and user-assigned evidence type are not an independent verification of assay quality; inspect the original protocol and model applicability.

## Use retrieved sources

Existing EPI/ECOSAR fish, Daphnid and explicitly labelled green-algae records can appear in this table, retaining class, duration and warnings. Marine fish, mysid or earthworm records are not recast as freshwater fish/Daphnia. EPI green-algae estimates are never substituted for cyanobacteria.

Retrieve local Toolbox endpoint records using the source controls below the table, then click **Refresh endpoint view after source retrieval**. In the add/import panel, select a Toolbox endpoint record, confirm its biological group, endpoint, species/duration and assay mode/subtype, then click **Add confirmed Toolbox endpoint**. Source metadata, units, qualifiers and domain warnings are retained. General property-calculator outputs and range results cannot be converted into exact endpoint points through this step.

For other online evidence, use the existing PubChem BioAssay/phenotype workflow or referenced study resources, inspect the protocol and original numeric readout, then add/import only the identified endpoint. No new live cyanobacteria/AR/ER prediction service is claimed here.

## Availability and screening limits

The local baseline model supplies fish LC50, Daphnia EC50 and green-algae EC50 estimates. It has no validated cyanobacteria/AR/ER model or EC10 equations. Missing values therefore stay missing. EC10 must come from an appropriate source or a fitted concentration–response curve; a single EC50 is insufficient to infer EC10 without slope/model information.

Additional cyanobacteria and AR/ER entries are shown as separate evidence. They do not automatically change the local fish/Daphnia/algae GHS, PNEC or PBT summary, and receptor assays are never included in that aquatic summary. Use the dedicated downstream risk/PNEC tools only after selecting scientifically appropriate endpoints and conditions.

Tests check unit conversion, pEC50 bounds, source identity, qualifiers, deduplication, project clearing, exact effect-level/compound/group filters, cyano-only plotting and separate AR/ER unit charts. Screenshots use synthetic demonstration records, not measured sample results.
