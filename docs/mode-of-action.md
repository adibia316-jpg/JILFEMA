# Mode of action and biological targets · 1.0.16

The **Mode of action · mechanisms, targets and biological context** panel is available in:

- Ecotoxicology → Fate & toxicity prediction, after the endpoint table/plots.
- MS → Compound property table, after making the compound table.

Select compounds to review. The table shows target, mechanism, biological context, action type, evidence status, provider and source references. Download the filtered CSV. It is not restricted to the original compound list: any resolved structure can be checked online or given a referenced annotation.

## Interpreting the entries

Mode of action describes how an effect arises. EC50 describes a concentration associated with a specified effect in a particular assay. An EC50 alone cannot identify a mode of action or prove receptor selectivity.

- **Agonist:** activates a receptor.
- **Antagonist:** blocks receptor activation.
- **Inhibitor:** reduces the activity of a biological target.

The initial offline collection has 15 structure-matched pharmacological summaries. Examples include bacterial translation targets for macrolide antibiotics, penicillin-binding proteins for amoxicillin, bacterial topoisomerases for ciprofloxacin, folate-metabolism targets for sulfamethoxazole/trimethoprim, cyclooxygenase activity for selected NSAIDs, adrenergic receptors, serotonin transport and estrogen receptors. The bundled summaries link to verified PubChem compound identities and their original cited sources. They are concise explanatory summaries, not measured potency records or universal ecotoxicological mechanisms.

For example, clarithromycin's bacterial 50S-ribosome interaction provides a mechanistic hypothesis worth examining in cyanobacteria. It does not supply cyanobacteria EC10/EC50, establish susceptibility of a strain or show the mechanism of an observed wastewater effect. Mammalian pharmacological mechanisms likewise cannot be assumed to explain an aquatic effect.

Matching uses the exact current structure's InChIKey, including stereochemistry, rather than a fuzzy name or therapeutic-category label. A same-named compound with a different structure does not inherit the mechanism. Unknowns show **No referenced mechanism retained**; no baseline narcosis or receptor mechanism is invented.

## Optional source lookup

Enable Online look-ups and click **Retrieve PubChem mechanism references for selected compounds**. The request first verifies an exact PubChem structure identity, then retrieves its Mechanism of Action section. Entries retain the provider/original reference, a bounded source excerpt, source URL and UTC access date. Online records are labelled database-reported mechanisms requiring review, not experimental ecotoxicity confirmation. Target details are not guessed from text or from an EC50; use the source description and references to review them.

Only the selected structure identifier is sent through the existing allowed-host, TLS-verified, bounded and cached transport. Failed or missing records are reported rather than assigned an invented mechanism. Offline annotations remain available without a network request.

## Add a mechanism or hypothesis

Enter or import one row per compound/mechanism/source. Required fields are Compound, Mechanism, Biological context and a Source URL or Reference. A context can explicitly state that organism relevance is unknown. Record Target, Action type, Evidence type and Confidence/notes as appropriate. Hypotheses, predictions and partial evidence should retain those labels.

Use the CSV template, or save/import JILFEMA mechanism JSON. JSON and projects preserve user/online evidence. The compound name and structure are checked before reusing saved evidence. Imported structure identifiers that conflict with the current compound are rejected. Opening another project clears the previous mechanism records.

## Keep distinct evidence separate

**Show structural screening classes separately** displays the app's existing heuristic structural class. Class 1 is a baseline-narcosis fallback, class 2 a polar-narcosis alert, and class 3 a reactive/specific structural alert. This is not confirmation of the actual mechanism and does not replace source-linked targets.

The panel can show endpoint records for the same current chemical structure, including AR/ER assay context. Linking by chemical identity is not causal proof. Mechanism annotations do not alter measured endpoints, predict concentrations or automatically change GHS/PNEC/PBT calculations.

## Validation and limits

Checks cover exact structure matching, aliases, unknown compounds, verified online identities, source citations, context validation, deduplication, CSV identity rejection, project persistence/clearing and offline UI behaviour. The live PubChem adapter was exercised for clarithromycin. Broader regression checks cover ecotoxicology, property tables, endpoint filtering, MS workflows, help and tablet consistency. Physical Windows/iPad execution and the user's local Toolbox instance are not revalidated by this feature.
