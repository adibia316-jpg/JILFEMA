# Property sources and target review · 1.0.12

JILFEMA works offline with its bundled and saved compound libraries. Optional online lookups require explicit network enablement. Choose a preferred automated provider in Compound properties or Effect concentration prediction. The preferred provider is tried first for the required property set; a second provider fills missing inputs. Enable alternative-provider collection to compare additional values even when the preferred source is complete. Manual reviewed selections remain pinned.

## Evidence review

Expand **Property evidence**. Each compound/parameter has separate numeric observations with units, evidence type, source record, original reference, conditions, model/version and UTC retrieval/entry date. Select one value per property; multiple citations for exactly the same value can be selected together. Conflicting selected values are rejected, not averaged. Unassigned pKa values stay reference-only instead of being guessed into acidic/basic sites. Bounds and identity mismatches cannot silently become exact model inputs. Predicted toxicity does not become a measured endpoint.

PubChem and the authenticated CompTox connector provide automated observations. CompTox uses the current EPA experimental and predicted property endpoints, requires an EPA API key and runs through the desktop transport. Its parser is covered by official-schema fixtures; authenticated live retrieval was not verified without a key. PubChem can itself aggregate several original studies; those references are retained separately.

Import CSV, TSV or XLSX observations from ECHA CHEM, EPA EPI Web Suite / ECOSAR, OECD QSAR Toolbox or other studies. These portals are references and import workflows, not native implementations of their models. EPI Web Suite is currently offered as beta by EPA. Retain the actual compound/study page, method/version and conditions, rather than only a site homepage. The context-specific reference directory is available in MS, ecotoxicology and genomics.

Required evidence columns are Compound, Property, Value, Units, Provider and a Record URL or Reference. Compound names must match the displayed compounds exactly. Recognised input units are normalised, including mass-to-molar solubility using molecular mass; logarithmic solubility must specify log10(mol/L). Other numeric parameters are retained as reference-only evidence. A qualifier such as < or > is preserved and cannot become an exact input. Manual input edits receive user provenance rather than being attributed to the previous provider.

Save referenced compounds to the local library for offline reuse, or export all selected and alternative evidence as CSV. A single parameter can be opened as the current statistics table, but citations are not independent experimental replicates. Evidence does not establish model applicability or chemical identity by itself.

## Target workflow review

The review includes Xcalibur Quan Browser, TraceFinder, MassHunter and MZmine, alongside existing MassLynx references. The new Polarity column supports From adduct, Positive, Negative and explicit Any. Automatic selection keeps positive, negative and unknown channels separate. From adduct falls back to unknown metadata only when the expected known channel is absent. Without an adduct, it selects a dominant documented polarity; inspect the acquisition metadata when the desired channel is uncertain. Explicit Positive/Negative require matching metadata. Any intentionally allows mixing. Automatic survey-function choice is made within the chosen channel; explicit function and precursor filters remain available.

Changed extraction settings now produce a table explaining which compound/settings require re-extraction. Reordering compounds does not require rereading; narrowing a full-run cached trace can reuse it. Legacy cached methods without polarity metadata require reprocessing. Cached results shown while settings are stale are explicitly labelled as results from the prior processed method.

The batch overview includes every planned non-Skip injection and compound, including failed files, unprocessed injections, missing traces and missed peaks. Missing and stale measurements remain missing instead of being zero-filled. Export this completeness table alongside results. The existing linked chromatograms, calibration views, manual-boundary reason/note audit and reactive calibration remain available.

These changes do not reproduce proprietary vendor integration algorithms. Numerical equivalence with MassLynx, Xcalibur, MassHunter or TraceFinder requires the same raw scans, channel, mass/RT windows, baseline and boundaries. Your large mzML acquisitions were unavailable for that comparison. Synthetic channel/completeness tests and screenshots demonstrate behaviour, not validation of your sample areas. Physical iPad execution remains unverified.

See [vendor documentation references](vendor-workflow-review.md). Screenshots: [property evidence](progress/1.0.12-property-evidence.png), [target overview](progress/1.0.12-target-overview.png). These use clearly labelled synthetic demonstrations. [Full target workspace](progress/1.0.12-target-workspace.png).
