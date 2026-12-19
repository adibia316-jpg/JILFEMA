# JILFEMA 1.0.33 — processing fidelity

### Processing and review fidelity · 1.0.33
Quan-peak and compound-review plots now use the same baseline and area-model routine as quantification. The plotted region respects clipped nonnegative signal; horizontal and zero baselines are no longer drawn as endpoint-linear baselines in the main review pane. An accepted Gaussian/EMG fit is drawn and labelled. Its reported area includes the full fitted tails, so it can exceed the portion visible inside integration boundaries. A rejected/failed fit is explicitly labelled Numerical fallback. This does not demonstrate agreement with vendor integration.

Add Concentration units in Optional compound columns. Standards, QCs, nominal levels, limits and calculated concentrations must use the same units per compound. The label does not convert values. Blank labels export as Unspecified. The calibration axis, selected-compound context and result export retain the unit label. The Essential table separates processing Status from the human Review decision; a reviewed result can still have flags, and Reviewed is not batch approval. Changed concentrations, dilution context, boundaries and integration settings invalidate the saved review snapshot.

Source verification retains automatic metadata checks. For local raw files, optionally enable Verify raw file contents when processing. It reads all bytes before and after extraction and refuses observed changes. Verify raw contents now compares a fresh read with that processing reference, catching modifications with preserved timestamps/sizes. This can be slow for large batches. A mismatch or read failure hides previous numeric results until reprocessing. Content identity is not analytical validation. Simulated runs have no raw-byte identity, and restored traces need raw files reselected/reprocessed for a new check. The processing-record JSON preserves method, sample units, settings, source identity and actual runtime versions.

New projects carry payload checksums and runtime versions; opening verifies those checksums. They detect accidental changes, not authenticity or authorship. Older projects remain readable and explicitly lack checksum verification. New saved MS batches preserve float64 intensities; older float32 archives cannot regain discarded precision. The 1 GB unpacked project limit remains; keep large raw acquisitions in linked local folders. A 30 GiB upload setting does not promise that a laptop can process that volume in memory.

Python 3.12 source launchers select the tested constraints profile automatically. Other Python versions retain compatible dependency resolution. JILFEMA_DEPENDENCY_PROFILE=compatible opts out; tested explicitly requires Python 3.12. Constraint changes invalidate the launcher installation marker. The recorded profile was tested on the platforms listed in the verification notes; it is not proof of every Mac or tablet configuration. No new runtime package or paid service is added.

## Review scope

This update implements the four proposed priorities: integration rendering, unit/review context, a tested package profile and source/project verification. It preserves extraction rules, calibration equations, ECx fits and prediction models. Existing source/data ledgers remain available. No extra prediction engine is bundled.

## Follow-up critique

- Real Waters and Agilent batch agreement remains outstanding. The vendor comparison procedure is in [vendor-batch-validation.md](vendor-batch-validation.md); synthetic regression tests cannot close it.
- Accepted fitted areas include extrapolated model tails. The fixed R² > 0.8 rule does not establish a correct peak model, resolve co-elution or quantify area uncertainty. Review residuals and boundaries.
- The second review found the same baseline assumption in thumbnail grids, EIC printing and sample PDF reports. Those now use the shared integration profile too, with a specific print/PDF regression. Other plotting routes still warrant a continuing audit; these screenshots do not certify every report layout.
- Unit fields are labels, not a dimensional conversion engine. Mixed-unit comparisons still need deliberate normalisation; do not aggregate a multi-compound matrix solely because its cells are numeric.
- Full-content verification reads raw files twice during extraction and again on request. It is intentionally optional. Metadata-only detection remains limited, and a past successful check cannot guarantee a file has stayed unchanged afterwards.
- Project construction still buffers and compresses data in memory. Lossless intensities can make projects larger. The 1 GB archive limit is retained; large-dataset disk-backed processing is future work.
- Payload checksums protect against accidental inconsistency; they are not signed authentication. Legacy archives have no payload checksum inventory and legacy intensity quantisation cannot be undone.
- Constraints record a tested Python 3.12 package set. Platform-specific transitive packages and native libraries may differ. New macOS and tablet runtime validation remains separate from Linux/Windows checks.
- Antibiotic/cyanobacteria/AR/ER prediction applicability remains limited. Local baseline equations are not validated organism- or receptor-specific models. Do not equate imported evidence, external website links and executed prediction engines.
- The large quantification UI still warrants gradual separation into setup, review and reporting modules. Avoid another whole-interface rewrite before real-data validation.

## Demonstration screenshots

Screenshots use synthetic data, not a real vendor batch.

![Result units and review states](progress/1.0.33-review.png)

![Horizontal baseline and accepted fitted peak](progress/1.0.33-integration.png)

## Verification

Local and Actions results are recorded after completion below. Runtime fixes must not be interpreted as a complete analytical validation.

New projects use archive format 3 and require JILFEMA 1.0.33 or newer to open. This version still reads older projects. New saved method/sample tables also preserve floating-point values; old archives retain their original precision.
