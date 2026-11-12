# JILFEMA workflow review · 12 November 2026

This review uses official vendor documentation as design references. JILFEMA does not reproduce the vendors' proprietary integration algorithms, acquire data through their control software, or certify numerical agreement with their results.

| Reference | Relevant documented pattern | JILFEMA 1.0.6 change |
|---|---|---|
| Waters MassLynx / TargetLynx | Peak-location settings affect integration; retain integration flags and review exceptions | Add needs-review, missed-peak and manual-integration filters; preserve TargetLynx IS area, primary flags, S/N, quantitation trace and IS assignment in parsed reports |
| Thermo Xcalibur Quan Browser | Results grid linked to chromatograms, calibration and reworked integrations | Filter the existing linked review panels together; retain editable integration and its audit entries |
| Agilent MassHunter Quantitative | Batch-table outlier filters and compound/sample review | Show review counts and restrict the compound/sample browser to the selected exception category |
| Agilent MassHunter Qualitative | Suspect/formula searching, feature discovery and MS/MS library evidence | Preserve measured/predicted evidence distinctions; explicitly select survey function and polarity for feature detection and raw gap filling |
| Thermo TraceFinder | Confirming-ion displays, acceptance windows and linked data-review panes; library-based unknown screening | Keep confirming spectra and peaks linked; distinguish mass-only candidates from identification; state the MSᴱ precursor-association limitation |
| Waters MetaboLynx high-resolution applications | Biotransformation investigation with product ions and neutral losses | Pass predicted parent/TP candidates into the shared feature-annotation workflow, retaining parent, generation, origin and rule prior for follow-up evidence review |

## Implemented scientific corrections

- A spectral-library score plus a database RT does not automatically establish a reference-standard confirmation. Level 1 additionally requires an explicit `Reference standard verified` attestation and matching measured RT and library evidence. This is an analyst statement, not independent certification.
- A single formula in the chosen candidate database does not establish an unequivocal molecular formula. Level 4 requires explicit `Formula verified` evidence and isotope support. Mass-only suspect matches remain level 5. Predicted RT cannot supply level 1.
- TP rule likelihoods remain heuristic priorities, not identification probabilities. TP screening labels peaks as unconfirmed candidates; unknown noise is not replaced by infinite S/N.
- NT feature detection and gap filling use the same selected function/polarity. Exact indexed gap filling restricts scan reads to the feature RT window before loading intensities. TP adducts are screened in their corresponding polarity, and flat baseline traces are not candidate peaks. The raw-file inspector applies the alignment model to open at the corresponding raw RT.
- Rebuilding a feature table clears old annotations. Changed candidate lists or settings require reannotation; changed TP extraction inputs require a new search.
- MSᴱ high-energy MS1-labelled spectra are not silently promoted to precursor-isolated MS/MS in automatic annotation. Review co-elution and fragment evidence in the workspace.

## Further priorities requiring additional work or real acquisitions

1. Compare peak areas using the same raw scans, mass window, function, baseline and integration boundaries as a validated vendor method. A results text report cannot validate extraction or recover its scan data.
2. Add method-specific integration parameters and benchmark low standards, blanks, noisy peaks, shoulders and co-eluting isomers. Avoid adopting an integration change merely because it increases the number of detections.
3. Add reviewed candidate decisions with evidence provenance, and invalidate them when source data change. Current flags and manual integration logs are not electronic signatures or a regulatory-compliance system.
4. Develop and validate MSᴱ deconvolution with precursor/fragment co-elution, collision-energy roles and chimeric-spectrum checks. Current automatic feature annotation uses precursor-linked MS2 scans.
5. For TPs, add time-course and treatment/control comparisons, parent/TP trajectories and blank enrichment evidence. A predicted pathway and matching mass do not establish that the reaction occurred in the sample.
6. Make vendor-comparison compound aliases and injection mapping explicit, reject ambiguous duplicate matches and distinguish area from normalized response before assessing numerical agreement.

## Sources

- [Waters: RT shift and TargetLynx peak selection](https://support.waters.com/KB_Inf/MassLynx/WKB19266_Retention_time_shift_after_a_PM_Targetlynx_not_integrating_the_peaks).
- [Thermo Xcalibur Quan Browser User Guide, 4.6](https://docs.thermofisher.com/api/khub/documents/xfaCD4Zs94V7CAdiZDXOGQ/content).
- [Agilent MassHunter Quantitative Analysis familiarization guide](https://www.agilent.com/Library/usermanuals/Public/G3335-90200.pdf).
- [Agilent MassHunter Qualitative Analysis workflows](https://www.agilent.com/cs/library/eseminars/public/Webinar_4_MassHunter_Qualitative_Analysis_Workflows.pdf).
- [Thermo TraceFinder User Guide, 5.2](https://docs.thermofisher.com/api/khub/documents/qgRICSvfOIi09qTFqKhhZg/content).
- [Waters MassLynx high-resolution applications / MetaboLynx](https://www.waters.com/waters/en_US/MassLynx-High-Resolution-Applications/nav.htm?cid=513803&locale=101).
- [Schymanski et al., 2014: communicating identification confidence](https://doi.org/10.1021/es5002105).

## 1.0.12 follow-up: Xcalibur, MassHunter, TraceFinder and MZmine

The follow-up adds acquisition-polarity separation, a keyed extraction-change report and a complete planned-injection/target overview. These support the method/result distinction in Xcalibur and exception-oriented batch review in MassHunter/TraceFinder. MZmine informs explicit targeted mass/RT windows and scan filters; chemical identities are not merged merely because windows overlap. Existing manual integration audit remains in use. See [implementation and limits](property-source-workflow.md).

- [MZmine targeted feature detection](https://mzmine.github.io/mzmine_documentation/latest/module_docs/lc-ms_featdet/targeted_featdet/targeted-featdet.html).
- [MZmine local minimum resolver](https://mzmine.github.io/mzmine_documentation/latest/module_docs/featdet_resolver_local_minimum/local-minimum-resolver.html).
- [Agilent quantitative analysis](https://www.agilent.com/en/p/software-informatics/mass-spectrometry/quantitative-analysis).
