# JILFEMA 1.0.34 review

The largest remaining risk is mistaking a candidate peak for enough evidence to report a concentration. The changes separate the estimated result, its processing flags, the analyst's review and the checks on the batch. The screenshots and numbers below use generated exercises.

## How to review a batch

1. Open Target analysis. Check the sample list, internal standards, units and calibration levels. For known compounds include an expected retention time, an appropriate window and qualifying evidence where available.
2. Review the selected peak and curve. The caption shows the measured apex. Inspect the integration boundaries, mass error, neighbouring peaks, qualifier evidence, internal-standard response and blank. On a small screen choose one panel or hide navigation.
3. Investigate every unexpected-RT standard before using it. Excluding a suspect standard changes the fit. Check the retained levels and back-calculated concentrations again. An accepted RT exception is tied to the extraction and the observed peak. Reprocessing requires new evidence.
4. Open Batch overview and Change view → QA/QC. Check the planned injections, failures and unavailable checks. In Review queue, record the evidence and decision. The overview keeps failed injections visible.
5. Preview Export the batch. Screened samples contains only sample analytes and leaves the concentration blank when a check blocks it. Next check shows the first issue. Inspect All results for the original estimates and internal standards. Review the other sheets before interpreting a value or its absence.
6. Retain the processing record, project, original instrument data, method and lab criteria together. Inspect names, comments and other free text before sharing. After changes, prepare fresh downloads and replace outdated items in the report.

![Home with direct access to projects and six workflows](progress/1.0.34-home.png)

![Batch review and linked decisions](progress/1.0.34-review.png)

![Peak limits and calibration at desktop width](progress/1.0.34-peak.png)

![The same view at a 1024-pixel viewport](progress/1.0.34-laptop.png)

![Screening preview before review](progress/1.0.34-export.png)

## What the simulation showed

Run Python on tools/quant_window_check.py from the JILFEMA folder to repeat the seeded check. It uses the built-in high-resolution simulation with 20 samples and 50 analytes, and the MRM example with 15 samples and 20 analytes. Internal standards are excluded from the counts. Each tolerance is the half-width around the target. An absent analyte has a simulated concentration of zero. A false candidate is any peak marked Found in one of these absent cases. The median absolute relative error is calculated across positive cases, before screening.

| Mode | Positive cases found | False candidates | False candidates without flags | Median absolute relative error |
| --- | ---: | ---: | ---: | ---: |
| HRMS ±5 ppm | 700/700 | 0/300 | 0 | 4.685% |
| HRMS ±0.05 Da | 700/700 | 61/300 | 0 | 4.536% |
| HRMS ±0.09 Da | 700/700 | 113/300 | 0 | 4.536% |
| HRMS ±0.10 Da | 700/700 | 120/300 | 0 | 4.534% |
| MRM stored transitions | 219/219 | 68/81 | 0 | 3.928% |

[Machine-readable comparison](quant-window-check-1.0.34.csv)

At m/z 296.0240, ±0.05, ±0.09 and ±0.10 Da correspond to approximately ±169, ±304 and ±338 ppm. A ±5 ppm window is about ±0.00148 Da at that mass. Check whether a vendor method specifies the full width or half-width. A wider window can collect interference. Choose the narrowest window supported by measured mass error over the whole run, peak shape and recovery of low-level spikes. A result from one simulated method cannot set the window for another instrument.

Fifteen absent MRM cases passed the ion-ratio marker. All still had other flags. Neither Found nor an ion-ratio match alone establishes identity. The export can still show a screened value when a required experiment was never included in the sample list. Apply the laboratory's own design and acceptance rules.

## What else changed

- Saved widget settings exclude the online key fields, connection controls and runtime status. File signatures stored by new batches use a directory fingerprint. Older shared projects may contain credentials. Replace any exposed key, and treat projects, logs, notes and raw file information as private. Recovery uses the newest verified copy. Keep independent backups.
- An absent QC measurement, an unusable blank or an ambiguous reference for spike recovery produces an unavailable check. Summing a group preserves injection identity and applies diluted LOQs. For supported mixed mass-per-volume units, 1 mg/L plus 1,000 µg/L now gives 2 mg/L.
- Weighted lack of fit now uses the same fixed weights for residual and pure error. A regression example with 12 observations and four levels gives F about 10.056 and p about 0.00656. Response-dependent weights do not produce this test. Unbalanced precision uses the effective group size.
- Growth analysis reports rejected replicates and draws curves from those retained. Mismatched exposure intervals prevent yield and AUC inhibition comparisons. A maximum EQS of 1 with all observations reported as below 5 is indeterminate. Incomplete mixtures show coverage.
- Suspect and non-target screening share an explicit view selector. Stale feature rankings and PLS results are suppressed when inputs change. PLS validation checks class sizes and component counts and imputes missing values within the training folds. Check sample independence before interpreting scores. Other exploratory feature-selection paths can still depend on preprocessing before splitting.
- The targeted and exact viewer extraction windows include both endpoints. Automatic transformation-product screening avoids sparse reference functions when choosing a survey channel. Confirm the function on the actual acquisition.
- Help includes an on-demand installation check. A failed chart-engine startup on desktop runs in isolation. Some simplified charts lose annotations, stacked layouts or styling. Check them against the interactive version before publication.

## Remaining priorities

1. **Verify real data first.** Export Peak diagnostics for one low, medium and high standard, a blank, QC, matrix spike and representative sample for each Waters and Agilent acquisition method. Match precursor, channel, polarity, retention interval, baseline, smoothing, response type, dilution and area units against the vendor software. Review every detection disagreement. Set acceptance criteria before using the comparison. No proprietary raw batch was available here.
2. **Check installation and exports on the destination devices.** Linux browser screenshots and source parity cannot establish Windows, macOS or iPad compatibility. This environment blocked local-file navigation by the full image renderer. Supported fallback PNGs were checked for their dimensions and resolution. Verify the final printed dimensions in each document.
3. **Keep large acquisitions on disk.** The 30 GiB per-file upload configuration and 1 GB saved-project safety limit serve different purposes. Processing can still allocate multiple copies. A future release should stream data and store large trace arrays outside the project archive.
4. **Validate prediction domains.** Retain measured and predicted values with organism, duration, assay and source. Independently validate cyanobacteria, antibiotics and receptor assays before drawing conclusions. A fish, green-alga or Daphnia estimate cannot establish those endpoints.
5. **Keep simplifying the code.** Continue moving quantification, review and export calculations into smaller tested functions. Replace reliance on internal Streamlit widget metadata over time. Do not remove the ability to inspect original results.

## Local verification

During development on Linux with Python 3.12, all 58 functions in tests/test_science.py passed in separate groups. Another 47 test scripts completed successfully, including project recovery, quantitative processing, public mzML reading, the help system and 14 new regression checks in tests/test_decision_integrity.py. The optional primary browser image test was skipped because of the local browser policy. The 600 DPI fallback, pixel dimensions and resolution metadata were verified separately. The new checks and release compatibility tests also passed with Streamlit 1.45.0. Tablet files matched the desktop source.

A browser exercise processed the simulated MRM batch and downloaded both the eight-sheet workbook and the JSON processing record. The two files agreed on 27 injections, 22 compounds including two internal standards, 594 result rows and 835 QA checks. The screening preview contained 300 sample analytes and withheld all 300 before human review. These checks cover selected workflows and fixtures. They do not establish native-device compatibility, laboratory acceptance or regulatory compliance.
