# JILFEMA 1.0.22 validation record

Date: 17 November 2026 (Europe/Brussels). Actions timestamps use UTC.

## Changes verified

- Modern Streamlit width and iframe rendering with older integer-width/legacy-HTML fallbacks.
- Two-level general Calibration no longer crashes on Mandel testing; skipped tests explain why. Independent F-test calculations include response-scale and large-offset checks.
- DOE design balance/orthogonality/rank, known aliases, interaction coefficients/ANOVA, quadratic surfaces and explicit leave-one-out prediction checks.
- Matrix-effect, absolute recovery, IS-normalised relative recovery, concentration-based spike recovery, dilution, storage-stability and carry-over worksheet calculations. Missing/invalid values retain reasons.
- Batch QA/QC review cover sheet, missing-check labels, one-page PDF, fingerprints and changed-input download invalidation.
- Direct Jinja2 dependency, Python guidance, README release-history consolidation, unused-code cleanup and formatting of toolbox/EPI/endpoint/evidence modules.
- External mzML fixture integrity and eager/indexed reader arrays against independent XML/base64/zlib decoding.

## GitHub Actions evidence

| Check | Result and scope | Run |
|---|---|---|
| Full Linux suite | All 66 scripts passed on application revision `5367beb2506173490baf523ca87d63d7da81a4ea`; tablet copy check passed | [Full review](https://github.com/adibia316-jpg/JILFEMA/actions/runs/43978618814) |
| Full Windows suite | 65 scripts passed; the only failed script was the new public-fixture byte checksum before the checkout fix. That script subsequently passed on Windows (below) | [Full review](https://github.com/adibia316-jpg/JILFEMA/actions/runs/43978618814) |
| Final focused Linux suite | All 27 scripts passed on `1a0e6251c819753a35600a4680377a673885046e` | [Final focused review](https://github.com/adibia316-jpg/JILFEMA/actions/runs/43979491711) |
| Final focused Windows suite | 26 scripts passed; the same fixture checksum was the only failure before the checkout fix; its follow-up passed | [Final focused review](https://github.com/adibia316-jpg/JILFEMA/actions/runs/43979491711) |
| Streamlit 1.45 compatibility | Rendering bridges and validation UI passed after changing nested validation help to a popover | [Final focused review](https://github.com/adibia316-jpg/JILFEMA/actions/runs/43979491711) |
| Windows launcher | Short-path setup, retry handling and real Streamlit installation passed | [Final focused review](https://github.com/adibia316-jpg/JILFEMA/actions/runs/43979491711) |
| Public fixture follow-up | Checksums and complete eager/indexed arrays passed on both Linux and Windows, with `tests/data/public_mzml/* -text` preserving original bytes | [Fixture integrity](https://github.com/adibia316-jpg/JILFEMA/actions/runs/43980545128) |

The historical failed jobs remain visible. They are not represented as green full-suite runs: the failed checks were corrected and rerun specifically. After the final focused review, application Python code is unchanged; subsequent changes preserve fixture checkout bytes, add its narrow CI workflow and add this record.

## Local and browser verification

The new DOE, compatibility, method-validation and public-mzML scripts passed with pandas 2.2.3 and 3.1.1. Actual Streamlit command rendering was checked on 1.45.0 and 1.67.0, including the older integer-only dataframe width signature. Selected source/test lint checks (unused imports/variables, redundant f-strings and undefined names) passed.

Browser checks covered the two-level calibration curve remaining visible, a real CSV upload/editor/calculation, batch PDF build and displayed image, stale download removal after changing the batch label, and executable bundled Plotly JavaScript inside the modern iframe. A fresh full application start displayed version 1.0.22. Screenshots in [the walkthrough](validation-and-compatibility-1.0.22.md) are clearly labelled synthetic demonstrations.

The generated tablet source matched the desktop source in local and Actions checks. This does not establish physical iPad operation.

## Limits and use

Worksheet edits are session-only: download the reviewed CSV before closing. Batch cover sheets do not infer regulatory compliance or replace the detailed checks, batch completeness report and project. SANTE and ICH M10 require the appropriate experimental design and version-specific criteria.

The external acquisition-derived mzML is a licensed upstream test fixture, not an independently validated analytical batch. Agreement with MassLynx/TargetLynx or other vendor integrations, and native Waters TOF MS/MS on the user's real files, remain unverified. Compare representative standards, blanks, QCs and samples using Peak diagnostics · small ZIP.

Cache identity is metadata-based, not a full multi-GB content hash. Replace-in-place data with unchanged metadata requires cache rebuilding. Ionisation-efficiency semi-quantification and compliant mzTab-M/Skyline exports remain larger follow-up projects, not implemented claims.

The execution workspace disconnected after source/screenshots had been pushed. Delivery uses GitHub's source ZIP of the final committed revision; no local ZIP CRC/byte-for-byte verification is claimed.

Copyright © 2026 Adibia .U. Nathan. Third-party fixture rights and licence are retained separately.
