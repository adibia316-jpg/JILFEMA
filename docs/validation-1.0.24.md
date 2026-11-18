# JILFEMA 1.0.24 validation and delivery record

18 November 2026 · Europe/Brussels

## Completed GitHub checks

| Revision | Coverage | Result |
|---|---|---|
| 1.0.23 `d73c8ad0030924552d3e5396bbb41eb7b2da1445` | Full 68-script suite on Linux and Windows; older Streamlit compatibility; Windows launcher | All four jobs passed |
| 1.0.24 `5a149a9bf18019351270c291048d41425ca1a8b3` | Focused 29-script regression suite on Linux and Windows, including new statistical/workspace tests; older Streamlit compatibility; Windows launcher | All four jobs passed |

- [Full 1.0.23 run](https://github.com/adibia316-jpg/JILFEMA/actions/runs/44075969897)
- [1.0.24 follow-up run](https://github.com/adibia316-jpg/JILFEMA/actions/runs/44362809573)

The initial 1.0.23 run 44075669307 was cancelled to include the large-batch review-queue performance fix; it is not counted as a passed run. This final record changes documentation only after the tested 1.0.24 code revision.

## Included work

1.0.23 includes the earlier locally reviewed statistical improvements plus saved validation worksheets, compound notes/evidence snapshots, content-linked review decisions, linked peak/calibration/spectrum review, sample-PDF preview/freshness guards, repeated component curves and reserved-label PLS evaluation. The whole application started successfully and displayed version 1.0.23 during browser review.

1.0.24 additionally restores actual property-input tables, clears prior-project property inputs, detects property-only autosave edits and adds SciPy-backed Dunnett and Brunner–Munzel comparisons. No new runtime dependency is required. Regression tests exercise restoration/isolation, exact property values, uncertainty/calibration math, reference post-hoc results, all hypothesis views, review invalidation, trace-content fingerprints, channel/precursor scope and training-only model preprocessing.

- [Workspace walkthrough and synthetic screenshots](workspace-update-1.0.23.md)
- [Item-by-item statistical review](statistical-review-1.0.23.md)
- [Free-package selection](free-tools-review.md)
- [Interface migration proposal](interface-roadmap.md)

## Delivery

The Windows source ZIP contains the app, launchers, requirements, Help, documentation, tests and regenerated tablet source. A ZIP CRC check and Git-blob checksums verify every archived tracked file against the final committed revision. The final download uses that revision's GitHub archive; sign in to the private repository first. Save your project, extract to a short folder such as `C:\JILFEMA`, and run `start_windows.bat`.

This is a private source update, not an app deployment or public GitHub release. Streamlit is still the interface; reusable calculation/persistence/review modules make a future alternative frontend possible, but no such migration is claimed completed.

## Remaining experimental limits

Real instrument-method agreement still requires representative standards, blanks, QCs, samples and vendor results. The screenshots are synthetic and public mzML fixtures are reader checks, not quantitative validation. Native Waters TOF MS/MS has not been established against the user's real files. Physical iPad operation has not been newly tested. Satterthwaite/Kenward–Roger inference, calibrated PCA outlier limits, new censored-data tests, complete expanded uncertainty per MS result and a replacement interface remain separate follow-up work.

Copyright © 2026 Adibia .U. Nathan. Existing third-party rights/licences remain intact.
