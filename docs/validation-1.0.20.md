# JILFEMA 1.0.20 validation record

Code revision: `a5e2808` (the final packaging revision adds documentation only).

- Full local run: all 60 standalone `tests/test_*.py` scripts passed with pandas 2.2.3, including independent scientific benchmarks. After the final pandas compatibility fix, MS audit and quantitative regression checks were repeated successfully.
- Full GitHub Actions run [43663576089](https://github.com/adibia316-jpg/JILFEMA/actions/runs/43663576089): 59 of 60 scripts passed on both Linux and Windows. The new MS audit found an empty Arrow-backed internal-standard lookup becoming string-typed under pandas 3. The failure was corrected by explicitly converting the lookup to numeric; it was not suppressed or marked as an expected failure.
- The corrected focused suite includes 21 scripts, including the new application/MS audits and in-house library checks. It covers the changed internal-standard path, quantification/calibration/integration, source cache, sample-list mapping, confirmations, endpoints, EPI/Toolbox, project/help and tablet synchronization. Local pandas 3.1.1 run: all 21 scripts passed.
- Final GitHub regression run [43665043177](https://github.com/adibia316-jpg/JILFEMA/actions/runs/43665043177): All jobs passed: Linux analysis checks, Windows analysis checks, and the real Windows launcher check. The entire long scientific suite was not repeated after the narrow dtype correction; its unchanged tests passed in the preceding full runs.
- All 21 main navigation pages opened without application exceptions. Browser checks exercised report draft review and stale-download invalidation, Excel evidence worksheet/header preview, the consecutive parent/product fit and selected-peak diagnostic preparation. Screenshot data are synthetic.
- The generated tablet source matches the desktop source. This is a source/bundle check, not a physical iPad test.
- The source ZIP passes ZIP integrity checking and every tracked file is compared byte-for-byte with its packaged Git commit.

These checks do not establish agreement with vendor-integrated areas, regulatory acceptance or all live third-party services. Compare representative real chromatograms against vendor software with matching extraction, scan selection, baseline, RT boundaries and time units. The peak-diagnostics export is intended to make that comparison practical without uploading a complete large raw file.
