# Public mzML reader fixture

`pyteomics-small.mzML` is an unmodified copy of `tests/test.mzML` distributed by
Pyteomics (Levitsky and contributors) under the upstream repository's Apache 2.0
licence, retained in `LICENSE-pyteomics.txt`. The pinned upstream revision, source
URLs, retrieval date and SHA-256 digests are in `provenance.json`.

Its embedded metadata describes a ProteoWizard conversion of Thermo `small.RAW`
(LTQ FT, Xcalibur; two positive profile MS1 spectra). This is an externally
maintained acquisition-derived **test fixture**, not a newly acquired independent
validation batch. The original vendor raw file is not included. Do not infer
Waters TOF/MS/MS reader validation, quantitative accuracy or method performance
from this two-scan file.

Tests verify the checksum, scan metadata and complete decoded arrays against an
independent XML/base64/IEEE-float reference for both eager and indexed readers.
Tests run offline. The file and licence are unchanged; JILFEMA's own copyright
notice does not replace upstream rights.
