"""Read an upstream acquisition-derived mzML fixture without network access."""

import base64
import hashlib
import json
import sys
import tempfile
import zlib
import xml.etree.ElementTree as ET
from pathlib import Path
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import numpy as np
from jilfema.ms import io, lazy

ROOT = Path(__file__).parent / "data" / "public_mzml"


def test_public_fixture_checksum_and_independent_arrays():
    provenance = json.loads((ROOT / "provenance.json").read_text())
    for record in provenance["files"]:
        assert hashlib.sha256((ROOT / record["file"]).read_bytes()).hexdigest() == record["sha256"]
    path = ROOT / "pyteomics-small.mzML"
    ns = {"m": "http://psi.hupo.org/ms/mzml"}
    records = ET.parse(path).findall(".//m:spectrum", ns)
    spectra = io.read_mzml(str(path))
    assert len(spectra) == len(records) == 2
    with tempfile.TemporaryDirectory() as folder, patch.object(lazy, "CACHE_DIR", folder):
        run = lazy.open_indexed(str(path), ".mzml", use_cache=False)
        try:
            for i, (node, spectrum) in enumerate(zip(records, spectra)):
                arrays = {}
                for entry in node.findall("m:binaryDataArrayList/m:binaryDataArray", ns):
                    accessions = {p.attrib["accession"] for p in entry.findall("m:cvParam", ns)}
                    assert accessions & {"MS:1000576", "MS:1000574"}
                    dtype = "<f8" if "MS:1000523" in accessions else "<f4"
                    field = "mz" if "MS:1000514" in accessions else "intensity"
                    raw = base64.b64decode(entry.find("m:binary", ns).text)
                    if "MS:1000574" in accessions:
                        raw = zlib.decompress(raw)
                    arrays[field] = np.frombuffer(raw, dtype=dtype)
                assert spectrum.ms_level == 1 and not spectrum.centroided and spectrum.polarity == "positive"
                assert spectrum.n_peaks == 19914
                np.testing.assert_allclose(spectrum.rt, 0.004935 + 0.001 * i)
                for field, expected in arrays.items():
                    np.testing.assert_array_equal(getattr(spectrum, field), expected)
                    np.testing.assert_array_equal(getattr(run.spectra[i], field), expected)
                peak = int(np.argmax(arrays["intensity"]))
                np.testing.assert_array_equal(
                    spectrum.base_peak, [arrays["mz"][peak], arrays["intensity"][peak]]
                )
        finally:
            run.close()


if __name__ == "__main__":
    test_public_fixture_checksum_and_independent_arrays()
    print("passed: test_public_fixture_checksum_and_independent_arrays")
