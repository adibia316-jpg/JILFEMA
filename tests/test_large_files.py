"""Checks of large-file (indexed) reading: spectra read on demand equal the loaded ones, reads from several threads
at once (Streamlit reruns) never mix up, chromatogram traces use the index without reading the file, and a damaged
file gives a clear message. Run with: python tests/test_large_files.py"""

import os
import sys
import tempfile
import threading
import warnings

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from jilfema.ms import acquisition as acq  # noqa: E402
from jilfema.ms import io as msio  # noqa: E402
from jilfema.ms import lazy  # noqa: E402
from jilfema.ms import quant as Q  # noqa: E402

warnings.filterwarnings("ignore")


def _file():
    runs, *_ = Q.simulate_batch(1, n_compounds=15)
    run = runs["Std_L7_50ugL"]
    folder = tempfile.mkdtemp()
    lazy.CACHE_DIR = os.path.join(folder, "cache")
    p = os.path.join(folder, "big.mzML")
    msio.write_mzml(run, p)
    return run, p


def test_on_demand_spectra_equal_loaded_ones():
    run, p = _file()
    big = msio.read_run(p, lazy=True)
    full = msio.read_run(p, lazy=False)
    for i in (0, len(full.spectra) // 2, len(full.spectra) - 1):
        assert np.allclose(big.spectra[i].mz, full.spectra[i].mz)
        assert np.allclose(big.spectra[i].intensity, full.spectra[i].intensity)


def test_reads_from_several_threads_do_not_mix():
    run, p = _file()
    big = msio.read_run(p, lazy=True)
    full = {s.scan_id: s for s in msio.read_run(p, lazy=False).spectra}
    ids = list(full)
    errors = []

    def work(seed):
        rng = np.random.default_rng(seed)
        for _ in range(150):
            sid = ids[rng.integers(len(ids))]
            with big._lock:
                big._lru.pop(sid, None)
            try:
                sp = big.load(sid)
                if not np.allclose(sp.intensity, full[sid].intensity):
                    errors.append(f"{sid}: wrong peaks")
            except Exception as e:  # noqa: BLE001
                errors.append(f"{sid}: {e}")
    threads = [threading.Thread(target=work, args=(k,)) for k in range(4)]
    for t in threads:
        t.start()
    for t in threads:
        t.join()
    assert not errors, errors[:3]


def test_traces_use_the_index_without_reading_the_file():
    run, p = _file()
    big = msio.read_run(p, lazy=True)
    calls = []
    orig = big.load
    big.load = lambda sid: calls.append(sid) or orig(sid)
    scans = [s for s in big.spectra if s.ms_level == 1]
    mz = 216.10105  # atrazine [M+H]+
    t, y = acq._trace(scans, mz, 0.002)
    assert not calls  # no spectrum read from disk
    t2, y2 = acq._trace([s for s in run.spectra if s.ms_level == 1], mz, 0.002)
    assert np.allclose(y, y2, rtol=1e-3, atol=1.0)  # the ion stands out: the index has it exactly


def test_damaged_file_gives_a_clear_message():
    run, p = _file()
    big = msio.read_run(p, lazy=True)
    sid = big.spectra[len(big.spectra) // 2].scan_id
    data = bytearray(open(p, "rb").read())
    start = data.find(f'id="{sid}"'.encode())
    b64 = data.find(b"<binary>", start) + len(b"<binary>")
    data[b64:b64 + 40] = b"!" * 40  # corrupt the peaks of that scan (same length: other offsets stay right)
    open(p, "wb").write(bytes(data))
    big._reopen()
    big._lru.clear()
    try:
        big.load(sid)
        raise AssertionError("damaged scan read without error")
    except lazy.DamagedScan as e:
        assert "damaged" in str(e) and sid in str(e)
    other = big.spectra[0].scan_id
    assert len(big.load(other).mz)  # the rest of the file still reads


if __name__ == "__main__":
    for name, fn in list(globals().items()):
        if name.startswith("test_"):
            fn()
            print("passed:", name)
