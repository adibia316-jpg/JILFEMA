"""Exercise real daemon workers, matching the desktop launcher's server process."""

from pathlib import Path
import multiprocessing as mp
import sys
import tempfile
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from jilfema.ms import features as F, io as msio, quant as Q


def _daemon_read(paths, pipe):
    try:
        method = Q.prepare_method(pd.DataFrame({"Compound": ["A"], "m/z": [200.0], "RT (min)": [1.0]}))
        folder = F.FolderRuns(paths)
        progress = []
        features, errors = F.detect_many(
            folder,
            list(folder),
            workers=2,
            progress=lambda fraction, name: progress.append((fraction, name)),
            min_height=10.0,
            min_scans=3,
            sn_min=0.0,
        )
        serial, serial_errors = F.detect_many(
            F.FolderRuns(paths), list(folder), workers=1, min_height=10.0, min_scans=3, sn_min=0.0
        )
        assert not errors and not serial_errors
        assert progress[-1][0] == 1 and len(progress) == 2
        for name in features:
            pd.testing.assert_frame_equal(features[name], serial[name])
            assert len(features[name]) == 1
        traces, errors = Q.extract_many(paths, method, workers=2)
        sequential, serial_errors = Q.extract_many(paths, method, workers=1)
        assert not errors and not serial_errors and len(traces) == 2
        for name in traces:
            for key, (times, intensity) in traces[name].items():
                np.testing.assert_array_equal(times, sequential[name][key][0])
                np.testing.assert_array_equal(intensity, sequential[name][key][1])
        pipe.send({"ok": True, "processes": Q.can_use_processes(), "default": Q.default_workers()})
    except Exception as exc:
        pipe.send({"ok": False, "error": f"{type(exc).__name__}: {exc}"})
    finally:
        pipe.close()


def test_daemon_and_regular_workers_read_the_same_features_and_traces():
    with tempfile.TemporaryDirectory() as folder:
        times = np.linspace(0.5, 1.5, 101)
        spectra = [
            msio.Spectrum(
                np.array([200.0]),
                np.array([1000 * np.exp(-0.5 * ((t - 1) / 0.05) ** 2)]),
                ms_level=1,
                rt=float(t),
                function=1,
                polarity="positive",
            )
            for t in times
        ]
        paths = [str(Path(folder) / (name + ".mzML")) for name in ("sample1", "sample2")]
        for path in paths:
            msio.write_mzml(msio.Run("synthetic", spectra, "test"), path)
        context = mp.get_context("spawn")
        for daemon in (True, False):
            receive, send = context.Pipe(duplex=False)
            process = context.Process(target=_daemon_read, args=(paths, send), daemon=daemon)
            process.start()
            send.close()
            try:
                assert receive.poll(90), "Reader did not complete."
                result = receive.recv()
                process.join(10)
                assert process.exitcode == 0, process.exitcode
                assert result["ok"], result.get("error")
                assert result["processes"] is (not daemon)
                if daemon:
                    assert result["default"] == 1
            finally:
                receive.close()
                if process.is_alive():
                    process.terminate()
                process.join(10)
                process.close()


def test_capability_respects_process_and_runtime():
    from jilfema import platform

    with patch.object(mp, "current_process", return_value=SimpleNamespace(daemon=True)):
        assert not Q.can_use_processes() and Q.default_workers() == 1
    with (
        patch.object(mp, "current_process", return_value=SimpleNamespace(daemon=False)),
        patch.object(sys, "frozen", False, create=True),
        patch.object(platform, "IS_BROWSER", False),
    ):
        assert Q.can_use_processes()
    with patch.object(sys, "frozen", True, create=True):
        assert not Q.can_use_processes()
    with patch.object(platform, "IS_BROWSER", True):
        assert not Q.can_use_processes()


if __name__ == "__main__":
    mp.freeze_support()
    for name, run in list(globals().items()):
        if name.startswith("test_"):
            run()
            print("passed", name, flush=True)
