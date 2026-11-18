"""Independent-interface calculations and loopback API boundaries."""

import inspect
import json
import sys
import threading
import urllib.error
import urllib.request
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np
import pandas as pd

from jilfema.validation import nested_pls
from jilfema.workbench import MAX_BODY, calculate, make_server


def payload():
    rng = np.random.default_rng(22)
    x = rng.normal(size=(75, 3))
    frame = pd.DataFrame(x, columns=["A", "B", "C"])
    frame["Response"] = 2 * x[:, 0] - x[:, 1] + rng.normal(0, 0.1, 75)
    frame["Set"] = ["training"] * 30 + ["calibration"] * 25 + ["evaluation"] * 20
    return {
        "csv": frame.to_csv(index=False),
        "predictors": ["A", "B", "C"],
        "response": "Response",
        "split": "Set",
        "action": "pls",
        "components": 2,
    }, frame


def test_workbench_uses_same_scientific_core():
    data, frame = payload()
    result = calculate(data)
    reference, _, metrics = nested_pls(frame[["A", "B", "C"]], frame["Response"], 2)
    np.testing.assert_allclose(
        [r["Outer-fold prediction"] for r in result["rows"]], reference
    )
    assert np.isclose(result["metrics"]["Nested Q²"], metrics["Nested Q²"])
    pca = calculate(dict(data, action="pca"))
    assert len(pca["rows"]) == 20 and pca["metrics"]["Calibration n"] == 25
    complete = calculate(dict(data, action="pca", components=3))
    assert all(row["Q"] == 0 and not row["Q above limit"] for row in complete["rows"])
    try:
        calculate(dict(data, predictors=["Response"]))
    except ValueError:
        pass
    else:
        raise AssertionError("Response leakage accepted")


def test_local_http_token_origin_host_and_size_controls():
    server, url = make_server()
    worker = threading.Thread(target=server.serve_forever, daemon=True)
    worker.start()
    base, token = url.split("#")
    try:
        with urllib.request.urlopen(base) as r:
            assert b"No Streamlit server" in r.read()
            assert r.headers["Cache-Control"] == "no-store"
        data, _ = payload()

        def request(headers, body=None):
            req = urllib.request.Request(
                base + "calculate",
                data=body or json.dumps(data).encode(),
                headers={"Content-Type": "application/json", **headers},
            )
            try:
                with urllib.request.urlopen(req) as r:
                    return r.status, json.loads(r.read())
            except urllib.error.HTTPError as exc:
                return exc.code, json.loads(exc.read())

        assert request({})[0] == 403
        assert request({"X-JILFEMA-Key": "incorrect"})[0] == 403
        assert (
            request({"X-JILFEMA-Key": token, "Origin": "https://foreign.example"})[0]
            == 403
        )
        assert request({"X-JILFEMA-Key": token, "Host": "foreign.example"})[0] == 403
        code, response = request({"X-JILFEMA-Key": token})
        assert code == 200 and len(response["rows"]) == 75
        assert request({"X-JILFEMA-Key": token}, b'{"csv":')[0] == 400
        assert (
            request(
                {"X-JILFEMA-Key": token, "Content-Length": str(MAX_BODY + 1)}, b"{}"
            )[0]
            == 413
        )
    finally:
        server.shutdown()
        server.server_close()
        worker.join(timeout=5)


if __name__ == "__main__":
    for name, fn in list(globals().items()):
        if name.startswith("test_") and inspect.isfunction(fn):
            fn()
            print("passed:", name, flush=True)
