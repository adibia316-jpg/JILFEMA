# Copyright (c) 2026 Adibia .U. Nathan. All rights reserved.
"""Optional local validation interface, independent of Streamlit.

Only loopback access, token-protected calculations, bounded tabular inputs,
bundled Plotly assets and no external network requests. Not a replacement for
the complete MS/ecotoxicology application. No uploaded files are written.
"""

import io
import json
import secrets
from http.server import BaseHTTPRequestHandler, HTTPServer
from pathlib import Path
from urllib.parse import urlsplit

import numpy as np
import pandas as pd

from jilfema import __version__, validation

MAX_BODY = 8 * 1024 * 1024


def calculate(payload):
    if not isinstance(payload, dict) or not isinstance(payload.get("csv"), str):
        raise TypeError("Choose a CSV file first.")
    frame = pd.read_csv(io.StringIO(payload["csv"]), sep=None, engine="python")
    if not 4 <= len(frame) <= 2000 or not 2 <= len(frame.columns) <= 100:
        raise ValueError(
            "This validation workbench accepts 4–2000 rows and 2–100 columns. Use the main app for larger batches."
        )
    if payload.get("action") == "preview":
        return {
            "columns": list(frame.columns),
            "rows": frame.head(20).fillna("").to_dict("records"),
            "n": len(frame),
        }
    predictors = payload.get("predictors", [])
    if (
        not isinstance(predictors, list)
        or len(set(predictors)) != len(predictors)
        or not predictors
    ):
        raise TypeError("Select distinct predictor columns.")
    if any(c not in frame for c in predictors):
        raise ValueError("A predictor column is missing from this CSV.")
    matrix = frame[predictors].apply(pd.to_numeric, errors="raise").to_numpy(float)
    how = payload.get("scaling", "Autoscale (unit variance)")
    if how not in ("Autoscale (unit variance)", "Mean-centre only", "Pareto", "None"):
        raise ValueError("Choose a supported preprocessing method.")
    count = int(payload.get("components", 2))
    if not 1 <= count <= 10:
        raise ValueError("Choose 1–10 components.")
    if payload.get("action") == "pls":
        response = payload.get("response")
        if response not in frame or response in predictors:
            raise ValueError("Choose a response column separate from the predictors.")
        group = payload.get("group")
        groups = None
        if group:
            if (
                group not in frame
                or frame[group].isna().any()
                or group in predictors
                or group == response
            ):
                raise ValueError("Use a separate, complete group-label column.")
            groups = frame[group].astype(str).to_numpy()
        y = pd.to_numeric(frame[response], errors="raise").to_numpy(float)
        prediction, folds, metrics = validation.nested_pls(
            matrix, y, count, how=how, groups=groups
        )
        return {
            "rows": pd.DataFrame(
                {"Measured": y, "Outer-fold prediction": prediction}
            ).to_dict("records"),
            "metrics": metrics,
            "details": folds,
            "chart": {
                "x": y.tolist(),
                "y": prediction.tolist(),
                "xTitle": "Measured response",
                "yTitle": "Outer-fold prediction",
                "title": "Nested PLS · untouched outer predictions",
            },
        }
    if payload.get("action") == "pca":
        split = payload.get("split")
        if split not in frame or split in predictors or frame[split].isna().any():
            raise ValueError(
                "Choose a complete dataset-label column separate from the predictors."
            )
        labels = frame[split].astype(str).str.strip().str.lower().to_numpy()
        if not set(labels) <= {"training", "calibration", "evaluation"}:
            raise ValueError("Use dataset labels training, calibration and evaluation.")
        rows, limits = validation.pca_monitor(
            matrix[labels == "training"],
            matrix[labels == "calibration"],
            matrix[labels == "evaluation"],
            count,
            how=how,
        )
        return {
            "rows": rows,
            "metrics": limits,
            "details": [],
            "chart": {
                "x": list(range(1, len(rows) + 1)),
                "y": [r["T²"] for r in rows],
                "xTitle": "Evaluation sample",
                "yTitle": "T²",
                "title": "Calibrated PCA · evaluation distances",
            },
        }
    raise ValueError("Choose nested PLS or calibrated PCA.")


def _json_safe(value):
    if isinstance(value, dict):
        return {str(k): _json_safe(v) for k, v in value.items()}
    if isinstance(value, list):
        return [_json_safe(v) for v in value]
    if isinstance(value, (float, np.floating)) and not np.isfinite(value):
        return "Infinite" if np.isinf(value) else None
    return value


def make_server(port=0):
    token = secrets.token_urlsafe(32)

    class Handler(BaseHTTPRequestHandler):
        def log_message(self, *args):
            pass  # Never log access keys or submitted chemical/sample data.

        def reply(self, status, body, mime="application/json; charset=utf-8"):
            self.send_response(status)
            self.send_header("Content-Type", mime)
            self.send_header("Content-Length", str(len(body)))
            self.send_header("Cache-Control", "no-store")
            self.send_header("X-Content-Type-Options", "nosniff")
            self.send_header("Referrer-Policy", "no-referrer")
            self.send_header(
                "Content-Security-Policy",
                "default-src 'self'; script-src 'self' 'unsafe-inline'; "
                "style-src 'self' 'unsafe-inline'; img-src 'self' data: blob:; connect-src 'self'; "
                "frame-ancestors 'none'; object-src 'none'; base-uri 'none'",
            )
            self.end_headers()
            self.wfile.write(body)

        def trusted_host(self):
            return self.headers.get("Host") == f"127.0.0.1:{self.server.server_port}"

        def do_GET(self):
            if not self.trusted_host():
                self.reply(403, b'{"error":"Local address required."}')
                return
            if self.path == "/":
                page = (
                    Path(__file__)
                    .with_name("workbench.html")
                    .read_text(encoding="utf-8")
                )
                self.reply(
                    200,
                    page.replace("{{VERSION}}", __version__).encode(),
                    "text/html; charset=utf-8",
                )
            elif self.path == "/plotly.js":
                from plotly.offline import get_plotlyjs

                self.reply(
                    200,
                    get_plotlyjs().encode(),
                    "application/javascript; charset=utf-8",
                )
            else:
                self.reply(404, b'{"error":"Not found."}')

        def do_POST(self):
            origin = self.headers.get("Origin")
            expected = f"http://127.0.0.1:{self.server.server_port}"
            supplied = self.headers.get("X-JILFEMA-Key", "")
            if (
                not self.trusted_host()
                or (origin is not None and origin != expected)
                or not secrets.compare_digest(supplied, token)
            ):
                self.reply(
                    403,
                    b'{"error":"Open the private local link printed by the launcher."}',
                )
                return
            if urlsplit(self.path).path != "/calculate":
                self.reply(404, b'{"error":"Not found."}')
                return
            try:
                length = int(self.headers.get("Content-Length", "0"))
                if not 0 < length <= MAX_BODY or self.headers.get("Transfer-Encoding"):
                    self.reply(
                        413, b'{"error":"Use a tabular CSV smaller than 8 MiB."}'
                    )
                    return
                self.connection.settimeout(30)
                payload = json.loads(self.rfile.read(length))
                result = calculate(payload)
                self.reply(
                    200, json.dumps(_json_safe(result), allow_nan=False).encode()
                )
            except (
                ValueError,
                TypeError,
                KeyError,
                pd.errors.ParserError,
                UnicodeDecodeError,
            ) as exc:
                self.reply(400, json.dumps({"error": str(exc)}).encode())
            except Exception:  # noqa: BLE001 - sanitize unexpected errors at the local API boundary
                self.reply(
                    500,
                    b'{"error":"Calculation failed. Review input shape and method assumptions."}',
                )

    # Single worker bounds simultaneous calculation/resource use; not a public service.
    server = HTTPServer(("127.0.0.1", int(port)), Handler)
    return server, f"http://127.0.0.1:{server.server_port}/#{token}"
