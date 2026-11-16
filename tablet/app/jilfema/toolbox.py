"""Loopback-only OECD Toolbox WebAPI v6 client, based on the supplied OpenAPI document."""

import datetime as dt
import http.cookiejar
import json
from pathlib import Path
import re
import sys
import urllib.error
import urllib.parse
import urllib.request
import uuid

import pandas as pd

SCHEMA = json.loads((Path(__file__).parent / "assets" / "toolbox-openapi-v6.json").read_text())
DEFAULT = "http://127.0.0.1:61410"
MAX_BYTES = 30 * 1024**2


def origin(value):
    """Only a same-machine IP literal. A pasted Swagger index URL is accepted."""
    p = urllib.parse.urlsplit(str(value).strip())
    if p.scheme not in ("http", "https") or p.hostname not in ("127.0.0.1", "::1", "localhost"):
        raise ValueError(
            "Use http://127.0.0.1:PORT on the same computer as Toolbox; remote hosts are not supported."
        )
    if p.username or p.password or p.query or p.fragment:
        raise ValueError(
            "The local service address must not contain credentials, query parameters or fragments."
        )
    if p.path not in ("", "/") and not p.path.startswith("/swagger/"):
        raise ValueError("Paste the server root address or its Swagger index address.")
    port = p.port
    if not port or not 1 <= port <= 65535:
        raise ValueError("Include the actual Toolbox WebAPI port.")
    # Resolve localhost explicitly, without DNS or environment HTTP proxies.
    host = "[::1]" if p.hostname == "::1" else "127.0.0.1"
    return f"{p.scheme}://{host}:{port}"


class NoRedirect(urllib.request.HTTPRedirectHandler):
    def redirect_request(self, *args, **kwargs):
        raise ValueError(
            "Toolbox redirected the local request; redirects are blocked. Check the service address."
        )


class Client:
    def __init__(self, address=DEFAULT, enabled=False, timeout=45):
        if not enabled:
            raise ValueError("Enable the local Toolbox connection before making requests.")
        if sys.platform == "emscripten":
            raise ValueError(
                "Live Toolbox access requires desktop Python on the same computer as Toolbox. Import saved evidence on a tablet."
            )
        self.address = origin(address)
        self.timeout = timeout
        self.versions = {}
        self.cookies = http.cookiejar.CookieJar()
        self.opener = urllib.request.build_opener(
            urllib.request.ProxyHandler({}), urllib.request.HTTPCookieProcessor(self.cookies), NoRedirect()
        )

    def get(self, route, values=None, query=None):
        operation = SCHEMA["paths"].get(route, {}).get("get")
        if not operation:
            raise ValueError("This route is not a documented Toolbox GET endpoint.")
        if (
            route.startswith("/api/v6/iuclid/")
            or route.startswith("/api/v6/report/")
            or route in ("/api/v6/session/signalrid",)
        ):
            raise ValueError("This operation is not implemented by the local connector.")
        values = dict(values or {})
        query = dict(query or {})
        params = operation.get("parameters", [])
        allowed_path = {p["name"] for p in params if p["in"] == "path"}
        allowed_query = {p["name"] for p in params if p["in"] == "query"}
        if set(values) != allowed_path or set(query) - allowed_query:
            raise ValueError("Parameters do not match the documented endpoint.")
        path = route
        for spec in params:
            name = spec["name"]
            provided = values if spec["in"] == "path" else query
            if name not in provided:
                if spec.get("required"):
                    raise ValueError(f"Missing parameter: {name}")
                continue
            value = provided[name]
            schema = spec.get("schema", {})
            if schema.get("format") == "uuid":
                value = str(uuid.UUID(str(value)))
            if schema.get("type") == "boolean":
                if not isinstance(value, bool):
                    raise ValueError(f"{name} must be boolean.")
                value = str(value).lower()
            if schema.get("type") == "integer":
                if isinstance(value, bool) or not re.fullmatch(r"\d+", str(value)):
                    raise ValueError(f"{name} must be an integer.")
            if name == "registerUnknown" and value != "false":
                raise ValueError("Automatic registration in the Toolbox database is disabled.")
            if spec["in"] == "path":
                path = path.replace("{" + name + "}", urllib.parse.quote(str(value), safe=""))
            else:
                query[name] = value
        url = self.address + path + ("?" + urllib.parse.urlencode(query, doseq=True) if query else "")
        self.last_url = url
        request = urllib.request.Request(
            url, headers={"Accept": "application/json", "User-Agent": "JILFEMA local Toolbox connector"}
        )
        try:
            with self.opener.open(request, timeout=self.timeout) as response:
                data = response.read(MAX_BYTES + 1)
                content_type = response.headers.get("Content-Type", "")
        except urllib.error.URLError as exc:
            raise ValueError(
                f"Toolbox connection failed: {exc}. Keep WebSuite running on this computer and check its port."
            ) from exc
        if len(data) > MAX_BYTES:
            raise ValueError(
                "Toolbox response exceeds the 30 MB limit; retrieve a narrower endpoint instead."
            )
        text = data.decode("utf-8-sig")
        try:
            return json.loads(text)
        except ValueError:
            # The supplied specification explicitly allows plain text for version/session/domain results.
            response_schema = (
                operation.get("responses", {})
                .get("200", {})
                .get("content", {})
                .get("text/plain", {})
                .get("schema", {})
            )
            if response_schema.get("type") == "string" and "html" not in content_type:
                return text
            raise ValueError(
                "Toolbox did not return the documented JSON response; check the address and API version."
            )

    def connect(self):
        self.session = self.get("/api/v6/session/open")
        self.versions = {
            "Toolbox": self.get("/api/v6/about/toolbox/version"),
            "WebAPI": self.get("/api/v6/about/webapi/version"),
        }
        return dict(self.versions)

    def match(self, row, ignore_stereo=False):
        candidates = self.get(
            "/api/v6/search/smiles/{registerUnknown}/{ignoreStereo}",
            {"registerUnknown": False, "ignoreStereo": ignore_stereo},
            {"smiles": str(row["SMILES"])},
        )
        if not isinstance(candidates, list):
            raise ValueError("Toolbox chemical search did not return the documented list.")
        from rdkit import Chem

        want = Chem.MolFromSmiles(str(row["SMILES"]))
        if want is None:
            raise ValueError("The current compound has an invalid structure.")
        key = Chem.MolToInchiKey(want)
        matches = []
        for item in candidates:
            mol = Chem.MolFromSmiles(str(field(item, "Smiles") or ""))
            if mol is None:
                continue
            found = Chem.MolToInchiKey(mol)
            if found == key or (ignore_stereo and found[:14] == key[:14]):
                matches.append(dict(item))
        return matches

    def record(self, row, chemical, kind, result, route, model=None, reference=None, domain=None):
        return {
            "Compound": str(row["Compound"]),
            "SMILES": str(row["SMILES"]),
            "Chemical": chemical,
            "Kind": kind,
            "Result": result,
            "Model": model or {},
            "Reference": reference or {},
            "Domain check": domain,
            "Source": "OECD QSAR Toolbox",
            "Source URL": getattr(self, "last_url", self.address + route),
            "Versions": self.versions,
            "Accessed (UTC)": dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds"),
        }


def field(record, name, default=None):
    if not isinstance(record, dict):
        return default
    return next((v for k, v in record.items() if k.casefold() == name.casefold()), default)


def records_table(records):
    """Keep endpoint context, qualifiers and ranges; never turn database records into measured replicates."""
    rows = []
    for record in records:
        result = record["Result"]
        items = result if isinstance(result, list) else [result]
        for item in items:
            if not isinstance(item, dict):
                item = {"Value": str(item)}
            row = {
                k: record.get(k, "") for k in ("Compound", "Kind", "Source", "Source URL", "Accessed (UTC)")
            }
            row["Toolbox ChemID"] = field(record.get("Chemical", {}), "ChemId", "")
            row["Parameter / model"] = field(record.get("Model", {}), "Caption", "")
            row["Evidence type"] = (
                "Predicted (review domain)"
                if record["Kind"] == "QSAR prediction"
                else "Calculator output (review method)"
                if record["Kind"] == "Calculator"
                else "Database record (review source type)"
            )
            for name in (
                "Endpoint",
                "DataType",
                "RigidPath",
                "Value",
                "Qualifier",
                "MinValue",
                "MinQualifier",
                "MaxValue",
                "MaxQualifier",
                "Unit",
                "Family",
            ):
                row[name] = field(item, name, "")
            for name in ("MetaData", "DomainResult", "DomainExplain"):
                value = field(item, name, "")
                row[name] = (
                    json.dumps(value, ensure_ascii=False) if isinstance(value, (list, dict)) else value
                )
            row["Domain check"] = json.dumps(record.get("Domain check"), ensure_ascii=False)
            row["Reference"] = json.dumps(record.get("Reference", {}), ensure_ascii=False)
            row["Versions"] = json.dumps(record.get("Versions", {}), ensure_ascii=False)
            # No guessed units, durations, numeric bound-to-exact conversion or automatic measured-value assignment.
            rows.append(row)
    return pd.DataFrame(rows)


def current_records(records, base):
    keys = {(str(r["Compound"]), str(r["SMILES"])) for _, r in base.iterrows()}
    return [r for r in records if (r.get("Compound"), r.get("SMILES")) in keys]
