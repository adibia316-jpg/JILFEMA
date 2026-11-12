"""Optional online look-ups (off by default; the user switches them on in ⚙️ Settings → Online services).

What is sent: only a formula, a neutral mass with its tolerance, a compound name, public sequence/literature query or accession IDs, or a list of fragment m/z and
intensities — never sample names, files, raw data, results or anything that identifies the user. Every request is
HTTPS to a site on the approved list (jilfema.security), with certificate checks, a time limit and a size limit,
and is written to ~/.jilfema/online_log.txt. Answers are cached on disk (~/.jilfema/cache/online) so the same
question is not sent twice.

Services:
- PubChem PUG REST (NCBI; public, no key): candidates by formula or by monoisotopic-mass range, properties by name.
- MassBank (MassBank3 API at massbank.eu): records by formula or exact mass.
- US EPA CompTox (CTX API, needs a free API key): MS-ready candidates by formula or mass.
- GNPS2 / MASST: spectrum search is done on its web page — JILFEMA prepares the peak list to paste there.
"""

import hashlib
import json
import re
import os
import time
import sys
import urllib.error
import urllib.parse
import urllib.request

from jilfema import security

SETTINGS = os.path.join(security.HOME, "online.json")
CACHE = os.path.join(security.HOME, "cache", "online")
MAX_BYTES = 30 * 1024 ** 2
TIMEOUT = 30

PUBCHEM = "https://pubchem.ncbi.nlm.nih.gov/rest/pug"
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
MASSBANK = "https://massbank.eu/MassBank-api"
COMPTOX = "https://api-ccte.epa.gov"
GNPS_MASST = "https://fasst.gnps2.org/fastsearch/"
PROPS = "Title,MolecularFormula,MonoisotopicMass,SMILES,InChIKey,XLogP"
PROPS_OLD = "Title,MolecularFormula,MonoisotopicMass,CanonicalSMILES,InChIKey,XLogP"

DEFAULTS = {"lookups": False, "updates": False, "maps": False, "limits": False, "comptox_key": "",
            "update_url": "", "limits_url": ""}


class OnlineOff(Exception):
    """Raised when an online feature is used while it is switched off."""


def settings():
    s = dict(DEFAULTS)
    try:
        with open(SETTINGS, encoding="utf-8") as fh:
            s.update({k: v for k, v in json.load(fh).items() if k in DEFAULTS})
    except (OSError, ValueError):
        pass
    return s


def save_settings(**kw):
    s = settings()
    s.update({k: v for k, v in kw.items() if k in DEFAULTS})
    os.makedirs(security.HOME, exist_ok=True)
    with open(SETTINGS, "w", encoding="utf-8") as fh:
        json.dump(s, fh, indent=1)
    return s


def enabled(what="lookups"):
    return bool(settings().get(what))


def _cache_path(key):
    return os.path.join(CACHE, hashlib.sha256(key.encode()).hexdigest()[:32] + ".json")


def fetch(url, data=None, headers=None, what="lookups", cache_days=30, opener=None, response_format="json"):
    """GET (or POST data) url and return JSON or explicitly requested UTF-8 text. Refuses when the feature is off or the site is not
    approved. opener can be replaced in tests."""
    if response_format not in ("json", "text"):
        raise ValueError("Response format must be json or text.")
    if not enabled(what):
        raise OnlineOff("Online look-ups are switched off (⚙️ Settings → Online services).")
    if not security.host_allowed(url):
        raise security.DownloadRefused(f"Not an approved site: {url}")
    key = url + "|" + (data.decode() if isinstance(data, bytes) else str(data or ""))
    if response_format == "text":
        key += "|text"
    cp = _cache_path(key)
    if cache_days and os.path.exists(cp) and time.time() - os.path.getmtime(cp) < cache_days * 86400:
        with open(cp, encoding="utf-8") as fh:
            return json.load(fh)
    h = {"User-Agent": "JILFEMA (open-source lab software)", "Accept": "text/plain" if response_format == "text" else "application/json"}
    h.update(headers or {})
    req = urllib.request.Request(url, data=data, headers=h)
    op = opener or urllib.request.build_opener(security._SafeRedirect)
    try:
        if sys.platform == "emscripten" and opener is None:
            body = _browser_read(url, data, h)
        else:
            with op.open(req, timeout=TIMEOUT) as r:
                body = r.read(MAX_BYTES + 1)
    except Exception:
        security.log("lookup-failed", url=_loggable(url))
        raise
    if len(body) > MAX_BYTES:
        raise security.DownloadRefused("Answer too large.")
    out = body.decode("utf-8") if response_format == "text" else json.loads(body.decode("utf-8"))
    security.log("lookup", url=_loggable(url), bytes=len(body))
    if cache_days:
        os.makedirs(CACHE, exist_ok=True)
        with open(cp, "w", encoding="utf-8") as fh:
            json.dump(out, fh)
    return out



def _browser_read(url, data, headers):
    """Public HTTPS lookup in Pyodide's worker, subject to browser CORS rules."""
    if any(k.lower() in ("authorization", "x-api-key", "cookie") for k in headers):
        raise security.DownloadRefused("Authenticated lookups require the desktop transport.")
    from js import XMLHttpRequest
    request = XMLHttpRequest.new()
    request.open("POST" if data is not None else "GET", url, False)
    request.timeout = TIMEOUT * 1000
    for key, value in headers.items():
        if key.lower() not in ("user-agent", "host", "content-length"):
            request.setRequestHeader(key, value)
    request.send(data.decode("utf-8") if isinstance(data, bytes) else data)
    if not security.host_allowed(str(request.responseURL or url)):
        raise security.DownloadRefused("Browser redirected to an unapproved service.")
    status = int(request.status)
    if status == 0:
        raise OSError("Browser could not reach this service; check network access and browser CORS support.")
    if not 200 <= status < 300:
        raise urllib.error.HTTPError(url, status, str(request.statusText), {}, None)
    return str(request.responseText).encode("utf-8")

def _loggable(url):
    """The URL without query values that could hold a key."""
    p = urllib.parse.urlparse(url)
    q = urllib.parse.parse_qsl(p.query)
    q = [(k, "***" if "key" in k.lower() else v) for k, v in q]
    return urllib.parse.urlunparse(p._replace(query=urllib.parse.urlencode(q)))


# ------------------------------------------------------------------------------------------------ PubChem
def _pubchem_rows(js):
    from datetime import datetime, timezone
    accessed = datetime.now(timezone.utc).isoformat(timespec="seconds")
    rows = []
    for p in js.get("PropertyTable", {}).get("Properties", []):
        smi = p.get("SMILES") or p.get("IsomericSMILES") or p.get("CanonicalSMILES") or \
            p.get("ConnectivitySMILES") or ""
        rows.append({"Name": p.get("Title", ""), "Formula": p.get("MolecularFormula", ""),
                     "Mass": float(p.get("MonoisotopicMass") or "nan"), "SMILES": smi,
                     "InChIKey": p.get("InChIKey", ""), "XLogP": p.get("XLogP"),
                     "Identifier": f"PubChem CID {p.get('CID', '')}", "Source": "PubChem",
                     "Source URL": f"https://pubchem.ncbi.nlm.nih.gov/compound/{p.get('CID', '')}",
                     "Accessed (UTC)": accessed,
                     "Reference": f"PubChem, CID {p.get('CID', '')}. https://pubchem.ncbi.nlm.nih.gov/compound/{p.get('CID', '')}. Accessed {accessed}."})
    return rows


def _pubchem_props(path, opener=None, max_records=None):
    q = f"?MaxRecords={int(max_records)}" if max_records else ""
    try:
        return _pubchem_rows(fetch(f"{PUBCHEM}/{path}/property/{PROPS}/JSON{q}", opener=opener))
    except urllib.error.HTTPError as e:
        if e.code == 400:  # older property names
            return _pubchem_rows(fetch(f"{PUBCHEM}/{path}/property/{PROPS_OLD}/JSON{q}", opener=opener))
        if e.code == 404:  # nothing found
            return []
        raise


def pubchem_formula(formula, max_records=100, opener=None):
    """PubChem compounds with exactly this formula (most-referenced first is not guaranteed by PubChem)."""
    f = urllib.parse.quote(str(formula).strip())
    return _pubchem_props(f"compound/fastformula/{f}", opener, max_records)


def pubchem_mass(mass, ppm=5.0, max_records=100, opener=None):
    """PubChem compounds whose monoisotopic mass lies within ±ppm of mass (via NCBI Entrez)."""
    tol = mass * ppm * 1e-6
    term = f"{mass - tol:.5f}:{mass + tol:.5f}[MonoisotopicMass]"
    url = EUTILS + "?" + urllib.parse.urlencode({"db": "pccompound", "term": term, "retmax": int(max_records),
                                                 "retmode": "json", "sort": ""})
    ids = fetch(url, opener=opener).get("esearchresult", {}).get("idlist", [])
    if not ids:
        return []
    return _pubchem_props("compound/cid/" + ",".join(ids), opener)


def pubchem_name(name, opener=None):
    """Properties (SMILES, formula, InChIKey) of a compound name; [] when not found."""
    return _pubchem_props("compound/name/" + urllib.parse.quote(str(name).strip()), opener)[:1]


# ------------------------------------------------------------------------------------------------ MassBank
def massbank_records(formula=None, mass=None, tol_da=0.005, ion_mode=None, opener=None):
    """MassBank records by formula or exact mass (MassBank3 API). Returns rows Name, Formula, Mass, Accession."""
    params = {}
    if formula:
        params["formula"] = formula
    if mass is not None:
        params["exact_mass"] = f"{mass:.5f}"
        params["mass_tolerance"] = f"{tol_da:g}"
    if ion_mode:
        params["ion_mode"] = ion_mode.upper()
    js = fetch(f"{MASSBANK}/records/search?" + urllib.parse.urlencode(params), opener=opener)
    items = js.get("data", js) if isinstance(js, dict) else js
    rows = []
    for it in items if isinstance(items, list) else []:
        rec = it.get("record", it) if isinstance(it, dict) else {}
        cmp_ = rec.get("compound", {}) if isinstance(rec.get("compound"), dict) else {}
        names = cmp_.get("names") or [rec.get("title", "")]
        rows.append({"Name": names[0] if names else "", "Formula": cmp_.get("formula", rec.get("formula", "")),
                     "Mass": cmp_.get("mass", rec.get("exact_mass")), "Accession": rec.get("accession",
                                                                                         it.get("accession", "")),
                     "Score": it.get("score"), "Source": "MassBank",
                     "Link": f"https://massbank.eu/MassBank/RecordDisplay?id={rec.get('accession', '')}"})
    return rows


# ------------------------------------------------------------------------------------------------ CompTox
def comptox(formula=None, mass=None, ppm=5.0, opener=None):
    """US EPA CompTox (CTX API) MS-ready candidates by formula or mass; needs the API key in the settings."""
    key = settings().get("comptox_key", "")
    if not key:
        raise ValueError("CompTox needs a free API key (request it from the US EPA, then enter it in ⚙️ Settings → "
                         "Online services).")
    hdr = {"x-api-key": key}
    if formula:
        ids = fetch(f"{COMPTOX}/chemical/msready/search/by-formula/{urllib.parse.quote(formula)}", headers=hdr,
                    opener=opener)
    else:
        tol = mass * ppm * 1e-6
        ids = fetch(f"{COMPTOX}/chemical/msready/search/by-mass/{mass - tol:.5f}/{mass + tol:.5f}", headers=hdr,
                    opener=opener)
    ids = [i if isinstance(i, str) else i.get("dtxsid", "") for i in (ids or [])][:100]
    if not ids:
        return []
    det = fetch(f"{COMPTOX}/chemical/detail/search/by-dtxsid/", data=json.dumps(ids).encode(),
                headers={**hdr, "Content-Type": "application/json"}, opener=opener)
    rows = []
    for d in det or []:
        rows.append({"Name": d.get("preferredName", ""), "Formula": d.get("molFormula", ""),
                     "Mass": d.get("monoisotopicMass"), "SMILES": d.get("smiles", ""),
                     "InChIKey": d.get("inchikey", ""), "Identifier": d.get("dtxsid", ""),
                     "References": d.get("dataSources") or 0, "Source": "CompTox"})
    return rows


# ------------------------------------------------------------------------------------------------ GNPS
def gnps_peaklist(mz, intensity, precursor_mz, charge=1):
    """Text to paste into the GNPS2 MASST / FASST web search (precursor, then 'm/z intensity' lines)."""
    lines = [f"{m:.4f} {i:.1f}" for m, i in zip(mz, intensity)]
    return f"Precursor m/z: {precursor_mz:.4f}\nCharge: {charge}\n" + "\n".join(lines)


def candidates(formula=None, mass=None, ppm=5.0, services=("PubChem",), opener=None):
    """Candidate structures from the chosen services as one list of dicts; errors per service are returned too."""
    rows, errors = [], {}
    for s in services:
        try:
            if s == "PubChem":
                rows += pubchem_formula(formula, opener=opener) if formula else pubchem_mass(mass, ppm, opener=opener)
            elif s == "CompTox":
                rows += comptox(formula, mass, ppm, opener=opener)
            elif s == "MassBank":
                rows += massbank_records(formula, None if formula else mass, opener=opener)
        except Exception as e:  # noqa: BLE001 - one service failing does not stop the others
            errors[s] = str(e)
    return rows, errors


# ------------------------------------------------------------------------------------------------ compound details
_CAS = re.compile(r"^\d{2,7}-\d{2}-\d$")


def pubchem_cas(name, opener=None):
    """The CAS number of a compound name from PubChem's synonyms (first with a valid check digit), or ''."""
    from jilfema.ms.props import cas_ok
    try:
        js = fetch(f"{PUBCHEM}/compound/name/{urllib.parse.quote(str(name).strip())}/synonyms/JSON", opener=opener)
    except urllib.error.HTTPError as e:
        if e.code == 404:
            return ""
        raise
    for info in js.get("InformationList", {}).get("Information", []):
        for syn in info.get("Synonym", []):
            if _CAS.match(syn) and cas_ok(syn):
                return syn
    return ""


def comptox_properties(name, opener=None):
    """CompTox (CTX API, own key) physical-chemical properties of a compound name: DTXSID, CAS and, where present,
    water solubility (mol/L), log Kow and pKa (acidic / basic), experimental values preferred over predicted (OPERA).
    Returns a dict ('' / None where missing)."""
    key = settings().get("comptox_key", "")
    if not key:
        raise ValueError("CompTox needs a free API key (US EPA), entered in ⚙️ Online services.")
    hdr = {"x-api-key": key}
    hits = fetch(f"{COMPTOX}/chemical/search/equal/{urllib.parse.quote(str(name).strip())}", headers=hdr,
                 opener=opener) or []
    if isinstance(hits, dict):
        hits = [hits]
    if not hits:
        return {}
    dtxsid = hits[0].get("dtxsid", "")
    out = {"DTXSID": dtxsid, "CAS": hits[0].get("casrn", ""), "Name": hits[0].get("preferredName", "")}
    props = fetch(f"{COMPTOX}/chemical/property/search/by-dtxsid/{dtxsid}", headers=hdr, opener=opener) or []
    best = {}
    for p in props:
        nm = str(p.get("name", "")).lower()
        kind = str(p.get("propType", "")).lower()  # experimental / predicted
        val = p.get("value")
        for field, words in (("Water solubility (mol/L)", ("water solubility",)), ("Log Kow", ("logkow", "octanol")),
                             ("pKa (acid)", ("pka acidic", "pkaa", "acidic pka")),
                             ("pKa (base)", ("pka basic", "pkab", "basic pka"))):
            if any(w in nm for w in words) and val is not None:
                rank = 0 if kind.startswith("exp") else 1
                if field not in best or rank < best[field][0]:
                    best[field] = (rank, float(val), "experimental" if rank == 0 else "predicted (OPERA)")
    for field, (_, v, how) in best.items():
        out[field] = v
        out[field + " source"] = f"CompTox {how}"
    return out


# ------------------------------------------------------------------------------------------------ webchem-style details
PUG_VIEW = "https://pubchem.ncbi.nlm.nih.gov/rest/pug_view/data/compound"
_NUM = r"(-?\d+(?:\.\d+)?)"


def _strings(node):
    """All text strings in a PUG-View section (Information → Value → StringWithMarkup / Number)."""
    out = []
    if isinstance(node, dict):
        if "StringWithMarkup" in node:
            out += [s.get("String", "") for s in node["StringWithMarkup"] if isinstance(s, dict)]
        if "Number" in node and isinstance(node["Number"], list):
            unit = node.get("Unit", "")
            out += [f"{n} {unit}".strip() for n in node["Number"]]
        for v in node.values():
            if isinstance(v, (dict, list)):
                out += _strings(v)
    elif isinstance(node, list):
        for v in node:
            out += _strings(v)
    return out


def _pug_view(cid, heading, opener=None):
    try:
        js = fetch(f"{PUG_VIEW}/{int(cid)}/JSON?heading={urllib.parse.quote(heading)}", opener=opener)
    except urllib.error.HTTPError as e:
        if e.code in (400, 404):
            return []
        raise
    return [s for s in _strings(js.get("Record", {})) if s.strip()]


def parse_pka(texts):
    """pKa values in PubChem 'Dissociation Constants' texts (e.g. 'pKa = 4.15', 'pKa1 = 2.4; pKa2 = 7.4')."""
    vals = []
    for t in texts:
        for m in re.finditer(r"pK[ab]?\s*\d?\s*(?:\([^)]*\))?\s*[=:≈~]?\s*" + _NUM, t, flags=re.I):
            v = float(m.group(1))
            if -2 < v < 16:
                vals.append(v)
        if not vals and re.fullmatch(r"\s*" + _NUM + r"\s*", t):
            vals.append(float(t))
    return vals


def parse_logp(texts):
    for t in texts:
        m = re.search(r"log\s*(?:K\s*ow|P)\s*[=:]?\s*" + _NUM, t, flags=re.I) or re.fullmatch(r"\s*" + _NUM + r"\s*", t)
        if m:
            return float(m.group(1)), t
    return None, ""


def parse_solubility(texts, mw):
    """Water solubility in mol/L from texts such as '2.37 mg/L at 25 °C', '1 g/100 mL', '4.82e-4 M'."""
    units = {"mg/l": 1e-3, "mg/ml": 1.0, "g/l": 1.0, "ug/l": 1e-6, "µg/l": 1e-6, "ug/ml": 1e-3, "µg/ml": 1e-3,
             "g/100 ml": 10.0, "mg/100 ml": 1e-2, "ppm": 1e-3, "ppb": 1e-6}
    for t in texts:
        low = t.lower().replace(" per ", "/")
        m = re.search(_NUM.replace("?)", "?(?:[eE][-+]?\\d+)?)") + r"\s*(mg/l|mg/ml|g/l|ug/l|µg/l|ug/ml|µg/ml|g/100 ml|"
                      r"mg/100 ml|ppm|ppb|mol/l|m\b)", low)
        if m:
            v, u = float(m.group(1)), m.group(2)
            if u in ("mol/l", "m"):
                return v, t
            if mw:
                return v * units[u] / mw, t
    return None, ""


def pubchem_details(name=None, inchikey=None, mw=None, opener=None):
    """webchem-style record of one compound from PubChem: CID, CAS, category / use (MeSH pharmacological class or
    use classification), measured pKa, log Kow and water solubility (mol/L) where PubChem has them, with the text
    they came from. Only the name or InChIKey is sent."""
    path = f"compound/inchikey/{inchikey}" if inchikey else f"compound/name/{urllib.parse.quote(str(name).strip())}"
    try:
        js = fetch(f"{PUBCHEM}/{path}/cids/JSON", opener=opener)
    except urllib.error.HTTPError as e:
        if e.code == 404:
            return {}
        raise
    cids = js.get("IdentifierList", {}).get("CID", [])
    if not cids:
        return {}
    cid = cids[0]
    out = {"CID": cid, "Link": f"https://pubchem.ncbi.nlm.nih.gov/compound/{cid}"}
    try:
        out["CAS"] = pubchem_cas(name, opener=opener) if name else ""
    except Exception:  # noqa: BLE001
        out["CAS"] = ""
    if not out["CAS"]:
        from jilfema.ms.props import cas_ok
        out["CAS"] = next((s for s in _pug_view(cid, "CAS", opener) if _CAS.match(s) and cas_ok(s)), "")
    cls = _pug_view(cid, "MeSH Pharmacological Classification", opener)
    if not cls:
        cls = _pug_view(cid, "Use Classification", opener)
    terms = [c for c in cls if len(c) < 80 and not c.lower().startswith(("http", "a ", "an ", "the "))]
    if terms:
        out["Category/Use"] = "; ".join(dict.fromkeys(terms[:3]))
    pk = parse_pka(_pug_view(cid, "Dissociation Constants", opener))
    if pk:
        out["pKa values"] = pk
    lp, txt = parse_logp(_pug_view(cid, "LogP", opener))
    if lp is not None:
        out["Log Kow"], out["Log Kow text"] = lp, txt
    s, txt = parse_solubility(_pug_view(cid, "Solubility", opener), mw)
    if s is not None:
        out["Water solubility (mol/L)"], out["Solubility text"] = s, txt
    return out


def _peaks(node):
    """(m/z, intensity) pairs anywhere in a MassBank record JSON."""
    if isinstance(node, dict):
        keys = {k.lower(): k for k in node}
        if "mz" in keys and ("intensity" in keys or "relative_intensity" in keys):
            it = node.get(keys.get("relative_intensity", keys.get("intensity")))
            try:
                return [(float(node[keys["mz"]]), float(it))]
            except (TypeError, ValueError):
                return []
        out = []
        for v in node.values():
            out += _peaks(v)
        return out
    if isinstance(node, list):
        out = []
        for v in node:
            out += _peaks(v)
        return out
    return []


def massbank_fragments(formula, precursor_mz, ion_mode="POSITIVE", name="", opener=None):
    """The two most intense fragments (m/z) of MassBank MS2 spectra of a formula (preferring records of the same
    name), at least 0.5 below the precursor. Returns (quantifier, qualifier, accession) or None."""
    recs = massbank_records(formula=formula, ion_mode=ion_mode, opener=opener)
    if name:
        key = re.sub(r"[^a-z0-9]", "", name.lower().split(" (")[0])
        recs.sort(key=lambda r: 0 if key and key in re.sub(r"[^a-z0-9]", "", str(r["Name"]).lower()) else 1)
    for r in recs[:5]:
        acc = r.get("Accession")
        if not acc:
            continue
        try:
            rec = fetch(f"{MASSBANK}/records/{urllib.parse.quote(acc)}", opener=opener)
        except Exception:  # noqa: BLE001 - try the next record
            continue
        pk = [(m, i) for m, i in _peaks(rec) if m < precursor_mz - 0.5]
        if len(pk) >= 2:
            pk.sort(key=lambda p: -p[1])
            return round(pk[0][0], 4), round(pk[1][0], 4), acc
    return None
