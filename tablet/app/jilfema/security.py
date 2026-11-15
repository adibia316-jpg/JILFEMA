"""Security rules of JILFEMA.

JILFEMA works offline. It goes online only for the few things the user starts on purpose (first installation of
the Python packages, downloading a free spectral library, the optional chart-image engine, and the tablet's first
start). This module makes those downloads safe, and protects the local server:

- **Local only**: the server listens on 127.0.0.1 (this computer), never on the network.
- **Access key**: the launchers start the server with a random key (JILFEMA_TOKEN) and open the page with it; a
  browser tab or program without the key is refused. The key changes at every start.
- **Downloads**: HTTPS only, to an approved list of sites (redirects too), with certificate checking, a size limit
  and a time limit; files are written under ~/.jilfema, never executed, given a safe name, and their SHA-256
  checksum is recorded in ~/.jilfema/online_log.txt with the date, address and size.
"""

import datetime as dt
import hashlib
import hmac
import os
import re
import urllib.parse
import urllib.request

HOME = os.path.join(os.path.expanduser("~"), ".jilfema")
LOG = os.path.join(HOME, "online_log.txt")

# Sites JILFEMA may download from (exact host or a sub-domain of it).
ALLOWED_HOSTS = (
    "github.com", "objects.githubusercontent.com", "release-assets.githubusercontent.com",  # MassBank releases
    "external.gnps2.org", "gnps2.org",                                                     # GNPS libraries
    "mona.fiehnlab.ucdavis.edu", "massbank.us",                                                           # MoNA
    "zenodo.org",                                                                          # PubChemLite, NORMAN
    "huggingface.co", "hf.co",                                       # AI models (open licences) and their storage
    "pubchem.ncbi.nlm.nih.gov", "eutils.ncbi.nlm.nih.gov",           # PubChem look-ups (formula, mass, name)
    "www.ebi.ac.uk", "www.norman-network.com",                    # ChEMBL, Europe PMC and NORMAN endpoint references
    "episuite.dev",                                                # Optional EPI Web Suite / ECOSAR
    "massbank.eu",                                                   # MassBank record look-ups
    "api-ccte.epa.gov", "comptox.epa.gov",                                              # US EPA CompTox (own API key)
    "raw.githubusercontent.com",                                     # limit lists and updates kept on GitHub
)
ALLOWED_EXTENSIONS = (".msp", ".mgf", ".msp.gz", ".mgf.gz", ".csv", ".csv.gz", ".tsv", ".tsv.gz", ".xlsx", ".txt", ".json", ".zip")
MAX_BYTES = 3 * 1024 ** 3  # 3 GB
TIMEOUT = 60


class DownloadRefused(Exception):
    pass


def fetch_json(url, max_bytes=5 * 1024 ** 2):
    """Small JSON document (e.g. a file list with checksums) from an approved HTTPS site."""
    import json
    if not host_allowed(url):
        raise DownloadRefused("Only HTTPS requests to approved sites are allowed.")
    opener = urllib.request.build_opener(_SafeRedirect)
    req = urllib.request.Request(url, headers={"User-Agent": "JILFEMA (offline lab software)"})
    with opener.open(req, timeout=TIMEOUT) as r:
        if not host_allowed(r.geturl()):
            raise DownloadRefused(f"The request ended on a site that is not approved: {r.geturl()}")
        data = r.read(max_bytes + 1)
    if len(data) > max_bytes:
        raise DownloadRefused("Response too large.")
    log("lookup", url=url, bytes=len(data))
    return json.loads(data.decode("utf-8"))


def host_allowed(url, allowed=ALLOWED_HOSTS):
    p = urllib.parse.urlparse(url)
    if p.scheme != "https":
        return False
    host = (p.hostname or "").lower()
    return any(host == h or host.endswith("." + h) for h in allowed)


class _SafeRedirect(urllib.request.HTTPRedirectHandler):
    """Follow redirects only to HTTPS addresses on the approved list."""

    def redirect_request(self, req, fp, code, msg, headers, newurl):
        if not host_allowed(newurl):
            raise DownloadRefused(f"Redirect to a site that is not on the approved list was blocked: {newurl}")
        return super().redirect_request(req, fp, code, msg, headers, newurl)


def safe_name(url):
    name = os.path.basename(urllib.parse.urlparse(url).path) or "download"
    name = re.sub(r"[^A-Za-z0-9._-]", "_", name).lstrip(".") or "download"
    return name[:120]


def log(event, **fields):
    os.makedirs(HOME, exist_ok=True)
    line = dt.datetime.now().isoformat(timespec="seconds") + "\t" + event + "\t" + \
        "\t".join(f"{k}={v}" for k, v in fields.items())
    with open(LOG, "a", encoding="utf-8") as fh:
        fh.write(line + "\n")


def download(url, folder, progress=None, max_bytes=MAX_BYTES, allowed_ext=ALLOWED_EXTENSIONS):
    """Download url into folder under the rules above. Returns (path, sha256)."""
    if not host_allowed(url):
        raise DownloadRefused("Only HTTPS downloads from these sites are allowed: " + ", ".join(ALLOWED_HOSTS))
    name = safe_name(url)
    if not name.lower().endswith(allowed_ext):
        raise DownloadRefused(f"Only library/data files are downloaded ({', '.join(allowed_ext)}), not '{name}'.")
    folder = os.path.abspath(folder)
    os.makedirs(folder, exist_ok=True)
    target = os.path.join(folder, name)
    if os.path.dirname(target) != folder:
        raise DownloadRefused("Unsafe file name.")
    opener = urllib.request.build_opener(_SafeRedirect)  # default HTTPS handler checks the certificate
    req = urllib.request.Request(url, headers={"User-Agent": "JILFEMA (offline lab software; library download)"})
    sha = hashlib.sha256()
    done = 0
    try:
        with opener.open(req, timeout=TIMEOUT) as r, open(target + ".part", "wb") as out:
            if not host_allowed(r.geturl()):
                raise DownloadRefused(f"The download ended on a site that is not approved: {r.geturl()}")
            total = int(r.headers.get("Content-Length") or 0)
            if total > max_bytes:
                raise DownloadRefused(f"File too large ({total / 1e9:.1f} GB > {max_bytes / 1e9:.1f} GB).")
            while True:
                chunk = r.read(1 << 20)
                if not chunk:
                    break
                done += len(chunk)
                if done > max_bytes:
                    raise DownloadRefused(f"File larger than {max_bytes / 1e9:.1f} GB; stopped.")
                sha.update(chunk)
                out.write(chunk)
                if progress and total:
                    progress(min(done / total, 1.0))
    except BaseException:
        if os.path.exists(target + ".part"):
            os.remove(target + ".part")
        log("download-failed", url=url)
        raise
    os.replace(target + ".part", target)
    digest = sha.hexdigest()
    log("download", url=url, file=target, bytes=done, sha256=digest)
    return target, digest


# ---------------------------------------------------------------- access key for the local server

def token_required():
    return bool(os.environ.get("JILFEMA_TOKEN"))


def token_ok(given):
    expected = os.environ.get("JILFEMA_TOKEN", "")
    return bool(expected) and isinstance(given, str) and hmac.compare_digest(given, expected)
