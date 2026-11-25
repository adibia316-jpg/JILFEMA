"""Build the tablet / browser version of JILFEMA into this folder.

Copies the JILFEMA code (app.py and the jilfema package, with its translation files) into tablet/app/, so this folder is a complete,
self-contained copy that runs in a web browser through stlite (Streamlit + Pyodide, Python compiled to
WebAssembly). Run it again after changing JILFEMA on the computer:

    python tablet/build.py

The same code runs on computers and tablets: the few differences (no external converters, no file paths,
charts in Word/PDF drawn with matplotlib, fewer bootstrap resamples) are switched by jilfema.platform.IS_BROWSER.
"""

import base64
import hashlib
import io
import json
import os
import shutil
import sys
import tarfile
import urllib.request

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
APP = os.path.join(HERE, "app")

# Packages installed in the browser: compiled ones come from Pyodide, pure-Python ones from PyPI.
REQUIREMENTS = ["numpy", "scipy", "pandas", "statsmodels", "scikit-learn", "plotly", "openpyxl", "python-docx",
                "reportlab", "jinja2>=3.1.6", "matplotlib", "pyteomics", "psims", "lxml", "pillow"]
# Loaded only if the Pyodide release lists them (index.html checks pyodide-lock.json first): RDKit for structure
# drawings, in-silico fragmentation and transformation-product prediction; Biopython for sequences and trees.
OPTIONAL_REQUIREMENTS = ["rdkit", "biopython"]
# Pyodide release that stlite STLITE_VERSION loads (found in its bundled worker); update both together.
PYODIDE_INDEX = "https://cdn.jsdelivr.net/pyodide/v314.0.3/full/"


# stlite is served from this folder (not a CDN) so that Python's web worker belongs to the same site as the
# offline cache (sw.js); only then are Python and its packages stored for offline use.
STLITE_VERSION = "1.12.0"
STLITE_URL = f"https://registry.npmjs.org/@stlite/browser/-/browser-{STLITE_VERSION}.tgz"
STLITE_SHA512 = "N21uhOCpr2Ezq1RU3XPLkoBlSqFy71k/Z0ukFVv5t+vzkYaWl6/z7cKKK76KdTe2ZIUFpRV5c9smoV7f9hjSxQ=="
VENDOR = os.path.join(HERE, "vendor", "stlite")


def fetch_stlite(force=False):
    """Download @stlite/browser from the npm registry, check its checksum and unpack it (without source maps)."""
    marker = os.path.join(VENDOR, ".version")
    if not force and os.path.exists(marker) and open(marker).read() == STLITE_VERSION:
        return False
    data = urllib.request.urlopen(STLITE_URL, timeout=120).read()
    got = base64.b64encode(hashlib.sha512(data).digest()).decode()
    if got != STLITE_SHA512:
        sys.exit(f"Checksum mismatch for {STLITE_URL}; not using it.")
    if os.path.isdir(VENDOR):
        shutil.rmtree(VENDOR)
    with tarfile.open(fileobj=io.BytesIO(data)) as tar:
        for m in tar.getmembers():
            rel = m.name.split("/", 2)[-1] if m.name.startswith("package/build/") else None
            if not rel or not m.isfile() or rel.endswith(".map") or ".." in rel:
                continue
            out = os.path.join(VENDOR, rel)
            os.makedirs(os.path.dirname(out), exist_ok=True)
            with open(out, "wb") as fh:
                fh.write(tar.extractfile(m).read())
    with open(marker, "w") as fh:
        fh.write(STLITE_VERSION)
    return True


def copy_app():
    if os.path.isdir(APP):
        shutil.rmtree(APP)
    os.makedirs(APP)
    shutil.copy2(os.path.join(ROOT, "app.py"), APP)
    shutil.copytree(os.path.join(ROOT, "jilfema"), os.path.join(APP, "jilfema"),
                    ignore=shutil.ignore_patterns("__pycache__", "*.pyc", "peak_picker"))
    files = sorted(os.path.relpath(os.path.join(d, f), APP).replace(os.sep, "/")
                   for d, _, fs in os.walk(APP) for f in fs if f.endswith((".py", ".json", ".csv", ".png")))
    digest = hashlib.sha1()
    for f in files:
        with open(os.path.join(APP, f), "rb") as fh:
            digest.update(f.encode() + fh.read())
    manifest = {"version": digest.hexdigest()[:12], "entrypoint": "app.py", "files": files,
                "requirements": REQUIREMENTS, "optionalRequirements": OPTIONAL_REQUIREMENTS,
                "pyodideIndex": PYODIDE_INDEX}
    with open(os.path.join(HERE, "app.json"), "w") as fh:
        json.dump(manifest, fh, indent=1)
    return manifest


def bundled_pyodide_index():
    """The Pyodide address inside the vendored stlite (its web worker is embedded base64), or None."""
    import base64
    import glob
    import re
    for f in glob.glob(os.path.join(VENDOR, "*.js")):
        with open(f, encoding="utf-8", errors="replace") as fh:
            text = fh.read()
        for blob in re.findall(r"[A-Za-z0-9+/=]{20000,}", text):
            try:
                code = base64.b64decode(blob + "=" * (-len(blob) % 4)).decode("utf-8", "replace")
            except ValueError:
                continue
            m = re.search(r"https://cdn\.jsdelivr\.net/pyodide/v[^/]+/full/", code)
            if m:
                return m.group(0)
    return None


if __name__ == "__main__":
    if "--fetch-only" in sys.argv:  # used by start_windows_webassembly.bat on the first start
        print("Downloading the browser engine (stlite, about 28 MB, checksum checked)…" if fetch_stlite()
              else f"stlite {STLITE_VERSION} already present.")
        sys.exit(0)
    m = copy_app()
    print(f"Copied {len(m['files'])} files into {APP} (version {m['version']}).")
    if "--no-download" not in sys.argv:
        print("Downloaded stlite " + STLITE_VERSION if fetch_stlite("--force" in sys.argv)
              else f"stlite {STLITE_VERSION} already present.")
    found = bundled_pyodide_index()
    if found and found != PYODIDE_INDEX:
        print(f"WARNING: stlite loads {found} but PYODIDE_INDEX is {PYODIDE_INDEX}: update PYODIDE_INDEX.")
