"""Checking for a new version of JILFEMA and updating the zip (source) version in place.

Off by default (⚙️ Settings → Online services). The check reads the latest release of the JILFEMA repository
(GitHub releases API, or another address given in the settings) and compares its version tag with this one. Only
the version number is asked for; nothing about the user is sent.

Updating (zip version only; the desktop app is updated by installing the new installer, the WebAssembly version
by replacing its folder): the release zip is downloaded over HTTPS from the approved sites, its SHA-256 checksum is
compared with the one published with the release (a 'SHA256: …' line in the release notes or a .sha256 file), the
current program folder is copied to ~/.jilfema/backup/<version> first, and the new files are written over the old
ones (the user's data, projects, libraries and settings live in ~/.jilfema and are not touched). Restart JILFEMA
afterwards. 'Undo' copies the backup back.
"""

import hashlib
import json
import os
import re
import shutil
import sys
import tempfile
import zipfile

from jilfema import __version__, online, security

DEFAULT_URL = "https://api.github.com/repos/umoroye7-a11y/chemstat/releases/latest"
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BACKUP = os.path.join(security.HOME, "backup")
KEEP = {".git", "__pycache__", "tablet/vendor"}


def parse_version(v):
    nums = re.findall(r"\d+", str(v))
    return tuple(int(x) for x in nums[:4]) or (0,)


def newer(a, b):
    """True when version a is newer than b."""
    return parse_version(a) > parse_version(b)


def can_update_in_place():
    """Only the zip / source version (not the desktop app, the WebAssembly version or a git checkout)."""
    from jilfema.platform import IS_BROWSER
    return not (IS_BROWSER or getattr(sys, "frozen", False) or os.path.isdir(os.path.join(ROOT, ".git")))


def check(url=None, opener=None):
    """Latest release: dict(version, newer, notes, zip_url, sha256, page) — needs 'updates' switched on."""
    url = url or online.settings().get("update_url") or DEFAULT_URL
    js = online.fetch(url, what="updates", cache_days=0, opener=opener)
    tag = js.get("tag_name") or js.get("version") or ""
    notes = js.get("body") or js.get("notes") or ""
    assets = js.get("assets") or []
    zip_url = next((a.get("browser_download_url") for a in assets if str(a.get("name", "")).lower().endswith(".zip")
                    and "desktop" not in str(a.get("name", "")).lower()), js.get("zip_url") or "")
    sha = ""
    m = re.search(r"sha-?256[:\s]+([0-9a-f]{64})", notes, re.I)
    if m:
        sha = m.group(1).lower()
    sha_url = next((a.get("browser_download_url") for a in assets if str(a.get("name", "")).endswith(".sha256")), "")
    return {"version": tag, "newer": newer(tag, __version__), "notes": notes, "zip_url": zip_url, "sha256": sha,
            "sha256_url": sha_url, "page": js.get("html_url", "")}


def _members_ok(z):
    for n in z.namelist():
        if n.startswith("/") or ".." in n.split("/") or ":" in n:
            raise security.DownloadRefused(f"Unsafe path in the update: {n}")


def _top(z):
    """The single top folder of the zip (e.g. JILFEMA/) or ''."""
    tops = {n.split("/", 1)[0] for n in z.namelist() if n.strip("/")}
    return tops.pop() + "/" if len(tops) == 1 and any("/" in n for n in z.namelist()) else ""


def install(zip_path, expected_sha256, root=ROOT, version=__version__):
    """Check the zip's checksum, back up root, and copy the new files over it. Returns the backup folder."""
    h = hashlib.sha256()
    with open(zip_path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    if not expected_sha256 or h.hexdigest() != expected_sha256.lower():
        raise security.DownloadRefused("The update's checksum does not match the published one; nothing changed.")
    with zipfile.ZipFile(zip_path) as z:
        _members_ok(z)
        if not any(n.endswith("jilfema/__init__.py") for n in z.namelist()):
            raise security.DownloadRefused("This zip is not a JILFEMA release.")
        stage = tempfile.mkdtemp(prefix="jilfema_update_")
        z.extractall(stage)
        src = os.path.join(stage, _top(z))
    backup = os.path.join(BACKUP, f"{version}")
    if os.path.exists(backup):
        shutil.rmtree(backup)
    shutil.copytree(root, backup, ignore=shutil.ignore_patterns("__pycache__", ".git"))
    for dirpath, _dirs, files in os.walk(src):
        rel = os.path.relpath(dirpath, src)
        if any(rel == k or rel.startswith(k + os.sep) for k in KEEP):
            continue
        os.makedirs(os.path.join(root, rel), exist_ok=True)
        for f in files:
            shutil.copy2(os.path.join(dirpath, f), os.path.join(root, rel, f))
    shutil.rmtree(stage, ignore_errors=True)
    security.log("update-installed", version_from=version, backup=backup, sha256=h.hexdigest())
    with open(os.path.join(backup, "BACKUP.json"), "w", encoding="utf-8") as fh:
        json.dump({"version": version}, fh)
    return backup


def update(info, progress=None):
    """Download the release zip of check() and install it."""
    if not can_update_in_place():
        raise RuntimeError("This copy cannot update itself (desktop app, WebAssembly version or a git checkout): "
                           "download the new version from the release page instead.")
    if not info.get("zip_url"):
        raise RuntimeError("The release has no zip file.")
    folder = tempfile.mkdtemp(prefix="jilfema_dl_")
    sha = info.get("sha256")
    if not sha and info.get("sha256_url"):
        p, _ = security.download(info["sha256_url"], folder, allowed_ext=(".sha256",), max_bytes=4096)
        with open(p, encoding="utf-8") as fh:
            sha = fh.read().split()[0].strip().lower()
    if not sha:
        raise security.DownloadRefused("The release publishes no SHA-256 checksum, so it is not installed.")
    path, _ = security.download(info["zip_url"], folder, progress=progress, allowed_ext=(".zip",),
                                max_bytes=2 * 1024 ** 3)
    return install(path, sha)


def backups():
    try:
        return sorted(os.listdir(BACKUP))
    except OSError:
        return []


def restore(version, root=ROOT):
    src = os.path.join(BACKUP, version)
    if not os.path.isdir(src):
        raise FileNotFoundError(version)
    for dirpath, _dirs, files in os.walk(src):
        rel = os.path.relpath(dirpath, src)
        os.makedirs(os.path.join(root, rel), exist_ok=True)
        for f in files:
            if f != "BACKUP.json":
                shutil.copy2(os.path.join(dirpath, f), os.path.join(root, rel, f))
    security.log("update-restored", version=version)
