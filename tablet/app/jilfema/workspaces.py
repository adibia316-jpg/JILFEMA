# Copyright (c) 2026 Adibia .U. Nathan. All rights reserved.
"""Named local projects and independent MS/ecotox table workspaces."""

import datetime as dt
import itertools
import json
import os
import re
import uuid
import zipfile
from pathlib import Path

_FALLBACK_NAMES = itertools.count(1)
_PREFERENCES = {
    "_access_ok",
    "ui_lang",
    "i18n_collect",
    "template",
    "export_format",
    "export_size",
    "export_scale",
    "export_w_cm",
    "export_h_cm",
    "export_dpi",
    "export_screen_dpi",
    "proj_autosave",
}


def root():
    return Path(
        os.environ.get(
            "JILFEMA_PROJECT_HOME", str(Path.home() / ".jilfema" / "projects")
        )
    )


def safe_name(name):
    text = "".join(c if c.isalnum() or c in " -_." else "_" for c in str(name)).strip(
        " ."
    )
    return text[:100] or "Project"


def valid_id(value):
    return isinstance(value, str) and re.fullmatch(r"[a-f0-9]{32}", value) is not None


def default_name():
    try:
        names = root() / ".names"
        names.mkdir(parents=True, exist_ok=True)
        number = 1
        while True:
            try:
                (names / str(number)).mkdir()
                return f"Project {number}"
            except FileExistsError:
                number += 1
    except OSError:
        return f"Project {next(_FALLBACK_NAMES)}"


def register(state):
    if not valid_id(state.get("project_id")):
        return
    directory = root() / ".registry"
    record = {
        "id": state["project_id"],
        "name": state.get("proj_name", "Project"),
        "folder": state["project_directory"],
        "updated": dt.datetime.now(dt.timezone.utc).isoformat(),
    }
    try:
        directory.mkdir(parents=True, exist_ok=True)
        path = directory / (state["project_id"] + ".json")
        temporary = path.with_suffix(".tmp")
        temporary.write_text(json.dumps(record), encoding="utf-8")
        os.replace(temporary, path)
    except OSError:
        pass  # Read-only/browser sessions can still download a project file.


def registry():
    records = {}
    for path in (root() / ".registry").glob("*.json"):
        try:
            record = json.loads(path.read_text(encoding="utf-8"))
            if valid_id(record.get("id")) and isinstance(record.get("folder"), str):
                records[record["id"]] = record
        except (OSError, ValueError, TypeError):
            continue
    return records


def ensure(state, name=None, folder=None):
    if not valid_id(state.get("project_id")):
        state["project_id"] = uuid.uuid4().hex
        state["proj_name"] = (
            str(name).strip() if name and str(name).strip() else default_name()
        )
    state.setdefault("proj_name", "Project")
    state.setdefault(
        "project_directory",
        str(root() / (safe_name(state["proj_name"]) + "-" + state["project_id"][:8])),
    )
    if folder:
        use_folder(state, folder)
    register(state)


def use_folder(state, folder):
    directory = Path(folder).expanduser()
    if not directory.is_absolute():
        raise ValueError(
            "Choose an absolute project folder on the computer running JILFEMA."
        )
    directory.mkdir(parents=True, exist_ok=True)
    state["project_directory"] = str(directory.resolve())
    register(state)


def autosave_file(state):
    return Path(state["project_directory"]) / (
        ".autosave-" + state["project_id"] + ".jilfema"
    )


def project_file(state):
    return Path(state["project_directory"]) / (
        safe_name(state["proj_name"]) + "-" + state["project_id"][:8] + ".jilfema"
    )


def save(state):
    from jilfema import project

    ensure(state)
    folder = Path(state["project_directory"])
    folder.mkdir(parents=True, exist_ok=True)
    path = project_file(state)
    temporary = path.with_suffix(".jilfema.tmp")
    try:
        temporary.write_bytes(project.build(state, state["proj_name"]))
        os.replace(temporary, path)
    finally:
        temporary.unlink(missing_ok=True)
    register(state)
    return path


def _snapshot(state):
    from jilfema import state as widgets

    types = dict(state.get("_jilfema_widget_types", {}))
    current_types = widgets._widget_types()
    types.update({k: v for k, v in current_types.items() if v is not None})
    skipped = {k for k, kind in types.items() if kind in widgets.SKIP_TYPES}
    skipped.update(state.get("_jilfema_transient_keys", []))
    return {
        k: v
        for k, v in state.items()
        if k not in skipped
        and k != "_project_sessions"
        and not str(k).startswith("os_")
        and not str(k).startswith("$$ID")
        and type(v).__name__ != "UploadedFile"
        and not (
            isinstance(v, list) and any(type(x).__name__ == "UploadedFile" for x in v)
        )
    }


def clear(state):
    sessions = state.get("_project_sessions", {})
    retained = {k: v for k, v in state.items() if k in _PREFERENCES}
    for key in list(state.keys()):
        del state[key]
    state.update(retained)
    state["_project_sessions"] = sessions
    state["_jilfema_kept_widgets"] = {
        k: v for k, v in retained.items() if k in _PREFERENCES
    }


def stash(state):
    from jilfema import project

    if valid_id(state.get("project_id")):
        saved = project.autosave(state, min_interval=0)
        if state.get("proj_autosave", True) and not saved and state.get("_autosave_error"):
            raise ValueError(
                "Save the current project's large data externally before switching: "
                + state["_autosave_error"]
            )
        state.setdefault("_project_sessions", {})[state["project_id"]] = _snapshot(
            state
        )


def new(state, name=None, folder=None):
    # Validate a requested destination before clearing the current workspace.
    if folder and not Path(folder).expanduser().is_absolute():
        raise ValueError("Choose an absolute project folder.")
    if folder:
        Path(folder).expanduser().mkdir(parents=True, exist_ok=True)
    stash(state)
    clear(state)
    ensure(state, name, folder)
    state["nav_page"] = "🏠 Data"


def recent(state):
    """Show only recoverable disk copies and other open sessions, newest first."""
    rows = []
    sessions = state.get("_project_sessions", {})
    for identity, record in registry().items():
        if identity == state["project_id"]:
            continue
        folder = Path(record["folder"])
        name = record.get("name", "Project")
        copies = [(folder / (safe_name(name) + "-" + identity[:8] + ".jilfema"), "saved"),
                  (folder / (".autosave-" + identity + ".jilfema"), "autosaved")]
        times = []
        for path, kind in copies:
            try:
                times.append((path.stat().st_mtime, kind))
            except OSError:
                continue
        if not times and identity not in sessions:
            continue
        stamp, kind = max(times, default=(0, "in memory"))
        when = dt.datetime.fromtimestamp(stamp).strftime("%Y-%m-%d %H:%M") if stamp else ""
        if identity in sessions:
            kind = "open session"
        rows.append((stamp, identity, f"{name} · {kind} {when}".strip()))
    return [(key, label) for _, key, label in sorted(rows, reverse=True)]


def open_saved(state, identity):
    from jilfema import project

    stash(state)
    cached = state.get("_project_sessions", {}).get(identity)
    if cached is not None:
        clear(state)
        state.update(cached)
        return
    record = registry().get(identity)
    if not record:
        raise ValueError("That saved project is no longer registered.")
    folder = Path(record["folder"])
    automatic = folder / (".autosave-" + identity + ".jilfema")
    manual = folder / (safe_name(record["name"]) + "-" + identity[:8] + project.SUFFIX)
    copies = sorted((p for p in (manual, automatic) if p.is_file()),
                    key=lambda p: p.stat().st_mtime_ns, reverse=True)
    for path in copies:
        try:
            parsed = project.read(path.read_bytes())
            if parsed["manifest"].get("project_id") != identity:
                raise ValueError("This copy belongs to a different project.")
            break
        except (OSError, ValueError, KeyError, TypeError, AttributeError, zipfile.BadZipFile):
            continue
    else:
        raise ValueError("No readable saved copy. Open an intact project file directly.")
    project.apply(state, parsed)
    kind = "manual save" if path == manual else "autosave"
    message = f"Opened {kind} from {parsed['manifest'].get('saved', 'unknown time')}."
    if path != copies[0]:
        message += " A newer copy could not be verified. Save a separate backup before editing."
        state["proj_autosave"] = False
    state["_proj_msg"] = ("warning" if path != copies[0] else "success", message)


def loaded_identity(state, manifest):
    identity = manifest.get("project_id")
    state["project_id"] = identity if valid_id(identity) else uuid.uuid4().hex
    state["proj_name"] = manifest.get("name") or "Recovered project"
    known = registry().get(state["project_id"])
    # Never trust a folder path embedded in an uploaded archive as a write destination.
    state["project_directory"] = (
        known["folder"]
        if known
        else str(
            root() / (safe_name(state["proj_name"]) + "-" + state["project_id"][:8])
        )
    )


def scope(page):
    if page == "🧬 MS identification":
        return "ms"
    if page == "🐟 Ecotoxicology":
        return "ecotox"
    return "general"


def switch_data(state, page):
    current = scope(page)
    previous = state.get("workspace_scope", current)
    tables = state.setdefault("workspace_inputs", {})
    if previous != current:
        tables[previous] = {
            key: state[key]
            for key in (
                "df",
                "data_name",
                "load_report",
                "upload_id",
                "_ec_excel_upload",
            )
            if key in state
        }
        if current in tables:
            for key in (
                "df",
                "data_name",
                "load_report",
                "upload_id",
                "_ec_excel_upload",
            ):
                state.pop(key, None)
            state.update(tables[current])
    state["workspace_scope"] = current


def browse_folder(initial=""):
    """Run the native Windows picker in a separate process; text paths remain the fallback."""
    import subprocess
    import sys

    if sys.platform != "win32":
        raise ValueError(
            "Enter an absolute folder path on the computer running JILFEMA."
        )
    code = (
        "import sys, tkinter as tk; from tkinter import filedialog; "
        "root=tk.Tk(); root.withdraw(); root.attributes('-topmost',True); "
        "value=filedialog.askdirectory(title='JILFEMA project folder',initialdir=sys.argv[1] or None); "
        "print(value); root.destroy()"
    )
    try:
        result = subprocess.run(
            [sys.executable, "-c", code, str(initial)],
            capture_output=True,
            text=True,
            encoding="utf-8",
            timeout=45,
            env={**os.environ, "PYTHONIOENCODING": "utf-8"},
        )
    except (OSError, subprocess.TimeoutExpired) as exc:
        raise ValueError(
            "Folder picker unavailable. Enter the folder path instead."
        ) from exc
    if result.returncode:
        raise ValueError("Folder picker unavailable. Enter the folder path instead.")
    return result.stdout.strip()
