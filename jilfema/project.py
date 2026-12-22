"""Projects: save the whole session (data, page settings, report contents, activity log, loaded sequences) in one
.jilfema file and open it again later or on another computer.

A project file is a zip of JSON files only; opening one never runs code (no pickle), checks the file names and limits
the unpacked size. Results that take seconds to recompute (fitted models, trees) and large raw MS files are not
stored: the settings are, so the results come back when the page is opened; MS files are listed by name to reload.
"""

import hashlib
import datetime as dt
import io
import json
import os
import time
import zipfile

import pandas as pd

from jilfema.state import portable

FORMAT = 3
SUFFIX = ".jilfema"
MEMBERS = {"manifest.json", "data.json", "settings.json", "report.json", "log.json", "sequences.json", "quant.npz"}
BINARY = {"quant.npz"}
MAX_UNPACKED = 1_000_000_000  # 1 GB
PROPERTY_TABLES = ("ep_base", "pp_base", "pp_table")
STORE = "_jilfema_kept_widgets"
PAGE_OF = "_jilfema_key_page"
# session values saved besides the kept widget settings (all plain text/numbers)
EXTRA_KEYS = ["nav_page", "data_name", "rep_title", "rep_author", "rep_project", "rep_summary", "help_chat",
              "help_chat_ctx", "workspace_scope", "ecotox_exclusion_records", "ec_workbook", "validation_method_keys", "ms_uncertainty_inputs", "mv_worksheet_records", "compound_review_notes", "compound_evidence_records", "batch_review_records", "bibliography_records", "ep_epi_records", "ep_chart_labels", "tb_records", "ec_extra_records", "ec_source_records", "ep_endpoint_choices", "moa_records", "seq_source_metadata", "seq_online_reference_fasta", "seq_online_reference_metadata"]


# ------------------------------------------------------------------------------------------------ encoding
def _enc(v):
    if isinstance(v, dt.datetime):
        return {"__datetime__": v.isoformat()}
    if isinstance(v, dt.date):
        return {"__date__": v.isoformat()}
    if isinstance(v, dt.time):
        return {"__time__": v.isoformat()}
    if isinstance(v, tuple):
        return [_enc(x) for x in v]
    if isinstance(v, list):
        return [_enc(x) for x in v]
    if isinstance(v, dict):
        return {str(k): _enc(x) for k, x in v.items()}
    if isinstance(v, (str, int, float, bool)) or v is None:
        return v
    return None  # anything else is not saved


def _dec(v):
    if isinstance(v, dict):
        if "__datetime__" in v:
            return dt.datetime.fromisoformat(v["__datetime__"])
        if "__date__" in v:
            return dt.date.fromisoformat(v["__date__"])
        if "__time__" in v:
            return dt.time.fromisoformat(v["__time__"])
        return {k: _dec(x) for k, x in v.items()}
    if isinstance(v, list):
        return [_dec(x) for x in v]
    return v


def df_to_json(df):
    d = df.copy()
    d.columns = [str(c) for c in d.columns]
    if d.columns.duplicated().any() or not d.index.is_unique:
        d = d.reset_index(drop=not d.index.is_unique)
        d.columns = [f"{c}" if not dup else f"{c}.{i}" for i, (c, dup) in
                     enumerate(zip(d.columns, d.columns.duplicated()))]
    # Pandas JSON uses decimal rounding; preserve the exact binary values separately.
    floats={str(c):[None if pd.isna(v) else float(v).hex() for v in d[c]]
            for c in d if pd.api.types.is_float_dtype(d[c].dtype)}
    payload={"table":d.to_json(orient="table",date_format="iso",date_unit="ns",default_handler=str),
             "dtypes":{str(c):str(t) for c,t in d.dtypes.items()},"float_values":floats}
    if pd.api.types.is_float_dtype(d.index.dtype):
        payload["float_index"]={"dtype":str(d.index.dtype),
                                "values":[None if pd.isna(v) else float(v).hex() for v in d.index]}
    return json.dumps(payload)


def df_from_json(text):
    obj = json.loads(text)
    d = pd.read_json(io.StringIO(obj["table"]), orient="table")
    for c, t in obj.get("dtypes", {}).items():  # exact types back (e.g. date resolution)
        if c in d.columns and str(d[c].dtype) != t and t.startswith(("datetime64", "int", "float", "bool")):
            try:
                d[c] = d[c].astype(t)
            except (TypeError, ValueError):
                pass
    for column,values in obj.get("float_values",{}).items():
        if column not in d or len(values)!=len(d):
            raise ValueError("Invalid saved floating-point column.")
        decoded=[None if value is None else float.fromhex(value) for value in values]
        dtype=obj.get("dtypes",{}).get(column,"float64")
        d[column]=pd.Series(decoded,index=d.index,dtype=dtype)
    index=obj.get("float_index")
    if index is not None:
        if len(index["values"])!=len(d):
            raise ValueError("Invalid saved floating-point index.")
        d.index=pd.Index([None if v is None else float.fromhex(v) for v in index["values"]],
                          dtype=index["dtype"],name=d.index.name)
    return d


def _member_digest(archive, name):
    digest = hashlib.sha256()
    with archive.open(name) as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def runtime_versions():
    from importlib.metadata import PackageNotFoundError, version
    import platform
    versions = {"Python": platform.python_version(), "Platform": platform.platform()}
    for name in ("streamlit", "pandas", "numpy", "scipy", "statsmodels", "scikit-learn", "plotly", "rdkit", "pyteomics", "kaleido"):
        try:
            versions[name] = version(name)
        except PackageNotFoundError:
            versions[name] = "Not installed"
    return versions


# ------------------------------------------------------------------------------------------------ build
def build(S, name="project"):
    """Bytes of a .jilfema file from a session-state mapping S."""
    from jilfema import __version__, activity
    buf = io.BytesIO()
    df = S.get("df")
    with zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED) as z:
        manifest = {"format": FORMAT, "jilfema": __version__, "name": name, "project_id": S.get("project_id"),
                    "saved": dt.datetime.now().isoformat(timespec="seconds"),
                    "data": None if df is None else {"name": S.get("data_name", ""), "rows": int(df.shape[0]),
                                                     "columns": int(df.shape[1]),
                                                     "sha256": activity.fingerprint(df)},
                    "ms_files": sorted(map(str, S.get("ms_runs", {}) or {}))}
        if df is not None:
            z.writestr("data.json", df_to_json(df))
        from jilfema.review import dossier
        loaded_evidence=dossier(S,include_ms=False)
        saved_extra={k:_enc(S.get(k)) for k in EXTRA_KEYS if k in S}
        if not loaded_evidence.empty:
            saved_extra['compound_evidence_records']=_enc(loaded_evidence.astype(object).where(pd.notna(loaded_evidence),None).to_dict('records'))
        saved_extra["property_workspace_tables"]={k:df_to_json(S[k]) for k in PROPERTY_TABLES if isinstance(S.get(k),pd.DataFrame)}
        saved_extra["workspace_inputs"] = {
            scope: {"data": df_to_json(item["df"]) if isinstance(item.get("df"), pd.DataFrame) else None,
                    "name": str(item.get("data_name", ""))}
            for scope, item in S.get("workspace_inputs", {}).items()
            if scope != S.get("workspace_scope")
        }
        kept = portable(S.get(STORE, {}))
        settings = {"kept": _enc(kept), "pages": {k: v for k, v in S.get(PAGE_OF, {}).items() if k in kept},
                    "extra": saved_extra}
        z.writestr("settings.json", json.dumps(settings))
        items = []
        for it in S.get("report_items", []):
            d = it["data"]
            if it["kind"] == "table":
                d = df_to_json(d)
            items.append({**{k: it.get(k) for k in ("id", "kind", "title", "note", "module", "added", "batch_revision")}, "data": d})
        z.writestr("report.json", json.dumps(items))
        z.writestr("log.json", json.dumps(S.get(activity.KEY, [])))
        seqs = {k: [list(r) for r in S[k]] for k in ("seq_records", "seq_aln") if S.get(k)}
        if seqs:
            z.writestr("sequences.json", json.dumps(seqs))
        if S.get("qb_xics"):  # a processed quantitation batch: reopens without the raw files
            from jilfema.ms import quant
            z.writestr("quant.npz", quant.batch_to_bytes(S))
        manifest["runtime_versions"] = runtime_versions()
        manifest["payload_sha256"] = {name: _member_digest(z, name) for name in z.namelist()}
        z.writestr("manifest.json", json.dumps(manifest, indent=1))
        if sum(item.file_size for item in z.infolist()) > MAX_UNPACKED:
            raise ValueError("The project exceeds the 1 GB unpacked archive limit. Export large tables to local CSV and keep raw acquisitions in linked local folders.")
    return buf.getvalue()


# ------------------------------------------------------------------------------------------------ open
def read(data):
    """Parse a .jilfema file (bytes) into a dict, with safety checks. Raises ValueError for a bad file."""
    try:
        z = zipfile.ZipFile(io.BytesIO(data))
    except zipfile.BadZipFile:
        raise ValueError("This is not a JILFEMA project file.") from None
    names = set(z.namelist())
    if len(names) != len(z.namelist()):
        raise ValueError("Project contains duplicate archive entries.")
    if "manifest.json" not in names or not names <= MEMBERS:
        raise ValueError("This is not a JILFEMA project file (unexpected contents).")
    if sum(i.file_size for i in z.infolist()) > MAX_UNPACKED:
        raise ValueError("The project file is too large to open (more than 1 GB unpacked).")
    man = json.loads(z.read("manifest.json").decode("utf-8"))
    integrity = man.get("payload_sha256")
    if int(man.get("format", 0)) >= 3 and integrity is None:
        raise ValueError("Project format 3 requires a payload checksum inventory.")
    if integrity is not None:
        if not isinstance(integrity, dict) or set(integrity) != names - {"manifest.json"}:
            raise ValueError("Project integrity inventory does not match the saved payload.")
        if any(_member_digest(z, name) != expected for name, expected in integrity.items()):
            raise ValueError("Project payload checksum failed; restore an intact saved copy.")
    out = {n.split(".")[0]: z.read(n).decode("utf-8") for n in names if n not in BINARY}
    binary = {n: z.read(n) for n in names & BINARY}
    z.close()
    if int(man.get("format", 0)) > FORMAT:
        raise ValueError("This project was saved by a newer JILFEMA; update JILFEMA to open it.")
    res = {"manifest": man,
           "integrity": "Payload checksums verified" if integrity is not None else "Legacy project: no payload checksums",
           "df": df_from_json(out["data"]) if "data" in out else None,
           "settings": _dec(json.loads(out.get("settings", "{}"))),
           "report": json.loads(out.get("report", "[]")),
           "log": json.loads(out.get("log", "[]")),
           "sequences": json.loads(out.get("sequences", "{}")),
           "quant": None}
    workspace_tables=res['settings'].get('extra',{}).get('property_workspace_tables',{})
    if not isinstance(workspace_tables,dict):raise ValueError('Invalid property workspace tables in project.')
    try:
        res['property_tables']={k:df_from_json(v) for k,v in workspace_tables.items() if k in PROPERTY_TABLES}
    except (ValueError,TypeError,KeyError) as exc:
        raise ValueError('Invalid saved property workspace table.') from exc
    res["workspace_inputs"] = {}
    saved_inputs = res["settings"].get("extra", {}).get("workspace_inputs", {})
    if not isinstance(saved_inputs, dict):
        raise ValueError("Invalid saved section inputs in project.")
    try:
        for scope, item in saved_inputs.items():
            if scope in ("ms", "ecotox", "general"):
                if not isinstance(item, dict):
                    raise ValueError("Invalid section input table.")
                res["workspace_inputs"][scope] = {"data_name": item.get("name", "")}
                if item.get("data") is not None:
                    res["workspace_inputs"][scope]["df"] = df_from_json(item["data"])
    except (ValueError, TypeError, KeyError, AttributeError) as exc:
        raise ValueError("Invalid saved section input table.") from exc
    if "quant.npz" in binary:
        from jilfema.ms import quant
        try:
            res["quant"] = quant.batch_from_bytes(binary["quant.npz"])
        except Exception as e:  # noqa: BLE001
            raise ValueError(f"The quantitation batch in this project cannot be read ({e}).") from e
    settings = res["settings"]
    settings["kept"] = portable(settings.get("kept", {}))
    settings["pages"] = {k: v for k, v in settings.get("pages", {}).items() if k in settings["kept"]}
    settings["extra"] = {k: v for k, v in settings.get("extra", {}).items() if k in EXTRA_KEYS}
    for it in res["report"]:
        if it["kind"] == "table":
            it["data"] = df_from_json(it["data"])
    return res


def apply(S, proj):
    """Put an opened project into the session-state mapping S (replacing the current session's work)."""
    from jilfema import activity, workspaces
    workspaces.stash(S)
    workspaces.clear(S)
    for key in PROPERTY_TABLES+('property_workspace_tables',):
        S.pop(key,None)
    # Isolate source-choice widgets from the session being replaced.
    S["ep_endpoint_choice_version"]=int(S.get("ep_endpoint_choice_version",0))+1
    S["bib_version"]=int(S.get("bib_version",0))+1
    for k in (STORE, "bibliography_records", "report_items", "built", "mi_result", "seq_tree_result", "seq_ident", "_help_memory",
              "seq_source_metadata", "seq_online_reference_fasta", "seq_online_reference_metadata", "seq_records", "seq_aln",
              "ep_epi_records", "ep_epi_toxicity", "ep_epi_errors", "ep_chart_labels",
              "ec_extra_records", "ec_source_records", "ep_endpoint_choices", "ep_compact_table", "ep_compact_selected", "ep_endpoint_table", "moa_records", "moa_table", "tb_client", "tb_connection", "tb_matches", "tb_records", "tb_calculators", "tb_models", "tb_positions", "tb_endpoints", "tb_errors", "tb_retrieval_errors"):
        if k in S:
            del S[k]
    for key in list(S.keys()):
        if str(key).startswith(("mv_editor_", "mv_upload", "dossier_", "rq_", "msu_", "nested_", "ecwb_", "_ec_")) or key in ("ec_workbook", "validation_method_keys", "ms_uncertainty_inputs", "mv_worksheet_records", "compound_review_notes", "compound_evidence_records", "batch_review_records"):
            del S[key]
    S["mv_revision"] = int(S.get("mv_revision", 0))+1
    kept = proj["settings"].get("kept", {})
    S[STORE] = dict(kept)
    S[PAGE_OF] = dict(proj["settings"].get("pages", {}))
    for k, v in kept.items():
        try:
            S[k] = v
        except Exception:  # noqa: BLE001 - a widget that cannot be set from code
            pass
    for k, v in proj["settings"].get("extra", {}).items():
        if k in EXTRA_KEYS:
            S[k] = v
    S.update(proj.get("property_tables",{}))
    S["workspace_inputs"] = proj.get("workspace_inputs", {})
    workspaces.loaded_identity(S, proj["manifest"])
    if proj["df"] is not None:
        S["df"] = proj["df"]
        S["data_name"] = (proj["manifest"].get("data") or {}).get("name", "project data")
    elif "df" in S:
        del S["df"]
    S["data_version"] = S.get("data_version", 0) + 1
    S["report_items"] = proj["report"]
    for k, recs in proj["sequences"].items():
        S[k] = [tuple(r) for r in recs]
    for k in [k for k in list(S.keys()) if str(k).startswith("qb_")]:
        if k not in kept:
            del S[k]
    if proj.get("quant"):
        S.update(proj["quant"])
        S["qb_restored"] = True
    S[activity.KEY] = list(proj["log"])
    man = proj["manifest"]
    activity.log("Project opened", f"{man.get('name', '')} (saved {man.get('saved', '')} with JILFEMA "
                                   f"{man.get('jilfema', '?')})", S=S)
    if man.get("data"):
        now = activity.fingerprint(S.get("df"))
        same = now == man["data"].get("sha256")
        activity.log("Data checked", "data identical to when the project was saved" if same else
                     "WARNING: data differ from the checksum stored in the project", S=S)


# ------------------------------------------------------------------------------------------------ autosave
def autosave_path():
    return os.path.join(os.path.expanduser("~"), ".jilfema", "autosave" + SUFFIX)


def autosave(S, min_interval=30):
    """Save the session to ~/.jilfema/autosave.jilfema when something changed (at most every min_interval s)."""
    from jilfema.activity import fingerprint
    if not S.get("proj_autosave", True):
        return False
    from jilfema.ms.quant import BATCH_TABLES
    batch_changes = [
        S.get("qb_content_check"), S.get("qb_content_check_time"), S.get("qb_errors"),
        S.get("qb_revision"), S.get("qb_rt_reviews"), sorted((S.get("qb_override") or {}).items()),
        sorted(S.get("qb_excl") or ()), S.get("qb_percmp"), S.get("qb_int_audit"),
        {k: fingerprint(S[k]) for k in BATCH_TABLES if isinstance(S.get(k), pd.DataFrame)},
    ]
    report_changes = [(item.get("id"), item.get("title"), item.get("note"), item.get("added"),
                       item.get("batch_revision"), fingerprint(item["data"]) if item.get("kind") == "table"
                       else hashlib.sha256(str(item.get("data", "")).encode()).hexdigest())
                      for item in S.get("report_items", [])]
    property_versions={k:fingerprint(S[k]) for k in PROPERTY_TABLES if isinstance(S.get(k),pd.DataFrame)}
    workspace_versions = {name: fingerprint(item.get("df")) for name, item in S.get("workspace_inputs", {}).items() if isinstance(item.get("df"), pd.DataFrame)}
    sig = json.dumps([workspace_versions, S.get("project_id"), S.get("project_directory"), S.get("proj_name"), property_versions,S.get("data_version", 0), report_changes, batch_changes, _enc(portable(S.get(STORE, {}))),
                      len(S.get("activity_log", [])), _enc({k:S[k] for k in EXTRA_KEYS if k in S})], default=str)
    sig = hashlib.sha256(sig.encode()).hexdigest()
    S["_autosave_pending"] = sig != S.get("_autosave_sig")
    if not S["_autosave_pending"] or time.time() - S.get("_autosave_t", 0) < min_interval:
        return False
    # Opening an empty workspace should not displace a real project in Resume.
    records = ("report_items", "qb_xics", "seq_records", "seq_aln", "ec_workbook", "mv_worksheet_records",
               "compound_review_notes", "compound_evidence_records", "batch_review_records", "ec_source_records",
               "ep_epi_records", "tb_records", "moa_records", "bibliography_records", "ecotox_exclusion_records")
    if not workspace_versions and not property_versions and S.get("df") is None and not any(S.get(k) for k in records):
        S["_autosave_pending"] = False
        return False
    from jilfema import workspaces
    path = str(workspaces.autosave_file(S)) if workspaces.valid_id(S.get("project_id")) else autosave_path()
    tmp = path + ".tmp"
    try:
        os.makedirs(os.path.dirname(path), exist_ok=True)
        with open(tmp, "wb") as fh:
            fh.write(build(S, S.get("proj_name") or "autosave"))
        os.replace(tmp, path)
        S["_autosave_sig"], S["_autosave_t"] = sig, time.time()
        S["_autosave_pending"] = False
        S.pop("_autosave_error", None)
        return True
    except (OSError, ValueError) as exc:
        S["_autosave_error"] = str(exc)
        try:
            os.unlink(tmp)
        except OSError:
            pass
        return False
