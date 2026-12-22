"""Keep the settings of every page when you switch to another page and back.

Streamlit forgets the value of a widget (selected function, RT, m/z, tolerances, chosen columns…) as soon as its
page is not shown. Data and results kept in session state (loaded MS files, fitted models, predictions) survive
anyway; this module also keeps the widget values: at the end of each run the values of the widgets on screen are
copied to a store, and at the start of each run the values of widgets that are not on screen are put back, so they
are there again when you return to the page. Buttons, file uploads, editable tables and chart/table selections are
not kept (they cannot be set from code).
"""

import datetime as _dt
import os

import streamlit as st

STORE = "_jilfema_kept_widgets"
PAGE_OF = "_jilfema_key_page"
SIDEBAR_KEYS = {"nav_workflow", "nav_page", "template", "export_format", "export_scale", "export_screen_dpi", "proj_name", "proj_autosave"}
KEEP_TYPES = {"bool_value", "int_value", "double_value", "string_value", "string_array_value",
              "double_array_value", "int_array_value"}
SKIP_TYPES = {"trigger_value", "file_uploader_state_value", "json_value", "arrow_value", "bytes_value"}
_SIMPLE = (str, int, float, bool, _dt.date, _dt.time, _dt.datetime)


_RUNTIME_ONLY = frozenset({
    "qb_revision", "qb_result_revision", "qb_restored", "qb_reported", "qb_content_check",
    "qb_content_check_time", "qb_pk_key", "qb_sources", "nt_pls_signature", "nt_fs_signature",
})


def _skip_key(key):
    return key in _RUNTIME_ONLY or str(key).startswith("os_")


def portable(settings):
    """Only analysis controls belong in a shared archive or template."""
    prefixes = ("dr_", "nc_", "gc_", "gg_", "et_", "ec_", "ecwb_", "nt_", "ms_", "qb_",
                "ep_", "pp_", "wq_", "mu_", "sp_", "cal_", "qc_", "ht_", "doe_", "reg_",
                "mv_", "rep_", "seq_", "plot_", "chart_", "gal_", "tp_", "kin_", "surv_",
                "pt_", "mi_", "moa_", "tb_", "qa_", "rq_", "msu_", "nav_", "export_", "cf_")
    private = ("password", "token", "secret", "api_key", "apikey", "credential", "folder",
               "path", "directory", "server", "url", "online", "endpoint_url")
    return {k: v for k, v in settings.items()
            if isinstance(k, str) and k.startswith(prefixes) and not _skip_key(k)
            and not any(word in k.lower() for word in private)}


def _simple(v):
    if isinstance(v, _SIMPLE) or v is None:
        return True
    if isinstance(v, (list, tuple)):
        return all(isinstance(x, _SIMPLE) for x in v)
    return False


def _widget_types():
    """{user key: value type} of the widgets registered in this run (Streamlit internals; {} if unavailable)."""
    try:
        from streamlit.runtime.state.session_state_proxy import get_session_state
        state = get_session_state()._state
        meta = state._new_widget_state.widget_metadata
        mapper = getattr(state, "_key_id_mapper", None)  # newer Streamlit; older ones keep a plain dict
        mapping = mapper._key_id_mapping if mapper is not None else state._key_id_mapping
        return {k: meta[wid].value_type for k, wid in mapping.items() if wid in meta}
    except Exception:  # noqa: BLE001 - internals differ between versions: then simply nothing is kept
        return {}


ENABLED = os.environ.get("JILFEMA_KEEP_SETTINGS", "1") != "0"


def restore():
    """Call first in every run: put back the kept values of widgets that are not on screen."""
    if not ENABLED:
        return
    ss = st.session_state
    for k, v in ss.get(STORE, {}).items():
        if _skip_key(k):
            continue
        if k not in ss:
            try:
                ss[k] = v
            except Exception:  # noqa: BLE001
                pass


def remember():
    """Call last in every run: store the values of the widgets on screen."""
    if not ENABLED:
        return
    ss = st.session_state
    store = ss.setdefault(STORE, {})
    pages = ss.setdefault(PAGE_OF, {})
    page = ss.get("current_page", "")
    # Keep safe analysis controls even when a Streamlit release changes metadata internals.
    analysis_prefixes = ("ms_", "qb_", "dr_", "et_", "gg_", "gc_", "nc_", "ecwb_", "nt_")
    types = ss.setdefault("_jilfema_widget_types", {})
    types.update({k: v for k, v in _widget_types().items() if v is not None})
    for key in list(ss.keys()):
        if not _skip_key(key) and key not in ss.get("_jilfema_transient_keys", []) and types.get(key) not in SKIP_TYPES and str(key).startswith(analysis_prefixes) and _simple(ss[key]):
            store[key] = ss[key]
    for k in list(store):
        if _skip_key(k):
            store.pop(k, None)
            pages.pop(k, None)
    for k, vtype in types.items():
        if _skip_key(k):
            continue
        if k in ss.get("_jilfema_transient_keys", []) or vtype in SKIP_TYPES or vtype not in KEEP_TYPES or k not in ss:
            continue
        v = ss[k]
        if _simple(v):
            store[k] = v
            if k not in SIDEBAR_KEYS and k not in pages:
                pages[k] = page  # the page where the setting was first used (for analysis templates)
        else:
            store.pop(k, None)
