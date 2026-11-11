"""Activity log: what was done, when, on which page and with which data (SHA-256 checksum), kept for the session and
saved with the project. It records data loaded or changed, pages opened, items added to the report, files downloaded,
projects saved or opened, and the software versions. It supports traceability (GLP, ISO/IEC 17025); it is not a
tamper-proof audit trail."""

import datetime as dt
import hashlib
import platform
import sys

import pandas as pd
import streamlit as st

KEY = "activity_log"
LIMIT = 5000


def entries(S=None):
    S = st.session_state if S is None else S
    if KEY not in S:
        S[KEY] = []
    return S[KEY]


def enabled(S=None):
    """Logging can be switched off in the sidebar (⚙️ Activity log); on by default."""
    S = st.session_state if S is None else S
    return bool(S.get("activity_on", True))


def log(action, detail="", page=None, S=None):
    S = st.session_state if S is None else S
    if not enabled(S):
        return
    e = {"Time": dt.datetime.now().strftime("%Y-%m-%d %H:%M:%S"),
         "Page": page if page is not None else S.get("current_page", ""), "Action": action, "Detail": str(detail)}
    log_ = entries(S)
    log_.append(e)
    del log_[:-LIMIT]


def fingerprint(df):
    """SHA-256 of the table's content (as CSV), so a report can be tied to the exact data used."""
    if df is None:
        return ""
    if df.size > 5_000_000:  # very large tables: hash of pandas' row hashes (fast)
        h = pd.util.hash_pandas_object(df, index=True).to_numpy().tobytes()
    else:
        h = df.to_csv(index=False).encode("utf-8")
    return hashlib.sha256(h).hexdigest()


def versions():
    from jilfema import __version__
    out = {"JILFEMA": __version__, "Python": sys.version.split()[0], "System": platform.platform(terse=True)}
    for mod in ("numpy", "scipy", "pandas", "statsmodels", "sklearn", "streamlit", "plotly", "Bio", "rdkit"):
        try:
            m = __import__(mod)
            out[{"sklearn": "scikit-learn", "Bio": "Biopython", "rdkit": "RDKit"}.get(mod, mod)] = m.__version__
        except Exception:  # noqa: BLE001 - optional package
            pass
    return out


def track():
    """Call at the end of every run: logs data changes and page changes once."""
    S = st.session_state
    if not enabled(S):
        return
    if not S.get("_log_started"):
        S["_log_started"] = True
        log("Session started", "; ".join(f"{k} {v}" for k, v in versions().items()), page="")
    page = S.get("current_page", "")
    if S.get("_log_page") != page:
        S["_log_page"] = page
        log("Opened page", page)
    ver = S.get("data_version", 0)
    df = S.get("df")
    if df is not None and S.get("_log_data_version") != ver:
        S["_log_data_version"] = ver
        log("Data in use", f"{S.get('data_name', '')} — {df.shape[0]} rows × {df.shape[1]} columns — "
                           f"SHA-256 {fingerprint(df)}")


def table():
    return pd.DataFrame(entries(), columns=["Time", "Page", "Action", "Detail"])
