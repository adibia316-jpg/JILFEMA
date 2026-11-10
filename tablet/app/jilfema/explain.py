"""Explain a result: a table or chart turned into plain words — with JILFEMA AI when it is set up (local model),
otherwise with a short built-in summary of the key numbers (p-values, confidence intervals, R², ECx, n).
The explanation only describes numbers JILFEMA calculated; it never changes them."""

import hashlib
import re

import numpy as np
import pandas as pd

SYSTEM = (
    "You explain a result produced by JILFEMA (offline statistics for chemical and ecotoxicological analysis) to "
    "a lab scientist. Write, in plain language and briefly (at most about 220 words):\n"
    "1. What the result says (use the numbers given; quote them with their units if known).\n"
    "2. Whether it looks reliable: interval widths, p-values, R², sample size, warnings in the table.\n"
    "3. What to check (assumptions of the method, e.g. normality, equal variances, model fit, outliers).\n"
    "4. One or two draft sentences for the results section of a report.\n"
    "Rules: use ONLY the numbers in the RESULT; do not invent values or calculate new statistics; if something "
    "needed is missing, say what to check instead. Do not overstate: 'not significant' is not 'no effect'. Use the "
    "HELP EXCERPTS for method names and what to check."
)


def content_hash(kind, data):
    """A cheap fingerprint of a result (no full serialisation of big charts or tables on every page draw)."""
    if isinstance(data, pd.DataFrame):
        raw = f"{list(data.columns)}|{data.shape}|{int(pd.util.hash_pandas_object(data, index=True).sum())}"
    elif hasattr(data, "data") and hasattr(data, "layout"):  # a plotly figure
        parts = [str(data.layout.title.text)]
        for tr in data.data:
            y = getattr(tr, "y", None)
            n = len(y) if y is not None else 0
            parts.append(f"{getattr(tr, 'name', '')}:{n}:{y[0] if n else ''}:{y[-1] if n else ''}")
        raw = "|".join(map(str, parts))
    else:
        raw = str(data)
    return hashlib.sha1(f"{kind}:{raw}".encode()).hexdigest()[:16]


def _fmt(v):
    if isinstance(v, (float, np.floating)):
        return "" if not np.isfinite(v) else f"{v:.4g}"
    return str(v)


# ------------------------------------------------------------------------------------------------ describing
def describe_table(df, max_rows=25, max_cols=14):
    d = df.copy()
    if not isinstance(d.index, pd.RangeIndex):
        d = d.reset_index()
    lines = [f"Table with {len(d)} rows and {d.shape[1]} columns."]
    cols = list(d.columns)[:max_cols]
    lines.append(" | ".join(map(str, cols)))
    for _, r in d.head(max_rows).iterrows():
        lines.append(" | ".join(_fmt(r[c]) for c in cols))
    if len(d) > max_rows:
        lines.append(f"… {len(d) - max_rows} more rows")
        num = d.select_dtypes("number")
        if not num.empty:
            lines.append("Summary of all rows: " + "; ".join(
                f"{c}: {num[c].min():.4g} to {num[c].max():.4g} (median {num[c].median():.4g})"
                for c in list(num.columns)[:max_cols]))
    if d.shape[1] > max_cols:
        lines.append(f"(+ {d.shape[1] - max_cols} more columns)")
    return "\n".join(lines)


def describe_figure(fig):
    lay = fig.layout
    lines = [f"Chart: {lay.title.text or 'untitled'}"]
    xt = lay.xaxis.title.text if lay.xaxis and lay.xaxis.title else ""
    yt = lay.yaxis.title.text if lay.yaxis and lay.yaxis.title else ""
    if xt or yt:
        lines.append(f"x axis: {xt or '?'}" + (" (log scale)" if lay.xaxis.type == "log" else "") +
                     f"; y axis: {yt or '?'}" + (" (log scale)" if lay.yaxis.type == "log" else ""))
    for tr in list(fig.data)[:12]:
        name = getattr(tr, "name", None) or tr.type
        bits = [f"- {tr.type} '{name}'"]
        for ax in ("x", "y"):
            v = getattr(tr, ax, None)
            if v is not None:
                arr = pd.to_numeric(pd.Series(list(v)), errors="coerce").dropna()
                if len(arr):
                    bits.append(f"{ax}: {len(arr)} values, {arr.min():.4g} to {arr.max():.4g}")
        lines.append(", ".join(bits))
    for a in list(lay.annotations or [])[:8]:
        if a.text:
            lines.append(f"Annotation: {re.sub('<[^>]+>', ' ', a.text)}")
    return "\n".join(lines)


def describe(kind, data):
    if kind == "table":
        return describe_table(data)
    if kind == "figure":
        import plotly.io as pio
        return describe_figure(pio.from_json(data) if isinstance(data, str) else data)
    if kind == "text":
        return str(data)[:3000]
    return str(data)[:3000]


# ------------------------------------------------------------------------------------------------ built-in summary
_P = re.compile(r"^(p|p[- ]?value|p \(.*\)|pr\(>.*\)|p-adj|p adj|p_value)$", re.I)


def _label_col(d):
    txt = [c for c in d.columns if not pd.api.types.is_numeric_dtype(d[c])]
    return txt[0] if txt else None


def builtin(kind, data, title=""):
    """A short, rule-based summary of the key numbers (used without the AI, and as a cross-check)."""
    if kind != "table":
        return ("This chart is described by its data: open the table behind it, or set up **JILFEMA AI** "
                "(❓ Help → 💬 Chat) for a written explanation.")
    d = data.reset_index() if not isinstance(data.index, pd.RangeIndex) else data
    lab = _label_col(d)
    out = []
    for fc in [c for c in d.columns if re.search(r"(fit p|lack.of.fit|goodness.of.fit p)", str(c), re.I)][:1]:
        p = pd.to_numeric(d[fc], errors="coerce").dropna()
        if len(p):
            bad = int((p < 0.05).sum())
            out.append(f"**{fc}:** {bad} of {len(p)} below 0.05" + (" — the model does not describe those data well; "
                       "look at the fit and residuals." if bad else " — no evidence that the model fits badly."))
    pcols = [c for c in d.columns if _P.match(str(c).strip())]
    for pc in pcols[:2]:
        p = pd.to_numeric(d[pc], errors="coerce")
        sig = d[p < 0.05]
        out.append(f"**{pc}:** {int((p < 0.05).sum())} of {int(p.notna().sum())} below 0.05" +
                   (f" ({', '.join(map(str, sig[lab].head(6)))})" if lab and len(sig) else "") +
                   ". A p-value above 0.05 means no evidence of an effect, not proof of no effect.")
    lows = [c for c in d.columns if re.search(r"(^|\s)(low|lower|ci low|lcl)$", str(c), re.I)]
    for lo in lows[:3]:
        hi = re.sub(r"(low|lower|lcl)$", lambda m: {"low": "high", "lower": "upper", "lcl": "ucl"}[m.group(1).lower()],
                    str(lo), flags=re.I)
        hi = next((c for c in d.columns if str(c).lower() == hi.lower()), None)
        if hi is None:
            continue
        a, b = pd.to_numeric(d[lo], errors="coerce"), pd.to_numeric(d[hi], errors="coerce")
        base = re.sub(r"\s*(ci low|low|lower|lcl)$", "", str(lo), flags=re.I).strip()
        positive_kind = re.match(r"(EC|LC|HC|ED|NOEC|LOEC|DT|PNEC)\d*", base, re.I) or \
            (not base and any(str(c).lower().startswith("concentration") for c in d.columns))
        pos = (a > 0) & (b > 0)
        if positive_kind and pos.any():
            ratio = (b / a)[pos]
            out.append(f"**{base or 'Concentration'} 95 % intervals:** upper/lower ratio {ratio.min():.2g}–"
                       f"{ratio.max():.2g} (≤ 2 is precise, > 4 is poor).")
        crosses = ((a < 0) & (b > 0))
        if crosses.any() and lab:
            out.append(f"Intervals that include 0 (no clear effect): {', '.join(map(str, d.loc[crosses, lab].head(6)))}.")
    for rc in [c for c in d.columns if str(c).strip().lower() in ("r²", "r2", "r-squared", "r squared")][:1]:
        r2 = pd.to_numeric(d[rc], errors="coerce").dropna()
        if len(r2):
            out.append(f"**R²:** {r2.min():.4f}–{r2.max():.4f}. A high R² alone does not prove linearity: look at "
                       "the residuals and the lack-of-fit test.")
    ecs = [c for c in d.columns if re.fullmatch(r"EC\d+(\.\d+)?", str(c))]
    if ecs and lab:
        out.append("**Effect concentrations:** " + "; ".join(
            f"{r[lab]}: " + ", ".join(f"{c} {_fmt(r[c])}" for c in ecs) for _, r in d.head(6).iterrows()) + ".")
    note_cols = [c for c in d.columns if str(c).lower() in ("note", "notes", "warning", "flag")]
    for nc in note_cols[:1]:
        notes = d[nc].dropna().astype(str)
        notes = notes[notes.str.strip() != ""]
        if len(notes):
            out.append(f"**Notes in the table:** {len(notes)} row(s) flagged, e.g. “{notes.iloc[0]}”.")
    nn = [c for c in d.columns if str(c).strip().lower() in ("n", "n standards", "samples", "count")]
    if nn:
        n = pd.to_numeric(d[nn[0]], errors="coerce").dropna()
        if len(n):
            out.append(f"**Sample size:** {n.min():g}–{n.max():g}" + (" — small; conclusions are uncertain."
                                                                       if n.min() < 5 else "."))
    if not out:
        out.append(f"Table with {len(d)} rows and {d.shape[1]} columns. Set up **JILFEMA AI** (❓ Help → 💬 Chat) for a "
                   "written explanation of this result.")
    return "\n".join(f"- {o}" for o in out)


# ------------------------------------------------------------------------------------------------ AI
def messages(kind, data, title="", module="", settings=None, note=""):
    from jilfema import ai
    excerpts, _ = ai.help_context(f"{title} {module}", k=3, max_chars=500)
    settings_txt = "; ".join(f"{k} = {v}" for k, v in (settings or {}).items()
                             if not str(k).startswith(("ce_", "dr_xlab", "dr_ylab")))[:900]
    ctx = (f"RESULT ({'table' if kind == 'table' else 'chart'} '{title}' from the page '{module}'):\n"
           f"{describe(kind, data)}\n\n"
           + (f"SETTINGS USED ON THAT PAGE: {settings_txt}\n\n" if settings_txt else "")
           + (f"USER'S NOTE: {note}\n\n" if note else "")
           + f"HELP EXCERPTS:\n{excerpts or '(none)'}")
    from jilfema import i18n
    return [{"role": "system", "content": SYSTEM + i18n.ai_instruction() + "\n\n" + ctx},
            {"role": "user", "content": f"Explain this result: {title}"}]


# ------------------------------------------------------------------------------------------------ on screen
def run(kind, data, title, module="", note="", S=None, placeholder=None):
    """Explanation text: JILFEMA AI if ready (streamed into `placeholder`), else the built-in summary."""
    import streamlit as st
    from jilfema import activity, ai, templates
    S = st.session_state if S is None else S
    path = ai.ready_path(S)
    if path:
        try:
            llm = ai.load(path, threads=ai.threads_for(ai.CPU_SHARES.get(S.get("help_ai_cpu"), 1.0)))
            msgs = messages(kind, data, title, module, templates.page_settings(S, module), note)
            target = placeholder or st
            text = target.write_stream(ai.stream_answer(llm, msgs, max_tokens=450))
            ai.unload_later(S.get("help_ai_idle", 10))
            activity.log("AI explanation", title)
            return text + "\n\n*Written by JILFEMA AI on this computer — check it against the result.*"
        except Exception as e:  # noqa: BLE001 - fall back to the built-in summary
            return builtin(kind, data, title) + f"\n\n*(JILFEMA AI could not answer: {e})*"
    return builtin(kind, data, title)


def box(kind, data, title, key):
    """The 🧠 Explain button and, once clicked, the explanation (kept until closed)."""
    import streamlit as st
    from jilfema import report
    S = st.session_state
    h = content_hash(kind, data)
    store = S.setdefault("_explanations", {})
    if st.button("🧠 Explain", key=key, type="tertiary", help="Explain this result in plain words (JILFEMA AI if it "
                 "is set up in ❓ Help → 💬 Chat, otherwise a short summary of the key numbers)."):
        with st.container(border=True):
            store[h] = run(kind, data, title, S.get("current_page", ""))
        st.rerun()
    if h in store:
        with st.container(border=True):
            st.markdown("**🧠 Explanation**")
            st.markdown(store[h])
            c1, c2 = st.columns(2)
            if c1.button("➕ Add to the report with this explanation", key=f"{key}_add", type="tertiary"):
                report.add(kind, title, data, note=store[h])
                st.toast(f"Added to report: {title}")
            if c2.button("✖ Close", key=f"{key}_close", type="tertiary"):
                store.pop(h, None)
                st.rerun()
