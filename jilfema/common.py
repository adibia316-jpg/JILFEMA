"""Shared helpers: data loading, column pickers, figure display and downloads."""

import io
import itertools

import numpy as np
import pandas as pd
import plotly.io as pio
import streamlit as st

from jilfema import report  # importing it also sets a real default Plotly template (see report.py)

PLOT_TEMPLATES = ["simple_white", "plotly_white", "plotly", "ggplot2", "seaborn", "presentation"]
from jilfema import plotkit as _plotkit  # noqa: E402 - registers the R-style themes

PLOT_TEMPLATES += list(_plotkit.THEMES)


def numeric_cols(df):
    return df.select_dtypes("number").columns.tolist()


def group_cols(df, max_levels=50):
    """Columns usable as grouping factors: text columns, or numbers with few distinct values."""
    out = []
    for c in df.columns:
        n = df[c].nunique(dropna=True)
        if 1 < n <= max_levels and (not pd.api.types.is_numeric_dtype(df[c]) or n <= 12):
            out.append(c)
    return out


def read_table(uploaded, sheet_name=None, header=0):
    name = uploaded.name.lower()
    import csv
    import re

    def id_types(headers):
        return {c: str for c in headers if re.fullmatch(
            r"(?:sample|injection|file|batch|compound|site|replicate)(?:[ _-]?(?:id|name|no|number))?|id|code|cas(?: number)?",
            str(c).strip(), re.I)}

    if name.endswith((".xlsx", ".xls")):
        sheet = 0 if sheet_name is None else sheet_name
        with pd.ExcelFile(uploaded) as book:
            headers = book.parse(sheet_name=sheet, header=header, nrows=0).columns
            return book.parse(sheet_name=sheet, header=header, dtype=id_types(headers))
    try:
        raw = uploaded.getvalue().decode("utf-8-sig")
    except UnicodeDecodeError:
        raw = uploaded.getvalue().decode("cp1252")
    try:
        delimiter = csv.Sniffer().sniff(raw[:8192], delimiters=",;\t|").delimiter
    except csv.Error:
        first = next((line for line in raw.splitlines() if line.strip()), "")
        delimiter = max((",", ";", "\t", "|"), key=first.count)
        if delimiter not in first:
            delimiter = "\t"
    kwargs = dict(sep=delimiter, header=header)
    headers = pd.read_csv(io.StringIO(raw), nrows=0, **kwargs).columns
    ids = id_types(headers)
    df = pd.read_csv(io.StringIO(raw), dtype=ids, **kwargs)
    if delimiter in (";", "\t", "|"):
        for col in df.select_dtypes(include=["object", "string"]):
            if col in ids:
                continue
            values = df[col].astype("string").str.strip()
            numeric = pd.to_numeric(values.str.replace(",", ".", regex=False), errors="coerce")
            if numeric.notna().sum() and numeric.notna().equals(values.notna()):
                df[col] = numeric
    return df


def read_table_clean(uploaded, sheet_name=None):
    """read_table, then — only if the file contains them — no-measurement codes (NA, n.a., -, missing …) become
    empty cells; below-limit entries such as <0.5 or n.d. are kept as written (see jilfema/missing.py)."""
    from jilfema import missing
    df = read_table(uploaded, sheet_name=sheet_name)
    df, report = missing.clean_codes(df)
    st.session_state["load_report"] = report
    return df


def fix_log_annotations(fig):
    """Plotly places the label of add_vline/add_hline at the raw value on log axes (it needs log10), which puts it
    far off the chart and stretches the axis. Labels that belong to a vertical/horizontal line shape are moved to
    log10 of their value on log axes. Other annotations are left alone."""
    try:
        lay = fig.layout
        vx = {(sh.xref, sh.x0) for sh in lay.shapes or [] if sh.type == "line" and sh.x0 == sh.x1}
        hy = {(sh.yref, sh.y0) for sh in lay.shapes or [] if sh.type == "line" and sh.y0 == sh.y1}

        def is_log(ref, axis):  # "x" -> layout.xaxis, "x2" -> layout.xaxis2
            ax = getattr(lay, f"{axis}axis{ref[1:]}", None)
            return ax is not None and ax.type == "log"

        for an in lay.annotations or []:
            if (an.xref, an.x) in vx and an.xref and not an.xref.endswith("domain") and is_log(an.xref, "x") \
                    and isinstance(an.x, (int, float)) and an.x > 0:
                an.x = float(np.log10(an.x))
            if (an.yref, an.y) in hy and an.yref and not an.yref.endswith("domain") and is_log(an.yref, "y") \
                    and isinstance(an.y, (int, float)) and an.y > 0:
                an.y = float(np.log10(an.y))
    except Exception:  # noqa: BLE001 - only cosmetic
        pass
    return fig


LEGEND_POSITIONS = {
    "Right (default)": None,
    "Top": dict(orientation="h", x=0, y=1.02, yanchor="bottom"),
    "Bottom": dict(orientation="h", x=0, y=-0.2, yanchor="top"),
    "Inside, top left": dict(x=0.02, y=0.98, xanchor="left", yanchor="top", bgcolor="rgba(255,255,255,0.75)"),
    "Inside, top right": dict(x=0.98, y=0.98, xanchor="right", yanchor="top", bgcolor="rgba(255,255,255,0.75)"),
    "Inside, bottom right": dict(x=0.98, y=0.02, xanchor="right", yanchor="bottom",
                                 bgcolor="rgba(255,255,255,0.75)"),
    "Hidden": "hide",
}


def _num(text):
    try:
        return float(str(text).replace(",", "."))
    except ValueError:
        return None


def _edit_keys(pref):
    return [f"{pref}_{k}" for k in ("t", "xt", "yt", "x0", "x1", "y0", "y1", "lx", "ly", "fs", "lg", "h", "gr")]


def _reset_edits(pref):
    kept = st.session_state.get("_jilfema_kept_widgets", {})  # see jilfema/state.py
    for k in _edit_keys(pref):
        st.session_state.pop(k, None)
        kept.pop(k, None)


def chart_editor(fig, cid, container=None):
    """'✏️ Edit chart' popover: title, axis titles and ranges, log scales, font size, legend position, height
    and grid lines. Returns the edited figure (the edits are kept in session state, so they survive reruns and
    are exported with the chart)."""
    import hashlib
    lay = fig.layout
    sig = hashlib.sha1(f"{lay.title.text}|{lay.xaxis.title.text}|{lay.yaxis.title.text}".encode()).hexdigest()[:8]
    pref = f"ce_{cid}_{sig}"
    host = container or st
    with host.popover("✏️ Edit chart"):
        st.caption("Changes apply to this chart, its export and the report. Use browser full screen (F11 on Windows) for more space.")
        title = st.text_input("Title", lay.title.text or "", key=f"{pref}_t")
        c1, c2 = st.columns(2)
        xt = c1.text_input("X-axis title", lay.xaxis.title.text or "", key=f"{pref}_xt")
        yt = c2.text_input("Y-axis title", lay.yaxis.title.text or "", key=f"{pref}_yt")
        c1, c2, c3, c4 = st.columns(4)
        x0 = c1.text_input("X min", "", key=f"{pref}_x0", placeholder="auto")
        x1 = c2.text_input("X max", "", key=f"{pref}_x1", placeholder="auto")
        y0 = c3.text_input("Y min", "", key=f"{pref}_y0", placeholder="auto")
        y1 = c4.text_input("Y max", "", key=f"{pref}_y1", placeholder="auto")
        c1, c2, c3 = st.columns(3)
        lx = c1.checkbox("Log x-axis", lay.xaxis.type == "log", key=f"{pref}_lx")
        ly = c2.checkbox("Log y-axis", lay.yaxis.type == "log", key=f"{pref}_ly")
        gr = c3.checkbox("Grid lines", bool(lay.xaxis.showgrid or lay.yaxis.showgrid), key=f"{pref}_gr")
        c1, c2, c3 = st.columns(3)
        fs0 = int(min(max(lay.font.size or 14, 6), 40))
        h0 = int(max(lay.height or 450, 150))
        fs = c1.number_input("Font size", 6, 40, fs0, key=f"{pref}_fs")
        h = c2.number_input("Height (px)", 150, max(2000, h0), h0, 10, key=f"{pref}_h")
        lg = c3.selectbox("Legend", list(LEGEND_POSITIONS), key=f"{pref}_lg")
        drag_modes = {"Zoom": "zoom", "Pan": "pan", "Box select": "select", "Lasso select": "lasso"}
        default_drag = next((i for i, mode in enumerate(drag_modes.values()) if mode == lay.dragmode), 0)
        drag = st.selectbox("Mouse drag action", list(drag_modes), index=default_drag, key=f"{pref}_drag")
        fig.update_layout(dragmode=drag_modes[drag])
        st.button("↩️ Reset", key=f"{pref}_reset", on_click=_reset_edits, args=(pref,))
    grid0 = bool(lay.xaxis.showgrid or lay.yaxis.showgrid)
    if title != (lay.title.text or ""):
        fig.update_layout(title_text=title)
    if fs != fs0:
        fig.update_layout(font_size=fs)
    if h != h0:
        fig.update_layout(height=h)
    was_logx, was_logy = lay.xaxis.type == "log", lay.yaxis.type == "log"
    if xt != (lay.xaxis.title.text or ""):
        fig.layout.xaxis.title.text = xt
    if yt != (lay.yaxis.title.text or ""):
        fig.layout.yaxis.title.text = yt
    if gr != grid0:
        fig.layout.xaxis.showgrid = gr
        fig.layout.yaxis.showgrid = gr
    if lx != was_logx:
        fig.layout.xaxis.type = "log" if lx else "linear"
    if ly != was_logy:
        fig.layout.yaxis.type = "log" if ly else "linear"
    for axis, lo, hi, log in (("xaxis", _num(x0), _num(x1), lx), ("yaxis", _num(y0), _num(y1), ly)):
        ax = getattr(fig.layout, axis)
        if lo is None and hi is None:
            continue
        if log:
            lo = np.log10(lo) if lo and lo > 0 else None
            hi = np.log10(hi) if hi and hi > 0 else None
        cur = ax.range or [None, None]
        ax.range = [lo if lo is not None else cur[0], hi if hi is not None else cur[1]]
        if None in ax.range:  # one end given: let Plotly choose the other
            ax.autorange = "min" if ax.range[0] is None else "max"
    pos = LEGEND_POSITIONS[lg]
    if pos == "hide":
        fig.update_layout(showlegend=False)
    elif pos:
        fig.update_layout(showlegend=True, legend=pos)
    return fig


# ---------------------------------------------------------------- fit equation and R² on charts

EQUATION_PLACES = ["On the chart", "Above the chart", "In the legend"]


def equation_text(coefs, names=("x", "x²"), intercept=True, digits=5):
    """'y = 1.234x − 0.56' from [intercept, slope, (quadratic)] (or without the intercept)."""
    cs = list(coefs)
    a = cs.pop(0) if intercept else None
    terms = []
    for c, nm in reversed(list(zip(cs, names))):
        terms.append((c, nm))
    out = ""
    for i, (c, nm) in enumerate(terms):
        sign = "−" if c < 0 else "+"
        val = f"{abs(c):.{digits}g}{nm}"
        out += (("−" if c < 0 else "") + val) if i == 0 else f" {sign} {val}"
    if a is not None:
        out += f" {'−' if a < 0 else '+'} {abs(a):.{digits}g}" if out else f"{a:.{digits}g}"
    return "y = " + out


def equation_controls(key, default=("On the chart",)):
    """Widgets: where to show the equation / R² and what to show. Returns (places, show_eq, show_r2)."""
    c1, c2, c3 = st.columns([3, 1, 1])
    places = c1.multiselect("Show the equation and R²", EQUATION_PLACES, default=list(default), key=f"{key}_eqplace")
    show_eq = c2.checkbox("Equation", True, key=f"{key}_eqshow")
    show_r2 = c3.checkbox("R²", True, key=f"{key}_r2show")
    return places, show_eq, show_r2


def add_equation(fig, eq, r2, places, show_eq=True, show_r2=True, fit_trace=None, digits=4):
    """Put the fit equation and/or R² on the chart, above it (subtitle) and/or in the legend entry of the fit."""
    parts = ([eq] if show_eq and eq else []) + ([f"R² = {r2:.{digits}f}"] if show_r2 and r2 is not None else [])
    if not parts or not places:
        return fig
    text = ", ".join(parts)
    if "On the chart" in places:
        fig.add_annotation(xref="paper", yref="paper", x=0.02, y=0.98, xanchor="left", yanchor="top",
                           text="<br>".join(parts), showarrow=False, align="left", bgcolor="rgba(255,255,255,0.85)",
                           bordercolor="#888", borderwidth=1, font=dict(size=13))
    if "Above the chart" in places:
        t = fig.layout.title.text or ""
        fig.update_layout(title_text=f"{t}<br><sup>{text}</sup>" if t else text)
    if "In the legend" in places and fit_trace is not None:
        tr = fig.data[fit_trace]
        tr.name = f"{tr.name}: {text}" if tr.name else text
        tr.showlegend = True
        fig.update_layout(showlegend=True)
    return fig


def show_fig(fig, key=None, on_select=None, compact=False, selection_mode=("points",)):
    """Plotly chart in the chosen style; on_select (a callback) makes points clickable (selection in
    st.session_state[key]); selection_mode ("box",) lets the user drag a range. compact: without the report and
    explanation buttons (for dense multi-window layouts)."""
    fmt = st.session_state.get("export_format", "png")
    scale = st.session_state.get("export_scale", 3)
    name = st.session_state.get("template", "simple_white")
    tmpl = pio.templates[name].layout
    # Streamlit paints its own grey behind charts unless the colours are set explicitly on the figure
    fig.update_layout(template=name, plot_bgcolor=tmpl.plot_bgcolor or "white",
                      paper_bgcolor=tmpl.paper_bgcolor or "white")
    if not compact:
        fig = chart_editor(fig, key or report.next_key("chart"))
    fix_log_annotations(fig)
    from jilfema import gallery
    gallery.register(fig, key)
    extra = {"on_select": on_select, "selection_mode": selection_mode} if on_select else {}
    st.plotly_chart(
        fig,
        key=key,
        theme=None,  # show the chosen plot style exactly as it will be exported
        **extra,
        config={
            "displaylogo": False,
            "displayModeBar": False,
            "scrollZoom": True,
            "toImageButtonOptions": _export_options(fmt, scale),
        },
    )
    with st.popover("Export chart"):
        from jilfema import gallery
        options = _export_options(fmt, scale)
        width = options.get("width", fig.layout.width or 900)
        height = options.get("height", fig.layout.height or 520)
        export_key = "chart_export_" + str(key or report.next_key("export_chart"))
        from jilfema.image_export import dpi_control
        basis = (fmt, width, height, round(options.get("scale", 1) * 96))
        previous_basis = st.session_state.get(export_key+"_basis")
        if previous_basis is not None and previous_basis != basis:
            # A deliberate global Plot settings change replaces local defaults.
            st.session_state[export_key+"_format"] = fmt.upper()
            st.session_state[export_key+"_width"] = min(120.0, max(0.5, round(width/96*2.54, 2)))
            st.session_state[export_key+"_height"] = min(120.0, max(0.5, round(height/96*2.54, 2)))
            st.session_state[export_key+"_dpi"] = basis[3]
        st.session_state[export_key+"_basis"] = basis
        formats = ["PNG", "JPEG", "WEBP", "SVG", "PDF"]
        chosen = st.selectbox("Image format", formats, index=formats.index(fmt.upper()), key=export_key+"_format")
        c = st.columns(2)
        w_cm = c[0].number_input("Width (cm)", 0.5, 120.0, min(120.0, max(0.5, round(width / 96 * 2.54, 2))), 0.5, key=export_key+"_width")
        h_cm = c[1].number_input("Height (cm)", 0.5, 120.0, min(120.0, max(0.5, round(height / 96 * 2.54, 2))), 0.5, key=export_key+"_height")
        raster = chosen in ("PNG", "JPEG", "WEBP")
        dpi = dpi_control(export_key+"_dpi", round(options.get("scale", 1) * 96), disabled=not raster)
        if raster:
            st.caption(f"Output: {round(w_cm/2.54*dpi)} × {round(h_cm/2.54*dpi)} pixels at {dpi} DPI.")
        else:
            st.caption("SVG and PDF are vector formats; DPI does not limit their lines and text.")
        import hashlib
        signature = hashlib.sha256((fig.to_json() + repr((chosen, w_cm, h_cm, dpi))).encode()).hexdigest()
        cached = st.session_state.get(export_key)
        if cached and cached[0] != signature:
            st.session_state.pop(export_key, None)
            cached = None
        if st.button("Prepare chart image", key=export_key + "_prepare"):
            try:
                data, extension = gallery.export(fig, chosen, w_cm, h_cm, dpi)
                mime = {"svg": "image/svg+xml", "jpg": "image/jpeg", "pdf": "application/pdf"}.get(extension, "image/" + extension)
                simplified = extension == "png" and not report.chart_engine_status()[0]
                cached = (signature, data, "jilfema-chart." + extension, mime, simplified)
                st.session_state[export_key] = cached
            except Exception as exc:
                st.error(f"Image export unavailable: {exc}. Use the interactive HTML download below.")
        if cached:
            if len(cached) > 4 and cached[4]:
                st.warning("Simplified PNG. Check labels, annotations and colours against the interactive chart.")
            st.download_button("Download chart image", cached[1], cached[2], cached[3], key=export_key + "_download")
        html_signature = hashlib.sha256(fig.to_json().encode()).hexdigest()
        html_key = export_key + "_interactive"
        interactive = st.session_state.get(html_key)
        if interactive and interactive[0] != html_signature:
            st.session_state.pop(html_key, None)
            interactive = None
        if st.button("Prepare interactive chart (HTML)", key=html_key + "_prepare"):
            interactive = (html_signature, fig.to_html(include_plotlyjs=True,
                                                config={"displayModeBar": False, "scrollZoom": True}))
            st.session_state[html_key] = interactive
        if interactive:
            st.download_button("Download interactive chart (HTML)", interactive[1],
                               "jilfema-chart.html", "text/html", key=export_key + "_html")
    if compact:
        return
    c1, c2 = st.columns([1, 3])
    if c1.button("➕ Add chart to report", key=report.next_key("add_fig"), type="tertiary"):
        title = fig.layout.title.text or "Chart"
        report.add("figure", title, fig)
        st.toast(f"Added to report: {title}")
    with c2:
        from jilfema import explain
        explain.box("figure", fig, fig.layout.title.text or "Chart", report.next_key("explain_fig"))


def _export_options(fmt, scale):
    """Camera-icon export: as on screen × scale, or a fixed size in cm at a resolution in dpi (like ggsave)."""
    opts = {"format": fmt, "scale": st.session_state.get("export_screen_dpi", scale * 96) / 96, "filename": "jilfema_plot"}
    S = st.session_state
    if S.get("export_size") == "Fixed size (cm, dpi)":
        opts.update(width=S.get("export_w_cm", 17.0) / 2.54 * 96,
                    height=S.get("export_h_cm", 12.0) / 2.54 * 96, scale=S.get("export_dpi", 300) / 96)
    return opts


XLSX = "application/vnd.openxmlformats-officedocument.spreadsheetml.sheet"


def download_df(df, name, label="Download table (CSV)", key=None):
    """CSV and Excel downloads plus an 'add to report' button for a results table."""
    index = not isinstance(df.index, pd.RangeIndex)
    from jilfema.platform import IS_BROWSER
    if not IS_BROWSER:
        large = int(df.memory_usage(deep=True).sum()) > 64 * 1024**2
        with st.container():
            local = st.checkbox("Local CSV export · save directly to disk", value=large,
                                key=report.next_key(f"local_export_{key or name}"))
            if local:
                from jilfema.file_exports import write_csv
                st.caption("Writes CSV in chunks, up to 30 GiB, without making a complete download byte copy. "
                           "The input table must still fit in memory. Excel, report and project limits are separate.")
                destination = st.text_input("Destination CSV path", value=f"{name}.csv",
                                           key=report.next_key(f"local_path_{key or name}"))
                overwrite = st.checkbox("Overwrite an existing destination file", False,
                                       key=report.next_key(f"local_overwrite_{key or name}"))
                if st.button("Save CSV to local disk", key=report.next_key(f"local_save_{key or name}")):
                    try:
                        result = write_csv(df, destination, index=index, overwrite=overwrite)
                        st.success(f"Saved {result['Rows']} rows to {result['Path']}")
                    except (OSError, ValueError) as exc:
                        st.error(str(exc))
        if local:
            return
    c = st.columns([1.3, 1.3, 1.6, 2])
    from jilfema import activity
    c[0].download_button(label, df.to_csv(index=index).encode("utf-8"), f"{name}.csv", "text/csv",
                         key=report.next_key(f"csv_{key or name}"), on_click=activity.log,
                         args=("Downloaded", f"{name}.csv"))
    c[1].download_button("Download Excel", report.excel_bytes([(name, df)]), f"{name}.xlsx", XLSX,
                         key=report.next_key(f"xlsx_{key or name}"), on_click=activity.log,
                         args=("Downloaded", f"{name}.xlsx"))
    if c[2].button("➕ Add table to report", key=report.next_key(f"add_{key or name}"), type="tertiary"):
        report.add("table", report.pretty_name(name), df)
        st.toast(f"Added to report: {report.pretty_name(name)}")
    with c[3]:
        from jilfema import explain
        explain.box("table", df, report.pretty_name(name), report.next_key(f"explain_{key or name}"))


def fmt_p(p):
    return "< 0.0001" if p < 1e-4 else f"{p:.4f}"


def verdict(p, alpha):
    if not np.isfinite(p):
        st.info("A finite p-value could not be estimated; no significance conclusion is made.")
    elif p < alpha:
        st.info(f"p = {fmt_p(p)} < α = {alpha}: evidence against the tested null hypothesis. "
                "Assess the effect estimate and uncertainty for practical importance.")
    else:
        st.info(f"p = {fmt_p(p)} ≥ α = {alpha}: insufficient evidence against the tested null. "
                "Not significant does not demonstrate equality or equivalence.")


def need(df, n_numeric=1):
    if df is None or df.empty:
        st.warning("Load a data file or choose an example dataset in the sidebar first.")
        return False
    if len(numeric_cols(df)) < n_numeric:
        st.warning(f"This analysis needs at least {n_numeric} numeric column(s).")
        return False
    return True


# ---------------------------------------------------------------- examples

def _rng():
    return np.random.default_rng(42)


def example_calibration():
    r = _rng()
    conc = np.repeat([0.5, 1, 2, 5, 10, 20, 50], 3)
    area = 1520 * conc + 85 + r.normal(0, 0.02 * (1520 * conc) + 20)
    return pd.DataFrame({"Concentration_ug_L": conc, "Peak_area": area.round(1)})


def example_groups():
    r = _rng()
    rows = []
    for lab, bias in [("Lab A", 0.0), ("Lab B", 0.35), ("Lab C", -0.1), ("Lab D", 0.15)]:
        for method, mb in [("HPLC-UV", 0.0), ("LC-MS/MS", -0.2)]:
            for _ in range(6):
                rows.append({"Lab": lab, "Method": method,
                             "Result_mg_kg": round(12.0 + bias + mb + r.normal(0, 0.3), 3)})
    return pd.DataFrame(rows)


def example_doe():
    r = _rng()
    levels = [-1, 1]
    rows = []
    for a in levels:
        for b in levels:
            for c in levels:
                rows.append((a, b, c))
    rows += [(0, 0, 0)] * 3
    d = pd.DataFrame(rows, columns=["pH", "Temperature_C", "Extraction_time_min"])
    y = 78 + 6 * d.pH + 4 * d.Temperature_C + 2.5 * d.Extraction_time_min - 3 * d.pH * d.Temperature_C
    d["Recovery_pct"] = (y + r.normal(0, 1.0, len(d))).round(2)
    d["pH"] = d.pH.map({-1: 3.0, 0: 5.0, 1: 7.0})
    d["Temperature_C"] = d.Temperature_C.map({-1: 25, 0: 40, 1: 55})
    d["Extraction_time_min"] = d.Extraction_time_min.map({-1: 10, 0: 20, 1: 30})
    return d


def example_multivariate():
    r = _rng()
    rows = []
    origins = {"River": [5, 2, 8, 1, 3], "Groundwater": [1, 6, 2, 4, 1], "Wastewater": [9, 8, 7, 6, 9]}
    for origin, mu in origins.items():
        for i in range(10):
            vals = np.array(mu) * r.lognormal(0, 0.18, 5)
            rows.append({"Sample": f"{origin[:2].upper()}{i + 1}", "Origin": origin,
                         **{el: round(v, 3) for el, v in zip(["Na", "Ca", "Mg", "Fe", "Zn"], vals)}})
    return pd.DataFrame(rows)


def example_kinetics():
    r = _rng()
    t = np.array([0, 1, 2, 4, 6, 8, 12, 24, 36, 48], dtype=float)
    k1, k2, a0 = 0.12, 0.05, 100.0
    parent = a0 * np.exp(-k1 * t)
    tp = k1 * a0 / (k2 - k1) * (np.exp(-k1 * t) - np.exp(-k2 * t))
    return pd.DataFrame({"Time_h": t,
                         "Parent_ug_L": (parent * (1 + r.normal(0, 0.03, t.size))).round(2),
                         "TP1_ug_L": np.clip(tp * (1 + r.normal(0, 0.05, t.size)), 0, None).round(2)})


def example_spectrum():
    x = np.linspace(200, 400, 801)
    y = (0.9 * np.exp(-((x - 254) / 6) ** 2) + 0.45 * np.exp(-((x - 280) / 9) ** 2)
         + 0.2 * np.exp(-((x - 330) / 14) ** 2))
    y += _rng().normal(0, 0.005, x.size)
    return pd.DataFrame({"Wavelength_nm": x, "Absorbance": y.round(4)})


def example_qc():
    r = _rng()
    vals = 50 + r.normal(0, 1.2, 30)
    vals[22] += 4.5
    return pd.DataFrame({"Run": np.arange(1, 31), "QC_conc_ng_mL": vals.round(2)})


def example_hplc_ccd():
    """Face-centred CCD for an HPLC method with two responses (resolution, run time)."""
    r = _rng()
    pts = list(itertools.product([-1, 1], repeat=3))
    pts += [tuple(s if i == j else 0 for i in range(3)) for j in range(3) for s in (-1, 1)]
    pts += [(0, 0, 0)] * 4
    X = np.array(pts, float)
    a, b, c = X.T  # %ACN, pH, temperature (coded)
    rs = 2.1 - 0.45 * a + 0.30 * b - 0.10 * c - 0.25 * a * b - 0.35 * a ** 2 - 0.20 * b ** 2
    rt = 9.0 - 2.6 * a - 0.4 * b - 0.6 * c + 0.5 * a ** 2
    d = pd.DataFrame({"Acetonitrile_pct": 40 + 10 * a, "pH": 3.5 + 1.0 * b, "Column_temp_C": 35 + 10 * c})
    d["Resolution"] = (rs + r.normal(0, 0.06, len(d))).round(3)
    d["Run_time_min"] = (rt + r.normal(0, 0.15, len(d))).round(2)
    return d


def example_robustness():
    """12-run Plackett-Burman robustness test with 7 method parameters and 4 dummy factors."""
    r = _rng()
    g = np.array([1 if ch == "+" else -1 for ch in "++-+++---+-"])
    M = np.array([np.roll(g, i) for i in range(11)] + [-np.ones(11, int)])
    names = ["Flow_mL_min", "Column_temp_C", "pH", "Buffer_mM", "Organic_pct", "Wavelength_nm", "Column_lot"]
    nominal = {"Flow_mL_min": (1.0, 0.05), "Column_temp_C": (30, 2), "pH": (3.0, 0.1), "Buffer_mM": (20, 2),
               "Organic_pct": (35, 1), "Wavelength_nm": (254, 2)}
    d = pd.DataFrame()
    for j, n in enumerate(names):
        if n == "Column_lot":
            d[n] = np.where(M[:, j] > 0, "Lot B", "Lot A")
        else:
            c, h = nominal[n]
            d[n] = c + h * M[:, j]
    for j in range(4):
        d[f"Dummy {j + 1}"] = M[:, 7 + j]
    d["Assay_pct"] = (99.8 + 0.10 * M[:, 0] - 0.05 * M[:, 2] + r.normal(0, 0.12, 12)).round(2)
    d["Resolution"] = (2.4 - 0.30 * M[:, 4] + 0.12 * M[:, 2] + r.normal(0, 0.04, 12)).round(3)
    return d


def example_mixture():
    """Simplex-centroid solvent blend with axial check blends; response shows MeOH–water synergy."""
    r = _rng()
    pts = [(1, 0, 0), (0, 1, 0), (0, 0, 1), (.5, .5, 0), (.5, 0, .5), (0, .5, .5), (1 / 3, 1 / 3, 1 / 3),
           (2 / 3, 1 / 6, 1 / 6), (1 / 6, 2 / 3, 1 / 6), (1 / 6, 1 / 6, 2 / 3), (1 / 3, 1 / 3, 1 / 3), (1 / 3, 1 / 3, 1 / 3)]
    X = np.array(pts)
    m, a, w = X.T
    y = 62 * m + 70 * a + 35 * w + 40 * m * w + 12 * m * a + 25 * a * w + 60 * m * a * w
    return pd.DataFrame({"Methanol": X[:, 0].round(4), "Acetonitrile": X[:, 1].round(4), "Water": X[:, 2].round(4),
                         "Extraction_yield_pct": (y + r.normal(0, 0.8, len(y))).round(2)})


def example_wastewater():
    from jilfema.water import example_wwtp
    return example_wwtp()


def _ecotox(name):
    def load():
        from jilfema import ecotox
        return getattr(ecotox, name)()
    return load


def _growth(name):
    def load():
        from jilfema import growth
        return getattr(growth, name)()
    return load


EXAMPLES = {
    "Calibration curve (HPLC)": example_calibration,
    "Interlaboratory results (groups)": example_groups,
    "2³ factorial DoE (extraction)": example_doe,
    "HPLC method CCD (2 responses)": example_hplc_ccd,
    "HPLC robustness test (Plackett-Burman)": example_robustness,
    "Solvent mixture design": example_mixture,
    "Water samples (multivariate)": example_multivariate,
    "Degradation kinetics (parent → TP)": example_kinetics,
    "UV-Vis spectrum": example_spectrum,
    "QC control samples": example_qc,
    "Wastewater treatment plant (2 years)": example_wastewater,
    "Algal growth inhibition (OECD 201)": _ecotox("example_algae"),
    "Cyanobacteria cell calibration (counts vs OD/fluorescence)": _growth("example_calibration"),
    "Cyanobacteria growth test (OECD 201, time course)": _growth("example_growth"),
    "Daphnia immobilisation (OECD 202)": _ecotox("example_daphnia"),
    "Species sensitivity data (SSD)": _ecotox("example_ssd"),
    "Boron SSD (CCME, 28 species, real data)": _ecotox("example_boron"),
    "Surface water monitoring (priority substances)": _ecotox("example_monitoring"),
    "Microbial community (ASV counts, 3 habitats)": lambda: __import__("jilfema.diversity", fromlist=["x"]).example(),
    "Algal growth, repeated measures (mixed model)": lambda: __import__("jilfema.models",
                                                                        fromlist=["x"]).example_repeated(),
    "Invertebrate counts with sampled area (GLM)": lambda: __import__("jilfema.models",
                                                                      fromlist=["x"]).example_counts(),
    "Dose-response of several compounds (batch)": lambda: __import__("jilfema.batch",
                                                                     fromlist=["x"]).example_dose_response(),
    "Soil lead around a smelter (spatial, 80 sites)": lambda: __import__("jilfema.spatial",
                                                                         fromlist=["x"]).example(),
    "Calibration of several analytes (batch)": lambda: __import__("jilfema.batch",
                                                                  fromlist=["x"]).example_calibration(),
}


# ---------------------------------------------------------------- simple layout: function picker + step bar
def step_bar(steps, current=None):
    """A compact row of numbered steps (as in the MS quantitation page); `current` (0-based) is highlighted."""
    if not steps:
        return
    cells = []
    for k, s in enumerate(steps):
        style = "font-weight:600;color:#1f6f8b" if k == current else "color:#666"
        cells.append(f"<span style='{style}'>{k + 1}. {s}</span>")
    st.markdown("<div style='font-size:0.88em;margin:-4px 0 6px 0'>" + " &nbsp;→&nbsp; ".join(cells) + "</div>",
                unsafe_allow_html=True)


def function_picker(label, functions, key, guide=None, help=None):
    """The function selector of a section with a one-line explanation and the steps of the chosen function.
    guide: {function: (what it does, [step, step, …])}."""
    fn = st.selectbox(label, functions, key=key, help=help or "One thing at a time: choose what to do; the line "
                      "below says what it gives and the steps to follow on the page.")
    what, steps = (guide or {}).get(fn, ("", []))
    if what:
        st.caption(what)
    step_bar(steps)
    return fn


def show_svg(svg, container=None, max_height=None, border=False, width=None):
    """Show an SVG drawing (structures, pathways) as an image: works with every Streamlit version, including those
    whose HTML sanitiser removes inline <svg> elements."""
    import base64
    s = str(svg)
    s = s[s.find("<svg"):] if "<svg" in s else s
    src = "data:image/svg+xml;base64," + base64.b64encode(s.encode("utf-8")).decode("ascii")
    style = "overflow:auto;" + (f"max-height:{max_height}px;" if max_height else "") + \
        ("border:1px solid #ddd;border-radius:6px;" if border else "")
    w = f"width:{width};height:auto;" if width else ""
    (container or st).html(f'<div style="{style}"><img src="{src}" style="max-width:none;display:block;{w}" '
                           f'alt="structure drawing"/></div>')
