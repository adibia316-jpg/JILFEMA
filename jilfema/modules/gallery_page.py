"""🖼️ Chart gallery: every chart made in this session in one place — view them together, open any in its own browser
tab, download each at its own size and format (or all at once as a ZIP), and merge charts into one figure."""

from jilfema.streamlit_compat import responsive

import zlib

import plotly.graph_objects as go
import streamlit as st
from jilfema.streamlit_compat import html_frame

from jilfema import gallery as G
from jilfema.image_export import dpi_control

S = st.session_state


def preview(fig, fmt, w_cm, h_cm, dpi, key, data=None):
    """The chart as it will be saved: the exported picture (PNG, JPEG, SVG; PDF shown as its picture) at the chosen
    size, or — without the chart engine, and for interactive HTML — the chart drawn at exactly that width × height."""
    from jilfema import report
    from jilfema.common import show_svg
    w_px, h_px = round(w_cm * G.PX_PER_CM), round(h_cm * G.PX_PER_CM)
    st.caption(f"Preview: {w_cm:g} × {h_cm:g} cm ({w_px} × {h_px} px on screen)"
               + (f", {dpi} dpi" if fmt in ("PNG", "JPEG", "WEBP") else ""))
    if fmt in ("PNG", "JPEG", "WEBP"):
        st.caption(f"Downloaded image: {round(w_cm/2.54*dpi)} × {round(h_cm/2.54*dpi)} pixels.")
    try:
        if fmt in ("PNG", "JPEG", "WEBP") and data is not None:
            st.image(data, width=min(w_px, 1100))
            return
        if fmt == "SVG" and data is not None:
            show_svg(data.decode("utf-8", "replace"), border=True)
            return
        if fmt == "PDF" and report.chart_engine_status()[0]:
            png, _ = G.export(fig, "PNG", w_cm, h_cm, 110)
            st.image(png, width=min(w_px, 1100))
            return
    except Exception:  # noqa: BLE001 - fall back to the drawn chart
        pass
    g = go.Figure(fig).update_layout(width=w_px, height=h_px, autosize=False)
    responsive(st.plotly_chart, g, theme=None, key=f"gal_prev_{key}", stretch=False, config={"displaylogo": False, "displayModeBar": False})


def _download_box(it, k):
    """Format and size of one chart, chosen independently of every other chart."""
    s = G.size_of(it["id"])
    with responsive(st.popover, "⬇️ Download", stretch=True):
        s["fmt"] = st.selectbox("Format", G.FORMATS, index=G.FORMATS.index(s["fmt"]), key=f"gal_fmt_{k}")
        c = st.columns(3)
        s["w_cm"] = c[0].number_input("Width (cm)", 3.0, 100.0, float(s["w_cm"]), 0.5, key=f"gal_w_{k}")
        s["h_cm"] = c[1].number_input("Height (cm)", 3.0, 100.0, float(s["h_cm"]), 0.5, key=f"gal_h_{k}")
        s["dpi"] = dpi_control(f"gal_dpi_{k}", int(s["dpi"]), container=c[2],
                               disabled=s["fmt"] not in ("PNG", "JPEG", "WEBP"))
        st.caption("Journal widths: one column ≈ 8.5 cm, two columns ≈ 17.5 cm; A4 page 21 × 29.7 cm.")
        data = None
        try:
            data, ext = G.export(it["fig"], s["fmt"], s["w_cm"], s["h_cm"], s["dpi"])
            responsive(st.download_button, f"⬇️ {G.safe_name(it['title'])}.{ext}", data, f"{G.safe_name(it['title'])}.{ext}",
                               key=f"gal_dl_{k}", stretch=True, type="primary")
        except Exception as e:  # noqa: BLE001 - shown, never fatal
            st.warning(str(e))
    if st.toggle("👁️ Preview at the download size", False, key=f"gal_pv_{k}"):
        preview(it["fig"], s["fmt"], s["w_cm"], s["h_cm"], s["dpi"], k, data)


def _merge(items):
    from jilfema import plotkit as K
    st.subheader("🧩 Merge charts into one figure")
    st.caption("Choose the charts in the order you want them (A, B, C …), the layout, and the size of the merged "
               "figure — set separately from the sizes of the single charts.")
    labels = {it["id"]: f"{it['title']} — {it['page']}" for it in items}
    pick = st.multiselect("Charts to merge (in this order)", list(labels), format_func=labels.get, key="gal_merge",
                          max_selections=9)
    if len(pick) < 2:
        st.info("Choose at least two charts.")
        return
    c = st.columns(4)
    ncol = c[0].number_input("Columns", 1, 4, min(2, len(pick)), key="gal_m_ncol")
    lab = c[1].selectbox("Panel labels", ["A", "a", "none"], key="gal_m_lab")
    hrow = c[2].slider("Height per row on screen (px)", 200, 900, 400, 20, key="gal_m_h")
    legend = c[3].checkbox("One shared legend", True, key="gal_m_leg")
    figs = [go.Figure(_store_fig(i)) for i in pick]
    try:
        merged = K.compose(figs, int(ncol), lab, height_per_row=hrow, shared_legend=legend)
    except (ValueError, KeyError, IndexError) as e:
        st.error(f"These charts cannot be merged: {e}")
        return
    title = st.text_input("Title of the merged figure", "", key="gal_m_title")
    if title:
        merged.update_layout(title=title)
    st.plotly_chart(merged, theme=None, key="gal_m_fig", config={"displaylogo": False, "displayModeBar": False})
    st.markdown("**Size of the merged figure**")
    c = st.columns(4)
    fmt = c[0].selectbox("Format", G.FORMATS, key="gal_m_fmt")
    w = c[1].number_input("Width (cm)", 3.0, 120.0, 17.5, 0.5, key="gal_m_w")
    h = c[2].number_input("Height (cm)", 3.0, 120.0, round(min(28.0, 7.5 * -(-len(pick) // int(ncol))), 1), 0.5,
                          key="gal_m_hcm")
    dpi = dpi_control("gal_m_dpi", 300, container=c[3], disabled=fmt not in ("PNG", "JPEG", "WEBP"))
    c = st.columns(3)
    data = None
    try:
        data, ext = G.export(merged, fmt, w, h, dpi)
        responsive(c[0].download_button, f"⬇️ Download the merged figure (.{ext})", data, f"merged_figure.{ext}",
                             key="gal_m_dl", type="primary", stretch=True)
    except Exception as e:  # noqa: BLE001
        c[0].warning(str(e))
    with st.expander("👁️ Preview of the merged figure at this size", expanded=False):
        preview(merged, fmt, w, h, dpi, "merged", data)
    if responsive(c[1].button, "➕ Add the merged figure to the report", key="gal_m_rep", stretch=True):
        from jilfema import report
        report.add("figure", title or "Merged figure", merged)
        st.toast("Added to the report")
    if responsive(c[2].button, "Keep it in the gallery", key="gal_m_keep", stretch=True,
                   help="So it can be opened in its own tab, downloaded or merged again"):
        merged.update_layout(title=title or "Merged figure")
        G.register(merged, key=f"merged_{len(G.charts())}")
        st.rerun()


def _store_fig(cid):
    return G._store()[cid]["fig"]


def render(df=None):
    st.header("🖼️ Chart gallery")
    items = G.charts()
    st.caption("Every chart you have made in this session, from every section (the latest version of each). Open "
               "any chart in its own browser tab, download each one at its own size and format, download them all "
               "at once, or merge several into one figure. Charts stay on this computer.")
    if not items:
        st.info("No charts yet: make a chart in any section (e.g. Descriptive statistics or a dose-response) and "
                "come back — it appears here automatically.")
        return
    c = st.columns([2, 2, 1, 1])
    pages = sorted({it["page"] for it in items})
    show = c[0].multiselect("Sections", pages, default=pages, key="gal_pages")
    q = c[1].text_input("Search titles", key="gal_q")
    ncol = c[2].selectbox("Charts per row", [1, 2, 3, 4], index=1, key="gal_ncol")
    height = c[3].selectbox("Height (px)", [250, 320, 400, 500, 650], index=2, key="gal_hpx")
    sel = [it for it in items if it["page"] in show and (not q or q.lower() in it["title"].lower())]
    sel = sel[::-1]  # newest first
    st.caption(f"{len(sel)} of {len(items)} chart(s).")
    if not sel:
        return
    t1, t2, t3 = st.tabs([f"🖼️ All charts ({len(sel)})", "↗️ Open in browser tabs / ⬇️ Download all",
                          "🧩 Merge charts"])
    with t1:
        for row in range(0, len(sel), ncol):
            cols = st.columns(ncol)
            for col, it in zip(cols, sel[row:row + ncol]):
                with col:
                    k = zlib.crc32(it["id"].encode())
                    f = go.Figure(it["fig"]).update_layout(height=height, width=None)
                    st.plotly_chart(f, theme=None, key=f"gal_fig_{k}", config={"displaylogo": False, "displayModeBar": False})
                    st.caption(f"**{it['title']}** · {it['page']} · {it['time']}")
                    _download_box(it, k)
    with t2:
        st.markdown("**Open charts in their own browser tabs** — each opens full-window and stays interactive "
                    "(zoom and hover), offline. Use the download controls for print-resolution images.")
        html, h = G.tabs_component(sel), 60 + 42 * ((len(sel) + 3) // 4)
        if hasattr(st, "iframe"):  # Streamlit ≥ 1.5x
            st.iframe(html, height=h)
        else:
            html_frame(html, height=h, scrolling=True)
        st.caption("If nothing opens, allow pop-ups for this page in the browser.")
        st.divider()
        st.markdown("**Download every chart at once (ZIP)** — each in the size and format set under its ⬇️ Download "
                    "button, or all in one format.")
        c = st.columns(2)
        fmt = c[0].selectbox("Format", ["Each chart's own setting"] + G.FORMATS, key="gal_zip_fmt")
        same_dpi = st.checkbox("Use one resolution for all raster images in this ZIP", False, key="gal_zip_same_dpi")
        zip_dpi = dpi_control("gal_zip_dpi", 300) if same_dpi else None
        import hashlib
        signature = hashlib.sha256(repr((fmt, zip_dpi, [(it["id"], it["fig"].to_json(), dict(G.size_of(it["id"]))) for it in sel])).encode()).hexdigest()
        if S.get("gal_zip_signature") != signature:
            S.pop("gal_zip", None)
        if responsive(c[1].button, "Prepare the ZIP", key="gal_zip_go", stretch=True):
            with st.spinner(f"Exporting {len(sel)} chart(s)…"):
                S["gal_zip"] = G.zip_all(sel, None if fmt.startswith("Each") else fmt, dpi=zip_dpi)
                S["gal_zip_signature"] = signature
        if S.get("gal_zip"):
            data, errors = S["gal_zip"]
            st.download_button("⬇️ Download all charts (ZIP)", data, "jilfema_charts.zip", "application/zip",
                               key="gal_zip_dl", type="primary")
            for e in errors:
                st.warning(e)
        if st.button("🗑️ Clear the gallery", key="gal_clear"):
            G.clear()
            S.pop("gal_zip", None)
            st.rerun()
    with t3:
        _merge(sel)
