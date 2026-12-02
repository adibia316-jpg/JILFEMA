"""Every chart shown in this session, collected for the 🖼️ Chart gallery: view them all, open any in its own browser
tab (interactive, offline), download each at its own size and format, download all as a ZIP, and merge charts.

Charts are registered by common.show_fig (latest version of each chart, by section, title and key); nothing is
stored on disk and nothing leaves the computer.
"""

import datetime as dt
import io
import json
import zipfile

import plotly.graph_objects as go
import plotly.io as pio
import streamlit as st

MAX_CHARTS = 120
FORMATS = ["PNG", "SVG", "PDF", "JPEG", "WEBP", "Interactive HTML"]
PX_PER_CM = 96 / 2.54
DEFAULT_SIZE = {"w_cm": 17.0, "h_cm": 11.0, "dpi": 300, "fmt": "PNG"}


def _store():
    return st.session_state.setdefault("_gallery", {})


def register(fig, key=None):
    """Remember a chart (called by show_fig). The same chart drawn again replaces its earlier version."""
    try:
        title = (fig.layout.title.text or "").split("<br>")[0].strip() or "Chart"
    except AttributeError:
        return
    page = st.session_state.get("current_page", "")
    cid = f"{page}|{title}|{key or ''}"
    g = _store()
    g.pop(cid, None)  # re-insert: most recent last
    g[cid] = {"id": cid, "title": title, "page": page, "fig": fig, "time": dt.datetime.now().strftime("%H:%M:%S")}
    while len(g) > MAX_CHARTS:
        g.pop(next(iter(g)))


def charts():
    return list(_store().values())


def clear():
    _store().clear()


def size_of(cid):
    """The download size and format chosen for one chart (each chart keeps its own)."""
    return st.session_state.setdefault("_gallery_sizes", {}).setdefault(cid, dict(DEFAULT_SIZE))


def safe_name(title):
    keep = "".join(ch if ch.isalnum() or ch in " -_" else "_" for ch in title).strip().replace(" ", "_")
    return (keep or "chart")[:60]


def export(fig, fmt="PNG", w_cm=17.0, h_cm=11.0, dpi=300):
    """Cached: the same chart at the same settings is converted once per session (see _export)."""
    import hashlib
    key = hashlib.sha1((pio.to_json(fig) + f"|{fmt}|{w_cm}|{h_cm}|{dpi}").encode()).hexdigest()
    cache = st.session_state.setdefault("_gallery_export_cache", {})
    if key not in cache:
        if len(cache) > 200:
            cache.clear()
        cache[key] = _export(fig, fmt, w_cm, h_cm, dpi)
    return cache[key]


def _export(fig, fmt="PNG", w_cm=17.0, h_cm=11.0, dpi=300):
    """Bytes and file extension of a chart at width × height cm (dpi for PNG/JPEG). Interactive HTML always works
    (opens offline in any browser); images need the chart engine (Kaleido + Chrome/Edge), PNG falls back to a
    simplified drawing without it."""
    g = go.Figure(fig)
    from jilfema.image_export import geometry, raster_bytes
    raster = fmt in ("PNG", "JPEG", "WEBP")
    w, h, out_w, out_h = geometry(w_cm, h_cm, dpi if raster else 96)
    g.update_layout(width=w, height=h)
    if fmt == "Interactive HTML":
        return g.to_html(include_plotlyjs=True, full_html=True, config={"displaylogo": False, "displayModeBar": False}).encode(), "html"
    from jilfema import report
    ext = fmt.lower().replace("jpeg", "jpg")
    if report.chart_engine_status()[0]:
        data = g.to_image(format="png" if raster else fmt.lower(), width=w, height=h,
                          scale=dpi / 96 if raster else 1)
        return (raster_bytes(data, dpi, fmt, (out_w, out_h)) if raster else data), ext
    if fmt == "PNG":
        img = report.mpl_image(g, w, h, dpi=dpi)
        if img:
            return raster_bytes(img, dpi, "PNG", (out_w, out_h)), "png"
    raise RuntimeError(report.chart_engine_status()[1] + " Download it as interactive HTML instead, or set up the "
                       "chart engine in 📄 Report.")


def zip_all(items, fmt=None, dpi=None):
    """ZIP with every chart in its own size and format (fmt overrides the format for all). Returns (bytes, errors)."""
    buf, errors = io.BytesIO(), []
    with zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED) as z:
        used = set()
        for k, it in enumerate(items, 1):
            s = size_of(it["id"])
            try:
                data, ext = export(it["fig"], fmt or s["fmt"], s["w_cm"], s["h_cm"], s["dpi"] if dpi is None else dpi)
            except Exception as e:  # noqa: BLE001 - report, keep the others
                errors.append(f"{it['title']}: {e}")
                continue
            name = f"{k:02d}_{safe_name(it['title'])}.{ext}"
            while name in used:
                name = name.replace(".", "_.", 1)
            used.add(name)
            z.writestr(name, data)
    return buf.getvalue(), errors


def tabs_component(items, height=None):
    """HTML (for streamlit.components.v1.html) with one button per chart; each opens the chart full-window in a new
    browser tab — interactive, zoomable, with Plotly's own camera button; plotly.js is embedded, so it works
    offline."""
    from plotly.offline import get_plotlyjs
    figs = [json.loads(pio.to_json(go.Figure(it["fig"]).update_layout(width=None, height=None, autosize=True)))
            for it in items]
    titles = [f"{it['title']} — {it['page']}" for it in items]
    js = get_plotlyjs()
    buttons = "".join(
        f'<button onclick="openChart({k})" title="{_esc(t)}">↗️ {_esc(t[:60])}</button>' for k, t in enumerate(titles))
    return f"""<!doctype html><html><head><meta charset="utf-8"><style>
body{{font-family:sans-serif;margin:0}} button{{margin:3px;padding:6px 10px;border:1px solid #ccc;border-radius:6px;
background:#fff;cursor:pointer;font-size:13px}} button:hover{{background:#eef5f8}}</style></head><body>
<div>{buttons}<button onclick="for(let k=0;k<FIGS.length;k++)openChart(k)">↗️ Open all ({len(items)})</button></div>
<script id="pjs" type="text/plain">{_esc_script(js)}</script>
<script>
const FIGS = {_js(figs)};
const TITLES = {_js(titles)};
function openChart(k){{
  const pjs = document.getElementById('pjs').textContent;
  const html = '<!doctype html><html><head><meta charset="utf-8"><title>' + TITLES[k].replace(/</g,'&lt;') +
    '</title><style>html,body{{margin:0;height:100%}}#c{{width:100vw;height:100vh}}</style></head><body>' +
    '<div id="c"></div><script>' + pjs + '<\\/script><script>const f=' + JSON.stringify(FIGS[k]) +
    ';Plotly.newPlot("c",f.data,f.layout,{{responsive:true,displaylogo:false,displayModeBar:false}});<\\/script></body></html>';
  const url = URL.createObjectURL(new Blob([html], {{type: 'text/html'}}));
  const w = window.open(url, '_blank');
  if (!w) alert('The browser blocked the new tab: allow pop-ups for this page.');
}}
</script></body></html>"""


def _esc(s):
    return str(s).replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;").replace('"', "&quot;")


def _js(obj):
    """JSON for inside a <script>: '</' and HTML-special characters escaped, so no text can end the script."""
    return (json.dumps(obj).replace("<", "\\u003c").replace(">", "\\u003e").replace("&", "\\u0026")
            .replace("\u2028", "\\u2028").replace("\u2029", "\\u2029"))


def _esc_script(js):
    return js.replace("</script", "<\\/script")
