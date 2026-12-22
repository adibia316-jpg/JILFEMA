"""Report basket and exports: Excel (.xlsx), Word (.docx), PDF and interactive HTML.

Tables and charts are added to a basket kept in the session; the Report page orders them,
adds notes and builds the files. Charts become PNG images through Kaleido, which needs a
Chrome-based browser (Chrome, Edge or Chromium) on the computer; HTML reports do not.
"""

import datetime as dt
import hashlib
import html
import io
import os
import re
import shutil
import tempfile
import uuid

import numpy as np
import pandas as pd
import plotly.io as pio
import streamlit as st

from jilfema.platform import IS_BROWSER

# Streamlit makes its own template the default; its colours are placeholders (#000001, …) that only
# the browser replaces, so exported images and reports would come out black. Use a real template.
pio.templates.default = "simple_white"

# ---------------------------------------------------------------- basket

def items():
    return st.session_state.setdefault("report_items", [])


def add(kind, title, data, note=""):
    item = {"id": uuid.uuid4().hex, "kind": kind, "title": title, "note": note,
            "module": st.session_state.get("current_page", ""), "added": dt.datetime.now().strftime("%H:%M")}
    if item["module"] == "MS identification" and st.session_state.get("qb_result_revision") and str(st.session_state.get("ms_function", "")).endswith("Quantitation batch (many samples & compounds)"):
        item["batch_revision"] = st.session_state["qb_result_revision"]
    if kind == "table":
        item["data"] = data.copy()
    elif kind == "figure":
        item["data"] = data.to_json()
    else:
        item["data"] = str(data)
    items().append(item)
    from jilfema import activity
    activity.log("Added to report", f"{kind}: {title}")


def figure(item):
    return pio.from_json(item["data"])


def next_key(prefix):
    """Widget keys that are unique within one run of the script and stable across reruns."""
    n = st.session_state.get("_seq", 0) + 1
    st.session_state["_seq"] = n
    return f"{prefix}_{n}"


def pretty_name(name):
    return re.sub(r"[_]+", " ", str(name)).strip().capitalize()


# ---------------------------------------------------------------- formatting

def fmt_cell(v):
    if v is None or (isinstance(v, float) and np.isnan(v)):
        return ""
    if isinstance(v, (float, np.floating)):
        if v != 0 and (abs(v) < 1e-4 or abs(v) >= 1e6):
            return f"{v:.4g}"
        return f"{v:.4f}".rstrip("0").rstrip(".") if abs(v) < 1000 else f"{v:,.2f}"
    return str(v)


def table_rows(df, max_rows=None):
    """Header + rows as strings, with the index as the first column when it carries information."""
    show_index = not isinstance(df.index, pd.RangeIndex)
    d = df.reset_index() if show_index else df
    if max_rows:
        d = d.head(max_rows)
    header = [str(c) if not str(c).startswith("index") else "" for c in d.columns]
    return [header] + [[fmt_cell(v) for v in row] for row in d.itertuples(index=False)]


def excel_bytes(sheets):
    """sheets: list of (name, DataFrame). Bold headers, autofit widths, frozen header row."""
    from openpyxl.styles import Font, PatternFill
    from openpyxl.utils import get_column_letter
    bio = io.BytesIO()
    used = set()
    with pd.ExcelWriter(bio, engine="openpyxl") as xw:
        for name, df in sheets:
            base = re.sub(r"[\[\]\*\?/\\:]", "", str(name))[:28] or "Sheet"
            sheet, i = base, 2
            while sheet.lower() in used:
                sheet, i = f"{base[:26]} {i}", i + 1
            used.add(sheet.lower())
            show_index = not isinstance(df.index, pd.RangeIndex)
            df.to_excel(xw, sheet_name=sheet, index=show_index)
            ws = xw.sheets[sheet]
            for cell in ws[1]:
                cell.font = Font(bold=True, color="FFFFFF")
                cell.fill = PatternFill("solid", fgColor="1F6F8B")
            ws.freeze_panes = "A2"
            for col in ws.columns:
                width = max(len(str(c.value)) if c.value is not None else 0 for c in col[:200])
                ws.column_dimensions[get_column_letter(col[0].column)].width = min(max(10, width + 2), 50)
    return bio.getvalue()


# ---------------------------------------------------------------- chart images

BROWSER_CANDIDATES = [
    r"C:\Program Files\Google\Chrome\Application\chrome.exe",
    r"C:\Program Files (x86)\Google\Chrome\Application\chrome.exe",
    os.path.expandvars(r"%LOCALAPPDATA%\Google\Chrome\Application\chrome.exe"),
    r"C:\Program Files (x86)\Microsoft\Edge\Application\msedge.exe",
    r"C:\Program Files\Microsoft\Edge\Application\msedge.exe",
    "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome",
    "/Applications/Microsoft Edge.app/Contents/MacOS/Microsoft Edge",
    "/Applications/Chromium.app/Contents/MacOS/Chromium",
]


def find_browser():
    """Path of a Chrome-based browser for Kaleido, or None (Kaleido may still find its own copy)."""
    if os.environ.get("BROWSER_PATH") and os.path.exists(os.environ["BROWSER_PATH"]):
        return os.environ["BROWSER_PATH"]
    for name in ("google-chrome", "google-chrome-stable", "chromium", "chromium-browser", "microsoft-edge", "chrome"):
        p = shutil.which(name)
        if p:
            return p
    for p in BROWSER_CANDIDATES:
        if p and os.path.exists(p):
            return p
    return None


def chart_engine_status():
    """(ok, message). Tries a tiny export once per session and remembers the answer."""
    if "chart_engine" in st.session_state:
        return st.session_state["chart_engine"]
    if IS_BROWSER:
        st.session_state["chart_engine"] = (False, "Interactive chart images need a computer with Chrome or Edge; "
                                                   "simplified images are drawn instead.")
        return st.session_state["chart_engine"]
    browser = find_browser()
    try:
        from jilfema.chart_probe import check
        check(browser)
        if browser:
            os.environ["BROWSER_PATH"] = browser
        status = (True, f"Chart images enabled{f' (using {os.path.basename(browser)})' if browser else ''}.")
    except Exception as e:  # noqa: BLE001 - any failure means images are unavailable
        status = (False, f"Charts cannot be converted to images: {str(e).strip().splitlines()[0][:160]}")
    st.session_state["chart_engine"] = status
    return status


def render_images(figs, scale=2, width=900, height=520, dpi=None):
    """PNG bytes for each figure (None where it failed), cached by figure content."""
    from jilfema.image_export import check_pixels, raster_bytes
    dpi = float(dpi if dpi is not None else scale * 96)
    scale = dpi / 96
    check_pixels(round(width * scale), round(height * scale))
    cache = st.session_state.setdefault("_img_cache", {})
    simplified = st.session_state.setdefault("_simplified_images", set())
    keys = [hashlib.sha1((f.to_json() + repr((width, height, dpi))).encode()).hexdigest() for f in figs]
    todo = [(k, f) for k, f in zip(keys, figs) if k not in cache]
    if todo and chart_engine_status()[0]:
        with tempfile.TemporaryDirectory() as tmp:
            paths = [os.path.join(tmp, f"{i}.png") for i in range(len(todo))]
            prepared = []
            for _, f in todo:
                g = pio.from_json(f.to_json())
                g.update_layout(width=width, height=height, template=g.layout.template or "simple_white")
                prepared.append(g)
            try:
                pio.write_images(prepared, paths, format="png", scale=scale, width=width, height=height)
                for (k, _), p in zip(todo, paths):
                    with open(p, "rb") as fh:
                        cache[k] = raster_bytes(fh.read(), dpi, expected=(round(width*scale), round(height*scale)))
            except Exception:  # noqa: BLE001 - fall back to one at a time so one bad chart doesn't sink all
                for (k, _), g in zip(todo, prepared):
                    try:
                        cache[k] = raster_bytes(g.to_image(format="png", scale=scale), dpi, expected=(round(width*scale), round(height*scale)))
                    except Exception:  # noqa: BLE001
                        cache[k] = None
    for k, f in zip(keys, figs):
        if cache.get(k) is None:
            simplified.add(k)
            cache[k] = mpl_image(f, width, height, dpi=dpi)  # simplified drawing when Chrome/Kaleido is not available
    st.session_state["_last_image_modes"] = [
        "Missing" if cache.get(k) is None else "Simplified" if k in simplified else "Full"
        for k in keys
    ]
    return [cache.get(k) for k in keys]


def _arr(v, dtype=None):
    """Plotly data as a numpy array, including its compact binary form {'dtype': ..., 'bdata': base64}."""
    if isinstance(v, dict) and "bdata" in v:
        import base64
        a = np.frombuffer(base64.b64decode(v["bdata"]), dtype=np.dtype(v["dtype"]))
        if "shape" in v:
            a = a.reshape([int(n) for n in str(v["shape"]).split(",")])
        return a.astype(dtype) if dtype else a
    return np.asarray(v, dtype=dtype)


def _mcolor(c):
    """Plotly colour ('#1f6f8b', 'rgb(1,2,3)', 'rgba(1,2,3,0.5)', named) as something matplotlib accepts."""
    m = re.match(r"rgba?\(([^)]*)\)", str(c).replace(" ", ""))
    if m:
        v = [float(x) for x in m.group(1).split(",")]
        return tuple(x / 255 for x in v[:3]) + ((v[3],) if len(v) > 3 else ())
    return c


def mpl_image(fig, width=900, height=520, dpi=150):
    """Redraw a Plotly figure with matplotlib (lines, markers, bars, filled bands, error bars, log axes, titles,
    legend, horizontal/vertical reference lines). Returns PNG bytes, or None for chart types it cannot draw
    (heatmaps, 3D, ternary, pie, subplots, box/violin)."""
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        return None
    lay = fig.layout
    if lay.images or any(t.type not in ("scatter", "scattergl", "bar", None) for t in fig.data) or "xaxis2" in lay.to_plotly_json():
        return None
    colors = list(pio.templates["plotly"].layout.colorway)
    from jilfema.image_export import check_pixels
    check_pixels(round(width / 96 * dpi), round(height / 96 * dpi))
    fig_m, ax = plt.subplots(figsize=(width / 96, height / 96), dpi=dpi)
    try:
        for i, t in enumerate(fig.data):
            if t.x is None or t.y is None:
                continue
            horizontal = t.type == "bar" and t.orientation == "h"
            x, y = (_arr(t.x, float), _arr(t.y)) if horizontal else (_arr(t.x), _arr(t.y, float))
            col = (t.marker.color if isinstance(t.marker.color, str) else None) or \
                  (t.line.color if getattr(t, "line", None) and isinstance(t.line.color, str) else None) or colors[i % len(colors)]
            col = _mcolor(col)
            label = t.name if t.showlegend is not False and t.name else None
            if t.type == "bar":
                if horizontal:
                    ax.barh(y, x, color=col, label=label, capsize=3,
                            xerr=_arr(t.error_x.array, float) if t.error_x and t.error_x.array is not None else None)
                    continue
                ax.bar(x, y, color=col, label=label, capsize=3,
                       yerr=_arr(t.error_y.array, float) if t.error_y and t.error_y.array is not None else None)
                continue
            if t.fill == "toself":
                fc = _mcolor(t.fillcolor) if isinstance(t.fillcolor, str) else col
                ax.fill(x, y, color=fc, alpha=(t.opacity or 0.18) if len(fc) != 4 else 1, lw=0, label=label)
                continue
            mode = t.mode or "lines+markers"
            ls = {"dash": "--", "dot": ":", "dashdot": "-."}.get(t.line.dash if t.line else None, "-")
            ex = _arr(t.error_x.array, float) if t.error_x and t.error_x.array is not None else None
            ey = _arr(t.error_y.array, float) if t.error_y and t.error_y.array is not None else None
            if ex is not None or ey is not None:
                ax.errorbar(x, y, xerr=ex, yerr=ey, fmt="none", ecolor=col, capsize=3, lw=1)
            if "lines" in mode:
                ax.plot(x, y, ls, color=col, lw=(t.line.width or 2) * 0.8, label=label)
                label = None
            if "markers" in mode:
                ax.scatter(x, y, s=(t.marker.size if isinstance(t.marker.size, (int, float)) else 7) ** 2 * 0.6,
                           color=col, label=label, zorder=3, edgecolors="white", linewidths=0.5)
        if lay.xaxis.type == "log":
            ax.set_xscale("log")
        if lay.yaxis.autorange == "reversed":
            ax.invert_yaxis()
        if lay.yaxis.type == "log":
            ax.set_yscale("log")
        for shp in lay.shapes or []:
            if shp.type == "line" and shp.xref == "paper":  # add_hline
                ax.axhline(shp.y0, ls="--", color=_mcolor(shp.line.color or "#888"), lw=1)
            elif shp.type == "line" and shp.yref == "paper":  # add_vline
                ax.axvline(shp.x0, ls="--", color=_mcolor(shp.line.color or "#888"), lw=1)
        title = lay.title.text if lay.title and lay.title.text else ""
        ax.set_title(re.sub(r"<[^>]+>", "", title))
        ax.set_xlabel(re.sub(r"<[^>]+>", "", lay.xaxis.title.text or ""))
        ax.set_ylabel(re.sub(r"<[^>]+>", "", lay.yaxis.title.text or ""))
        if lay.xaxis.range is not None and lay.xaxis.type != "log":
            ax.set_xlim(*lay.xaxis.range)
        if lay.yaxis.range is not None and lay.yaxis.type != "log":
            ax.set_ylim(*lay.yaxis.range)
        for spine in ("top", "right"):
            ax.spines[spine].set_visible(False)
        if ax.get_legend_handles_labels()[0]:
            ax.legend(frameon=False, fontsize=8)
        fig_m.tight_layout()
        buf = io.BytesIO()
        fig_m.savefig(buf, format="png")
        return buf.getvalue()
    except Exception:  # noqa: BLE001 - an unusual chart is simply left out
        return None
    finally:
        plt.close(fig_m)


# ---------------------------------------------------------------- report builders

NUMBER = re.compile(r"^[-−+]?[\d.,]+(e[-+]?\d+)?$")

def meta_lines(meta):
    out = []
    for label in ("Author", "Project / lab", "Data"):
        if meta.get(label):
            out.append(f"{label}: {meta[label]}")
    out.append(f"Date: {meta['Date']}")
    return out


def build_excel(entries, meta, images):
    sheets = [("Report", pd.DataFrame({"": [meta["Title"]] + meta_lines(meta) +
                                      ([meta["Summary"]] if meta.get("Summary") else [])}))]
    contents = []
    n = 0
    for it in entries:
        if it["kind"] == "table":
            n += 1
            sheets.append((f"{n} {it['title']}", it["data"]))
            contents.append({"Sheet": sheets[-1][0][:31], "Item": it["title"], "Module": it["module"],
                             "Notes": it["note"]})
    if contents:
        sheets.insert(1, ("Contents", pd.DataFrame(contents)))
    if meta.get("data") is not None:
        sheets.append(("Data", meta["data"]))
    raw = excel_bytes(sheets)
    figs = [(it, img) for it, img in zip(entries, images) if it["kind"] == "figure" and img]
    if not figs:
        return raw
    from openpyxl import load_workbook
    from openpyxl.drawing.image import Image as XLImage
    from openpyxl.styles import Font
    wb = load_workbook(io.BytesIO(raw))
    ws = wb.create_sheet("Charts")
    row = 1
    for it, img in figs:
        ws.cell(row=row, column=1, value=it["title"]).font = Font(bold=True)
        pic = XLImage(io.BytesIO(img))
        pic.width, pic.height = 720, 416
        ws.add_image(pic, f"A{row + 1}")
        row += 24
    out = io.BytesIO()
    wb.save(out)
    return out.getvalue()


def build_docx(entries, meta, images, landscape=False):
    from docx import Document
    from docx.enum.section import WD_ORIENT
    from docx.enum.text import WD_ALIGN_PARAGRAPH
    from docx.shared import Cm, Pt, RGBColor

    doc = Document()
    sec = doc.sections[0]
    if landscape:
        sec.orientation = WD_ORIENT.LANDSCAPE
        sec.page_width, sec.page_height = sec.page_height, sec.page_width
    for s in doc.sections:
        s.left_margin = s.right_margin = Cm(2)
    width = sec.page_width - sec.left_margin - sec.right_margin
    doc.styles["Normal"].font.name = "Calibri"
    doc.styles["Normal"].font.size = Pt(10.5)

    doc.add_heading(meta["Title"], level=0)
    for line in meta_lines(meta):
        p = doc.add_paragraph(line)
        p.paragraph_format.space_after = Pt(0)
    if meta.get("Summary"):
        doc.add_paragraph()
        doc.add_paragraph(meta["Summary"])

    fig_no = tab_no = 0
    for it, img in zip(entries, images):
        if it["kind"] == "text":
            doc.add_heading(it["title"], level=1)
            if it["data"]:
                doc.add_paragraph(it["data"])
            continue
        doc.add_heading(it["title"], level=2)
        if it["module"]:
            p = doc.add_paragraph(it["module"])
            p.runs[0].font.color.rgb = RGBColor(0x6C, 0x75, 0x7D)
            p.runs[0].font.size = Pt(9)
        if it["kind"] == "table":
            tab_no += 1
            rows = table_rows(it["data"])
            t = doc.add_table(rows=len(rows), cols=len(rows[0]))
            t.style = "Table Grid"
            size = Pt(9 if len(rows[0]) <= 6 else 7.5 if len(rows[0]) <= 10 else 6.5)
            for i, r in enumerate(rows):
                for j, v in enumerate(r):
                    cell = t.cell(i, j)
                    cell.text = v
                    run = cell.paragraphs[0].runs[0] if cell.paragraphs[0].runs else cell.paragraphs[0].add_run("")
                    run.font.size = size
                    if i == 0:
                        run.font.bold = True
                    elif NUMBER.match(v):
                        cell.paragraphs[0].alignment = WD_ALIGN_PARAGRAPH.RIGHT
            cap = doc.add_paragraph(f"Table {tab_no}. {it['title']}")
        else:
            fig_no += 1
            if img:
                doc.add_picture(io.BytesIO(img), width=width)
            else:
                doc.add_paragraph("[Chart image not available — see the HTML report or install Chrome/Edge.]")
            cap = doc.add_paragraph(f"Figure {fig_no}. {it['title']}")
        cap.runs[0].font.italic = True
        cap.runs[0].font.size = Pt(9)
        if it["note"]:
            doc.add_paragraph(it["note"])
    doc.add_paragraph()
    foot = doc.add_paragraph(f"Generated with JILFEMA on {meta['Date']}.")
    foot.runs[0].font.size = Pt(8)
    foot.runs[0].font.color.rgb = RGBColor(0x6C, 0x75, 0x7D)
    bio = io.BytesIO()
    doc.save(bio)
    return bio.getvalue()


FONT_CANDIDATES = [
    ("C:/Windows/Fonts/arial.ttf", "C:/Windows/Fonts/arialbd.ttf"),
    ("C:/Windows/Fonts/calibri.ttf", "C:/Windows/Fonts/calibrib.ttf"),
    ("/System/Library/Fonts/Supplemental/Arial.ttf", "/System/Library/Fonts/Supplemental/Arial Bold.ttf"),
    ("/Library/Fonts/Arial.ttf", "/Library/Fonts/Arial Bold.ttf"),
    ("/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf", "/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf"),
    ("/usr/share/fonts/truetype/liberation/LiberationSans-Regular.ttf",
     "/usr/share/fonts/truetype/liberation/LiberationSans-Bold.ttf"),
]

# used only when no Unicode font is found: Helvetica lacks these characters
ASCII_FALLBACK = {"≥": ">=", "≤": "<=", "−": "-", "α": "alpha", "β": "beta", "λ": "lambda", "π": "pi", "σ": "sigma",
                  "μ": "u", "Δ": "delta", "χ": "chi", "…": "...", "→": "->", "–": "-", "—": "-", "±": "+/-"}


def pdf_fonts():
    from reportlab.pdfbase import pdfmetrics
    from reportlab.pdfbase.ttfonts import TTFont
    for regular, bold in FONT_CANDIDATES:
        if os.path.exists(regular) and os.path.exists(bold):
            try:
                pdfmetrics.registerFont(TTFont("CS-Regular", regular))
                pdfmetrics.registerFont(TTFont("CS-Bold", bold))
                return "CS-Regular", "CS-Bold", True
            except Exception:  # noqa: BLE001 - try the next font
                continue
    return "Helvetica", "Helvetica-Bold", False


def build_pdf(entries, meta, images, landscape=False):
    from reportlab.lib import colors
    from reportlab.lib.pagesizes import A4
    from reportlab.lib.pagesizes import landscape as to_landscape
    from reportlab.lib.styles import ParagraphStyle, getSampleStyleSheet
    from reportlab.lib.units import cm
    from reportlab.platypus import Image, KeepTogether, Paragraph, SimpleDocTemplate, Spacer, Table, TableStyle

    regular, bold, unicode_ok = pdf_fonts()

    def clean(text):
        text = str(text)
        if not unicode_ok:
            for k, v in ASCII_FALLBACK.items():
                text = text.replace(k, v)
        return html.escape(text).replace("\n", "<br/>")

    ss = getSampleStyleSheet()
    body = ParagraphStyle("b", parent=ss["Normal"], fontName=regular, fontSize=10, leading=13)
    small = ParagraphStyle("s", parent=body, fontSize=8, textColor=colors.HexColor("#6c757d"))
    cap = ParagraphStyle("c", parent=body, fontSize=9, fontName=regular, textColor=colors.HexColor("#333333"),
                         spaceBefore=3, spaceAfter=10)
    h0 = ParagraphStyle("h0", parent=ss["Title"], fontName=bold, fontSize=20, alignment=0, spaceAfter=8)
    h1 = ParagraphStyle("h1", parent=ss["Heading1"], fontName=bold, fontSize=15, spaceBefore=12)
    h2 = ParagraphStyle("h2", parent=ss["Heading2"], fontName=bold, fontSize=12.5, spaceBefore=12, spaceAfter=2)

    pagesize = to_landscape(A4) if landscape else A4
    bio = io.BytesIO()
    doc = SimpleDocTemplate(bio, pagesize=pagesize, leftMargin=2 * cm, rightMargin=2 * cm, topMargin=1.8 * cm,
                            bottomMargin=1.8 * cm, title=meta["Title"], author=meta.get("Author", ""))
    width = pagesize[0] - 4 * cm

    def footer(canvas, d):
        canvas.saveState()
        canvas.setFont(regular, 8)
        canvas.setFillColor(colors.HexColor("#6c757d"))
        canvas.drawString(2 * cm, 1.1 * cm, clean(f"{meta['Title']} — JILFEMA, {meta['Date']}")[:120])
        canvas.drawRightString(pagesize[0] - 2 * cm, 1.1 * cm, f"Page {d.page}")
        canvas.restoreState()

    story = [Paragraph(clean(meta["Title"]), h0)]
    story += [Paragraph(clean(line), body) for line in meta_lines(meta)]
    if meta.get("Summary"):
        story += [Spacer(1, 8), Paragraph(clean(meta["Summary"]), body)]
    fig_no = tab_no = 0
    for it, img in zip(entries, images):
        if it["kind"] == "text":
            story.append(Paragraph(clean(it["title"]), h1))
            if it["data"]:
                story.append(Paragraph(clean(it["data"]), body))
            continue
        head = [Paragraph(clean(it["title"]), h2)]
        if it["module"]:
            head.append(Paragraph(clean(it["module"]), small))
        if it["kind"] == "table":
            tab_no += 1
            rows = table_rows(it["data"])
            ncol = len(rows[0])
            fs = 8.5 if ncol <= 6 else 7 if ncol <= 10 else 6
            cell = ParagraphStyle("t", parent=body, fontSize=fs, leading=fs + 2)
            cellb = ParagraphStyle("tb", parent=cell, fontName=bold)
            data = [[Paragraph(clean(v), cellb if i == 0 else cell) for v in r] for i, r in enumerate(rows)]
            t = Table(data, repeatRows=1, colWidths=[width / ncol] * ncol)
            t.setStyle(TableStyle([
                ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#e7f1f4")),
                ("LINEBELOW", (0, 0), (-1, 0), 0.8, colors.HexColor("#1f6f8b")),
                ("ROWBACKGROUNDS", (0, 1), (-1, -1), [colors.white, colors.HexColor("#f7f9fa")]),
                ("GRID", (0, 0), (-1, -1), 0.25, colors.HexColor("#cfd8dc")),
                ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
                ("TOPPADDING", (0, 0), (-1, -1), 2), ("BOTTOMPADDING", (0, 0), (-1, -1), 2)]))
            story += head + [t, Paragraph(clean(f"Table {tab_no}. {it['title']}"), cap)]
        else:
            fig_no += 1
            if img:
                from reportlab.lib.utils import ImageReader
                w, h = ImageReader(io.BytesIO(img)).getSize()
                max_h = pagesize[1] - 3.6 * cm - 3 * cm  # frame height minus room for heading and caption
                pw = min(width, max_h * w / h)
                pic = Image(io.BytesIO(img), width=pw, height=pw * h / w)
                story.append(KeepTogether(head + [pic, Paragraph(clean(f"Figure {fig_no}. {it['title']}"), cap)]))
            else:
                story += head + [Paragraph(clean("[Chart image not available — see the HTML report or install "
                                                 "Chrome/Edge.]"), body)]
        if it["note"]:
            story.append(Paragraph(clean(it["note"]), body))
    doc.build(story, onFirstPage=footer, onLaterPages=footer)
    return bio.getvalue()


def build_html(entries, meta):
    parts = [f"<h1>{html.escape(meta['Title'])}</h1>",
             "".join(f"<div class='meta'>{html.escape(line)}</div>" for line in meta_lines(meta))]
    if meta.get("Summary"):
        parts.append(f"<p>{html.escape(meta['Summary'])}</p>")
    first_fig = True
    fig_no = tab_no = 0
    for it in entries:
        if it["kind"] == "text":
            parts.append(f"<h2>{html.escape(it['title'])}</h2><p>{html.escape(it['data'])}</p>")
            continue
        parts.append(f"<h3>{html.escape(it['title'])}</h3><div class='module'>{html.escape(it['module'])}</div>")
        if it["kind"] == "table":
            tab_no += 1
            rows = table_rows(it["data"])
            head = "".join(f"<th>{html.escape(h)}</th>" for h in rows[0])
            body = "".join("<tr>" + "".join(f"<td>{html.escape(v)}</td>" for v in r) + "</tr>" for r in rows[1:])
            parts.append(f"<table><thead><tr>{head}</tr></thead><tbody>{body}</tbody></table>"
                         f"<div class='cap'>Table {tab_no}. {html.escape(it['title'])}</div>")
        else:
            fig_no += 1
            parts.append(figure(it).to_html(full_html=False, include_plotlyjs="inline" if first_fig else False,
                                            config={"displaylogo": False}))
            parts.append(f"<div class='cap'>Figure {fig_no}. {html.escape(it['title'])}</div>")
            first_fig = False
        if it["note"]:
            parts.append(f"<p>{html.escape(it['note'])}</p>")
    css = """body{font-family:Segoe UI,Calibri,Arial,sans-serif;max-width:1000px;margin:2rem auto;padding:0 1rem;
color:#222;background:#fff}h1{color:#1f6f8b}h3{margin-top:2rem;margin-bottom:.1rem}.meta,.module{color:#6c757d;
font-size:.9rem}table{border-collapse:collapse;width:100%;font-size:.85rem;margin-top:.5rem}th{background:#e7f1f4;
text-align:left}th,td{border:1px solid #cfd8dc;padding:3px 6px}td{text-align:right}td:first-child{text-align:left}
.cap{font-style:italic;font-size:.85rem;margin:.3rem 0 1rem}@media print{h3{break-after:avoid}}"""
    return (f"<!doctype html><html><head><meta charset='utf-8'><title>{html.escape(meta['Title'])}</title>"
            f"<style>{css}</style></head><body>{''.join(parts)}<p class='meta'>Generated with JILFEMA on "
            f"{meta['Date']}.</p></body></html>").encode("utf-8")
