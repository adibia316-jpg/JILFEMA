"""Exports of the compound property table — Excel, Word, PDF and PNG — with the chosen columns in the chosen order
and, optionally, a '2D structure' column with the drawn structure of each compound."""

import io

import numpy as np
import pandas as pd

STRUCT = "2D structure"


def structure_png(smiles, width=260, height=180):
    """PNG bytes of a 2D structure (RDKit), or None."""
    try:
        from rdkit import Chem
        from rdkit.Chem.Draw import rdMolDraw2D
        m = Chem.MolFromSmiles(str(smiles))
        if m is None:
            return None
        d = rdMolDraw2D.MolDraw2DCairo(width, height)
        d.drawOptions().clearBackground = True
        d.DrawMolecule(m)
        d.FinishDrawing()
        return d.GetDrawingText()
    except Exception:  # noqa: BLE001 - a structure that cannot be drawn is left empty
        return None


def _text(v):
    if v is None or (isinstance(v, float) and not np.isfinite(v)):
        return ""
    if isinstance(v, float):
        return f"{v:.4g}" if abs(v) < 1e-3 or abs(v) >= 1e5 else f"{v:.4f}".rstrip("0").rstrip(".")
    return str(v)


def _is_mass(col):
    return "mass" in col.lower() or col.startswith("[M")


def _cell(r, c):
    v = r.get(c)
    if _is_mass(c) and isinstance(v, (float, np.floating)) and np.isfinite(v):
        return f"{v:.4f}"
    return _text(v)


def _cols(df, columns):
    return [c for c in columns if c == STRUCT or c in df.columns]


def to_excel(df, columns, title="Compound properties", notes=""):
    """Excel workbook with the table; a '2D structure' column holds the pictures."""
    from openpyxl import Workbook
    from openpyxl.drawing.image import Image as XLImage
    from openpyxl.styles import Alignment, Font, PatternFill
    from openpyxl.utils import get_column_letter
    cols = _cols(df, columns)
    wb = Workbook()
    ws = wb.active
    ws.title = "Compounds"
    ws.append([title])
    ws["A1"].font = Font(bold=True, size=13)
    ws.append(cols)
    head = PatternFill("solid", fgColor="1F6F8B")
    for k in range(1, len(cols) + 1):
        c = ws.cell(row=2, column=k)
        c.font, c.fill = Font(bold=True, color="FFFFFF"), head
        c.alignment = Alignment(wrap_text=True, vertical="center", horizontal="center")
    has_struct = STRUCT in cols
    for i, (_, r) in enumerate(df.iterrows(), start=3):
        for k, c in enumerate(cols, start=1):
            if c == STRUCT:
                continue
            v = r.get(c)
            if _is_mass(c) and isinstance(v, (float, np.floating)) and np.isfinite(v):
                ws.cell(row=i, column=k).number_format = "0.0000"
            ws.cell(row=i, column=k, value=None if v is None or (isinstance(v, float) and not np.isfinite(v)) else
                    (v if isinstance(v, (int, float, np.integer, np.floating)) else str(v)))
            ws.cell(row=i, column=k).alignment = Alignment(wrap_text=True, vertical="center")
        if has_struct:
            png = structure_png(r.get("SMILES", ""), 220, 150)
            if png:
                img = XLImage(io.BytesIO(png))
                img.width, img.height = 165, 112
                ws.add_image(img, f"{get_column_letter(cols.index(STRUCT) + 1)}{i}")
            ws.row_dimensions[i].height = 88
    for k, c in enumerate(cols, start=1):
        width = 25 if c == STRUCT else min(45, max(10, len(c) + 2, *(len(_text(v)) + 2 for v in df.get(c, []))))
        ws.column_dimensions[get_column_letter(k)].width = width
    ws.freeze_panes = "B3"
    if notes:
        ws.cell(row=len(df) + 4, column=1, value=notes).alignment = Alignment(wrap_text=False)
    buf = io.BytesIO()
    wb.save(buf)
    return buf.getvalue()


def to_docx(df, columns, title="Compound properties", notes=""):
    """Word document (landscape) with the table; structures as pictures in their cells."""
    from docx import Document
    from docx.enum.section import WD_ORIENT
    from docx.oxml import OxmlElement
    from docx.oxml.ns import qn
    from docx.shared import Cm, Pt, RGBColor
    cols = _cols(df, columns)
    doc = Document()
    sec = doc.sections[0]
    sec.orientation = WD_ORIENT.LANDSCAPE
    sec.page_width, sec.page_height = Cm(29.7), Cm(21.0)
    for m in ("left_margin", "right_margin", "top_margin", "bottom_margin"):
        setattr(sec, m, Cm(1.2))
    doc.add_heading(title, level=1)
    t = doc.add_table(rows=1, cols=len(cols))
    t.style = "Table Grid"
    size = Pt(7 if len(cols) > 12 else 8)
    for k, c in enumerate(cols):
        cell = t.rows[0].cells[k]
        cell.text = ""
        run = cell.paragraphs[0].add_run(c)
        run.bold, run.font.size = True, size
        run.font.color.rgb = RGBColor(0xFF, 0xFF, 0xFF)
        shade = OxmlElement("w:shd")
        shade.set(qn("w:fill"), "1F6F8B")
        cell._tc.get_or_add_tcPr().append(shade)
    tr = t.rows[0]._tr.get_or_add_trPr()  # repeat the header row on every page
    rep = OxmlElement("w:tblHeader")
    rep.set(qn("w:val"), "true")
    tr.append(rep)
    for _, r in df.iterrows():
        row = t.add_row().cells
        for k, c in enumerate(cols):
            row[k].text = ""
            p = row[k].paragraphs[0]
            if c == STRUCT:
                png = structure_png(r.get("SMILES", ""), 300, 210)
                if png:
                    p.add_run().add_picture(io.BytesIO(png), width=Cm(3.0))
            else:
                p.add_run(_cell(r, c)).font.size = size
    if notes:
        para = doc.add_paragraph()
        para.add_run(notes).font.size = Pt(7.5)
    buf = io.BytesIO()
    doc.save(buf)
    return buf.getvalue()


def to_pdf(df, columns, title="Compound properties", notes="", page="A4"):
    """PDF (landscape A4 or A3), header repeated on every page; structures as pictures."""
    from reportlab.lib import colors
    from reportlab.lib.pagesizes import A3, A4, landscape
    from reportlab.lib.styles import ParagraphStyle, getSampleStyleSheet
    from reportlab.lib.units import cm
    from reportlab.platypus import Image, LongTable, Paragraph, SimpleDocTemplate, Spacer, TableStyle
    cols = _cols(df, columns)
    size = landscape(A3 if page == "A3" else A4)
    buf = io.BytesIO()
    doc = SimpleDocTemplate(buf, pagesize=size, leftMargin=1 * cm, rightMargin=1 * cm, topMargin=1 * cm,
                            bottomMargin=1 * cm, title=title)
    fs = 6.5 if len(cols) > 12 else 7.5
    cell = ParagraphStyle("c", fontName="Helvetica", fontSize=fs, leading=fs + 1.5)
    headst = ParagraphStyle("h", parent=cell, fontName="Helvetica-Bold", textColor=colors.white)
    avail = size[0] - 2 * cm
    sw = 3.0 * cm if STRUCT in cols else 0
    other = [c for c in cols if c != STRUCT]
    weights = np.array([max(4, min(24, max([len(c) * 0.6] + [len(_text(v)) for v in df.get(c, [])]))) for c in other],
                       float)
    widths = dict(zip(other, (avail - sw) * weights / weights.sum()))
    data = [[Paragraph(c, headst) for c in cols]]
    for _, r in df.iterrows():
        line = []
        for c in cols:
            if c == STRUCT:
                png = structure_png(r.get("SMILES", ""), 300, 210)
                line.append(Image(io.BytesIO(png), width=sw - 0.2 * cm, height=(sw - 0.2 * cm) * 0.7) if png else "")
            else:
                line.append(Paragraph(_cell(r, c).replace("&", "&amp;").replace("<", "&lt;"), cell))
        data.append(line)
    tab = LongTable(data, colWidths=[sw if c == STRUCT else widths[c] for c in cols], repeatRows=1)
    tab.setStyle(TableStyle([("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#1F6F8B")),
                             ("GRID", (0, 0), (-1, -1), 0.25, colors.HexColor("#999999")),
                             ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
                             ("ROWBACKGROUNDS", (0, 1), (-1, -1), [colors.white, colors.HexColor("#F3F7F9")])]))
    story = [Paragraph(title, getSampleStyleSheet()["Heading2"]), tab]
    if notes:
        story += [Spacer(1, 6), Paragraph(notes.replace("&", "&amp;").replace("<", "&lt;").replace("\n", "<br/>"),
                                          ParagraphStyle("n", parent=cell, fontSize=6.5))]
    doc.build(story)
    return buf.getvalue()


def to_png(df, columns, title="Compound properties", dpi=200):
    """The table as one PNG picture (for slides or posters), structures drawn in their cells."""
    from matplotlib import font_manager
    from PIL import Image, ImageDraw, ImageFont
    cols = _cols(df, columns)
    k = dpi / 100
    fp = font_manager.findfont("DejaVu Sans")
    font = ImageFont.truetype(fp, int(11 * k))
    bold = ImageFont.truetype(font_manager.findfont(font_manager.FontProperties(family="DejaVu Sans",
                                                                                 weight="bold")), int(11 * k))
    big = ImageFont.truetype(fp, int(16 * k))
    pad = int(6 * k)
    sw, sh = int(160 * k), int(110 * k)

    def tw(s, f):
        return int(f.getlength(s))
    widths = []
    for c in cols:
        if c == STRUCT:
            widths.append(sw + 2 * pad)
        else:
            w = max([tw(c, bold)] + [tw(_text(v), font) for v in df.get(c, [])])
            widths.append(min(w, int(260 * k)) + 2 * pad)
    row_h = (sh if STRUCT in cols else int(18 * k)) + 2 * pad
    head_h = int(26 * k)
    W, H = sum(widths) + 2 * pad, int(34 * k) + head_h + row_h * len(df) + 2 * pad
    from jilfema.image_export import check_pixels
    check_pixels(W, H)
    img = Image.new("RGB", (W, H), "white")
    d = ImageDraw.Draw(img)
    d.text((pad, pad), title, fill="black", font=big)
    y = int(34 * k)
    x = pad
    for c, w in zip(cols, widths):
        d.rectangle([x, y, x + w, y + head_h], fill="#1F6F8B", outline="#999999")
        d.text((x + pad, y + (head_h - int(12 * k)) // 2), _fit(c, w - 2 * pad, bold, tw), fill="white", font=bold)
        x += w
    y += head_h
    for i, (_, r) in enumerate(df.iterrows()):
        x = pad
        fill = "white" if i % 2 == 0 else "#F3F7F9"
        for c, w in zip(cols, widths):
            d.rectangle([x, y, x + w, y + row_h], fill=fill, outline="#BBBBBB")
            if c == STRUCT:
                png = structure_png(r.get("SMILES", ""), sw, sh)
                if png:
                    img.paste(Image.open(io.BytesIO(png)).convert("RGB"), (x + pad, y + pad))
            else:
                d.text((x + pad, y + (row_h - int(12 * k)) // 2), _fit(_cell(r, c), w - 2 * pad, font, tw),
                       fill="black", font=font)
            x += w
        y += row_h
    buf = io.BytesIO()
    img.save(buf, "PNG", dpi=(dpi, dpi))
    return buf.getvalue()


def _fit(s, width, font, tw):
    if tw(s, font) <= width:
        return s
    while s and tw(s + "…", font) > width:
        s = s[:-1]
    return s + "…"


def notes_text(ph):
    return ("Masses exact (monoisotopic; adducts with the electron mass). Molecular weight from IUPAC atomic "
            "weights. Log Kow: Wildman–Crippen estimate; water solubility: ESOL estimate (Delaney 2004); pKa: "
            f"functional-group estimate unless replaced by measured / CompTox values; speciation and log D at pH {ph:g} "
            "from the pKa values (log D = log Kow + log10 neutral fraction). Quantifier / qualifier ions: spectral "
            "library, typical literature MRM transitions (nominal m/z) or predicted neutral losses — confirm with "
            "reference standards. Made with JILFEMA.")


def frame_for_export(df, columns):
    """The rows with the chosen columns (plus SMILES, needed to draw the structures)."""
    keep = [c for c in columns if c != STRUCT and c in df.columns]
    out = df[keep].copy()
    if STRUCT in columns and "SMILES" in df.columns:
        out["SMILES"] = df["SMILES"]
    return out


__all__ = ["STRUCT", "structure_png", "to_excel", "to_docx", "to_pdf", "to_png", "notes_text", "frame_for_export",
           "pd"]
