"""Instrument exports read without reformatting in Excel.

- Plate readers (Tecan i-control/Magellan, BMG MARS, BioTek Gen5, Molecular Devices SoftMax Pro, others): every
  8 × 12 block (rows A–H, columns 1–12) in every sheet, with its label (wavelength, read, cycle, plate), plus
  "Well / value" lists (A1 or A01) and kinetic exports with one column per well.
- Report tables (ICP-MS: Agilent MassHunter, Thermo Qtegra, PerkinElmer Syngistix; GC-MS / LC-MS quantitation:
  MassHunter Quant, ChemStation, TargetLynx, Chromeleon …): two or three header rows (element or compound, then
  unit or result type) are joined into one column name, units and '<LOD'-type text are handled, empty columns are
  dropped, and the sample-name and sample-type columns are recognised.
"""

import csv
import io
import re

import numpy as np
import pandas as pd

ROWS = list("ABCDEFGH")
COLS = [str(c) for c in range(1, 13)]


def _num(v):
    if v is None:
        return None
    if isinstance(v, (int, float, np.integer, np.floating)):
        return None if (isinstance(v, float) and np.isnan(v)) else float(v)
    s = str(v).strip().replace("−", "-")
    if not s or s.lower() in ("nan", "none"):
        return None
    s2 = s.replace(",", ".") if s.count(",") == 1 and "." not in s else s.replace(",", "")
    try:
        return float(s2)
    except ValueError:
        return None


def read_sheets(data, name):
    """All sheets of an Excel file, or the one table of a CSV/TXT file, as raw cell grids (no header)."""
    if name.lower().endswith((".xlsx", ".xlsm", ".xls")):
        book = pd.read_excel(io.BytesIO(data), sheet_name=None, header=None)
        return {k: v for k, v in book.items() if not v.empty}
    text = data.decode("utf-8-sig", "replace") if isinstance(data, (bytes, bytearray)) else str(data)
    sep = "\t" if text.count("\t") > text.count(";") and text.count("\t") > text.count(",") / 3 else \
        (";" if text.count(";") > text.count(",") / 2 else ",")
    rows = list(csv.reader(io.StringIO(text), delimiter=sep))  # quoted fields may hold the separator
    width = max((len(r) for r in rows), default=0)
    return {name: pd.DataFrame([r + [""] * (width - len(r)) for r in rows])}


# ------------------------------------------------------------------------------------------------ plates
def _label_above(raw, i, j):
    """The nearest non-numeric text above or left of a plate block (e.g. 'Read 1:600', 'Label1', 'Cycle 3')."""
    for r in range(i - 1, max(i - 6, -1), -1):
        for c in range(0, min(raw.shape[1], j + 14)):
            v = raw.iat[r, c]
            if isinstance(v, str) and v.strip() and _num(v) is None and v.strip() not in ("<>",) + tuple(ROWS) \
                    and not re.match(r"temp", v.strip(), re.I):
                return v.strip()[:60]
    return ""


def find_plates(raw, sheet=""):
    """8 × 12 blocks in one raw sheet. Recognises a column with A…H followed by 12 numbers, and also 8 rows of
    12 numbers below a 1…12 header (SoftMax-style, with or without a temperature column)."""
    out = []
    n_r, n_c = raw.shape
    vals = raw.to_numpy(object)
    used = set()
    for i in range(n_r - 7):
        for j in range(n_c):
            if (i, j) in used:
                continue
            col = [str(vals[i + k, j]).strip().upper() for k in range(8)]
            if col == ROWS and j + 12 < n_c:
                block = [[_num(vals[i + k, j + 1 + m]) for m in range(12)] for k in range(8)]
                if all(v is not None for row in block for v in row):
                    out.append((_join(sheet, _label_above(raw, i, j)), pd.DataFrame(block, index=ROWS, columns=COLS)))
                    used.update((i + k, j) for k in range(8))
    if out:
        return out
    # numeric 8 × 12 blocks without row letters (below a 1..12 header, or a bare block)
    for i in range(n_r - 7):
        for j in range(n_c - 11):
            block = [[_num(vals[i + k, j + m]) for m in range(12)] for k in range(8)]
            if all(v is not None for row in block for v in row):
                if np.allclose(block[0], np.arange(1, 13)):  # the 1…12 header itself
                    continue
                out.append((_join(sheet, _label_above(raw, i, j)), pd.DataFrame(block, index=ROWS, columns=COLS)))
                return out
    return out


def _join(a, b):
    return " · ".join(x for x in (a, b) if x)


WELL = re.compile(r"^\s*([A-Ha-h])\s*0?([1-9]|1[0-2])\s*$")


def plates_from_long(df):
    """'Well' + value columns (A1 or A01; BMG, Gen5 'Well' lists): one plate per numeric value column."""
    wcol = next((c for c in df.columns if str(c).strip().lower() in ("well", "well id", "wells", "position")), None)
    if wcol is None:
        return []
    out = []
    for c in df.columns:
        if c == wcol:
            continue
        v = pd.to_numeric(df[c], errors="coerce")
        if v.notna().sum() < 8:
            continue
        g = pd.DataFrame(np.nan, index=ROWS, columns=COLS)
        for w, x in zip(df[wcol], v):
            m = WELL.match(str(w))
            if m and pd.notna(x):
                g.loc[m.group(1).upper(), m.group(2)] = float(x)
        if g.notna().sum().sum() >= 8:
            out.append((str(c), g))
    return out


def kinetic_wells(df):
    """Kinetic exports with a time column and one column per well (A1 … H12): returns (time, {well: series})."""
    wells = {c: c for c in df.columns if WELL.match(str(c))}
    if len(wells) < 8:
        return None
    tcol = next((c for c in df.columns if re.search(r"time|cycle|min|sec|hour", str(c), re.I)), df.columns[0])
    return df[tcol], {WELL.match(str(c)).group(1).upper() + WELL.match(str(c)).group(2): pd.to_numeric(df[c],
                                                                                                         errors="coerce")
                      for c in wells}


def all_plates(data, name):
    """Every plate in a file: [(label, 8 × 12 DataFrame)]."""
    out = []
    for sheet, raw in read_sheets(data, name).items():
        label = sheet if len(read_sheets(data, name)) > 1 else ""
        found = find_plates(raw, label)
        if not found:
            table = headed_table(raw)
            if table is not None:
                found = [(_join(label, lb), g) for lb, g in plates_from_long(table)]
        out += found
    return out


# ------------------------------------------------------------------------------------------------ report tables
def _is_text_row(row):
    vals = [v for v in row if not (v is None or (isinstance(v, float) and np.isnan(v)) or str(v).strip() == "")]
    return bool(vals) and sum(_num(v) is None for v in vals) >= 0.6 * len(vals)


def headed_table(raw, max_header=3, below="keep"):
    """A table from a raw sheet: skips title/metadata lines, joins up to `max_header` header rows (forward-filling
    merged cells across columns) and returns a DataFrame with numeric columns converted. Below-limit entries
    ('<0.1', 'n.d.') are kept as written (below='keep', for ROS and the missing-values tool) or left empty."""
    raw = raw.dropna(how="all").dropna(axis=1, how="all").reset_index(drop=True)
    if raw.empty:
        return None
    rows = raw.to_numpy(object)
    width = raw.shape[1]
    filled = [sum(str(v).strip() not in ("", "nan", "None") for v in r) for r in rows]
    # first data row: a row with numbers in several columns, after at least one text row
    start = next((i for i in range(1, len(rows)) if sum(_num(v) is not None for v in rows[i]) >= max(1, width // 4)
                  and filled[i] >= max(2, width // 3)), None)
    if start is None:
        return None
    hdr_rows = [i for i in range(max(0, start - max_header), start) if _is_text_row(rows[i]) and
                filled[i] >= max(2, width // 3)]
    if not hdr_rows:
        return None
    names = []
    layers = []
    for i in hdr_rows:
        layer, last = [], ""
        for v in rows[i]:
            s = "" if str(v).strip() in ("nan", "None") else str(v).strip()
            if s:
                last = s
            layer.append(s if s else (last if i != hdr_rows[-1] else ""))  # forward-fill merged upper headers
        layers.append(layer)
    for j in range(width):
        parts = [lay[j] for lay in layers if lay[j]]
        parts = [q for k, q in enumerate(parts) if not any(q.lower() in r.lower() for r in parts[k + 1:])]
        nm = " ".join(dict.fromkeys(parts)) or f"Column {j + 1}"
        names.append(re.sub(r"\s+", " ", nm))
    seen = {}
    uniq = []
    for nm in names:
        seen[nm] = seen.get(nm, 0) + 1
        uniq.append(nm if seen[nm] == 1 else f"{nm} ({seen[nm]})")
    body = pd.DataFrame(rows[start:], columns=uniq)
    body = body.loc[~body.apply(lambda r: all(str(v).strip() in ("", "nan", "None") for v in r), axis=1)]
    below_lod, below_mode = {}, below
    for c in body.columns:
        conv = body[c].map(_num).astype(float)
        text = body[c].astype(str).str.strip()
        below = text.str.match(r"^(<|n\.?d\.?$|nd$|bdl|<lod|<loq|<dl)", case=False)
        given = (text.ne("") & text.ne("nan") & text.ne("None")).sum()
        if conv.notna().sum() + below.sum() >= 0.6 * max(1, given) and conv.notna().any():
            body[c] = conv.where(~below) if below_mode == "empty" or not below.any() else \
                conv.astype(object).where(~below, text)
            if below.any():
                below_lod[c] = int(below.sum())
    body = body.dropna(axis=1, how="all").reset_index(drop=True)
    body.attrs["below_lod"] = below_lod
    return body


def report_table(data, name, sheet=None, below="keep"):
    """The main table of an instrument report (largest headed table among the sheets) and notes about it."""
    best, notes = None, []
    for sh, raw in read_sheets(data, name).items():
        if sheet and sh != sheet:
            continue
        t = headed_table(raw, below=below)
        if t is not None and (best is None or t.size > best[1].size):
            best = (sh, t)
    if best is None:
        raise ValueError("No table with header rows and numbers was found.")
    sh, t = best
    samp = next((c for pat in (r"sample.?name|sample id", r"^sample$|^name$", r"data file")
                 for c in t.columns if re.search(pat, c, re.I)), None)
    typ = next((c for c in t.columns if re.search(r"^type$|sample type|^level$", c, re.I)), None)
    if samp:
        notes.append(f"Sample names: '{samp}'")
    if typ:
        notes.append(f"Sample types: '{typ}' ({', '.join(map(str, t[typ].dropna().astype(str).unique()[:6]))})")
    if t.attrs.get("below_lod"):
        notes.append(("Below the limit (left empty): " if below == "empty" else "Below the limit (kept as written): ") + ", ".join(f"{c} ({n})" for c, n in
                                                                         t.attrs["below_lod"].items()))
    unit_cols = [c for c in t.columns if re.search(r"\[(ppb|ppm|ppt|µg/l|ug/l|mg/l|ng/ml|cps)\]|conc", c, re.I)]
    if unit_cols:
        notes.append(f"{len(unit_cols)} concentration/intensity columns")
    return t, sh, notes
