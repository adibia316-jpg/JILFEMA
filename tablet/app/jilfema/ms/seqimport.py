"""Instrument sample lists and vendor quantitation results.

Sample lists (to fill in the batch's sample types, levels and dilution factors automatically):
- Waters MassLynx sample list exported as text/CSV (File → Export in the sample list): FILE_NAME, FILE_TEXT, TYPE
  (Analyte, Standard, QC, Blank …), CONC_A … (concentration of compound A …, the level), optional DILUTION / INJ_VOL;
- Thermo Xcalibur / TraceFinder sequence (CSV export): Sample Type, File Name, Sample ID, Level, Dil Factor;
- Agilent MassHunter worklist (CSV): Sample Name, Data File, Sample Type, Level Name, Dil. factor;
- any table with a file-name column and a type column.
Vendor results (for the comparison with JILFEMA):
- Waters TargetLynx "Complete Summary" text export (one block per compound: "Compound 1:  name", a header line with
  Name, Type, Std. Conc, RT, Area, IS Area, Response, Conc. …, then one line per injection);
- Agilent MassHunter Quantitative Analysis export (wide: a first header row with "<compound> Results" over the
  columns RT / Resp. / Final Conc. …);
- long tables (TraceFinder and others: Compound, Sample / File name, Calculated Amount / Concentration / Area).
"""

import io
import csv
import os
import re

import numpy as np
import pandas as pd

TYPE_MAP = {"analyte": "Sample", "unknown": "Sample", "sample": "Sample", "unk": "Sample",
            "standard": "Standard", "std": "Standard", "cal": "Standard", "cal std": "Standard",
            "calibration": "Standard", "calibrant": "Standard", "std bracket": "Standard",
            "qc": "QC", "check standard": "QC", "chk std": "QC", "spiked": "QC", "spike": "QC",
            "blank": "Blank", "solvent": "Blank", "solvent blank": "Blank", "matrix blank": "Blank",
            "doubleblank": "Blank", "double blank": "Blank", "matrixblank": "Blank", "reagent blank": "Blank",
            "skip": "Skip", "cal std": "Standard", "calibration standard": "Standard",
            "quality control": "QC", "qc sample": "QC"}


def _stem(name):
    n = str(name).strip().rstrip("/\\").replace("\\", "/").rsplit("/", 1)[-1]
    return re.sub(r"(?i)\.(mzml\.gz|mzxml\.gz|raw|mzml|mzxml|d|wiff2?)$", "", n).lower()


def _read_table(data, name=""):
    """CSV / TSV / TXT / Excel from bytes, skipping preamble lines (e.g. 'Bracket Type=4') before the header."""
    if name.lower().endswith(("xlsx", "xls")):
        return pd.read_excel(io.BytesIO(data),dtype=str,keep_default_na=False)
    if isinstance(data,bytes):
        try:
            text=data.decode("utf-16" if data.startswith((b"\xff\xfe",b"\xfe\xff")) else "utf-8-sig")
        except UnicodeDecodeError:
            text=data.decode("cp1252")
    else:
        text=str(data)
    lines = text.splitlines()
    head = next((k for k, l in enumerate(lines[:30]) if re.search(r"(?i)file[_ ]?name|data file|filename", l)), 0)
    return pd.read_csv(io.StringIO("\n".join(lines[head:])),sep=None,engine="python",dtype=str,keep_default_na=False)


def _col(df, *names):
    low = {re.sub(r"[^a-z0-9]", "", str(c).lower()): c for c in df.columns}
    for n in names:
        k = re.sub(r"[^a-z0-9]", "", n.lower())
        if k in low:
            return low[k]
    return None


def parse_sample_list(data, name="", require_types=True):
    """Instrument sample list → DataFrame File stem, Sample name, Type, Level, Dilution factor (where given)."""
    df = _read_table(data, name)
    fcol = _col(df, "FILE_NAME", "File Name", "Data File", "Filename", "File", "Raw File")
    tcol = _col(df, "TYPE", "Sample Type", "SampleType", "Type")
    if fcol is None or (tcol is None and require_types):
        raise ValueError("No file-name and sample-type columns found (MassLynx FILE_NAME / TYPE, Xcalibur "
                         "'File Name' / 'Sample Type', MassHunter 'Data File' / 'Sample Type').")
    if tcol is None:
        df["_jilfema_type"]="Sample"
        tcol="_jilfema_type"
    pcol=_col(df,"Path","Data Path","Data Folder","File Path","Directory","RAW_DATA_PATH")
    ncol = _col(df, "FILE_TEXT", "Sample ID", "Sample Name", "SampleName", "Name", "Comment")
    lcol = _col(df, "CONC_A", "Level", "Level Name", "Cal Level", "Std Conc", "Concentration")
    dcol = _col(df, "DILUTION", "Dil Factor", "Dil. factor", "Dilution Factor", "Dilution")
    if df[fcol].isna().any() or df[fcol].astype(str).str.strip().eq("").any():
        raise ValueError("Every sequence row needs a file name; remove empty rows before importing.")
    out = pd.DataFrame({"Stem": df[fcol].map(_stem), "Source file":df[fcol].astype(str).str.strip()})
    out["Source folder"]=df[pcol].fillna("").astype(str).str.strip() if pcol else ""
    for field,names in [("Group",("Group","Sample Group","Condition","Treatment")),("Batch",("Batch","Batch ID"))]:
        column=_col(df,*names)
        out[field]=df[column].fillna("").astype(str).str.strip() if column else ""
    out["Order"]=range(1,len(df)+1)
    unknown = sorted({str(t).strip() for t in df[tcol] if str(t).strip().lower() not in TYPE_MAP})
    if unknown:
        raise ValueError("Unrecognised sample types: " + ", ".join(unknown) +
                         ". Use Standard, QC, Blank, Sample or Skip (or the supported vendor names).")
    out["Type"] = [TYPE_MAP.get(str(t).strip().lower(), "Sample" if str(t).strip() else "Sample") for t in df[tcol]]
    checked=out if require_types else out[out.Type!='Skip']
    if checked["Stem"].duplicated().any():
        raise ValueError("Duplicate active file stems in the sequence are ambiguous: " +
                         ", ".join(checked.loc[checked["Stem"].duplicated(),"Stem"].astype(str)))
    out["Sample name"] = df[ncol].astype(str).str.strip() if ncol else ""
    lv = df[lcol] if lcol else pd.Series([""] * len(df))
    def level(v):
        if isinstance(v, (int, float, np.floating)) and np.isfinite(v):
            return f"{float(v):g}"
        return re.sub(r"(?i)^(cal|level|l|std)[_ ]*", "", str(v).strip())
    out["Level"] = ["" if (pd.isna(v) or str(v).strip() in ("", "nan")) or t not in ("Standard", "QC") else level(v)
                    for v, t in zip(lv, out["Type"])]
    if dcol:
        out["Dilution factor"] = pd.to_numeric(df[dcol], errors="coerce")
        supplied = df[dcol].notna() & df[dcol].astype(str).str.strip().ne("")
        invalid = supplied & (~np.isfinite(out["Dilution factor"]) | out["Dilution factor"].le(0))
        if invalid.any():
            raise ValueError("Supplied dilution factors must be finite positive numbers.")
    return out[out["Stem"].str.len()>0].reset_index(drop=True)


def apply_sample_list(samples, parsed):
    """Fill the batch's sample table from a parsed instrument list (matched by file name without extension).
    Returns (new table, number matched, unmatched file names of the list)."""
    s = samples.copy()
    p = parsed.set_index("Stem")
    stems = s["File"].map(_stem)
    if stems.duplicated().any():
        raise ValueError("The batch has duplicate file stems; rename or separate these injections before sequence matching.")
    hit = stems.isin(p.index)
    for col in ("Type", "Level", "Sample name", "Dilution factor"):
        if col in p:
            vals = stems.map(p[col])
            if col == "Sample name":
                vals = vals.where(vals.astype(str).str.len() > 0)
            if col == "Dilution factor":
                vals = vals.where(vals.notna())
            s.loc[hit & vals.notna(), col] = vals[hit & vals.notna()]
    unmatched = sorted(set(p.index) - set(stems))
    return s, int(hit.sum()), unmatched


# ------------------------------------------------------------------------------------------------ vendor results
def _num(v):
    try:
        return float(str(v).replace(",", "").strip())
    except ValueError:
        return np.nan


def parse_targetlynx(text):
    """TargetLynx Complete Summary (text) → long table Compound, Sample, Type, RT, Area, Response, Concentration."""
    rows, comp, header = [], None, None
    for line in str(text).splitlines():
        m = re.match(r"\s*Compound\s+\d+\s*:\s*(.+?)\s*$", line)
        if m:
            comp, header = m.group(1).strip(), None
            continue
        cells = [c.strip() for c in next(csv.reader([line], delimiter="\t" if "\t" in line else ","))]
        if comp and header is None and any(c.lower() == "name" for c in cells):
            header = [c.lower() for c in cells]
            continue
        if comp and header and len(cells) >= len(header) - 1 and any(c for c in cells):
            rec = dict(zip(header, cells))
            name = rec.get("name", "")
            if not name:
                continue
            conc = next((rec[k] for k in rec if re.match(r"(?i)^(conc\.?|ng/ml|ug/l|µg/l|ng/l|mg/kg)$", k)), "")
            rows.append({"Compound": comp, "Sample": name, "Type": rec.get("type", ""), "RT": _num(rec.get("rt", "")),
                         "Area": _num(rec.get("area", "")), "Response": _num(rec.get("response", "")),
                         "Concentration": _num(conc), "IS Area": _num(rec.get("is area", "")),
                         "Primary Flags": rec.get("primary flags", ""), "S/N": _num(rec.get("s/n", "")),
                         "Quan Trace": rec.get("quan trace", ""), "IS#": rec.get("is#", ""),
                         "Std. Conc": _num(rec.get("std. conc", ""))})
    return pd.DataFrame(rows)


def parse_masshunter(df):
    """MassHunter Quant wide export (two header rows: '<compound> Results' over RT / Resp. / Final Conc.) → long."""
    first = [str(c) for c in df.columns]
    sub = [str(v) for v in df.iloc[0]]
    sample_col = next((k for k, v in enumerate(sub) if v.lower() in ("name", "data file", "sample name")), 0)
    comp, rows = None, []
    spans = []
    for k, h in enumerate(first):
        m = re.match(r"(.+?)\s+Results", h)
        if m:
            comp = m.group(1).strip()
        spans.append(comp)
    body = df.iloc[1:]
    for _, r in body.iterrows():
        sample = str(r.iloc[sample_col])
        per = {}
        for k, (c, field) in enumerate(zip(spans, sub)):
            if not c:
                continue
            per.setdefault(c, {})[field.lower()] = r.iloc[k]
        for c, f in per.items():
            rows.append({"Compound": c, "Sample": sample, "RT": _num(f.get("rt", "")),
                         "Area": _num(f.get("resp.", f.get("area", ""))),
                         "Concentration": _num(f.get("final conc.", f.get("calc. conc.", f.get("conc.", ""))))})
    return pd.DataFrame(rows)


def parse_vendor_results(data, name=""):
    """Detect and read a vendor results export; returns a long table Compound, Sample, … Concentration / Area."""
    text = data.decode("utf-8-sig", errors="replace") if isinstance(data, bytes) else str(data)
    if re.search(r"(?m)^\s*Compound\s+\d+\s*:", text):
        return parse_targetlynx(text), "TargetLynx"
    df = pd.read_excel(io.BytesIO(data)) if name.lower().endswith(("xlsx", "xls")) else \
        pd.read_csv(io.StringIO(text), sep=None, engine="python")
    if any(re.search(r"\sResults$", str(c)) for c in df.columns):
        return parse_masshunter(df), "MassHunter"
    return df, "table"
