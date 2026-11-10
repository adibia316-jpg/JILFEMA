"""96-well microplate toxicity tests: plate maps (randomised or regular), plate-reader readings, blank and control
correction, plate quality checks (edge effects, row/column trends, control variability, outliers) and the
concentration-response table for EC10/EC50.

Plate map: one label per well. Labels:
- a treatment level ("T1", "T2", … or any name) whose concentration is given in the levels table,
- "Ctrl" (control: organisms, no test substance),
- "Blank" (medium without organisms), or "B1", "B2", … = blank of level T1, T2 … (test substance without organisms,
  to correct colour/turbidity of the substance itself),
- "Pos" (positive control / reference toxicant, optional),
- empty = well not used (e.g. edge wells filled with water to limit evaporation).
Microplate algal and cyanobacteria tests follow the principles of OECD 201 (miniaturised versions: e.g. Eisentraeger
et al. 2003, Environ. Toxicol. Chem. 22:749); randomising the positions on the plate protects the concentration-
response from edge and gradient effects (Burton et al. 2017; Zhang 1999 for the Z' factor of plate assays).
"""

import io

import numpy as np
import pandas as pd
from scipy import stats

ROWS = list("ABCDEFGH")
COLS = list(range(1, 13))
WELLS = [f"{r}{c}" for r in ROWS for c in COLS]
EDGE = {f"{r}{c}" for r in ROWS for c in COLS if r in ("A", "H") or c in (1, 12)}
SPECIAL = {"ctrl": "Ctrl", "control": "Ctrl", "c": "Ctrl", "blank": "Blank", "blk": "Blank", "pos": "Pos",
           "positive": "Pos"}


def is_blank(label):
    """Blank wells: 'Blank', 'B1', 'B2'… (blank of T1, T2…) or 'B:<treatment>' (blank of that treatment)."""
    lab = str(label)
    return lab == "Blank" or (lab[:1] == "B" and lab[1:].isdigit()) or lab.startswith("B:")


def blank_of(label):
    """Label of the blank wells that belong to a treatment label."""
    lab = str(label)
    return ("B" + lab[1:]) if lab[:1] == "T" and lab[1:].isdigit() else "B:" + lab


def empty_grid(fill=""):
    return pd.DataFrame([[fill] * 12 for _ in ROWS], index=ROWS, columns=[str(c) for c in COLS])


def norm_label(v):
    s = "" if v is None or (isinstance(v, float) and np.isnan(v)) else str(v).strip()
    return SPECIAL.get(s.lower(), s)


# ---------------------------------------------------------------- reading plate-reader text

def _number(tok):
    tok = tok.strip().replace(",", ".") if tok.count(",") == 1 and "." not in tok else tok.strip()
    try:
        return float(tok)
    except ValueError:
        return None


def parse_grid(text):
    """8 × 12 readings from pasted plate-reader text (tab, semicolon, comma or space separated). A header row
    with 1…12 and a first column with A…H are recognised and skipped. Returns a DataFrame (A–H × 1–12)."""
    rows = []
    for line in str(text).splitlines():
        if not line.strip():
            continue
        sep = "\t" if "\t" in line else ";" if ";" in line else None
        toks = [t for t in (line.split(sep) if sep else line.replace(",", " ").split()) if t.strip() != ""] \
            if sep or "," not in line or line.count(",") > 11 else line.split(",")
        if toks and toks[0].strip().upper() in ROWS and _number(toks[0]) is None:
            toks = toks[1:]
        nums = [_number(t) for t in toks]
        if len([v for v in nums if v is not None]) >= 12 and all(v is not None for v in nums[:12]):
            if all(v == i + 1 for i, v in enumerate(nums[:12])) and not rows:  # header 1..12
                continue
            rows.append(nums[:12])
        if len(rows) == 8:
            break
    if len(rows) != 8:
        raise ValueError(f"Found {len(rows)} rows of 12 numbers; a 96-well plate needs 8 (A–H). Paste the 8 × 12 "
                         "block of readings (with or without the row letters and column numbers).")
    return pd.DataFrame(rows, index=ROWS, columns=[str(c) for c in COLS])


def grid_from_table(df):
    """Find the 8 × 12 block of numbers in an uploaded sheet (plate-reader export)."""
    vals = df.astype(str).to_numpy()
    num = np.vectorize(lambda t: _number(t) is not None and t.lower() != "nan")(vals)
    for i in range(num.shape[0] - 7):
        for j in range(num.shape[1] - 11):
            if num[i:i + 8, j:j + 12].all():
                block = np.vectorize(lambda t: _number(t))(vals[i:i + 8, j:j + 12]).astype(float)
                if not (i == 0 and np.allclose(block[0], np.arange(1, 13))):
                    return pd.DataFrame(block, index=ROWS, columns=[str(c) for c in COLS])
    long = {str(c).strip().lower(): c for c in df.columns}
    if "well" in long:  # long format: Well, value
        val = next(c for c in df.columns if c != long["well"] and pd.api.types.is_numeric_dtype(df[c]))
        g = empty_grid(np.nan).astype(float)
        for w, v in zip(df[long["well"]], df[val]):
            w = str(w).strip().upper()
            if len(w) >= 2 and w[0] in ROWS and w[1:].isdigit() and 1 <= int(w[1:]) <= 12:
                g.loc[w[0], str(int(w[1:]))] = float(v)
        return g
    raise ValueError("No 8 × 12 block of numbers (or Well/value columns) found in this file.")


# ---------------------------------------------------------------- plate layouts

def level_names(n):
    return [f"T{i}" for i in range(1, n + 1)]


def layout_regular(n_levels, n_rep, n_ctrl, n_blank, skip_edges=True):
    """Concentrations along the columns, replicates down the rows (left: controls, right: blanks)."""
    g = empty_grid()
    rows = ROWS[1:-1] if skip_edges else ROWS
    cols = [str(c) for c in (COLS[1:-1] if skip_edges else COLS)]
    labels = ["Ctrl"] * (1 if n_ctrl else 0) + level_names(n_levels) + (["Blank"] if n_blank else [])
    if len(labels) > len(cols) or max(n_rep, n_ctrl, n_blank) > len(rows):
        raise ValueError(f"Does not fit: {len(labels)} columns × {max(n_rep, n_ctrl, n_blank)} rows needed, "
                         f"{len(cols)} × {len(rows)} available.")
    for lab, col in zip(labels, cols):
        k = n_ctrl if lab == "Ctrl" else n_blank if lab == "Blank" else n_rep
        for r in rows[:k]:
            g.loc[r, col] = lab
    return g


def layout_random(n_levels, n_rep, n_ctrl, n_blank, skip_edges=True, seed=None, level_blanks=False):
    """All labels placed at random over the usable wells (complete randomisation)."""
    usable = [w for w in WELLS if not (skip_edges and w in EDGE)]
    labels = ["Ctrl"] * n_ctrl + [t for t in level_names(n_levels) for _ in range(n_rep)] + ["Blank"] * n_blank
    if level_blanks:
        labels += [f"B{i}" for i in range(1, n_levels + 1)]
    if len(labels) > len(usable):
        raise ValueError(f"{len(labels)} wells needed but only {len(usable)} usable"
                         + (" (edge wells excluded)" if skip_edges else "") + ".")
    rng = np.random.default_rng(seed)
    wells = rng.permutation(usable)[:len(labels)]
    g = empty_grid()
    for w, lab in zip(wells, labels):
        g.loc[w[0], w[1:]] = lab
    return g


def default_levels(n_levels, top=100.0, factor=2.0):
    """Geometric series of concentrations ending at `top` (T1 = lowest)."""
    concs = [top / factor ** (n_levels - i) for i in range(1, n_levels + 1)]
    return pd.DataFrame({"Label": level_names(n_levels), "Concentration": np.round(concs, 6)})


# ---------------------------------------------------------------- analysis

def long_table(map_grid, readings, levels, plate=1, start=None, duration=None):
    """One row per used well: plate, well, row, column, label, concentration, raw (and start) reading."""
    conc = {norm_label(a): float(b) for a, b in zip(levels["Label"], levels["Concentration"])
            if norm_label(a) and pd.notna(b)}
    rows = []
    for r in ROWS:
        for c in COLS:
            lab = norm_label(map_grid.loc[r, str(c)])
            if not lab:
                continue
            w = f"{r}{c}"
            v = readings.loc[r, str(c)]
            row = {"Plate": plate, "Well": w, "Row": r, "Column": c, "Label": lab, "Edge": w in EDGE,
                   "Concentration": 0.0 if lab == "Ctrl" else conc.get(lab, np.nan), "Reading": float(v)}
            if start is not None:
                row["Start reading"] = float(start.loc[r, str(c)])
            rows.append(row)
    d = pd.DataFrame(rows)
    unknown = sorted(lb for lb in set(d["Label"]) - set(conc) - {"Ctrl", "Pos"} if not is_blank(lb))
    if unknown:
        raise ValueError("No concentration for label(s): " + ", ".join(unknown) + ". Add them to the levels table.")
    return d


def analyse(d, blank="Mean of Blank wells", response="Growth rate", duration=3.0, exclude=(), exclude_edges=False):
    """Blank correction, response per well and the concentration-response table.
    blank: 'None' | 'Mean of Blank wells' | 'Per level (B1, B2… wells)'.
    response: 'Reading (blank-corrected)' | '% of control' | '% inhibition' | 'Growth rate' (needs start readings)."""
    d = d.copy()
    tags = d["Plate"].astype(str) + ":" + d["Well"]  # exclude by "well" (all plates) or "plate:well"
    d["Excluded"] = d["Well"].isin(exclude) | tags.isin(exclude) | (exclude_edges & d["Edge"])
    use = ~d["Excluded"]
    d["Blank value"] = 0.0
    if blank != "None":
        for p, g in d[use].groupby("Plate"):
            gen = g.loc[g["Label"] == "Blank", "Reading"].mean()
            gen0 = g.loc[g["Label"] == "Blank", "Start reading"].mean() if "Start reading" in g else np.nan
            for i in d.index[d["Plate"] == p]:
                lab = d.at[i, "Label"]
                b = gen
                if blank.startswith("Per level") and not is_blank(lab) and lab not in ("Ctrl", "Pos"):
                    lb = g.loc[g["Label"] == blank_of(lab), "Reading"]
                    b = lb.mean() if len(lb) else gen
                d.at[i, "Blank value"] = 0.0 if np.isnan(b) else b
                if "Start reading" in d:
                    d.at[i, "Blank start"] = 0.0 if np.isnan(gen0) else gen0
    d["Corrected"] = d["Reading"] - d["Blank value"]
    if response == "Growth rate":
        if "Start reading" not in d:
            raise ValueError("Growth rate needs start (0 h) readings.")
        d["Corrected start"] = d["Start reading"] - d.get("Blank start", 0.0)
        with np.errstate(divide="ignore", invalid="ignore"):
            d["Response"] = (np.log(d["Corrected"].clip(lower=1e-12)) - np.log(d["Corrected start"].clip(lower=1e-12))) / duration
    else:
        d["Response"] = d["Corrected"]
    ctrl = d.loc[use & (d["Label"] == "Ctrl"), "Response"]
    cm = ctrl.mean()
    if response == "% of control":
        d["Response"] = 100 * d["Response"] / cm
    elif response == "% inhibition":
        d["Response"] = 100 * (cm - d["Response"]) / cm
    # Grubbs test (two-sided, α = 0.05) within each treatment: flags at most one well per treatment
    d["Outlier?"] = False
    for lab, g in d[use].groupby(["Plate", "Label"]):
        v = g["Response"].dropna()
        n = len(v)
        if n < 3 or v.std(ddof=1) == 0:
            continue
        gstat = (v - v.mean()).abs() / v.std(ddof=1)
        tcrit = stats.t.ppf(1 - 0.05 / (2 * n), n - 2)
        gcrit = (n - 1) / np.sqrt(n) * np.sqrt(tcrit ** 2 / (n - 2 + tcrit ** 2))
        if gstat.max() > gcrit:
            d.loc[gstat.idxmax(), "Outlier?"] = True
    tests = d[use & ~d["Label"].map(is_blank) & (d["Label"] != "Pos")]
    summ = tests.groupby(["Label", "Concentration"])["Response"].agg(["size", "mean", "std"]).reset_index()
    summ.columns = ["Label", "Concentration", "n", "Mean", "SD"]
    summ["CV %"] = 100 * summ["SD"] / summ["Mean"].abs()
    summ = summ.sort_values("Concentration").reset_index(drop=True)
    return d, summ


def qc(d):
    """Plate quality checks. Returns a list of (check, value, verdict)."""
    use = d[~d["Excluded"]]
    out = []
    ctrl = use.loc[use["Label"] == "Ctrl", "Response"]
    if len(ctrl) > 1:
        cv = 100 * ctrl.std(ddof=1) / abs(ctrl.mean())
        out.append(("CV of the controls", f"{cv:.1f} %", "ok" if cv <= 10 else "high (> 10 %)"))
    pos = use.loc[use["Label"] == "Pos", "Response"]
    if len(pos) > 1 and len(ctrl) > 1:
        z = 1 - 3 * (ctrl.std(ddof=1) + pos.std(ddof=1)) / abs(ctrl.mean() - pos.mean())
        out.append(("Z′ factor (controls vs positive control)", f"{z:.2f}",
                    "excellent (≥ 0.5)" if z >= 0.5 else "marginal (0–0.5)" if z > 0 else "not usable (< 0)"))
    # edge effect: residuals from the level means, edge vs inner wells
    t = use[~use["Label"].map(is_blank) & (use["Label"] != "Pos")].copy()
    t["Residual"] = t["Response"] - t.groupby(["Plate", "Label"])["Response"].transform("mean")
    t["Residual %"] = 100 * t["Residual"] / t.groupby(["Plate", "Label"])["Response"].transform("mean").abs()
    e_, i_ = t.loc[t["Edge"], "Residual %"].dropna(), t.loc[~t["Edge"], "Residual %"].dropna()
    if len(e_) >= 3 and len(i_) >= 3:
        p = stats.ttest_ind(e_, i_, equal_var=False).pvalue
        out.append(("Edge effect (edge minus inner wells, same treatment)", f"{e_.mean() - i_.mean():+.1f} %, "
                    f"p = {p:.3f}", "none detected" if p >= 0.05 else "significant — exclude edges or randomise"))
    for axis in ("Row", "Column"):
        groups = [g["Residual %"].dropna().to_numpy() for _, g in t.groupby(axis) if g["Residual %"].notna().sum() > 1]
        if len(groups) >= 3:
            p = stats.f_oneway(*groups).pvalue
            out.append((f"{axis} effect (ANOVA of residuals)", f"p = {p:.3f}",
                        "none detected" if p >= 0.05 else f"significant — a gradient across {axis.lower()}s"))
    n_out = int(use["Outlier?"].sum())
    out.append(("Possible outliers (Grubbs test within each treatment, α = 0.05)", str(n_out),
                "none" if n_out == 0 else "check these wells (pipetting, bubbles)"))
    return out


def dose_table(d):
    """Concentration-response rows (one per test well) for the dose-response fit."""
    t = d[~d["Excluded"] & ~d["Label"].map(is_blank) & (d["Label"] != "Pos")]
    t = t.assign(Replicate=t.groupby("Label").cumcount() + 1)
    return t[["Concentration", "Replicate", "Response", "Plate", "Well", "Label"]].sort_values(
        ["Concentration", "Replicate"]).reset_index(drop=True)


# ---------------------------------------------------------------- example

def example(seed=12):
    """Simulated randomised microplate algal test (Raphidocelis, 72 h, in vivo fluorescence): 7 concentrations ×
    6 replicates, 6 controls, 4 blanks, edge wells with medium only (not used), EC50 = 1.0 mg/L."""
    rng = np.random.default_rng(seed)
    n = 7
    m = layout_random(n, 6, 6, 4, skip_edges=True, seed=seed)
    lev = pd.DataFrame({"Label": level_names(n), "Concentration": [0.1, 0.2, 0.4, 0.8, 1.6, 3.2, 6.4]})
    conc = dict(zip(lev["Label"], lev["Concentration"]))
    start, end = empty_grid(np.nan).astype(float), empty_grid(np.nan).astype(float)
    for r in ROWS:
        for c in COLS:
            lab = m.loc[r, str(c)]
            blank0 = 52 + rng.normal(0, 2)
            if lab in ("", "Blank"):
                start.loc[r, str(c)], end.loc[r, str(c)] = blank0, blank0 + rng.normal(0, 2)
                continue
            x = 0.0 if lab == "Ctrl" else conc[lab]
            mu = 1.4 * (1 / (1 + (x / 1.0) ** 2.2) if x > 0 else 1.0) * (1 + rng.normal(0, 0.03))
            cells0 = 1e4
            start.loc[r, str(c)] = blank0 + 0.012 * cells0 * (1 + rng.normal(0, 0.02))
            end.loc[r, str(c)] = blank0 + 0.012 * cells0 * np.exp(3 * mu) * (1 + rng.normal(0, 0.04))
    return m, lev, start.round(1), end.round(1)


# ---------------------------------------------------------------- wells given as lists

TYPES = ["Treatment (test concentration)", "Control", "Blank (medium)", "Blank of a treatment", "Positive control"]


def parse_wells(text):
    """Wells from text such as 'A1, A2, C5, D9', ranges 'B2-B7' or 'B2:E2', blocks 'B2:D4', 'row C', 'column 5'."""
    out = []
    for tok in [t for t in str(text).replace(";", ",").replace("\n", ",").split(",") if t.strip()]:
        tok = tok.strip().upper().replace("–", "-").replace(" TO ", "-")
        if tok.startswith("ROW "):
            r = tok[4:].strip()
            if r not in ROWS:
                raise ValueError(f"Unknown row: {tok}")
            out += [f"{r}{c}" for c in COLS]
            continue
        if tok.startswith(("COLUMN ", "COL ")):
            c = int(tok.split()[-1])
            out += [f"{r}{c}" for r in ROWS]
            continue
        parts = [p.strip() for p in tok.replace(":", "-").split("-")]

        def well(w):
            if len(w) < 2 or w[0] not in ROWS or not w[1:].isdigit() or not 1 <= int(w[1:]) <= 12:
                raise ValueError(f"Not a well of a 96-well plate: {w}")
            return w[0], int(w[1:])
        if len(parts) == 1:
            r, c = well(parts[0])
            out.append(f"{r}{c}")
        elif len(parts) == 2:
            (r0, c0), (r1, c1) = well(parts[0]), well(parts[1])
            rs = ROWS[min(ROWS.index(r0), ROWS.index(r1)):max(ROWS.index(r0), ROWS.index(r1)) + 1]
            out += [f"{r}{c}" for r in rs for c in range(min(c0, c1), max(c0, c1) + 1)]
        else:
            raise ValueError(f"Cannot read: {tok}")
    return out


def map_from_assignments(table):
    """Plate map and levels from rows of (Group, Type, Concentration, Wells). Returns (map, levels)."""
    g = empty_grid()
    levels, seen = [], {}
    for _, row in table.iterrows():
        name = str(row.get("Group", "") or "").strip()
        typ = str(row.get("Type", "") or TYPES[0])
        wells = parse_wells(row.get("Wells", "") or "")
        if not wells:
            continue
        if typ.startswith("Control"):
            lab = "Ctrl"
        elif typ.startswith("Blank (medium)"):
            lab = "Blank"
        elif typ.startswith("Positive"):
            lab = "Pos"
        elif typ.startswith("Blank of"):
            if not name:
                raise ValueError("A 'Blank of a treatment' row needs the treatment's group name.")
            lab = blank_of(name)
        else:
            if not name:
                raise ValueError("Every treatment row needs a group name (e.g. T1, 50 µg/L, Ref 50).")
            lab = name
            conc = pd.to_numeric(row.get("Concentration"), errors="coerce")
            if pd.isna(conc):
                raise ValueError(f"Group '{name}': enter its concentration.")
            levels.append({"Label": name, "Concentration": float(conc)})
        for w in wells:
            if w in seen and seen[w] != lab:
                raise ValueError(f"Well {w} is given to two groups: {seen[w]} and {lab}.")
            seen[w] = lab
            g.loc[w[0], w[1:]] = lab
    lev = pd.DataFrame(levels).drop_duplicates("Label") if levels else pd.DataFrame(columns=["Label", "Concentration"])
    return g, lev


def assignments_from_map(m, levels):
    """The opposite: one row per group with its wells (to show or edit a map as lists)."""
    conc = dict(zip(levels["Label"], levels["Concentration"]))
    groups = {}
    for r in ROWS:
        for c in COLS:
            lab = norm_label(m.loc[r, str(c)])
            if lab:
                groups.setdefault(lab, []).append(f"{r}{c}")
    rows = []
    for lab, ws in groups.items():
        typ = ("Control" if lab == "Ctrl" else "Blank (medium)" if lab == "Blank" else "Positive control"
               if lab == "Pos" else "Blank of a treatment" if is_blank(lab) else TYPES[0])
        name = lab[2:] if lab.startswith("B:") else ("T" + lab[1:]) if is_blank(lab) and lab != "Blank" else lab
        rows.append({"Group": "" if lab in ("Ctrl", "Blank", "Pos") else name, "Type": typ,
                     "Concentration": conc.get(lab, 0.0 if lab == "Ctrl" else np.nan), "Wells": ", ".join(ws)})
    order = {t: i for i, t in enumerate(["Control", "Blank (medium)", "Positive control"])}
    return pd.DataFrame(rows).sort_values(["Type", "Concentration"], key=lambda s: s.map(order).fillna(9)
                                          if s.name == "Type" else s).reset_index(drop=True)


# ---------------------------------------------------------------- Excel workbooks

def _sheet_grid(ws, grid, top, title, fmt=None):
    from openpyxl.styles import Alignment, Font
    ws.cell(top, 1, title).font = Font(bold=True)
    for j, c in enumerate(COLS, start=2):
        ws.cell(top + 1, j, c).font = Font(bold=True)
    for i, r in enumerate(ROWS, start=top + 2):
        ws.cell(i, 1, r).font = Font(bold=True)
        for j, c in enumerate(COLS, start=2):
            v = grid.loc[r, str(c)]
            if isinstance(v, (float, np.floating)) and np.isnan(v):
                v = None
            cell = ws.cell(i, j, v.item() if hasattr(v, "item") else v)
            cell.alignment = Alignment(horizontal="center")
            if fmt and isinstance(cell.value, float):
                cell.number_format = fmt
    return top + 10


def _df_to_sheet(ws, df, top=1, left=1, title=None):
    from openpyxl.styles import Font, PatternFill
    if title:
        ws.cell(top, left, title).font = Font(bold=True, size=12)
        top += 1
    for j, col in enumerate(df.columns, start=left):
        c = ws.cell(top, j, str(col))
        c.font = Font(bold=True, color="FFFFFF")
        c.fill = PatternFill("solid", fgColor="1F6F8B")
    for i, row in enumerate(df.itertuples(index=False), start=top + 1):
        for j, v in enumerate(row, start=left):
            if isinstance(v, (float, np.floating)) and np.isnan(v):
                v = None
            c = ws.cell(i, j, v.item() if hasattr(v, "item") else v)
            if isinstance(c.value, float):
                c.number_format = "0.0000" if abs(c.value) < 10 else "0.00"
    for j, col in enumerate(df.columns, start=left):
        letter = ws.cell(1, j).column_letter
        longest = max([len(str(col))] + [len(str(v)) for v in df.iloc[:, j - left].astype(str).head(50)])
        ws.column_dimensions[letter].width = max(ws.column_dimensions[letter].width or 0, min(40, max(10, longest + 2)))
    return top + len(df) + 2


def _colour_layout(ws, grid, top):
    """Colour the layout sheet by label (one colour per group)."""
    from openpyxl.styles import PatternFill
    palette = ["CDE7F0", "F9D9DE", "D5F0E9", "FBF0C9", "E5DCEB", "FDE2CC", "DDE8FF", "E8F5D0", "F3D6F0", "D9D9D9"]
    labs = sorted({norm_label(v) for v in grid.to_numpy().ravel()} - {""})
    col = {lb: palette[i % len(palette)] for i, lb in enumerate(labs)}
    for i, r in enumerate(ROWS, start=top + 2):
        for j, c in enumerate(COLS, start=2):
            lb = norm_label(grid.loc[r, str(c)])
            if lb:
                ws.cell(i, j).fill = PatternFill("solid", fgColor=col[lb])


def _heat(ws, top):
    from openpyxl.formatting.rule import ColorScaleRule
    ws.conditional_formatting.add(f"B{top + 2}:M{top + 9}", ColorScaleRule(start_type="min", start_color="F7FBFF",
                                                                            end_type="max", end_color="08519C"))


def organised_workbook(m, levels, reads):
    """Excel before the analysis: layout, raw readings (as plates) and the organised table (one row per well)."""
    from openpyxl import Workbook
    wb = Workbook()
    ws = wb.active
    ws.title = "Layout"
    _sheet_grid(ws, m, 1, "Plate layout (labels)")
    _colour_layout(ws, m, 1)
    _df_to_sheet(ws, assignments_from_map(m, levels), 12, 1, "Groups and their wells")
    frames = []
    for p, rd in reads.items():
        if "end" not in rd:
            continue
        wr = wb.create_sheet(f"Readings plate {p}")
        top = 1
        if "start" in rd:
            top = _sheet_grid(wr, rd["start"], top, f"Plate {p} — start readings")
            _heat(wr, 1)
        _sheet_grid(wr, rd["end"], top, f"Plate {p} — end readings")
        _heat(wr, top)
        frames.append(long_table(m, rd["end"], levels, p, rd.get("start")))
    if frames:
        d = pd.concat(frames, ignore_index=True)
        d.insert(5, "Type", d["Label"].map(lambda lb: "Control" if lb == "Ctrl" else "Positive control" if lb == "Pos"
                                            else "Blank" if is_blank(lb) else "Treatment"))
        d = d.sort_values(["Plate", "Type", "Concentration", "Well"])
        _df_to_sheet(wb.create_sheet("Organised data"), d, 1, 1)
    bio = io.BytesIO()
    wb.save(bio)
    return bio.getvalue()


def results_workbook(m, levels, reads, wells, summary, ec_table, fit, unit, ylab, qc_rows, model_name):
    """Excel after the analysis: the organised data plus results, with native Excel charts next to the data
    (concentration–response with the fitted curve, SD error bars, EC markers in the table), editable in Excel."""
    from openpyxl import load_workbook
    from openpyxl.chart import Reference, ScatterChart, Series
    from openpyxl.chart.error_bar import ErrorBars
    from openpyxl.chart.data_source import NumDataSource, NumRef
    wb = load_workbook(io.BytesIO(organised_workbook(m, levels, reads)))
    ws = wb.create_sheet("Results", 0)
    top = _df_to_sheet(ws, summary, 1, 1, f"Concentration–response ({ylab})")
    sum_first, sum_last = 3, 2 + len(summary)
    top = _df_to_sheet(ws, ec_table, top, 1, f"Effect concentrations ({model_name}, {unit})")
    top = _df_to_sheet(ws, pd.DataFrame(qc_rows, columns=["Check", "Value", "Verdict"]), top, 1,
                       "Plate quality checks")
    # fitted curve on its own sheet (the charts read it from there)
    cd = wb.create_sheet("Chart data")
    pos = summary[summary["Concentration"] > 0]["Concentration"]
    xs = np.logspace(np.log10(pos.min() / 2), np.log10(pos.max() * 2), 60)
    ys = fit.predict(xs)
    if ylab.startswith("Inhibition"):
        ys = 100 - ys
    cd.cell(1, 1, f"Concentration ({unit})")
    cd.cell(1, 2, f"Fitted {ylab} ({model_name})")
    for i, (a, b) in enumerate(zip(xs, ys), start=2):
        cd.cell(i, 1, float(a))
        cd.cell(i, 2, float(b))

    def curve_series(title):
        sc = Series(Reference(cd, min_col=2, min_row=2, max_row=61), Reference(cd, min_col=1, min_row=2, max_row=61),
                    title=title)
        sc.marker.symbol = "none"
        sc.graphicalProperties.line.solidFill = "1F6F8B"
        sc.graphicalProperties.line.width = 28000
        sc.graphicalProperties.line.prstDash = "solid"
        sc.smooth = True
        return sc

    def point_series(yref, xref, title, colour, size):
        sp = Series(yref, xref, title=title)
        sp.marker.symbol = "circle"
        sp.marker.size = size
        sp.marker.graphicalProperties.solidFill = colour
        sp.marker.graphicalProperties.line.solidFill = colour
        sp.graphicalProperties.line.noFill = True
        return sp

    def new_chart(title):
        c = ScatterChart()
        c.title = title
        c.style = 13
        c.scatterStyle = "lineMarker"
        c.x_axis.title = f"Concentration ({unit})"
        c.y_axis.title = ylab
        c.x_axis.scaling.logBase = 10
        c.height, c.width = 9, 16
        c.x_axis.delete = False
        c.y_axis.delete = False
        c.legend.position = "b"
        return c

    ch = new_chart("Concentration–response")
    first = sum_first + (1 if summary.iloc[0]["Concentration"] == 0 else 0)  # log axis: leave out the control
    s1 = point_series(Reference(ws, min_col=4, min_row=first, max_row=sum_last),
                      Reference(ws, min_col=2, min_row=first, max_row=sum_last), "Mean ± SD", "D1495B", 8)
    sd = NumDataSource(numRef=NumRef(f="'Results'!$E${first}:$E${sum_last}"))
    s1.errBars = ErrorBars(errDir="y", errValType="cust", plus=sd, minus=sd)
    ch.series += [curve_series(f"Fit ({model_name})"), s1]
    ws.add_chart(ch, "H2")
    ws.page_setup.orientation = "landscape"
    ws.page_setup.fitToWidth, ws.page_setup.fitToHeight = 1, 0
    ws.sheet_properties.pageSetUpPr.fitToPage = True
    # every well, with the curve
    ww = wb.create_sheet("Wells", 1)
    _df_to_sheet(ww, wells, 1, 1)
    cols = list(wells.columns)
    ci, ri = cols.index("Concentration") + 1, cols.index("Response") + 1
    tw = wells.reset_index(drop=True)
    rows_ok = [i + 2 for i in range(len(tw)) if tw.loc[i, "Concentration"] > 0 and not tw.loc[i, "Excluded"]
               and not is_blank(tw.loc[i, "Label"]) and tw.loc[i, "Label"] != "Pos"]
    if rows_ok:
        ch2 = new_chart("All wells and fitted curve")
        lo, hi = min(rows_ok), max(rows_ok)
        sw = point_series(Reference(ww, min_col=ri, min_row=lo, max_row=hi),
                          Reference(ww, min_col=ci, min_row=lo, max_row=hi), "wells", "888888", 5)
        ch2.series += [curve_series("fit"), sw]
        ww.add_chart(ch2, f"{ww.cell(1, len(cols) + 2).column_letter}2")
    bio = io.BytesIO()
    wb.save(bio)
    return bio.getvalue()
