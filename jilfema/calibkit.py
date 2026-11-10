"""A general calibration: standards → curve → calculated amounts of the samples, for any section that needs one
(cell densities from OD or fluorescence, chlorophyll, nutrients by photometry, ICP or IC signals, plate readers …).

One table holds every reading, with its Type (Standard, Blank, QC, Sample), the known amount (standards and QCs),
the signal and, optionally, the signal of an internal standard and a dilution factor. Choices:
- calibrate with the reference standard only (response = signal) or with the ratio to an internal standard
  (response = signal / IS signal); samples follow the same choice;
- model (linear, quadratic, average response factor, point to point; one level = single-point), weighting
  (1/x, 1/x², 1/y, 1/y²) and the origin (intercept, forced through zero, or (0, 0) as a point), as in the
  quantitation batch (the same functions, jilfema.ms.quant.fit_curve / inverse);
- leave single standards out of the curve (Use = False);
- blank subtraction, for all rows at once and per row (Subtract blank = False to keep a row as it is): either the
  mean calculated amount of the blanks is subtracted from the samples (and QCs on request) — as in quantitation
  software — or the mean blank signal is subtracted from every reading, standards included, before the curve is
  fitted (e.g. the medium blank of an OD or fluorescence reading);
- result = calculated amount × dilution factor; flags < LOD, < LOQ, above the top standard, ≤ blank.
"""

import numpy as np
import pandas as pd

from jilfema.ms.quant import MODELS, ORIGINS, WEIGHTS, curve_y, fit_curve, inverse

TYPES = ["Standard", "Blank", "QC", "Sample"]
COLUMNS = ["Name", "Type", "Known", "Signal", "IS signal", "Dilution factor", "Use", "Subtract blank"]
BLANK_MODES = ["From the calculated amount of the samples", "From the signal of every reading (standards too)"]

__all__ = ["MODELS", "ORIGINS", "WEIGHTS", "TYPES", "COLUMNS", "BLANK_MODES", "tidy", "calibrate", "curve_y",
           "from_columns"]


def tidy(table):
    """Fill the missing columns with their defaults and coerce the types."""
    t = table.copy()
    for c in COLUMNS:
        if c not in t:
            t[c] = {"Name": "", "Type": "Sample", "Known": np.nan, "Signal": np.nan, "IS signal": np.nan,
                    "Dilution factor": 1.0, "Use": True, "Subtract blank": True}[c]
    t["Type"] = t["Type"].where(t["Type"].isin(TYPES), "Sample")
    for c in ("Known", "Signal", "IS signal", "Dilution factor"):
        t[c] = pd.to_numeric(t[c], errors="coerce")
    t["Dilution factor"] = t["Dilution factor"].fillna(1.0)
    for c in ("Use", "Subtract blank"):
        def boolean(v):
            if pd.isna(v):
                return True
            if isinstance(v, str):
                v = v.strip().lower()
                if v in ("true", "yes", "1"):
                    return True
                if v in ("false", "no", "0"):
                    return False
            elif v in (True, False):
                return bool(v)
            raise ValueError(f"{c}: use True/False, Yes/No or 1/0.")
        t[c] = t[c].map(boolean).astype(bool)
    t["Name"] = t["Name"].fillna("").astype(str)
    return t


def from_columns(df, known, signal, type_col=None, is_col=None, dil_col=None, name_col=None):
    """Calibration table from columns of a data table: rows with a known amount are standards unless a type column
    says otherwise (its values are matched to Standard / Blank / QC / Sample by their first letters)."""
    t = pd.DataFrame(index=df.index)
    t["Name"] = df[name_col].astype(str) if name_col else [str(i) for i in df.index]
    t["Known"] = pd.to_numeric(df[known], errors="coerce") if known else np.nan
    t["Signal"] = pd.to_numeric(df[signal], errors="coerce")
    t["IS signal"] = pd.to_numeric(df[is_col], errors="coerce") if is_col else np.nan
    t["Dilution factor"] = pd.to_numeric(df[dil_col], errors="coerce") if dil_col else 1.0
    if type_col:
        def kind(v):
            s = str(v).strip().lower()
            for k, words in (("Blank", ("blank", "blk", "solvent", "medium")), ("QC", ("qc", "check", "control std")),
                             ("Standard", ("std", "standard", "cal")), ("Sample", ("sample", "unk", "analyte"))):
                if any(s.startswith(w) or s == w for w in words):
                    return k
            return "Sample"
        t["Type"] = df[type_col].map(kind)
    else:
        t["Type"] = np.where(t["Known"].notna(), "Standard", "Sample")
    return tidy(t)


def calibrate(table, model="Linear", weight="None", origin="Include intercept", use_is=False, blank_on=False,
              blank_mode=BLANK_MODES[0], blank_qc=False):
    """Fit the curve and calculate every row. Returns (fit dict or None, table with Response, Calculated, Blank
    subtracted, Result and Flags)."""
    t = tidy(table)
    sig = t["Signal"].astype(float).copy()
    blank_signal = np.nan
    blanks = t["Type"] == "Blank"
    if blank_on and not np.isfinite(sig[blanks]).any():
        raise ValueError("Blank correction requires at least one blank with a finite signal.")
    if blank_on and blank_mode == BLANK_MODES[1]:
        bs = sig[blanks & np.isfinite(sig)]
        blank_signal = float(bs.mean()) if bs.notna().any() else 0.0
        m = ~blanks & t["Subtract blank"]
        t["Signal blank-corrected"] = np.where(m, sig - blank_signal, sig)
        sig = t["Signal blank-corrected"].astype(float)
    if use_is:
        with np.errstate(divide="ignore", invalid="ignore"):
            resp = sig / t["IS signal"].where(t["IS signal"] > 0)
    else:
        resp = sig
    t["Response"] = resp
    std = (t["Type"] == "Standard") & t["Use"] & t["Known"].notna() & t["Response"].notna()
    fit = fit_curve(t.loc[std, "Known"], t.loc[std, "Response"], model, weight, origin) if std.any() else None
    t["Calculated"] = inverse(fit, t["Response"].to_numpy(float)) if fit else np.nan
    t["Blank subtracted"] = np.nan
    if blank_on and blank_mode == BLANK_MODES[0] and fit:
        b = t.loc[blanks, "Calculated"]
        b = b[np.isfinite(b)]
        if b.empty:
            raise ValueError("Blank correction requires a blank that can be calculated with this curve and internal standard.")
        bmean = float(b.clip(lower=0).mean())
        kinds = ("Sample", "QC") if blank_qc else ("Sample",)
        m = t["Type"].isin(kinds) & t["Subtract blank"] & t["Calculated"].notna()
        t["Before blank"] = t["Calculated"]
        t.loc[m, "Blank subtracted"] = bmean
        t.loc[m, "Calculated"] = (t.loc[m, "Calculated"] - bmean).clip(lower=0)
    elif blank_on and np.isfinite(blank_signal):
        t.loc[~blanks & t["Subtract blank"], "Blank subtracted"] = blank_signal  # in signal units
    t["Result"] = t["Calculated"] * t["Dilution factor"]
    flags = []
    lod, loq = (fit.get("LOD", np.nan), fit.get("LOQ", np.nan)) if fit else (np.nan, np.nan)
    top = fit.get("Max std", np.nan) if fit else np.nan
    for _, r in t.iterrows():
        f = []
        v = r["Calculated"]
        if fit is None:
            f.append("no curve")
        elif not np.isfinite(v):
            f.append("no value")
        else:
            if "Before blank" in t and np.isfinite(r.get("Blank subtracted", np.nan)) and \
                    r["Before blank"] <= r["Blank subtracted"]:
                f.append("≤ blank")
            if np.isfinite(lod) and v < lod:
                f.append("< LOD")
            elif np.isfinite(loq) and v < loq:
                f.append("< LOQ")
            if np.isfinite(top) and v > top * 1.0001:
                f.append("above top standard")
        if r["Type"] == "Standard" and not r["Use"]:
            f.append("excluded")
        flags.append(", ".join(f))
    t["Flags"] = flags
    acc = (t["Type"].isin(["Standard", "QC"])) & t["Known"].gt(0)
    t["Accuracy %"] = np.where(acc, 100 * t["Calculated"] / t["Known"].where(t["Known"] > 0), np.nan)
    if fit:
        fit = dict(fit, **{"Calibrate with": "ratio to internal standard" if use_is else "reference standard only",
                           "Blank": (blank_mode.split(" (")[0].lower() if blank_on else "not subtracted"),
                           "Blank signal": blank_signal})
    return fit, t


class Converter:
    """A fitted curve as a reading → amount converter (used by the growth test for its time course):
    to_cells(signal), in_range(amount), loq, summary. The blank signal is subtracted first when the blank was
    subtracted from the signal; an internal-standard ratio cannot be applied to a single reading column."""

    def __init__(self, fit):
        self.fit = fit
        bs = fit.get("Blank signal", np.nan)
        self.blank = float(bs) if fit.get("Blank", "").startswith("from the signal") and np.isfinite(bs) else 0.0
        self.x = np.array([fit["Min std"], fit["Max std"]], float)
        self.r2 = fit.get("R²", np.nan)

    def to_cells(self, signal):
        return inverse(self.fit, np.asarray(signal, float) - self.blank)

    def in_range(self, amount):
        a = np.asarray(amount, float)
        return (a >= self.x.min()) & (a <= self.x.max())

    @property
    def loq(self):
        return float(self.fit.get("LOQ", np.nan))
