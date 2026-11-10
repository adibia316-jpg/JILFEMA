"""Searching scans by fragments, neutral losses, precursors and MS1 ions — a subset of the MassQL query language
(Jarmusch et al. 2025, Nat. Methods; SpectraQL in Bioconductor), e.g. to find all PFAS-like compounds by their
CF3⁻/C2F5⁻ fragments, all glucuronides by the 176.0321 neutral loss, or all chlorinated compounds by the M+2 ratio.

Supported query (case-insensitive), conditions joined by AND:
    QUERY scaninfo(MS2DATA) WHERE MS2PROD=68.9952:TOLERANCEMZ=0.005:INTENSITYPERCENT=5
                            AND MS2NL=176.0321 AND MS2PREC=X AND RTMIN=2 AND RTMAX=10 AND POLARITY=Negative
    QUERY scaninfo(MS1DATA) WHERE MS1MZ=300.10:TOLERANCEPPM=5 AND MS1MZ=302.10:INTENSITYMATCH=Y*0.32
Conditions: MS2PROD (product ion), MS2NL (neutral loss from the precursor), MS2PREC (precursor m/z), MS1MZ (an MS1
ion), RTMIN / RTMAX (minutes), POLARITY. Qualifiers: TOLERANCEMZ (Da, default 0.01), TOLERANCEPPM,
INTENSITYPERCENT (minimum % of the base peak), and for MS1MZ a second ion with INTENSITYMATCH=Y*ratio (± 30 %),
relative to the first MS1MZ. Several MS2PROD values separated by OR inside parentheses match any of them:
MS2PROD=(68.9952 OR 118.9920).
"""

import re

import numpy as np
import pandas as pd

KEYS = ("MS2PROD", "MS2NL", "MS2PREC", "MS1MZ", "RTMIN", "RTMAX", "POLARITY")


def parse(query):
    """Query text → dict(level, conditions [(key, values, qualifiers)])."""
    q = " ".join(str(query).split())
    m = re.match(r"(?i)\s*QUERY\s+scaninfo\((MS1DATA|MS2DATA)\)\s*(WHERE\s+(.*))?$", q)
    if not m:
        raise ValueError("A query starts with QUERY scaninfo(MS2DATA) WHERE … or QUERY scaninfo(MS1DATA) WHERE …")
    level = 2 if m.group(1).upper() == "MS2DATA" else 1
    conds = []
    body = m.group(3) or ""
    for part in re.split(r"(?i)\s+AND\s+", body) if body.strip() else []:
        bits = part.split(":")
        key, _, val = bits[0].partition("=")
        key = key.strip().upper()
        if key not in KEYS:
            raise ValueError(f"Unknown condition '{key}'. Use one of {', '.join(KEYS)}.")
        val = val.strip()
        if key == "POLARITY":
            vals = [val.lower()]
        else:
            vals = [float(v) for v in re.split(r"(?i)\s+OR\s+", val.strip("() ")) if v.strip()]
        quals = {}
        for b in bits[1:]:
            k, _, v = b.partition("=")
            quals[k.strip().upper()] = v.strip()
        conds.append((key, vals, quals))
    return {"level": level, "conditions": conds}


def _tol(mz, quals):
    if "TOLERANCEPPM" in quals:
        return mz * float(quals["TOLERANCEPPM"]) * 1e-6
    return float(quals.get("TOLERANCEMZ", 0.01))


def _has(mz, it, target, quals):
    """Intensity of the most intense peak within tolerance of target (relative to the base peak), or None."""
    if not len(mz):
        return None
    tol = _tol(target, quals)
    sel = np.abs(mz - target) <= tol
    if not sel.any():
        return None
    rel = it[sel].max() / max(it.max(), 1e-12) * 100
    if rel < float(quals.get("INTENSITYPERCENT", 0)):
        return None
    return float(it[sel].max())


def search(runs, query, max_hits=5000):
    """Scans of the runs matching the query: DataFrame Run, Scan, RT, MS level, Precursor m/z and the matched
    values."""
    q = parse(query)
    rows = []
    for name, run in runs.items():
        for i, s in enumerate(run.spectra):
            wrong_level = s.ms_level != 1 if q["level"] == 1 else s.ms_level < 2
            if wrong_level:
                continue
            ok, info = True, {}
            first_ms1 = None
            for key, vals, quals in q["conditions"]:
                if key == "RTMIN":
                    ok &= np.isfinite(s.rt) and s.rt >= vals[0]
                elif key == "RTMAX":
                    ok &= np.isfinite(s.rt) and s.rt <= vals[0]
                elif key == "POLARITY":
                    ok &= str(s.polarity or "").lower().startswith(vals[0][:3])
                elif key == "MS2PREC":
                    ok &= np.isfinite(s.precursor_mz) and any(abs(s.precursor_mz - v) <= _tol(v, quals) for v in vals)
                else:
                    mz, it = np.asarray(s.mz, float), np.asarray(s.intensity, float)
                    hit = None
                    for v in vals:
                        target = s.precursor_mz - v if key == "MS2NL" else v
                        if key == "MS2NL" and not np.isfinite(s.precursor_mz):
                            continue
                        h = _has(mz, it, target, quals)
                        if h is not None and key == "MS1MZ" and "INTENSITYMATCH" in quals and first_ms1:
                            ratio = float(re.sub(r"(?i)^Y\*", "", quals["INTENSITYMATCH"]))
                            if not 0.7 * ratio <= h / first_ms1 <= 1.3 * ratio:
                                h = None
                        if h is not None:
                            hit = (v, h)
                            break
                    if hit is None:
                        ok = False
                    else:
                        info[f"{key} {hit[0]:g}"] = hit[1]
                        if key == "MS1MZ" and first_ms1 is None:
                            first_ms1 = hit[1]
                if not ok:
                    break
            if ok:
                rows.append({"Run": name, "Scan": i, "RT": float(s.rt), "MS level": int(s.ms_level),
                             "Precursor m/z": float(s.precursor_mz) if np.isfinite(s.precursor_mz) else np.nan,
                             **info})
                if len(rows) >= max_hits:
                    return pd.DataFrame(rows)
    return pd.DataFrame(rows)


EXAMPLES = {
    "PFAS: CF₃⁻ or C₂F₅⁻ fragment (negative)":
        "QUERY scaninfo(MS2DATA) WHERE MS2PROD=(68.9952 OR 118.9920):TOLERANCEMZ=0.005:INTENSITYPERCENT=5",
    "Glucuronides: neutral loss of 176.0321":
        "QUERY scaninfo(MS2DATA) WHERE MS2NL=176.0321:TOLERANCEMZ=0.005",
    "Sulfates: neutral loss of SO₃ (79.9568)": "QUERY scaninfo(MS2DATA) WHERE MS2NL=79.9568:TOLERANCEMZ=0.005",
    "Glucuronides (negative): glucuronate fragments 175.0248 / 113.0244":
        "QUERY scaninfo(MS2DATA) WHERE MS2PROD=(175.0248 OR 113.0244):TOLERANCEMZ=0.005:INTENSITYPERCENT=5 AND "
        "POLARITY=Negative",
    "Sulfates (negative): HSO₄⁻ 96.9601 or SO₃⁻• 79.9574 fragment":
        "QUERY scaninfo(MS2DATA) WHERE MS2PROD=(96.9601 OR 79.9574):TOLERANCEMZ=0.005:INTENSITYPERCENT=5 AND "
        "POLARITY=Negative",
    "Glutathione conjugates (positive): neutral loss of 129.0426 (pyroglutamic acid)":
        "QUERY scaninfo(MS2DATA) WHERE MS2NL=129.0426:TOLERANCEMZ=0.005 AND POLARITY=Positive",
    "Glutathione conjugates (negative): fragment 272.0888":
        "QUERY scaninfo(MS2DATA) WHERE MS2PROD=272.0888:TOLERANCEMZ=0.005:INTENSITYPERCENT=5 AND POLARITY=Negative",
    "Phosphocholine lipids: fragment 184.0733 (positive)":
        "QUERY scaninfo(MS2DATA) WHERE MS2PROD=184.0733:TOLERANCEMZ=0.005:INTENSITYPERCENT=10",
    "One chlorine: MS1 ion with an M+2 at 32 %":
        "QUERY scaninfo(MS1DATA) WHERE MS1MZ=300.1000:TOLERANCEPPM=5 AND MS1MZ=302.0970:TOLERANCEPPM=10:"
        "INTENSITYMATCH=Y*0.32",
}
