"""Acquisition modes of an LC-MS run and chromatographic peak integration.

Recognised from the converted (mzML) data, for Waters, Agilent, Thermo and Sciex alike:
- Full-scan MS (MS1), centroid or continuum/profile
- MSᴱ / All Ions / AIF (Waters, Agilent, Thermo): low- and high-energy full scans without a precursor
- DDA (Waters Fast DDA, Agilent Auto MS/MS, Thermo ddMS2): MS/MS of changing precursors, narrow windows
- PRM / ToF-MRM / targeted MS/MS (Agilent Targeted MS/MS, Waters ToF-MRM): MS/MS of a fixed list of precursors
- DIA / SWATH (wide, often stepped isolation windows)
- MRM / SRM (triple quadrupoles: Waters Xevo TQ, Agilent 6400): Q1/Q3 transition chromatograms
- SIR / SIM: single-ion chromatograms or SIM spectra
- Lock-mass / reference functions (Waters LockSpray): few scans of a calibrant
"""

import numpy as np
import pandas as pd

NARROW_WINDOW_DA = 4.0  # isolation windows up to this width are "narrow" (DDA, PRM); wider ones are DIA


def describe(run):
    """One row per (function, MS level) with the recognised acquisition mode, plus one per group of stored
    MRM/SIM chromatograms."""
    rows = []
    groups = {}
    for s in run.spectra:
        groups.setdefault((s.function, s.ms_level, s.meta.get("scan_type", "full scan") if s.meta else "full scan"),
                          []).append(s)
    n_scans = {k: len(v) for k, v in groups.items()}
    full_ms1 = [k for k in groups if k[1] == 1 and k[2] == "full scan"]
    biggest = max(n_scans.values()) if n_scans else 0
    for (func, lvl, stype), sp in sorted(groups.items()):
        rts = np.array([s.rt for s in sp], float)
        prec = np.array([s.precursor_mz for s in sp], float)
        ces = np.array([s.collision_energy for s in sp], float)
        widths = np.array([(s.meta["isolation"][1] - s.meta["isolation"][0]) if s.meta and "isolation" in s.meta
                           else np.nan for s in sp], float)
        n_prec = len(np.unique(np.round(prec[np.isfinite(prec)], 1)))
        detail = ""
        if stype == "SIM":
            mode = "SIR / SIM"
        elif stype == "SRM":
            mode = "MRM / SRM (spectra)"
        elif lvl == 1:
            if len(sp) < 0.2 * biggest and len(full_ms1) > 1:
                mode = "Lock mass / reference (likely)"
            elif len(full_ms1) > 1 and func > 1 and any(f>1 for f,lv,t in full_ms1) and func == min(f for f, lv, t in full_ms1 if f > 1):
                mode = "MSᴱ / All Ions — high energy (likely)"
            elif len(full_ms1) > 1:
                mode = "MSᴱ / All Ions — low energy (likely)" if func == min(f for f, _, _ in full_ms1) else "Full-scan MS"
            else:
                mode = "Full-scan MS"
            if np.isfinite(ces).any():
                detail = f"collision energy {np.nanmin(ces):g}–{np.nanmax(ces):g} eV"
        elif not np.isfinite(prec).any():
            if stype == "MS/MS":
                mode = "MS/MS — precursor metadata missing"
                detail = "Cannot link scans to a precursor; convert to mzML preserving per-scan precursor metadata."
            else:
                mode = "All-ions fragmentation / MSᴱ high energy"
        elif np.isfinite(widths).any() and np.nanmedian(widths) > NARROW_WINDOW_DA:
            mode = "DIA / SWATH"
            detail = (f"{n_prec} windows, median width {np.nanmedian(widths):.1f} Da, "
                      f"{np.nanmin(prec - widths / 2):.0f}–{np.nanmax(prec + widths / 2):.0f} m/z")
        elif n_prec <= 60 and len(sp) >= 5 * max(n_prec, 1):
            mode = "Targeted MS/MS (PRM / ToF-MRM)"
            detail = f"{n_prec} precursor(s), each fragmented repeatedly"
        else:
            mode = "DDA (data-dependent MS/MS)"
            detail = f"{n_prec} different precursors"
        rows.append({"Function": func or None, "MS level": lvl, "Mode": mode, "Scans": len(sp),
                     "RT (min)": f"{np.nanmin(rts):.2f}–{np.nanmax(rts):.2f}" if np.isfinite(rts).any() else "",
                     **_function_details(sp, rts, ces), "Details": detail})
    srm = [c for c in getattr(run, "chromatograms", []) if getattr(c, "is_transition", False)]
    sim = [c for c in getattr(run, "chromatograms", []) if getattr(c, "is_sim", False)
           and not getattr(c, "is_transition", False)]
    if srm:
        q1 = {round(c.q1, 2) for c in srm if np.isfinite(c.q1)}
        rows.append({"Function": None, "MS level": 2, "Mode": "MRM / SRM", "Scans": len(srm), "RT (min)": "",
                     "Details": f"{len(srm)} transitions from {len(q1)} precursor(s)"})
    if sim:
        rows.append({"Function": None, "MS level": 1, "Mode": "SIR / SIM", "Scans": len(sim), "RT (min)": "",
                     "Details": f"{len(sim)} ion channels"})
    return pd.DataFrame(rows)


def _mz_range(s):
    r = s.meta.get("mz_range") if s.meta else None
    if r is not None:
        return r
    mz = s.mz
    return (float(mz[0]), float(mz[-1])) if len(mz) else (np.nan, np.nan)


def _function_details(sp, rts, ces):
    """Polarity, observed m/z range, scan time, data type and collision energy of one function (as the function
    list of MassLynx or the scan filters of Xcalibur)."""
    sample = sp if len(sp) <= 400 else [sp[i] for i in np.linspace(0, len(sp) - 1, 400).astype(int)]
    ranges = np.array([_mz_range(s) for s in sample], float)
    pol = sorted({s.polarity for s in sp if s.polarity})
    t = np.sort(rts[np.isfinite(rts)])
    dt = float(np.median(np.diff(t)) * 60) if len(t) > 2 else np.nan
    filters = pd.Series([(s.meta or {}).get("filter", "") for s in sample]).replace("", np.nan).dropna()
    out = {"Polarity": "/".join("+" if p == "positive" else "−" for p in pol) or "?",
           "m/z range": (f"{np.nanmin(ranges[:, 0]):.1f}–{np.nanmax(ranges[:, 1]):.1f}"
                         if np.isfinite(ranges).any() else ""),
           "Scan time (s)": round(dt, 3) if np.isfinite(dt) else np.nan,
           "Data": "centroid" if all(s.centroided for s in sample) else "profile"}
    if np.isfinite(ces).any():
        out["CE (eV)"] = (f"{np.nanmin(ces):g}" if np.nanmin(ces) == np.nanmax(ces) else
                          f"{np.nanmin(ces):g}–{np.nanmax(ces):g}")
    if len(filters):
        out["Scan filter"] = filters.mode().iloc[0][:80]
    return out


def function_scans(run, function=None, ms_level=None):
    """Scans of one function and/or MS level (all when None)."""
    return [s for s in run.spectra if (function is None or s.function == function)
            and (ms_level is None or s.ms_level == ms_level)]


def precursor_table(run, ms_level=2):
    """Distinct precursors of the MS/MS scans (rounded to 0.01) with scan count, RT range and CE."""
    rec = [(round(s.precursor_mz, 2), s.rt, s.collision_energy, s.precursor_charge) for s in run.spectra
           if s.ms_level == ms_level and np.isfinite(s.precursor_mz)]
    if not rec:
        return pd.DataFrame()
    d = pd.DataFrame(rec, columns=["Precursor m/z", "RT", "CE", "Charge"])
    return (d.groupby("Precursor m/z").agg(Scans=("RT", "size"), **{"First RT": ("RT", "min"), "Last RT": ("RT", "max"),
                                                                     "CE (eV)": ("CE", "median"),
                                                                     "Charge": ("Charge", "max")})
            .reset_index().sort_values("Scans", ascending=False))


def integrate(t, y, lo=None, hi=None, baseline="linear"):
    """Peak area (intensity × min and × s), height, apex time, width at half height and signal-to-noise between
    lo and hi (whole trace if None). Baseline: 'linear' between the window ends, or 'none'."""
    t, y = np.asarray(t, float), np.asarray(y, float)
    if t.ndim!=1 or y.ndim!=1 or t.shape!=y.shape:raise ValueError('Chromatogram times and intensities must have matching shapes.')
    if baseline not in ('linear','none'):raise ValueError('Choose linear or none baseline.')
    finite=np.isfinite(t)&np.isfinite(y);t,y=t[finite],y[finite]
    if not len(t):return {'Area (×min)':0.,'Area (×s)':0.,'Height':0.,'Apex RT':np.nan,'FWHM (s)':np.nan,'S/N':np.nan,'Points':0}
    if lo is not None and hi is not None and hi<lo:raise ValueError('Integration end must follow the start.')
    o = np.argsort(t,kind='stable')
    t, y = t[o], y[o]
    lo = t[0] if lo is None else float(lo)
    hi = t[-1] if hi is None else float(hi)
    if not np.isfinite(lo) or not np.isfinite(hi):
        raise ValueError("Integration boundaries must be finite.")
    m = (t >= lo) & (t <= hi)
    if m.sum() < 2:
        return {"Area (×min)": 0.0, "Area (×s)": 0.0, "Height": 0.0, "Apex RT": np.nan, "FWHM (s)": np.nan,
                "S/N": np.nan, "Points": int(m.sum())}
    tw, yw = t[m], y[m]
    base = np.interp(tw, [tw[0], tw[-1]], [yw[0], yw[-1]]) if baseline == "linear" else np.zeros_like(yw)
    sig = np.clip(yw - base, 0, None)
    area = float(np.sum((sig[1:] + sig[:-1]) / 2 * np.diff(tw)))
    k = int(np.argmax(sig))
    h = float(sig[k])
    above = np.nonzero(sig >= h / 2)[0]
    fwhm = (tw[above[-1]] - tw[above[0]]) * 60 if h>0 and len(above) > 1 else np.nan
    outside = y[~m]
    noise = 1.4826 * np.median(np.abs(outside - np.median(outside))) if len(outside) >= 5 else np.nan
    sn = h / noise if noise and np.isfinite(noise) and noise > 0 else np.nan
    return {"Area (×min)": area, "Area (×s)": area * 60, "Height": h, "Apex RT": float(tw[k]), "FWHM (s)": fwhm,
            "S/N": sn, "Points": int(m.sum())}


def auto_window(t, y, half_width_min=0.15):
    """Integration window around the highest point of the trace."""
    t, y = np.asarray(t, float), np.asarray(y, float)
    finite=np.isfinite(t)&np.isfinite(y);t,y=t[finite],y[finite]
    if not len(t):
        return None, None
    a = t[int(np.argmax(y))]
    return a - half_width_min, a + half_width_min


# ---------------------------------------------------------------- fragments of a chromatographic peak

def _trace(scans, mz, tol_da, exact=False):
    """Intensity of an ion over the scans. Survey scans of large (indexed) files use the peaks kept in the index
    (the most intense of each scan), so the file is not read scan by scan; exact=True reads every scan."""
    t = np.array([s.rt for s in scans], float)
    y = np.empty(len(scans))
    for k, s in enumerate(scans):
        if not exact and hasattr(s, "cached_peaks"):
            smz, sint = s.cached_peaks()
            if len(smz) or s.n_peaks == 0:
                lo, hi = (np.searchsorted(smz,mz-tol_da,side='left'),np.searchsorted(smz,mz+tol_da,side='right'))
                y[k] = sint[lo:hi].sum()
                continue
        lo, hi = (np.searchsorted(s.mz,mz-tol_da,side='left'),np.searchsorted(s.mz,mz+tol_da,side='right'))
        y[k] = s.intensity[lo:hi].sum()
    return t, y


def fragment_scans(run, precursor_mz, rt_lo, rt_hi, prec_tol=0.5):
    """MS/MS scans that fragment the precursor in the RT window, and how they were acquired:
    DDA / PRM / DIA (MS2 scans selecting the precursor), else MSᴱ / All Ions (high-energy scans without a
    precursor: MS2 without precursor, or the second full-scan function)."""
    from jilfema.ms.io import selects_precursor
    inwin = [s for s in run.spectra if rt_lo <= s.rt <= rt_hi]
    ms2 = [s for s in inwin if s.ms_level == 2 and np.isfinite(s.precursor_mz)
           and selects_precursor(s, precursor_mz, prec_tol)]
    if ms2:
        iso = ms2[0].meta.get("isolation") if ms2[0].meta else None
        wide = iso and iso[1] - iso[0] > NARROW_WINDOW_DA
        return ms2, "DIA window" if wide else "MS/MS of the precursor (DDA / PRM / ToF-MRM)"
    allions = [s for s in inwin if s.ms_level == 2 and not np.isfinite(s.precursor_mz)
               and (s.meta or {}).get("scan_type") != "MS/MS"]
    if allions:
        return allions, "All-ions fragmentation (no precursor selection)"
    funcs = sorted({s.function for s in inwin if s.ms_level == 1 and s.function})
    if len(funcs) >= 2:
        return [s for s in inwin if s.ms_level == 1 and s.function == funcs[1]], \
            f"MSᴱ high energy (function {funcs[1]})"
    return [], "no fragment scans found"


def survey_scans(run, rt_lo, rt_hi, function=None, polarity=None):
    """Survey scans in one function and polarity, ordered by acquisition time."""
    ms1 = [s for s in run.spectra if s.ms_level == 1 and rt_lo <= s.rt <= rt_hi
           and (polarity is None or s.polarity == polarity)]
    funcs = sorted({s.function for s in ms1})
    selected = function if function is not None else (funcs[0] if funcs else None)
    return sorted([s for s in ms1 if s.function == selected], key=lambda s:s.rt)


def fragment_check(run, precursor_mz, rt, rt_window=0.5, tol=10.0, unit="ppm", n_fragments=3, fragments=None,
                   min_mz=None, source=None, survey_function=None, polarity=None, exact=True):
    """Fragments of the chromatographic peak of precursor_mz at rt: their XICs, co-elution with the precursor
    (Pearson r over the peak, apex shift) and the MS/MS spectrum at the apex. Returns a dict."""
    from jilfema.ms import chem
    lo, hi = rt - rt_window, rt + rt_window
    ms1 = survey_scans(run, lo, hi, function=survey_function, polarity=polarity)
    frag, how = source if source is not None else fragment_scans(run, precursor_mz, lo, hi)
    frag = [s for s in frag if polarity is None or s.polarity == polarity]
    out = {"how": how, "ms1": None, "fragments": [], "table": pd.DataFrame(), "apex_spectrum": None}
    if ms1:
        out["ms1"] = _trace(ms1, precursor_mz, chem.tol_da(precursor_mz, tol, unit), exact=exact)
    if not frag:
        return out
    frag = sorted(frag, key=lambda s: s.rt)
    apex_rt = out["ms1"][0][int(np.argmax(out["ms1"][1]))] if out["ms1"] is not None and out["ms1"][1].max() > 0 else rt
    k = int(np.argmin(np.abs(np.array([s.rt for s in frag]) - apex_rt)))
    near = frag[max(k - 1, 0):k + 2]  # sum the apex scan and its neighbours for a cleaner spectrum
    from jilfema.ms.lazy import centroid_profile
    arrays=[(s.mz,s.intensity) if s.centroided else centroid_profile(s.mz,s.intensity) for s in near]
    mz_all=np.concatenate([m for m,_ in arrays])
    int_all=np.concatenate([y for _,y in arrays])
    order=np.argsort(mz_all)
    mz_all,int_all=mz_all[order],int_all[order]
    from jilfema.ms.tools import _centroid
    mz_all, int_all = _centroid(mz_all, int_all, tol, unit)
    out["apex_spectrum"] = (mz_all, int_all, frag[k].rt)
    if fragments is not None:
        chosen = list(fragments)
    else:
        lower = min_mz if min_mz else 0
        cand = (mz_all < precursor_mz - 1.0) & (mz_all > lower)
        idx = np.argsort(int_all[cand])[::-1]
        chosen, cm = [], mz_all[cand][idx]
        for m in cm:  # skip isotopes/near duplicates of fragments already chosen
            if all(abs(m-c) > 2*max(chem.tol_da(m,tol,unit),chem.tol_da(c,tol,unit)) for c in chosen):
                chosen.append(float(m))
            if len(chosen) >= n_fragments:
                break
    pt = pi = None
    if out["ms1"] is not None:
        pt, pi = out["ms1"]
    rows = []
    for m in chosen:
        t, y = _trace(frag, m, chem.tol_da(m, tol, unit), exact=exact)
        out["fragments"].append((m, t, y))
        r = shift = np.nan
        if pt is not None and len(t) > 2 and y.max() > 0 and pi.max() > 0:
            p_on_t = np.interp(t, pt, pi)
            if np.std(y) > 0 and np.std(p_on_t) > 0:
                r = float(np.corrcoef(p_on_t, y)[0, 1])
            shift = (t[int(np.argmax(y))] - pt[int(np.argmax(pi))]) * 60
        a = int(np.argmin(np.abs(mz_all - m))) if len(mz_all) else None
        rel = 100 * int_all[a] / int_all.max() if a is not None and int_all.max() > 0 else np.nan
        rows.append({"Fragment m/z": m, "Relative intensity (%)": rel, "Correlation with precursor": r,
                     "Apex shift (s)": shift, "Neutral loss (Da)": precursor_mz - m,
                     "Co-elutes": bool(np.isfinite(r) and r >= 0.8 and abs(shift) <= 6)})
    out["table"] = pd.DataFrame(rows)
    return out


def fragment_sources(run, precursor_mz, rt_lo, rt_hi, prec_tol=0.5,
                     survey_function=None, mse_functions=None, polarity=None):
    """Every set of fragment scans of the precursor in the RT window, one per acquisition function and collision
    energy: DDA / PRM / ToF-MRM MS/MS, DIA windows, all-ions MS2 and the high-energy functions of MSᴱ (each Waters
    function after the first full-scan function, except small lock-mass functions). Returns [(label, scans)]."""
    from jilfema.ms.io import selects_precursor
    inwin = [s for s in run.spectra if rt_lo <= s.rt <= rt_hi
             and (polarity is None or s.polarity == polarity)]
    groups = {}
    for s in inwin:
        if s.ms_level < 2:
            continue
        ce = round(s.collision_energy, 1) if np.isfinite(s.collision_energy) else None
        if np.isfinite(s.precursor_mz):
            if not selects_precursor(s, precursor_mz, prec_tol):
                continue
            iso = s.meta.get("isolation") if s.meta else None
            kind = "DIA window" if iso and iso[1] - iso[0] > NARROW_WINDOW_DA else "MS/MS of the precursor (DDA / PRM / ToF-MRM)"
        else:
            if (s.meta or {}).get("scan_type") == "MS/MS":
                continue  # Direct Waters DDA without scan-specific precursor metadata is not all-ions evidence.
            kind = "All-ions fragmentation"
        groups.setdefault((kind, s.function, ce), []).append(s)
    ms1 = [s for s in inwin if s.ms_level == 1]
    funcs = sorted({s.function for s in ms1})
    survey = survey_function if survey_function is not None else (funcs[0] if funcs else None)
    if mse_functions is not None:
        selected = set(mse_functions)
        if survey in selected:
            raise ValueError("A function cannot be both the precursor survey and MSᴱ high energy.")
        kind = "MSᴱ high energy (selected function)"
    else:
        counts = {f:sum(s.function==f for s in ms1) for f in funcs}
        biggest = max(counts.values(),default=0)
        selected = {f for f in funcs if f!=survey and counts[f]>=.2*biggest}
        kind = "MSᴱ high energy (inferred; verify method)"
    for scan in ms1:
        if scan.function in selected:
            ce = round(scan.collision_energy,1) if np.isfinite(scan.collision_energy) else None
            groups.setdefault((kind,scan.function,ce),[]).append(scan)
    out = []
    for (kind, func, ce), sc in sorted(groups.items(), key=lambda kv: (kv[0][0], kv[0][1] or 0, kv[0][2] or 0)):
        label = kind + (f", function {func}" if func else "") + (f", CE {ce:g} eV" if ce is not None else "")
        out.append((label, sorted(sc, key=lambda s: s.rt)))
    return out


def apex_ms1(run, rt, rt_window=0.5, n_sum=3, mz=None, tol_da=0.01, survey_function=None, polarity=None):
    """Sum of the survey (MS1) scans at the apex: the scan nearest rt (or the one where mz is most intense) and
    its neighbours. Returns (mz, intensity, apex RT) or None."""
    ms1 = survey_scans(run, rt-rt_window, rt+rt_window, function=survey_function, polarity=polarity)
    if not ms1:
        return None
    if mz is not None:
        t, y = _trace(ms1, mz, tol_da, exact=True)
        k = int(np.argmax(y)) if y.max() > 0 else int(np.argmin(np.abs(t - rt)))
    else:
        k = int(np.argmin(np.abs(np.array([s.rt for s in ms1]) - rt)))
    near = ms1[max(k - n_sum // 2, 0):k + n_sum // 2 + 1]
    m = np.concatenate([s.mz for s in near])
    i = np.concatenate([s.intensity for s in near])
    o = np.argsort(m)
    m, i = m[o], i[o]
    if not all(s.centroided for s in near):
        from jilfema.ms.lazy import centroid_profile
        m, i = centroid_profile(m, i)
    else:  # merge the same ion from neighbouring scans
        m, i = _merge(m, i, tol_da)
    return m, i, ms1[k].rt


def _merge(mz, intensity, tol_da):
    if not len(mz):
        return mz, intensity
    groups = np.r_[0, np.cumsum(np.diff(mz) > tol_da)]
    tot = np.bincount(groups, intensity)
    wm = np.bincount(groups, intensity * mz) / np.where(tot > 0, tot, 1)
    return wm, tot


def coeluting_ions(run, precursor_mz, rt, rt_window=0.5, tol=10.0, unit="ppm", n=15, polarity=1,
                   survey_function=None, polarity_scope=None):
    """Ions of the survey scans that co-elute with the precursor: isotopes, adducts, in-source fragments, dimers.
    Each is labelled with its likely relation to the precursor. Returns a DataFrame."""
    from jilfema.ms import chem
    ap = apex_ms1(run, rt, rt_window, mz=precursor_mz, tol_da=chem.tol_da(precursor_mz, tol, unit),
                  survey_function=survey_function,polarity=polarity_scope)
    if ap is None:
        return pd.DataFrame()
    mz, it, art = ap
    lo, hi = rt - rt_window, rt + rt_window
    ms1 = survey_scans(run,lo,hi,function=survey_function,polarity=polarity_scope)
    pt, pi = _trace(ms1,precursor_mz,chem.tol_da(precursor_mz,tol,unit),exact=True)
    order = np.argsort(it)[::-1]
    chosen = []
    for k in order:
        if all(abs(mz[k] - c) > 0.02 for c in chosen):
            chosen.append(float(mz[k]))
        if len(chosen) >= 4 * n:
            break
    rows = []
    adducts = [a for a in chem.ADDUCTS.values() if np.sign(a.charge) == polarity]
    main = next((a for a in adducts if a.name in ("[M+H]+", "[M-H]-")), adducts[0])
    neutral = main.neutral(precursor_mz)
    losses = {f: chem.monoisotopic_mass(chem.parse_formula(f)) for f in chem.neutral_losses()}
    for m in chosen:
        t, y = _trace(ms1,m,chem.tol_da(m,tol,unit),exact=True)
        r = float(np.corrcoef(pi, y)[0, 1]) if np.std(y) > 0 and np.std(pi) > 0 else np.nan
        if not (np.isfinite(r) and r >= 0.8) and abs(m - precursor_mz) > 0.01:
            continue
        d = m - precursor_mz
        rel = ""
        tol_da = max(chem.tol_da(m, tol, unit), 0.003)
        if abs(d) <= tol_da:
            rel = "precursor"
        elif 0 < d < 4.1 and abs(d / C13_ - round(d / C13_)) * C13_ < max(3 * tol_da, 0.012):
            rel = f"isotope M+{round(d / C13_)}"
        else:
            for a in adducts:
                if a is not main and abs(a.mz(neutral) - m) <= tol_da:
                    rel = f"adduct {a.name} (if the precursor is {main.name})"
                    break
            if not rel and d < 0:
                for f, lm in losses.items():
                    if abs(-d - lm) <= tol_da:
                        rel = f"in-source fragment (− {f})"
                        break
                if not rel:
                    rel = "in-source fragment or co-eluting ion"
            elif not rel:
                rel = "co-eluting ion (adduct, cluster or other compound)"
        rows.append({"m/z": m, "Relative intensity (%)": 100 * it[np.argmin(np.abs(mz - m))] / it.max(),
                     "Δ m/z to precursor": d, "Correlation with precursor": r, "Likely relation": rel})
        if len(rows) >= n:
            break
    return pd.DataFrame(rows).sort_values("m/z").reset_index(drop=True) if rows else pd.DataFrame()


C13_ = 1.003355


def mrm_for_precursor(run, precursor_mz, rt, rt_window=0.5, q1_tol=0.5, half_width=0.15):
    """MRM/SRM transitions whose Q1 matches the precursor, integrated around their apex in the RT window, with ion
    ratios to the most intense transition. Returns a DataFrame and the traces [(label, t, y)]."""
    tr = [c for c in getattr(run, "chromatograms", []) if getattr(c, "is_transition", False)
          and np.isfinite(c.q1) and abs(c.q1 - precursor_mz) <= q1_tol]
    rows, traces = [], []
    for c in tr:
        cid, _, t, y = c
        m = (t >= rt - rt_window) & (t <= rt + rt_window)
        if m.sum() < 3:
            continue
        a, b = auto_window(t[m], y[m], half_width)
        r = integrate(t, y, a, b)
        rows.append({"Transition": f"{c.q1:.3f} > {c.q3:.3f}", "Q3 (product)": c.q3, "CE (eV)": c.ce, **r})
        traces.append((f"{c.q1:.2f} > {c.q3:.2f}", t[m], y[m]))
    d = pd.DataFrame(rows)
    if len(d):
        d["Ion ratio (% of quantifier)"] = 100 * d["Area (×min)"] / d["Area (×min)"].max()
        d["Role"] = np.where(d["Ion ratio (% of quantifier)"] >= 99.999, "quantifier", "qualifier")
    return d, traces
