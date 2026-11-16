"""The calibration panel that any section can embed: standards and samples in one table (from the loaded data or
typed in), the choices of the quantitation batch (reference standard only or ratio to an internal standard, model,
weighting, origin, standards in or out, blank subtraction for all and per row), the curve, and the calculated
amounts — added as a new column to the data so the section can use them at once.

    from jilfema.modules from jilfema.streamlit_compat import responsive

import calib_panel
    out = calib_panel.panel("eco_cal", df, amount="Cells per mL", signal="Fluorescence (RFU)")
    if out: fit, table = out["fit"], out["table"]
"""

import numpy as np
import pandas as pd
import plotly.graph_objects as go
import streamlit as st

from jilfema import calibkit as CK
from jilfema.common import download_df, numeric_cols, show_fig

S = st.session_state


def _guess(cols, words, skip=()):
    return next((c for c in cols if c not in skip and any(w in str(c).lower() for w in words)), None)


def _sel(label, opts, guess, key, help=None):
    return st.selectbox(label, opts, index=opts.index(guess) if guess in opts else 0, key=key, help=help)


def _example(levels=None):
    levels = levels or [0.5, 1, 2, 5, 10, 20]
    rows = [{"Name": f"Std {v:g}", "Type": "Standard", "Known": v, "Signal": None} for v in levels]
    rows += [{"Name": "Blank", "Type": "Blank", "Known": None, "Signal": None}]
    rows += [{"Name": f"Sample {k}", "Type": "Sample", "Known": None, "Signal": None} for k in (1, 2, 3)]
    return CK.tidy(pd.DataFrame(rows))


def panel(key, df=None, amount="Concentration", signal="Signal", unit="", add_to_data=True, intro=None, levels=None):
    """Draw the panel. Returns {"fit", "table", "settings"} once a curve is fitted, else None."""
    st.caption(intro or "Standards (known amount) and samples in one table → curve → calculated amounts. Choose what "
               "to include: reference standard only or the ratio to an internal standard, which standards, and "
               "whether the blank is subtracted (all rows or row by row).")
    has_df = df is not None and not df.empty and len(numeric_cols(df)) >= 2
    src = st.radio("Readings", (["From the data table"] if has_df else []) + ["Enter or paste here"],
                   horizontal=True, key=f"{key}_src")
    from_df = src.startswith("From")
    if from_df:
        num, cols = numeric_cols(df), list(df.columns)
        c = st.columns(3)
        with c[0]:
            kn = _sel(f"Known {amount.lower()} (standards; empty for samples)", num,
                      _guess(num, ("known", "conc", "cell", "std", "nominal", "amount", "level")), f"{key}_known")
        with c[1]:
            sg = _sel(f"{signal}", [x for x in num if x != kn],
                      _guess(num, ("signal", "od", "abs", "fluor", "rfu", "area", "response", "intens"), (kn,)),
                      f"{key}_sig")
        with c[2]:
            tc = _sel("Type column (optional)", ["(none)"] + cols, _guess(cols, ("type", "role", "kind")),
                      f"{key}_type", help="Values such as Standard / Blank / QC / Sample. Without it, rows with a "
                                         "known amount are standards and the others samples.")
        c = st.columns(3)
        with c[0]:
            ic = _sel("Internal standard signal (optional)", ["(none)"] + [x for x in num if x not in (kn, sg)],
                      _guess(num, ("istd", "is ", "internal", "_is", "is_"), (kn, sg)), f"{key}_is")
        with c[1]:
            dc = _sel("Dilution factor (optional)", ["(none)"] + num, _guess(num, ("dilut", "dil")), f"{key}_dil")
        with c[2]:
            nc = _sel("Name column (optional)", ["(none)"] + cols, _guess(cols, ("name", "sample", "id")),
                      f"{key}_name")
        none = lambda v: None if v == "(none)" else v  # noqa: E731
        base = CK.from_columns(df, kn, sg, none(tc), none(ic), none(dc), none(nc))
        sig = f"{key}_df_{kn}_{sg}_{tc}_{ic}_{dc}_{nc}_{len(df)}"
        if S.get(f"{key}_sig_cols") != sig:  # columns changed: start the editable copy afresh
            S[f"{key}_sig_cols"], S[f"{key}_tab"] = sig, base
            S[f"{key}_ver"] = S.get(f"{key}_ver", 0) + 1
    else:
        if f"{key}_tab" not in S or S.get(f"{key}_sig_cols") != "typed":
            S[f"{key}_tab"], S[f"{key}_sig_cols"] = _example(levels), "typed"
            S[f"{key}_ver"] = S.get(f"{key}_ver", 0) + 1
    tab = S[f"{key}_tab"]
    has_is = tab["IS signal"].notna().any() or not from_df

    # ---- choices
    c = st.columns([1.4, 1, 1, 1.2])
    mode = c[0].radio("Calibrate with", ["Reference standard only", "Ratio to an internal standard"],
                      key=f"{key}_mode", disabled=not has_is,
                      help="Ratio: response = signal / internal-standard signal, for standards and samples alike. "
                           "Choose an internal-standard signal column to use it.")
    use_is = mode.startswith("Ratio") and has_is
    model = c[1].selectbox("Model", CK.MODELS, key=f"{key}_model")
    weight = c[2].selectbox("Weighting", CK.WEIGHTS, key=f"{key}_w",
                            help="1/x or 1/x² when the spread grows with the amount (wide ranges)")
    origin = c[3].selectbox("Origin", CK.ORIGINS, key=f"{key}_origin")
    with st.expander("➖ Blank subtraction"):
        b = st.columns([1.3, 2, 0.8])
        bl_on = b[0].toggle("Subtract the blank", False, key=f"{key}_bl_on",
                            help="Rows of type Blank give the blank. Untick *Subtract blank* in the table for rows "
                                 "that should keep their value.")
        bl_mode = b[1].radio("Subtract", CK.BLANK_MODES, key=f"{key}_bl_mode")
        bl_qc = b[2].checkbox("QCs too", False, key=f"{key}_bl_qc", disabled=bl_mode != CK.BLANK_MODES[0])
        all_rows = st.columns(2)
        for col, lab, val in ((all_rows[0], "Subtract from every row", True), (all_rows[1], "Subtract from no row",
                                                                               False)):
            if responsive(col.button, lab, key=f"{key}_bl_{val}", stretch=True):
                cur = S.get(f"{key}_cur", tab)
                S[f"{key}_tab"] = cur.assign(**{"Subtract blank": val}) if len(cur) == len(tab) or not from_df else tab
                S[f"{key}_ver"] += 1
                st.rerun()

    if bl_on:
        st.caption("➖ Blank subtraction is on — " + ("blanks' mean calculated amount from the samples"
                   + (" and QCs" if bl_qc else "") if bl_mode == CK.BLANK_MODES[0] else
                   "mean blank signal from every reading") + "; rows with *Subtract blank* unticked keep their value.")
    # ---- table (types, standards in/out, blank per row; typed values when entered here)
    show = [x for x in CK.COLUMNS if x != "IS signal" or use_is or not from_df]
    edit_ok = ["Type", "Use", "Subtract blank"] + ([] if from_df else ["Name", "Known", "Signal", "IS signal",
                                                                         "Dilution factor"])
    ed = st.data_editor(
        tab[show], hide_index=True, num_rows="fixed" if from_df else "dynamic", key=f"{key}_ed{S[f'{key}_ver']}",
        disabled=[x for x in show if x not in edit_ok], height=min(420, 38 + 35 * (len(tab) + 1)),
        column_config={"Type": st.column_config.SelectboxColumn(options=CK.TYPES, required=True),
                       "Known": st.column_config.NumberColumn(f"Known ({unit})" if unit else "Known",
                                                              format="%.4g"),
                       "Use": st.column_config.CheckboxColumn(help="Standards: in the curve (untick to leave a "
                                                                   "level out)"),
                       "Subtract blank": st.column_config.CheckboxColumn(
                           help="Subtract the blank from this row (when blank subtraction is on)")})
    ed = CK.tidy(ed)
    if from_df:  # the editor's base (S[key_tab]) stays as it is; only the editable columns come from the editor
        tab = tab.assign(**{k: ed[k].values for k in edit_ok}) if len(ed) == len(tab) else tab
    else:
        tab = ed
    S[f"{key}_cur"] = tab
    try:
        fit, res = CK.calibrate(tab, model, weight, origin, use_is, bl_on, bl_mode, bl_qc)
    except ValueError as exc:
        st.error(str(exc))
        return None
    if fit is None:
        st.info("No valid calibration curve. Check standard values and model requirements. Point-to-point responses must be strictly monotonic, and a quadratic must not turn within the calibration range.")
        return None

    # ---- curve and results
    k = st.columns(5)
    k[0].metric("R²", "—" if not np.isfinite(fit.get("R²", np.nan)) else f"{fit['R²']:.5f}")
    k[1].metric("Standards used", int(fit["n"]))
    k[2].metric("LOD", "—" if not np.isfinite(fit.get("LOD", np.nan)) else f"{fit['LOD']:.3g}")
    k[3].metric("LOQ", "—" if not np.isfinite(fit.get("LOQ", np.nan)) else f"{fit['LOQ']:.3g}")
    k[4].metric("Range", f"{fit['Min std']:.3g}–{fit['Max std']:.3g}")
    st.caption(f"{fit['Model']}, weighting {fit['Weighting']}, {fit.get('Origin') or ''} · {fit['Equation']} · "
               f"{fit['Calibrate with']} · blank {fit['Blank']}")
    std = res[res["Type"] == "Standard"]
    fig = go.Figure()
    used = std[std["Use"]]
    fig.add_scatter(x=used["Known"], y=used["Response"], mode="markers", name="Standards",
                    marker=dict(size=9, color="#1f6f8b"))
    out = std[~std["Use"]]
    if len(out):
        fig.add_scatter(x=out["Known"], y=out["Response"], mode="markers", name="Left out",
                        marker=dict(size=9, symbol="x", color="#999"))
    xs = np.linspace(0, fit["Max std"] * 1.05, 200)
    fig.add_scatter(x=xs, y=CK.curve_y(fit, xs), mode="lines", name="Curve", line=dict(color="#d1495b"))
    sm = res[res["Type"].isin(["Sample", "QC"]) & res["Calculated"].notna()]
    if len(sm):
        fig.add_scatter(x=sm["Calculated"], y=sm["Response"], mode="markers", name="Samples / QCs",
                        marker=dict(size=8, symbol="diamond", color="#edae49"), text=sm["Name"])
    ylab = f"{signal} / IS signal" if use_is else signal
    fig.update_layout(height=400, xaxis_title=f"{amount}" + (f" ({unit})" if unit else ""), yaxis_title=ylab,
                      title=f"Calibration: {ylab} vs {amount.lower()}", margin=dict(t=50))
    show_fig(fig)
    cols = ["Name", "Type", "Known", "Signal"] + (["Signal blank-corrected"] if "Signal blank-corrected" in res else []) \
        + (["IS signal"] if use_is else []) + ["Response"] + (["Before blank"] if "Before blank" in res else []) \
        + ["Blank subtracted", "Calculated", "Dilution factor", "Result", "Accuracy %", "Flags"]
    view = res[[c for c in cols if c in res]]
    st.dataframe(view.style.format(precision=4, na_rep=""), hide_index=True, height=min(460, 38 + 35 * (len(view) + 1)))
    download_df(view, f"{key}_calibration")
    newcol = f"Calculated {amount}" + (f" ({unit})" if unit else "")
    if add_to_data and from_df and st.button(f"➕ Add “{newcol}” to the data table", key=f"{key}_add",
                                             help="A new column with the result (× dilution factor) of every row — "
                                                  "the rest of the section can use it at once"):
        d = S["df"].copy() if isinstance(S.get("df"), pd.DataFrame) and len(S["df"]) == len(res) else df.copy()
        d[newcol] = res["Result"].to_numpy()
        S["df"] = d
        S["data_version"] = S.get("data_version", 0) + 1
        S[f"{key}_added"] = newcol
        st.rerun()
    if S.get(f"{key}_added"):
        st.success(f"“{S[f'{key}_added']}” is in the data table.")
    settings = {"model": model, "weight": weight, "origin": origin, "use_is": use_is, "blank": bl_on,
                "blank_mode": bl_mode}
    return {"fit": fit, "table": res, "settings": settings}
