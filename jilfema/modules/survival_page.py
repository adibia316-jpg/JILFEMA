"""🐟 Ecotoxicology → ⏳ Survival over time: Kaplan-Meier, LT50, LC50 at each observation time and GUTS-RED."""

import numpy as np
import pandas as pd
import plotly.express as px
import plotly.graph_objects as go
import streamlit as st

from jilfema import survival as V
from jilfema.common import download_df, numeric_cols, show_fig

S = st.session_state
COLORS = px.colors.qualitative.Bold


def page(df):
    st.caption("For tests where survivors are counted over time (fish OECD 203, Daphnia OECD 202, sediment and "
               "chronic tests): one row per observation with the time, the concentration (or group), the replicate "
               "and the number **alive**. Gives survival curves, the median time to death (LT50), the LC50 at every "
               "observation time, and GUTS-RED toxicokinetic-toxicodynamic models (EFSA 2018) that predict "
               "survival for any exposure duration.")
    c1, c2 = st.columns([3, 1])
    if c2.button("Use the example fish test", key="sv_example"):
        S["sv_example_df"] = V.example()[0]
    d = S.get("sv_example_df") if S.get("sv_example_df") is not None else df
    if S.get("sv_example_df") is not None:
        c1.info("Using the simulated fish test (5 concentrations + control, 2 × 10 fish, days 0–4).")
        if c2.button("Use my data instead", key="sv_mine"):
            S.pop("sv_example_df", None)
            st.rerun()
    if d is None or getattr(d, "empty", True):
        st.info("Load your data in the sidebar, or use the example.")
        return
    num = numeric_cols(d)
    c = st.columns(4)
    tcol = c[0].selectbox("Time", num, index=_idx(num, r"day|time|hour|h\b"), key="sv_time")
    ccol = c[1].selectbox("Concentration / group", [x for x in d.columns if x != tcol],
                          index=_idx([x for x in d.columns if x != tcol], r"conc|dose|mg|µg|treat|group"),
                          key="sv_conc")
    acol = c[2].selectbox("Number alive", [x for x in num if x not in (tcol, ccol)],
                          index=_idx([x for x in num if x not in (tcol, ccol)], r"alive|surviv|live"), key="sv_alive")
    rep = c[3].selectbox("Replicate (tank, vessel)", ["(none)"] + [x for x in d.columns if x not in (tcol, ccol, acol)],
                         index=1 + _idx([x for x in d.columns if x not in (tcol, ccol, acol)], r"tank|rep|vessel|beaker"),
                         key="sv_rep")
    dd = d[[tcol, ccol, acol] + ([] if rep == "(none)" else [rep])].dropna()
    t0 = dd[tcol].min()
    first = dd[dd[tcol] == t0]
    n_init = int(first[acol].max()) if len(first) else int(dd[acol].max())
    n_init = st.number_input("Animals per replicate at the start", 1, 100000, n_init, key="sv_n0")
    tabs = st.tabs(["Survival curves (Kaplan-Meier)", "LC50 over time", "GUTS-RED model"])
    with tabs[0]:
        ev = V.counts_to_events(dd.assign(_g=dd[ccol].astype(str)), tcol, acol, "_g")
        fig = go.Figure()
        rows = []
        for i, (g, e) in enumerate(ev.groupby("Group", sort=False)):
            km = V.kaplan_meier(e["Time"], e["Event"])
            col = COLORS[i % len(COLORS)]
            fig.add_scatter(x=km["Time"], y=km["Survival"], mode="lines", line_shape="hv", name=str(g),
                            line=dict(color=col))
            rows.append({"Group": g, "n": len(e), "Deaths": int(e["Event"].sum()),
                         "Survival at end": km["Survival"].iloc[-1], "LT50": V.median_time(km)})
        fig.update_layout(title="Kaplan-Meier survival", xaxis_title=tcol, yaxis_title="Survival", yaxis_range=[0, 1.05],
                          height=420)
        show_fig(fig, key="sv_km")
        tab = pd.DataFrame(rows)
        st.dataframe(tab.style.format({"Survival at end": "{:.2f}", "LT50": "{:.3g}"}, na_rep="not reached"),
                     hide_index=True)
        download_df(tab, "survival_summary")
        lr = V.logrank(ev)
        st.write(f"Log-rank test across groups: χ² = {lr['chi²']:.2f}, df = {lr['df']}, p = {lr['p-value']:.3g}.")
        st.caption("Deaths are assumed at the observation time where they were first seen (interval-censored "
                   "data treated as exact); survivors are censored at the last observation.")
    with tabs[1]:
        if not pd.api.types.is_numeric_dtype(dd[ccol]):
            st.info("LC50 needs numeric concentrations.")
        else:
            reps = dd.assign(_r=1) if rep == "(none)" else dd
            lc = V.lc_over_time(reps, tcol, ccol, acol, n_init)
            st.dataframe(lc.style.format({"LC50": "{:.3g}", "low": "{:.3g}", "high": "{:.3g}"}, na_rep="—"),
                         hide_index=True)
            download_df(lc, "lc50_over_time")
            ok = lc.dropna(subset=["LC50"])
            if len(ok):
                fig = go.Figure(go.Scatter(x=ok["Time"], y=ok["LC50"], mode="lines+markers",
                                           error_y=dict(type="data", symmetric=False,
                                                        array=ok["high"] - ok["LC50"], arrayminus=ok["LC50"] - ok["low"])))
                fig.update_layout(title="LC50 over time (with 95 % CI)", xaxis_title=tcol, yaxis_title=f"LC50 ({ccol})",
                                  yaxis_type="log", height=380)
                show_fig(fig, key="sv_lct")
            st.caption("A falling LC50 over time means toxicity keeps building up: the standard test duration may "
                       "underestimate long-term effects — the GUTS model extrapolates to longer exposure.")
    with tabs[2]:
        if not pd.api.types.is_numeric_dtype(dd[ccol]):
            st.info("GUTS needs numeric (constant) exposure concentrations.")
            return
        c1, c2 = st.columns(2)
        models = c1.multiselect("Models", ["SD (stochastic death)", "IT (individual tolerance)"],
                                default=["SD (stochastic death)", "IT (individual tolerance)"], key="sv_models")
        horizon = c2.number_input("Predict LC50 up to (time units)", 1.0, 1000.0, float(dd[tcol].max() * 3), key="sv_h")
        if st.button("▶️ Fit GUTS-RED", type="primary", key="sv_fit"):
            fits = {}
            with st.spinner("Fitting…"):
                for m in models:
                    k = m.split(" ")[0]
                    fits[k] = V.fit_guts(dd, tcol, ccol, acol, k)
            S["sv_fits"] = (len(dd), tcol, ccol, acol, fits)
        res = S.get("sv_fits")
        if not res or res[0] != len(dd):
            return
        _, tc, cc, ac, fits = res
        comp = pd.DataFrame([{"Model": f"GUTS-RED-{k}", "log-likelihood": f["loglik"], "AIC": f["AIC"],
                              "Converged": f["converged"]} for k, f in fits.items()])
        st.dataframe(comp.style.format({"log-likelihood": "{:.2f}", "AIC": "{:.2f}"}), hide_index=True)
        best = min(fits, key=lambda k: fits[k]["AIC"])
        for k, f in fits.items():
            st.markdown(f"**GUTS-RED-{k}**" + (" — lowest AIC" if k == best else ""))
            st.dataframe(f["table"].style.format({"Estimate": "{:.4g}", "95 % low": "{:.4g}", "95 % high": "{:.4g}"},
                                                 na_rep="fixed"), hide_index=True)
        f = fits[best]
        fig = go.Figure()
        agg = dd.groupby([cc, tc])[ac].sum().reset_index()
        tgrid = np.linspace(0, dd[tc].max(), 100)
        for i, (conc, g) in enumerate(agg.groupby(cc)):
            col = COLORS[i % len(COLORS)]
            n0 = g.sort_values(tc)[ac].iloc[0]
            fig.add_scatter(x=g[tc], y=g[ac] / n0, mode="markers", name=f"{conc:g}", marker=dict(color=col, size=8),
                            legendgroup=str(conc))
            fig.add_scatter(x=tgrid, y=f["predict"](tgrid, conc), mode="lines", line=dict(color=col),
                            legendgroup=str(conc), showlegend=False)
        fig.update_layout(title=f"Observed survival and GUTS-RED-{best} fit", xaxis_title=tc, yaxis_title="Survival",
                          yaxis_range=[0, 1.05], height=440, legend_title=cc)
        show_fig(fig, key="sv_guts_fit")
        times = np.linspace(max(dd[tc].max() / 4, 0.25), horizon, 30)
        lcs = V.lc_x_time(f, times, 50, cmax=float(dd[cc].max()) * 1000)
        out = pd.DataFrame({"Exposure duration": times, "Predicted LC50": lcs})
        fig = go.Figure(go.Scatter(x=times, y=lcs, mode="lines"))
        fig.update_layout(title=f"Predicted LC50 against exposure duration (GUTS-RED-{best})",
                          xaxis_title="Exposure duration", yaxis_title="LC50", yaxis_type="log", height=360)
        show_fig(fig, key="sv_lcx")
        download_df(out, "guts_lc50_by_duration")
        st.caption("GUTS-RED (Jager et al. 2011; Jager & Ashauer 2018; EFSA PPR Panel 2018): kd dominant rate "
                   "constant, b killing rate and z threshold (SD) or mw median and β spread of the tolerance "
                   "distribution (IT), hb background hazard. Constant exposure is assumed.")


def _idx(opts, pattern):
    import re
    for i, o in enumerate(opts):
        if re.search(pattern, str(o), re.I):
            return i
    return 0
