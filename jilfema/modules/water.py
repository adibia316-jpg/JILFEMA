"""Water quality: nutrients, organic load and anions in (waste)water — data checks, compliance,
trends over time and treatment performance. One page with a drop-down of functions."""

import numpy as np
import pandas as pd
import plotly.express as px
import plotly.graph_objects as go
import streamlit as st

from jilfema import water as w
from jilfema.common import download_df, function_picker, show_fig

FUNCTIONS = ["🧹 Data & quality checks", "✅ Compliance with discharge limits", "📈 Trends over time",
             "🏭 Treatment performance", "📏 Calibration (instrument signal → concentration)",
             "💊 Wastewater-based epidemiology (loads, consumption, metabolite/parent)"]
GUIDE = {
    FUNCTIONS[0]: ("Summaries, consistency checks (e.g. sub-species above totals), possible outliers and ion balance.",
                   ["Columns & units", "Summary", "Consistency", "Outliers", "Ion balance"]),
    FUNCTIONS[1]: ("Compliance of the effluent with discharge limits, parameter by parameter.",
                   ["Columns & units", "Limits", "Compliance"]),
    FUNCTIONS[2]: ("Mann-Kendall / seasonal Kendall trends and Sen's slope per parameter and site; seasonal pattern.",
                   ["Columns & units", "Trend tests", "Seasonal pattern"]),
    FUNCTIONS[3]: ("Removal between inflow and outflow, loads and process ratios.",
                   ["Columns & units", "Inflow → outflow", "Removal", "Loads & ratios"]),
    FUNCTIONS[4]: ("Instrument signal → concentration with standards, blank subtraction and optional internal "
                   "standard; the result is added to the data.", ["Standards & samples", "Curve & blank",
                                                                  "Add to data"]),
    FUNCTIONS[5]: ("Influent concentrations → daily loads, loads per 1000 inhabitants, consumption back-calculated "
                   "from excretion fractions, and measured vs expected metabolite/parent ratios.",
                   ["Concentrations, flows, excretion", "Loads & consumption", "Metabolite / parent ratios"]),
}
SITE_WORDS = ("site", "location", "point", "station", "stream", "sample", "place", "plant", "stage")


# ---------------------------------------------------------------- setup shared by all functions

def setup(df):
    """Column roles and value handling. Returns a dict with the tidy table and settings, or None."""
    date_guess = w.detect_date_column(df)
    # text columns with few distinct values (pandas 3 stores text as "str", earlier versions as object)
    text_cols = [c for c in df.columns if not pd.api.types.is_numeric_dtype(df[c])
                 and not pd.api.types.is_datetime64_any_dtype(df[c]) and 1 < df[c].nunique() <= 30
                 and c != date_guess and w.detect_parameter(c) is None]
    site_guess = next((c for c in text_cols if any(k in c.lower() for k in SITE_WORDS)), None)
    with st.expander("⚙️ Data setup — columns, units and values below LOQ", expanded=False):
        c1, c2 = st.columns(2)
        cols = list(df.columns)
        date_col = c1.selectbox("Date column", cols, index=cols.index(date_guess) if date_guess in cols else 0,
                                key="wq_date")
        site_col = c2.selectbox("Sampling point column (optional)", ["(none)"] + text_cols,
                                index=1 + text_cols.index(site_guess) if site_guess else 0, key="wq_site")
        dil_guess = w.detect_dilution_column(df)
        other = [c for c in cols if c not in (date_col, site_col)]
        c1, c2 = st.columns(2)
        dil_col = c1.selectbox("Dilution factor column (optional)", ["(none)"] + other,
                               index=1 + other.index(dil_guess) if dil_guess in other else 0, key="wq_dil_col",
                               help="Measured values are multiplied by this factor (e.g. 10 for a 1:10 dilution). "
                                    "Blank cells count as 1.")
        dil_all = c2.number_input("…or one dilution factor for all samples", 1.0, 1e6, 1.0, key="wq_dil_all",
                                  disabled=dil_col != "(none)")
        excluded = [date_col] + ([site_col] if site_col != "(none)" else []) + ([dil_col] if dil_col != "(none)" else [])
        detected = w.detect_columns(df.drop(columns=excluded))
        keys = list(w.PARAMETERS)
        table = pd.DataFrame([{"Column": c, "Parameter": detected.get(c, ("", ""))[0],
                               "Reported as": {"N": "N", "P": "P"}.get(detected.get(c, ("", ""))[1], "ion / as is")}
                              for c in df.columns if c not in excluded])
        table = st.data_editor(table, hide_index=True, disabled=["Column"], key="wq_map",
                               column_config={
                                   "Parameter": st.column_config.SelectboxColumn(options=[""] + keys),
                                   "Reported as": st.column_config.SelectboxColumn(
                                       options=["ion / as is", "N", "P"],
                                       help="For NH4, NO3, NO2 and PO4: is the value given as the ion (mg NH4+/L) or "
                                            "as nitrogen / phosphorus (mg NH4-N/L)?")})
        dil_params = []
        if dil_col != "(none)" or dil_all != 1:
            found = {c: k for c, (k, _) in ((r["Column"], (r["Parameter"], "")) for _, r in table.iterrows()) if k}
            anions = [c for c, k in found.items() if k in w.ANION_KEYS]
            dil_params = st.multiselect("Apply the dilution factor to", list(found), default=anions or list(found),
                                        key="wq_dil_params",
                                        help="Usually only the analyses run on the diluted sample, e.g. the anions "
                                             "by ion chromatography.")
        c1, c2, c3 = st.columns(3)
        basis = c1.radio("Show N and P species", ["as N / as P", "as the ion"], key="wq_basis",
                         help="e.g. ammonium as mg NH4-N/L (usual in wastewater) or mg NH4+/L.")
        method = c2.selectbox("Values below LOQ (e.g. '<0.5')", w.SUBSTITUTIONS, key="wq_loq",
                              help="Substitution used in calculations. LOQ/2 is common practice; 'Exclude' drops them. "
                                   "Trend tests treat them as tied low values either way.")
        drop_out = c3.checkbox("Exclude flagged outliers from analyses", False, key="wq_drop_out",
                               help="Outliers are flagged under Data & quality checks.")
    mapping = {r["Column"]: (r["Parameter"], {"N": "N", "P": "P"}.get(r["Reported as"], ""))
               for _, r in table.iterrows() if r["Parameter"]}
    if not mapping:
        st.warning("No parameter columns recognised. Assign parameters in *Data setup* above.")
        return None
    dates, date_fmt = w.parse_dates(df[date_col], return_format=True)
    if dates.notna().mean() < 0.5:
        st.error(f"Column '{date_col}' does not look like dates. Choose the date column in *Data setup*.")
        return None
    site = df[site_col].astype(str) if site_col != "(none)" else pd.Series("All samples", index=df.index)
    factor = df[dil_col] if dil_col != "(none)" else dil_all
    rows = []
    for col, (key, rep) in mapping.items():
        val, cens, right = w.parse_censored(df[col])
        v = val.to_numpy()
        if col in dil_params:
            v = w.apply_dilution(v, factor)
        if key in w.AS_ELEMENT:
            v = w.to_element(v, key, rep) if basis.startswith("as N") else w.to_ion(v, key, rep)
        unit = unit_label(key, basis)
        rows.append(pd.DataFrame({"Date": dates, "Site": site, "Parameter": key, "Value": v, "Raw": df[col].astype(str),
                                  "Censored": cens, "Above range": right, "Unit": unit, "Row": df.index}))
    tidy = pd.concat(rows, ignore_index=True).dropna(subset=["Date"])
    tidy = tidy[tidy["Value"].notna() | tidy["Censored"]]
    tidy["Used"] = w.substitute(tidy["Value"], tidy["Censored"], method)
    tidy = tidy.sort_values(["Parameter", "Site", "Date"]).reset_index(drop=True)
    tidy["Outlier"] = False
    for _, idx in tidy.groupby(["Parameter", "Site"]).groups.items():
        sub = tidy.loc[idx]
        positive = sub["Parameter"].iloc[0] not in ("pH", "Temp")
        tidy.loc[idx, "Outlier"] = w.flag_outliers(sub["Used"].to_numpy(), sub["Censored"].to_numpy(), log=positive)
    if drop_out:
        tidy.loc[tidy["Outlier"], "Used"] = np.nan
    notes = [f"Dates read as {date_fmt}."]
    if dil_params:
        source = f"from column '{dil_col}'" if dil_col != "(none)" else f"of {dil_all:g}"
        notes.append(f"Dilution factor {source} applied to {', '.join(dil_params)}.")
    st.caption(" ".join(notes))
    return {"tidy": tidy, "basis": basis, "method": method, "sites": sorted(tidy["Site"].unique()),
            "params": [k for k in w.PARAMETERS if k in set(tidy["Parameter"])], "df": df, "date_col": date_col,
            "site_col": None if site_col == "(none)" else site_col}


def unit_label(key, basis):
    if key in w.AS_ELEMENT:
        return f"mg {w.ELEMENT_OF[key]}/L" if basis.startswith("as N") else f"mg {key}/L"
    return w.PARAMETERS[key][2]


def label(key, ctx):
    name = w.PARAMETERS[key][0]
    if key in w.AS_ELEMENT and ctx["basis"].startswith("as N"):
        name = f"{key}-{w.ELEMENT_OF[key]}"
    unit = unit_label(key, ctx["basis"])
    return f"{name} ({unit})" if unit else name


def wide(ctx, site=None):
    t = ctx["tidy"] if site is None else ctx["tidy"][ctx["tidy"]["Site"] == site]
    return t.pivot_table(index=["Date", "Site"], columns="Parameter", values="Used", aggfunc="mean").reset_index()


# ---------------------------------------------------------------- 1. data & checks

def checks_page(ctx):
    t = ctx["tidy"]
    st.subheader("Summary per parameter and sampling point")
    rows = []
    for (p, s), g in t.groupby(["Parameter", "Site"]):
        v = g["Used"].dropna()
        rows.append({"Parameter": label(p, ctx), "Site": s, "n": len(g), "Below LOQ (%)": 100 * g["Censored"].mean(),
                     "Median": v.median(), "P10": v.quantile(0.1), "P90": v.quantile(0.9), "Min": v.min(),
                     "Max": v.max(), "First": g["Date"].min().date(), "Last": g["Date"].max().date()})
    summ = pd.DataFrame(rows)
    order = {label(k, ctx): i for i, k in enumerate(w.PARAMETERS)}
    summ = summ.sort_values(["Parameter"], key=lambda s: s.map(order)).reset_index(drop=True)
    st.dataframe(summ.style.format(precision=3), hide_index=True)
    download_df(summ, "water_quality_summary")
    st.caption(f"Values below LOQ are used as **{ctx['method']}**; N and P species shown **{ctx['basis']}**.")

    st.subheader("Consistency checks")
    st.caption("Relations that must hold within analytical error (10 %): BOD₅ ≤ COD, inorganic N ≤ TN, NH₄-N ≤ TKN ≤ TN, "
               "PO₄-P ≤ TP, COD/TOC between 1 and 4.5, pH 0–14, no negative values. Checked on the element basis.")
    viol = []
    for site in ctx["sites"]:
        wd = wide(ctx, site)
        d = {}
        for k in wd.columns:
            if k in w.PARAMETERS:
                v = wd[k].to_numpy(float)
                if k in w.AS_ELEMENT and not ctx["basis"].startswith("as N"):
                    v = w.to_element(v, k, "")
                d[k] = v
        for rule, bad in w.consistency_checks(d).items():
            for i in np.nonzero(bad)[0]:
                viol.append({"Date": wd["Date"].iloc[i].date(), "Site": site, "Check failed": rule})
    if viol:
        vt = pd.DataFrame(viol)
        st.warning(f"{len(vt)} sample(s) fail a consistency check — possible lab, transcription or unit errors.")
        st.dataframe(vt, hide_index=True)
        download_df(vt, "consistency_check_failures")
    else:
        st.success("All samples pass the consistency checks.")

    st.subheader("Possible outliers")
    out = t[t["Outlier"]][["Date", "Site", "Parameter", "Raw", "Unit"]].copy()
    if len(out):
        out["Parameter"] = out["Parameter"].map(lambda k: label(k, ctx))
        out["Date"] = out["Date"].dt.date
        st.caption("Flagged when more than 5 robust standard deviations from the running median of 11 neighbouring "
                   "samples (log scale for concentrations). Check these against lab records before excluding them "
                   "(option in *Data setup*).")
        st.dataframe(out.rename(columns={"Raw": "Reported value"}), hide_index=True)
        download_df(out, "possible_outliers")
    else:
        st.success("No outliers flagged.")

    ions = [k for k in w.IONS if k in ctx["params"]]
    has_cat = any(k in ions for k in ("Na", "Ca", "Mg", "K"))
    has_an = any(k in ions for k in ("Cl", "SO4", "HCO3"))
    st.subheader("Ion balance")
    if not (has_cat and has_an):
        st.caption("Needs major cations (Na, K, Ca, Mg) and anions (Cl, SO₄, HCO₃/alkalinity, NO₃…) in the same samples. "
                   f"Present: {', '.join(ions) or 'none'}.")
        return
    wd = wide(ctx)
    d = {}
    for k in ions:
        v = wd[k].to_numpy(float)
        if k in w.AS_ELEMENT and ctx["basis"].startswith("as N"):
            v = w.to_ion(v, k, "N")
        d[k] = v
    ib = w.ion_balance(d)
    ib.insert(0, "Site", wd["Site"])
    ib.insert(0, "Date", wd["Date"].dt.date)
    st.dataframe(ib.style.format(precision=2), hide_index=True)
    download_df(ib, "ion_balance")
    st.caption(f"{ib['Acceptable (APHA 1030 E)'].mean() * 100:.0f} % of samples within the APHA 1030 E criteria. "
               f"Ions included: {', '.join(ions)}.")


# ---------------------------------------------------------------- 2. compliance

def compliance_page(ctx):
    sites = ctx["sites"]
    c1, c2, c3 = st.columns(3)
    eff = c1.selectbox("Effluent / discharge point", sites,
                       index=next((i for i, s in enumerate(sites) if "eff" in s.lower() or "out" in s.lower()), 0),
                       key="wq_eff")
    inf_opts = ["(none)"] + [s for s in sites if s != eff]
    inf = c2.selectbox("Influent (for % reduction)", inf_opts,
                       index=next((i for i, s in enumerate(inf_opts) if "inf" in s.lower() or "in" == s.lower()[:2]), 0),
                       key="wq_inf")
    preset = c3.selectbox("Limits", list(w.LIMIT_SETS), key="wq_limits")
    base = w.LIMIT_SETS[preset]
    lim = pd.DataFrame([{"Parameter": k, "Max concentration": base.get(k, (np.nan, np.nan))[0],
                         "Min reduction (%)": base.get(k, (np.nan, np.nan))[1]}
                        for k in ctx["params"] if k in base or preset.startswith("Custom")])
    st.caption("Edit the table for your permit. Under 91/271/EEC a sample complies if it meets the concentration "
               "**or** the minimum % reduction; for TN and TP the directive applies the limits to the **annual mean**. "
               "The recast directive (EU) 2024/3019 sets stricter N and P requirements — enter them here when they apply.")
    lim = st.data_editor(lim, hide_index=True, num_rows="dynamic", key=f"wq_lim_{preset}",
                         column_config={"Parameter": st.column_config.SelectboxColumn(options=ctx["params"])})
    lim = lim.dropna(subset=["Parameter"])
    if lim.empty or lim["Max concentration"].isna().all():
        st.info("Enter at least one limit.")
        return
    t = ctx["tidy"]
    paired = None
    if inf != "(none)":
        wi, we = wide(ctx, inf), wide(ctx, eff)
        paired = pd.merge_asof(we.sort_values("Date"), wi.sort_values("Date"), on="Date", suffixes=("", " in"),
                               direction="nearest", tolerance=pd.Timedelta(days=1))
        paired = paired.groupby("Date").mean(numeric_only=True)
    rows, annual = [], []
    for _, r in lim.iterrows():
        k, cmax, red = r["Parameter"], float(r["Max concentration"]), float(r["Min reduction (%)"])
        g = t[(t["Site"] == eff) & (t["Parameter"] == k)].dropna(subset=["Used"])
        if g.empty:
            continue
        conc_ok = g["Used"] <= cmax if not np.isnan(cmax) else pd.Series(False, index=g.index)
        red_ok = pd.Series(False, index=g.index)
        if paired is not None and not np.isnan(red) and f"{k} in" in paired.columns:
            rem = w.removal(paired[f"{k} in"].reindex(g["Date"]).to_numpy(), g["Used"].to_numpy())
            red_ok = pd.Series(rem >= red, index=g.index)
        ok = conc_ok | red_ok
        rows.append({"Parameter": label(k, ctx), "Limit": cmax, "Min reduction (%)": red, "Samples": len(g),
                     "Above concentration limit": int((~conc_ok).sum()), "Non-compliant samples": int((~ok).sum()),
                     "Compliance (%)": 100 * ok.mean(), "Median": g["Used"].median(), "P95": g["Used"].quantile(0.95)})
        for yr, gy in g.groupby(g["Date"].dt.year):
            annual.append({"Parameter": label(k, ctx), "Year": yr, "Annual mean": gy["Used"].mean(), "Limit": cmax,
                           "Meets limit as annual mean": bool(gy["Used"].mean() <= cmax) if not np.isnan(cmax) else None})
    res = pd.DataFrame(rows)
    st.subheader(f"Compliance at {eff}")
    st.dataframe(res.style.format(precision=2).map(
        lambda v: "background-color: #fde2e1" if isinstance(v, (int, float)) and v < 100 else "",
        subset=["Compliance (%)"]), hide_index=True)
    download_df(res, "compliance_summary")
    if annual:
        an = pd.DataFrame(annual)
        with st.expander("Annual means (used for TN and TP under 91/271/EEC)", expanded=True):
            st.dataframe(an.style.format(precision=2), hide_index=True)
            download_df(an, "annual_means")
    pick = st.selectbox("Plot", [p for p in lim["Parameter"] if p in ctx["params"]],
                        format_func=lambda k: label(k, ctx), key="wq_comp_plot")
    g = t[(t["Site"] == eff) & (t["Parameter"] == pick)]
    cmax = float(lim.set_index("Parameter").loc[pick, "Max concentration"])
    fig = go.Figure()
    fig.add_scatter(x=g["Date"], y=g["Used"], mode="lines+markers", name=label(pick, ctx),
                    marker=dict(color=np.where(g["Used"] > cmax, "#d1495b", "#1f6f8b"), size=7,
                                symbol=np.where(g["Censored"], "circle-open", "circle")))
    fig.add_hline(y=cmax, line_dash="dash", line_color="#d1495b", annotation_text=f"limit {cmax:g}")
    fig.update_layout(title=f"{label(pick, ctx)} at {eff}", xaxis_title="Date", yaxis_title=label(pick, ctx), height=420)
    show_fig(fig)
    st.caption("Red points exceed the concentration limit; open circles were below the LOQ.")


# ---------------------------------------------------------------- 3. trends

def trends_page(ctx):
    t = ctx["tidy"]
    c1, c2, c3 = st.columns([2, 1, 1])
    params = c1.multiselect("Parameters", ctx["params"], default=ctx["params"][:3], format_func=lambda k: label(k, ctx),
                            key="wq_tr_params")
    site = c2.selectbox("Sampling point", ctx["sites"], index=len(ctx["sites"]) - 1, key="wq_tr_site")
    agg = c3.selectbox("Time step", ["As sampled", "Monthly mean", "Monthly median"], key="wq_tr_agg")
    c1, c2, c3 = st.columns(3)
    roll = c1.number_input("Rolling median window (samples, 0 = off)", 0, 52, 5, key="wq_tr_roll")
    seasonal = c2.checkbox("Seasonal Kendall test (by month)", True, key="wq_tr_seas",
                           help="Removes the effect of seasonal cycles (e.g. temperature-driven nitrification) "
                                "before testing for a trend. Needs data spread over several years.")
    alpha = c3.select_slider("Significance level", [0.01, 0.05, 0.10], value=0.05, key="wq_tr_alpha")
    if not params:
        return
    correction = st.selectbox("Trend inference", ["Hamed–Rao", "Original"], key="wq_tr_correction")
    st.caption("Trend functions sort dates internally. Hamed–Rao adjusts Kendall variance for significant "
               "rank autocorrelation after Sen detrending; lags are observation lags, so regular sampling matters. "
               "Reported lag-1 correlation uses raw ordered values; correction uses detrended ranks. Sen slope intervals and Pettitt remain uncorrected for dependence. "
               "Seasonal Kendall here assumes independent seasonal scores; it has no Hirsch–Slack cross-season correction.")
    rows = []
    for k in params:
        g = t[(t["Site"] == site) & (t["Parameter"] == k)].dropna(subset=["Used"]).sort_values("Date")
        if g.empty:
            continue
        x, d, cens = g["Used"], g["Date"], g["Censored"]
        if agg != "As sampled":
            m = g.set_index("Date")["Used"].resample("MS")
            x = (m.mean() if agg == "Monthly mean" else m.median()).dropna()
            d, cens = x.index.to_series(), pd.Series(False, index=x.index)
        try:
            mk = w.mann_kendall(d, x.to_numpy(), alpha, correction=correction)
        except ValueError as exc:
            st.warning(f"{label(k, ctx)}: {exc}")
            continue
        sk = w.seasonal_kendall(d, x.to_numpy(), alpha=alpha) if seasonal else {}
        cp, _, cp_p = w.pettitt(x.to_numpy())
        rows.append({"Parameter": label(k, ctx), "n": mk.get("n"), "Median": mk.get("median"),
                     "Mann-Kendall trend": mk.get("trend"), "p": mk.get("p"),
                     "Method": mk.get("Method"), "Lag-1 correlation": mk.get("Lag-1 correlation"),
                     "Variance factor": mk.get("Variance factor"),
                     "Sen slope (per year)": mk.get("slope_per_year"),
                     "Slope (% of median per year)": 100 * mk["slope_per_year"] / mk["median"]
                     if mk.get("median") else np.nan,
                     "95 % CI of slope (uncorrected)": "–".join(f"{v:.3g}" for v in mk.get("slope_ci", (np.nan, np.nan))),
                     **({"Seasonal Kendall trend": sk.get("trend"), "Seasonal p": sk.get("p"),
                         "Seasonal slope (per year)": sk.get("slope_per_year")} if seasonal else {}),
                     "Change point (Pettitt)": d.iloc[cp].date() if cp is not None and cp_p < alpha else "none"})
        fig = go.Figure()
        fig.add_scatter(x=d, y=x, mode="markers", name="Samples", marker=dict(
            color="#1f6f8b", size=6, symbol=np.where(np.asarray(cens), "circle-open", "circle")))
        if roll and len(x) > roll:
            fig.add_scatter(x=d, y=pd.Series(x.to_numpy()).rolling(roll, center=True, min_periods=1).median(),
                            mode="lines", name=f"Rolling median ({roll})", line=dict(color="#2a9d8f"))
        if mk.get("trend") not in (None, "too few data"):
            yrs = w._decimal_years(d)
            fig.add_scatter(x=d, y=mk["intercept"] + mk["slope_per_year"] * yrs, mode="lines",
                            name=f"Sen slope {mk['slope_per_year']:+.3g}/yr ({mk['trend']}, p = {mk['p']:.3f})",
                            line=dict(color="#d1495b" if mk["trend"] != "no trend" else "gray", dash="dash"))
        if cp is not None and cp_p < alpha:
            fig.add_vline(x=d.iloc[cp], line_dash="dot", annotation_text="change point")
        fig.update_layout(title=f"{label(k, ctx)} — {site}", xaxis_title="Date", yaxis_title=label(k, ctx), height=380,
                          legend=dict(orientation="h", y=-0.25))
        show_fig(fig)
    if rows:
        st.subheader("Trend tests")
        res = pd.DataFrame(rows)
        st.dataframe(res.style.format(precision=3, na_rep=""), hide_index=True)
        download_df(res, "trend_tests")
        st.caption("Mann-Kendall: monotonic trend without assuming normality; Sen slope: robust rate of change. Seasonal "
                   "Kendall compares like months across years. Pettitt: most likely date of a step change. Values below "
                   "LOQ enter as tied low values.")

    st.subheader("Seasonal pattern")
    k = st.selectbox("Parameter", params, format_func=lambda k: label(k, ctx), key="wq_seas_p")
    g = t[(t["Parameter"] == k)].dropna(subset=["Used"]).copy()
    g["Month"] = g["Date"].dt.month
    g["Year"] = g["Date"].dt.year.astype(str)
    c1, c2 = st.columns(2)
    with c1:
        fig = px.box(g, x="Month", y="Used", color="Site", points="all", labels={"Used": label(k, ctx)},
                     title=f"{label(k, ctx)} by month")
        fig.update_xaxes(tickmode="array", tickvals=list(range(1, 13)),
                         ticktext=["J", "F", "M", "A", "M", "J", "J", "A", "S", "O", "N", "D"])
        show_fig(fig)
    with c2:
        gy = g[g["Site"] == site].groupby(["Year", "Month"])["Used"].median().reset_index()
        fig = px.line(gy, x="Month", y="Used", color="Year", markers=True, labels={"Used": label(k, ctx)},
                      title=f"Year-on-year — {site} (monthly median)")
        show_fig(fig)


# ---------------------------------------------------------------- 4. performance

def performance_page(ctx):
    sites = ctx["sites"]
    if len(sites) < 2:
        st.info("Needs at least two sampling points (e.g. influent and effluent) in the sampling point column.")
        return
    c1, c2 = st.columns(2)
    inf = c1.selectbox("Influent / upstream", sites,
                       index=next((i for i, s in enumerate(sites) if "inf" in s.lower()), 0), key="wq_pf_in")
    eff = c2.selectbox("Effluent / downstream", [s for s in sites if s != inf], key="wq_pf_out")
    wi, we = wide(ctx, inf).sort_values("Date"), wide(ctx, eff).sort_values("Date")
    pr = pd.merge_asof(wi, we, on="Date", suffixes=(" in", " out"), direction="nearest", tolerance=pd.Timedelta(days=1))
    common = [k for k in ctx["params"] if f"{k} in" in pr and f"{k} out" in pr and k not in ("pH", "Temp", "Flow", "EC")]
    st.subheader(f"Removal {inf} → {eff}")
    rows = []
    long = []
    for k in common:
        r = w.removal(pr[f"{k} in"], pr[f"{k} out"])
        if np.all(np.isnan(r)):
            continue
        rows.append({"Parameter": label(k, ctx), "Pairs": int(np.sum(~np.isnan(r))), "Median removal (%)": np.nanmedian(r),
                     "P10 (%)": np.nanpercentile(r, 10), "P90 (%)": np.nanpercentile(r, 90),
                     "Median in": np.nanmedian(pr[f"{k} in"]), "Median out": np.nanmedian(pr[f"{k} out"])})
        long.append(pd.DataFrame({"Date": pr["Date"], "Parameter": label(k, ctx), "Removal (%)": r}))
    if rows:
        rt = pd.DataFrame(rows)
        st.dataframe(rt.style.format(precision=1), hide_index=True)
        download_df(rt, "removal_efficiency")
        if (rt["Median removal (%)"] < 0).any():
            st.caption("Negative removal means the substance is **formed** in the treatment — e.g. nitrate and nitrite "
                       "produced by nitrification from ammonium. Judge nitrogen removal on Total N.")
        lg = pd.concat(long)
        fig = px.line(lg, x="Date", y="Removal (%)", color="Parameter", markers=True, title="Removal efficiency over time")
        fig.update_yaxes(range=[min(0, lg["Removal (%)"].min() - 5), 101])
        show_fig(fig)
    flow_key = "Flow"
    has_flow = f"{flow_key} in" in pr or f"{flow_key} out" in pr
    st.subheader("Loads")
    if not has_flow:
        st.caption("Add a flow column (m³/d) to calculate loads in kg/day.")
    else:
        q = pr.get(f"{flow_key} in", pr.get(f"{flow_key} out"))
        lrows = []
        for k in common:
            for side in ("in", "out"):
                lrows.append(pd.DataFrame({"Date": pr["Date"], "Parameter": label(k, ctx),
                                           "Stream": inf if side == "in" else eff,
                                           "Load (kg/d)": w.load_kg_per_day(pr[f"{k} {side}"], q)}))
        ld = pd.concat(lrows)
        pick = st.multiselect("Parameters", sorted(ld["Parameter"].unique()),
                              default=sorted(ld["Parameter"].unique())[:3], key="wq_pf_loads")
        sel = ld[ld["Parameter"].isin(pick)]
        if len(sel):
            fig = px.line(sel, x="Date", y="Load (kg/d)", color="Parameter", line_dash="Stream", title="Loads")
            show_fig(fig)
            tot = sel.groupby(["Parameter", "Stream"])["Load (kg/d)"].agg(["median", "mean"]).reset_index()
            st.dataframe(tot.style.format(precision=1), hide_index=True)
            download_df(tot, "loads_summary")

    st.subheader(f"Process ratios ({inf})")
    ratios = {"COD/TN": ("COD", "TN"), "COD/TP": ("COD", "TP"), "BOD₅/COD": ("BOD5", "COD"),
              "BOD₅/TN": ("BOD5", "TN"), "NH₄-N/TN": ("NH4", "TN"), "PO₄-P/TP": ("PO4", "TP")}
    guide = {"COD/TN": "> 8–10: enough carbon for denitrification", "BOD₅/COD": "> 0.4–0.5: readily biodegradable",
             "BOD₅/TN": "≥ 4–5: enough carbon for denitrification", "COD/TP": "> 40: favourable for biological P removal"}
    rr = []
    wd = wi.copy()
    if not ctx["basis"].startswith("as N"):
        for k in ("NH4", "PO4"):
            if k in wd:
                wd[k] = w.to_element(wd[k], k, "")
    for name, (a, b) in ratios.items():
        if a in wd and b in wd:
            v = wd[a] / wd[b]
            rr.append({"Ratio": name, "Median": v.median(), "P10": v.quantile(0.1), "P90": v.quantile(0.9),
                       "Rule of thumb": guide.get(name, "")})
    if rr:
        st.dataframe(pd.DataFrame(rr).style.format(precision=2), hide_index=True)
    if "Temp" in ctx["params"] and "NH4" in ctx["params"]:
        st.subheader("Nitrification vs temperature")
        tw = wide(ctx, eff)
        if "Temp" not in tw:
            tw = tw.merge(wide(ctx, inf)[["Date", "Temp"]], on="Date", how="left")
        fig = px.scatter(tw, x="Temp", y="NH4", trendline="lowess", labels={"Temp": "Temperature (°C)",
                                                                              "NH4": label("NH4", ctx)},
                         title=f"Effluent {label('NH4', ctx)} vs temperature — {eff}")
        show_fig(fig)
        st.caption("Rising effluent ammonium at low temperature points to temperature-limited nitrification.")


def wbe_page(df):
    """Wastewater-based epidemiology and metabolite / parent ratios (Meyer, Stravs & Hollender 2024)."""
    import plotly.graph_objects as go
    from jilfema import wbe
    st.caption("One row per measured compound and site: concentration (ng/L), daily flow (m³/day), population (or "
               "population equivalents), the fraction of the dose excreted as this compound, and for metabolites "
               "their parent. Loads, consumption and metabolite/parent ratios follow (Meyer, Stravs & Hollender 2024, "
               "ES&T 58, 9828). The example uses synthetic values.")
    src = st.radio("Data", ["Example (synthetic)", "From the data table", "Type in"], horizontal=True, key="wbe_src")
    if src.startswith("From"):
        if df is None or df.empty:
            st.info("Load a table with the columns " + ", ".join(wbe.COLUMNS) + ".")
            return
        d = df.copy()
        missing = [c for c in wbe.COLUMNS if c not in d]
        if missing:
            st.warning("Missing columns: " + ", ".join(missing) + ". Use the example layout (download it below).")
            return
    else:
        start = wbe.example() if src.startswith("Example") else pd.DataFrame(columns=wbe.COLUMNS)
        d = st.data_editor(start, num_rows="dynamic", hide_index=True, key=f"wbe_ed_{src}",
                           column_config={"Excretion fraction": st.column_config.NumberColumn(
                               min_value=0.0, max_value=1.0, help="Fraction of the dose excreted as this compound "
                                                                  "(urine + faeces), 0–1")})
    if d.empty:
        return
    res = wbe.loads(d)
    st.subheader("Loads and back-calculated consumption")
    show = ["Site", "Compound", "Parent", "Load (g/day)", "Normalised load (mg/day/1000 inh)", "Consumption (kg/yr)",
            "Consumption (mg/day/1000 inh)"]
    st.dataframe(res[show].style.format(precision=3, na_rep=""), hide_index=True)
    download_df(res, "wbe_loads")
    st.caption("Consumption is back-calculated from each measured compound separately: parent and metabolite "
               "estimates of the same drug should agree (the paper's torasemide example: 1215 and 1135 kg/yr).")
    molar = st.toggle("Molar ratios", False, key="wbe_molar", help="Off: mass-concentration ratios (ng/L)")
    rt = wbe.ratios(d, molar)
    if rt.empty:
        st.info("For metabolite / parent ratios, give the metabolites with their parent's name in *Parent*.")
        return
    st.subheader("Metabolite / parent ratios: measured vs expected from excretion")
    st.dataframe(rt.style.format(precision=3, na_rep=""), hide_index=True)
    download_df(rt, "wbe_metabolite_parent_ratios")
    fig = go.Figure()
    for k, (site, g) in enumerate(rt.groupby("Site", sort=False)):
        fig.add_scatter(x=g["log10 measured"], y=g["Parent"], mode="markers", name=site,
                        marker=dict(size=10, color=["#1f6f8b", "#edae49", "#2a9d8f", "#d1495b"][k % 4]))
    exp = rt.drop_duplicates("Parent")
    fig.add_scatter(x=exp["log10 expected"], y=exp["Parent"], mode="markers", name="Expected (excretion)",
                    marker=dict(size=10, color="black", symbol="circle"))
    fig.add_vline(x=0, line_dash="dash", annotation_text="metabolites = parent")
    fig.update_layout(title="log10 (Σ metabolites / parent) in influent", xaxis_title="log10 ratio",
                      height=max(320, 60 + 40 * rt["Parent"].nunique()))
    show_fig(fig, key="wbe_ratio_fig")
    st.caption("Right of 0: more as metabolites. Measured below expected: metabolites lost (sewer transformation, "
               "detection limits, phase II conjugates cleaved back to the parent) or parent from other sources.")


def render(df):
    st.header("Water quality — nutrients, organic load and anions")
    fn = function_picker("Function", FUNCTIONS, "wq_function", GUIDE)
    if fn == FUNCTIONS[5]:
        wbe_page(df)
        return
    if fn == FUNCTIONS[4]:
        from jilfema.modules import calib_panel
        calib_panel.panel("wqcal", df, amount="Concentration", signal="Signal",
                          intro="Photometric nutrients (NH₄, NO₃, PO₄ …), IC, ICP or TOC readings against standards. "
                                "The calculated concentrations are added to the data for the checks, compliance and "
                                "trend functions.")
        return
    if df is None or df.empty:
        st.info("Load your monitoring data (CSV/Excel: one row per sample with a date, optionally a sampling point, and "
                "one column per parameter) in the sidebar, or choose the example *Wastewater treatment plant (2 years)*.")
        return
    ctx = setup(df)
    if ctx is None:
        return
    st.divider()
    {FUNCTIONS[0]: checks_page, FUNCTIONS[1]: compliance_page, FUNCTIONS[2]: trends_page,
     FUNCTIONS[3]: performance_page}[fn](ctx)
