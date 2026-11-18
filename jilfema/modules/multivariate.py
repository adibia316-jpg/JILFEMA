import numpy as np
import pandas as pd
import plotly.express as px
import plotly.figure_factory as ff
import plotly.graph_objects as go
import streamlit as st
from scipy.cluster.hierarchy import fcluster, leaves_list, linkage
from sklearn.decomposition import PCA
from jilfema.chemometrics import fit_pls, validation_splits

from jilfema.common import download_df, need, numeric_cols, show_fig


def scale(X, how):
    X = X - X.mean() if how != "None" else X
    if how == "Autoscale (unit variance)":
        X = X / X.std(ddof=1)
    elif how == "Pareto":
        X = X / np.sqrt(X.std(ddof=1))
    return X


def render(df):
    st.header("Multivariate analysis (chemometrics)")
    if not need(df, 2):
        return
    raw_df = df.copy()  # PLS must never use globally imputed values or imputed responses.
    num = numeric_cols(df)
    other = [c for c in df.columns if c not in num]
    cols = st.multiselect("Variables", num, default=num)
    c1, c2, c3 = st.columns(3)
    label = c1.selectbox("Sample labels", ["(row number)"] + other + num, index=1 if other else 0)
    few = [c for c in other if df[c].nunique() < len(df)]
    color = c2.selectbox("Colour by group", ["(none)"] + other, index=1 + other.index(few[0]) if few else 0)
    how = c3.selectbox("Pre-processing", ["Autoscale (unit variance)", "Mean-centre only", "Pareto", "None"])
    log = st.checkbox("log10-transform first (for skewed concentration data)")
    if len(cols) < 2:
        return
    filled = None
    n_gap = int(df[cols].isna().any(axis=1).sum())
    if n_gap:  # only when the chosen variables have empty cells; leaving them out stays the default
        from jilfema import missing

        c1, c2 = st.columns([2, 1])
        how_missing = c1.radio(
            f"{n_gap} sample(s) have empty cells in these variables",
            ["Leave these samples out"] + [f"Fill in: {m}" for m in missing.IMPUTE_METHODS],
            key="mv_missing",
            horizontal=True,
            help="Iterative PCA uses the relations between the variables (usually the most "
            "accurate). Filled values are estimates; say so when you report the results.",
        )
        if how_missing.startswith("Fill"):
            ncp = c2.number_input("Components for iterative PCA", 1, 10, 2, key="mv_missing_ncp")
            try:
                fx, mask = missing.impute(df[cols], how_missing.replace("Fill in: ", ""), int(ncp))
            except ValueError as ex:
                st.error(str(ex))
                return
            df = df.copy()
            df[cols] = fx
            filled = pd.Series(mask.any(axis=1), index=df.index)
            st.caption(
                f"ℹ️ {int(mask.sum())} empty cell(s) in {int(filled.sum())} sample(s) filled with "
                f"{how_missing.replace('Fill in: ', '')}; these samples are marked ◇ in the scores plot."
            )
        else:
            st.caption(
                f"ℹ️ {len(df) - n_gap} of {len(df)} samples used; {n_gap} left out because of empty cells."
            )
    d = df.dropna(subset=cols)
    const = [c for c in cols if d[c].nunique() <= 1]
    if const:  # a column with one value has no variance: autoscaling would divide by zero
        st.info("Left out (same value in every row): " + ", ".join(const))
        cols = [c for c in cols if c not in const]
        if len(cols) < 2:
            return
    if len(d) < 3:
        st.info("Choose variables with at least three complete samples for multivariate analysis.")
        return
    X = d[cols].astype(float)
    if not np.isfinite(X.to_numpy()).all():
        st.error("Selected variables contain infinite values. Correct them on the Data page.")
        return
    if log:
        if (X <= 0).any().any():
            st.error(
                "Log10 requires strictly positive values. Resolve zeros, negative and below-limit values explicitly on the Data page."
            )
            return
        X = np.log10(X)
    Xs = scale(X, how)
    labels = d.index.astype(str) if label == "(row number)" else d[label].astype(str)
    grp = None if color == "(none)" else d[color].astype(str).to_numpy()

    st.caption(
        "Explore patterns with PCA, clustering and the heatmap; use PLS to predict a measured response."
    )
    analysis = st.segmented_control(
        "Analysis view", ["PCA", "Clustering & heatmap", "PLS regression"], default="PCA", key="mv_view"
    )

    if analysis == "PCA":
        from jilfema.modules.validation_tools import pca_panel
        pca_panel(raw_df, cols, how, log)
        k = min(len(cols), len(d), 10)
        pca = PCA(n_components=k).fit(Xs)
        scores = pca.transform(Xs)
        ev = pca.explained_variance_ratio_ * 100
        scree = pd.DataFrame(
            {"PC": [f"PC{i + 1}" for i in range(k)], "Explained %": ev, "Cumulative %": ev.cumsum()}
        )
        c1, c2 = st.columns([1, 2])
        with c1:
            st.dataframe(scree.style.format(precision=2), hide_index=True)
            download_df(scree, "pca_explained_variance")
        with c2:
            fig = px.bar(scree, x="PC", y="Explained %", title="Scree plot")
            fig.add_scatter(x=scree.PC, y=scree["Cumulative %"], mode="lines+markers", name="Cumulative")
            show_fig(fig)
        c1, c2 = st.columns(2)
        pa = c1.selectbox("X component", range(k), format_func=lambda i: f"PC{i + 1}")
        pb = c2.selectbox("Y component", range(k), index=1, format_func=lambda i: f"PC{i + 1}")
        sc = pd.DataFrame({"x": scores[:, pa], "y": scores[:, pb], "label": labels.to_numpy()})
        if grp is not None:
            sc["group"] = grp
        fig = px.scatter(
            sc,
            x="x",
            y="y",
            color="group" if grp is not None else None,
            text="label",
            labels={"x": f"PC{pa + 1} ({ev[pa]:.1f} %)", "y": f"PC{pb + 1} ({ev[pb]:.1f} %)"},
            title="Scores plot",
        )
        fig.update_traces(textposition="top center", marker=dict(size=9))
        if filled is not None and filled.loc[d.index].any():  # mark samples with filled-in values
            f_ = filled.loc[d.index].to_numpy()
            fig.add_scatter(
                x=sc["x"][f_],
                y=sc["y"][f_],
                mode="markers",
                name="has filled values",
                marker=dict(symbol="diamond-open", size=16, color="#d1495b", line=dict(width=2)),
            )
        show_fig(fig)

        load = pd.DataFrame(pca.components_.T, index=cols, columns=[f"PC{i + 1}" for i in range(k)])
        c1, c2 = st.columns(2)
        with c1:
            fig = px.scatter(
                x=load.iloc[:, pa],
                y=load.iloc[:, pb],
                text=cols,
                title="Loadings plot",
                labels={"x": f"PC{pa + 1}", "y": f"PC{pb + 1}"},
            )
            fig.update_traces(textposition="top center")
            fig.add_hline(y=0, line_color="lightgray")
            fig.add_vline(x=0, line_color="lightgray")
            show_fig(fig)
        with c2:
            f = np.abs(scores[:, [pa, pb]]).max() / np.abs(load.iloc[:, [pa, pb]].to_numpy()).max()
            fig = px.scatter(
                sc,
                x="x",
                y="y",
                color="group" if grp is not None else None,
                title="Biplot",
                labels={"x": f"PC{pa + 1}", "y": f"PC{pb + 1}"},
            )
            for v in cols:
                fig.add_annotation(
                    x=load.loc[v].iloc[pa] * f,
                    y=load.loc[v].iloc[pb] * f,
                    ax=0,
                    ay=0,
                    xref="x",
                    yref="y",
                    axref="x",
                    ayref="y",
                    text="",
                    showarrow=True,
                    arrowhead=2,
                    arrowcolor="#d1495b",
                )
            fig.add_scatter(
                x=load.iloc[:, pa] * f * 1.08,
                y=load.iloc[:, pb] * f * 1.08,
                mode="text",
                text=cols,
                textfont=dict(color="#d1495b"),
                showlegend=False,
            )
            show_fig(fig)
        with st.expander("Scores and loadings tables"):
            st.dataframe(load.style.format(precision=4))
            download_df(load, "pca_loadings", "Download loadings", key="dl_load")
            sct = pd.DataFrame(scores, index=labels, columns=load.columns)
            download_df(sct, "pca_scores", "Download scores", key="dl_scores")

    if analysis == "Clustering & heatmap":
        c1, c2, c3 = st.columns(3)
        method = c1.selectbox("Linkage", ["ward", "average", "complete", "single"])
        metric = c2.selectbox(
            "Distance", ["euclidean", "correlation", "cityblock"], disabled=method == "ward"
        )
        ncl = c3.number_input("Number of clusters", 2, 20, 3)
        metric = "euclidean" if method == "ward" else metric
        Z = linkage(Xs.to_numpy(), method=method, metric=metric)
        fig = ff.create_dendrogram(
            Xs.to_numpy(),
            labels=labels.tolist(),
            linkagefun=lambda x: linkage(x, method=method, metric=metric),
        )
        fig.update_layout(title="Dendrogram (samples)", height=500)
        show_fig(fig)
        cl = fcluster(Z, ncl, criterion="maxclust")
        res = pd.DataFrame({"Sample": labels.to_numpy(), "Cluster": cl})
        if grp is not None:
            res["Group"] = grp
            st.dataframe(pd.crosstab(res.Cluster, res.Group))
        download_df(res, "clusters")

    if analysis == "Clustering & heatmap":
        order = leaves_list(linkage(Xs.to_numpy(), "ward"))
        vorder = (
            leaves_list(linkage(Xs.T.to_numpy(), "average", metric="correlation"))
            if len(cols) > 2
            else range(len(cols))
        )
        hm = Xs.iloc[order, list(vorder)]
        fig = px.imshow(
            hm.to_numpy(),
            x=hm.columns.tolist(),
            y=labels.to_numpy()[order].tolist(),
            color_continuous_scale="RdBu_r",
            aspect="auto",
            title="Clustered heatmap (pre-processed values)",
        )
        fig.update_layout(height=max(400, 14 * len(hm)))
        show_fig(fig)

    if analysis == "PLS regression":
        y = st.selectbox("Response to predict (Y)", num, key="pls_y")
        xcols = [c for c in cols if c != y]
        if len(xcols) < 2:
            st.info("Needs at least two predictor variables besides Y.")
        else:
            st.caption(
                "Validation uses complete original rows, never values filled for exploratory PCA. "
                "Preprocessing is learned separately inside each training fold. PLS always centres X and Y; "
                "the preprocessing choice controls predictor scaling."
            )
            group_col = st.selectbox(
                "Keep related samples together during validation",
                ["(independent samples)"] + other,
                key="pls_groups",
                help="Choose a subject, batch or replicate-group column to hold out whole groups.",
            )
            needed = list(
                dict.fromkeys(xcols + [y] + ([] if group_col.startswith("(independent") else [group_col]))
            )
            pd_ = raw_df.dropna(subset=needed)
            Xp = pd_[xcols].to_numpy(float)
            yv = pd_[y].to_numpy(float)
            groups = None if group_col.startswith("(independent") else pd_[group_col].astype(str).to_numpy()
            st.caption(
                f"{len(pd_)} original complete samples used; {len(raw_df) - len(pd_)} omitted. "
                "Q² and RMSECV describe held-out predictions; R² and RMSEC describe the fitted data. "
                "Choosing components using these results requires separate external validation for a final performance claim."
            )
            try:
                splits = validation_splits(Xp, groups)
                max_nc = min(10, len(xcols), min(len(train) - 1 for train, _ in splits))
                nc = st.number_input("Latent variables", 1, max_nc, min(2, max_nc), step=1)
                pipeline, fit, cv = fit_pls(Xp, yv, int(nc), how, log, groups)
                pls = pipeline.named_steps["pls"]
            except ValueError as exc:
                st.error(str(exc))
                return
            r2 = 1 - np.sum((yv - fit) ** 2) / np.sum((yv - yv.mean()) ** 2)
            q2 = 1 - np.sum((yv - cv) ** 2) / np.sum((yv - yv.mean()) ** 2)
            m = st.columns(4)
            m[0].metric("R²", f"{r2:.4f}")
            m[1].metric("Q² (cross-val.)", f"{q2:.4f}")
            m[2].metric("RMSEC", f"{np.sqrt(np.mean((yv - fit) ** 2)):.4g}")
            m[3].metric("RMSECV", f"{np.sqrt(np.mean((yv - cv) ** 2)):.4g}")
            fig = go.Figure()
            fig.add_scatter(x=yv, y=fit, mode="markers", name="Calibration")
            fig.add_scatter(x=yv, y=cv, mode="markers", name="Cross-validation", marker=dict(symbol="x"))
            fig.add_scatter(
                x=[yv.min(), yv.max()],
                y=[yv.min(), yv.max()],
                mode="lines",
                line=dict(dash="dash"),
                showlegend=False,
            )
            fig.update_layout(
                title="Predicted vs measured", xaxis_title=f"Measured {y}", yaxis_title="Predicted"
            )
            show_fig(fig)
            predictions = pd.DataFrame(
                {"Sample": pd_.index.astype(str), "Measured": yv, "Fitted": fit, "Cross-validated": cv}
            )
            download_df(predictions, "pls_predictions", "Download measured and predicted values")
            validation_extensions(pd_, xcols, y, how, log, group_col)
            # Variable importance in projection
            t, w, q = pls.x_scores_, pls.x_weights_, pls.y_loadings_
            ss = np.sum(t**2, axis=0) * q.ravel() ** 2
            vip = np.sqrt(len(xcols) * (w**2 / np.sum(w**2, axis=0)) @ ss / ss.sum())
            vdf = pd.DataFrame({"Variable": xcols, "VIP": vip}).sort_values("VIP")
            fig = px.bar(vdf, x="VIP", y="Variable", orientation="h", title="Variable importance (VIP)")
            fig.add_vline(x=1, line_dash="dash")
            show_fig(fig)


def validation_extensions(raw, predictors, response, how, log, group_col):
    from jilfema.chemometrics import component_validation, external_pls
    import hashlib

    from jilfema.modules.validation_tools import nested_panel
    nested_groups = None if group_col.startswith("(independent") else raw[group_col].astype(str).to_numpy()
    nested_panel(raw, predictors, response, how, log, nested_groups)
    with st.expander("Validation study · component curve and reserved holdout"):
        st.caption(
            "Preprocessing is learned from each training fold only. Component curves are tuning diagnostics, "
            "not independent validation. Select a holdout before exploring responses and reserve it for a final evaluation."
        )
        groups = None if group_col.startswith("(independent") else raw[group_col].astype(str).to_numpy()
        repeats = st.number_input(
            "Independent-sample CV repetitions", 1, 10, 3, key="pls_repeats", disabled=groups is not None
        )
        max_count = st.number_input(
            "Largest component count to compare",
            1,
            min(10, len(predictors)),
            min(5, len(predictors)),
            key="pls_curve_max",
        )
        curve_key = hashlib.sha256(
            raw.to_csv().encode()
            + str((predictors, response, how, log, group_col, repeats, max_count)).encode()
        ).hexdigest()
        if st.button("Run component validation curve", key="pls_curve_go"):
            try:
                table = pd.DataFrame(
                    component_validation(
                        raw[predictors],
                        raw[response],
                        int(max_count),
                        how,
                        log,
                        groups,
                        1 if groups is not None else int(repeats),
                    )
                )
                st.session_state["pls_curve_result"] = (curve_key, table)
            except ValueError as exc:
                st.error(str(exc))
        saved = st.session_state.get("pls_curve_result")
        if saved and saved[0] == curve_key:
            show_fig(
                px.line(
                    saved[1],
                    x="Components",
                    y="Q²",
                    color=saved[1]["Repeat"].astype(str),
                    markers=True,
                    title="Q² versus components · tuning diagnostic",
                )
            )
            download_df(saved[1], "pls_component_validation")
        elif saved:
            st.info("Data/settings changed; rerun the component curve.")
        columns = [c for c in raw.columns if c not in predictors + [response]]
        split = st.selectbox("Reserved holdout label column", ["(none)"] + columns, key="pls_holdout_col")
        if split == "(none)":
            return
        labels = raw[split].dropna().astype(str).unique().tolist()
        holdout = st.multiselect("Labels reserved for external evaluation", labels, key="pls_holdout_labels")
        count = st.number_input(
            "Pre-specified external-model components",
            1,
            min(10, len(predictors)),
            min(2, len(predictors)),
            key="pls_external_nc",
        )
        st.warning(
            "The ordinary PLS view above uses all complete rows for exploratory CV. A holdout chosen after viewing those results is not an untouched external test. Use an independently reserved dataset/label and avoid repeated tuning on its performance."
        )
        if st.button("Evaluate reserved holdout", key="pls_external_go", disabled=not holdout):
            valid = raw[split].notna().to_numpy()
            test = raw[split].astype(str).isin(holdout).to_numpy() & valid
            train = (~test) & valid
            try:
                _, prediction, metrics = external_pls(
                    raw.loc[train, predictors],
                    raw.loc[train, response],
                    raw.loc[test, predictors],
                    raw.loc[test, response],
                    int(count),
                    how,
                    log,
                    None if groups is None else groups[train],
                    None if groups is None else groups[test],
                )
                st.dataframe(pd.DataFrame([metrics]), hide_index=True)
                result = pd.DataFrame(
                    {
                        "Sample": raw.index[test].astype(str),
                        "Measured": raw.loc[test, response],
                        "Predicted": prediction,
                    }
                )
                show_fig(
                    px.scatter(
                        result,
                        x="Measured",
                        y="Predicted",
                        hover_name="Sample",
                        title="Reserved holdout predictions",
                    )
                )
                download_df(result, "pls_reserved_holdout")
            except ValueError as exc:
                st.error(str(exc))
