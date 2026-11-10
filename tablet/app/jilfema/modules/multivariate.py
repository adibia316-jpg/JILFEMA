import numpy as np
import pandas as pd
import plotly.express as px
import plotly.figure_factory as ff
import plotly.graph_objects as go
import streamlit as st
from scipy.cluster.hierarchy import fcluster, leaves_list, linkage
from sklearn.cross_decomposition import PLSRegression
from sklearn.decomposition import PCA
from sklearn.model_selection import cross_val_predict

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
    num = numeric_cols(df)
    other = [c for c in df.columns if c not in num]
    cols = st.multiselect("Variables", num, default=num)
    c1, c2, c3 = st.columns(3)
    label = c1.selectbox("Sample labels", ["(row number)"] + other + num, index=1 if other else 0)
    few = [c for c in other if df[c].nunique() < len(df)]
    color = c2.selectbox("Colour by group", ["(none)"] + other,
                         index=1 + other.index(few[0]) if few else 0)
    how = c3.selectbox("Pre-processing", ["Autoscale (unit variance)", "Mean-centre only", "Pareto", "None"])
    log = st.checkbox("log10-transform first (for skewed concentration data)")
    if len(cols) < 2:
        return
    filled = None
    n_gap = int(df[cols].isna().any(axis=1).sum())
    if n_gap:  # only when the chosen variables have empty cells; leaving them out stays the default
        from jilfema import missing
        c1, c2 = st.columns([2, 1])
        how_missing = c1.radio(f"{n_gap} sample(s) have empty cells in these variables",
                               ["Leave these samples out"] + [f"Fill in: {m}" for m in missing.IMPUTE_METHODS],
                               key="mv_missing", horizontal=True,
                               help="Iterative PCA uses the relations between the variables (usually the most "
                                    "accurate). Filled values are estimates; say so when you report the results.")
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
            st.caption(f"ℹ️ {int(mask.sum())} empty cell(s) in {int(filled.sum())} sample(s) filled with "
                       f"{how_missing.replace('Fill in: ', '')}; these samples are marked ◇ in the scores plot.")
        else:
            st.caption(f"ℹ️ {len(df) - n_gap} of {len(df)} samples used; {n_gap} left out because of empty cells.")
    d = df.dropna(subset=cols)
    const = [c for c in cols if d[c].nunique() <= 1]
    if const:  # a column with one value has no variance: autoscaling would divide by zero
        st.info("Left out (same value in every row): " + ", ".join(const))
        cols = [c for c in cols if c not in const]
        if len(cols) < 2:
            return
    X = d[cols].astype(float)
    if log:
        X = np.log10(X.clip(lower=X[X > 0].min().min() / 2))
    Xs = scale(X, how)
    labels = d.index.astype(str) if label == "(row number)" else d[label].astype(str)
    grp = None if color == "(none)" else d[color].astype(str).to_numpy()

    tab1, tab2, tab3, tab4 = st.tabs(["PCA", "Hierarchical clustering", "Heatmap", "PLS regression"])

    with tab1:
        k = min(len(cols), len(d), 10)
        pca = PCA(n_components=k).fit(Xs)
        scores = pca.transform(Xs)
        ev = pca.explained_variance_ratio_ * 100
        scree = pd.DataFrame({"PC": [f"PC{i + 1}" for i in range(k)], "Explained %": ev, "Cumulative %": ev.cumsum()})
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
        fig = px.scatter(sc, x="x", y="y", color="group" if grp is not None else None, text="label",
                         labels={"x": f"PC{pa + 1} ({ev[pa]:.1f} %)", "y": f"PC{pb + 1} ({ev[pb]:.1f} %)"},
                         title="Scores plot")
        fig.update_traces(textposition="top center", marker=dict(size=9))
        if filled is not None and filled.loc[d.index].any():  # mark samples with filled-in values
            f_ = filled.loc[d.index].to_numpy()
            fig.add_scatter(x=sc["x"][f_], y=sc["y"][f_], mode="markers", name="has filled values",
                            marker=dict(symbol="diamond-open", size=16, color="#d1495b", line=dict(width=2)))
        show_fig(fig)

        load = pd.DataFrame(pca.components_.T, index=cols, columns=[f"PC{i + 1}" for i in range(k)])
        c1, c2 = st.columns(2)
        with c1:
            fig = px.scatter(x=load.iloc[:, pa], y=load.iloc[:, pb], text=cols, title="Loadings plot",
                             labels={"x": f"PC{pa + 1}", "y": f"PC{pb + 1}"})
            fig.update_traces(textposition="top center")
            fig.add_hline(y=0, line_color="lightgray")
            fig.add_vline(x=0, line_color="lightgray")
            show_fig(fig)
        with c2:
            f = np.abs(scores[:, [pa, pb]]).max() / np.abs(load.iloc[:, [pa, pb]].to_numpy()).max()
            fig = px.scatter(sc, x="x", y="y", color="group" if grp is not None else None, title="Biplot",
                             labels={"x": f"PC{pa + 1}", "y": f"PC{pb + 1}"})
            for v in cols:
                fig.add_annotation(x=load.loc[v].iloc[pa] * f, y=load.loc[v].iloc[pb] * f, ax=0, ay=0,
                                   xref="x", yref="y", axref="x", ayref="y", text="", showarrow=True,
                                   arrowhead=2, arrowcolor="#d1495b")
            fig.add_scatter(x=load.iloc[:, pa] * f * 1.08, y=load.iloc[:, pb] * f * 1.08, mode="text",
                            text=cols, textfont=dict(color="#d1495b"), showlegend=False)
            show_fig(fig)
        with st.expander("Scores and loadings tables"):
            st.dataframe(load.style.format(precision=4))
            download_df(load, "pca_loadings", "Download loadings", key="dl_load")
            sct = pd.DataFrame(scores, index=labels, columns=load.columns)
            download_df(sct, "pca_scores", "Download scores", key="dl_scores")

    with tab2:
        c1, c2, c3 = st.columns(3)
        method = c1.selectbox("Linkage", ["ward", "average", "complete", "single"])
        metric = c2.selectbox("Distance", ["euclidean", "correlation", "cityblock"], disabled=method == "ward")
        ncl = c3.number_input("Number of clusters", 2, 20, 3)
        metric = "euclidean" if method == "ward" else metric
        Z = linkage(Xs.to_numpy(), method=method, metric=metric)
        fig = ff.create_dendrogram(Xs.to_numpy(), labels=labels.tolist(),
                                   linkagefun=lambda x: linkage(x, method=method, metric=metric))
        fig.update_layout(title="Dendrogram (samples)", height=500)
        show_fig(fig)
        cl = fcluster(Z, ncl, criterion="maxclust")
        res = pd.DataFrame({"Sample": labels.to_numpy(), "Cluster": cl})
        if grp is not None:
            res["Group"] = grp
            st.dataframe(pd.crosstab(res.Cluster, res.Group))
        download_df(res, "clusters")

    with tab3:
        order = leaves_list(linkage(Xs.to_numpy(), "ward"))
        vorder = leaves_list(linkage(Xs.T.to_numpy(), "average", metric="correlation")) if len(cols) > 2 else range(len(cols))
        hm = Xs.iloc[order, list(vorder)]
        fig = px.imshow(hm.to_numpy(), x=hm.columns.tolist(), y=labels.to_numpy()[order].tolist(),
                        color_continuous_scale="RdBu_r", aspect="auto",
                        title="Clustered heatmap (pre-processed values)")
        fig.update_layout(height=max(400, 14 * len(hm)))
        show_fig(fig)

    with tab4:
        y = st.selectbox("Response to predict (Y)", num, key="pls_y")
        xcols = [c for c in cols if c != y]
        if len(xcols) < 2:
            st.info("Needs at least two predictor variables besides Y.")
        else:
            nc = st.slider("Latent variables", 1, min(10, len(xcols)), min(2, len(xcols)))
            Xp = scale(d[xcols].astype(float), how)
            yv = d[y].to_numpy(float)
            pls = PLSRegression(n_components=nc).fit(Xp, yv)
            fit = pls.predict(Xp).ravel()
            cv = cross_val_predict(PLSRegression(n_components=nc), Xp, yv, cv=min(10, len(yv)))
            cv = np.ravel(cv)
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
            fig.add_scatter(x=[yv.min(), yv.max()], y=[yv.min(), yv.max()], mode="lines",
                            line=dict(dash="dash"), showlegend=False)
            fig.update_layout(title="Predicted vs measured", xaxis_title=f"Measured {y}", yaxis_title="Predicted")
            show_fig(fig)
            # Variable importance in projection
            t, w, q = pls.x_scores_, pls.x_weights_, pls.y_loadings_
            ss = np.sum(t ** 2, axis=0) * q.ravel() ** 2
            vip = np.sqrt(len(xcols) * (w ** 2 / np.sum(w ** 2, axis=0)) @ ss / ss.sum())
            vdf = pd.DataFrame({"Variable": xcols, "VIP": vip}).sort_values("VIP")
            fig = px.bar(vdf, x="VIP", y="Variable", orientation="h", title="Variable importance (VIP)")
            fig.add_vline(x=1, line_dash="dash")
            show_fig(fig)
