import numpy as np
import pandas as pd
import plotly.express as px
import plotly.graph_objects as go
import statsmodels.api as sm
import streamlit as st
from scipy import stats

from jilfema.common import (add_equation, download_df, equation_controls, equation_text, fmt_p, need, numeric_cols,
                            show_fig)
from jilfema.modules.missing_page import note


def render(df):
    st.header("Correlation & regression")
    if not need(df, 2):
        return
    num = numeric_cols(df)
    tab1, tab2, tab3 = st.tabs(["Correlation matrix", "Simple / polynomial regression", "Multiple regression"])

    with tab1:
        cols = st.multiselect("Variables", num, default=num[:8], key="corr_cols")
        method = st.radio("Method", ["pearson", "spearman", "kendall"], horizontal=True)
        if len(cols) >= 2:
            corr = df[cols].corr(method=method)
            fig = px.imshow(corr, text_auto=".2f", color_continuous_scale="RdBu_r", zmin=-1, zmax=1,
                            title=f"{method.title()} correlation")
            show_fig(fig)
            pvals = pd.DataFrame(np.full((len(cols), len(cols)), np.nan), index=cols, columns=cols)
            fn = {"pearson": stats.pearsonr, "spearman": stats.spearmanr, "kendall": stats.kendalltau}[method]
            for i, a in enumerate(cols):
                for b in cols[i + 1:]:
                    d = df[[a, b]].replace([np.inf, -np.inf], np.nan).dropna()
                    if len(d) >= 3 and d[a].nunique() > 1 and d[b].nunique() > 1:
                        pvals.loc[a, b] = pvals.loc[b, a] = fn(d[a], d[b])[1]
            from jilfema.inference import adjust, ADJUSTMENTS
            adjustment=st.selectbox("Correlation p-value adjustment",list(ADJUSTMENTS),key="corr_adjust")
            ii,jj=np.triu_indices(len(cols),1)
            adjusted=pvals.copy()
            corrected=adjust(pvals.to_numpy()[ii,jj],adjustment)
            for i,j,value in zip(ii,jj,corrected):adjusted.iloc[i,j]=adjusted.iloc[j,i]=value
            st.caption("One test per unique variable pair; diagonal and missing values are excluded from adjustment.")
            with st.expander("p-values"):
                st.caption("Raw p-values")
                st.dataframe(pvals.style.format(precision=4))
                st.caption("Adjusted p-values")
                st.dataframe(adjusted.style.format(precision=4))
                download_df(adjusted,"correlation_adjusted_pvalues")
            download_df(corr, "correlation_matrix")

    with tab2:
        c1, c2, c3 = st.columns(3)
        x = c1.selectbox("X", num, key="reg_x")
        y = c2.selectbox("Y", num, index=min(1, len(num) - 1), key="reg_y")
        if x == y:
            st.warning("Choose two different columns for x and y.")
        else:
            deg = c3.selectbox("Polynomial degree", [1, 2, 3])
            logx = c1.checkbox("log10(X)")
            logy = c2.checkbox("log10(Y)")
            note(df, [x, y])
            d = df[[x, y]].dropna()
            if (not np.isfinite(d.to_numpy(float)).all() or len(d) <= deg + 1
                    or d[x].nunique() <= deg or (logx and (d[x] <= 0).any())
                    or (logy and (d[y] <= 0).any())):
                st.warning("Use finite data, more observations than coefficients, distinct X values, and positive values for log transforms.")
                return
            xv = np.log10(d[x]) if logx else d[x]
            yv = np.log10(d[y]) if logy else d[y]
            X = sm.add_constant(np.column_stack([xv ** i for i in range(1, deg + 1)]), has_constant="add")
            res = sm.OLS(yv.to_numpy(), X).fit()
            m = st.columns(3)
            m[0].metric("R²", f"{res.rsquared:.4f}")
            m[1].metric("Adj. R²", f"{res.rsquared_adj:.4f}")
            m[2].metric("p (model)", fmt_p(res.f_pvalue))
            names = ["Intercept"] + [f"x^{i}" if i > 1 else "x" for i in range(1, deg + 1)]
            tab = pd.DataFrame({"Estimate": res.params, "Std. error": res.bse, "p-value": res.pvalues}, index=names)
            st.dataframe(tab.style.format(precision=5))
            download_df(tab, "regression_coefficients")
            xs = np.linspace(xv.min(), xv.max(), 200)
            pr = res.get_prediction(sm.add_constant(np.column_stack([xs ** i for i in range(1, deg + 1)]),
                                                    has_constant="add")).summary_frame()
            fig = go.Figure()
            fig.add_scatter(x=np.r_[xs, xs[::-1]], y=np.r_[pr.mean_ci_upper, pr.mean_ci_lower[::-1]], fill="toself",
                            line=dict(width=0), fillcolor="rgba(31,111,139,0.25)", name="95 % CI")
            fig.add_scatter(x=xs, y=pr["mean"], mode="lines", name="Fit")
            fig.add_scatter(x=xv, y=yv, mode="markers", name="Data")
            fig.update_layout(title=f"{y} vs {x}", xaxis_title=("log10 " if logx else "") + x,
                              yaxis_title=("log10 " if logy else "") + y)
            places, show_eq, show_r2 = equation_controls("reg")
            add_equation(fig, equation_text(res.params, names=("x", "x²", "x³")), res.rsquared, places, show_eq,
                         show_r2, fit_trace=1)
            show_fig(fig)
            fig = px.scatter(x=res.fittedvalues, y=res.resid, labels={"x": "Fitted", "y": "Residual"}, title="Residuals")
            fig.add_hline(y=0, line_dash="dash")
            show_fig(fig)

    with tab3:
        y = st.selectbox("Response (Y)", num, key="mr_y")
        xs = st.multiselect("Predictors (X)", [c for c in num if c != y], key="mr_x")
        if xs:
            d = df[[y] + xs].dropna()
            design = sm.add_constant(d[xs], has_constant="add")
            if (not np.isfinite(d.to_numpy(float)).all() or len(d) <= design.shape[1]
                    or np.linalg.matrix_rank(design) < design.shape[1]):
                st.warning("Multiple regression needs finite complete observations, residual degrees of freedom, and independent predictors.")
                return
            res = sm.OLS(d[y], design).fit()
            m = st.columns(3)
            m[0].metric("R²", f"{res.rsquared:.4f}")
            m[1].metric("Adj. R²", f"{res.rsquared_adj:.4f}")
            m[2].metric("p (model)", fmt_p(res.f_pvalue))
            tab = pd.DataFrame({"Estimate": res.params, "Std. error": res.bse, "t": res.tvalues,
                                "p-value": res.pvalues})
            if len(xs) > 1:
                from statsmodels.stats.outliers_influence import variance_inflation_factor
                ex = sm.add_constant(d[xs], has_constant="add").to_numpy()
                tab["VIF"] = [np.nan] + [variance_inflation_factor(ex, i) for i in range(1, ex.shape[1])]
            st.dataframe(tab.style.format(precision=4))
            st.caption("VIF > 10 indicates strong collinearity between predictors.")
            download_df(tab, "multiple_regression")
            fig = px.scatter(x=d[y], y=res.fittedvalues, labels={"x": "Observed", "y": "Predicted"})
            lim = [d[y].min(), d[y].max()]
            fig.add_scatter(x=lim, y=lim, mode="lines", line=dict(dash="dash"), showlegend=False)
            show_fig(fig)
