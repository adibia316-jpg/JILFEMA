"""🧬 MS identification → ⏱️ Retention-time prediction: train a QSRR model on your standards, check it by
cross-validation, predict retention times of candidate structures, and project retention times from another system.
Calculations in jilfema.ms.rtpredict."""

import io
import os

import numpy as np
import pandas as pd
import plotly.graph_objects as go
import streamlit as st

from jilfema.common import download_df, show_fig
from jilfema.ms import rtpredict as R

S = st.session_state
MODEL_DIR = os.path.join(os.path.expanduser("~"), ".jilfema", "rt_models")


def _read(up):
    if up is None:
        return None
    data = up.getvalue()
    return pd.read_excel(io.BytesIO(data)) if up.name.lower().endswith(("xlsx", "xls")) else \
        pd.read_csv(io.BytesIO(data), sep=None, engine="python")


def _from_batch():
    """Compounds of the quantitation batch with their mean RT in the standards (SMILES filled in later)."""
    last = S.get("qb_last")
    if not last:
        return None
    _, res = last
    d = res[res["Found"] & (res["Type"] == "Standard")]
    if d.empty:
        return None
    return d.groupby("Compound")["RT"].mean().round(3).rename("RT").rename_axis("Name").reset_index()


def _fill_smiles(df):
    """SMILES for rows without one: from the installed compound databases (same name), then PubChem if on."""
    from jilfema import online
    from jilfema.ms import compounds as C
    d = df.copy()
    if "SMILES" not in d:
        d["SMILES"] = ""
    d["SMILES"] = d["SMILES"].fillna("").astype(str)
    need = d["SMILES"].str.strip() == ""
    if not need.any():
        return d, 0, 0
    names = {}
    for db in C.builtin_lists() + C.installed():
        try:
            t = C.load(db)
        except Exception:  # noqa: BLE001
            continue
        for n, smi in zip(t["Name"].astype(str).str.lower(), t["SMILES"].astype(str)):
            if smi and n not in names:
                names[n] = smi
    local = web = 0
    for i in d.index[need]:
        smi = names.get(str(d.at[i, "Name"]).lower(), "")
        if smi:
            d.at[i, "SMILES"] = smi
            local += 1
        elif online.enabled():
            try:
                hit = online.pubchem_name(d.at[i, "Name"])
            except Exception:  # noqa: BLE001
                hit = []
            if hit and hit[0]["SMILES"]:
                d.at[i, "SMILES"] = hit[0]["SMILES"]
                web += 1
    return d, local, web


def _saved():
    try:
        return sorted(f[:-5] for f in os.listdir(MODEL_DIR) if f.endswith(".json"))
    except OSError:
        return []


def render():
    st.caption("Predicted retention times separate candidates with the same formula (isomers) and remove "
               "implausible ones. The model learns from your own standards on your own column and gradient "
               "(QSRR: molecular descriptors → retention time). Once trained, it is used in the Peak explorer and "
               "in non-target annotation. A predicted RT supports a candidate (level 3) but does not replace a "
               "reference standard (level 1).")
    if not R.rdkit_ok():
        st.warning("RDKit is not installed: descriptors come from the formula only, which predicts poorly.")
    m = S.get("rt_model")
    if m:
        st.success(f"Model in use: {m.get('name') or m['model']} — {m['n']} standards, RMSE (cross-validated) "
                   f"{m['rmse_cv']:.2f} min, R² {m['r2_cv']:.2f}.")
    t1, t2, t3, t4 = st.tabs(["1️⃣ Train on standards", "2️⃣ Predict", "↔️ Project from another system",
                              "💾 Saved models"])
    with t1:
        train_tab()
    with t2:
        predict_tab()
    with t3:
        projection_tab()
    with t4:
        saved_tab()


def train_tab():
    src = st.radio("Standards", ["Upload a table (Name, SMILES, RT)", "Compounds of the quantitation batch",
                                 "Example (30 micropollutants, simulated RTs)"], horizontal=True, key="rt_src")
    df = None
    if src.startswith("Upload"):
        df = _read(st.file_uploader("Table with Name, SMILES (or Formula) and RT (min)", type=["csv", "xlsx", "txt"],
                                    key="rt_up"))
    elif src.startswith("Compounds"):
        df = _from_batch()
        if df is None:
            st.info("Process a quantitation batch first (its standards give the retention times).")
    else:
        df = R.example_standards()
    if df is None:
        return
    name_c, smi_c, _f, rt_c = R.training_columns(df)
    if rt_c is None:
        st.error("No RT column found (RT, RT (min) or Retention time).")
        return
    if name_c and name_c != "Name":
        df = df.rename(columns={name_c: "Name"})
    if smi_c and smi_c != "SMILES":
        df = df.rename(columns={smi_c: "SMILES"})
    if "SMILES" not in df or df["SMILES"].isna().any() or (df["SMILES"].astype(str).str.strip() == "").any():
        if st.button("🔎 Fill in missing SMILES (compound databases, then PubChem if online look-ups are on)",
                     key="rt_fill"):
            S["rt_filled"], lo, web = _fill_smiles(df)
            st.info(f"Filled in {lo} from the databases and {web} from PubChem.")
        if S.get("rt_filled") is not None and len(S["rt_filled"]) == len(df):
            df = S["rt_filled"]
    df = st.data_editor(df, num_rows="dynamic", key=f"rt_edit_{src[:6]}", width="stretch")
    c = st.columns(3)
    model = c[0].selectbox("Model", R.MODELS, key="rt_model_kind",
                           help="logP: ≥ 5 standards, robust. Ridge: ≥ 10, uses all descriptors. Random forest: "
                                "≥ 20, non-linear, kept in this session only. log D: ≥ 5, accounts for ionisation "
                                "at the eluent pH (as Meyer, Stravs & Hollender 2024).")
    ph = 2.7
    if model == R.MODELS[3]:
        ph_lab = st.selectbox("Eluent", list(R.ELUENT_PH) + ["Other pH"], key="rt_eluent")
        ph = R.ELUENT_PH.get(ph_lab) or st.number_input("Eluent pH", 1.0, 12.0, 3.0, 0.1, key="rt_ph")
    label = c[1].text_input("Name of the model", "C18 method", key="rt_label")
    if c[2].button("▶️ Train", type="primary", key="rt_go"):
        try:
            fit = R.fit(df, model, ph=ph)
            fit["name"] = label
            S["rt_fit"] = fit
        except Exception as e:  # noqa: BLE001
            st.error(str(e))
    fit = S.get("rt_fit")
    if not fit:
        return
    c = st.columns(4)
    c[0].metric("Standards", fit["n"])
    c[1].metric("RMSE (CV, min)", f"{fit['rmse_cv']:.2f}")
    c[2].metric("MAE (CV, min)", f"{fit['mae_cv']:.2f}")
    c[3].metric("R² (CV)", f"{fit['r2_cv']:.2f}")
    tr = fit["training"]
    fig = go.Figure()
    lo, hi = float(tr["RT"].min()), float(tr["RT"].max())
    fig.add_scatter(x=[lo, hi], y=[lo, hi], mode="lines", line_color="#555", name="1:1")
    for s in (1, -1):
        fig.add_scatter(x=[lo, hi], y=[lo + s * fit["window"], hi + s * fit["window"]], mode="lines",
                        line=dict(dash="dot", color="#999"), name="95 % window", showlegend=s == 1)
    fig.add_scatter(x=tr["RT"], y=tr["RT predicted (CV)"], mode="markers", text=tr["Name"], name="Standards",
                    marker=dict(size=9, color="#1f6f8b"))
    fig.update_layout(xaxis_title="Measured RT (min)", yaxis_title="Predicted RT, cross-validated (min)", height=420,
                      title="Each standard predicted from the others")
    show_fig(fig, key="rt_cv_fig")
    st.dataframe(pd.Series(fit["coef"], name="Coefficient / importance").round(4).to_frame(), width="stretch")
    st.dataframe(tr.round(3).sort_values("Error (min)", key=abs, ascending=False), hide_index=True, width="stretch")
    c = st.columns(3)
    if c[0].button("✅ Use this model for identification", key="rt_use"):
        S["rt_model"] = fit
        st.rerun()
    if fit["model"] != R.MODELS[2]:
        js = R.to_json(fit)
        c[1].download_button("⬇️ Download the model (.json)", js, f"rt_model_{label}.json", key="rt_dl")
        if c[2].button("💾 Save on this computer", key="rt_save"):
            os.makedirs(MODEL_DIR, exist_ok=True)
            safe = "".join(ch if ch.isalnum() or ch in "-_ " else "_" for ch in label).strip() or "model"
            with open(os.path.join(MODEL_DIR, safe + ".json"), "w", encoding="utf-8") as fh:
                fh.write(js)
            st.success(f"Saved as '{safe}'.")


def predict_tab():
    m = S.get("rt_model") or S.get("rt_fit")
    if not m:
        st.info("Train a model (tab 1) or open a saved one (💾).")
        return
    how = st.radio("Structures", ["Type SMILES (one per line)", "Upload a list", "A compound database"],
                   horizontal=True, key="rt_p_src")
    df = None
    if how.startswith("Type"):
        txt = st.text_area("SMILES", "CCNc1nc(Cl)nc(NC(C)C)n1\nCN(C)C(=O)Nc1ccc(Cl)c(Cl)c1", key="rt_p_txt")
        smi = [x.strip() for x in txt.splitlines() if x.strip()]
        df = pd.DataFrame({"SMILES": smi})
    elif how.startswith("Upload"):
        df = _read(st.file_uploader("Table with SMILES (or Formula)", type=["csv", "xlsx", "txt"], key="rt_p_up"))
    else:
        from jilfema.ms import compounds as C
        name = st.selectbox("Database", C.builtin_lists() + C.installed(), key="rt_p_db")
        df = C.load(name).head(5000)
    if df is None or df.empty:
        return
    p = R.predict(m, df)
    out = pd.concat([df.reset_index(drop=True), p.reset_index(drop=True)], axis=1)
    st.dataframe(out.round(3), hide_index=True, width="stretch")
    if (p["In domain"] == False).any():  # noqa: E712
        st.caption("'In domain' = False: the structure is unlike the training standards; treat its prediction with "
                   "care.")
    download_df(out, "predicted_retention_times", key="rt_p_dl")


def projection_tab():
    st.caption("Compounds measured on both systems map the other system's retention times onto yours (a smooth "
               "monotone LOWESS curve); then any list from that system (a public database, another lab) gets "
               "projected retention times for your method.")
    up = _read(st.file_uploader("Shared compounds: table with the other system's RT and your RT", type=["csv", "xlsx"],
                                key="rt_pr_up"))
    if up is None:
        return
    cols = list(up.columns)
    c = st.columns(3)
    a = c[0].selectbox("Other system's RT", cols, key="rt_pr_a")
    b = c[1].selectbox("Your RT", cols, index=min(1, len(cols) - 1), key="rt_pr_b")
    frac = c[2].slider("Smoothness", 0.2, 1.0, 0.6, key="rt_pr_frac")
    try:
        p = R.projection(pd.to_numeric(up[a], errors="coerce"), pd.to_numeric(up[b], errors="coerce"), frac)
    except ValueError as e:
        st.error(str(e))
        return
    st.metric("Leave-one-out error (RMSE, min)", "—" if not np.isfinite(p["rmse_cv"]) else f"{p['rmse_cv']:.2f}")
    fig = go.Figure()
    fig.add_scatter(x=up[a], y=up[b], mode="markers", name="Shared compounds")
    fig.add_scatter(x=p["x"], y=p["y"], mode="lines", name="Projection")
    fig.update_layout(xaxis_title="Other system RT", yaxis_title="Your RT (min)", height=380)
    show_fig(fig, key="rt_pr_fig")
    lst = _read(st.file_uploader("List to project (with the other system's RT)", type=["csv", "xlsx"],
                                 key="rt_pr_list"))
    if lst is not None:
        col = st.selectbox("RT column of the list", list(lst.columns), key="rt_pr_col")
        lst = lst.copy()
        lst["RT projected"] = R.project(p, pd.to_numeric(lst[col], errors="coerce"))
        st.dataframe(lst.round(3), hide_index=True)
        download_df(lst, "projected_retention_times", key="rt_pr_dl")


def saved_tab():
    names = _saved()
    up = st.file_uploader("Open a model file (.json)", type=["json"], key="rt_open")
    if up is not None:
        try:
            S["rt_model"] = R.from_json(up.getvalue().decode())
            st.success("Model loaded and in use.")
        except Exception as e:  # noqa: BLE001
            st.error(str(e))
    if not names:
        st.caption("No model saved on this computer yet.")
        return
    pick = st.selectbox("Saved on this computer", names, key="rt_saved")
    c = st.columns(2)
    if c[0].button("Use", key="rt_saved_use"):
        with open(os.path.join(MODEL_DIR, pick + ".json"), encoding="utf-8") as fh:
            S["rt_model"] = R.from_json(fh.read())
        st.rerun()
    if c[1].button("Delete", key="rt_saved_del"):
        os.remove(os.path.join(MODEL_DIR, pick + ".json"))
        st.rerun()
