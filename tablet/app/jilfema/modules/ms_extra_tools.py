"""🧬 MS identification → fragment / neutral-loss search (MassQL), structure similarity & clustering, GC-MS retention
index & SIM ions."""

import io

import numpy as np
import pandas as pd
import plotly.express as px
import streamlit as st

from jilfema.common import download_df, show_fig, show_svg

S = st.session_state


def _runs():
    return S.get("ms_runs", {})


# ------------------------------------------------------------------------------------------------ MassQL
def massql_page():
    from jilfema.ms import massql as MQ
    st.caption("Find every scan with a diagnostic fragment, a neutral loss, a precursor or an MS1 isotope pattern in "
               "all loaded files — e.g. PFAS by their CF₃⁻ fragment, glucuronides by the 176.0321 loss (MassQL, "
               "Jarmusch et al. 2025; SpectraQL).")
    runs = _runs()
    if not runs:
        st.info("Load files under *📂 Import & convert files* first.")
        return
    ex = st.selectbox("Start from an example", ["—"] + list(MQ.EXAMPLES), key="mq_ex")
    if ex != "—" and S.get("mq_last_ex") != ex:
        S["mq_query"] = MQ.EXAMPLES[ex]
        S["mq_last_ex"] = ex
    S.setdefault("mq_query", next(iter(MQ.EXAMPLES.values())))
    q = st.text_area("Query", key="mq_query", height=90,
                     help="QUERY scaninfo(MS2DATA) WHERE MS2PROD=…:TOLERANCEMZ=…:INTENSITYPERCENT=… AND MS2NL=… "
                          "AND MS2PREC=… AND RTMIN=… AND RTMAX=… AND POLARITY=Positive|Negative; or "
                          "scaninfo(MS1DATA) WHERE MS1MZ=… AND MS1MZ=…:INTENSITYMATCH=Y*0.32")
    files = st.multiselect("Files", list(runs), list(runs), key="mq_files")
    if st.button("🔍 Search", type="primary", key="mq_go"):
        try:
            with st.spinner("Searching the scans…"):
                S["mq_hits"] = MQ.search({f: runs[f] for f in files}, q)
        except ValueError as e:
            st.error(str(e))
            return
    hits = S.get("mq_hits")
    if hits is None:
        return
    if hits.empty:
        st.info("No scan matches the query.")
        return
    st.write(f"**{len(hits)} scans** in {hits['Run'].nunique()} file(s); "
             f"{hits['Precursor m/z'].round(2).nunique() if hits['Precursor m/z'].notna().any() else 0} precursors.")
    if hits["Precursor m/z"].notna().any():
        f = px.scatter(hits, x="RT", y="Precursor m/z", color="Run", hover_data=list(hits.columns),
                       title="Matching MS/MS scans (precursor m/z against retention time)", template="plotly_white")
        show_fig(f, key="mq_fig")
    st.dataframe(hits.round(4), hide_index=True, height=360)
    download_df(hits, "massql_hits", key="mq_dl")
    st.caption("Open a hit in the 🔎 Peak explorer (same file, its retention time and precursor) to identify it.")


# ------------------------------------------------------------------------------------------------ structures
def similarity_page():
    from jilfema.ms import compounds as C
    from jilfema.ms import insilico
    from jilfema.ms import structsim as SS
    st.caption("Tanimoto similarity of chemical fingerprints (ChemmineR / RDKit): find compounds similar to a "
               "structure in a compound database, or group a list of compounds (suspects, candidates, transformation "
               "products) into structural families by Butina clustering.")
    if not insilico.available():
        st.warning("Needs RDKit.")
        return
    kind = st.radio("Fingerprint", SS.FINGERPRINTS, horizontal=True, key="ss_fp")
    t1, t2 = st.tabs(["🔎 Similar structures", "🧩 Cluster a list"])
    dbs = C.builtin_lists() + C.installed()
    with t1:
        c = st.columns([3, 2, 1])
        q = c[0].text_input("Structure (SMILES)", "CCNc1nc(Cl)nc(NC(C)C)n1", key="ss_q")
        db = c[1].selectbox("Database", dbs, key="ss_db")
        thr = c[2].number_input("Min similarity", 0.1, 1.0, 0.5, 0.05, key="ss_thr")
        if q:
            try:
                show_svg(insilico.svg(q, 260, 180))
            except Exception:  # noqa: BLE001
                pass
            try:
                hits = SS.similar(q, C.load(db), thr, kind)
            except ValueError as e:
                st.error(str(e))
                hits = None
            if hits is not None:
                st.write(f"{len(hits)} compounds with Tanimoto ≥ {thr:g}.")
                st.dataframe(hits.round(3), hide_index=True)
                download_df(hits, "similar_structures", key="ss_dl")
    with t2:
        src = st.radio("Compounds", ["A compound database", "Upload (Name, SMILES)"], horizontal=True, key="ss_src")
        if src.startswith("A compound"):
            d = C.load(st.selectbox("Database", dbs, key="ss_db2")).head(3000)
        else:
            up = st.file_uploader("Table with Name and SMILES", type=["csv", "xlsx"], key="ss_up")
            if up is None:
                return
            d = pd.read_excel(io.BytesIO(up.getvalue())) if up.name.endswith("xlsx") else \
                pd.read_csv(io.BytesIO(up.getvalue()), sep=None, engine="python")
        if "SMILES" not in d:
            st.error("The table needs a SMILES column.")
            return
        cut = st.slider("Similarity within a cluster", 0.3, 0.95, 0.6, 0.05, key="ss_cut")
        lab, centre = SS.butina(d["SMILES"].tolist(), cut, kind)
        out = d.assign(Cluster=lab, Centre=centre).sort_values(["Cluster", "Centre"], ascending=[True, False])
        sizes = out[out["Cluster"] > 0].groupby("Cluster").size()
        st.write(f"{len(sizes)} clusters; {int((sizes > 1).sum())} with more than one compound; largest "
                 f"{int(sizes.max()) if len(sizes) else 0}.")
        st.dataframe(out[[c_ for c_ in ("Name", "Formula", "SMILES", "Cluster", "Centre") if c_ in out]],
                     hide_index=True, height=360)
        download_df(out, "structure_clusters", key="ss_dl2")
        if len(d) <= 60:
            M = SS.similarity_matrix(d["SMILES"].tolist(), kind)
            names = d["Name"].astype(str).tolist() if "Name" in d else [str(i) for i in range(len(d))]
            show_fig(px.imshow(M, x=names, y=names, color_continuous_scale="Viridis", zmin=0, zmax=1,
                               title="Tanimoto similarity"), key="ss_heat")


# ------------------------------------------------------------------------------------------------ GC-MS
def gcms_page():
    from jilfema.ms import gcms as G
    st.caption("Retention indices from an n-alkane series make GC retention times comparable between instruments and "
               "with libraries (NIST RI); the SIM ion selection picks, for each target, intense ions not shared by "
               "co-eluting targets (SIMAT).")
    t1, t2 = st.tabs(["📏 Retention index", "🎯 SIM ions for targets"])
    with t1:
        c = st.columns(2)
        S.setdefault("gc_alk", G.example_alkanes())
        alk = c[0].data_editor(S["gc_alk"], num_rows="dynamic", key="gc_alk_ed", hide_index=True)
        method = c[1].radio("Index", G.METHODS, key="gc_ri_m")
        txt = c[1].text_area("Retention times to convert (min, one per line, optionally 'name; RT')",
                             "Compound A; 6.31\nCompound B; 11.85", key="gc_rts")
        rows = []
        for line in txt.splitlines():
            if not line.strip():
                continue
            name, _, v = line.rpartition(";") if ";" in line else ("", "", line)
            try:
                rows.append((name.strip() or f"RT {v.strip()}", float(v)))
            except ValueError:
                pass
        up = c[1].file_uploader("…or a table with an RT column (feature table, peak list)", type=["csv", "xlsx"],
                                key="gc_up")
        try:
            if up is not None:
                d = pd.read_excel(io.BytesIO(up.getvalue())) if up.name.endswith("xlsx") else \
                    pd.read_csv(io.BytesIO(up.getvalue()), sep=None, engine="python")
                col = next((x for x in d.columns if str(x).lower() in ("rt", "rt (min)", "retention time", "rt_min")),
                           None)
                if col is None:
                    st.error("No RT column in the table.")
                    return
                ri, ex = G.retention_index(pd.to_numeric(d[col], errors="coerce"), alk, method)
                out = d.assign(RI=np.round(ri, 1), **{"Outside the alkanes": ex})
            else:
                ri, ex = G.retention_index([r[1] for r in rows], alk, method)
                out = pd.DataFrame({"Name": [r[0] for r in rows], "RT": [r[1] for r in rows], "RI": np.round(ri, 1),
                                    "Outside the alkanes": ex})
        except ValueError as e:
            st.error(str(e))
            return
        st.dataframe(out, hide_index=True)
        download_df(out, "retention_indices", key="gc_dl")
        st.caption("Compare with library RIs (e.g. NIST, ±10–20 units on the same phase) as identification "
                   "evidence; values outside the alkane range are extrapolated.")
    with t2:
        st.caption("Upload a library (MSP, e.g. exported from NIST or your own) of the targets with their retention "
                   "times, or use the example.")
        up = st.file_uploader("Targets (MSP with Name, RT and peaks)", type=["msp", "txt"], key="gc_sim_up")
        targets = []
        if up is not None:
            from jilfema.ms import io as msio
            from jilfema.ms import library as L
            path = msio.bytes_to_tempfile(up.getvalue(), "_" + up.name)
            for meta, peaks in L.iter_msp(path):
                rt = meta.get("retentiontime", meta.get("rt", ""))
                try:
                    rtv = float(str(rt).split()[0])
                except ValueError:
                    continue
                targets.append({"Name": meta.get("name", "?"), "RT": rtv, "Spectrum": peaks})
        else:
            targets = [{"Name": "Atrazine", "RT": 12.10, "Spectrum": [(200, 100), (215, 60), (173, 35), (58, 50)]},
                       {"Name": "Simazine", "RT": 12.02, "Spectrum": [(201, 100), (186, 60), (173, 45), (68, 30)]},
                       {"Name": "Terbuthylazine", "RT": 12.45, "Spectrum": [(214, 100), (229, 30), (173, 40)]}]
            st.caption("Example: three triazines (illustrative spectra).")
        c = st.columns(3)
        n = int(c[0].number_input("Ions per target", 1, 6, 3, key="gc_n"))
        win = c[1].number_input("Co-elution window (± min)", 0.01, 2.0, 0.2, key="gc_win")
        shared = c[2].number_input("An ion counts as shared above (% of the other spectrum)", 1.0, 100.0, 10.0,
                                   key="gc_sh")
        if targets:
            out = G.sim_ions(targets, n, win, shared)
            st.dataframe(out.round(1), hide_index=True)
            download_df(out, "sim_ions", key="gc_sim_dl")
