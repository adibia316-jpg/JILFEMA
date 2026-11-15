"""🌳 Sequences & phylogeny: load and check DNA/protein sequences, align them, identity/distance heat maps,
phylogenetic trees (neighbour-joining, UPGMA, bootstrap), identification against a reference set, and clustered heat
maps of abundance or expression tables."""

import numpy as np
import pandas as pd
import plotly.express as px
import plotly.graph_objects as go
import streamlit as st

from jilfema import heatmap as hm
from jilfema.common import download_df, function_picker, numeric_cols, show_fig
from jilfema.platform import IS_BROWSER

FUNCTIONS = ["📂 Sequences (load & check)", "🧩 Alignment", "🔥 Identity / distance heat map", "🌳 Phylogenetic tree",
             "🔎 Identify sequences (reference set)", "🌲 Draw a tree file (IQ-TREE, MEGA, RAxML …)",
             "🧮 Diversity (alpha & beta, PCoA, PERMANOVA)", "🗺️ Heat map of a data table"]
FUNCTIONS += ["🌐 Find sequences online (NCBI)", "🌐 Phenotype & observed effects"]
GUIDE = {
    "🌐 Find sequences online (NCBI)": ("Retrieve public sequences with accession references for local phylogeny.", ["Search", "Select", "Download", "Use locally"]),
    "🌐 Phenotype & observed effects": ("Search assay observations and phenotype literature with references.", ["Search", "Review context", "Save locally"]),
    FUNCTIONS[0]: ("Load FASTA / GenBank sequences and check them (length, ambiguous bases, duplicates).",
                   ["Load", "Check", "Keep"]),
    FUNCTIONS[1]: ("Align the loaded sequences.", ["Sequences", "Align", "View & download"]),
    FUNCTIONS[2]: ("Pairwise identity or distance of the sequences as a heat map.", ["Distance", "Heat map"]),
    FUNCTIONS[3]: ("Neighbour-joining / UPGMA tree with bootstrap (maximum likelihood with IQ-TREE when installed).",
                   ["Distance", "Tree method", "Bootstrap", "Tree"]),
    FUNCTIONS[4]: ("Identify sequences against a reference set by identity.", ["Reference set", "Search", "Hits"]),
    FUNCTIONS[5]: ("Draw a Newick / Nexus tree made elsewhere.", ["Tree file", "Style", "Download"]),
    FUNCTIONS[6]: ("Alpha and beta diversity of a community table, rarefaction, PCoA and PERMANOVA.",
                   ["Community table", "Alpha", "Beta & PCoA"]),
    FUNCTIONS[7]: ("Clustered heat map of any data table.", ["Rows & columns", "Scaling", "Heat map"]),
}
GROUP_COLORS = px.colors.qualitative.Bold + px.colors.qualitative.Safe
S = st.session_state
BASE_COLORS = {"A": "#2a9d8f", "C": "#3a86ff", "G": "#e9c46a", "T": "#d1495b", "-": "#ffffff", "N": "#bbbbbb"}


def _bio_ok():
    try:
        import Bio  # noqa: F401
        return True
    except ImportError:
        st.warning("This needs Biopython (free): `pip install biopython`" + (" — not available in the WebAssembly "
                   "(browser / tablet) version." if IS_BROWSER else ", then restart JILFEMA."))
        return False


def _records():
    return S.get("seq_records") or []


def _set_records(recs, name):
    S["seq_records"], S["seq_name"] = recs, name
    S.pop("seq_source_metadata", None)
    for k in ("seq_aln", "seq_tree_result", "seq_ident"):
        S.pop(k, None)


def _load_example():
    from jilfema import seq
    _set_records(seq.simulate(), "Example: 7 simulated 16S-like sequences (known tree)")


def load_page():
    from jilfema import seq
    st.caption("Load DNA/RNA or protein sequences in **FASTA** (also aligned FASTA from MEGA, MAFFT, Clustal) or "
               "**GenBank** format. Typical uses: 16S/18S rRNA, ITS, rbcL, COI or functional genes of isolates and "
               "strains (e.g. cyanobacteria, algae, bacteria).")
    c1, c2 = st.columns([2, 1])
    up = c1.file_uploader("Upload sequences", type=["fasta", "fa", "fas", "fna", "faa", "ffn", "txt", "gb", "gbk",
                                                    "genbank", "aln"], key="seq_up")
    c2.button("Load the example (7 sequences evolved along a known tree)", on_click=_load_example, key="seq_ex")
    txt = st.text_area("…or paste sequences (FASTA)", key="seq_paste", height=120,
                       placeholder=">strain_1\nAGAGTTTGATCCTGGCTCAG…\n>strain_2\n…")
    if st.button("Use these sequences", key="seq_use"):
        try:
            if up is not None:
                recs = seq.parse(up.getvalue(), "genbank" if up.name.lower().endswith(("gb", "gbk", "genbank"))
                                 else "fasta")
                name = up.name
            else:
                recs, name = seq.parse(txt), "pasted sequences"
            if not recs:
                raise ValueError("No sequences found.")
            _set_records(recs, name)
        except Exception as e:  # noqa: BLE001 - shown to the user
            st.error(f"Could not read the sequences: {e}")
    recs = _records()
    if not recs:
        return
    tab, kind = seq.summary(recs)
    st.success(f"{len(recs)} {kind} sequences — {S.get('seq_name', '')}"
               + (" (already aligned)" if seq.is_aligned(recs) else ""))
    st.dataframe(tab.style.format({c: "{:.1f}" for c in tab.columns if "%" in c}, na_rep="—"), hide_index=True)
    download_df(tab, "sequence_summary")
    fig = px.histogram(tab, x="Length", nbins=30, title="Sequence lengths")
    show_fig(fig, key="seq_len_hist")
    keep = st.multiselect("Sequences to keep for the analysis", [r[0] for r in recs], default=[r[0] for r in recs],
                          key=f"seq_keep_{len(recs)}")
    c1, c2 = st.columns(2)
    if c1.button("Keep only these", key="seq_keep_go", disabled=len(keep) == len(recs)):
        sources = S.get("seq_source_metadata", [])
        _set_records([r for r in recs if r[0] in keep], S.get("seq_name", "") + " (subset)")
        if sources:
            S["seq_source_metadata"] = [r for r in sources if r.get("Accession") in keep]
        st.rerun()
    c2.download_button("Download as FASTA", seq.to_fasta(recs), "sequences.fasta", "text/plain", key="seq_dl")
    if (tab["Flags"] != "").any():
        st.caption("Flags: very short sequences, many ambiguous bases or identical sequences can distort alignments "
                   "and trees; consider removing them.")


def _need_records(n=2):
    if len(_records()) < n:
        st.info(f"Load at least {n} sequences first (*📂 Sequences*).")
        return False
    return True


def alignment_page():
    from jilfema import seq
    if not _need_records():
        return
    recs = _records()
    kind = seq.summary(recs)[1]
    if seq.is_aligned(recs):
        st.success("The loaded sequences are already aligned (same length, with gaps); they are used as they are.")
        S["seq_aln"] = recs
    else:
        ext = None if IS_BROWSER else seq.external_aligner()
        options = ["JILFEMA center-star (built in)"] + ([f"{ext[0].upper()} (installed on this computer)"] if ext else [])
        how = st.radio("Alignment method", options, key="seq_aln_how", horizontal=True,
                       help="Center-star aligns every sequence to the most central one; good for related sequences "
                            "(same genus/family). For very divergent sets MAFFT, MUSCLE or Clustal Omega is better.")
        if not ext:
            st.caption("For divergent sequences, install MAFFT, MUSCLE or Clustal Omega (free) and restart JILFEMA, "
                       "or align elsewhere (e.g. MEGA, MAFFT online) and load the aligned FASTA.")
        if st.button("Align", type="primary", key="seq_aln_go"):
            bar = st.progress(0.0, text="Aligning…")
            try:
                if how.startswith("JILFEMA"):
                    S["seq_aln"] = seq.center_star(recs, kind, progress=lambda f: bar.progress(f, text="Aligning…"))
                else:
                    S["seq_aln"] = seq.align_external(recs, ext[0], ext[1])
            except Exception as e:  # noqa: BLE001
                st.error(f"Alignment failed: {e}")
            bar.empty()
    aln = S.get("seq_aln")
    if not aln:
        return
    L = len(aln[0][2])
    st.write(f"**Alignment:** {len(aln)} sequences × {L} columns")
    M = np.array([list(s) for _, _, s in aln])
    gap = (M == "-").mean(axis=0)
    cons = np.array([pd.Series(col[col != "-"]).value_counts(normalize=True).max() if (col != "-").any() else 0
                     for col in M.T])
    c1, c2, c3 = st.columns(3)
    c1.metric("Identical columns", f"{100 * np.mean((cons == 1) & (gap == 0)):.1f} %")
    c2.metric("Columns with gaps", f"{100 * np.mean(gap > 0):.1f} %")
    c3.metric("Mean identity", f"{seq.identity_matrix(aln).to_numpy()[np.triu_indices(len(aln), 1)].mean():.1f} %"
              if len(aln) > 1 else "—")
    start = st.slider("Show columns from", 1, L - 1, 1, key="seq_aln_start") - 1 if L > 2 else 0
    width = 150
    sub = M[:, start:start + width]
    if kind == "DNA":
        cmap = {ch: i for i, ch in enumerate(BASE_COLORS)}
        z = np.vectorize(lambda ch: cmap.get(ch, cmap["N"]))(sub)
        cs = []
        k = len(BASE_COLORS)
        for i, colr in enumerate(BASE_COLORS.values()):
            cs += [[i / k, colr], [(i + 1) / k, colr]]
        fig = go.Figure(go.Heatmap(z=z, x=list(range(start + 1, start + 1 + sub.shape[1])), y=[r[0] for r in aln],
                                   text=sub, texttemplate="%{text}" if width <= 150 else None, colorscale=cs,
                                   zmin=0, zmax=k, showscale=False, hovertemplate="%{y} col %{x}: %{text}<extra></extra>"))
    else:
        fig = go.Figure(go.Heatmap(z=(sub == "-").astype(int), x=list(range(start + 1, start + 1 + sub.shape[1])),
                                   y=[r[0] for r in aln], text=sub, texttemplate="%{text}",
                                   colorscale=[[0, "#e8f4f8"], [1, "#ffffff"]], showscale=False))
    fig.update_layout(title=f"Alignment, columns {start + 1}–{start + sub.shape[1]}", height=120 + 28 * len(aln),
                      yaxis=dict(autorange="reversed"), xaxis_title="Column")
    show_fig(fig, key="seq_aln_fig")
    st.download_button("Download the alignment (aligned FASTA)", seq.to_fasta(aln), "alignment.fasta", "text/plain",
                       key="seq_aln_dl")


def _need_alignment():
    if not S.get("seq_aln"):
        st.info("Align the sequences first (*🧩 Alignment*), or load an aligned FASTA.")
        return False
    return True


def heatmap_page():
    from jilfema import seq
    if not _need_records() or not _need_alignment():
        return
    aln = S["seq_aln"]
    kind = seq.summary(aln)[1]
    c1, c2 = st.columns(2)
    what = c1.radio("Show", ["% identity", "Evolutionary distance"], key="seq_hm_what", horizontal=True)
    model = c2.selectbox("Distance model", seq.DNA_MODELS if kind == "DNA" else seq.PROTEIN_MODELS, index=2
                         if kind == "DNA" else 1, key="seq_hm_model", disabled=what == "% identity")
    if what == "% identity":
        M = seq.identity_matrix(aln)
        D = 100 - M
    else:
        M, sat = seq.distance_matrix(aln, model, kind)
        D = M
        if sat:
            st.warning(f"{len(sat)} pair(s) too divergent for {model} (saturated); they are shown as very distant.")
    order, _ = hm.cluster_order(D.to_numpy(), "euclidean", "average")
    names = [D.index[i] for i in order]
    Mo = M.loc[names, names]
    fig = px.imshow(Mo, text_auto=".1f" if what == "% identity" else ".3f",
                    color_continuous_scale="Viridis" if what == "% identity" else "Viridis_r", aspect="auto")
    fig.update_layout(title=("Pairwise identity (%)" if what == "% identity" else f"Pairwise distance ({model})")
                      + " — clustered order", height=200 + 30 * len(names))
    show_fig(fig, key="seq_hm_fig")
    download_df(Mo, "identity_matrix" if what == "% identity" else "distance_matrix")
    st.caption("Identity is calculated over the columns where both sequences have a residue. As a rough guide for "
               "16S rRNA: ≥ 98.7 % identity — same species likely; ≥ 94.5 % — same genus (Yarza et al. 2014); "
               "confirm with a tree and other evidence.")


def _tree_figure(root, title, show_support=True, labels=None, groups=None, min_support=0):
    from jilfema import seq
    pos = seq.layout(root)
    fig = go.Figure()
    xs, ys = [], []

    def walk(n):
        x, y = pos[id(n)]
        if n.children:
            cy = [pos[id(c)][1] for c in n.children]
            xs.extend([x, x, None])
            ys.extend([min(cy), max(cy), None])
            for c in n.children:
                cx, cyy = pos[id(c)]
                xs.extend([x, cx, None])
                ys.extend([cyy, cyy, None])
                walk(c)
    walk(root)
    fig.add_scatter(x=xs, y=ys, mode="lines", line=dict(color="#333", width=1.6), hoverinfo="skip", showlegend=False)
    lx = [pos[id(lf)][0] for lf in root.leaves()]
    ly = [pos[id(lf)][1] for lf in root.leaves()]
    names = [(labels or {}).get(lf.name, lf.name) for lf in root.leaves()]
    if groups:  # tips coloured by a group from the data table
        tips = root.leaves()
        levels = list(dict.fromkeys(str(groups[lf.name]) for lf in tips if lf.name in groups))
        for k, lev in enumerate(levels + ["(no group)"]):
            m = [i for i, lf in enumerate(tips) if str(groups.get(lf.name, "(no group)")) == lev]
            if m:
                fig.add_scatter(x=[lx[i] for i in m], y=[ly[i] for i in m], mode="markers+text", name=lev,
                                text=[f"  {names[i]}" for i in m], textposition="middle right",
                                textfont=dict(color=GROUP_COLORS[k % len(GROUP_COLORS)] if lev != "(no group)"
                                              else "#888"),
                                marker=dict(size=8, color=GROUP_COLORS[k % len(GROUP_COLORS)] if lev != "(no group)"
                                            else "#bbb"),
                                hovertext=[tips[i].name for i in m], hoverinfo="text")
    else:
        fig.add_scatter(x=lx, y=ly, mode="markers+text", text=[f"  {n}" for n in names], textposition="middle right",
                        marker=dict(size=6, color="#1f6f8b"), hovertext=[lf.name for lf in root.leaves()],
                        hoverinfo="text", showlegend=False)
    if show_support:
        sx, sy, st_ = [], [], []
        for _, n in seq.splits(root).items():
            if n.support is not None and n.support >= min_support:
                x, y = pos[id(n)]
                sx.append(x)
                sy.append(y)
                st_.append(f"{n.support:.0f}")
        fig.add_scatter(x=sx, y=sy, mode="text", text=st_, textposition="top left", textfont=dict(size=11,
                        color="#d1495b"), hoverinfo="skip", showlegend=False)
    span = max(lx) if lx else 1
    fig.add_scatter(x=[0, span * 0.1], y=[-0.8, -0.8], mode="lines+text", text=["", f"{span * 0.1:.3g}"],
                    textposition="top center", line=dict(color="#333", width=2), hoverinfo="skip", showlegend=False)
    fig.update_layout(title=title, height=160 + 34 * len(lx), xaxis=dict(visible=False, range=[-span * 0.02,
                      span * 1.6]), yaxis=dict(visible=False, autorange="reversed"), plot_bgcolor="white",
                      showlegend=bool(groups), legend=dict(title="Group"))
    return fig


def tree_page():
    from jilfema import seq
    if not _need_records(3) or not _need_alignment():
        return
    aln = S["seq_aln"]
    kind = seq.summary(aln)[1]
    c1, c2, c3, c4 = st.columns(4)
    method = c1.selectbox("Method", ["Neighbour-joining", "UPGMA", "Maximum likelihood (IQ-TREE)"],
                          key="seq_tr_method",
                          help="Neighbour-joining allows different rates in different lineages (usual choice). UPGMA "
                               "assumes a molecular clock. Maximum likelihood (IQ-TREE, if installed) is the "
                               "standard for publication trees.")
    if method.startswith("Maximum"):
        ml_tree(aln, kind, c2, c3, c4)
        return
    model = c2.selectbox("Distance model", seq.DNA_MODELS if kind == "DNA" else seq.PROTEIN_MODELS,
                         index=2 if kind == "DNA" else 1, key="seq_tr_model")
    reps = c3.selectbox("Bootstrap replicates", [0, 100, 500, 1000], index=1, key="seq_tr_reps")
    names = [r[0] for r in aln]
    root_how = c4.selectbox("Root", ["Midpoint", "Outgroup", "Unrooted (as computed)"], key="seq_tr_root",
                            disabled=method == "UPGMA")
    out = st.selectbox("Outgroup", names, index=len(names) - 1, key="seq_tr_out") if root_how == "Outgroup" and \
        method != "UPGMA" else None
    params = (tuple(names), len(aln[0][2]), method, model, reps, root_how, out)
    if st.button("🌳 Build the tree", type="primary", key="seq_tr_go") or S.get("seq_tree_result", (None,))[0] == params:
        if S.get("seq_tree_result", (None,))[0] != params:
            bar = st.progress(0.0, text="Bootstrap…") if reps else None
            if reps:
                tree, _ = seq.bootstrap(aln, method, model, kind, reps,
                                        progress=lambda f: bar.progress(f, text=f"Bootstrap… {int(100 * f)} %"))
                bar.empty()
            else:
                D, _ = seq.distance_matrix(aln, model, kind)
                tree = seq.neighbour_joining(D) if method.startswith("Neighbour") else seq.upgma(D)
            if method.startswith("Neighbour"):
                tree = seq.midpoint_root(tree) if root_how == "Midpoint" else (
                    seq.outgroup_root(tree, out) if root_how == "Outgroup" else tree)
            S["seq_tree_result"] = (params, tree)
        tree = S["seq_tree_result"][1]
        show_ids = st.checkbox("Show descriptions instead of IDs", False, key="seq_tr_desc")
        labels = {i: (d[len(i):].strip() or i) if d.startswith(i) else (d or i) for i, d, _ in aln} if show_ids else None
        fig = _tree_figure(tree, f"{method} tree ({model}" + (f", {reps} bootstrap replicates)" if reps else ")"),
                           bool(reps), labels)
        show_fig(fig, key="seq_tree_fig")
        nwk = seq.to_newick(tree)
        st.download_button("Download the tree (Newick: MEGA, iTOL, FigTree, R ape)", nwk, "tree.nwk", "text/plain",
                           key="seq_tr_dl")
        with st.expander("Newick text"):
            st.code(nwk, language=None)
        st.caption("Red numbers: bootstrap support (% of replicates with that group; ≥ 70 % is usually taken as "
                   "well supported). Scale bar: substitutions per site. For publication-grade trees of divergent "
                   "taxa, compare with a maximum-likelihood tree (e.g. IQ-TREE, RAxML).")


def ml_tree(aln, kind, c2, c3, c4):
    from jilfema import seq
    found = seq.iqtree_path(S.get("seq_iq_path") or None)
    if not found:
        st.info("Maximum-likelihood trees use **IQ-TREE** (free, open source; Minh et al. 2020), which JILFEMA runs "
                "as a separate program on this computer. Download it from **iqtree.org**, unpack it, and either put "
                "it on the system path or give the location of the program file below. JILFEMA does not include "
                "IQ-TREE (its GPL licence is separate). Neighbour-joining works without it.")
        if not IS_BROWSER:
            st.text_input("Location of iqtree2 / iqtree3 (e.g. C:\\Programs\\iqtree-2.3.6\\bin\\iqtree2.exe)",
                          key="seq_iq_path")
        return
    tool, path = found
    models = [m for m in seq.IQ_MODELS if m.startswith("Protein") == (kind != "DNA")] or list(seq.IQ_MODELS)
    model = c2.selectbox("Substitution model", models, key="seq_iq_model")
    ufb = c3.selectbox("Ultrafast bootstrap", [1000, 5000, 0], key="seq_iq_ufb",
                       help="UFBoot support ≥ 95 % is well supported (Hoang et al. 2018).")
    alrt = c4.selectbox("SH-aLRT test", [0, 1000], key="seq_iq_alrt", help="Shown as SH-aLRT/UFBoot; ≥ 80/95 is good.")
    names = [r[0] for r in aln]
    root_how = st.radio("Root", ["Midpoint", "Outgroup", "Unrooted (as computed)"], horizontal=True,
                        key="seq_iq_root")
    out = st.selectbox("Outgroup", names, index=len(names) - 1, key="seq_iq_out") if root_how == "Outgroup" else None
    st.caption(f"Using {tool} at {path}. ModelFinder tests many models and picks the best by BIC; this can take "
               "minutes for large alignments.")
    params = (tuple(names), len(aln[0][2]), model, ufb, alrt, root_how, out, path)
    if st.button("🌳 Build the ML tree", type="primary", key="seq_iq_go"):
        with st.spinner("IQ-TREE is running…"):
            try:
                tree, info, log = seq.run_iqtree(aln, tool, path, seq.IQ_MODELS[model], ufb, alrt,
                                                 outgroup=out if root_how == "Outgroup" else None)
            except Exception as e:  # noqa: BLE001
                st.error(str(e))
                return
        tree = seq.midpoint_root(tree) if root_how == "Midpoint" else (
            seq.outgroup_root(tree, out) if root_how == "Outgroup" else tree)
        S["seq_iq_result"] = (params, tree, info, log)
        from jilfema import activity
        activity.log("Maximum-likelihood tree", f"{tool}; " + "; ".join(f"{k} {v}" for k, v in info.items()))
    res = S.get("seq_iq_result")
    if not res or res[0] != params:
        return
    _, tree, info, log = res
    st.write(" · ".join(f"{k}: **{v}**" for k, v in info.items() if k != "Command"))
    fig = _tree_figure(tree, f"Maximum-likelihood tree ({info.get('Best-fit model (BIC)', info.get('Model', ''))}"
                       + (f", UFBoot {ufb}" if ufb else "") + ")", bool(ufb or alrt))
    show_fig(fig, key="seq_iq_fig")
    nwk = seq.to_newick(tree)
    st.download_button("Download the tree (Newick)", nwk, "ml_tree.nwk", "text/plain", key="seq_iq_dl")
    with st.expander("IQ-TREE log and command"):
        st.code(info.get("Command", ""), language=None)
        st.code(log[-6000:] or "(no log)", language=None)
    st.caption("Cite IQ-TREE (Minh et al. 2020, Mol. Biol. Evol. 37:1530), ModelFinder (Kalyaanamoorthy et al. 2017) "
               "and UFBoot (Hoang et al. 2018) when you use this tree.")


def identify_page():
    from jilfema import seq
    if not _need_records(1):
        return
    st.caption("Compares your sequences with a **reference set** that you provide (FASTA): your own strain "
               "collection, or a downloaded database, e.g. NCBI 16S RefSeq (public), SILVA (free for academic "
               "use) or PR2 for 18S. Each query is aligned with its most similar references; the table gives % "
               "identity over the overlap and the query coverage. This is offline: nothing is sent to NCBI.")
    c1, c2 = st.columns(2)
    up = c1.file_uploader("Reference sequences (FASTA)", type=["fasta", "fa", "fas", "fna", "txt", "gz"],
                          key="seq_ref_up")
    path = "" if IS_BROWSER else c2.text_input("…or path to a large reference FASTA on this computer",
                                               key="seq_ref_path")
    use_online = st.checkbox("Use downloaded online reference set", True, key="seq_use_online_refs") if S.get("seq_online_reference_fasta") else False
    top = c2.number_input("Hits per query", 1, 20, 5, key="seq_ref_top")
    if st.button("🔎 Identify", type="primary", key="seq_id_go"):
        try:
            import gzip
            reference_meta = []
            if up is not None:
                data = up.getvalue()
                data = gzip.decompress(data) if up.name.endswith(".gz") else data
            elif path.strip():
                p = path.strip().strip('"')
                with (gzip.open(p, "rb") if p.endswith(".gz") else open(p, "rb")) as fh:
                    data = fh.read()
            elif use_online:
                data = S["seq_online_reference_fasta"]
                reference_meta = S.get("seq_online_reference_metadata", [])
            else:
                raise ValueError("Give a reference FASTA or download an online reference set.")
            refs = seq.parse(data)
            kind = seq.summary(_records())[1]
            bar = st.progress(0.0, text="Comparing…")
            S["seq_ident"] = seq.identify(_records(), refs, kind, int(top),
                                          progress=lambda f: bar.progress(f, text="Comparing…"))
            if reference_meta and not S["seq_ident"].empty:
                by_id = {r['Accession']: r for r in reference_meta}
                for source, target in [('Source URL', 'Source URL'), ('Accessed (UTC)', 'Accessed (UTC)'),
                                       ('Reference', 'Source reference')]:
                    S['seq_ident'][target] = S['seq_ident']['Reference'].map(lambda v: by_id.get(v, {}).get(source, ''))
            S["seq_ident_n"] = len(refs)
            bar.empty()
        except Exception as e:  # noqa: BLE001
            st.error(f"Could not compare: {e}")
    res = S.get("seq_ident")
    if res is not None and len(res):
        st.write(f"Compared with {S.get('seq_ident_n', 0):,} reference sequences.")
        st.dataframe(res.style.format({"Identity %": "{:.2f}", "Query coverage %": "{:.1f}"}), hide_index=True)
        download_df(res, "sequence_identification")
        st.caption("Rough 16S rRNA guide (Yarza et al. 2014): ≥ 98.7 % species, ≥ 94.5 % genus, ≥ 86.5 % family. "
                   "Short or partial sequences and low coverage weaken the identification.")


def tree_file_page(df):
    from jilfema import seq
    st.caption("Draws a tree made in another program, such as IQ-TREE or RAxML-NG (maximum likelihood), MEGA, "
               "FigTree, BEAST or MrBayes, read with Biopython's Bio.Phylo. Support values in the file (bootstrap, "
               "UFBoot, posterior) are shown; tips can be coloured by a column of the data table.")
    c1, c2 = st.columns([2, 1])
    up = c1.file_uploader("Tree file", type=[e.lstrip(".") for e in seq.TREE_FORMATS], key="seq_tf_up")
    txt = c1.text_area("…or paste a Newick tree", key="seq_tf_txt", height=80,
                       placeholder="((A:0.1,B:0.2)95:0.05,C:0.3);")
    ext = ("." + up.name.rsplit(".", 1)[-1].lower()) if up is not None and "." in up.name else ".nwk"
    fmts = ["newick", "nexus", "phyloxml"]
    fmt = c2.selectbox("Format", fmts, index=fmts.index(seq.TREE_FORMATS.get(ext, "newick")), key="seq_tf_fmt")
    data = up.getvalue() if up is not None else txt.strip()
    if not data:
        if st.button("Try with the example tree", key="seq_tf_ex"):
            S["seq_tf_txt"] = seq.TRUE_TREE
            st.rerun()
        return
    try:
        tree = seq.read_tree(data, fmt)
    except Exception as e:  # noqa: BLE001
        st.error(f"Could not read the tree: {e}")
        return
    names = tree.leaf_names()
    c1, c2, c3 = st.columns(3)
    root_how = c1.selectbox("Root", ["As in the file", "Midpoint", "Outgroup"], key="seq_tf_root")
    out = c1.selectbox("Outgroup", names, index=len(names) - 1, key="seq_tf_out") if root_how == "Outgroup" else None
    has_sup = any(n.support is not None for n in seq.splits(tree).values())
    show = c2.checkbox("Show support values", has_sup, key="seq_tf_sup", disabled=not has_sup)
    min_sup = c2.slider("Hide support below", 0, 100, 0, key="seq_tf_min", disabled=not show)
    groups = None
    if df is not None and not df.empty:
        cols = [c for c in df.columns if df[c].dtype == object or df[c].nunique() <= 20]
        if cols:
            idc = c3.selectbox("Tip names in column", ["(none)"] + cols, key="seq_tf_idcol")
            grc = c3.selectbox("Colour tips by", ["(none)"] + cols, key="seq_tf_grcol", disabled=idc == "(none)")
            if idc != "(none)" and grc != "(none)":
                groups = dict(zip(df[idc].astype(str).str.replace(" ", "_"), df[grc]))
                groups.update(dict(zip(df[idc].astype(str), df[grc])))
                n_hit = sum(nm in groups for nm in names)
                st.caption(f"{n_hit} of {len(names)} tips found in the data table.")
    if root_how == "Midpoint":
        tree = seq.midpoint_root(tree)
    elif root_how == "Outgroup":
        tree = seq.outgroup_root(tree, out)
    fig = _tree_figure(tree, f"Tree ({len(names)} tips)", show, None, groups, min_sup)
    show_fig(fig, key="seq_tf_fig")
    st.download_button("Download the tree (Newick)", seq.to_newick(tree), "tree_rerooted.nwk", "text/plain",
                       key="seq_tf_dl")


def diversity_page(df):
    from jilfema import diversity as dv
    if df is None or df.empty or len(numeric_cols(df)) < 2:
        st.info("Load a count table in the sidebar: one row per sample, one column per taxon (OTU/ASV, species), "
                "plus optional columns for sample name and group. Example: *Microbial community (ASV counts, 3 "
                "habitats)*.")
        return
    num = numeric_cols(df)
    other = [c for c in df.columns if c not in num]
    c1, c2, c3 = st.columns(3)
    label = c1.selectbox("Sample names", ["(row number)"] + other, key="div_label")
    group = c2.selectbox("Groups (optional)", ["(none)"] + other, key="div_group")
    taxa = c3.multiselect("Taxa (count columns)", num, default=num, key="div_taxa")
    if len(taxa) < 2:
        return
    X = df[taxa].copy()
    X.index = df.index.astype(str) if label == "(row number)" else df[label].astype(str)
    if (X < 0).any().any():
        st.error("Counts must not be negative.")
        return
    keep = X.notna().all(axis=1) & (X.sum(axis=1) > 0)
    if (~keep).sum():
        st.caption(f"ℹ️ {(~keep).sum()} sample(s) with empty cells or no reads left out.")
    X = X[keep]
    g = df.loc[keep.values, group].astype(str).to_numpy() if group != "(none)" else None
    non_int = not np.allclose(X.to_numpy(), np.round(X.to_numpy()))
    if non_int:
        st.caption("ℹ️ The values are not whole numbers (relative abundances?). Chao1, Good's coverage and rarefaction "
                   "need raw counts.")
    tab1, tab2, tab3 = st.tabs(["Alpha diversity", "Rarefaction", "Beta diversity (PCoA, PERMANOVA)"])
    with tab1:
        depth_opt = st.checkbox("Rarefy to the smallest library first", False, key="div_rar",
                                disabled=non_int, help="Subsamples every sample to the same number of reads, "
                                "so richness is not driven by sequencing depth (random, fixed seed).")
        Xa = dv.rarefy(X, int(X.sum(axis=1).min())) if depth_opt and not non_int else X
        A = dv.alpha(Xa)
        st.dataframe(A.style.format("{:.4g}"))
        download_df(A.reset_index(names="Sample"), "alpha_diversity")
        if g is not None:
            idx = st.selectbox("Index to compare", [c for c in dv.ALPHA if c != "Reads"], index=2, key="div_idx")
            gg = pd.Series(g, index=X.index).loc[A.index]
            fig = px.box(A.assign(Group=gg.values), x="Group", y=idx, points="all", color="Group",
                         color_discrete_sequence=GROUP_COLORS, title=f"{idx} by group")
            show_fig(fig, key="div_box")
            T = dv.group_tests(A, gg.values)
            st.dataframe(T.style.format({"Kruskal-Wallis H": "{:.3f}", "p-value": "{:.4g}"}), hide_index=True)
        st.caption("Shannon uses natural logarithms; Simpson is 1 − Σp²; Chao1 is bias-corrected; Good's coverage "
                   "= 1 − singletons/reads. Richness depends on sequencing depth: compare samples after rarefying, "
                   "or check the rarefaction curves.")
    with tab2:
        if non_int:
            st.info("Rarefaction needs raw counts.")
        else:
            depths = np.unique(np.linspace(1, X.sum(axis=1).max(), 40).astype(int))
            fig = go.Figure()
            levels = list(dict.fromkeys(g)) if g is not None else []
            for k, (name, row) in enumerate(X.iterrows()):
                col = GROUP_COLORS[levels.index(g[k]) % len(GROUP_COLORS)] if g is not None else None
                y = dv.rarefaction_curve(row, depths)
                fig.add_scatter(x=depths, y=y, mode="lines", name=str(name), line=dict(color=col),
                                legendgroup=g[k] if g is not None else None)
            fig.add_vline(x=X.sum(axis=1).min(), line_dash="dot", annotation_text="smallest library")
            fig.update_layout(title="Rarefaction curves (expected taxa)", xaxis_title="Reads",
                              yaxis_title="Taxa", height=480)
            show_fig(fig, key="div_rare")
            st.caption("Exact expected richness of random subsamples (Hurlbert 1971; as vegan::rarefy). Curves "
                       "that level off mean the sequencing depth was sufficient.")
    with tab3:
        c1, c2 = st.columns(2)
        metric = c1.selectbox("Distance", dv.BETA, key="div_metric")
        perms = c2.selectbox("Permutations", [199, 999, 4999], index=1, key="div_perms")
        Xb = X.div(X.sum(axis=1), axis=0) if metric == "Euclidean" else X
        D = dv.beta(Xb, metric)
        coords, prop = dv.pcoa(D, 3)
        lab = {c: f"{c} ({100 * prop[c]:.1f} %)" for c in coords.columns}
        pc = coords.assign(Group=g if g is not None else "all", Sample=coords.index)
        fig = px.scatter(pc, x="PC1", y="PC2", color="Group" if g is not None else None, hover_name="Sample",
                         color_discrete_sequence=GROUP_COLORS, labels=lab, title=f"PCoA ({metric})")
        fig.update_traces(marker=dict(size=10))
        show_fig(fig, key="div_pcoa")
        if g is not None:
            try:
                r = dv.permanova(D, g, int(perms))
                disp, _ = dv.permdisp(D, g)
                st.markdown(f"**PERMANOVA:** pseudo-F = {r['pseudo-F']:.3f}, R² = {r['R²']:.3f}, "
                            f"p = {r['p-value']:.4g} ({r['permutations']} permutations).  \n"
                            f"**Dispersion (PERMDISP):** F = {disp['F']:.3f}, p = {disp['p-value']:.4g}.")
                st.caption("PERMANOVA tests whether the groups differ in composition; R² is the share of variation "
                           "explained by the grouping. If PERMDISP is also significant, part of the difference may "
                           "be a difference in spread rather than in position.")
            except ValueError as e:
                st.warning(str(e))
        with st.expander("Distance matrix"):
            st.dataframe(D.style.format("{:.3f}"))
            download_df(D.reset_index(names="Sample"), f"distances_{metric.split(' ')[0]}")
        st.caption("Bray-Curtis (abundance) and Jaccard (presence/absence) are the usual ecological distances; "
                   "Aitchison (Euclidean on CLR) treats the data as compositional. Methods as in scikit-bio and "
                   "vegan (Anderson 2001; 2006).")


def table_heatmap_page(df):
    if df is None or df.empty or len(numeric_cols(df)) < 2:
        st.info("Load a data table in the sidebar: samples × features (e.g. OTU/ASV counts, gene expression, metabolite "
                "intensities, or concentrations).")
        return
    num = numeric_cols(df)
    other = [c for c in df.columns if c not in num]
    c1, c2, c3 = st.columns(3)
    label = c1.selectbox("Sample names", ["(row number)"] + other, key="thm_label")
    feats = c2.multiselect("Features (columns)", num, default=num, key="thm_feats")
    orient = c3.radio("Show samples as", ["Rows", "Columns"], horizontal=True, key="thm_orient")
    if len(feats) < 2:
        return
    c1, c2, c3, c4 = st.columns(4)
    tr = c1.selectbox("Transformation", hm.TRANSFORMS, index=1, key="thm_tr")
    topn = c2.number_input("Most variable features", 2, max(2, len(feats)), min(50, len(feats)), key="thm_top")
    metric = c3.selectbox("Distance", list(hm.METRICS), key="thm_metric")
    link = c4.selectbox("Linkage", hm.LINKAGES, key="thm_link")
    c1, c2, c3 = st.columns(3)
    rc = c1.checkbox("Cluster samples", True, key="thm_rc")
    cc = c2.checkbox("Cluster features", True, key="thm_cc")
    cs = c3.selectbox("Colours", ["Viridis", "RdBu_r", "Magma", "YlGnBu", "Blues"], key="thm_cs")
    X = df[feats].copy()
    X.index = df.index.astype(str) if label == "(row number)" else df[label].astype(str)
    n_gap = int(X.isna().any(axis=1).sum())
    if n_gap:
        st.caption(f"ℹ️ {n_gap} sample(s) with empty cells left out.")
        X = X.dropna()
    T = hm.top_variable(hm.transform(X, tr), int(topn))
    M = T if orient == "Rows" else T.T
    rcl, ccl = (rc, cc) if orient == "Rows" else (cc, rc)
    fig, rows, cols = hm.figure(M, rcl, ccl, hm.METRICS[metric], link, cs, f"Heat map ({tr})",
                                zmid=0 if tr.startswith(("z-score", "Centred")) else None)
    show_fig(fig, key="thm_fig")
    download_df(M.loc[rows if orient == "Rows" else M.index, :], "heatmap_values")
    st.caption("z-score and CLR are centred (blue below, red above the mean with RdBu colours). For counts (OTU/ASV) "
               "use relative abundance or CLR; for intensities log10(x + 1). Ward linkage needs Euclidean distance.")


def render(df):
    st.header("Sequences & phylogeny")
    fn = function_picker("Function", FUNCTIONS, "seq_function", GUIDE)
    from jilfema.reference_sites import panel as reference_panel
    reference_panel('biology','genomics_reference_sites')
    st.divider()
    if S.get("seq_source_metadata"):
        with st.expander("Active sequence source records and references"):
            download_df(pd.DataFrame(S["seq_source_metadata"]), "sequence_source_references", key="seq_sources_dl")
    if fn == "🗺️ Heat map of a data table":
        table_heatmap_page(df)
        return
    if fn.startswith("🧮"):
        diversity_page(df)
        return
    if fn == "🌐 Find sequences online (NCBI)":
        from jilfema.modules.biology_online import sequences_page
        sequences_page()
        return
    if fn == "🌐 Phenotype & observed effects":
        from jilfema.modules.biology_online import phenotype_page
        phenotype_page()
        return
    if not _bio_ok():
        return
    {"📂 Sequences (load & check)": load_page, "🧩 Alignment": alignment_page,
     "🔥 Identity / distance heat map": heatmap_page, "🌳 Phylogenetic tree": tree_page,
     "🔎 Identify sequences (reference set)": identify_page}.get(fn, lambda: tree_file_page(df))()
