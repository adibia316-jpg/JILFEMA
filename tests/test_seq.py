"""Checks of the sequence and phylogeny tools. Run with:  python tests/test_seq.py"""

import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from jilfema import diversity as V  # noqa: E402
from jilfema import heatmap as H  # noqa: E402
from jilfema import seq as S  # noqa: E402

try:
    import Bio  # noqa: F401
    HAVE_BIO = True
except ImportError:
    HAVE_BIO = False


def test_nj_textbook_example():
    """Additive 5-taxon matrix (Saitou & Nei procedure): NJ returns the exact tree (a 2, b 3, c 4, d 2, e 1)."""
    n = list("abcde")
    M = np.array([[0, 5, 9, 9, 8], [5, 0, 10, 10, 9], [9, 10, 0, 8, 7], [9, 10, 8, 0, 3], [8, 9, 7, 3, 0]], float)
    t = S.neighbour_joining(pd.DataFrame(M, index=n, columns=n))
    pdist = S.leaf_distances(t)
    assert all(abs(pdist[a][b] - M[i, j]) < 1e-9 for i, a in enumerate(n) for j, b in enumerate(n))
    assert {lf.name: round(lf.length, 9) for lf in t.leaves()} == {"a": 2, "b": 3, "c": 4, "d": 2, "e": 1}


def test_upgma_is_ultrametric():
    n = list("abcd")
    M = np.array([[0, 2, 6, 10], [2, 0, 6, 10], [6, 6, 0, 10], [10, 10, 10, 0]], float)
    t = S.upgma(pd.DataFrame(M, index=n, columns=n))
    pdist = S.leaf_distances(t)
    assert abs(pdist["a"]["b"] - 2) < 1e-9 and abs(pdist["a"]["c"] - 6) < 1e-9 and abs(pdist["c"]["d"] - 10) < 1e-9


def test_distance_formulas():
    """Two aligned sequences with 10 transitions and 5 transversions in 100 sites."""
    a = "A" * 100
    b = "G" * 10 + "C" * 5 + "A" * 85
    aln = [("x", "", a), ("y", "", b)]
    p, ts, tv = 0.15, 0.10, 0.05
    D = {m: S.distance_matrix(aln, m)[0].iloc[0, 1] for m in S.DNA_MODELS}
    assert np.isclose(D["p-distance"], p)
    assert np.isclose(D["Jukes-Cantor (JC69)"], -0.75 * np.log(1 - 4 * p / 3))
    assert np.isclose(D["Kimura 2-parameter (K2P)"], -0.5 * np.log(1 - 2 * ts - tv) - 0.25 * np.log(1 - 2 * tv))


def test_true_tree_recovered_from_simulated_sequences():
    if not HAVE_BIO:
        print("skipped (Biopython not installed)")
        return
    true = set(S.splits(S.parse_newick_simple(S.TRUE_TREE)))
    for seed in range(5):
        aln = S.center_star(S.simulate(seed=seed))
        D, _ = S.distance_matrix(aln)
        assert set(S.splits(S.neighbour_joining(D))) == true, seed
    tree, sup = S.bootstrap(S.center_star(S.simulate()), reps=50)
    assert min(sup.values()) >= 90


def test_rooting_keeps_distances_and_support():
    if not HAVE_BIO:
        return
    aln = S.center_star(S.simulate())
    tree, _ = S.bootstrap(aln, reps=20)
    for r in (S.midpoint_root(tree), S.outgroup_root(tree, "G")):
        a, b = S.leaf_distances(r), S.leaf_distances(tree)
        assert all(abs(a[x][y] - b[x][y]) < 1e-9 for x in a for y in a)
        assert sorted(sorted(c.leaf_names()) for c in r.children)[1] == ["G"] or \
            ["G"] in [sorted(c.leaf_names()) for c in r.children]
        assert all(n.support is not None for n in S.splits(r).values())
    assert S.to_newick(S.outgroup_root(tree, "G")).endswith(";")


def test_identification_finds_the_source():
    if not HAVE_BIO:
        return
    recs = S.simulate()
    q = [("q", "", recs[3][2][150:800])]
    hit = S.identify(q, recs, top=1).iloc[0]
    assert hit["Reference"] == recs[3][0] and hit["Identity %"] == 100


def test_heatmap_clusters_groups():
    rng = np.random.default_rng(1)
    X = pd.DataFrame(rng.poisson(5, (12, 20)), index=[f"S{i}" for i in range(12)]).astype(float)
    X.iloc[:6, :5] += 40
    X.iloc[6:, 5:10] += 40
    _, rows, _ = H.figure(H.transform(X, "Centred log-ratio (CLR, compositional)"), method="ward")
    assert set(rows[:6]) in ({f"S{i}" for i in range(6)}, {f"S{i}" for i in range(6, 12)})
    assert np.allclose(H.transform(X, "Relative abundance (% of each sample)").sum(axis=1), 100)


def test_nj_matches_biopython_and_upgma_matches_scipy():
    """NJ equals Bio.Phylo's neighbour joining; UPGMA equals scipy average linkage (true UPGMA). Biopython's own
    upgma() does not weight by cluster size, so it is not used as the reference."""
    if not HAVE_BIO:
        return
    from Bio.Phylo.TreeConstruction import DistanceMatrix, DistanceTreeConstructor
    from scipy.cluster.hierarchy import cophenet, linkage
    from scipy.spatial.distance import squareform
    for seed in range(3):
        D, _ = S.distance_matrix(S.center_star(S.simulate(seed=seed, length=600)))
        n = list(D.index)
        bt = DistanceTreeConstructor().nj(DistanceMatrix(n, [[float(D.iloc[i, j]) for j in range(i + 1)]
                                                              for i in range(len(n))]))
        mine = S.leaf_distances(S.neighbour_joining(D))
        assert max(abs(bt.distance(a, b) - mine[a][b]) for a in n for b in n if a != b) < 1e-9
        coph = squareform(cophenet(linkage(squareform(D.to_numpy(), checks=False), "average")))
        up = S.leaf_distances(S.upgma(D))
        assert max(abs(up[a][b] - coph[i, j]) for i, a in enumerate(n) for j, b in enumerate(n) if a != b) < 1e-9


def test_tree_file_reading():
    if not HAVE_BIO:
        return
    t = S.read_tree("((A:0.1,B:0.2)95:0.05,(C:0.1,D:0.1)80.5/72:0.03,E:0.4);")
    assert sorted(t.leaf_names()) == list("ABCDE")
    assert sorted(n.support for n in S.splits(t).values() if n.support is not None) == [72, 95]
    t = S.read_tree("((A:0.1,B:0.2)0.98:0.05,(C:0.3,D:0.1)0.98:0.02);")  # posterior probability shown as %
    assert [round(n.support) for n in S.splits(t).values() if n.support is not None] == [98]
    nex = "#NEXUS\nbegin trees;\n tree t1 = ((A:1,B:2):1,C:3);\nend;\n"
    assert sorted(S.read_tree(nex, "nexus").leaf_names()) == list("ABC")


# Reference values from scikit-bio 0.7.4 for this table
_X = np.array([[10, 0, 3, 1, 1, 2], [4, 5, 0, 2, 1, 1], [0, 8, 6, 1, 0, 3], [12, 1, 2, 0, 2, 2], [1, 9, 5, 2, 1, 0],
               [2, 7, 7, 1, 0, 2]])
_SKBIO = {"Chao1": [5.5, 5.5, 4.0, 5.0, 5.5, 5.0],
          "Shannon (ln)": [1.2033320407, 1.4127446369, 1.1858203126, 1.1561356696, 1.267677029, 1.3646847261],
          "Simpson (1 − D)": [0.6020761246, 0.7218934911, 0.6604938272, 0.5650969529, 0.6543209877, 0.703601108],
          "Pielou evenness": [0.7476722348, 0.8777875965, 0.8553885422, 0.7183474806, 0.7876520239, 0.847926295],
          "Good's coverage": [0.8823529412, 0.8461538462, 0.9444444444, 0.9473684211, 0.8888888889, 0.9473684211]}


def test_diversity_matches_scikit_bio():
    X = pd.DataFrame(_X, index=list("abcdef"))
    A = V.alpha(X)
    for k, ref in _SKBIO.items():
        assert np.allclose(A[k], ref, atol=1e-9), k
    D = V.beta(X, "Bray-Curtis")
    assert np.allclose(D.iloc[0], [0.0, 0.5333333333, 0.6571428571, 0.1666666667, 0.6571428571, 0.5555555556])
    assert np.allclose(V.pcoa(D)[1].iloc[:2], [0.75329884, 0.20038959], atol=1e-7)
    assert np.isclose(V.permanova(D, list("xyyxyy"), 99)["pseudo-F"], 8.730766785739526)


def test_rarefaction_and_dispersion():
    c = np.array([5, 3, 1, 1])
    # expected taxa in 2 reads drawn from 10: 4 − Σ C(10 − c_i, 2)/C(10, 2)
    exp = 4 - sum(np.prod([(10 - ci - k) / (10 - k) for k in range(2)]) for ci in c)
    assert np.isclose(V.rarefaction_curve(c, [2])[0], exp)
    assert np.isclose(V.rarefaction_curve(c, [10])[0], 4)
    # Euclidean distances: distances to the centroid in PCoA space equal those in the original space
    rng = np.random.default_rng(0)
    Y = rng.normal(size=(12, 4))
    g = np.repeat(["a", "b", "c"], 4)
    _, d = V.permdisp(pd.DataFrame(V.squareform(V.pdist(Y))), g)
    ref = np.concatenate([np.linalg.norm(Y[g == k] - Y[g == k].mean(axis=0), axis=1) for k in "abc"])
    assert np.allclose(d.to_numpy(), ref)
    R = V.rarefy(pd.DataFrame(_X), 10)
    assert (R.sum(axis=1) == 10).all() and len(R) == 6


FAKE_IQTREE = """#!/usr/bin/env python3
import sys, re
a = sys.argv[1:]
assert a[a.index("-s") + 1] == "aln.fasta" and a[a.index("--prefix") + 1] == "run"
n = re.findall(r"^>(\\S+)", open("aln.fasta").read(), re.M)
open("run.treefile", "w").write(f"((({n[0]}:0.02,{n[1]}:0.03)90/100:0.04,{n[2]}:0.05)85/97:0.03,{n[3]}:0.2);")
open("run.iqtree", "w").write("Best-fit model according to BIC: HKY+F+G4\\nLog-likelihood of the tree: -99.5\\n")
open("run.log", "w").write("ok")
"""


def test_iqtree_runner_with_stand_in_program():
    """The IQ-TREE connection (options, safe names, reading the tree, model and support) with a stand-in program
    that behaves like IQ-TREE 2; the real program is not part of JILFEMA."""
    if not HAVE_BIO or os.name == "nt":
        return
    import stat
    import tempfile
    path = os.path.join(tempfile.mkdtemp(), "iqtree2")
    with open(path, "w") as fh:
        fh.write(FAKE_IQTREE)
    os.chmod(path, os.stat(path).st_mode | stat.S_IEXEC)
    recs = [("strain A (lake)", "", "ACGT"), ("B", "", "ACGA"), ("C", "", "ACTA"), ("D", "", "TCTA")]
    assert S.iqtree_path(path) == ("iqtree2", path)
    tree, info, _ = S.run_iqtree(recs, "iqtree2", path, alrt=1000)
    assert sorted(tree.leaf_names()) == sorted(r[0] for r in recs)
    assert info["Best-fit model (BIC)"] == "HKY+F+G4"
    assert sorted(n.support for n in S.splits(tree).values() if n.support is not None) == [100.0]


if __name__ == "__main__":
    for name, fn in list(globals().items()):
        if name.startswith("test_"):
            fn()
            print("passed:", name)
