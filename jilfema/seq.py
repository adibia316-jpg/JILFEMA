"""Sequences and phylogenetics: reading FASTA/GenBank, sequence QC, multiple alignment, evolutionary distances,
neighbour-joining and UPGMA trees with bootstrap support, identification against a reference set.

Methods (all standard and citable):
- Pairwise alignment: Biopython PairwiseAligner (Needleman-Wunsch/Gotoh, affine gaps; end gaps free so partial
  sequences align correctly). Cock et al. 2009, Bioinformatics 25:1422.
- Multiple alignment: center-star (Gusfield 1993, Bull. Math. Biol. 55:141) — every sequence is aligned to the most
  central one and the gaps are merged. Good for related sequences (e.g. 16S/18S rRNA of one genus or family); for
  divergent sets use MAFFT/MUSCLE/Clustal Omega if installed, or load an alignment made elsewhere.
- Distances: p-distance, Jukes-Cantor (1969), Kimura 2-parameter (1980) for DNA; p and Poisson for protein;
  gaps and ambiguous bases are left out pair by pair (pairwise deletion).
- Trees: neighbour-joining (Saitou & Nei 1987, Mol. Biol. Evol. 4:406; Studier & Keppler 1988) and UPGMA; midpoint
  or outgroup rooting; bootstrap by resampling alignment columns (Felsenstein 1985, Evolution 39:783).
"""

import io
import itertools
import math

import numpy as np
import pandas as pd

DNA = set("ACGTUN-RYSWKMBDHV.?")
UNAMBIG = "ACGT"
PURINES, PYRIMIDINES = set("AG"), set("CT")


# ---------------------------------------------------------------- reading

def parse(text, fmt="auto"):
    """Records [(id, description, sequence)] from FASTA or GenBank text."""
    from Bio import SeqIO
    if isinstance(text, bytes):
        text = text.decode("utf-8", "replace")
    t = text.lstrip()
    if fmt == "auto":
        fmt = "genbank" if t.startswith("LOCUS") else "fasta"
    recs = []
    for r in SeqIO.parse(io.StringIO(text), fmt):
        s = str(r.seq).upper().replace("U", "T") if seq_type(str(r.seq)) == "DNA" else str(r.seq).upper()
        recs.append((r.id, r.description, s))
    if not recs and fmt == "fasta" and t and not t.startswith(">"):
        # plain sequences, one per line
        recs = [(f"seq{i + 1}", "", line.strip().upper()) for i, line in enumerate(t.splitlines()) if line.strip()]
    ids = [r[0] for r in recs]
    if len(set(ids)) != len(ids):  # make names unique
        seen = {}
        out = []
        for i, d, s in recs:
            seen[i] = seen.get(i, 0) + 1
            out.append((i if seen[i] == 1 else f"{i}_{seen[i]}", d, s))
        recs = out
    return recs


def seq_type(s):
    s = s.upper().replace("-", "")
    if not s:
        return "DNA"
    return "DNA" if sum(ch in DNA for ch in s) / len(s) > 0.9 else "protein"


def to_fasta(records, width=70):
    out = []
    for i, d, s in records:
        out.append(f">{i}" + (f" {d}" if d and d != i and not d.startswith(i + " ") else (f" {d[len(i) + 1:]}" if d.startswith(i + " ") else "")))
        out += [s[k:k + width] for k in range(0, len(s), width)]
    return "\n".join(out) + "\n"


def summary(records):
    """One row per sequence: length, GC %, ambiguous/unknown bases, gaps and flags."""
    kind = seq_type("".join(s for _, _, s in records[:50]))
    lens = np.array([len(s.replace("-", "")) for _, _, s in records])
    med = np.median(lens) if len(lens) else 0
    seen = {}
    rows = []
    for (i, d, s), n in zip(records, lens):
        core = s.replace("-", "")
        row = {"ID": i, "Description": d[len(i):].strip() if d.startswith(i) else d, "Length": int(n)}
        if kind == "DNA":
            acgt = sum(core.count(b) for b in UNAMBIG)
            row["GC %"] = 100 * (core.count("G") + core.count("C")) / acgt if acgt else np.nan
            row["Ambiguous (N, R, Y…) %"] = 100 * (len(core) - acgt) / len(core) if core else np.nan
        else:
            row["Unknown (X) %"] = 100 * core.count("X") / len(core) if core else np.nan
        flags = []
        if med and n < 0.5 * med:
            flags.append("much shorter than the others")
        amb = row.get("Ambiguous (N, R, Y…) %", row.get("Unknown (X) %", 0))
        if amb and amb > 5:
            flags.append(f"{amb:.0f} % ambiguous")
        if core in seen:
            flags.append(f"identical to {seen[core]}")
        seen.setdefault(core, i)
        row["Flags"] = "; ".join(flags)
        rows.append(row)
    return pd.DataFrame(rows), kind


# ---------------------------------------------------------------- pairwise alignment

def aligner(kind="DNA"):
    from Bio import Align
    a = Align.PairwiseAligner()
    a.mode = "global"
    if kind == "DNA":
        a.match_score, a.mismatch_score = 2, -3
        a.open_gap_score, a.extend_gap_score = -5, -2
    else:
        from Bio.Align import substitution_matrices
        a.substitution_matrix = substitution_matrices.load("BLOSUM62")
        a.open_gap_score, a.extend_gap_score = -10, -0.5
    # free end gaps: partial sequences (different primers, lengths) are aligned on their overlap
    try:  # Biopython >= 1.86 names
        a.end_insertion_score = 0.0
        a.end_deletion_score = 0.0
    except AttributeError:
        a.target_end_gap_score = 0.0
        a.query_end_gap_score = 0.0
    return a


def align_pair(a, b, al):
    """Gapped strings of the best global alignment of a and b."""
    aln = al.align(a, b)[0]
    return aln[0], aln[1]


def identity(ga, gb):
    """% identity over the overlap (columns where both have a residue) and the overlap length."""
    both = [(x, y) for x, y in zip(ga, gb) if x != "-" and y != "-"]
    if not both:
        return 0.0, 0
    return 100 * sum(x == y for x, y in both) / len(both), len(both)


# ---------------------------------------------------------------- multiple alignment (center-star)

def kmer_profile(s, k):
    return {s[i:i + k] for i in range(len(s) - k + 1)}


def kmer_distance(a, b, k):
    A, B = kmer_profile(a, k), kmer_profile(b, k)
    return 1 - len(A & B) / max(1, min(len(A), len(B)))


def center_star(records, kind=None, progress=None):
    """Multiple alignment by the center-star method. Returns [(id, description, gapped sequence)]."""
    kind = kind or seq_type(records[0][2])
    seqs = [s.replace("-", "") for _, _, s in records]
    n = len(seqs)
    if n == 1:
        return list(records)
    k = 8 if kind == "DNA" else 3
    prof = [kmer_profile(s, k) for s in seqs]
    sums = [sum(1 - len(prof[i] & prof[j]) / max(1, min(len(prof[i]), len(prof[j]))) for j in range(n) if j != i)
            for i in range(n)]
    c = int(np.argmin(sums))
    center = seqs[c]
    L = len(center)
    al = aligner(kind)
    ins_max = [0] * (L + 1)
    pieces = []
    for j, s in enumerate(seqs):
        if progress:
            progress((j + 1) / n)
        if j == c:
            pieces.append(None)
            continue
        gc, gs = align_pair(center, s, al)
        pos, ins, aligned_to = 0, {}, [None] * L
        block = []
        for x, y in zip(gc, gs):
            if x == "-":
                block.append(y)
            else:
                if block:
                    ins[pos] = "".join(block)
                    ins_max[pos] = max(ins_max[pos], len(block))
                    block = []
                aligned_to[pos] = y
                pos += 1
        if block:
            ins[pos] = "".join(block)
            ins_max[pos] = max(ins_max[pos], len(block))
        pieces.append((ins, aligned_to))
    out = []
    for j, (rid, d, _) in enumerate(records):
        row = []
        if j == c:
            for i in range(L + 1):
                row.append("-" * ins_max[i])
                if i < L:
                    row.append(center[i])
        else:
            ins, aligned_to = pieces[j]
            for i in range(L + 1):
                blk = ins.get(i, "")
                row.append(blk + "-" * (ins_max[i] - len(blk)))
                if i < L:
                    row.append(aligned_to[i])
        out.append((rid, d, "".join(row)))
    return out


def external_aligner():
    """Name and path of an installed MAFFT, MUSCLE or Clustal Omega, or None."""
    import shutil
    for name in ("mafft", "muscle", "clustalo"):
        p = shutil.which(name)
        if p:
            return name, p
    return None


def align_external(records, tool, path, timeout=1800):
    """Run MAFFT / MUSCLE / Clustal Omega (arguments as a list, no shell). Returns aligned records."""
    import os
    import subprocess
    import tempfile
    d = tempfile.mkdtemp()
    src, dst = os.path.join(d, "in.fasta"), os.path.join(d, "out.fasta")
    with open(src, "w") as fh:
        fh.write(to_fasta([(i, "", s.replace("-", "")) for i, _, s in records]))
    if tool == "mafft":
        with open(dst, "w") as out:
            subprocess.run([path, "--auto", "--quiet", src], stdout=out, check=True, timeout=timeout)
    elif tool == "muscle":
        try:
            subprocess.run([path, "-align", src, "-output", dst], check=True, timeout=timeout,
                           capture_output=True)
        except subprocess.CalledProcessError:  # MUSCLE 3 syntax
            subprocess.run([path, "-in", src, "-out", dst], check=True, timeout=timeout, capture_output=True)
    else:
        subprocess.run([path, "-i", src, "-o", dst, "--force"], check=True, timeout=timeout, capture_output=True)
    with open(dst) as fh:
        aligned = {i: s for i, _, s in parse(fh.read())}
    return [(i, d_, aligned.get(i, s)) for i, d_, s in records]


# ---------------------------------------------------------------- maximum likelihood (IQ-TREE)
IQ_MODELS = {"Best model chosen automatically (ModelFinder)": "MFP", "GTR+F+G4": "GTR+F+G4", "HKY+F+G4": "HKY+F+G4",
             "K2P+G4": "K2P+G4", "JC": "JC", "Protein: best model (ModelFinder)": "MFP", "Protein: LG+G4": "LG+G4",
             "Protein: WAG+G4": "WAG+G4"}


def iqtree_path(extra=None):
    """(name, path) of an installed IQ-TREE 3, 2 or 1, or None. `extra`: a path given by the user."""
    import os
    import shutil
    if extra and os.path.isfile(extra) and os.access(extra, os.X_OK):
        name = os.path.basename(extra).lower()
        return ("iqtree3" if "3" in name else "iqtree" if name.startswith("iqtree.") or name == "iqtree"
                else "iqtree2"), extra
    for name in ("iqtree3", "iqtree2", "iqtree"):
        p = shutil.which(name)
        if p:
            return name, p
    return None


def run_iqtree(records, tool, path, model="MFP", ufboot=1000, alrt=0, threads="AUTO", outgroup=None, seed=1,
               timeout=7200):
    """Maximum-likelihood tree with IQ-TREE (Minh et al. 2020), run as a separate program (arguments as a list, no
    shell; names replaced by codes so any name is safe). Returns (tree as Node, summary dict, log text)."""
    import os
    import re
    import subprocess
    import tempfile
    d = tempfile.mkdtemp()
    codes = {f"s{i}": r[0] for i, r in enumerate(records)}
    with open(os.path.join(d, "aln.fasta"), "w") as fh:
        fh.write(to_fasta([(c, "", records[i][2]) for i, c in enumerate(codes)]))
    old = tool == "iqtree"  # IQ-TREE 1 option names
    args = [path, "-s", "aln.fasta", "-m", model, "-seed", str(seed),
            "-pre" if old else "--prefix", "run", "-redo", "-nt" if old else "-T", str(threads)]
    if ufboot:
        args += ["-bb" if old else "-B", str(max(int(ufboot), 1000))]
    if alrt:
        args += ["-alrt", str(int(alrt))]
    if outgroup:
        inv = {v: k for k, v in codes.items()}
        args += ["-o", inv[outgroup]]
    if not old:
        args.append("--quiet")
    proc = subprocess.run(args, cwd=d, capture_output=True, text=True, timeout=timeout)
    log = ""
    if os.path.exists(os.path.join(d, "run.log")):
        with open(os.path.join(d, "run.log"), errors="replace") as fh:
            log = fh.read()
    tf = os.path.join(d, "run.treefile")
    if proc.returncode != 0 or not os.path.exists(tf):
        tail = (proc.stderr or proc.stdout or log)[-800:]
        raise RuntimeError(f"IQ-TREE stopped (code {proc.returncode}). {tail}")
    with open(tf) as fh:
        nwk = fh.read()
    tree = read_tree(nwk, "newick")
    for lf in tree.leaves():  # the tree is read with the codes; the real names are put back afterwards
        lf.name = codes.get(lf.name, lf.name)
    info = {"Program": tool, "Command": " ".join(os.path.basename(a) if i == 0 else a for i, a in enumerate(args))}
    rep = os.path.join(d, "run.iqtree")
    if os.path.exists(rep):
        with open(rep, errors="replace") as fh:
            text = fh.read()
        for label, pat in [("Best-fit model (BIC)", r"Best-fit model according to BIC:\s*(\S+)"),
                           ("Model", r"Model of substitution:\s*(\S+)"),
                           ("Log-likelihood", r"Log-likelihood of the tree:\s*(-?[\d.]+)")]:
            m = re.search(pat, text)
            if m:
                info[label] = m.group(1)
    return tree, info, log


def is_aligned(records):
    return len(records) > 1 and len({len(s) for _, _, s in records}) == 1 and any("-" in s for _, _, s in records)


# ---------------------------------------------------------------- distances

DNA_MODELS = ["p-distance", "Jukes-Cantor (JC69)", "Kimura 2-parameter (K2P)"]
PROTEIN_MODELS = ["p-distance", "Poisson"]


def _encode(aln):
    return np.array([[ord(c) for c in s] for _, _, s in aln], dtype=np.uint8)


def distance_matrix(aln, model="Kimura 2-parameter (K2P)", kind="DNA", columns=None):
    """Distances between aligned sequences (pairwise deletion of gaps and ambiguous sites). columns: optional
    column indices (with repeats, for the bootstrap). Returns (DataFrame, list of saturated pairs)."""
    M = _encode(aln)
    if columns is not None:
        M = M[:, columns]
    n = len(aln)
    names = [i for i, _, _ in aln]
    valid_chars = np.frombuffer(b"ACGT" if kind == "DNA" else b"ACDEFGHIKLMNPQRSTVWY", dtype=np.uint8)
    valid = np.isin(M, valid_chars)
    is_pur = np.isin(M, np.frombuffer(b"AG", dtype=np.uint8))
    D = np.zeros((n, n))
    saturated = []
    for i in range(n):
        for j in range(i + 1, n):
            both = valid[i] & valid[j]
            m = int(both.sum())
            if m == 0:
                d = np.nan
            else:
                diff = (M[i] != M[j]) & both
                p = diff.sum() / m
                if kind != "DNA":
                    d = p if model == "p-distance" else (-math.log(1 - p) if p < 1 else np.inf)
                elif model == "p-distance":
                    d = p
                elif model.startswith("Jukes"):
                    d = -0.75 * math.log(1 - 4 * p / 3) if p < 0.75 else np.inf
                else:
                    ts = (diff & (is_pur[i] == is_pur[j])).sum() / m  # transitions: A<->G or C<->T
                    tv = p - ts
                    a1, a2 = 1 - 2 * ts - tv, 1 - 2 * tv
                    d = -0.5 * math.log(a1) - 0.25 * math.log(a2) if a1 > 0 and a2 > 0 else np.inf
            if not np.isfinite(d):
                saturated.append((names[i], names[j]))
            D[i, j] = D[j, i] = d
    finite = D[np.isfinite(D)]
    cap = (finite.max() * 2 if finite.size and finite.max() > 0 else 1.0)
    D[~np.isfinite(D)] = cap  # saturated or no overlap: treat as very distant
    return pd.DataFrame(D, index=names, columns=names), saturated


def identity_matrix(aln):
    """% identity between aligned sequences over the columns where both have a residue."""
    M = _encode(aln)
    gap = (M == ord("-")) | (M == ord("."))
    n = len(aln)
    out = np.full((n, n), 100.0)
    for i in range(n):
        for j in range(i + 1, n):
            both = ~gap[i] & ~gap[j]
            m = both.sum()
            out[i, j] = out[j, i] = 100 * ((M[i] == M[j]) & both).sum() / m if m else np.nan
    names = [r[0] for r in aln]
    return pd.DataFrame(out, index=names, columns=names)


# ---------------------------------------------------------------- trees

class Node:
    def __init__(self, name=None, children=None, length=0.0):
        self.name, self.children, self.length = name, list(children or []), float(length)
        self.support = None

    def is_leaf(self):
        return not self.children

    def leaves(self):
        return [self] if self.is_leaf() else [lf for c in self.children for lf in c.leaves()]

    def leaf_names(self):
        return [lf.name for lf in self.leaves()]


def neighbour_joining(D):
    """Neighbour-joining tree (unrooted; returned with a trifurcating root) from a distance DataFrame."""
    names = list(D.index)
    d = D.to_numpy(float).copy()
    nodes = [Node(n) for n in names]
    while len(nodes) > 3:
        n = len(nodes)
        r = d.sum(axis=1)
        q = (n - 2) * d - r[:, None] - r[None, :]
        np.fill_diagonal(q, np.inf)
        i, j = np.unravel_index(np.argmin(q), q.shape)
        if i > j:
            i, j = j, i
        li = 0.5 * d[i, j] + (r[i] - r[j]) / (2 * (n - 2))
        lj = d[i, j] - li
        nodes[i].length, nodes[j].length = max(li, 0.0), max(lj, 0.0)
        new = Node(children=[nodes[i], nodes[j]])
        du = 0.5 * (d[i] + d[j] - d[i, j])
        keep = [k for k in range(n) if k not in (i, j)]
        d2 = np.zeros((len(keep) + 1, len(keep) + 1))
        d2[:-1, :-1] = d[np.ix_(keep, keep)]
        d2[-1, :-1] = d2[:-1, -1] = du[keep]
        d = d2
        nodes = [nodes[k] for k in keep] + [new]
    if len(nodes) == 3:
        a, b, c = nodes
        la = 0.5 * (d[0, 1] + d[0, 2] - d[1, 2])
        lb = 0.5 * (d[0, 1] + d[1, 2] - d[0, 2])
        lc = 0.5 * (d[0, 2] + d[1, 2] - d[0, 1])
        a.length, b.length, c.length = max(la, 0), max(lb, 0), max(lc, 0)
        return Node(children=[a, b, c])
    if len(nodes) == 2:
        a, b = nodes
        a.length = b.length = d[0, 1] / 2
        return Node(children=[a, b])
    return Node(children=nodes)


def upgma(D):
    """UPGMA tree (rooted, ultrametric) from a distance DataFrame."""
    names = list(D.index)
    d = D.to_numpy(float).copy()
    clusters = [(Node(n), 1, 0.0) for n in names]  # node, size, height
    while len(clusters) > 1:
        n = len(clusters)
        dd = d + np.diag([np.inf] * n)
        i, j = np.unravel_index(np.argmin(dd), dd.shape)
        if i > j:
            i, j = j, i
        (ni, si, hi), (nj, sj, hj) = clusters[i], clusters[j]
        h = d[i, j] / 2
        ni.length, nj.length = max(h - hi, 0), max(h - hj, 0)
        new = (Node(children=[ni, nj]), si + sj, h)
        newrow = (d[i] * si + d[j] * sj) / (si + sj)
        keep = [k for k in range(n) if k not in (i, j)]
        d2 = np.zeros((len(keep) + 1, len(keep) + 1))
        d2[:-1, :-1] = d[np.ix_(keep, keep)]
        d2[-1, :-1] = d2[:-1, -1] = newrow[keep]
        d = d2
        clusters = [clusters[k] for k in keep] + [new]
    return clusters[0][0]


def _edges(root):
    """(parent, child) pairs."""
    out = []
    stack = [root]
    while stack:
        p = stack.pop()
        for c in p.children:
            out.append((p, c))
            stack.append(c)
    return out


def _graph(root):
    """Undirected tree: {id: node}, {id: [(neighbour id, length)]}."""
    nodes, adj = {id(root): root}, {id(root): []}
    for p, c in _edges(root):
        nodes[id(c)] = c
        adj.setdefault(id(p), []).append((id(c), c.length))
        adj.setdefault(id(c), []).append((id(p), c.length))
    return nodes, adj


def _rooted_from(nodes, adj, u, v, length, frac):
    """New rooted tree with the root on edge u-v, at `frac` of the edge length from v."""
    supports = {}  # keep bootstrap values by split
    for nd in nodes.values():
        if nd.support is not None and not nd.is_leaf():
            supports[frozenset(nd.leaf_names())] = nd.support
    names_all = frozenset(n.name for n in nodes.values() if n.is_leaf())

    def build(x, parent, blen):
        orig = nodes[x]
        kids = [build(y, x, l) for y, l in adj[x] if y != parent]
        if not kids:
            return Node(orig.name, length=blen)
        if len(kids) == 1:  # a former root of degree 2: merge the two edges
            kids[0].length += blen
            return kids[0]
        return Node(None, kids, blen)
    a = build(v, u, length * frac)
    b = build(u, v, length * (1 - frac))
    root = Node(None, [a, b])
    for p, c in _edges(root):
        if not c.is_leaf():
            ls = frozenset(c.leaf_names())
            c.support = supports.get(ls, supports.get(names_all - ls))
    return root


def reroot(root, target, frac=0.5):
    """Root on the branch above `target`, at `frac` of its length from the target."""
    parent = {id(c): p for p, c in _edges(root)}
    if id(target) not in parent:
        return root
    nodes, adj = _graph(root)
    return _rooted_from(nodes, adj, id(parent[id(target)]), id(target), target.length, frac)


def leaf_distances(root):
    """{leaf name: {leaf name: path length}} (patristic distances)."""
    nodes, adj = _graph(root)
    leaves = root.leaves()
    out = {}
    for lf in leaves:
        dist = {id(lf): 0.0}
        stack = [id(lf)]
        while stack:
            v = stack.pop()
            for w, l in adj.get(v, []):
                if w not in dist:
                    dist[w] = dist[v] + l
                    stack.append(w)
        out[lf.name] = {o.name: dist[id(o)] for o in leaves}
    return out


def midpoint_root(root):
    """Root at the midpoint of the longest leaf-to-leaf path."""
    nodes, adj = _graph(root)
    leaves = {n.name: id(n) for n in root.leaves()}
    pd_ = leaf_distances(root)
    a, b = max(itertools.combinations(pd_, 2), key=lambda ab: pd_[ab[0]][ab[1]])
    # path from a to b
    prev = {leaves[a]: None}
    stack = [leaves[a]]
    while stack:
        v = stack.pop()
        for w, _ in adj[v]:
            if w not in prev:
                prev[w] = v
                stack.append(w)
    path = [leaves[b]]
    while prev[path[-1]] is not None:
        path.append(prev[path[-1]])
    path = path[::-1]  # a ... b
    half, walked = pd_[a][b] / 2, 0.0
    for x, y in zip(path, path[1:]):
        l = next(l for w, l in adj[x] if w == y)
        if walked + l >= half:
            frac = (walked + l - half) / l if l else 0.5  # fraction of the edge measured from y
            return _rooted_from(nodes, adj, x, y, l, frac)
        walked += l
    return root


def outgroup_root(root, name):
    target = next((lf for lf in root.leaves() if lf.name == name), None)
    return reroot(root, target, 0.5) if target else root


def splits(root, all_names=None):
    """Bipartitions of the tree as frozensets (the side not containing the first name)."""
    all_names = sorted(all_names or root.leaf_names())
    ref = all_names[0]
    full = frozenset(all_names)
    out = {}
    for _, c in _edges(root):
        if c.is_leaf():
            continue
        s = frozenset(c.leaf_names())
        side = full - s if ref in s else s
        if 1 < len(side) < len(full) - 1:
            out[side] = c
    return out


def bootstrap(aln, method="Neighbour-joining", model="Kimura 2-parameter (K2P)", kind="DNA", reps=100, seed=1,
              progress=None):
    """Bootstrap support (%) of each split of the tree built from `aln`. Returns (tree, support dict)."""
    D, _ = distance_matrix(aln, model, kind)
    tree = neighbour_joining(D) if method.startswith("Neighbour") else upgma(D)
    names = [i for i, _, _ in aln]
    ref_splits = splits(tree, names)
    counts = {s: 0 for s in ref_splits}
    L = len(aln[0][2])
    rng = np.random.default_rng(seed)
    for r in range(reps):
        cols = rng.integers(0, L, L)
        Db, _ = distance_matrix(aln, model, kind, columns=cols)
        tb = neighbour_joining(Db) if method.startswith("Neighbour") else upgma(Db)
        sb = set(splits(tb, names))
        for s in counts:
            if s in sb:
                counts[s] += 1
        if progress:
            progress((r + 1) / reps)
    for s, node in ref_splits.items():
        node.support = 100 * counts[s] / reps
    return tree, {s: 100 * c / reps for s, c in counts.items()}


def to_newick(root, digits=6):
    def rec(n):
        if n.is_leaf():
            lab = str(n.name).replace(" ", "_").replace(",", "_").replace("(", "_").replace(")", "_").replace(":", "_")
        else:
            lab = "(" + ",".join(rec(c) for c in n.children) + ")"
            if n.support is not None:
                lab += f"{n.support:.0f}"
        return lab + (f":{n.length:.{digits}g}" if n is not root else "")
    return rec(root) + ";"


TREE_FORMATS = {".nwk": "newick", ".newick": "newick", ".tre": "newick", ".tree": "newick", ".treefile": "newick",
                ".contree": "newick", ".txt": "newick", ".nex": "nexus", ".nexus": "nexus", ".xml": "phyloxml",
                ".phyloxml": "phyloxml"}


def read_tree(data, fmt="newick"):
    """A tree file from another program (IQ-TREE, RAxML, MEGA, FigTree, MrBayes …) read with Bio.Phylo, as Node.
    Support values from internal labels: a number, or the last of several (IQ-TREE "SH-aLRT/UFBoot"); posterior
    probabilities (0–1) are shown as %."""
    import io
    from Bio import Phylo
    text = data.decode("utf-8", "replace") if isinstance(data, bytes) else data
    tree = Phylo.read(io.StringIO(text), fmt)

    def conv(cl):
        n = Node(cl.name if cl.is_terminal() else None, [conv(c) for c in cl.clades], cl.branch_length or 0.0)
        if not cl.is_terminal():
            sup = cl.confidence
            if sup is None and cl.name:
                try:
                    sup = float(str(cl.name).split("/")[-1])
                except ValueError:
                    n.name = cl.name
            n.support = None if sup is None else float(sup)
        return n
    root = conv(tree.root)
    sups = [n.support for n in _all_nodes(root) if n.support is not None]
    if sups and max(sups) <= 1.0:
        for n in _all_nodes(root):
            if n.support is not None:
                n.support *= 100
    return root


def _all_nodes(root):
    out = [root]
    for c in root.children:
        out.extend(_all_nodes(c))
    return out


def layout(root):
    """Coordinates for a rectangular phylogram: {id(node): (x, y)} with leaves on y = 0..n-1."""
    pos = {}
    order = root.leaves()
    ys = {id(lf): k for k, lf in enumerate(order)}

    def place(n, x):
        x = x + (n.length if n is not root else 0.0)
        if n.is_leaf():
            pos[id(n)] = (x, ys[id(n)])
        else:
            for c in n.children:
                place(c, x)
            pos[id(n)] = (x, float(np.mean([pos[id(c)][1] for c in n.children])))
    place(root, 0.0)
    return pos


# ---------------------------------------------------------------- identification against a reference set

def identify(queries, references, kind="DNA", top=5, candidates=25, progress=None):
    """Best matches of each query among reference sequences: % identity over the overlap and query coverage."""
    k = 8 if kind == "DNA" else 3
    ref_prof = [kmer_profile(s.replace("-", ""), k) for _, _, s in references]
    al = aligner(kind)
    rows = []
    for qi, (qid, _, qs) in enumerate(queries):
        qs = qs.replace("-", "")
        qp = kmer_profile(qs, k)
        score = np.array([len(qp & rp) / max(1, len(qp)) for rp in ref_prof])
        for ri in np.argsort(score)[::-1][:candidates]:
            rid, rdesc, rs = references[ri]
            ga, gb = align_pair(qs, rs.replace("-", ""), al)
            ident, overlap = identity(ga, gb)
            rows.append({"Query": qid, "Reference": rid, "Description": rdesc[len(rid):].strip() if rdesc.startswith(rid)
                         else rdesc, "Identity %": ident, "Overlap (bp)" if kind == "DNA" else "Overlap (aa)": overlap,
                         "Query coverage %": 100 * overlap / max(1, len(qs))})
        if progress:
            progress((qi + 1) / len(queries))
    if not rows:
        return pd.DataFrame()
    df = pd.DataFrame(rows)
    df["_rank"] = df["Identity %"] * np.minimum(df["Query coverage %"], 100) / 100
    df = df.sort_values(["Query", "_rank"], ascending=[True, False]).groupby("Query").head(top)
    return df.drop(columns="_rank").reset_index(drop=True)


# ---------------------------------------------------------------- example: sequences evolved along a known tree

TRUE_TREE = "((((A:0.02,B:0.03):0.04,C:0.05):0.03,((D:0.01,E:0.02):0.05,F:0.06):0.04):0.05,G:0.20);"
EXAMPLE_NAMES = {"A": "Microcystis sp. strain A", "B": "Microcystis sp. strain B", "C": "Microcystis sp. strain C",
                 "D": "Planktothrix sp. strain D", "E": "Planktothrix sp. strain E", "F": "Planktothrix sp. strain F",
                 "G": "Synechococcus sp. strain G (outgroup)"}


def parse_newick_simple(text):
    """Small Newick reader (names and branch lengths) for the example tree."""
    s = text.strip().rstrip(";")
    pos = 0

    def node():
        nonlocal pos
        n = Node()
        if s[pos] == "(":
            pos += 1
            while True:
                n.children.append(node())
                if s[pos] == ",":
                    pos += 1
                    continue
                pos += 1  # ')'
                break
        start = pos
        while pos < len(s) and s[pos] not in ",():":
            pos += 1
        n.name = s[start:pos] or None
        if pos < len(s) and s[pos] == ":":
            pos += 1
            start = pos
            while pos < len(s) and s[pos] not in ",()":
                pos += 1
            n.length = float(s[start:pos])
        return n
    return node()


def simulate(length=1200, seed=7, kappa=4.0):
    """Sequences evolved along TRUE_TREE under the Kimura 2-parameter model (transition/transversion ratio kappa),
    with partial ends (different primer positions), as FASTA records. Used as the example and to test the methods."""
    rng = np.random.default_rng(seed)
    root = parse_newick_simple(TRUE_TREE)
    trans = {"A": "G", "G": "A", "C": "T", "T": "C"}
    tv = {"A": "CT", "G": "CT", "C": "AG", "T": "AG"}
    out = []

    def evolve(seq, d):
        seq = list(seq)
        # Kimura 2-parameter: expected substitutions per site d = (alpha + 2 beta) t, alpha/beta = kappa
        b = d / (kappa + 2)
        a = kappa * b
        p_ts = 0.25 + 0.25 * math.exp(-4 * b) - 0.5 * math.exp(-2 * (a + b))
        p_tv = 0.5 - 0.5 * math.exp(-4 * b)
        u = rng.random(len(seq))
        for k, ch in enumerate(seq):
            if u[k] < p_ts:
                seq[k] = trans[ch]
            elif u[k] < p_ts + p_tv:
                seq[k] = tv[ch][rng.integers(0, 2)]
        return "".join(seq)

    def walk(n, seq):
        s = evolve(seq, n.length) if n.length else seq
        if n.is_leaf():
            trim_l, trim_r = int(rng.integers(0, 40)), int(rng.integers(0, 40))
            out.append((n.name, EXAMPLE_NAMES.get(n.name, n.name), s[trim_l:len(s) - trim_r]))
        for c in n.children:
            walk(c, s)
    walk(root, "".join(rng.choice(list("ACGT"), length, p=[0.24, 0.26, 0.29, 0.21])))
    return sorted(out)
