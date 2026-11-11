"""Structure similarity and clustering of compounds (the ideas of ChemmineR, Cao et al. 2008, Bioinformatics
24:1733), with RDKit: Morgan (ECFP4-like, radius 2, 2048 bits) or MACCS fingerprints, Tanimoto similarity,
similarity search in a compound list, and Butina clustering (Butina 1999, J. Chem. Inf. Comput. Sci. 39:747) to
group candidates or suspects into structural families.
"""

import numpy as np
import pandas as pd

FINGERPRINTS = ["Morgan radius 2 (ECFP4-like)", "MACCS keys"]


def _fp(smiles, kind=FINGERPRINTS[0]):
    from rdkit import Chem, DataStructs, RDLogger  # noqa: F401
    from rdkit.Chem import MACCSkeys, rdFingerprintGenerator
    RDLogger.DisableLog("rdApp.*")
    m = Chem.MolFromSmiles(str(smiles)) if isinstance(smiles, str) and smiles.strip() else None
    if m is None:
        return None
    if kind == FINGERPRINTS[1]:
        return MACCSkeys.GenMACCSKeys(m)
    return rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048).GetFingerprint(m)


def fingerprints(smiles, kind=FINGERPRINTS[0]):
    return [_fp(s, kind) for s in smiles]


def tanimoto(a, b, kind=FINGERPRINTS[0]):
    from rdkit import DataStructs
    fa, fb = _fp(a, kind), _fp(b, kind)
    if fa is None or fb is None:
        return np.nan
    return float(DataStructs.TanimotoSimilarity(fa, fb))


def similar(query, table, threshold=0.5, kind=FINGERPRINTS[0], top=100, smiles_col="SMILES"):
    """Compounds of table (with a SMILES column) at least `threshold` similar to the query structure, most similar
    first, with their Tanimoto similarity."""
    from rdkit import DataStructs
    q = _fp(query, kind)
    if q is None:
        raise ValueError(f"Cannot read the query SMILES: {query}")
    fps = fingerprints(table[smiles_col].tolist(), kind)
    ok = [i for i, f in enumerate(fps) if f is not None]
    sims = np.full(len(table), np.nan)
    if ok:
        sims[ok] = DataStructs.BulkTanimotoSimilarity(q, [fps[i] for i in ok])
    out = table.assign(**{"Tanimoto": sims})
    out = out[out["Tanimoto"] >= threshold].sort_values("Tanimoto", ascending=False)
    return out.head(top)


def butina(smiles, cutoff=0.6, kind=FINGERPRINTS[0]):
    """Butina clustering on Tanimoto distance (1 − similarity): compounds within `cutoff` similarity of a cluster
    centre join it. Returns (cluster number per compound, 0 when the SMILES could not be read; centre flags)."""
    from rdkit import DataStructs
    from rdkit.ML.Cluster import Butina
    fps = fingerprints(smiles, kind)
    ok = [i for i, f in enumerate(fps) if f is not None]
    dists = []
    for a in range(1, len(ok)):
        sims = DataStructs.BulkTanimotoSimilarity(fps[ok[a]], [fps[ok[b]] for b in range(a)])
        dists.extend(1 - s for s in sims)
    clusters = Butina.ClusterData(dists, len(ok), 1 - cutoff, isDistData=True) if ok else []
    lab = np.zeros(len(smiles), int)
    centre = np.zeros(len(smiles), bool)
    for c, members in enumerate(sorted(clusters, key=len, reverse=True), 1):
        for k, m in enumerate(members):
            lab[ok[m]] = c
            centre[ok[m]] = k == 0
    return lab, centre


def similarity_matrix(smiles, kind=FINGERPRINTS[0]):
    from rdkit import DataStructs
    fps = fingerprints(smiles, kind)
    n = len(fps)
    M = np.full((n, n), np.nan)
    for i in range(n):
        if fps[i] is None:
            continue
        for j in range(i, n):
            if fps[j] is not None:
                M[i, j] = M[j, i] = DataStructs.TanimotoSimilarity(fps[i], fps[j])
    return M
