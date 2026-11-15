"""MS data tools: spectral entropy similarity, Kendrick mass defect and mass defect filtering.

- Spectral entropy similarity: Li Y., Kind T., Folz J. et al. (2021) Spectral entropy outperforms MS/MS dot product
  similarity for small-molecule compound identification. Nat. Methods 18, 1524-1531. Steps follow the reference
  implementation, the Python package ms_entropy (Apache-2.0): cleaning (centroiding within 2x the tolerance, 1 %
  noise filter, sum-normalisation), entropy-based intensity weighting, then peak matching in m/z order.
- Kendrick mass defect: Kendrick E. (1963) Anal. Chem. 35, 2146; Hughey C.A. et al. (2001) Anal. Chem. 73, 4676;
  homologous-series use for PFAS e.g. Myers A.L. et al. (2014) Rapid Commun. Mass Spectrom. 28, 2453.
- Mass defect filter: Zhang H., Zhang D., Ray K. (2003) J. Mass Spectrom. 38, 1110.
"""

import numpy as np

from jilfema.ms import chem

# ---------------------------------------------------------------- spectral entropy


def _valid_spectrum(mz,inten):
    mz,inten=np.asarray(mz,float),np.asarray(inten,float)
    if mz.ndim!=1 or inten.ndim!=1 or mz.shape!=inten.shape:raise ValueError('Spectrum masses and intensities must be matching one-dimensional arrays.')
    keep=np.isfinite(mz)&np.isfinite(inten)&(mz>0)&(inten>0)
    order=np.argsort(mz[keep],kind='stable')
    return mz[keep][order],inten[keep][order]


def _check_tolerance(tol,unit):
    if unit not in ('ppm','Da','mDa') or not np.isfinite(tol) or tol<=0:raise ValueError('Spectrum tolerance must be positive and finite, in ppm, Da or mDa.')
    if unit=='ppm' and tol>=1e6:raise ValueError('Spectrum tolerance in ppm must be less than 1,000,000.')


def _centroid(mz, inten, tol, unit):
    """Merge peaks within the tolerance, most intense first (intensity-weighted m/z, summed intensity)."""
    _check_tolerance(tol,unit)
    mz,inten=_valid_spectrum(mz,inten)
    while True:
        order = np.argsort(mz)
        mz, inten = mz[order], inten[order].copy()
        new_mz, new_int = [], []
        for i in np.argsort(inten)[::-1]:
            if inten[i] <= 0:
                continue
            left = chem.tol_da(mz[i], tol, unit)
            right = mz[i] / (1 - tol * 1e-6) - mz[i] if unit == "ppm" else left
            lo = np.searchsorted(mz, mz[i] - left, "left")
            hi = np.searchsorted(mz, mz[i] + right, "right")
            w = inten[lo:hi]
            weights=w/w.max();anchor=mz[lo]
            new_mz.append(float(anchor+(weights*(mz[lo:hi]-anchor)).sum()/weights.sum()))
            new_int.append(float(w.sum()))
            inten[lo:hi] = 0
        o = np.argsort(new_mz)
        mz, inten = np.array(new_mz)[o], np.array(new_int)[o]
        if not np.isfinite(mz).all() or not np.isfinite(inten).all():raise ValueError('Spectrum values exceed the supported numerical range.')
        gaps = np.diff(mz)
        need = mz[1:] * tol * 1e-6 if unit == "ppm" else chem.tol_da(0, tol, unit)
        if len(mz) <= 1 or np.all(gaps >= need):
            return mz, inten


def clean_spectrum(mz, inten, tol=0.02, unit="Da", noise=0.01, max_mz=None):
    """Spectrum prepared for entropy scoring: centroided within 2x tol, peaks below noise x max removed,
    peaks at or above max_mz removed (e.g. precursor m/z - 1.6), intensities summing to 1."""
    _check_tolerance(2*tol,unit)
    if not np.isfinite(noise) or not 0<=noise<=1:raise ValueError('Spectrum noise fraction must be between 0 and 1.')
    mz, inten = _valid_spectrum(mz,inten)
    ok = np.ones(len(mz),bool)
    if max_mz:
        ok &= mz <= max_mz
    mz, inten = mz[ok], inten[ok]
    if not len(mz):
        return mz, inten
    inten=inten/np.max(inten)  # Scale before weighted sums to avoid overflow; final output is normalized.
    mz, inten = _centroid(mz, inten, 2 * tol, unit)
    keep = inten >= noise * inten.max()
    mz, inten = mz[keep], inten[keep]
    return mz, inten / inten.sum()


def spectral_entropy(inten):
    p = np.asarray(inten, float)
    p = p[p > 0] / p[p > 0].sum()
    return float(-(p * np.log(p)).sum())


def _weight(inten):
    s = spectral_entropy(inten)
    if s < 3:
        inten = inten ** (0.25 + 0.25 * s)
        inten = inten / inten.sum()
    return inten


def entropy_similarity(a_mz, a_int, b_mz, b_int, tol=0.02, unit="Da", weighted=True, clean=True, max_mz=None):
    """Spectral entropy similarity (0-1) of two MS/MS spectra; weighted=True gives the recommended weighted form."""
    if clean:
        a_mz, a_int = clean_spectrum(a_mz, a_int, tol, unit, max_mz=max_mz)
        b_mz, b_int = clean_spectrum(b_mz, b_int, tol, unit, max_mz=max_mz)
    if not len(a_mz) or not len(b_mz):
        return 0.0
    if weighted:
        a_int, b_int = _weight(a_int), _weight(b_int)
    i = j = 0
    score = 0.0
    f = lambda x: x * np.log2(x)
    while i < len(a_mz) and j < len(b_mz):
        d = a_mz[i] - b_mz[j]
        t = chem.tol_da(a_mz[i], tol, unit)
        if d < -t:
            i += 1
        elif d > t:
            j += 1
        else:
            score += f(a_int[i] + b_int[j]) - f(a_int[i]) - f(b_int[j])
            i += 1
            j += 1
    return float(score / 2)


# ---------------------------------------------------------------- Kendrick mass defect

KMD_BASES = {
    "CH2 (alkyl homologues)": "CH2",
    "CF2 (PFAS)": "CF2",
    "C2H4O (ethoxylates, PEG)": "C2H4O",
    "C3H6O (propoxylates, PPG)": "C3H6O",
    "CF2O (perfluoroethers)": "CF2O",
    "C2F4 (PFAS, even chains)": "C2F4",
    "H (hydrogenation)": "H2",
    "O (oxidation series)": "O",
    "Cl/H exchange (chlorinated series)": "Cl-H",
}


def repeat_unit_mass(unit):
    """Exact mass of a repeating unit; 'Cl-H' is the Cl-for-H exchange (34.96885 - 1.00783)."""
    if unit == "Cl-H":
        return chem.monoisotopic_mass({"Cl": 1}) - chem.monoisotopic_mass({"H": 1})
    return chem.monoisotopic_mass(chem.parse_formula(unit))


def kendrick(mz, unit="CH2", nominal="round"):
    """Kendrick mass and mass defect for a repeating unit: KM = m/z x round(M_unit) / M_unit; KMD = round(KM) - KM
    (nominal='round'; 'ceil' gives the ceil-based convention). Members of a homologous series share one KMD."""
    m = repeat_unit_mass(unit)
    km = np.asarray(mz, float) * round(m) / m
    nk = np.ceil(km) if nominal == "ceil" else np.round(km)
    return km, nk - km


def homologue_series(mz, unit="CH2", kmd_tol=0.002, min_members=3, rt=None, rt_increasing=None):
    """Group ions with the same Kendrick mass defect whose nominal Kendrick masses differ by multiples of the
    unit's nominal mass. Returns a series id per ion (-1 = not in a series of at least min_members)."""
    km, kmd = kendrick(mz, unit)
    step = round(repeat_unit_mass(unit))
    order = np.argsort(kmd)
    ids = -np.ones(len(km), int)
    groups, current = [], [order[0]] if len(order) else []
    for a, b in zip(order[:-1], order[1:]):
        if abs(kmd[b] - kmd[a]) <= kmd_tol:
            current.append(b)
        else:
            groups.append(current)
            current = [b]
    if current:
        groups.append(current)
    sid = 0
    for g in groups:
        g = np.array(g)
        nominal = np.round(km[g]).astype(int)
        # within a KMD group, members must be spaced by whole repeat units (same residue modulo the unit)
        for r in np.unique(nominal % step):
            members = g[nominal % step == r]
            if len(np.unique(np.round(km[members]))) >= min_members:
                ids[members] = sid
                sid += 1
    return ids


# ---------------------------------------------------------------- mass defect filter


def mass_defect(mz):
    mz = np.asarray(mz, float)
    return mz - np.round(mz)


def mass_defect_filter(mz, parent_mz, defect_window_mda=50.0, mass_window=(-50.0, 200.0)):
    """True for ions whose mass defect lies within ±defect_window_mda of the parent's and whose m/z lies within
    parent + mass_window (Zhang et al. 2003). Typical for drug metabolites: ±50 mDa, −50 to +200 Da."""
    mz = np.asarray(mz, float)
    d = np.abs(mass_defect(mz) - mass_defect(parent_mz)) * 1000
    return (d <= defect_window_mda) & (mz >= parent_mz + mass_window[0]) & (mz <= parent_mz + mass_window[1])


def consensus_spectrum(spectra, tol=0.01, unit="Da", min_frac=0.5, weights=None):
    """Consensus of replicate MS/MS spectra (combineSpectra of Bioconductor Spectra / MsCoreUtils): peaks of all
    spectra (each scaled to its base peak) are grouped within the tolerance; a group is kept when it occurs in at
    least min_frac of the spectra; its m/z is the intensity-weighted mean and its intensity the mean over all
    spectra (0 where absent). Removes noise peaks that appear in only some scans. Returns (mz, intensity)."""
    spectra = [(np.asarray(m, float), np.asarray(i, float)) for m, i in spectra if len(m)]
    if not spectra:
        return np.array([]), np.array([])
    if len(spectra) == 1:
        return spectra[0]
    allm, alli, src = [], [], []
    for k, (m, i) in enumerate(spectra):
        allm.append(m)
        alli.append(i / i.max() * 100 if i.max() > 0 else i)
        src.append(np.full(len(m), k))
    m, it, sp = np.concatenate(allm), np.concatenate(alli), np.concatenate(src)
    o = np.argsort(m)
    m, it, sp = m[o], it[o], sp[o]
    groups, cur = [], [0]
    for j in range(1, len(m)):
        t = tol if unit == "Da" else m[j] * tol * 1e-6
        if m[j] - m[cur[-1]] <= t:
            cur.append(j)
        else:
            groups.append(cur)
            cur = [j]
    groups.append(cur)
    n = len(spectra)
    out_m, out_i = [], []
    for g in groups:
        present = len(set(sp[g]))
        if present / n < min_frac:
            continue
        w = it[g]
        out_m.append(float(np.average(m[g], weights=w)) if w.sum() > 0 else float(m[g].mean()))
        out_i.append(float(w.sum() / n))
    return np.array(out_m), np.array(out_i)
