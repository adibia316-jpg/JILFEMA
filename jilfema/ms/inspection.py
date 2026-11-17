"""Fragment-inspection calculations independent of the Streamlit display."""

import numpy as np
from jilfema.ms import acquisition as acq, chem
from jilfema.ms.io import Spectrum
from jilfema.ms.tools import _centroid


def centroid_spectrum(mz, intensity, tolerance=10.0, unit="ppm", profile=False):
    """Merge measured peaks before normalisation; empty/zero scans stay empty."""
    mz, intensity = np.asarray(mz, float), np.asarray(intensity, float)
    ok = np.isfinite(mz) & np.isfinite(intensity) & (mz > 0) & (intensity > 0)
    mz, intensity = mz[ok], intensity[ok]
    order = np.argsort(mz)
    mz, intensity = mz[order], intensity[order]
    if profile:
        from jilfema.ms.lazy import centroid_profile

        mz, intensity = centroid_profile(mz, intensity)
    return _centroid(mz, intensity, tolerance, unit)


def inspect_fragments(
    run,
    precursor,
    selected_rt,
    window,
    tolerance,
    source,
    mode="selected",
    n_fragments=8,
    survey_function=None,
    polarity=None,
):
    """Return one spectrum, its matching evidence table and exact local ion traces.

    Selected mode never substitutes apex fragments when the selected scan is empty.
    Function, polarity and collision-energy scope are supplied explicitly by the caller.
    """
    if mode not in ("selected", "apex"):
        raise ValueError("Unknown fragment inspection mode.")
    if (
        not np.isfinite([precursor, selected_rt, window, tolerance]).all()
        or precursor <= 0
        or window <= 0
        or tolerance <= 0
    ):
        raise ValueError("Provide finite positive precursor, RT window and mass tolerance.")
    label, scans = source
    scans = [
        s for s in scans if abs(s.rt - selected_rt) <= window and (polarity is None or s.polarity == polarity)
    ]
    if not scans:
        return None
    selected = min(scans, key=lambda s: abs(s.rt - selected_rt))
    kwargs = dict(survey_function=survey_function, polarity=polarity, exact=True)
    if mode == "selected":
        mz, intensity = centroid_spectrum(
            selected.mz, selected.intensity, tolerance, profile=not selected.centroided
        )
        eligible = np.flatnonzero(mz < precursor - 1)
        order = eligible[np.argsort(intensity[eligible])[::-1]][:n_fragments]
        chosen = mz[order].tolist()
        evidence = acq.fragment_check(
            run,
            precursor,
            selected_rt,
            window,
            tolerance,
            "ppm",
            n_fragments,
            fragments=chosen,
            source=(scans, label),
            **kwargs,
        )
        actual_rt = selected.rt
    else:
        evidence = acq.fragment_check(
            run,
            precursor,
            selected_rt,
            window,
            tolerance,
            "ppm",
            n_fragments,
            source=(scans, label),
            **kwargs,
        )
        mz, intensity, actual_rt = evidence["apex_spectrum"]
    table = evidence["table"].copy()
    if not table.empty:
        table["Relative intensity (%)"] = [
            100 * intensity[np.argmin(np.abs(mz - m))] / intensity.max() for m in table["Fragment m/z"]
        ]
        losses = {f: chem.monoisotopic_mass(chem.parse_formula(f)) for f in chem.neutral_losses()}
        table["Possible loss (1+ / 1−)"] = [
            ", ".join(
                f for f, mass in losses.items() if abs(gap - mass) <= max(0.002, precursor * tolerance * 1e-6)
            )
            for gap in table["Neutral loss (Da)"]
        ]
    return {
        "spectrum": Spectrum(
            mz=mz,
            intensity=intensity,
            ms_level=selected.ms_level,
            rt=actual_rt,
            precursor_mz=precursor,
            collision_energy=selected.collision_energy,
        ),
        "table": table,
        "traces": evidence["fragments"],
        "precursor_trace": evidence["ms1"],
        "selected_rt": selected_rt,
        "actual_rt": actual_rt,
        "offset_s": 60 * (actual_rt - selected_rt),
        "source": label,
        "mode": mode,
    }


def peak_preserving_indices(intensity, max_points=4000):
    """Bound overview payloads while retaining both extrema in each time bin."""
    y = np.asarray(intensity, float)
    if max_points < 4:
        raise ValueError("Use at least four display points.")
    if len(y) <= max_points:
        return np.arange(len(y))
    edges = np.linspace(0, len(y), (max_points - 2) // 2 + 1, dtype=int)
    indices = {0, len(y) - 1}
    for start, end in zip(edges[:-1], edges[1:]):
        chunk = y[start:end]
        if len(chunk):
            values = np.nan_to_num(chunk, nan=0.0, posinf=0.0, neginf=0.0)
            indices.update((start + int(np.argmin(values)), start + int(np.argmax(values))))
    return np.array(sorted(indices), int)


def precursor_for_scan(scan, extracted_mz=None):
    """Prefer recorded MS/MS precursor metadata over the strongest product ion."""
    if scan.ms_level >= 2:
        value = scan.precursor_mz
        return float(value) if np.isfinite(value) and value > 0 else None
    if extracted_mz is not None and np.isfinite(extracted_mz) and extracted_mz > 0:
        return float(extracted_mz)
    value = scan.base_peak[0]
    return float(value) if np.isfinite(value) and value > 0 else None


def apex_scan_candidates(run, method, apex_rt, window=0.15):
    """Survey context and isolated MS/MS candidates with explicit method channel scope.

    Unisolated MSE is intentionally not assigned to a precursor by RT coincidence.
    """
    from jilfema.ms import quant as Q, features as F
    from jilfema.ms.io import selects_precursor

    level = method.get("MS level", 1)
    level = int(level) if np.isfinite(level) else 1
    function = method.get("Function", np.nan)
    function = int(function) if np.isfinite(function) else None
    precursor = method.get("Precursor m/z", np.nan)
    precursor = float(precursor) if np.isfinite(precursor) else float(method["m/z"])
    counts = {}
    for s in run.spectra:
        if s.ms_level == level and (function is None or s.function == function):
            pol = Q._polarity(s.polarity)
            counts[pol] = counts.get(pol, 0) + 1
    channel = Q._channel(counts, Q.polarity_policy(method))

    def allowed(s):
        return channel == "*" or channel is not None and Q._polarity(s.polarity) == channel

    survey_function = function if level == 1 and function is not None else F.main_function(run)
    survey = [
        s
        for s in run.spectra
        if s.ms_level == 1
        and np.isfinite(s.rt)
        and allowed(s)
        and (survey_function is None or s.function == survey_function)
    ]
    products = [
        s
        for s in run.spectra
        if s.ms_level >= 2
        and np.isfinite(s.rt)
        and allowed(s)
        and (level == 1 or function is None or s.function == function)
        and np.isfinite(s.precursor_mz)
        and abs(s.rt - apex_rt) <= window
        and selects_precursor(s, precursor, max(0.02, precursor * 20e-6))
    ]
    return survey, products, precursor
