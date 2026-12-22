"""Measure simulated peak detection and erroneous positives. No project data or network needed."""

from pathlib import Path
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from jilfema.ms import quant


def measure(label, runs, samples, method, truth):
    method = quant.prepare_method(method)
    traces, errors = quant.extract_many(runs, method)
    if errors:
        raise ValueError(f"Simulated extraction failed in {len(errors)} files.")
    peaks = quant.peaks(traces, method, samples)
    _, results, _ = quant.quantify(peaks, samples, method)
    internal = method.loc[method["Is internal standard"], "Compound"]
    targets = results.loc[results["Type"].eq("Sample") & ~results["Compound"].isin(internal)]
    observed = targets.merge(truth, on=["File", "Compound"], how="left", validate="one_to_one")
    if observed["True concentration"].isna().any():
        raise ValueError("Missing simulation reference.")
    present = observed[observed["True concentration"] > 0]
    absent = observed[observed["True concentration"] == 0]
    error = (present.Concentration / present["True concentration"] - 1).abs() * 100
    return {
        "Method": label,
        "Positives": len(present),
        "Detected": present.Found.sum(),
        "Finite estimates": np.isfinite(present.Concentration).sum(),
        "Median absolute % error": round(error.median(), 3),
        "Negatives": len(absent),
        "False candidates": absent.Found.sum(),
        "Unflagged false candidates": (absent.Found & absent.Flags.eq("")).sum(),
        "False candidates passing ion ratio": (absent.Found & absent.Confirm.eq("✓")).sum(),
        "Positive estimates among negatives": (absent.Concentration > 0).sum(),
    }


def run():
    yield measure("MRM", *quant.simulate_mrm_batch(n_samples=15, seed=9))
    runs, samples, method, truth = quant.simulate_batch(n_samples=20, seed=5)
    for tolerance in (np.nan, 0.05, 0.09, 0.1):
        variant = method.copy()
        variant["Tolerance (Da)"] = tolerance
        label = "HRMS 5 ppm" if np.isnan(tolerance) else f"HRMS {tolerance:g} Da"
        yield measure(label, runs, samples, variant, truth)


if __name__ == "__main__":
    print(pd.DataFrame(run()).to_csv(index=False), end="")
