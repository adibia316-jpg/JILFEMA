"""Result-review filters without treating flags as verified identifications."""
import pandas as pd

FILTERS = ["All results", "Needs review", "Not found", "Manual integrations"]


def mask(results, mode):
    if mode == "All results":
        return pd.Series(True, index=results.index)
    found = results.get("Found", pd.Series(False, index=results.index)).fillna(False).astype(bool)
    manual = results.get("Manual", pd.Series(False, index=results.index)).fillna(False).astype(bool)
    if mode == "Not found":
        return ~found
    if mode == "Manual integrations":
        return manual
    flags = results.get("Flags", pd.Series("", index=results.index)).fillna("").astype(str).str.strip()
    expected_blank = results["Type"].eq("Blank") & flags.eq("not found")
    return ((flags.ne("") | (~found & results["Type"].ne("Blank"))) & ~expected_blank) | manual
