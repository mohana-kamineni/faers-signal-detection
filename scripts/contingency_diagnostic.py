"""
Synthetic Contingency-Table Validity Diagnostic

Compares the historical pair-summed marginal calculation in src/detection.py
against a consistent distinct-report-level 2x2 contingency calculation on a
small synthetic corpus containing multi-reaction and multi-PS-drug reports.

This module is a methodological diagnostic only. It does not replace the
historical production detection pipeline or claim reanalysis of the frozen
24-quarter FAERS outputs.
"""

from pathlib import Path
import sys
import numpy as np
import pandas as pd

# Allow importing existing src modules directly when executed as a script
SRC_DIR = Path(__file__).resolve().parent.parent / "src"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from detection import detect_signals  # noqa: E402


def build_synthetic_diagnostic_corpus() -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Build a small eligible report corpus with multi-reaction and multi-PS cases.

    Eligible report population:
      All deduplicated DEMO primaryid reports (N = 26) that carry at least one
      Primary Suspect (PS) drug in DRUG and at least one MedDRA reaction in REAC.

    Design intent:
      - Cases 1-4 report DRUG_A as PS alongside REAC_X and 4 other reactions
        (5 PTs/case), and Case 5 reports DRUG_A with 6 non-REAC_X reactions,
        yielding a = 4 reports for (DRUG_A, REAC_X) and 1 report (Case 5) for
        DRUG_A without REAC_X (case-level a+b = 5 vs pair-summed drug_total = 26).
      - Cases 6-7 report DRUG_B as PS with REAC_X, and Case 8 reports BOTH
        DRUG_B and DRUG_C as PS with REAC_X, yielding c = 3 distinct reports for
        REAC_X without DRUG_A (while pair-summing counts Case 8 twice, giving c = 4).
      - Cases 9-26 report DRUG_B as PS with background reaction REAC_BG only.
    """
    demo_rows = [{"primaryid": pid, "caseid": pid} for pid in range(1, 27)]

    drug_rows = []
    reac_rows = []

    # Cases 1-4: DRUG_A + REAC_X + 4 other reactions each
    for pid in (1, 2, 3, 4):
        drug_rows.append({"primaryid": pid, "drug_normalized": "DRUG_A"})
        for pt in ("REAC_X", "REAC_R1", "REAC_R2", "REAC_R3", "REAC_R4"):
            reac_rows.append({"primaryid": pid, "pt": pt})

    # Case 5: DRUG_A without REAC_X, with 6 other reactions
    drug_rows.append({"primaryid": 5, "drug_normalized": "DRUG_A"})
    for pt in ("REAC_R1", "REAC_R2", "REAC_R3", "REAC_R4", "REAC_R5", "REAC_R6"):
        reac_rows.append({"primaryid": 5, "pt": pt})

    # Cases 6-7: DRUG_B + REAC_X
    for pid in (6, 7):
        drug_rows.append({"primaryid": pid, "drug_normalized": "DRUG_B"})
        reac_rows.append({"primaryid": pid, "pt": "REAC_X"})

    # Case 8: Multi-PS report (DRUG_B and DRUG_C) + REAC_X
    drug_rows.append({"primaryid": 8, "drug_normalized": "DRUG_B"})
    drug_rows.append({"primaryid": 8, "drug_normalized": "DRUG_C"})
    reac_rows.append({"primaryid": 8, "pt": "REAC_X"})

    # Cases 9-26: Background DRUG_B + REAC_BG
    for pid in range(9, 27):
        drug_rows.append({"primaryid": pid, "drug_normalized": "DRUG_B"})
        reac_rows.append({"primaryid": pid, "pt": "REAC_BG"})

    return pd.DataFrame(demo_rows), pd.DataFrame(drug_rows), pd.DataFrame(reac_rows)


def compute_case_level_contingency(
    drug_ps: pd.DataFrame,
    reac: pd.DataFrame,
    eligible_ids: set[int] | None = None,
) -> pd.DataFrame:
    """Compute distinct-report-level 2x2 contingency tables over an eligible population.

    Eligible population N: distinct primaryid values present in both drug_ps and reac
    (intersected with eligible_ids when supplied), ensuring every report contributes
    at most 1 to (a + b) for a drug, at most 1 to (a + c) for a reaction, and
    exact identity a + b + c + d == N.
    """
    ps_ids = set(drug_ps["primaryid"].unique())
    reac_ids = set(reac["primaryid"].unique())
    eligible = ps_ids & reac_ids
    if eligible_ids is not None:
        eligible &= set(eligible_ids)

    n_total = len(eligible)
    if n_total == 0:
        raise ValueError("Eligible report population is empty.")

    ps_elig = drug_ps[drug_ps["primaryid"].isin(eligible)][
        ["primaryid", "drug_normalized"]
    ].drop_duplicates()
    reac_elig = reac[reac["primaryid"].isin(eligible)][
        ["primaryid", "pt"]
    ].drop_duplicates()

    # Report-level marginals: distinct reports per drug and per reaction
    drug_case_totals = (
        ps_elig.groupby("drug_normalized")["primaryid"]
        .nunique()
        .reset_index(name="drug_cases")
    )
    reac_case_totals = (
        reac_elig.groupby("pt")["primaryid"]
        .nunique()
        .reset_index(name="reaction_cases")
    )

    merged = ps_elig.merge(reac_elig, on="primaryid", how="inner")
    pairs = (
        merged.groupby(["drug_normalized", "pt"])["primaryid"]
        .nunique()
        .reset_index(name="a")
    )
    pairs = pairs.merge(drug_case_totals, on="drug_normalized", how="left")
    pairs = pairs.merge(reac_case_totals, on="pt", how="left")
    pairs = pairs.rename(columns={"drug_normalized": "drug", "pt": "reaction"})

    pairs["N"] = n_total
    pairs["b"] = pairs["drug_cases"] - pairs["a"]
    pairs["c"] = pairs["reaction_cases"] - pairs["a"]
    pairs["d"] = pairs["N"] - pairs["a"] - pairs["b"] - pairs["c"]
    pairs["table_sum"] = pairs["a"] + pairs["b"] + pairs["c"] + pairs["d"]

    return pairs


def compute_case_level_disproportionality(df: pd.DataFrame) -> pd.DataFrame:
    """Compute PRR, ROR, Yates chi2, and Evans flags using Haldane-Anscombe if zero exists."""
    out = df.copy()
    has_zero = (out["a"] == 0) | (out["b"] == 0) | (out["c"] == 0) | (out["d"] == 0)
    adj = np.where(has_zero, 0.5, 0.0)

    a_s = out["a"] + adj
    b_s = out["b"] + adj
    c_s = out["c"] + adj
    d_s = out["d"] + adj

    out["PRR"] = (a_s / (a_s + b_s)) / (c_s / (c_s + d_s))
    out["ROR"] = (a_s * d_s) / (b_s * c_s)

    a, b, c, d, n = out["a"], out["b"], out["c"], out["d"], out["N"]
    denom = ((a + b) * (c + d) * (a + c) * (b + d)).replace(0, np.nan)
    out["chi2"] = n * (np.abs(a * d - b * c) - n / 2) ** 2 / denom
    out["signal_evans"] = (out["PRR"] >= 2) & (out["chi2"] >= 4) & (out["a"] >= 3)
    return out


def run_diagnostic() -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Execute the synthetic diagnostic comparison and return summary tables."""
    demo, drug_ps, reac = build_synthetic_diagnostic_corpus()
    n_eligible = demo["primaryid"].nunique()

    # Historical pair-summed pipeline output
    hist = detect_signals(drug_ps, reac, n_eligible)
    hist["table_sum"] = hist["a"] + hist["b"] + hist["c"] + hist["d"]

    # Reference report-level contingency calculation
    ref = compute_case_level_contingency(
        drug_ps, reac, eligible_ids=set(demo["primaryid"])
    )
    ref = compute_case_level_disproportionality(ref)

    comparison = hist[
        ["drug", "reaction", "a", "b", "c", "d", "N", "table_sum", "PRR", "ROR", "chi2", "signal_evans"]
    ].merge(
        ref[["drug", "reaction", "a", "b", "c", "d", "N", "table_sum", "PRR", "ROR", "chi2", "signal_evans"]],
        on=["drug", "reaction"],
        suffixes=("_pair_sum", "_case_level"),
    )
    return hist, ref, comparison


if __name__ == "__main__":
    _, _, comp = run_diagnostic()
    focus = comp[comp["reaction"].isin(["REAC_X", "REAC_BG"])].sort_values(["drug", "reaction"])
    print("\n=== CONTINGENCY-TABLE DIAGNOSTIC COMPARISON (TARGET & BACKGROUND PAIRS) ===")
    print(focus.to_string(index=False))
