"""
Offline synthetic-data test suite for faers-signal-detection.

Explicitly separates:
  1. Tests documenting historical production behavior (src/clean.py, src/detection.py).
  2. Tests verifying the corrected reference report-level contingency diagnostic
     (scripts/contingency_diagnostic.py).
  3. Tests enforcing quarter metadata safeguards and historical period boundaries
     (src/pipeline.py, src/temporal.py, src/noise_analysis.py).

All tests run completely offline on small synthetic fixtures with zero FAERS downloads.
"""

from pathlib import Path
import sys
import tempfile
import unittest
import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parent.parent
SRC_DIR = REPO_ROOT / "src"
SCRIPTS_DIR = REPO_ROOT / "scripts"
for p in (str(SRC_DIR), str(SCRIPTS_DIR)):
    if p not in sys.path:
        sys.path.insert(0, p)

from clean import deduplicate_demo, filter_suspect_drugs, normalize_drug_names  # noqa: E402
from detection import (  # noqa: E402
    build_drug_reaction_counts,
    build_marginal_counts,
    classify_signals,
    compute_chi_squared,
    compute_prr,
    compute_ror,
    detect_signals,
)
from pipeline import (  # noqa: E402
    HISTORICAL_END_QUARTER,
    HISTORICAL_START_QUARTER,
    generate_quarter_list,
    infer_quarter_from_path,
    run_multi_quarter_pipeline,
    validate_quarter_metadata,
)
from temporal import run_temporal_analysis  # noqa: E402
from noise_analysis import run_noise_analysis  # noqa: E402
from contingency_diagnostic import (  # noqa: E402
    build_synthetic_diagnostic_corpus,
    compute_case_level_contingency,
    compute_case_level_disproportionality,
    run_diagnostic,
)


class TestHistoricalCleaningBehavior(unittest.TestCase):
    """Verify historical preprocessing logic in src/clean.py."""

    def test_within_quarter_deduplication_keeps_highest_caseversion(self):
        demo = pd.DataFrame(
            [
                {"primaryid": 1001, "caseid": 100, "caseversion": 1},
                {"primaryid": 1003, "caseid": 100, "caseversion": 3},
                {"primaryid": 1002, "caseid": 100, "caseversion": 2},
                {"primaryid": 2001, "caseid": 200, "caseversion": 1},
            ]
        )
        dedup = deduplicate_demo(demo)
        self.assertEqual(len(dedup), 2)
        kept = dedup.set_index("caseid")["primaryid"].to_dict()
        self.assertEqual(kept, {100: 1003, 200: 2001})

    def test_primary_suspect_filtering(self):
        drug = pd.DataFrame(
            [
                {"primaryid": 1, "role_cod": "PS", "drug_normalized": "DRUG_A"},
                {"primaryid": 1, "role_cod": "SS", "drug_normalized": "DRUG_B"},
                {"primaryid": 1, "role_cod": "C", "drug_normalized": "DRUG_C"},
                {"primaryid": 1, "role_cod": "I", "drug_normalized": "DRUG_D"},
                {"primaryid": 2, "role_cod": "PS", "drug_normalized": "DRUG_E"},
            ]
        )
        ps = filter_suspect_drugs(drug)
        self.assertEqual(len(ps), 2)
        self.assertTrue((ps["role_cod"] == "PS").all())
        self.assertListEqual(ps["drug_normalized"].tolist(), ["DRUG_A", "DRUG_E"])

    def test_drug_name_normalization_and_fallback(self):
        drug = pd.DataFrame(
            [
                {"primaryid": 1, "prod_ai": "  pentosan polysulfate sodium ", "drugname": "Elmiron"},
                {"primaryid": 2, "prod_ai": np.nan, "drugname": "  lipitor "},
                {"primaryid": 3, "prod_ai": "   ", "drugname": "Zantac 150"},
            ]
        )
        norm = normalize_drug_names(drug.copy())
        self.assertListEqual(
            norm["drug_normalized"].tolist(),
            ["PENTOSAN POLYSULFATE SODIUM", "LIPITOR", "ZANTAC 150"],
        )


class TestHistoricalDetectionBehavior(unittest.TestCase):
    """Document exact historical contingency and edge-case behavior in src/detection.py.

    Note: These tests intentionally preserve and document known historical limitations
    (pair-summed marginals and asymmetric 0.5 zero-cell clipping) rather than masking them.
    """

    def test_historical_pair_sum_marginal_inflation_and_negative_d_clamp(self):
        _, drug_ps, reac = build_synthetic_diagnostic_corpus()
        pair_counts = build_drug_reaction_counts(drug_ps, reac)
        marginals = build_marginal_counts(pair_counts, total_cases=26)

        row = marginals[(marginals["drug"] == "DRUG_A") & (marginals["reaction"] == "REAC_X")].iloc[0]
        # Distinct report count is a=4, b=1, c=3, d=18 (sum=26).
        # Historical pair-sum sets drug_total=26 (b=22), reaction_total=8 (c=4),
        # forcing raw d = 26 - 4 - 22 - 4 = -4 -> clamped to 0, breaking sum == N.
        self.assertEqual(int(row["a"]), 4)
        self.assertEqual(int(row["b"]), 22)
        self.assertEqual(int(row["c"]), 4)
        self.assertEqual(int(row["d"]), 0)
        self.assertEqual(int(row["a"] + row["b"] + row["c"] + row["d"]), 30)
        self.assertNotEqual(int(row["a"] + row["b"] + row["c"] + row["d"]), int(row["N"]))

    def test_historical_zero_cell_asymmetric_clipping_prr_and_ror(self):
        df = pd.DataFrame([{"a": 195, "b": 904, "c": 0, "d": 482544, "N": 483643}])
        out = compute_ror(compute_prr(df))
        # Historical implementation clips only c=0 -> 0.5 without shifting a, b, d
        expected_prr = (195 / (195 + 904)) / (0.5 / (0.5 + 482544))
        expected_ror = (195 * 482544) / (904 * 0.5)
        self.assertAlmostEqual(out["PRR"].iloc[0], expected_prr, places=6)
        self.assertAlmostEqual(out["ROR"].iloc[0], expected_ror, places=6)

    def test_zero_denominator_chi2_returns_nan(self):
        # When a+b == N, c+d == 0 -> denominator is 0 -> chi2 must be NaN rather than inf
        df = pd.DataFrame([{"a": 5, "b": 21, "c": 0, "d": 0, "N": 26}])
        out = compute_chi_squared(df)
        self.assertTrue(np.isnan(out["chi2"].iloc[0]))

    def test_evans_and_ci_threshold_boundaries(self):
        df = pd.DataFrame(
            [
                {"PRR": 2.0, "chi2": 4.0, "a": 3, "PRR_lower": 1.01},   # passes both
                {"PRR": 1.999, "chi2": 4.0, "a": 3, "PRR_lower": 1.01}, # fails Evans PRR
                {"PRR": 2.5, "chi2": 3.999, "a": 3, "PRR_lower": 1.01}, # fails Evans chi2
                {"PRR": 2.5, "chi2": 5.0, "a": 2, "PRR_lower": 1.01},   # fails a >= 3
                {"PRR": 2.5, "chi2": 5.0, "a": 3, "PRR_lower": 1.00},   # fails CI (> 1 strict)
            ]
        )
        classified = classify_signals(df)
        self.assertListEqual(classified["signal_evans"].tolist(), [True, False, False, False, True])
        self.assertListEqual(classified["signal_ci"].tolist(), [True, True, True, False, False])


class TestReferenceCaseLevelDiagnostic(unittest.TestCase):
    """Verify corrected distinct-report-level contingency calculations in diagnostic script."""

    def test_case_level_contingency_satisfies_population_identity(self):
        demo, drug_ps, reac = build_synthetic_diagnostic_corpus()
        ref = compute_case_level_contingency(drug_ps, reac, eligible_ids=set(demo["primaryid"]))
        self.assertTrue((ref["table_sum"] == 26).all())
        self.assertTrue((ref["d"] >= 0).all())

        # Multi-PS case 8 (DRUG_B + DRUG_C with REAC_X) must count once for REAC_X reaction_cases
        row_a = ref[(ref["drug"] == "DRUG_A") & (ref["reaction"] == "REAC_X")].iloc[0]
        self.assertEqual((int(row_a["a"]), int(row_a["b"]), int(row_a["c"]), int(row_a["d"])), (4, 1, 3, 18))

        row_c = ref[(ref["drug"] == "DRUG_C") & (ref["reaction"] == "REAC_X")].iloc[0]
        self.assertEqual((int(row_c["a"]), int(row_c["b"]), int(row_c["c"]), int(row_c["d"])), (1, 0, 6, 19))

    def test_diagnostic_demonstrates_classification_divergence(self):
        _, _, comp = run_diagnostic()
        row = comp[(comp["drug"] == "DRUG_A") & (comp["reaction"] == "REAC_X")].iloc[0]
        self.assertFalse(bool(row["signal_evans_pair_sum"]))
        self.assertTrue(bool(row["signal_evans_case_level"]))
        self.assertLess(row["PRR_pair_sum"], 2.0)
        self.assertGreater(row["PRR_case_level"], 5.0)
        self.assertNotEqual(int(row["table_sum_pair_sum"]), int(row["N_pair_sum"]))
        self.assertEqual(int(row["table_sum_case_level"]), int(row["N_case_level"]))

    def test_reference_haldane_anscombe_symmetry(self):
        df = pd.DataFrame([{"a": 1, "b": 0, "c": 6, "d": 19, "N": 26}])
        out = compute_case_level_disproportionality(df)
        expected_prr = ((1 + 0.5) / (1.5 + 0.5)) / ((6 + 0.5) / (6.5 + 19.5))
        expected_ror = ((1 + 0.5) * (19 + 0.5)) / ((0 + 0.5) * (6 + 0.5))
        self.assertAlmostEqual(out["PRR"].iloc[0], expected_prr, places=6)
        self.assertAlmostEqual(out["ROR"].iloc[0], expected_ror, places=6)


class TestQuarterMetadataAndPipelineSafeguards(unittest.TestCase):
    """Verify quarter metadata validation and historical period boundaries."""

    def test_historical_period_boundaries_are_2018q1_to_2023q4(self):
        self.assertEqual(HISTORICAL_START_QUARTER, (2018, 1))
        self.assertEqual(HISTORICAL_END_QUARTER, (2023, 4))
        qlist = generate_quarter_list(*HISTORICAL_START_QUARTER, *HISTORICAL_END_QUARTER)
        self.assertEqual(len(qlist), 24)
        self.assertEqual(qlist[0], (2018, 1))
        self.assertEqual(qlist[-1], (2023, 4))

    def test_infer_quarter_from_unambiguous_filenames(self):
        self.assertEqual(infer_quarter_from_path(Path("signals_2024q1.csv")), "2024Q1")
        self.assertEqual(infer_quarter_from_path(Path("faers_ascii_2018q3")), "2018Q3")
        self.assertIsNone(infer_quarter_from_path(Path("signals_all_quarters.csv")))
        self.assertIsNone(infer_quarter_from_path(Path("signals_2024q5.csv")))

    def test_infers_missing_quarter_only_when_allowed_and_unambiguous(self):
        df = pd.DataFrame([{"drug": "DRUG_A", "reaction": "REAC_X", "PRR": 3.0}])
        with self.assertRaises(ValueError):
            validate_quarter_metadata(df, source_path=Path("signals_2024q1.csv"), allow_infer=False)
        with self.assertRaises(ValueError):
            validate_quarter_metadata(df, source_path=Path("signals_all_quarters.csv"), allow_infer=True)

        inferred = validate_quarter_metadata(
            df, expected_quarter="2024Q1", source_path=Path("signals_2024q1.csv"), allow_infer=True
        )
        self.assertListEqual(inferred["quarter"].tolist(), ["2024Q1"])

    def test_rejects_inconsistent_or_malformed_quarter_labels(self):
        df_mismatch = pd.DataFrame([{"drug": "A", "quarter": "2023Q4"}])
        with self.assertRaises(ValueError):
            validate_quarter_metadata(df_mismatch, expected_quarter="2024Q1", allow_infer=True)
        with self.assertRaises(ValueError):
            validate_quarter_metadata(
                pd.DataFrame([{"drug": "A", "quarter": "2023Q4"}]),
                expected_quarter="2023Q4",
                source_path=Path("signals_2024q1.csv"),
                allow_infer=True,
            )
        with self.assertRaises(ValueError):
            validate_quarter_metadata(pd.DataFrame([{"drug": "A", "quarter": "2023Q9"}]), allow_infer=False)

    def test_downstream_modules_refuse_silent_nan_omission(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            bad_csv = tmp / "signals_all_quarters.csv"
            pd.DataFrame(
                [
                    {
                        "drug": "RANITIDINE",
                        "reaction": "Bladder cancer",
                        "a": 5,
                        "PRR": 3.0,
                        "PRR_lower": 1.2,
                        "PRR_upper": 7.5,
                        "signal_evans": True,
                        "quarter": "2020Q2",
                    },
                    {
                        "drug": "RANITIDINE",
                        "reaction": "Bladder cancer",
                        "a": 4,
                        "PRR": 2.5,
                        "PRR_lower": 1.1,
                        "PRR_upper": 5.8,
                        "signal_evans": True,
                        "quarter": np.nan,
                    },
                ]
            ).to_csv(bad_csv, index=False)

            with self.assertRaises(ValueError):
                run_temporal_analysis(combined_path=bad_csv, output_dir=tmp / "figs_t")
            with self.assertRaises(ValueError):
                run_noise_analysis(combined_path=bad_csv, output_dir=tmp / "figs_n")

    def test_run_multi_quarter_pipeline_validates_cached_quarter(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            raw_dir = tmp / "raw"
            proc_dir = tmp / "processed"
            raw_dir.mkdir()
            proc_dir.mkdir()

            # Pre-create zip and extract dir placeholders so download_and_extract does zero network I/O
            (raw_dir / "faers_ascii_2023q4.zip").write_bytes(b"")
            (raw_dir / "faers_ascii_2023q4").mkdir()

            cached_csv = proc_dir / "signals_2023q4.csv"
            pd.DataFrame(
                [
                    {
                        "drug": "PENTOSAN POLYSULFATE SODIUM",
                        "reaction": "Maculopathy",
                        "a": 7,
                        "PRR": 752.3,
                        "signal_evans": True,
                    }
                ]
            ).to_csv(cached_csv, index=False)

            combined = run_multi_quarter_pipeline(
                start_year=2023,
                start_q=4,
                end_year=2023,
                end_q=4,
                data_dir=raw_dir,
                output_dir=proc_dir,
            )
            self.assertEqual(len(combined), 1)
            self.assertEqual(combined["quarter"].iloc[0], "2023Q4")

            # Mismatched quarter inside cached CSV must raise ValueError
            pd.DataFrame(
                [{"drug": "X", "reaction": "Y", "a": 3, "PRR": 2.1, "signal_evans": True, "quarter": "2024Q1"}]
            ).to_csv(cached_csv, index=False)
            with self.assertRaises(ValueError):
                run_multi_quarter_pipeline(
                    start_year=2023,
                    start_q=4,
                    end_year=2023,
                    end_q=4,
                    data_dir=raw_dir,
                    output_dir=proc_dir,
                )


if __name__ == "__main__":
    unittest.main()
