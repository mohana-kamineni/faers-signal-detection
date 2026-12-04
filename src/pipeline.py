"""
FAERS Multi-Quarter Pipeline

Downloads, loads, cleans, and computes signal detection across
multiple quarters of FAERS data. Performs within-quarter deduplication only;
each quarter is processed independently without cross-quarter deduplication,
producing quarterly signal snapshots for temporal analysis.
"""

import re
from pathlib import Path
import pandas as pd

try:
    from download import download_and_extract
    from ingest import load_quarter, load_delete_list
    from clean import clean_quarter
    from detection import detect_signals
except ImportError:  # pragma: no cover - package-style import fallback
    from src.download import download_and_extract
    from src.ingest import load_quarter, load_delete_list
    from src.clean import clean_quarter
    from src.detection import detect_signals


# Explicit historical reported analysis period (24 quarters: 2018Q1-2023Q4).
# Cached 2024Q1 outputs are excluded from the frozen historical baseline.
HISTORICAL_START_QUARTER = (2018, 1)
HISTORICAL_END_QUARTER = (2023, 4)

_QUARTER_RE = re.compile(r"^(20\d{2})Q([1-4])$")
_FILENAME_QUARTER_RE = re.compile(r"^(?:signals|faers_ascii)_(\d{4}q[1-4])(?:\.csv)?$", re.IGNORECASE)


def normalize_quarter_label(value: object) -> str:
    """Validate and normalize a quarter label to canonical 'YYYYQQ' form."""
    if value is None or pd.isna(value):
        raise ValueError("Quarter label is missing (NaN/None).")
    normalized = str(value).strip().upper()
    if not _QUARTER_RE.match(normalized):
        raise ValueError(f"Invalid quarter label '{value}'. Expected format 'YYYYQ[1-4]'.")
    return normalized


def infer_quarter_from_path(source_path: Path | None) -> str | None:
    """Infer canonical quarter label only from an unambiguous source filename."""
    if source_path is None:
        return None
    match = _FILENAME_QUARTER_RE.match(Path(source_path).name)
    if not match:
        return None
    return normalize_quarter_label(match.group(1))


def validate_quarter_metadata(
    df: pd.DataFrame,
    expected_quarter: str | None = None,
    source_path: Path | None = None,
    allow_infer: bool = False,
) -> pd.DataFrame:
    """Validate quarter metadata and prevent silent omission or label mismatch.

    Missing quarter labels may be populated ONLY when allow_infer=True and an
    unambiguous quarter label is available from expected_quarter or source_path.
    """
    out = df.copy()
    norm_expected = (
        normalize_quarter_label(expected_quarter) if expected_quarter is not None else None
    )
    path_quarter = infer_quarter_from_path(source_path)

    if norm_expected and path_quarter and norm_expected != path_quarter:
        raise ValueError(
            f"Quarter mismatch between processing context '{norm_expected}' "
            f"and filename '{Path(source_path).name}' ('{path_quarter}')."
        )

    target_quarter = norm_expected or path_quarter

    if "quarter" not in out.columns:
        if allow_infer and target_quarter is not None:
            print(
                f"  WARNING: Missing 'quarter' column; inferred '{target_quarter}' "
                f"from verified source context."
            )
            out["quarter"] = target_quarter
            return out
        raise ValueError(
            "Missing required 'quarter' column and no unambiguous source quarter available."
        )

    raw_col = out["quarter"]
    missing_mask = raw_col.isna() | (raw_col.astype(str).str.strip() == "")

    # Validate non-missing labels first
    non_missing_idx = out.index[~missing_mask]
    normalized_vals = pd.Series(index=out.index, dtype="object")
    if len(non_missing_idx) > 0:
        unique_raw = raw_col.loc[non_missing_idx].unique()
        mapping = {val: normalize_quarter_label(val) for val in unique_raw}
        normalized_vals.loc[non_missing_idx] = raw_col.loc[non_missing_idx].map(mapping)

        if target_quarter is not None:
            bad = set(normalized_vals.loc[non_missing_idx].unique()) - {target_quarter}
            if bad:
                raise ValueError(
                    f"Inconsistent quarter labels {sorted(bad)} in data expecting '{target_quarter}'."
                )

    if missing_mask.any():
        if allow_infer and target_quarter is not None:
            n_missing = int(missing_mask.sum())
            print(
                f"  WARNING: Populated {n_missing:,} missing quarter entries with "
                f"verified label '{target_quarter}'."
            )
            normalized_vals.loc[missing_mask] = target_quarter
        else:
            raise ValueError(
                f"Found {int(missing_mask.sum()):,} rows with missing 'quarter' metadata; "
                "refusing silent omission."
            )

    out["quarter"] = normalized_vals.astype(str)
    return out


def generate_quarter_list(start_year: int, start_q: int,
                          end_year: int, end_q: int) -> list[tuple[int, int]]:
    """Generate a list of (year, quarter) tuples for a date range."""
    quarters = []
    year, q = start_year, start_q
    while (year, q) <= (end_year, end_q):
        quarters.append((year, q))
        q += 1
        if q > 4:
            q = 1
            year += 1
    return quarters


def download_all_quarters(quarters: list[tuple[int, int]],
                          data_dir: Path = None) -> list[Path]:
    """Download and extract all specified quarters."""
    extract_dirs = []
    for year, q in quarters:
        try:
            extract_dir = download_and_extract(year, q, data_dir)
            extract_dirs.append(extract_dir)
        except Exception as e:
            print(f"  ERROR downloading {year} Q{q}: {e}")
            extract_dirs.append(None)
    return extract_dirs


def process_single_quarter(extract_dir: Path) -> pd.DataFrame | None:
    """Process a single quarter: load, clean, detect signals.

    Returns the signals DataFrame, or None if processing fails.
    """
    try:
        # Load
        tables = load_quarter(extract_dir)
        delete_ids = load_delete_list(extract_dir)

        # Clean
        tables = clean_quarter(tables, delete_ids)

        # Detect signals
        total_cases = tables["demo"]["primaryid"].nunique()
        signals = detect_signals(tables["drug_ps"], tables["reac"], total_cases)

        # Add and validate quarter metadata
        dir_name = extract_dir.name  # e.g., "faers_ascii_2023q4"
        inferred = infer_quarter_from_path(extract_dir)
        signals["quarter"] = (
            inferred if inferred is not None else dir_name.replace("faers_ascii_", "").upper()
        )
        signals = validate_quarter_metadata(
            signals,
            expected_quarter=inferred,
            allow_infer=False,
        )

        return signals

    except Exception as e:
        print(f"  ERROR processing {extract_dir.name}: {e}")
        import traceback
        traceback.print_exc()
        return None


def run_multi_quarter_pipeline(
    start_year: int = HISTORICAL_START_QUARTER[0],
    start_q: int = HISTORICAL_START_QUARTER[1],
    end_year: int = HISTORICAL_END_QUARTER[0],
    end_q: int = HISTORICAL_END_QUARTER[1],
    data_dir: Path = None,
    output_dir: Path = None,
) -> pd.DataFrame:
    """Run the complete pipeline across multiple quarters.

    For each quarter:
      1. Download and extract the data
      2. Load, clean, and compute signals
      3. Save quarterly results

    Then combine all quarterly results for temporal analysis.

    Args:
        start_year, start_q: First quarter to process.
        end_year, end_q: Last quarter to process.
        data_dir: Directory for raw data. Defaults to data/raw/.
        output_dir: Directory for results. Defaults to data/processed/.

    Returns:
        Combined DataFrame of all quarterly signals.
    """
    if data_dir is None:
        data_dir = Path("data/raw")
    if output_dir is None:
        output_dir = Path("data/processed")
    output_dir.mkdir(parents=True, exist_ok=True)

    quarters = generate_quarter_list(start_year, start_q, end_year, end_q)
    print(f"\nMulti-Quarter Pipeline")
    print(f"=" * 60)
    print(f"Processing {len(quarters)} quarters: "
          f"{start_year}Q{start_q} through {end_year}Q{end_q}")
    print(f"=" * 60)

    all_signals = []

    for i, (year, q) in enumerate(quarters):
        print(f"\n{'#' * 60}")
        print(f"# QUARTER {i+1}/{len(quarters)}: {year} Q{q}")
        print(f"{'#' * 60}")

        # Download
        try:
            extract_dir = download_and_extract(year, q, data_dir)
        except Exception as e:
            print(f"  ERROR downloading {year} Q{q}: {e}")
            continue

        # Check if we already have results for this quarter
        quarter_label = f"{year}q{q}"
        expected_quarter = f"{year}Q{q}"
        quarter_file = output_dir / f"signals_{quarter_label}.csv"

        if quarter_file.exists():
            print(f"\n  Already processed - loading cached results from {quarter_file.name}")
            signals = pd.read_csv(quarter_file, dtype={"quarter": str}, low_memory=False)
            signals = validate_quarter_metadata(
                signals,
                expected_quarter=expected_quarter,
                source_path=quarter_file,
                allow_infer=True,
            )
        else:
            # Process
            signals = process_single_quarter(extract_dir)
            if signals is None:
                continue

            signals = validate_quarter_metadata(
                signals,
                expected_quarter=expected_quarter,
                allow_infer=False,
            )
            # Save quarterly results
            signals.to_csv(quarter_file, index=False)
            print(f"\n  Saved: {quarter_file.name} ({len(signals):,} pairs)")

        all_signals.append(signals)

    # Combine all quarters
    if all_signals:
        combined = pd.concat(all_signals, ignore_index=True)
        combined = validate_quarter_metadata(combined, allow_infer=False)
        combined_path = output_dir / "signals_all_quarters.csv"
        combined.to_csv(combined_path, index=False)
        print(f"\n{'=' * 60}")
        print(f"PIPELINE COMPLETE")
        print(f"  Total quarters processed: {len(all_signals)}")
        print(f"  Total drug-reaction-quarter records: {len(combined):,}")
        print(f"  Saved combined results: {combined_path.name}")
        print(f"{'=' * 60}")
        return combined
    else:
        print("No quarters were successfully processed.")
        return pd.DataFrame()


# -- CLI entry point --
if __name__ == "__main__":
    # Historical 24-quarter analysis window: 2018Q1-2023Q4
    # (excludes standalone cached 2024Q1 output)
    combined = run_multi_quarter_pipeline(
        start_year=HISTORICAL_START_QUARTER[0],
        start_q=HISTORICAL_START_QUARTER[1],
        end_year=HISTORICAL_END_QUARTER[0],
        end_q=HISTORICAL_END_QUARTER[1],
    )
