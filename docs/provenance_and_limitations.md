# Data Provenance, Usage Terms, and Methodological Limitations

This companion note documents the data lineage, licensing and attribution boundaries, historical artifacts, and statistical limitations of the **FAERS Drug Safety Signal Detection** retrospective exploratory study. All numbers below match direct offline audits of the archived quarterly extracts (`2018Q1–2023Q4`) and derived repository outputs (`figures/`).

---

## 1. Data Provenance and Preprocessing Lineage

### 1.1 Authoritative Source and Acquisition
- **Source System:** U.S. Food and Drug Administration (FDA) Adverse Event Reporting System ([FAERS Quarterly Data Extracts](https://fis.fda.gov/extensions/FPD-QDE-FAERS/FPD-QDE-FAERS.html)).
- **Download Endpoint Pattern:** `https://fis.fda.gov/content/Exports/faers_ascii_{year}q{quarter}.zip` (implemented in [`src/download.py`](../src/download.py)).
- **Raw Schema:** Each quarterly ZIP contains seven `$`-delimited ASCII tables (`DEMO`, `DRUG`, `REAC`, `OUTC`, `RPSR`, `THER`, `INDI`), accompanied by FDA explanatory PDFs (`Readme.pdf`, `FAQs.pdf`, `ASC_NTS.pdf`) and a `Deleted/DELETEyyQq.txt` case-retraction list where present (`2021Q4–2024Q1` in local extracts).
- **Checksums:** No SHA-256 checksums or download timestamps were recorded against upstream FDA servers during original acquisition. Upstream FDA files do not publish immutable checksum manifests alongside the ASCII ZIP links.

### 1.2 Analysed Period vs. Cached `2024Q1` Exclusion
- **Historical Reported Analysis Period:** **24 calendar quarters (`2018Q1–2023Q4`)**, preserving the baseline in [`figures/findings_summary.txt`](../figures/findings_summary.txt) and [`figures/case_study_summary.csv`](../figures/case_study_summary.csv).
- **Root Cause of `2024Q1` Exclusion:** Twenty-five quarterly extracts (`2018Q1–2024Q1`) were downloaded locally and processed into per-quarter CSVs. When [`src/pipeline.py`](../src/pipeline.py) originally ran (commit `6c65a11`), it loaded a previously cached `signals_2024q1.csv` (`334,887` rows) created standalone by [`src/detection.py`](../src/detection.py) without a `quarter` column. Concatenation produced `8,087,503` total rows in local `signals_all_quarters.csv`, including **`334,887` rows with `quarter = NaN`**. Downstream calls `.dropna(subset=["quarter"])` in [`src/temporal.py`](../src/temporal.py) and [`src/noise_analysis.py`](../src/noise_analysis.py) silently dropped those `334,887` rows, yielding the exact **`7,752,616`** row (`24`-quarter) historical dataset.
- **Quarter Metadata Safeguard:** [`src/pipeline.py`](../src/pipeline.py) now sets `2018Q1–2023Q4` as the explicit historical default (`HISTORICAL_START_QUARTER`, `HISTORICAL_END_QUARTER`) and validates `quarter` metadata strictly (raising an error rather than permitting silent omission). Historical `figures/` outputs and `2018Q1–2023Q4` boundaries remain untouched.

### 1.3 Verified Entity Hierarchy and Counts (`2018Q1–2023Q4`)
Each pipeline step transforms the unit of observation:

| Level / Unit of Analysis | Verified `24Q` Count | Notes & Exact Denominator |
|---|---|---|
| Raw `DEMO` quarterly report snapshots | **10,530,937** | Mean `438,789.0`/quarter (min `394,066` in `2018Q4`; max `504,160` in `2021Q3`). Including standalone `2024Q1` (`406,184`): `10,937,121`. |
| Post-within-quarter deduplication `DEMO` | **10,530,935** | [`clean.deduplicate_demo`](../src/clean.py) removed **2** duplicate rows (`1` in `2022Q3`, `1` in `2023Q2`); FDA QDE extracts already deduplicate to latest `caseversion` within a quarter. |
| Globally unique `caseid`s (`2018Q1–2023Q4`) | **8,993,243** | **`1,537,694` (`14.60%`)** of summed quarterly `DEMO` rows reflect follow-up/repeated `caseid`s across quarters because [`src/pipeline.py`](../src/pipeline.py) processes quarters independently. |
| Aligned `DRUG` records | **45,342,760** | `prod_ai` present on **`44,412,161` (`97.95%`)**; uppercase-stripped `drugname` fallback on `930,599` (`2.05%`; `2024Q1` was `98.23%`). |
| Primary Suspect (`role_cod == "PS"`) `DRUG` rows | **10,530,020** | `prod_ai` present on **`10,530,015` (`100.00%`)**; only **5** rows fell back to `drugname`. |
| Aligned `REAC` records | **34,537,584** | MedDRA Preferred Terms (`pt`), unstandardized beyond FDA QDE coding (`34,537,597` raw). |
| Evaluated `(drug, reaction, quarter)` pairs | **7,752,616** | `5,135` unique `PS` `drug_normalized` strings and `20,929` unique MedDRA `pt`s across `2018Q1–2023Q4`. |
| Historical Evans-positive pairs (`PRR >= 2`, `chi2 >= 4`, `a >= 3`) | **497,054** (`6.411%`) | Unweighted quarterly mean `6.416%` (`5.972%–6.858%`). **Subject to pair-summed marginal inflation** (Section 3.1). |
| Historical low-count (`a in {3, 4}`) Evans pairs | **197,076 / 497,054** (`39.65%`) | Rounded to `40%` in [`findings_summary.txt`](../figures/findings_summary.txt) and `39.6%` in `README.md`. |

---

## 2. Data Usage, Attribution, and Licensing

- **FDA Public Domain Status & Clinical Disclaimers:** Under U.S. copyright law (`17 U.S.C. § 105`) and FDA Website Policies (`fda.gov/about-fda/about-website/website-policies`), raw content and FAERS Quarterly Data Extracts published by the U.S. Food and Drug Administration reside in the **public domain** and may be used without copyright fee, with source attribution to the FDA encouraged. Official FDA QDE documentation (`Readme.pdf`, Section B) stipulates that:
  1. Reports are spontaneous, voluntary/mandated submissions **not verified for causality** and **do not constitute admission** by reporters, manufacturers, or products.
  2. Accumulated FAERS counts **cannot be used to calculate clinical incidence rates or compare absolute risk across drugs**.
- **Distinction from openFDA API Terms:** While openFDA (`open.fda.gov`) publishes API JSON endpoints under `CC0 1.0 Universal`, FAERS Quarterly Data Extract ZIP archives (`fis.fda.gov`) are governed by direct FDA public-domain and QDE caveats; openFDA API licensing terms should not be assumed to apply identically across all FDA distribution channels.
- **Third-Party MedDRA Terminology Rights:** Per official FDA `Readme.pdf` (Section F) and `ASC_NTS.pdf` (Section C), adverse-event (`PT`) and indication (`INDI_PT`) terms originate from the **Medical Dictionary for Regulatory Activities (MedDRA)**, owned by the **International Council for Harmonisation (ICH)** and maintained by the **MSSO**. Standard MSSO agreements prohibit redistributing bulk MedDRA-coded datasets to third parties lacking active MedDRA subscriptions.
- **Repository Licence Scope & Git Exclusion Policy:** This repository's [MIT License](../LICENSE) covers **original source code, documentation, and scripts authored in this project only**; it does not override FDA public-domain status or grant rights to third-party MedDRA terminology. Both `data/raw/` and `data/processed/` are strictly excluded via [`.gitignore`](../.gitignore) and must never be committed or redistributed.
- **Assessment of Existing Tracked Outputs:** Existing files in `figures/` (`case_study_summary.csv`, `findings_summary.txt`, and 8 summary plots) reproduce only ~20 individual public clinical event names (e.g., *Maculopathy*, *Aortic dissection*, *Oesophageal carcinoma*) to label specific case-study trajectories—not a MedDRA dictionary hierarchy, code table, or bulk coded dataset—presenting no identifiable bulk-terminology redistribution concern.

---

## 3. Statistical and Methodological Limitations

### 3.1 Empirically Identified Limitations in This Implementation

1. **Material Contingency-Table Marginal Inflation (`src/detection.py`):**

   [`build_marginal_counts`](../src/detection.py) computes `drug_total = pair_counts.groupby("drug")["pair_count"].sum()` and `reaction_total = pair_counts.groupby("reaction")["pair_count"].sum()` while taking `N = demo["primaryid"].nunique()` (distinct quarterly reports). Because multi-reaction cases contribute multiple `(drug, pt)` rows and multi-PS cases contribute multiple rows per reaction, `a + b` and `a + c` measure **pair occurrences** rather than **distinct reports**, violating standard report-level 2×2 identity (`a + b + c + d != N`, triggering a `d < 0 -> 0` clamp). For example, in `2022Q4`, Pentosan `drug_total` is `1,099` vs. `522` distinct `PS` reports (`2.11×`), and Tacrolimus `drug_total` is `4,480` vs. `1,299` distinct `PS` reports (`3.45×`).

   - **Consequence:** The historical **`497,054` (`6.411%`) Evans-positive signal counts and historical PRR/ROR figures have NOT been independently validated under consistent distinct-report-level marginals**. Passing synthetic unit tests verify code reproducibility and diagnostic contrasts, not statistical validation of the frozen 24-quarter outputs. See [`scripts/contingency_diagnostic.py`](../scripts/contingency_diagnostic.py) for an exact synthetic comparison showing how pair-summed marginals can suppress or flip a classification relative to distinct-report counting.

2. **Asymmetric Zero-Cell Clamping & Sparse-Table Instability:**

   [`compute_prr`](../src/detection.py) and [`compute_ror`](../src/detection.py) apply `.clip(lower=0.5)` **only to zero cells** rather than standard Haldane–Anscombe (`+0.5` to all four cells when any zero occurs). Across `2018Q1–2023Q4`, **`3,284` Evans signals have `c = 0`** and **`107` have `b = 0`**, producing extreme PRR spikes and wide log-normal intervals (e.g., Pentosan + *Retinal pigmentation* in `2022Q4`: `a=195, b=904, c=0 -> 0.5, d=482,544`, PRR `171,239.6`, 95% CI `[10,679.1, 2,745,841]`). Asymptotic log-normal CIs and Yates $\chi^2$ approximations also degrade when expected cell counts are `< 5`.

3. **Low-Count Variability (`39.65%` at `a = 3–4`):**

   Nearly two-fifths (`197,076 / 497,054`) of historical Evans signals depend on `a = 3` or `4` cases. Small-count signals are **not automatically false positives**, as genuine emerging risks begin with few reports; however, their PRR point estimates carry wide uncertainty bounds and high sampling variance.

4. **Multiple Comparisons Without Error Control:**

   Testing `7,752,616` drug–reaction–quarter hypotheses at fixed unadjusted thresholds (`PRR >= 2`, `chi2 >= 4`, `a >= 3`) without FDR or FWER adjustment guarantees substantial chance findings. Disproportionality acts solely as an exploratory screening filter.

5. **Unapplied Cross-Quarter Deduplication & Historical Retractions:**

   Contrary to the original docstring in `src/pipeline.py` (corrected during the retrospective audit), each quarter is analysed independently. Across `2018Q1–2023Q4`, `1,537,694` (`14.60%`) quarterly `DEMO` rows share `caseid`s with other quarters (follow-up version updates), potentially extending signal persistence across quarters. Additionally, FDA `DELETE` files remove cases retroactively (`21,930` cases present in `2018Q1–2023Q3` appear in `2021Q4–2023Q4` `DELETE` lists) and therefore resulted in `0` within-quarter removals (`clean.remove_deleted_cases` only checks the current quarter's `DELETE` list).

6. **Drug-Name Normalization & Substring Query Granularity:**

   Mapping via `prod_ai` splits salt forms (`RANITIDINE` vs `RANITIDINE HYDROCHLORIDE`) and fixed-dose combinations (`METFORMIN HYDROCHLORIDE\SITAGLIPTIN PHOSPHATE`). Historical [`temporal.py`](../src/temporal.py) mixes exact matching (`extract_drug_signals`, which matched `0` rows for `"METFORMIN"` and fell back to `27` combination strings, causing multi-point vertical lines in `timeline_metformin.png`, while dropping `RANITIDINE HYDROCHLORIDE` from `timeline_ranitidine_zantac.png`) with substring matching (`generate_summary_table` and [`noise_analysis.py`](../src/noise_analysis.py)). Similarly, grouping by single MedDRA `PT` fragments related diagnoses across evolving MedDRA versions.

### 3.2 Authoritative FAERS System Limitations & Untested Factors
- **Missing Exposure Denominators:** Absence of prescription/patient-exposure denominators precludes incidence or relative risk estimation and prevents separating broad-profile/high-volume drugs (e.g., *Tacrolimus*, *Adalimumab*) from reporting-volume artifacts.
- **Quarterly File Binning vs. Clinical Event Onset (`EVENT_DT`):** Signals are binned strictly by FDA QDE file quarter (`temporal.py`), not `event_dt` or reporting delay; partial dates (`FAQs.pdf` Q3) and submission lags were not audited.
- **FAERS System Discontinuities:** `FAQs.pdf` documents the `2021Q4` database modernization (with delayed `2021Q4` records deferred to `2022Q1`, multi-row `drug_seq_no` expansion for direct reports, and herbal `DRUGNAME`/`PROD_AI` shifts) and `2024Q1` exclusion of postmarket unapproved-drug study reports.
- **Non-`PS` Roles & Bayesian Shrinkage:** Secondary/interacting drugs (`SS`, `I`), reporter occupation/country stratification, and Bayesian shrinkage estimators (EBGM/MGPS, BCPNN/IC) were outside empirical scope.

---

## 4. Historical Case-Study & Figure Errata

Historical files in [`figures/`](../figures) (`case_study_summary.csv`, `findings_summary.txt`, and all PNG charts) are preserved unmodified as the frozen experimental record. The following errata govern their interpretation:

1. **Fluoroquinolones (`timeline_fluoroquinolones.png`, `case_study_summary.csv`):**
   - **Erratum:** The historical `>= 10 months (left-censored)` (`2018Q1`) early-detection entry is **withdrawn as an indicator of aortic complications**.
   - **Verified Cause:** `CASE_STUDIES[3]` queried `LEVOFLOXACIN` only (not the full fluoroquinolone class) and bundled `Tendon rupture` (a 2008 FDA boxed-warning risk) inside the relevant-reaction list. **`Tendon rupture`** triggered in **`2018Q1`** (`a=33`, PRR `24.6`). **`Aortic aneurysm` (`a=158`, PRR `135.5`) and `Aortic dissection` (`a=81`, PRR `162.5`) first met Evans criteria in `2018Q4`** — concurrent with the December 20, 2018 FDA safety communication (`Aortic rupture` peaked in `2019Q4` at `a=8`, PRR `373.6`).
2. **Ranitidine (`noise_stimulated_reporting.png`, `findings_summary.txt`):**
   - **Verified Metrics (`str.contains("RANITIDINE")`, pre `2018Q1–2020Q1` [9Q] vs. post `2020Q2–2023Q4` [15Q]):**
     - Quarterly historical Evans-positive signal pairs increased **`3.27×`** (`~3.3×`, `41.8 -> 136.4`/quarter).
     - Quarterly distinct reported MedDRA reactions increased **`1.49×`** (`~1.5×`, `499.6 -> 743.9`/quarter).
     - Quarterly total evaluated drug–reaction pairs increased **`1.42×`** (`652.9 -> 925.1`/quarter).
   - **Interpretation:** These track distinct reaction PTs and Evans-flagged signal pairs, **not** deduplicated adverse-event report volume. Stimulated reporting (notoriety bias) following the April 2020 FDA withdrawal request is a plausible contributing explanation alongside litigation or heightened awareness, not an experimentally established causal effect.
3. **Negative Controls (Levothyroxine, Omeprazole, Amlodipine):**
   - All three reference drugs produced Evans-positive pairs in `24/24` quarters (`5.10%`, `7.60%`, and `7.17%` of evaluated pairs, respectively), illustrating persistent background screening noise. Substring matching includes `6`, `15`, and `26` drug strings (including combination therapies). This exploratory check **does not estimate the overall false-positive rate of Evans criteria**.
4. **Valsartan & Metformin:** Retained solely as caveated historical examples (`Valsartan` driven by *Product contamination* recall reporting and mixed cancer PTs; `Metformin` dominated by pre-existing *Lactic acidosis* risk rather than NDMA, with `timeline_metformin.png` exhibiting multi-combination zig-zag artifacts).
5. **Retrospective Selection:** All five case studies were chosen after known FDA regulatory actions (`2018–2020`); none demonstrate prospective predictive capability.
