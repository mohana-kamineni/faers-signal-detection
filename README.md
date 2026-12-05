# Drug Safety Signal Detection from FDA FAERS Data

> **Core Research Question**: How early and how reliably do historical statistical disproportionality screening signals (PRR/ROR) appear in FDA FAERS quarterly data for drugs later subject to regulatory action — and what reporting biases and methodological constraints limit their interpretation?

[![Python](https://img.shields.io/badge/Python-3.10%2B-blue.svg)](https://www.python.org/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
[![Data: FDA FAERS](https://img.shields.io/badge/Data-FDA%20FAERS%20(2018--2023)-green.svg)](https://fis.fda.gov/extensions/FPD-QDE-FAERS/FPD-QDE-FAERS.html)
[![Evaluated Pairs](https://img.shields.io/badge/Evaluated%20Pairs-7.75M%20(24%20Quarters)-orange.svg)]()

---

## Executive Summary & Scope

This is a **retrospective, exploratory pharmacovigilance study** examining spontaneous adverse-event data from the U.S. FDA Adverse Event Reporting System (FAERS) across **24 calendar quarters (`2018Q1–2023Q4`)**. It evaluates how quarterly disproportionality screening behaves around five well-known FDA safety actions and investigates major sources of signal instability—low case counts, post-action reporting surges, reporting-volume concentration, and background screening persistence in negative controls.

* **Data Scale (`2018Q1–2023Q4`):** `10,530,937` raw quarterly `DEMO` report snapshots (`10,530,935` post-within-quarter deduplication; `8,993,243` globally unique `caseid`s across the 24 quarters; `10,530,020` Primary Suspect `DRUG` records; `34,537,584` `REAC` records), yielding **`7,752,616` evaluated `(drug, reaction, quarter)` pairs** (`5,135` unique `drug_normalized` strings, `20,929` unique MedDRA Preferred Terms). *(Note: A local `2024Q1` extract containing `334,887` pairs lacked `quarter` metadata in cached form and was silently omitted by downstream `.dropna(subset=["quarter"])` filtering; `2018Q1–2023Q4` is preserved as the reported historical baseline, and subsequent updates introduce strict `quarter` validation guards.)*
* **Historical Screening Outputs:** Using Evans criteria ($\text{PRR} \ge 2$, Yates $\chi^2 \ge 4$, $a \ge 3$), the historical pipeline flagged **`497,054` (`6.411%`)** drug–reaction–quarter pairs (`6.416%` unweighted quarterly mean), of which **`39.65%` (`197,076 / 497,054`, rounded to `40%` in summary printouts)** rely on $a \in \{3, 4\}$ cases.

> [!IMPORTANT]
> **Material Methodological Limitation (Contingency Marginals):** Historical 24-quarter outputs in `figures/` were computed by [`src/detection.py`](src/detection.py), where marginal totals (`a+b` and `a+c`) sum `(drug, reaction)` pair counts rather than distinct `primaryid` reports while `N` equals distinct `primaryid` reports. This inflates marginals on multi-reaction and multi-PS reports (e.g., in `2022Q4`, Tacrolimus pair-sum `drug_total` is `4,480` vs. `1,299` distinct reports). **Accordingly, the `497,054` historical Evans-positive outputs have NOT been independently re-validated under distinct-report-level marginals.** See [`scripts/contingency_diagnostic.py`](scripts/contingency_diagnostic.py) and [`docs/provenance_and_limitations.md`](docs/provenance_and_limitations.md) for a reproducible diagnostic and full analysis.

---

## Historical Case-Study Summary & Errata

Five drugs with known FDA actions (`2018–2020`) were selected retrospectively. Historical artifacts in [`figures/case_study_summary.csv`](figures/case_study_summary.csv) and [`figures/findings_summary.txt`](figures/findings_summary.txt) are preserved verbatim for provenance; **critical errata apply to Fluoroquinolones and Ranitidine as noted below.**

| Category | Drug | Tracked Endpoint / Reaction | FDA Regulatory Action | Action Date | Historical Table Entry | Verified Audit Interpretation |
|---|---|---|---|---|---|---|
| **Primary** | **Pentosan (Elmiron)** | Retinal pigmentation / Maculopathy | Label warning for retinal damage | 2020-06 | `2018Q4` (**19 months before action**; Peak PRR `171,239.6`) | `Maculopathy` signaled in `2018Q4` (`a=7`, PRR `752.3`). Peak PRR `171,239.6` (`2022Q4`, *Retinal pigmentation*, `a=195`) reflects asymmetric `c=0 -> 0.5` clamping (`95% CI: [10,679.1, 2,745,841]`). |
| **Primary** *(Erratum)* | **Fluoroquinolones (`LEVOFLOXACIN` only)** | Aortic dissection / rupture | Safety communication on aortic risks | 2018-12 | `2018Q1` (`>=10 months`, left-censored; Peak PRR `373.6`) | **Early aortic-signal claim withdrawn:** `2018Q1` triggered on **`Tendon rupture`** (2008 boxed warning). **`Aortic aneurysm` (`a=158`) and `Aortic dissection` (`a=81`) first signaled in `2018Q4`**, concurrent with the Dec 2018 alert. |
| **Primary** | **Ranitidine (Zantac)** | Oesophageal / gastric carcinoma | Market withdrawal request | 2020-04 | `2019Q3` (**8 months before action**; Peak PRR `412.5`) | `Neoplasm malignant` signaled in `2019Q3` (`RANITIDINE HYDROCHLORIDE`, `a=8`); specific GI/bladder cancers signaled in `2019Q4`. Post-withdrawal changes reflect signal-pair / PT counts, not raw report counts (see below). |
| *Caveated* | *Valsartan* | Product contamination / cancer terms | Voluntary recall (NDMA impurity) | 2018-07 | `2018Q2` (`2 months before action`; Peak PRR `76.1`) | Combination *Neoplasm malignant* (`a=4`) in `2018Q2`; *Product contamination* (`2018Q4`, peak `2021Q3`) reflects post-recall reporting rather than clinical emergence. |
| *Caveated* | *Metformin* | Lactic acidosis / NDMA terms | Investigation of NDMA impurity | 2020-05 | `2018Q1` (`>=27 months`; Peak PRR `223.6`) | Dominated by *Lactic acidosis* (long-standing boxed warning), not NDMA carcinogenicity. Retained for reporting transparency. |

*All evaluations are retrospective (`2018Q1–2023Q4`) on known regulatory targets and do not establish prospective predictive capability. Historical Evans counts in the table above reflect pair-summed marginals (`src/detection.py`) and have not been re-validated under consistent report-level contingency definitions.*

> [!WARNING]
> **Errata on Preserved Historical Outputs ([`case_study_summary.csv`](figures/case_study_summary.csv) & [`findings_summary.txt`](figures/findings_summary.txt)):**
> 1. **Fluoroquinolones:** The `2018Q1` (`>=10 months`) entry reflects `Tendon rupture` (2008 warning) on `LEVOFLOXACIN` only; aortic events (`Aortic aneurysm`, `Aortic dissection`) first signaled in **`2018Q4`** (concurrent with the Dec 2018 FDA alert).
> 2. **Ranitidine:** Reported `~3.3×` (`3.27×`) and `1.5×` (`1.49×`) post-withdrawal shifts measure quarterly **Evans signal pairs** and **distinct reaction PTs**, not raw adverse-event report counts.

---

## Key Visual Evidence & Reconciled Findings

### 1. Pentosan Polysulfate (Elmiron) & Retinal Toxicity
* Evans screening signals for *Maculopathy* appeared in **`2018Q4`** (`a=7`, PRR `752.3`), `19` months before the June 2020 FDA label warning. Extremely high `PRR` values in later quarters (`171,239.6` in `2022Q4`) illustrate both specific clinical reporting concentration and asymmetric zero-cell clamping (`c=0` clipped to `0.5` only in the `c` cell).

![Pentosan Signal Timeline](figures/timeline_pentosan_polysulfate_elmiron.png)

### 2. Fluoroquinolones (`LEVOFLOXACIN`) & Aortic Events *(Erratum)*

> [!WARNING]
> **Erratum Adjacent to Preserved Figure:** Do **not** read `2018Q1` below as early detection of aortic risks. `CASE_STUDIES[3]` queried **`LEVOFLOXACIN` only** and triggered in `2018Q1` on **`Tendon rupture`** (an older 2008 boxed warning). **`Aortic dissection` (`a=81`) and `Aortic aneurysm` (`a=158`) first met Evans screening thresholds in `2018Q4`**, the same quarter as the December 20, 2018 FDA safety communication (`Aortic rupture` peaked in `2019Q4`).

![Fluoroquinolones Signal Timeline](figures/timeline_fluoroquinolones.png)

### 3. Ranitidine (Zantac) Post-Action Surge & Metric Definitions *(Metric Clarification)*

> [!WARNING]
> **Metric Clarification Adjacent to Preserved Figure:** Post-withdrawal comparisons (`2018Q1–2020Q1`, 9Q vs. `2020Q2–2023Q4`, 15Q across `str.contains("RANITIDINE")`) quantify **Evans-positive signal pairs (`3.27×`, `41.8 -> 136.4/qtr`)**, **distinct reported MedDRA PTs (`1.49×`, `499.6 -> 743.9/qtr`)**, and **total evaluated pairs (`1.42×`, `652.9 -> 925.1/qtr`)** — **not** deduplicated adverse-event case volume. Stimulated reporting is a plausible contributor alongside litigation and heightened clinical awareness, not a proven causal effect.

![Ranitidine Signal Timeline](figures/timeline_ranitidine_zantac.png)

### 4. Signal Instability & Negative Controls
* **Low Case Counts:** **`39.65%` (`197,076 / 497,054`)** of historical Evans signals have $a \in \{3, 4\}$. Low-count signals are **not automatically false positives**, but carry wide confidence intervals and high variance.
* **Negative Controls:** Three widely prescribed reference drugs without major FDA withdrawals/safety recalls in `2018–2024` (**levothyroxine**, **omeprazole**, **amlodipine**) generated Evans-positive pairs in **`24/24` quarters** (`5.10%`, `7.60%`, and `7.17%` of evaluated pairs, respectively; matching `6`, `15`, and `26` `drug_normalized` strings including combinations). This illustrates persistent background screening signals and confirms that disproportionality requires clinical adjudication; it **does not estimate an overall false-positive rate**.

---

## Reproducibility, Pipeline Safeguards, and Testing

### Data Attribution, Rights & Exclusion Policy
* **FDA Data & Third-Party MedDRA Distinction:** Raw [FDA FAERS Quarterly Data Extracts](https://fis.fda.gov/extensions/FPD-QDE-FAERS/FPD-QDE-FAERS.html) are U.S. government public-domain records (`17 U.S.C. § 105`; FDA attribution encouraged, subject to FDA non-causation and non-incidence disclaimers). Embedded reaction (`PT`) and indication (`INDI_PT`) terms originate from **MedDRA**, which remains subject to third-party **ICH/MSSO intellectual property rights**. Full licensing details appear in [`docs/provenance_and_limitations.md`](docs/provenance_and_limitations.md).
* **Licence & Git Exclusion Policy:** The repository's MIT [LICENSE](LICENSE) applies **strictly to original code and documentation authored in this repository**, not to FDA files or third-party MedDRA terminology. Raw (`data/raw/`) and processed (`data/processed/`) datasets remain excluded from Git via [`.gitignore`](.gitignore).

### Pipeline Safeguards & Diagnostic Verification
* [`src/pipeline.py`](src/pipeline.py) defaults explicitly to `2018Q1–2023Q4` (`HISTORICAL_START_QUARTER`, `HISTORICAL_END_QUARTER`), clarifies within-quarter-only deduplication (`14.60%` cross-quarter `caseid` overlap unmerged), and validates `quarter` metadata so missing or mismatched cached labels cannot be silently dropped downstream. [`src/temporal.py`](src/temporal.py) and [`src/noise_analysis.py`](src/noise_analysis.py) likewise fail loudly on missing `quarter` metadata.
* [`scripts/contingency_diagnostic.py`](scripts/contingency_diagnostic.py) runs a small 26-report synthetic validity diagnostic contrasting `src/detection.py` pair-summed marginals against report-level 2×2 counts. **It is a synthetic diagnostic only — not a full-dataset reanalysis or validation of the historical 24-quarter outputs.**

### Setup & Offline Execution
```bash
# 1. Create virtual environment and install dependencies
python -m venv .venv
.venv\Scripts\activate      # Windows (or source .venv/bin/activate on Linux/macOS)
pip install -r requirements.txt

# 2. Run synthetic contingency-table diagnostic (no FDA data required)
python scripts/contingency_diagnostic.py

# 3. Run automated offline unit & reference tests (no FDA downloads required)
python -m unittest discover -s tests -v
# Or with pytest (when installed in the active environment):
pytest -v

# 4. Full historical pipeline (optional; downloads multi-GB FDA ZIPs to data/raw/)
python src/pipeline.py
python src/temporal.py
python src/noise_analysis.py
```

---

## Repository Structure

```
faers-signal-detection/
├── docs/
│   └── provenance_and_limitations.md     # Data provenance, licensing, limitations & errata
├── figures/                              # Preserved historical plots & summary tables
├── scripts/
│   └── contingency_diagnostic.py         # Synthetic pair-sum vs. report-level 2x2 diagnostic
├── src/
│   ├── __init__.py
│   ├── download.py                       # FDA FAERS ZIP fetcher
│   ├── ingest.py                         # $-delimited ASCII table loader
│   ├── clean.py                          # Within-quarter dedup, prod_ai mapping (97.95% all / 100.00% PS)
│   ├── detection.py                      # Historical pair-summed 2x2 PRR/ROR/chi2 implementation
│   ├── pipeline.py                       # Multi-quarter orchestrator with quarter metadata guards
│   ├── temporal.py                       # Quarterly case-study timeline analysis
│   └── noise_analysis.py                 # Low-count, stimulated reporting & negative-control checks
├── tests/
│   └── test_faers_pipeline.py            # Offline synthetic-data unit & diagnostic tests
├── .gitignore
├── LICENSE                               # MIT License (code & original documentation)
├── README.md
└── requirements.txt
```

---

## Authorship & Documentation Links

* **Authorship:** Individual research and software engineering project by Mohana Kamineni.
* **Detailed Provenance, Licensing & Methodological Limitations:** [`docs/provenance_and_limitations.md`](docs/provenance_and_limitations.md)
* **Contingency-Table Validity Diagnostic:** [`scripts/contingency_diagnostic.py`](scripts/contingency_diagnostic.py)
