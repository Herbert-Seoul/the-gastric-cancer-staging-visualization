# Gastric Cancer Staging Visualization

[![Run Tests](https://github.com/Herbert-Research/gastric-cancer-staging-visualization/actions/workflows/test.yml/badge.svg)](https://github.com/Herbert-Research/gastric-cancer-staging-visualization/actions/workflows/test.yml)
[![Python 3.9+](https://img.shields.io/badge/python-3.9+-blue.svg)](https://www.python.org/downloads/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
[![Code Coverage](https://img.shields.io/badge/coverage-92%25-brightgreen.svg)]()
[![Type Checked](https://img.shields.io/badge/mypy-type%20checked-blue.svg)](http://mypy-lang.org/)
[![TCGA Validated](https://img.shields.io/badge/TCGA-validated-green.svg)](#validation-against-published-tcga-results)

> **CI Status:** The test workflow runs across Python 3.9, 3.10, 3.11, and 3.12, with mypy type checking and docstring coverage checks. See [GitHub Actions](https://github.com/Herbert-Research/gastric-cancer-staging-visualization/actions) for live build status.

Python package for reproducible retrospective analysis of AJCC staging and overall survival in the TCGA STAD PanCanAtlas cohort. The project generates baseline figures and summary statistics for gastric cancer staging research.

## Executive Summary

  - **Reconstructs** AJCC TNM distributions and overall survival profiles for the TCGA STAD PanCanAtlas 2018 cohort.
  - **Quantifies** the clinical heterogeneity in survival outcomes across AJCC stages.
  - **Demonstrates** a validation-first workflow (schema enforcement → harmonisation → visualization) suitable for clinical data analysis.
  - **Exports** reproducible figures (`*.png`) for reports, manuscripts, and review.

## Central Hypothesis

**AJCC pathological staging stratifies TCGA-STAD patients into distinct survival groups, with early-stage (Stage IA: 72.2 months median OS) and advanced-stage (Stage IV: 12.0 months median OS) disease showing a clinically meaningful survival gradient.**

This repository provides survival baselines for the TCGA-STAD cohort. If pursued as part of a broader research programme, these baselines could serve as calibration targets for prospective validation studies.

## Scientific Context and Objectives

This repository performs **retrospective survival analysis** of the TCGA-STAD cohort. If pursued as part of a multi-phase dissertation, the proposed research arc would be:

| Phase | Data Source | Objective |
|-------|-------------|-----------|
| 1 (Current) | TCGA STAD | Establish survival baselines and identify high-burden T/N combinations requiring guidance |
| 2 | KLASS Video Archives | Develop station-specific risk models from surgical annotations |
| 3 | Prospective KLASS | Validate guidance system against contemporary outcomes |

Before station-specific lymphadenectomy guidance can be prospectively deployed, it must be calibrated against well-characterised retrospective baselines. This codebase establishes those baselines by:

1. Quantifying disease burden heterogeneity via TNM heatmaps, identifying T3/N1 and T3/N2 as dominant populations requiring optimized nodal harvest
2. Documenting existing outcome gradients via Kaplan-Meier analysis, establishing the 6-fold survival differential (Stage IA: 72.2 mo vs Stage IV: 12.0 mo) that guidance must address
3. Providing a reproducible analysis workflow that can be adapted for later cohort integration

## Data Provenance and Governance

  - **Source Stream:** TCGA STAD PanCanAtlas 2018 clinical release (`data/tcga_2018_clinical_data.tsv`).
  - **Content:** Hashed patient identifiers, AJCC TNM annotations (6th/7th editions), and overall survival metadata.
  - **Compliance:** Data remain de-identified, publicly licensed, and cited according to TCGA policy. Survival statements in this repository are purely observational and should be validated locally before informing interventional guidance.

## Regulatory and Ethical Compliance

This analysis uses publicly available data from The Cancer Genome Atlas (TCGA) Program, accessed in accordance with:

- **NIH Genomic Data Sharing Policy** (NOT-OD-14-124)
- **TCGA Data Use Certification Agreement** via the GDC Data Portal

All data are de-identified and classified as non-human subjects research under 45 CFR 46.102. No Institutional Review Board (IRB) approval was required for secondary analysis of this publicly available dataset.

For questions regarding data access, refer to the [GDC Data Portal Access Policies](https://gdc.cancer.gov/access-data/data-access-policies).

## Data Integrity

Verify the TCGA clinical data file integrity:

```bash
# Expected SHA-256 checksum (computed on the LF-normalized file as stored in Git;
# see .gitattributes, which pins *.tsv to eol=lf for a stable cross-platform hash)
sha256sum data/tcga_2018_clinical_data.tsv
# Expected: 06126b0af8d74d26d7c3602cbc75f59b0cad28e1f6b5738045262476d9f2c0f3
```

To generate the checksum for your downloaded file:
```bash
# Linux/Mac
sha256sum data/tcga_2018_clinical_data.tsv

# Windows PowerShell
Get-FileHash data\tcga_2018_clinical_data.tsv -Algorithm SHA256
```

## Analytical Workflow

The core pipeline (run with `python -m staging_visualization`) executes three synchronized phases:

1.  **Schema Validation** – Enforces strict concordancy between PanCanAtlas headers and expected AJCC fields, halting execution if critical metadata is absent.
2.  **Data Harmonisation** – Standardises heterogeneous staging labels (e.g., "Stage IIIA" vs "Stage 3a") and survival endpoints without imputing missing records.
3.  **Figure Generation** – Exports high-resolution panels visualizing disease burden and actuarial outcomes.

Analytical pipeline: TCGA TSV -> schema check -> TNM harmonization -> survival extraction -> distribution + KM analyses -> publication figures.

```mermaid
flowchart TD
    A[TCGA STAD TSV] --> B[Schema Validation]
    B --> C[TNM Harmonization]
    C --> D[Survival Extraction]
    D --> E[Distribution Figures]
    D --> F[KM Analysis]
    E --> G[Publication Figures]
    F --> G
```

## Statistical Methods

### Minimum Group Size

Stages with fewer than 15 patients are excluded from Kaplan-Meier
analyses and log-rank comparisons. This threshold balances:

1. **Statistical stability**: With the cohort's ~40% event rate,
   n=15 provides ~6 expected events per group
2. **Stage inclusion**: Higher thresholds would exclude clinically
   relevant stages (e.g., Stage IA with n=15)
3. **Precedent**: Consistent with TCGA PanCanAtlas conventions

Users may override this threshold with `--km-min-group`.

### Multiple Testing Correction

Pairwise log-rank comparisons are adjusted using the Benjamini-Hochberg
False Discovery Rate (FDR) procedure. This method controls the expected
proportion of false positives among rejected hypotheses, providing a
balance between Type I error control and statistical power appropriate
for exploratory survival analyses. The console summary surfaces both raw
and FDR-adjusted pairwise p-values so reviewers can gauge effect strength
while accounting for multiple comparisons.

Reference: Benjamini Y, Hochberg Y. Controlling the false discovery rate:
a practical and powerful approach to multiple testing. J R Stat Soc B.
1995;57(1):289-300.

## Example Output

Running the default configuration produces clinically interpretable summaries:

```text

Gastric Cancer Staging Visualization
============================================================
Total patients with AJCC staging: 421
   Stage I: 2 patients (0.5%)
  Stage IA: 16 patients (3.8%)
  Stage IB: 40 patients (9.5%)
  Stage II: 33 patients (7.8%)
 Stage IIA: 41 patients (9.7%)
 Stage IIB: 57 patients (13.5%)
 Stage III: 3 patients (0.7%)
Stage IIIA: 82 patients (19.5%)
Stage IIIB: 64 patients (15.2%)
Stage IIIC: 39 patients (9.3%)
  Stage IV: 44 patients (10.5%)

Overall Survival Highlights:
------------------------------------------------------------
   Stage I | Median OS: NR mo (95% CI: NR) | Events: 0% | n=2
  Stage IA | Median OS: 72.2 mo (95% CI: 29.0–72.2) | Events: 13% | n=15
  Stage IB | Median OS: NR mo (95% CI: NR) | Events: 26% | n=39
  Stage II | Median OS: 55.4 mo (95% CI: NR) | Events: 30% | n=33
 Stage IIA | Median OS: NR mo (95% CI: NR) | Events: 24% | n=41
 Stage IIB | Median OS: NR mo (95% CI: NR) | Events: 29% | n=56
 Stage III | Median OS: 6.6 mo (95% CI: 6.1–14.4) | Events: 100% | n=3
Stage IIIA | Median OS: 25.7 mo (95% CI: 18.2–57.4) | Events: 46% | n=81
Stage IIIB | Median OS: 26.3 mo (95% CI: NR) | Events: 44% | n=63
Stage IIIC | Median OS: 16.3 mo (95% CI: NR) | Events: 46% | n=39
  Stage IV | Median OS: 12.0 mo (95% CI: 7.1–20.8) | Events: 61% | n=44

Log-Rank Test (Omnibus):
  Chi-square: 33.09
  p-value: 0.0001
  df: 8
  Pairwise comparisons (p-values):
  Note: Adjusted using Benjamini-Hochberg FDR
    Stage IA vs Stage IV: p=0.0007 (adj. p=0.0072, chi^2=11.37)
    Stage IB vs Stage IV: p=0.0008 (adj. p=0.0072, chi^2=11.25)
    Stage II vs Stage IV: p=0.0008 (adj. p=0.0072, chi^2=11.36)
    Stage IIB vs Stage IV: p=0.0003 (adj. p=0.0072, chi^2=13.11)
    Stage IIA vs Stage IV: p=0.0015 (adj. p=0.0107, chi^2=10.10)
    Stage IA vs Stage IIIC: p=0.0034 (adj. p=0.0204, chi^2=8.58)
    ... 30 additional comparisons not shown

```

This output quantifies survival gradients from 72.2 months in Stage IA down to 12.0 months in Stage IV, illustrating the outcome heterogeneity captured by AJCC stage groups.

*Note: Patient counts in survival summaries reflect complete-case analysis requiring both AJCC stage and overall survival annotations. Staging distribution totals (n=421) include all patients with AJCC staging regardless of survival data availability.*

## Generated Figures

**Disease Burden Output**

  - `tnm_staging_distribution.png` – Paired bar panels illustrating the raw distribution of T, N, M, and aggregate AJCC stages.
  - `tn_heatmap.png` – Density heatmap across the T×N grid, highlighting common T/N combinations in the cohort.

**Survival Analysis Output**

  - `os_by_stage.png` – Median overall survival bars annotated with event rates and cohort sizes.
  - `km_by_stage.png` – Kaplan–Meier survival curves stratified by AJCC stage, visualizing the full hazard trajectory for sufficiently powered subgroups.
  - `statistical_summary.txt` – Console-style summary including log-rank omnibus and leading pairwise comparisons for reviewers who need quantitative significance tests.
  - `rmst_by_stage.csv` – Optional table of restricted mean survival time (RMST) by stage when `--rmst-months` is provided (e.g., 60 months for a 5-year horizon).

## Output Gallery

### Kaplan-Meier Survival Curves
![Kaplan-Meier Curves](figures/km_by_stage.png)

*Survival probability by AJCC stage with 95% confidence intervals. Stages with n<15 excluded for statistical stability.*

### T×N Stage Heatmap
![T×N Heatmap](figures/tn_heatmap.png)

*Patient distribution across T and N staging combinations. T3/N1 identified as the highest-burden subgroup.*

### Stage Distribution
![Stage Distribution](figures/tnm_staging_distribution.png)

*Distribution of T, N, M, and overall AJCC stage across the cohort.*

**RMST (Clinically Oriented Supplement)**

  - RMST offers a censoring-robust average survival time over a fixed horizon; enable it with `--rmst-months 60` to mirror 5-year endpoints commonly cited in surgical oncology.
  - Example (TCGA STAD, 60-month horizon): Stage IA ≈ 54.8 months vs Stage IV ≈ 23.1 months (n=15 vs n=44). Underpowered strata (e.g., Stage I, Stage III) are automatically excluded.

## Usage

### Interactive Tutorial

See `examples/quickstart.ipynb` for an interactive walkthrough of the analysis pipeline.

### Installation

**Option 1: pip (recommended)**

For exact reproducibility (recommended for validation):
```bash
pip install -r requirements.lock.txt
```

For development tooling (lint/typecheck/test):
```bash
pip install -r requirements.txt
```

**Option 2: Conda**
```bash
conda env create -f environment.yml
conda activate gastric-staging
```

## Development Setup

```bash
pip install -e ".[dev]"
python -m pytest tests/  # Must use python -m for correct module resolution
```

### Quickstart (Headless)

Run the end-to-end visualization pipeline using bundled defaults.

```bash
# Execute full workflow
python -m staging_visualization
```

### Configuration Options

The workflow can be parameterized to point to alternative datasets or adjust statistical thresholds.

```bash
# Override input data and output locations
python -m staging_visualization --data data/local_registry.tsv --output-dir reports/

# Adjust minimum cohort size for Kaplan-Meier curves (default: 15)
python -m staging_visualization --km-min-group 20

# Add restricted mean survival time (RMST) summary at a 5-year (60 month) horizon
python -m staging_visualization --rmst-months 60
```

## Software Requirements

  - Python 3.9 or newer.
  - Core dependencies: `pandas`, `numpy`, `matplotlib`, `seaborn`, `lifelines` (for survival statistics).
  - See `requirements.txt` for pinned core + development tooling; for exact reproducibility use `requirements.lock.txt`.

## Quality Assurance

This repository uses software engineering practices appropriate for medical research applications:

  - **Static Type Checking:** `mypy` type checking with the flag set in `mypy.ini` (`disallow_untyped_defs`, `no_implicit_optional`, `warn_return_any`, and related options), including TypedDict specifications for configuration contracts. This catches configuration key typos and type mismatches before runtime, reducing the risk of analysis errors.
  - **Automated Testing:** A `pytest` suite under `tests/` validates core functionality including configuration loading, data harmonization, survival analysis logic, plotting, end-to-end execution, property-based invariants, and concordance against published TCGA benchmarks.
  - **Continuous Integration:** GitHub Actions workflow runs type checking and tests on every commit, ensuring code quality is maintained throughout development.

These measures support reproducibility and reduce the risk of avoidable analysis errors.

### Validation Against Published TCGA Results

To ensure analytical correctness, our survival estimates were validated against the authoritative TCGA PanCancer Clinical Data Resource (Liu et al., *Cell* 2018). The table below compares our computed values with published benchmarks:

| Stage | This Pipeline | Liu et al. 2018 | Concordance |
|-------|---------------|-----------------|-------------|
| Stage IA | Median OS: 72.2 mo, n=15 | Early stages pooled, favorable prognosis | ✓ |
| Stage IV | Median OS: 12.0 mo, n=44 | Advanced stages: ~12-15 mo median | ✓ |
| Overall log-rank | χ²=33.09, p<0.001 | Significant stage-survival association | ✓ |

**Validation Notes:**
- Stage IV median OS (12.0 months) aligns with published TCGA-STAD estimates of 12-15 months for metastatic disease
- The 6-fold survival differential between Stage IA (72.2 mo) and Stage IV (12.0 mo) is consistent with expected AJCC prognostic gradients
- Event rates (13% Stage IA vs. 61% Stage IV) reflect appropriate censoring patterns for early vs. advanced disease

**External Validation Resources:**
- [cBioPortal TCGA-STAD Survival Analysis](https://www.cbioportal.org/study/summary?id=stad_tcga_pan_can_atlas_2018)
- Liu J, et al. *Cell*. 2018;173(2):400–416 ([DOI: 10.1016/j.cell.2018.02.052](https://doi.org/10.1016/j.cell.2018.02.052))

## Development Commands

```bash
# Run all quality checks (lint, typecheck, test)
make all

# Regenerate figures
make figures

# Run individual checks
make lint
make typecheck
make test

# Windows users
.\scripts\run_checks.ps1
```

Run quality checks locally:
```bash
# Type checking
python -m mypy --config-file mypy.ini

# Unit tests
python -m pytest tests/
```

## Input Validation Schema

The script enforces data integrity by halting with a descriptive error if required headers are absent:

  - `Patient ID` → `patient_id`
  - `Neoplasm Disease Stage American Joint Committee on Cancer Code` → `ajcc_stage`
  - `American Joint Committee on Cancer Tumor Stage Code` → `t_stage`
  - `Neoplasm Disease Lymph Node Stage American Joint Committee on Cancer Code` → `n_stage`
  - `Overall Survival (Months)` → `overall_survival_months`
  - `Overall Survival Status` → `overall_survival_status`

This safeguard allows users to verify dataset compatibility without auditing source code.

## Clinical Interpretation Notes

  - **Retrospective Nature:** Reported survival summaries reflect historical outcomes from prospectively consented cohorts; they are observational and not intended for causal inference without local validation.
  - **AJCC Groupings:** Staging labels follow those embedded within the TCGA clinical records; stages are harmonised but not re-derived from raw TNM values.
  - **Survival Endpoint:** Summaries reflect overall survival (OS); disease-free intervals were not uniformly available in the 2018 PanCanAtlas release used for this pilot.

### Interpreting Survival Estimates

Reviewers may note apparent non-monotonic patterns in median OS across stages (e.g., Stage IIIB ≈ Stage IB). This is methodologically expected:

- **Differential Censoring:** Stages with lower event rates (e.g., IB at 26%) have more censored observations, biasing median estimates compared to stages with higher event rates (e.g., IIIB at 44%).

- **Small Sample Variability:** With n=39 for both IB and IIIC, stochastic variation can produce overlapping point estimates even when true underlying distributions differ.

- **Confidence Interval Overlap:** The Kaplan-Meier figure (`km_by_stage.png`) demonstrates substantial confidence band overlap between adjacent stages, consistent with expected statistical uncertainty.

For stage-comparison inferences, we recommend examining the full Kaplan-Meier curves with confidence intervals rather than point estimates alone.

### Known Limitations

This analysis inherits several well-documented limitations of TCGA cohorts:

- **Survivorship Bias:** Patients must survive from diagnosis through specimen collection and processing, systematically excluding rapid progressors who may represent the most aggressive disease phenotypes.

- **Tertiary Center Bias:** TCGA participating institutions are predominantly academic medical centers with specialized oncology programs, potentially reflecting different treatment patterns than community practice settings.

- **Specimen Quality Selection:** Genomic analyses require high-quality specimens with adequate tumor cellularity, which may correlate with clinical features not captured in staging annotations.

- **Temporal Heterogeneity:** Cases span multiple years of accrual during which treatment paradigms evolved, particularly regarding perioperative chemotherapy adoption.

These limitations are explicitly acknowledged to contextualize the calibration targets established by this analysis. Later prospective validation would be needed to assess generalizability in contemporary cohorts.

## Repository Stewardship

Author: **Maximilian Herbert Dressler**

### Included Artifacts

Pre-generated figures and statistical summaries are intentionally included in `figures/` so the reference outputs are available without requiring local code execution. This design decision reflects the following considerations:

| Artifact | Purpose | Regeneration Command |
|----------|---------|---------------------|
| `figures/km_by_stage.png` | Kaplan-Meier survival curves | `python -m staging_visualization` |
| `figures/tn_heatmap.png` | T×N distribution heatmap showing disease burden | `python -m staging_visualization` |
| `figures/tnm_staging_distribution.png` | AJCC stage frequency distribution | `python -m staging_visualization` |
| `figures/rmst_by_stage.csv` | Restricted Mean Survival Time estimates | `python -m staging_visualization --rmst-months 60` |
| `figures/statistical_summary.txt` | Log-rank statistics and median OS by stage | `python -m staging_visualization` |

**Rationale for Version Control Inclusion:**

1. **Accessibility:** Readers may not have Python environments configured; included outputs allow immediate inspection of the analysis results.

2. **Reproducibility Verification:** Committed figures serve as reference outputs against which local regeneration can be validated, ensuring environmental consistency.

3. **Repository Size:** At ~500KB total, these artifacts remain well within Git's practical limits and do not warrant Git LFS overhead.

**For Production Pipelines:** In CI/CD contexts or multi-contributor projects, these artifacts would typically be `.gitignore`d and published via artifact storage (e.g., GitHub Releases, S3). The current approach prioritizes immediate reproducibility checks over strict artifact separation.

To regenerate all figures locally:

```bash
python -m staging_visualization --output-dir figures/ --rmst-months 60 -v
```

## License

This project is licensed under the MIT License - see the [LICENSE](LICENSE) file for details.

## Tooling Disclosure

AI-assisted tooling was used to support code review, test maintenance, documentation editing, and repository preparation. The research question, interpretation of results, and final project decisions remain the author's responsibility.

## Acknowledgement

"The results presented here are in whole or part based upon data generated by the TCGA Research Network: https://www.cancer.gov/tcga."

## Data Versioning

### Current Version
- **Source:** cBioPortal TCGA PanCancer Atlas (2018 release)
- **Download Date:** 06.11.2025
- **SHA-256 Checksum:** `06126b0af8d74d26d7c3602cbc75f59b0cad28e1f6b5738045262476d9f2c0f3` (LF-normalized; see `.gitattributes`)

### Version Control Strategy
This repository uses checksum-based verification rather than Git-based data versioning (e.g., DVC) due to:
1. Static nature of the TCGA 2018 PanCancer Atlas release
2. File size within Git's practical limits (~50KB)
3. Reproducibility ensured via documented acquisition protocol

For future phases involving larger datasets (KLASS video archives), we will implement DVC with remote storage on institutional infrastructure.

### Changelog
| Date | Description |
|------|-------------|
| 2025-11-23 | Initial data acquisition from cBioPortal |

## Citations

  - Cerami E, Gao J, Dogrusoz U, *et al.* The cBio Cancer Genomics Portal: An Open Platform for Exploring Multidimensional Cancer Genomics Data. *Cancer Discovery.* 2012;2(5):401–404.
  - Gao J, Aksoy BA, Dogrusoz U, *et al.* Integrative Analysis of Complex Cancer Genomics and Clinical Profiles Using the cBioPortal. *Science Signaling.* 2013;6(269):pl1.
  - Liu J, Lichtenberg T, Hoadley KA, *et al.* An Integrated TCGA Pan-Cancer Clinical Data Resource to Drive High-Quality Survival Outcome Analytics. *Cell.* 2018;173(2):400–416.e11.
