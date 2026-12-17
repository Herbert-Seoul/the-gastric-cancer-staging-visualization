# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Fixed
- Withdrew the headline "Stage IA 72.2 months, 6-fold survival gradient". The
  value rested on one patient who is not stage IA. Replaced by 12- and 24-month
  survival for stages I to IV with confidence intervals and numbers at risk.
- Removed the "TCGA validated" badge and the comparison with Liu et al. (2018).
  The quoted values could not be traced to the paper, and the patients are the same.
- Stated that the cohort mixes the 4th to 7th AJCC editions.
- Corrected the most frequent T/N combinations (T3N1, T3N0, T3N2).
- Stopped describing TCGA as a calibration target for KLASS.
- Corrected the explanation of censoring and the description of the data source.
- Removed references to a CI workflow that is not part of this repository.

## [1.0.0] - 2025-11-23

### Added
- Initial release with TCGA STAD visualization pipeline
- Kaplan-Meier survival analysis by AJCC stage with 95% confidence intervals
- Log-rank statistical testing with Benjamini-Hochberg FDR correction for pairwise comparisons
- Restricted Mean Survival Time (RMST) computation with bootstrap confidence intervals
- T×N stage heatmap visualization
- TNM staging distribution panels with patient counts
- Pandera schema validation for input data integrity
- Docker containerization for reproducible execution
- Comprehensive type annotations with mypy validation
- Configurable YAML-based settings with CLI overrides
- Rotating file logging for audit trails

### Technical Notes
- Minimum group size threshold (n=15) is a pragmatic choice; see "Statistical Methods" in README.md
- Multiple testing correction uses Benjamini-Hochberg FDR (Benjamini & Hochberg, 1995)
- RMST bootstrap uses 1000 iterations by default for robust confidence intervals
