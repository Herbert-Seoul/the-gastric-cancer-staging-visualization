# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [1.0.0] - 2025-11-23

### Added
- Initial release with TCGA STAD visualization pipeline
- Kaplan-Meier survival analysis by AJCC stage with 95% confidence intervals
- Log-rank statistical testing with Benjamini-Hochberg FDR correction for pairwise comparisons
- Restricted Mean Survival Time (RMST) computation with bootstrap confidence intervals
- T×N stage heatmap visualization identifying high-burden subgroups (T3/N1, T3/N2)
- TNM staging distribution panels with patient counts
- Pandera schema validation for input data integrity
- Docker containerization for reproducible execution
- GitHub Actions CI/CD pipeline with Python 3.9, 3.10, 3.11, and 3.12 matrix testing
- Comprehensive type annotations with mypy validation
- Configurable YAML-based settings with CLI overrides
- Rotating file logging for audit trails

### Technical Notes
- Minimum group size threshold (n=15) balances statistical stability (~6 expected events per group at the cohort's ~40% event rate) against stage inclusion; see "Statistical Methods" in README.md for the full rationale
- Multiple testing correction uses Benjamini-Hochberg FDR (Benjamini & Hochberg, 1995)
- RMST bootstrap uses 1000 iterations by default for robust confidence intervals
