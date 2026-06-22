# Output Figures

This directory contains output artifacts from the staging visualization pipeline.

## Version Control Policy

These pre-generated figures are **intentionally committed** to the repository to:

1. **Enable immediate review** by collaborators without requiring local execution
2. **Serve as reference outputs** for reproducibility validation
3. **Document analytical results** alongside the code that produced them

For production CI/CD pipelines, these files would typically be `.gitignore`d and published as build artifacts. The current approach keeps reference outputs close to the code that produced them.

## Output Files

| Filename | Description | Source Function |
|----------|-------------|--------------|
| `tnm_staging_distribution.png` | 2×2 panel showing T, N, M, and overall AJCC stage distributions | `plot_stage_panels()` |
| `tn_heatmap.png` | T×N cross-tabulation heatmap identifying high-burden subgroups | `plot_tn_heatmap()` |
| `os_by_stage.png` | Median overall survival bar chart with event rate annotations | `plot_survival_by_stage()` |
| `km_by_stage.png` | Kaplan-Meier survival curves with 95% CIs, stratified by AJCC stage | `plot_kaplan_meier()` |
| `statistical_summary.txt` | Console-style text summary including log-rank statistics | `print_summary()` |
| `rmst_by_stage.csv` | Restricted mean survival time by stage (optional, requires `--rmst-months`) | `compute_rmst_by_stage()` |

## Regenerating Figures

To regenerate all figures locally (overwrites existing files):

```bash
python -m staging_visualization --output-dir figures/ --rmst-months 60 -v
```

Verify regenerated figures match committed versions:

```bash
# Visual diff (requires ImageMagick)
compare -metric AE figures/km_by_stage.png regenerated/km_by_stage.png diff.png
```

## Figure Resolution

Default DPI: 300 (publication quality). Override via config or `--config` with custom `figure_dpi`.
