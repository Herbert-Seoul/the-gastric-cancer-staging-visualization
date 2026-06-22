"""
Gastric cancer staging visualizer backed by TCGA STAD clinical data.

This package provides tools for analyzing and visualizing TCGA gastric cancer
staging data, including Kaplan-Meier survival analysis and AJCC stage distributions.
"""

from __future__ import annotations

from pathlib import Path

# Package-level constants
BASE_DIR = Path(__file__).resolve().parent.parent
CONFIG_PATH_DEFAULT = BASE_DIR / "config.yaml"

# Import public API from submodules
from staging_visualization.config import (  # noqa: E402
    DEFAULT_CONFIG,
    Config,
    FileSettings,
    StageOrdering,
    Visualization,
    VisualizationFilenames,
    configure_logging,
    load_config,
    parse_args,
)
from staging_visualization.plotting import (  # noqa: E402
    plot_kaplan_meier,
    plot_stage_panels,
    plot_survival_by_stage,
    plot_tn_heatmap,
    print_summary,
)
from staging_visualization.preprocessing import (  # noqa: E402
    clean_stage_label,
    extract_status_text,
    is_event,
    load_cohort,
    normalize_tnm_code,
    preprocess,
    validate_required_columns,
)
from staging_visualization.schemas import PreprocessedCohortSchema  # noqa: E402
from staging_visualization.survival import (  # noqa: E402
    bootstrap_rmst_ci,
    build_survival_summary,
    compute_logrank_statistics,
    compute_rmst_by_stage,
)
from staging_visualization.utils import (  # noqa: E402
    deep_merge_dict,
    determine_category_order,
    ordered_counts,
    resolve_path,
)

__version__ = "1.0.0"

__all__ = [
    # Package metadata
    "__version__",
    # Constants
    "BASE_DIR",
    "CONFIG_PATH_DEFAULT",
    "DEFAULT_CONFIG",
    # Config types and functions
    "Config",
    "FileSettings",
    "StageOrdering",
    "Visualization",
    "VisualizationFilenames",
    "configure_logging",
    "load_config",
    "parse_args",
    # Schemas
    "PreprocessedCohortSchema",
    # Preprocessing
    "clean_stage_label",
    "normalize_tnm_code",
    "extract_status_text",
    "is_event",
    "validate_required_columns",
    "preprocess",
    "load_cohort",
    # Survival analysis
    "build_survival_summary",
    "compute_logrank_statistics",
    "bootstrap_rmst_ci",
    "compute_rmst_by_stage",
    # Plotting
    "plot_stage_panels",
    "plot_tn_heatmap",
    "plot_survival_by_stage",
    "plot_kaplan_meier",
    "print_summary",
    # Utilities
    "deep_merge_dict",
    "resolve_path",
    "ordered_counts",
    "determine_category_order",
    # CLI entrypoint
    "main",
]


def main() -> None:
    """CLI entrypoint - deferred import to avoid circular dependencies."""
    from staging_visualization.__main__ import main as _main

    _main()
