"""Configuration handling for gastric cancer staging visualization."""

from __future__ import annotations

import argparse
import copy
import logging
from logging.handlers import RotatingFileHandler
from pathlib import Path
from typing import Any, Optional, TypedDict, cast

import yaml

from staging_visualization.utils import deep_merge_dict, get_base_dir, resolve_path

logger = logging.getLogger(__name__)


class FileSettings(TypedDict):
    """Filesystem defaults for input data, output directory, and figure DPI."""

    default_data_path: Path
    default_output_dir: Path
    figure_dpi: int


class StageOrdering(TypedDict):
    """Preferred display ordering for AJCC overall, T, N, and M stage labels."""

    ajcc_stages: list[str]
    t_stages: list[str]
    n_stages: list[str]
    m_stages: list[str]


class VisualizationFilenames(TypedDict):
    """Output filenames for each generated figure and summary artifact."""

    stage_distribution: str
    tn_heatmap: str
    survival_by_stage: str
    km_by_stage: str
    rmst_by_stage: str
    statistical_summary: str


class Visualization(TypedDict):
    """Visualization settings: Kaplan-Meier minimum group size and output filenames."""

    km_min_group_size: int
    filenames: VisualizationFilenames


class AnalysisSettings(TypedDict):
    """Analysis settings, including the random seed for reproducible bootstrapping."""

    random_seed: int


class Config(TypedDict):
    """Fully resolved configuration contract consumed across the pipeline."""

    file_settings: FileSettings
    column_mapping: dict[str, str]
    reverse_column_mapping: dict[str, str]
    required_columns: tuple[str, ...]
    stage_ordering: StageOrdering
    visualization: Visualization
    analysis: AnalysisSettings


DEFAULT_CONFIG: dict[str, Any] = {
    "file_settings": {
        "default_data_path": "data/tcga_2018_clinical_data.tsv",
        "default_output_dir": ".",
        "figure_dpi": 300,
    },
    "column_mapping": {
        "Patient ID": "patient_id",
        "Neoplasm Disease Stage American Joint Committee on Cancer Code": "ajcc_stage",
        "American Joint Committee on Cancer Tumor Stage Code": "t_stage",
        "Neoplasm Disease Lymph Node Stage American Joint Committee on Cancer Code": "n_stage",
        "American Joint Committee on Cancer Metastasis Stage Code": "m_stage",
        "Overall Survival (Months)": "overall_survival_months",
        "Overall Survival Status": "overall_survival_status",
    },
    "required_columns": (
        "patient_id",
        "ajcc_stage",
        "t_stage",
        "n_stage",
        "m_stage",
        "overall_survival_months",
        "overall_survival_status",
    ),
    "stage_ordering": {
        "ajcc_stages": [
            "Stage 0",
            "Stage I",
            "Stage IA",
            "Stage IB",
            "Stage II",
            "Stage IIA",
            "Stage IIB",
            "Stage III",
            "Stage IIIA",
            "Stage IIIB",
            "Stage IIIC",
            "Stage IVA",
            "Stage IVB",
            "Stage IV",
        ],
        "t_stages": [
            "Tis",
            "T1",
            "T1A",
            "T1B",
            "T2",
            "T2A",
            "T2B",
            "T3",
            "T4",
            "T4A",
            "T4B",
            "TX",
        ],
        "n_stages": ["N0", "N1", "N2", "N3", "N3A", "N3B", "NX"],
        "m_stages": ["M0", "M1", "MX"],
    },
    "visualization": {
        "km_min_group_size": 15,
        "filenames": {
            "stage_distribution": "tnm_staging_distribution.png",
            "tn_heatmap": "tn_heatmap.png",
            "survival_by_stage": "os_by_stage.png",
            "km_by_stage": "km_by_stage.png",
            "rmst_by_stage": "rmst_by_stage.csv",
            "statistical_summary": "statistical_summary.txt",
        },
    },
    "analysis": {
        "random_seed": 42,
    },
}


def configure_logging(verbosity: int = 0, log_file: Optional[Path] = None) -> None:
    """
    Configure console and optional file logging for the CLI.

    Parameters
    ----------
    verbosity : int, optional
        Verbosity flag count (`0`=WARNING, `1`=INFO, `>=2`=DEBUG).
    log_file : Path, optional
        Path to a rotating log file. When provided, logs are written to both
        stdout and the file.

    Returns
    -------
    None
    """
    level = logging.WARNING
    if verbosity == 1:
        level = logging.INFO
    elif verbosity >= 2:
        level = logging.DEBUG

    handlers: list[logging.Handler] = [logging.StreamHandler()]
    if log_file:
        handlers.append(RotatingFileHandler(log_file, maxBytes=10_000_000, backupCount=3))

    logging.basicConfig(
        level=level,
        format="%(asctime)s | %(levelname)-8s | %(message)s",
        datefmt="%Y-%m-%d %H:%M:%S",
        handlers=handlers,
        force=True,
    )


def load_config(config_path: Path) -> Config:
    """
    Load the YAML configuration file and merge with defaults.

    Parameters
    ----------
    config_path : Path
        Path to the configuration YAML file supplied by the user.

    Returns
    -------
    Config
        Fully resolved configuration with paths and defaults applied.

    Raises
    ------
    SystemExit
        If the configuration file is missing, unreadable, or contains invalid
        structure.
    """
    config_path = resolve_path(config_path, relative_to_base=False)
    base_config = copy.deepcopy(DEFAULT_CONFIG)
    if not config_path.exists():
        logger.error(
            "Could not locate configuration file at %s. Please supply --config.",
            config_path,
        )
        raise SystemExit(1)

    try:
        with config_path.open("r", encoding="utf-8") as file:
            try:
                user_config = yaml.safe_load(file) or {}
            except yaml.YAMLError as exc:
                logger.error("Failed to parse configuration file at %s: %s", config_path, exc)
                raise SystemExit(1)
    except OSError as exc:
        logger.error("Could not read configuration file at %s: %s", config_path, exc)
        raise SystemExit(1)

    if not isinstance(user_config, dict):
        logger.error(
            "Configuration file at %s must contain a mapping of settings.",
            config_path,
        )
        raise SystemExit(1)

    merged = deep_merge_dict(base_config, user_config)

    file_settings = merged.get("file_settings") or {}
    if not isinstance(file_settings, dict):
        logger.error("Configuration error: file_settings must be a mapping of options.")
        raise SystemExit(1)
    base_file_settings = cast(dict[str, Any], base_config["file_settings"])
    default_data_path = file_settings.get(
        "default_data_path", base_file_settings["default_data_path"]
    )
    merged["file_settings"]["default_data_path"] = resolve_path(str(default_data_path))
    default_output_dir = file_settings.get(
        "default_output_dir", base_file_settings["default_output_dir"]
    )
    merged["file_settings"]["default_output_dir"] = resolve_path(str(default_output_dir))
    figure_dpi = file_settings.get("figure_dpi", base_file_settings["figure_dpi"])
    if figure_dpi is not None:
        merged["file_settings"]["figure_dpi"] = int(figure_dpi)

    column_mapping = merged.get("column_mapping") or {}
    if not isinstance(column_mapping, dict):
        logger.error(
            "Configuration error: column_mapping must be a mapping of source to target columns."
        )
        raise SystemExit(1)
    merged["column_mapping"] = dict(column_mapping)
    merged["reverse_column_mapping"] = {
        value: key for key, value in merged["column_mapping"].items()
    }

    required_columns = merged.get("required_columns") or base_config["required_columns"]
    if not isinstance(required_columns, (list, tuple)):
        logger.error(
            "Configuration error: required_columns must be a list of normalized field names."
        )
        raise SystemExit(1)
    merged["required_columns"] = tuple(required_columns)

    stage_ordering = merged.get("stage_ordering") or {}
    if not isinstance(stage_ordering, dict):
        logger.error(
            "Configuration error: stage_ordering must be a mapping with "
            "ajcc_stages, t_stages, n_stages, and m_stages."
        )
        raise SystemExit(1)
    base_stage_ordering = cast(dict[str, Any], base_config["stage_ordering"])
    ajcc_stages_value = stage_ordering.get("ajcc_stages", base_stage_ordering["ajcc_stages"])
    t_stages_value = stage_ordering.get("t_stages", base_stage_ordering["t_stages"])
    n_stages_value = stage_ordering.get("n_stages", base_stage_ordering["n_stages"])
    m_stages_value = stage_ordering.get("m_stages", base_stage_ordering["m_stages"])
    merged["stage_ordering"] = {
        "ajcc_stages": list(ajcc_stages_value) if ajcc_stages_value else [],
        "t_stages": list(t_stages_value) if t_stages_value else [],
        "n_stages": list(n_stages_value) if n_stages_value else [],
        "m_stages": list(m_stages_value) if m_stages_value else [],
    }

    visualization = merged.get("visualization") or {}
    if not isinstance(visualization, dict):
        logger.error("Configuration error: visualization must be a mapping of plotting options.")
        raise SystemExit(1)
    base_visualization = cast(dict[str, Any], base_config["visualization"])
    km_min_group_size_value = visualization.get(
        "km_min_group_size", base_visualization["km_min_group_size"]
    )
    filenames_value = visualization.get("filenames", base_visualization["filenames"])
    merged["visualization"] = {
        "km_min_group_size": (
            int(km_min_group_size_value) if km_min_group_size_value is not None else 0
        ),
        "filenames": dict(filenames_value) if isinstance(filenames_value, dict) else {},
    }

    analysis = merged.get("analysis") or {}
    if not isinstance(analysis, dict):
        logger.error("Configuration error: analysis must be a mapping of settings.")
        raise SystemExit(1)
    base_analysis = cast(dict[str, Any], base_config["analysis"])
    random_seed_value = analysis.get("random_seed", base_analysis["random_seed"])
    merged["analysis"] = {
        "random_seed": int(random_seed_value) if random_seed_value is not None else 42,
    }
    return cast(Config, merged)


def parse_args() -> argparse.Namespace:
    """
    Parse command-line arguments for the visualization CLI.

    Returns
    -------
    argparse.Namespace
        Parsed arguments including config path, verbosity, data paths, and
        optional RMST parameters.
    """
    base_dir = get_base_dir()
    config_path_default = base_dir / "config.yaml"

    parser = argparse.ArgumentParser(
        description="Generate AJCC staging visualisations from TCGA STAD cohort."
    )
    parser.add_argument(
        "--config",
        type=Path,
        default=config_path_default,
        help="Path to configuration YAML (default: %(default)s).",
    )
    parser.add_argument(
        "-v",
        "--verbose",
        action="count",
        default=0,
        help="Increase verbosity (-v for INFO, -vv for DEBUG)",
    )
    parser.add_argument(
        "--log-file",
        type=Path,
        default=None,
        help="Write logs to file in addition to console",
    )
    parser.add_argument(
        "--data",
        type=Path,
        default=None,
        help="Path to the TCGA clinical TSV (default: configured in config.yaml).",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=None,
        help="Directory to store generated figures (default: configured in config.yaml).",
    )
    parser.add_argument(
        "--km-min-group",
        type=int,
        default=None,
        help=(
            "Minimum patients per stage required to draw a Kaplan-Meier curve "
            "(default: configured in config.yaml)."
        ),
    )
    parser.add_argument(
        "--rmst-months",
        type=float,
        default=None,
        help=(
            "Optional time horizon (months) to compute restricted mean survival "
            "time by stage (default: disabled)."
        ),
    )
    parser.add_argument(
        "--seed",
        type=int,
        default=None,
        help="Random seed for reproducibility (default: from config file).",
    )
    return parser.parse_args()
