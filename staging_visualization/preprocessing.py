"""Data preprocessing functions for gastric cancer staging visualization."""

from __future__ import annotations

import logging
from pathlib import Path
from typing import Iterable, Optional

import numpy as np
import pandas as pd
try:
    import pandera.pandas as pa
except ImportError:  # pragma: no cover - fallback for older pandera versions
    import pandera as pa  # type: ignore[no-redef, unused-ignore]

from staging_visualization.config import Config
from staging_visualization.schemas import PreprocessedCohortSchema
from staging_visualization.utils import resolve_path

logger = logging.getLogger(__name__)


def clean_stage_label(value: str | float | None) -> Optional[str]:
    """
    Harmonize AJCC overall stage strings and strip empty placeholders.

    Parameters
    ----------
    value : str or float or None
        Raw stage text from the cohort file.

    Returns
    -------
    Optional[str]
        Normalized stage label prefixed with ``Stage`` or None if missing.
    """
    if pd.isna(value):
        return None
    text = str(value).strip().upper()
    if not text:
        return None
    text = text.replace("STAGE", "", 1).strip()
    if not text or text in {"NA", "N/A"}:
        return None
    return f"Stage {text}"


def normalize_tnm_code(value: str | float | None) -> Optional[str]:
    """
    Normalize TNM code strings while preserving unknown markers.

    Parameters
    ----------
    value : str or float or None
        TNM code from the raw dataset.

    Returns
    -------
    Optional[str]
        Uppercased TNM code or None if missing/placeholder.
    """
    if pd.isna(value):
        return None
    text = str(value).strip().upper()
    if not text or text in {"NA", "N/A"}:
        return None
    return text


def extract_status_text(value: str | float | None) -> Optional[str]:
    """
    Extract the textual survival status from TCGA status fields.

    Parameters
    ----------
    value : str or float or None
        Raw overall survival status field (e.g., ``'LIVING'`` or ``'0:LIVING'``).

    Returns
    -------
    Optional[str]
        Title-cased status text or None if unavailable.
    """
    if pd.isna(value):
        return None
    text = str(value)
    if ":" in text:
        text = text.split(":", 1)[1]
    text = text.strip()
    return text.title() if text else None


def is_event(value: str | float) -> bool:
    """
    Determine whether a survival status represents an event.

    Parameters
    ----------
    value : str or float
        Survival status token from the cohort.

    Returns
    -------
    bool
        True if the status denotes death, otherwise False.
    """
    if pd.isna(value):
        return False
    text = str(value).upper()
    return "DECEASED" in text or "DEAD" in text


def validate_required_columns(
    df: pd.DataFrame,
    required: Iterable[str],
    reverse_column_map: dict[str, str],
) -> None:
    """
    Ensure that all required normalized columns are present after renaming.

    Parameters
    ----------
    df : pd.DataFrame
        DataFrame to validate.
    required : Iterable[str]
        Normalized column names that must exist.
    reverse_column_map : dict[str, str]
        Mapping from normalized names back to source labels for clearer errors.

    Returns
    -------
    None

    Raises
    ------
    KeyError
        If any required columns are missing.
    """
    missing = [column for column in required if column not in df.columns]
    if not missing:
        return
    source_labels = ", ".join(reverse_column_map.get(column, column) for column in missing)
    normalized = ", ".join(missing)
    raise KeyError(
        "Cohort TSV is missing required fields after harmonisation. "
        f"Normalized columns not found: {normalized}. "
        f"Expected source headers: {source_labels}. "
        "Please verify the TSV matches the schema described in README.md."
    )


def load_cohort(data_path: Path) -> pd.DataFrame:
    """
    Load the TCGA clinical TSV into a DataFrame.

    Parameters
    ----------
    data_path : Path
        Path to the TSV file containing TCGA clinical data.

    Returns
    -------
    pd.DataFrame
        Raw cohort data with string dtypes preserved for cleaning.

    Raises
    ------
    SystemExit
        If the file cannot be located, read, or parsed.
    """
    data_path = resolve_path(data_path, relative_to_base=False)
    if not data_path.exists():
        logger.error("Could not locate cohort file at %s. Please supply --data.", data_path)
        raise SystemExit(1)
    try:
        return pd.read_csv(
            data_path,
            sep="\t",
            na_values=["NA", "N/A", "Not Available", ""],
            dtype=str,
        )
    except pd.errors.ParserError as exc:
        logger.error("Could not parse cohort file at %s: %s", data_path, exc)
        raise SystemExit(1)
    except OSError as exc:
        logger.error("Could not read cohort file at %s: %s", data_path, exc)
        raise SystemExit(1)


def preprocess(df: pd.DataFrame, config: Config) -> pd.DataFrame:
    """
    Harmonize TCGA clinical fields, enforce schema, and derive survival flags.

    Parameters
    ----------
    df : pd.DataFrame
        Raw cohort data loaded from the TSV.
    config : Config
        Parsed configuration including column mappings and validation rules.

    Returns
    -------
    pd.DataFrame
        Cleaned cohort with normalized staging columns, survival durations, and
        derived `survival_event` boolean.

    Raises
    ------
    ValueError
        If the DataFrame fails schema validation.
    KeyError
        If required columns are absent after harmonization.
    """
    column_map = config["column_mapping"]
    reverse_column_map = config["reverse_column_mapping"]
    required_columns = config["required_columns"]

    df = df.rename(columns=column_map)
    validate_required_columns(df, required_columns, reverse_column_map)

    df["ajcc_stage"] = df["ajcc_stage"].apply(clean_stage_label)
    for key in ("t_stage", "n_stage", "m_stage"):
        if key in df.columns:
            df[key] = df[key].apply(normalize_tnm_code)
        else:
            df[key] = np.nan

    os_months = df.get("overall_survival_months")
    if os_months is not None:
        numeric_months = pd.to_numeric(os_months, errors="coerce")
        coerced_count = int(os_months.notna().sum() - numeric_months.notna().sum())
        if coerced_count > 0:
            logger.warning(
                "Coerced %d non-numeric overall_survival_months values to NaN.",
                coerced_count,
            )
        df["overall_survival_months"] = numeric_months
    else:
        df["overall_survival_months"] = pd.Series(np.nan, index=df.index, dtype="float64")
    raw_status = df.get("overall_survival_status")
    if raw_status is not None:
        df["survival_event"] = raw_status.apply(is_event)
        df["overall_survival_status"] = raw_status.apply(extract_status_text)
    else:
        df["survival_event"] = False
        df["overall_survival_status"] = pd.Series(np.nan, index=df.index, dtype="object")

    if len(df) > 0 and not df["survival_event"].any():
        logger.warning(
            "All %d patients are marked as censored (survival_event=False). "
            "Survival estimates will reflect censoring only. "
            "Verify the overall_survival_status column contains event indicators.",
            len(df),
        )

    try:
        df = PreprocessedCohortSchema.validate(df)
    except pa.errors.SchemaError as exc:
        logger.error("Data validation failed: %s", exc)
        raise ValueError(f"Cohort data failed schema validation: {exc}") from exc

    return df
