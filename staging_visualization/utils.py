"""Utility functions for gastric cancer staging visualization."""

from __future__ import annotations

import copy
from pathlib import Path
from typing import Any, Iterable

import pandas as pd


def get_base_dir() -> Path:
    """Get the base directory of the project."""
    return Path(__file__).resolve().parent.parent


def deep_merge_dict(base: dict[str, Any], override: dict[str, Any]) -> dict[str, Any]:
    """
    Recursively merge two dictionaries without mutating the originals.

    Parameters
    ----------
    base : dict[str, Any]
        Baseline dictionary to start from.
    override : dict[str, Any]
        Mapping of keys that should override or extend the baseline.

    Returns
    -------
    dict[str, Any]
        Deep copy of `base` with values from `override` applied.
    """
    merged = copy.deepcopy(base)
    for key, value in override.items():
        if isinstance(value, dict) and isinstance(merged.get(key), dict):
            merged[key] = deep_merge_dict(merged[key], value)
        else:
            merged[key] = value
    return merged


def resolve_path(path_value: str | Path, relative_to_base: bool = True) -> Path:
    """
    Resolve a filesystem path relative to the repository base directory.

    Parameters
    ----------
    path_value : str or Path
        Input path that may be absolute or relative.
    relative_to_base : bool, optional
        If True, resolve relative paths against the project base directory;
        otherwise, resolve against the current working directory.

    Returns
    -------
    Path
        Absolute path after resolution.
    """
    path = Path(path_value)
    if path.is_absolute():
        return path
    base_dir = get_base_dir()
    return (base_dir / path) if relative_to_base else path.resolve()


def ordered_counts(series: pd.Series, order: Iterable[str]) -> pd.Series:
    """
    Count categorical values while preserving a preferred ordering.

    Parameters
    ----------
    series : pd.Series
        Series containing categorical labels.
    order : Iterable[str]
        Desired ordering for the categories.

    Returns
    -------
    pd.Series
        Value counts indexed by the specified order with extras appended.
    """
    counts = series.dropna().value_counts()
    if counts.empty:
        return counts
    ordered = [item for item in order if item in counts.index]
    remaining = [item for item in counts.index if item not in order]
    return counts.reindex(ordered + remaining)


def determine_category_order(values: pd.Series, base_order: Iterable[str]) -> list[str]:
    """
    Combine preferred AJCC ordering with any additional observed categories.

    Parameters
    ----------
    values : pd.Series
        Stage labels observed in the cohort.
    base_order : Iterable[str]
        Preferred ordering to respect when possible.

    Returns
    -------
    list[str]
        Ordered list combining preferred categories and unseen extras.
    """
    base = list(base_order)
    observed = values.dropna().unique().tolist()
    if not observed:
        return base
    ordered = [item for item in base if item in observed]
    extras = [item for item in observed if item not in base]
    return ordered + extras
