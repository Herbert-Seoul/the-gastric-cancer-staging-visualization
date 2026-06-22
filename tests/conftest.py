"""Shared test fixtures for staging_visualization test suite."""

from __future__ import annotations

import copy

import numpy as np
import pandas as pd
import pytest

import staging_visualization as sv


@pytest.fixture
def minimal_config():
    """Minimal config derived from DEFAULT_CONFIG with reverse mapping."""
    config = copy.deepcopy(sv.DEFAULT_CONFIG)
    config["reverse_column_mapping"] = {
        value: key for key, value in config["column_mapping"].items()
    }
    return config


@pytest.fixture
def synthetic_survival_data():
    """Three-stage synthetic cohort (Stage IA, IB, IV) with 30 patients each."""
    rng = np.random.default_rng(seed=42)
    n_per_stage = 30
    stages = ["Stage IA", "Stage IB", "Stage IV"]
    data: list[dict[str, object]] = []
    for stage in stages:
        for i in range(n_per_stage):
            mean_os = 10.0 if stage == "Stage IV" else 30.0
            data.append(
                {
                    "patient_id": f"{stage}_{i}",
                    "ajcc_stage": stage,
                    "overall_survival_months": max(1, rng.exponential(mean_os)),
                    "survival_event": rng.choice([True, False], p=[0.6, 0.4]),
                }
            )
    return pd.DataFrame(data)


@pytest.fixture
def real_config():
    """Load the real configuration file."""
    return sv.load_config(sv.CONFIG_PATH_DEFAULT)


@pytest.fixture
def real_cohort(real_config):
    """Load the real TCGA cohort data."""
    data_path = real_config["file_settings"]["default_data_path"]
    return sv.load_cohort(data_path)


@pytest.fixture
def preprocessed_cohort(real_config):
    """Load and preprocess the real TCGA cohort data."""
    data_path = real_config["file_settings"]["default_data_path"]
    df_raw = sv.load_cohort(data_path)
    return sv.preprocess(df_raw, real_config)
