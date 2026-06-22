"""Property-based tests for survival analysis functions."""

import numpy as np
import pandas as pd
from hypothesis import HealthCheck, given, settings
from hypothesis import strategies as st

import staging_visualization as sv


@given(
    durations=st.lists(
        st.floats(min_value=0.1, max_value=120.0, allow_nan=False, allow_infinity=False),
        min_size=20,
        max_size=50,
    ),
    horizon=st.floats(min_value=6.0, max_value=60.0, allow_nan=False, allow_infinity=False),
)
@settings(
    max_examples=30,
    deadline=None,
    suppress_health_check=[HealthCheck.too_slow, HealthCheck.data_too_large],
)
def test_rmst_never_exceeds_horizon(durations, horizon):
    """RMST must be <= time horizon by definition."""
    events = [True] * len(durations)
    df = pd.DataFrame(
        {
            "ajcc_stage": ["Stage I"] * len(durations),
            "overall_survival_months": durations,
            "survival_event": events,
        }
    )

    result = sv.compute_rmst_by_stage(
        df,
        horizon_months=horizon,
        stage_order=["Stage I"],
        min_group_size=1,
        n_bootstrap=10,
    )

    if not result.empty:
        assert (result["rmst_months"] <= horizon).all()


@given(
    n_patients=st.integers(min_value=30, max_value=200),
    event_rate=st.floats(min_value=0.2, max_value=0.8),
    seed=st.integers(min_value=0, max_value=2**32 - 1),
)
@settings(max_examples=30, deadline=None)
def test_survival_summary_event_rate_matches_input(n_patients, event_rate, seed):
    """Computed event rate should match input distribution."""
    rng = np.random.default_rng(seed=seed)
    events = rng.choice(
        [True, False],
        size=n_patients,
        p=[event_rate, 1 - event_rate],
    )
    df = pd.DataFrame(
        {
            "patient_id": [f"P{i}" for i in range(n_patients)],
            "ajcc_stage": ["Stage I"] * n_patients,
            "overall_survival_months": rng.exponential(24, n_patients),
            "survival_event": events,
        }
    )

    summary = sv.build_survival_summary(df, ["Stage I"])

    assert not summary.empty
    computed_rate = summary.loc["Stage I", "event_rate"]
    assert abs(computed_rate - events.mean()) < 0.01
