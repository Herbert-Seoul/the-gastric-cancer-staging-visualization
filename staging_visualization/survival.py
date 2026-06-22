"""Survival analysis functions for gastric cancer staging visualization."""

from __future__ import annotations

from typing import Any, Iterable, Optional, cast

import numpy as np
import pandas as pd
from lifelines import KaplanMeierFitter
from lifelines.statistics import multivariate_logrank_test, pairwise_logrank_test
from lifelines.utils import median_survival_times, restricted_mean_survival_time
from statsmodels.stats.multitest import multipletests


def build_survival_summary(
    df: pd.DataFrame,
    stage_order: Iterable[str],
) -> pd.DataFrame:
    """
    Summarize median overall survival metrics by AJCC stage.

    Parameters
    ----------
    df : pd.DataFrame
        Preprocessed cohort with survival durations and events.
    stage_order : Iterable[str]
        Preferred ordering for AJCC stages in the output.

    Returns
    -------
    pd.DataFrame
        Indexed by stage with median OS, confidence intervals, patient counts,
        and event rates. Empty when survival data are unavailable.
    """
    survival = df.dropna(subset=["overall_survival_months", "ajcc_stage"]).copy()
    if survival.empty:
        return pd.DataFrame()

    kmf = KaplanMeierFitter()
    results: list[dict[str, float | int | str]] = []

    for stage in survival["ajcc_stage"].unique():
        stage_df = survival[survival["ajcc_stage"] == stage]
        kmf.fit(
            durations=stage_df["overall_survival_months"],
            event_observed=stage_df["survival_event"],
        )

        median_os = kmf.median_survival_time_
        ci = median_survival_times(kmf.confidence_interval_)
        median_os_value = (
            float(median_os) if median_os is not None and np.isfinite(median_os) else np.nan
        )
        if not ci.empty:
            ci_cols = ci.columns.tolist()
            lower_cols = [c for c in ci_cols if "lower" in str(c).lower()]
            upper_cols = [c for c in ci_cols if "upper" in str(c).lower()]
            if lower_cols and upper_cols:
                ci_lower = ci[lower_cols[0]].iloc[0]
                ci_upper = ci[upper_cols[0]].iloc[0]
            else:
                ci_lower = ci.iloc[0, 0]
                ci_upper = ci.iloc[0, 1]
        else:
            ci_lower = np.nan
            ci_upper = np.nan
        ci_lower_value = float(ci_lower) if np.isfinite(ci_lower) else np.nan
        ci_upper_value = float(ci_upper) if np.isfinite(ci_upper) else np.nan

        results.append(
            {
                "ajcc_stage": stage,
                "median_os": median_os_value,
                "median_os_ci_lower": ci_lower_value,
                "median_os_ci_upper": ci_upper_value,
                "patient_count": len(stage_df),
                "event_rate": stage_df["survival_event"].mean(),
            }
        )

    summary = pd.DataFrame(results).set_index("ajcc_stage")
    ordered_index = [stage for stage in stage_order if stage in summary.index] + [
        stage for stage in summary.index if stage not in stage_order
    ]
    summary = summary.reindex(ordered_index)
    summary["event_rate_pct"] = summary["event_rate"] * 100
    return summary


def compute_logrank_statistics(df: pd.DataFrame, min_group_size: int) -> Optional[dict[str, Any]]:
    """
    Compute omnibus and pairwise log-rank statistics across AJCC stages.

    Parameters
    ----------
    df : pd.DataFrame
        Preprocessed cohort with ``ajcc_stage``, ``overall_survival_months``,
        and ``survival_event`` columns.
    min_group_size : int
        Minimum patients per stage required for inclusion; underpowered stages
        are excluded.

    Returns
    -------
    Optional[dict]
        Dictionary containing:
        - ``test_statistic`` (float): chi-square statistic from omnibus test
        - ``p_value`` (float): omnibus test p-value
        - ``degrees_freedom`` (int): degrees of freedom for the omnibus test
        - ``stages_compared`` (list[str]): stages included in the analysis
        - ``pairwise_results`` (list[dict]): pairwise chi-square and p-values
        - ``correction_method`` (str): multiple testing correction applied

        Returns None if fewer than two stages meet the minimum group size.

    Notes
    -----
    Pairwise p-values are adjusted using Benjamini-Hochberg FDR to control the
    false discovery rate across multiple comparisons.

    Examples
    --------
    >>> result = compute_logrank_statistics(cohort_df, min_group_size=15)
    >>> round(result["p_value"], 4)
    0.0001
    """
    km_df = df.dropna(subset=["overall_survival_months", "ajcc_stage"]).copy()
    if km_df.empty:
        return None

    stage_counts: pd.Series = km_df["ajcc_stage"].value_counts()
    valid_stages = stage_counts[stage_counts >= min_group_size].index
    km_df = km_df[km_df["ajcc_stage"].isin(valid_stages)]

    if len(valid_stages) < 2:
        return None

    omnibus = multivariate_logrank_test(
        km_df["overall_survival_months"],
        km_df["ajcc_stage"],
        km_df["survival_event"],
    )

    pairwise_summary = pairwise_logrank_test(
        km_df["overall_survival_months"],
        km_df["ajcc_stage"],
        event_observed=km_df["survival_event"],
    ).summary

    pairwise_results: list[dict[str, Any]] = []
    for (stage_a, stage_b), row in pairwise_summary.iterrows():
        pairwise_results.append(
            {
                "stages": (stage_a, stage_b),
                "test_statistic": float(row["test_statistic"]),
                "p_value": float(row["p"]),
            }
        )
    raw_pvalues = [result["p_value"] for result in pairwise_results]

    if raw_pvalues:
        _, adjusted_pvalues, _, _ = multipletests(raw_pvalues, alpha=0.05, method="fdr_bh")
        for result, adjusted_p in zip(pairwise_results, adjusted_pvalues):
            result["p_value_adjusted"] = float(adjusted_p)

    pairwise_results.sort(
        key=lambda item: cast(float, item.get("p_value_adjusted", item["p_value"]))
    )

    return {
        "test_statistic": omnibus.test_statistic,
        "p_value": omnibus.p_value,
        "degrees_freedom": len(valid_stages) - 1,
        "stages_compared": list(valid_stages),
        "pairwise_results": pairwise_results,
        "correction_method": "Benjamini-Hochberg FDR",
    }


def bootstrap_rmst_ci(
    durations: pd.Series,
    events: pd.Series,
    horizon: float,
    n_bootstrap: int = 1000,
    alpha: float = 0.05,
    random_state: int | None = None,
) -> tuple[float, float, float]:
    """
    Compute RMST and bootstrap confidence intervals for a survival curve.

    Parameters
    ----------
    durations : pd.Series
        Survival times in months.
    events : pd.Series
        Boolean event indicators aligned with ``durations``.
    horizon : float
        Time horizon over which to integrate the survival curve.
    n_bootstrap : int, optional
        Number of bootstrap resamples (default is 1000).
    alpha : float, optional
        Two-sided significance level used to derive confidence bounds.
    random_state : int, optional
        Seed for reproducible bootstrap sampling.

    Returns
    -------
    tuple[float, float, float]
        Point estimate, lower bound, and upper bound of RMST. Returns NaN triple
        when no durations are supplied.

    Raises
    ------
    ValueError
        If ``horizon`` or ``n_bootstrap`` are non-positive.
    """
    if horizon <= 0:
        raise ValueError("horizon must be positive for RMST computation.")
    if n_bootstrap <= 0:
        raise ValueError("n_bootstrap must be a positive integer.")

    n = len(durations)
    if n == 0:
        return (np.nan, np.nan, np.nan)

    kmf = KaplanMeierFitter()
    bootstrap_rmsts: list[float] = []
    rng = np.random.default_rng(random_state)

    for _ in range(n_bootstrap):
        idx = rng.choice(n, size=n, replace=True)
        kmf.fit(durations.iloc[idx], event_observed=events.iloc[idx])
        bootstrap_rmsts.append(restricted_mean_survival_time(kmf, t=horizon))

    kmf.fit(durations, event_observed=events)
    point_est = restricted_mean_survival_time(kmf, t=horizon)

    ci_lower = np.percentile(bootstrap_rmsts, 100 * alpha / 2)
    ci_upper = np.percentile(bootstrap_rmsts, 100 * (1 - alpha / 2))

    return float(point_est), float(ci_lower), float(ci_upper)


def compute_rmst_by_stage(
    df: pd.DataFrame,
    horizon_months: float,
    stage_order: Iterable[str],
    min_group_size: int,
    n_bootstrap: int = 1000,
    random_state: int | None = None,
) -> pd.DataFrame:
    """
    Compute restricted mean survival time (RMST) for each AJCC stage that meets the
    minimum group size threshold. RMST integrates the Kaplan-Meier survival curve
    up to the supplied time horizon to provide a censoring-robust summary metric.
    Bootstrap resampling provides 95% confidence intervals to convey uncertainty.

    Parameters
    ----------
    df : pd.DataFrame
        Preprocessed cohort with survival durations and events.
    horizon_months : float
        Time horizon (in months) for RMST integration.
    stage_order : Iterable[str]
        Preferred ordering of AJCC stages.
    min_group_size : int
        Minimum number of patients required per stage.
    n_bootstrap : int, optional
        Number of bootstrap iterations for confidence intervals.
    random_state : int, optional
        Seed for reproducible bootstrap sampling.

    Returns
    -------
    pd.DataFrame
        RMST estimates with confidence intervals, patient counts, and event
        totals per stage. Empty when requirements are not met.

    Raises
    ------
    ValueError
        If ``horizon_months`` or ``n_bootstrap`` are non-positive.
    """
    if horizon_months <= 0:
        raise ValueError("rmst_months must be a positive value.")
    if n_bootstrap <= 0:
        raise ValueError("n_bootstrap must be a positive integer.")

    km_df = df.dropna(subset=["overall_survival_months", "ajcc_stage"]).copy()
    if km_df.empty:
        return pd.DataFrame()

    ordered_stages = [stage for stage in stage_order if stage in km_df["ajcc_stage"].unique()] + [
        stage for stage in km_df["ajcc_stage"].unique() if stage not in stage_order
    ]

    results: list[dict[str, float | int | str]] = []

    for stage in ordered_stages:
        stage_df = km_df[km_df["ajcc_stage"] == stage]
        if len(stage_df) < min_group_size:
            continue

        rmst_value, ci_lower, ci_upper = bootstrap_rmst_ci(
            stage_df["overall_survival_months"],
            stage_df["survival_event"],
            horizon=horizon_months,
            n_bootstrap=n_bootstrap,
            random_state=random_state,
        )
        results.append(
            {
                "ajcc_stage": stage,
                "rmst_months": float(rmst_value),
                "rmst_ci_lower": float(ci_lower),
                "rmst_ci_upper": float(ci_upper),
                "patient_count": int(len(stage_df)),
                "events": int(stage_df["survival_event"].sum()),
            }
        )

    return pd.DataFrame(results)
