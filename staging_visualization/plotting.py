"""Visualization and plotting functions for gastric cancer staging."""

from __future__ import annotations

import logging
import os
import tempfile
from pathlib import Path
from typing import Iterable, Optional, cast

# Must be set before matplotlib import to suppress cache directory warnings.
# Intentionally at module level; see matplotlib docs on MPLCONFIGDIR.
os.environ["MPLCONFIGDIR"] = os.path.join(tempfile.gettempdir(), ".matplotlib_cache")

import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import seaborn as sns  # noqa: E402
from lifelines import KaplanMeierFitter  # noqa: E402

from staging_visualization.utils import determine_category_order  # noqa: E402

sns.set_style("whitegrid")

logger = logging.getLogger(__name__)


def plot_stage_panels(
    t_counts: pd.Series,
    n_counts: pd.Series,
    m_counts: pd.Series,
    stage_counts: pd.Series,
    output_path: Path,
    figure_dpi: int,
) -> bool:
    """
    Plot T, N, M, and AJCC stage bar charts in a 2x2 grid.

    Parameters
    ----------
    t_counts : pd.Series
        Counts of T stages.
    n_counts : pd.Series
        Counts of N stages.
    m_counts : pd.Series
        Counts of M stages.
    stage_counts : pd.Series
        Counts of overall AJCC stages.
    output_path : Path
        Destination path for the PNG file.
    figure_dpi : int
        DPI resolution for the saved figure.

    Returns
    -------
    bool
        True when the figure is rendered and saved.
    """
    fig, axes = plt.subplots(2, 2, figsize=(14, 10))

    axes[0, 0].bar(t_counts.index, t_counts.values, color="steelblue", alpha=0.8)
    axes[0, 0].set_title("T Stage Distribution", fontsize=12, fontweight="bold")
    axes[0, 0].set_ylabel("Patients", fontsize=10)
    axes[0, 0].grid(axis="y", alpha=0.3)

    axes[0, 1].bar(n_counts.index, n_counts.values, color="coral", alpha=0.8)
    axes[0, 1].set_title("N Stage Distribution", fontsize=12, fontweight="bold")
    axes[0, 1].set_ylabel("Patients", fontsize=10)
    axes[0, 1].grid(axis="y", alpha=0.3)

    axes[1, 0].bar(m_counts.index, m_counts.values, color="seagreen", alpha=0.8)
    axes[1, 0].set_title("M Stage Distribution", fontsize=12, fontweight="bold")
    axes[1, 0].set_ylabel("Patients", fontsize=10)
    axes[1, 0].grid(axis="y", alpha=0.3)

    axes[1, 1].bar(stage_counts.index, stage_counts.values, color="purple", alpha=0.8)
    axes[1, 1].set_title("AJCC Overall Stage", fontsize=12, fontweight="bold")
    axes[1, 1].set_ylabel("Patients", fontsize=10)
    axes[1, 1].tick_params(axis="x", rotation=45)
    axes[1, 1].grid(axis="y", alpha=0.3)

    plt.tight_layout()
    fig.savefig(str(output_path), dpi=figure_dpi, bbox_inches="tight")
    plt.close(fig)
    return True


def plot_tn_heatmap(
    df: pd.DataFrame,
    output_path: Path,
    t_stage_order: Iterable[str],
    n_stage_order: Iterable[str],
    figure_dpi: int,
) -> bool:
    """
    Draw a heatmap of T-by-N stage counts for patients with both annotations.

    Parameters
    ----------
    df : pd.DataFrame
        Preprocessed cohort data.
    output_path : Path
        Destination path for the heatmap image.
    t_stage_order : Iterable[str]
        Preferred ordering for T categories.
    n_stage_order : Iterable[str]
        Preferred ordering for N categories.
    figure_dpi : int
        DPI resolution for the saved figure.

    Returns
    -------
    bool
        True if the heatmap was generated; False when insufficient paired T/N
        data prevents plotting.
    """
    tn_subset = df.dropna(subset=["t_stage", "n_stage"]).copy()
    if tn_subset.empty:
        return False

    t_categories = determine_category_order(tn_subset["t_stage"], t_stage_order)
    n_categories = determine_category_order(tn_subset["n_stage"], n_stage_order)
    tn_subset["t_stage"] = pd.Categorical(
        tn_subset["t_stage"], categories=t_categories, ordered=True
    )
    tn_subset["n_stage"] = pd.Categorical(
        tn_subset["n_stage"], categories=n_categories, ordered=True
    )

    heatmap_data = tn_subset.pivot_table(
        index="n_stage",
        columns="t_stage",
        aggfunc="size",
        fill_value=0,
        observed=False,
    )
    heatmap_data = heatmap_data.reindex(
        index=[stage for stage in n_categories if stage in heatmap_data.index],
        columns=[stage for stage in t_categories if stage in heatmap_data.columns],
        fill_value=0,
    )

    fig, ax = plt.subplots(figsize=(12, 6))
    sns.heatmap(
        heatmap_data,
        annot=True,
        fmt=".0f",
        cmap="magma",
        cbar_kws={"label": "Patient count"},
        ax=ax,
    )
    ax.set_title("T vs N Stage Burden (AJCC)", fontsize=13, fontweight="bold")
    ax.set_xlabel("T Stage", fontsize=11)
    ax.set_ylabel("N Stage", fontsize=11)
    plt.tight_layout()
    fig.savefig(str(output_path), dpi=figure_dpi, bbox_inches="tight")
    plt.close(fig)
    return True


def plot_survival_by_stage(
    summary: pd.DataFrame,
    output_path: Path,
    min_group_size: int,
    figure_dpi: int,
) -> bool:
    """
    Plot median overall survival by AJCC stage with event-rate annotations.

    Parameters
    ----------
    summary : pd.DataFrame
        Survival summary table from ``build_survival_summary``.
    output_path : Path
        Destination path for the bar chart image.
    min_group_size : int
        Minimum patients per stage required for inclusion.
    figure_dpi : int
        DPI resolution for the saved figure.

    Returns
    -------
    bool
        True if the plot was generated; False when no stages meet the threshold.
    """
    if summary.empty:
        return False

    excluded_stages = summary[summary["patient_count"] < min_group_size].index.tolist()
    summary = cast(pd.DataFrame, summary[summary["patient_count"] >= min_group_size]).copy()
    if summary.empty:
        if excluded_stages:
            logger.warning(
                "Skipped %s: no stages met min_group_size=%s (excluded: %s)",
                output_path.name,
                min_group_size,
                ", ".join(excluded_stages),
            )
        return False

    if excluded_stages:
        logger.info(
            "Excluded stages from survival by stage plot (min_group_size=%s): %s",
            min_group_size,
            ", ".join(excluded_stages),
        )

    fig, ax = plt.subplots(figsize=(12, 7))

    new_labels = [
        f"{stage}\n(n={int(count)})"
        for stage, count in zip(summary.index, summary["patient_count"])
    ]

    bars = ax.bar(new_labels, summary["median_os"], color="slateblue", alpha=0.85)

    ax.set_ylabel("Median OS (months)", fontsize=11)
    ax.set_title("Overall Survival by AJCC Stage (TCGA STAD)", fontsize=13, fontweight="bold")
    ax.set_xlabel("Stage", fontsize=11)
    plt.setp(ax.get_xticklabels(), rotation=45, ha="right", rotation_mode="anchor")

    ax.grid(axis="y", alpha=0.3)

    for bar, rate in zip(bars, summary["event_rate_pct"]):
        ax.text(
            bar.get_x() + bar.get_width() / 2,
            bar.get_height(),
            f"{rate:.0f}% events",
            ha="center",
            va="bottom",
            fontsize=9,
        )

    plt.tight_layout()
    fig.savefig(str(output_path), dpi=figure_dpi, bbox_inches="tight")
    plt.close(fig)
    return True


def plot_kaplan_meier(
    df: pd.DataFrame,
    output_path: Path,
    stage_order: Iterable[str],
    min_group_size: int,
    figure_dpi: int,
) -> bool:
    """
    Plot Kaplan-Meier survival curves stratified by AJCC stage.

    Parameters
    ----------
    df : pd.DataFrame
        Preprocessed cohort with survival durations and events.
    output_path : Path
        Destination path for the Kaplan-Meier image.
    stage_order : Iterable[str]
        Preferred stage ordering for plotting.
    min_group_size : int
        Minimum patients per stage to render a curve.
    figure_dpi : int
        DPI resolution for the saved figure.

    Returns
    -------
    bool
        True if at least one curve was plotted; False when no stages qualify.
    """
    km_df = df.dropna(subset=["overall_survival_months", "ajcc_stage"]).copy()
    if km_df.empty:
        return False

    ordered_stages = [stage for stage in stage_order if stage in km_df["ajcc_stage"].unique()] + [
        stage for stage in km_df["ajcc_stage"].unique() if stage not in stage_order
    ]

    kmf = KaplanMeierFitter()
    plotted = False

    fig, ax = plt.subplots(figsize=(12, 8))
    for stage in ordered_stages:
        stage_df = km_df[km_df["ajcc_stage"] == stage]
        if len(stage_df) < min_group_size:
            continue
        kmf.fit(
            durations=stage_df["overall_survival_months"],
            event_observed=stage_df["survival_event"],
            label=f"{stage} (n={len(stage_df)})",
        )
        kmf.plot_survival_function(ax=ax, ci_show=True)
        plotted = True

    if not plotted:
        plt.close(fig)
        return False

    ax.set_ylim(0, 1.05)
    ax.set_ylabel("Overall survival probability", fontsize=11)
    ax.set_xlabel("Months since diagnosis", fontsize=11)
    ax.set_title(
        "Kaplan–Meier Survival by AJCC Stage (TCGA STAD)",
        fontsize=13,
        fontweight="bold",
    )
    ax.grid(alpha=0.3)
    ax.legend(title="Stage", fontsize=9)
    plt.tight_layout()
    fig.savefig(str(output_path), dpi=figure_dpi, bbox_inches="tight")
    plt.close(fig)
    return True


def print_summary(
    stage_counts: pd.Series,
    survival_summary: pd.DataFrame,
    logrank_results: Optional[dict] = None,
    rmst_summary: Optional[pd.DataFrame] = None,
    rmst_horizon: Optional[float] = None,
) -> str:
    """
    Compose a human-readable summary of staging distribution and survival results.

    Parameters
    ----------
    stage_counts : pd.Series
        Counts of AJCC stages.
    survival_summary : pd.DataFrame
        Median OS summary by stage.
    logrank_results : Optional[dict], optional
        Output of ``compute_logrank_statistics`` when available.
    rmst_summary : Optional[pd.DataFrame], optional
        RMST estimates by stage, if computed.
    rmst_horizon : Optional[float], optional
        Time horizon used for RMST.

    Returns
    -------
    str
        Multi-line text report also emitted to the logger.
    """
    lines: list[str] = [
        "Gastric Cancer Staging Visualization",
        "=" * 60,
    ]

    if stage_counts.empty:
        lines.append("No AJCC staging data available in the supplied cohort.")
        text = "\n".join(lines)
        logger.warning("\n%s", text)
        return text

    total = int(stage_counts.sum())
    lines.append(f"Total patients with AJCC staging: {total}")
    for stage, count in stage_counts.items():
        percent = (count / total * 100) if total else 0
        lines.append(f"{stage:>10}: {int(count)} patients ({percent:.1f}%)")

    if survival_summary.empty:
        text = "\n".join(lines)
        logger.info("\n%s", text)
        return text

    lines.append("")
    lines.append("Overall Survival Highlights:")
    lines.append("-" * 60)
    for stage, row in survival_summary.iterrows():
        ci_lower = row.get("median_os_ci_lower", np.nan)
        ci_upper = row.get("median_os_ci_upper", np.nan)
        median_os = row.get("median_os", np.nan)

        median_str = f"{median_os:.1f}" if pd.notna(median_os) else "NR"
        if pd.notna(ci_lower) and pd.notna(ci_upper):
            ci_str = f" (95% CI: {ci_lower:.1f}–{ci_upper:.1f})"
        else:
            ci_str = " (95% CI: NR)"

        lines.append(
            f"{stage:>10} | Median OS: {median_str} mo{ci_str} | "
            f"Events: {row['event_rate_pct']:.0f}% | n={int(row['patient_count'])}"
        )

    if logrank_results:
        lines.append("")
        lines.append("Log-Rank Test (Omnibus):")
        lines.append(f"  Chi-square: {logrank_results['test_statistic']:.2f}")
        lines.append(f"  p-value: {logrank_results['p_value']:.4f}")
        lines.append(f"  df: {logrank_results['degrees_freedom']}")

        pairwise_results = logrank_results.get("pairwise_results") or []
        if pairwise_results:
            lines.append("  Pairwise comparisons (p-values):")
            lines.append(
                f"  Note: Adjusted using {logrank_results.get('correction_method', 'N/A')}"
            )
            max_pairs = 6
            for pair_result in pairwise_results[:max_pairs]:
                stage_a, stage_b = pair_result["stages"]
                raw_p = pair_result["p_value"]
                adj_p = pair_result.get("p_value_adjusted", raw_p)
                lines.append(
                    f"    {stage_a} vs {stage_b}: p={raw_p:.4f} "
                    f"(adj. p={adj_p:.4f}, chi^2={pair_result['test_statistic']:.2f})"
                )
            remaining = len(pairwise_results) - max_pairs
            if remaining > 0:
                lines.append(f"    ... {remaining} additional comparisons not shown")

    if rmst_summary is not None and not rmst_summary.empty and rmst_horizon:
        lines.append("")
        lines.append(f"Restricted Mean Survival Time (t={rmst_horizon:.1f} months):")
        lines.append("-" * 60)
        for _, row in rmst_summary.iterrows():
            rmst_ci_lower = row.get("rmst_ci_lower", np.nan)
            rmst_ci_upper = row.get("rmst_ci_upper", np.nan)
            rmst_value = row.get("rmst_months", np.nan)
            rmst_str = f"{rmst_value:.1f}" if pd.notna(rmst_value) else "NR"
            if pd.notna(rmst_ci_lower) and pd.notna(rmst_ci_upper):
                ci_str = f" (95% CI: {rmst_ci_lower:.1f}–{rmst_ci_upper:.1f})"
            else:
                ci_str = " (95% CI: NR)"
            lines.append(
                f"{row['ajcc_stage']:>10} | RMST: {rmst_str} mo{ci_str} | "
                f"Events: {int(row['events'])} | n={int(row['patient_count'])}"
            )

    text = "\n".join(lines)
    logger.info("\n%s", text)
    return text
