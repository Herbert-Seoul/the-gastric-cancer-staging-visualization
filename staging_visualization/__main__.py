"""CLI entrypoint for gastric cancer staging visualization."""

from __future__ import annotations

import logging
from pathlib import Path
from typing import Optional

import pandas as pd

from staging_visualization.config import Config, configure_logging, load_config, parse_args
from staging_visualization.plotting import (
    plot_kaplan_meier,
    plot_stage_panels,
    plot_survival_by_stage,
    plot_tn_heatmap,
    print_summary,
)
from staging_visualization.preprocessing import load_cohort, preprocess
from staging_visualization.survival import (
    build_survival_summary,
    compute_logrank_statistics,
    compute_rmst_by_stage,
)
from staging_visualization.utils import ordered_counts, resolve_path

logger = logging.getLogger(__name__)


def main() -> None:
    """
    CLI entrypoint: orchestrate configuration, preprocessing, analyses, and output.

    Returns
    -------
    None
    """
    args = parse_args()
    log_file = resolve_path(args.log_file, relative_to_base=False) if args.log_file else None
    configure_logging(verbosity=args.verbose, log_file=log_file)
    logger.info("Starting gastric cancer staging visualization")
    config: Config = load_config(args.config)
    file_settings = config["file_settings"]
    stage_ordering = config["stage_ordering"]
    visualization = config["visualization"]
    analysis = config["analysis"]

    data_path = (
        resolve_path(args.data, relative_to_base=False)
        if args.data
        else file_settings["default_data_path"]
    )
    figures_dir = (
        resolve_path(args.output_dir, relative_to_base=False)
        if args.output_dir
        else file_settings["default_output_dir"]
    )
    km_min_group = (
        args.km_min_group if args.km_min_group is not None else visualization["km_min_group_size"]
    )
    figure_dpi = file_settings["figure_dpi"]
    figure_filenames = visualization["filenames"]
    random_seed = args.seed if args.seed is not None else analysis["random_seed"]

    df_raw = load_cohort(data_path)
    try:
        df = preprocess(df_raw, config)
    except (ValueError, KeyError) as exc:
        logger.error("Data validation failed: %s", exc)
        raise SystemExit(1) from exc

    figures_dir.mkdir(parents=True, exist_ok=True)

    stage_counts = ordered_counts(df["ajcc_stage"], stage_ordering["ajcc_stages"])
    t_counts = ordered_counts(df["t_stage"], stage_ordering["t_stages"])
    n_counts = ordered_counts(df["n_stage"], stage_ordering["n_stages"])
    m_counts = ordered_counts(df["m_stage"], stage_ordering["m_stages"])

    generated_files: list[Path] = []
    skipped_outputs: list[str] = []

    stage_distribution_path = figures_dir / figure_filenames["stage_distribution"]
    plot_stage_panels(
        t_counts=t_counts,
        n_counts=n_counts,
        m_counts=m_counts,
        stage_counts=stage_counts,
        output_path=stage_distribution_path,
        figure_dpi=figure_dpi,
    )
    generated_files.append(stage_distribution_path)

    heatmap_path = figures_dir / figure_filenames["tn_heatmap"]
    if plot_tn_heatmap(
        df,
        heatmap_path,
        t_stage_order=stage_ordering["t_stages"],
        n_stage_order=stage_ordering["n_stages"],
        figure_dpi=figure_dpi,
    ):
        generated_files.append(heatmap_path)
    else:
        skip_msg = f"{heatmap_path} (insufficient paired T/N annotations)"
        logger.warning("Skipped figure generation: %s", skip_msg)
        skipped_outputs.append(skip_msg)

    survival_summary = build_survival_summary(df, stage_ordering["ajcc_stages"])
    survival_path = figures_dir / figure_filenames["survival_by_stage"]
    if plot_survival_by_stage(
        survival_summary,
        survival_path,
        min_group_size=km_min_group,
        figure_dpi=figure_dpi,
    ):
        generated_files.append(survival_path)
    else:
        skip_msg = (
            f"{survival_path} (insufficient AJCC stage + survival duration data or "
            f"no stages met min_group_size={km_min_group})"
        )
        logger.warning("Skipped figure generation: %s", skip_msg)
        skipped_outputs.append(skip_msg)

    km_path = figures_dir / figure_filenames["km_by_stage"]
    if plot_kaplan_meier(
        df,
        km_path,
        stage_order=stage_ordering["ajcc_stages"],
        min_group_size=km_min_group,
        figure_dpi=figure_dpi,
    ):
        generated_files.append(km_path)
    else:
        skip_msg = f"{km_path} (no stages met km_min_group={km_min_group})"
        logger.warning("Skipped figure generation: %s", skip_msg)
        skipped_outputs.append(skip_msg)

    logrank_results = compute_logrank_statistics(df, min_group_size=km_min_group)
    rmst_summary: Optional[pd.DataFrame] = None
    if args.rmst_months is not None:
        if args.rmst_months <= 0:
            logger.error("rmst-months must be a positive value.")
            raise SystemExit(1)
        rmst_summary = compute_rmst_by_stage(
            df,
            horizon_months=args.rmst_months,
            stage_order=stage_ordering["ajcc_stages"],
            min_group_size=km_min_group,
            random_state=random_seed,
        )
        if not rmst_summary.empty:
            rmst_output_path = figures_dir / figure_filenames["rmst_by_stage"]
            rmst_summary.to_csv(rmst_output_path, index=False)
            generated_files.append(rmst_output_path)
        else:
            skip_msg = (
                f"{figures_dir / figure_filenames['rmst_by_stage']} "
                f"(insufficient AJCC stage + survival duration data "
                f"or no stages met min_group_size={km_min_group} for RMST)"
            )
            logger.warning("Skipped RMST computation: %s", skip_msg)
            skipped_outputs.append(skip_msg)

    summary_text = print_summary(
        stage_counts, survival_summary, logrank_results, rmst_summary, args.rmst_months
    )
    stats_output_path = figures_dir / figure_filenames["statistical_summary"]
    stats_output_path.write_text(summary_text + "\n", encoding="utf-8")
    generated_files.append(stats_output_path)
    if generated_files:
        logger.info("Generated files:")
        for path in generated_files:
            logger.info("  - %s", path)
    else:
        logger.warning("No figures generated.")
    if skipped_outputs:
        logger.warning("Skipped outputs:")
        for message in skipped_outputs:
            logger.warning("  - %s", message)


if __name__ == "__main__":
    main()
