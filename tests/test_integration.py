"""Integration tests using bundled TCGA data."""

import pandas as pd
import pytest

import staging_visualization as sv


class TestEndToEndWithRealData:
    """Integration tests that validate the full pipeline with real TCGA data."""

    def test_cohort_loads_successfully(self, real_cohort):
        """Verify that the TCGA STAD cohort loads with expected size."""
        assert len(real_cohort) > 400  # TCGA STAD has ~440 patients

    def test_preprocessing_completes(self, real_cohort, real_config):
        """Verify that preprocessing runs without errors and produces expected columns."""
        df = sv.preprocess(real_cohort, real_config)
        assert "ajcc_stage" in df.columns
        assert "survival_event" in df.columns
        assert df["ajcc_stage"].notna().sum() > 0

    def test_survival_summary_generates(self, real_cohort, real_config):
        """Verify that survival summary can be computed from real data."""
        df = sv.preprocess(real_cohort, real_config)
        summary = sv.build_survival_summary(df, real_config["stage_ordering"]["ajcc_stages"])
        assert not summary.empty
        assert "median_os" in summary.columns
        valid_medians = summary["median_os"].dropna()
        assert (valid_medians > 0).all(), "All computed median OS values should be positive"
        for stage in summary.index:
            row = summary.loc[stage]
            lower = row.get("median_os_ci_lower")
            upper = row.get("median_os_ci_upper")
            if pd.notna(lower) and pd.notna(upper):
                assert lower <= upper, f"CI lower > upper for {stage}"

    def test_logrank_statistics_computes(self, real_cohort, real_config):
        """Verify that log-rank statistics can be computed."""
        df = sv.preprocess(real_cohort, real_config)
        min_group_size = real_config["visualization"]["km_min_group_size"]
        results = sv.compute_logrank_statistics(df, min_group_size=min_group_size)
        assert results is not None
        assert "test_statistic" in results
        assert "p_value" in results
        assert results["p_value"] < 0.05  # Expect significant difference between stages

    def test_stage_distribution_is_reasonable(self, real_cohort, real_config):
        """Verify that stage distribution matches expected TCGA patterns."""
        df = sv.preprocess(real_cohort, real_config)
        stage_counts = sv.ordered_counts(
            df["ajcc_stage"], real_config["stage_ordering"]["ajcc_stages"]
        )

        # Verify we have multiple stages represented
        assert len(stage_counts) >= 8

        # Stage III variants should be well-represented in TCGA STAD
        stage_iii_variants = [s for s in stage_counts.index if "III" in s]
        assert len(stage_iii_variants) >= 1

    def test_tnm_staging_completeness(self, real_cohort, real_config):
        """Verify that T, N, M staging data is present."""
        df = sv.preprocess(real_cohort, real_config)

        # Most patients should have T and N staging
        assert df["t_stage"].notna().sum() > 300
        assert df["n_stage"].notna().sum() > 300

    def test_survival_data_quality(self, real_cohort, real_config):
        """Verify that survival data meets quality expectations."""
        df = sv.preprocess(real_cohort, real_config)

        # Most patients should have survival data
        survival_data = df.dropna(subset=["overall_survival_months", "ajcc_stage"])
        assert len(survival_data) > 350

        # Event rate should be in reasonable range (30-50% for cancer cohorts)
        event_rate = survival_data["survival_event"].mean()
        assert 0.25 < event_rate < 0.55

    def test_rmst_computation_with_real_data(self, real_cohort, real_config):
        """Verify RMST can be computed with real data."""
        df = sv.preprocess(real_cohort, real_config)
        min_group_size = real_config["visualization"]["km_min_group_size"]

        rmst = sv.compute_rmst_by_stage(
            df,
            horizon_months=60.0,  # 5-year horizon
            stage_order=real_config["stage_ordering"]["ajcc_stages"],
            min_group_size=min_group_size,
            n_bootstrap=100,  # Reduced for test speed
        )

        assert not rmst.empty
        assert "rmst_months" in rmst.columns
        assert "rmst_ci_lower" in rmst.columns
        assert "rmst_ci_upper" in rmst.columns

        # RMST values should be positive and less than horizon
        assert (rmst["rmst_months"] > 0).all()
        assert (rmst["rmst_months"] <= 60.0).all()
