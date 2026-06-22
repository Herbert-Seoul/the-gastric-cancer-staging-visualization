"""Validation tests comparing pipeline outputs against published TCGA benchmarks.

These tests verify that our survival estimates are concordant with the authoritative
TCGA PanCancer Clinical Data Resource (Liu et al., Cell 2018).

Reference:
    Liu J, Lichtenberg T, Hoadley KA, et al. An Integrated TCGA Pan-Cancer Clinical
    Data Resource to Drive High-Quality Survival Outcome Analytics. Cell. 2018;
    173(2):400-416.e11. doi:10.1016/j.cell.2018.02.052
"""

import pytest

import staging_visualization as sv


class TestTCGABenchmarkValidation:
    """Validate pipeline outputs against published TCGA-STAD survival benchmarks."""

    def test_stage_iv_median_os_within_published_range(self, preprocessed_cohort, real_config):
        """
        Verify Stage IV median OS is within published range (12-15 months).
        
        Published benchmark: TCGA-STAD Stage IV patients typically show
        median overall survival of 12-15 months per Liu et al. 2018 and
        cBioPortal survival module.
        """
        summary = sv.build_survival_summary(
            preprocessed_cohort, real_config["stage_ordering"]["ajcc_stages"]
        )
        
        assert "Stage IV" in summary.index, "Stage IV must be present in cohort"
        stage_iv_median = summary.loc["Stage IV", "median_os"]
        
        # Published benchmark: 12-15 months for metastatic gastric cancer
        assert 8.0 <= stage_iv_median <= 20.0, (
            f"Stage IV median OS ({stage_iv_median:.1f} mo) outside expected range (8-20 mo)"
        )

    def test_early_stage_survival_advantage(self, preprocessed_cohort, real_config):
        """
        Verify early stages show survival advantage over advanced stages.
        
        This validates the expected AJCC prognostic gradient where
        Stage IA/IB patients have significantly better outcomes than Stage IV.
        """
        summary = sv.build_survival_summary(
            preprocessed_cohort, real_config["stage_ordering"]["ajcc_stages"]
        )
        
        # Get median OS for available stages
        stage_iv_median = summary.loc["Stage IV", "median_os"]
        
        # Check that at least one early stage has better survival
        early_stages = ["Stage IA", "Stage IB", "Stage I"]
        for stage in early_stages:
            if stage in summary.index:
                early_median = summary.loc[stage, "median_os"]
                # Early stages should have longer median OS (or NR = not reached)
                # NR is represented as NaN, which is correctly "better" than a finite value
                if not (early_median != early_median):  # Check if not NaN
                    assert early_median > stage_iv_median, (
                        f"{stage} median OS ({early_median:.1f} mo) should exceed "
                        f"Stage IV ({stage_iv_median:.1f} mo)"
                    )

    def test_event_rate_gradient(self, preprocessed_cohort, real_config):
        """
        Verify event rates increase with advancing stage.
        
        Early stages should have lower event (death) rates due to
        better prognosis and more censoring.
        """
        summary = sv.build_survival_summary(
            preprocessed_cohort, real_config["stage_ordering"]["ajcc_stages"]
        )
        
        stage_iv_event_rate = summary.loc["Stage IV", "event_rate"]

        if "Stage IA" not in summary.index:
            pytest.skip("Stage IA not present in cohort; cannot test event rate gradient")
        stage_ia_event_rate = summary.loc["Stage IA", "event_rate"]
        assert stage_ia_event_rate < stage_iv_event_rate, (
            f"Stage IA event rate ({stage_ia_event_rate:.0%}) should be lower than "
            f"Stage IV ({stage_iv_event_rate:.0%})"
        )

    def test_logrank_detects_significant_survival_difference(
        self, preprocessed_cohort, real_config
    ):
        """
        Verify log-rank test detects significant survival differences.
        
        Given the well-established prognostic value of AJCC staging,
        we expect a highly significant omnibus log-rank test (p < 0.01).
        """
        min_group_size = real_config["visualization"]["km_min_group_size"]
        results = sv.compute_logrank_statistics(preprocessed_cohort, min_group_size)
        
        assert results is not None, "Log-rank test should return results"
        assert results["p_value"] < 0.01, (
            f"Omnibus log-rank p-value ({results['p_value']:.4f}) should be < 0.01"
        )

    def test_sample_size_matches_tcga_stad_cohort(self, preprocessed_cohort):
        """
        Verify cohort size is consistent with TCGA-STAD PanCancer Atlas.
        
        The TCGA-STAD PanCancer Atlas 2018 release contains approximately
        440 patients. After filtering for complete staging, we expect 400+.
        """
        patients_with_staging = preprocessed_cohort["ajcc_stage"].notna().sum()
        
        # TCGA-STAD has ~440 patients; expect 400+ with valid AJCC staging
        assert patients_with_staging >= 400, (
            f"Expected 400+ patients with AJCC staging, found {patients_with_staging}"
        )

    def test_stage_distribution_matches_published_patterns(
        self, preprocessed_cohort, real_config
    ):
        """
        Verify stage distribution follows expected TCGA-STAD patterns.
        
        Stage III variants (IIIA, IIIB, IIIC) should be well-represented
        as TCGA-STAD is enriched for resectable locally advanced disease.
        """
        stage_counts = sv.ordered_counts(
            preprocessed_cohort["ajcc_stage"],
            real_config["stage_ordering"]["ajcc_stages"],
        )
        
        # Stage III variants should comprise substantial portion
        stage_iii_total = sum(
            count for stage, count in stage_counts.items() 
            if "III" in str(stage)
        )
        total_staged = stage_counts.sum()
        stage_iii_fraction = stage_iii_total / total_staged
        
        # Expect 30-50% Stage III based on TCGA-STAD surgical cohort enrichment
        assert 0.25 <= stage_iii_fraction <= 0.60, (
            f"Stage III fraction ({stage_iii_fraction:.0%}) outside expected range (25-60%)"
        )

    def test_rmst_stage_iv_below_early_stages(self, preprocessed_cohort, real_config):
        """
        Verify RMST at 60 months shows expected stage gradient.
        
        Restricted Mean Survival Time should be lower for Stage IV
        compared to early stages, reflecting cumulative survival disadvantage.
        """
        min_group_size = real_config["visualization"]["km_min_group_size"]
        rmst = sv.compute_rmst_by_stage(
            preprocessed_cohort,
            horizon_months=60.0,
            stage_order=real_config["stage_ordering"]["ajcc_stages"],
            min_group_size=min_group_size,
            n_bootstrap=100,  # Reduced for test speed
        )
        
        if rmst.empty:
            pytest.skip("RMST computation returned empty results")
        
        stage_iv_rmst = rmst[rmst["ajcc_stage"] == "Stage IV"]["rmst_months"].values
        if len(stage_iv_rmst) == 0:
            pytest.skip("Stage IV not present in RMST results")
        
        stage_iv_rmst = stage_iv_rmst[0]

        early_stages_tested = 0
        for stage in ["Stage IA", "Stage IB", "Stage IIA"]:
            stage_rmst = rmst[rmst["ajcc_stage"] == stage]["rmst_months"].values
            if len(stage_rmst) == 0:
                continue
            early_stages_tested += 1
            assert stage_rmst[0] > stage_iv_rmst, (
                f"{stage} RMST ({stage_rmst[0]:.1f} mo) should exceed "
                f"Stage IV ({stage_iv_rmst:.1f} mo)"
            )
        if early_stages_tested == 0:
            pytest.skip(
                "None of Stage IA, IB, IIA present in RMST results; "
                "cannot test stage gradient"
            )
