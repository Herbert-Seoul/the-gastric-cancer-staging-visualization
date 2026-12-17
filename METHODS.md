# Statistical Methods Supplement

This document provides detailed statistical methodology for the gastric cancer staging visualization pipeline, intended as a technical appendix for dissertation reviewers.

## Survival Analysis Framework

### Kaplan-Meier Estimation
Survival curves are estimated using the product-limit estimator (Kaplan & Meier, 1958). Confidence intervals are computed using Greenwood's formula for variance estimation.

### Log-Rank Testing
Between-group survival comparisons use the Mantel-Cox log-rank test. For the omnibus (k-group) test, we report the chi-square statistic with k-1 degrees of freedom.

### Multiple Testing Correction
Pairwise log-rank comparisons are adjusted using the Benjamini-Hochberg procedure (Benjamini & Hochberg, 1995) to control the false discovery rate at α = 0.05.

**Rationale:** FDR control is preferred over family-wise error rate methods (e.g., Bonferroni) for exploratory survival analyses where:
- The number of comparisons is moderate (36 pairwise comparisons for 9 stages)
- Some false positives are tolerable in exchange for reduced Type II error
- The analysis is exploratory, and no confirmatory claim is made

### Restricted Mean Survival Time (RMST)
RMST is computed as the area under the Kaplan-Meier curve up to a specified time horizon τ:

$$\text{RMST}(\tau) = \int_0^\tau \hat{S}(t) \, dt$$

Confidence intervals are derived via percentile bootstrap (1000 iterations by default).

**Clinical Interpretation:** RMST represents the average survival time over a fixed horizon, providing a clinically interpretable alternative to hazard ratios that does not assume proportional hazards.

## Minimum Sample Size Rationale

Stages with n < 15 are excluded from Kaplan-Meier visualization and log-rank testing.

**Justification:**
- This is a pragmatic choice that keeps clinically relevant stages in the figure
- It is too small for stable medians: Stage IA has 15 patients and only 2 deaths
- Stage-specific medians from small groups should not be cited

## References

1. Kaplan EL, Meier P. Nonparametric estimation from incomplete observations. J Am Stat Assoc. 1958;53(282):457-481.
2. Benjamini Y, Hochberg Y. Controlling the false discovery rate: a practical and powerful approach to multiple testing. J R Stat Soc B. 1995;57(1):289-300.
3. Royston P, Parmar MK. Restricted mean survival time: an alternative to the hazard ratio for the design and analysis of randomized trials with a time-to-event outcome. BMC Med Res Methodol. 2013;13:152.
