---
title: "Prediction intervals for genomic selection fail on new families and genetic groups: diagnosis and group-aware conformal calibration on five crop datasets"
---

**Running title:** Conformal intervals under relatedness shift

**Authors:** [Author name(s)]^1^\*

^1^ [Department, Institution, City, Country]

\*Correspondence: [Corresponding author name], [e-mail address]

**Article type:** Original Research

**Section:** Plant Bioinformatics

**Keywords:** genomic selection, prediction intervals, conformal prediction, uncertainty quantification, genomic relationship, GBLUP, prediction error variance, distribution shift

# Abstract {.unnumbered}

Genomic selection decisions are made one candidate at a time, yet methods are compared almost exclusively by point accuracy. Prediction intervals with a stated coverage would let breeders judge each candidate's uncertainty, but conformal prediction and mixed-model intervals assume that candidates resemble the calibration data. In breeding, candidates usually come from families, clusters or parents absent from training. We evaluated whether interval coverage survives this relatedness shift on four public crop datasets (soybean NAM families, rice and wheat diversity panels, maize Dent × Flint hybrids) and one simulated maize programme with known breeding values. The design covered 17 traits, four point predictors (GBLUP, RKHS, LightGBM, MLP) and twelve interval methods, compared under random and new-group cross-validation with repeated, pre-specified partitions. Under random cross-validation, all standard methods were close to the nominal 90% (median coverage {{rand_SCP_cov_med}}–{{rand_GAUSS_cov_med}} for split conformal and GBLUP-Gaussian intervals). When candidates came from new groups, median coverage fell to {{group_SCP_cov_med}} for split conformal prediction, {{group_CVplus_cov_med}} for CV+, {{group_GAUSS_cov_med}} for GBLUP-Gaussian intervals and {{group_CQR_cov_med}} for conformalised quantile regression, with minima of {{group_SCP_cov_min}} in single configurations. Coverage deficits affected whole held-out groups and exceeded the gradient along each candidate's genomic relationship to the training lines. We propose relatedness-aware conformal prediction (RACP), which calibrates CV+ with group-disjoint folds, normalises scores by the GBLUP prediction-error variance and weights groups equally. Under new-group shift, RACP gave a median coverage of {{group_RACP_cov_med}}, reduced the absolute coverage error relative to split conformal, CV+ and locally weighted conformal prediction (Holm-adjusted p {{T_group_gap_CVplus_p}} or smaller) and had the lowest median interval score of all methods. The price was intervals {{T_group_width_GAUSS_md}} phenotypic standard deviations wider than GBLUP-Gaussian intervals. Ablations showed that the group-disjoint folds account for nearly all of the gain; PEV normalisation added a small improvement in interval score and group weights mattered little. Under random cross-validation, RACP was conservative (median coverage {{rand_RACP_cov_med}}). Coverage remained below nominal for a rice trait whose error spread differed strongly among clusters, and group-based calibration did not control the false discovery rate of conformal selection. Interval methods for genomic selection should therefore be validated, and calibrated, at the level at which candidates are new.

