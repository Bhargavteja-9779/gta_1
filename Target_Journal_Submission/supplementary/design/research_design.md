# Pre-registered research design (written BEFORE any experiment was run; 2026-12-05)

## Working title
Relatedness-aware conformal prediction intervals for genomic selection under family, population and parental shift

## Central hypothesis
Exchangeability-based prediction intervals for genomic prediction (split/CV+ conformal and GBLUP model-based intervals) are calibrated when candidates are exchangeable with the training lines. When candidates come from families, genetic clusters or parents absent from training (the normal breeding use case), they under-cover, and the under-coverage concentrates in the least-related candidates. Calibrating with group-disjoint folds (family-level exchangeability) and normalising scores by the genomic prediction-error variance (PEV) restores marginal coverage for new groups and reduces the dependence of coverage on relatedness.

## Research questions → experiments
- **RQ1 (validity under shift):** Do standard intervals keep nominal coverage under group-held-out deployment on real data? → E1 main evaluation; E2 baselines.
- **RQ2 (conditional validity):** Does coverage depend on a candidate's genomic relationship to the training set? → E1, E8 error analysis (coverage by relatedness quintile).
- **RQ3 (method):** Does relatedness-aware conformal prediction (RACP = group-fold CV+ with PEV-normalised scores and group-balanced weights) restore marginal and relatedness-conditional coverage, and at what width cost? → E1, E3 ablation.
- **RQ4 (generality):** Do results hold across crops, population designs, traits and point predictors (GBLUP, RKHS, LightGBM, MLP), and against true breeding values? → E5 generalisation; E4 robustness; E7 sensitivity.
- **RQ5 (decision relevance and cost):** Do calibrated intervals change selection decisions (FDR of conformal-p-value selection under shift), and what does RACP cost computationally? → E9 decision analysis; E6 efficiency.

## Datasets (all public; see code/data/README.md)
| ID | Crop | n | Markers | Group structure (shift) | Traits |
|---|---|---|---|---|---|
| SOY | Soybean NAM (Xavier et al. 2016; CRAN SoyNAM) | ~5,000 RILs | 4,312 SNP | 40 bi-parental families | yield, height, R8 maturity, protein, oil |
| RICE | Rice diversity panel (Zhao et al. 2011) | 413 | 36,901 SNP | genetic clusters (k-means on PCs; k = 6 pre-set) | flowering time (Arkansas), plant height, seed length, panicle length, amylose |
| WHEAT | CIMMYT wheat (Crossa et al. 2010; BGLR) | 599 | 1,279 DArT | genetic clusters (k = 8 pre-set) | yield in 4 environments |
| MAIZE-H | Maize Dent×Flint hybrids (Technow et al. 2014) | 1,254 hybrids | 35,478 SNP | held-out Dent parents (T1 scheme) | grain yield, grain moisture |
| SIM | Simulated maize DH (synbreedData) | 1,250 | 1,117 SNP | 25 full-sib families; true breeding values known | 1 trait |
k for clusters: k = round(sqrt(n/10)), fixed a priori (RICE 6, WHEAT 8). Sensitivity: k ∈ {4, 8, 16} (E7).

## Scenarios
- **S-RAND:** random 5-fold outer CV over lines (exchangeable reference).
- **S-GROUP:** 5-fold outer CV over groups (all lines of a held-out family/cluster/parent are in the same test fold).
Repeats: R = 10 outer partitions, seeds 0–9 (fixed now). If compute forces fewer repeats for a model, this is documented, and the same seeds are used across methods.

## Point predictors (fixed hyperparameter policy; identical for all interval methods)
GBLUP (REML via spectral decomposition); RKHS (Gaussian-kernel KRR, bandwidth = median squared distance, ridge from REML on the kernel); LightGBM (pre-set: 500 trees, lr 0.05, 31 leaves, colsample 0.3); MLP (sklearn, 2×256 ReLU, early stopping on an internal 10% split).

## Interval methods (α = 0.10 primary; 0.05, 0.20 sensitivity)
Baselines: B1 GBLUP Gaussian (ĝ ± z·√(PEV+σ̂e²)); B2 split conformal, random 25% calibration; B3 CV+ random folds (Barber et al. 2021); B4 conformalised quantile regression with LightGBM quantile models, random split (Romano et al. 2019); B5 locally weighted (normalised) split conformal with learned |residual| model (Lei et al. 2018).
Proposed: **RACP** = CV+ over K = 5 group-disjoint inner folds, scores |y − f̂₋ₖ(x)| / σ̂₋ₖ(x), with σ̂²(x) = PEV₋ₖ(x) + σ̂e² computed from the genomic relationship of x to the fold-training set, and group-balanced score weights (1/n_g).
Ablations: −PEV (unnormalised group-CV+); −group folds (random-fold CV+ with PEV normalisation); −group weights; PEV replaced by (a) 1 − max relationship, (b) learned residual model; kinship-localised weighting (Guan 2023-style) as an alternative adaptivity mechanism.

## Metrics
Marginal coverage; |coverage − (1−α)|; coverage in the lowest-relatedness quintile (relatedness = max genomic relationship to the training set); per-group coverage (share of held-out groups with coverage < 0.8); mean width in phenotypic-SD units; interval (Winkler) score; Pearson r of point predictions (context only). SIM: coverage of true breeding values and of phenotypes.

## Statistical analysis
- Unit of analysis for method comparisons: configuration = dataset × trait × predictor × scenario, with metrics averaged over the 10 repeats.
- Paired Wilcoxon signed-rank tests (RACP vs each competitor) on |coverage gap|, lowest-quintile coverage and interval score; Holm correction within each metric family; effect size = matched-pairs rank-biserial r; median paired difference with bootstrap 95% CI.
- Within configuration: 95% CIs by cluster bootstrap over held-out groups (2,000 resamples).
- Coverage-vs-relatedness: logistic GLM of the coverage indicator on standardized relatedness (slope reported with CI per method).
- No claim of superiority unless the Holm-adjusted p < 0.05 AND the direction is consistent.

## Robustness (E4) / sensitivity (E7)
Training-set size (50%, 100% of available training groups); marker density (500, 1000, all markers); α ∈ {0.05, 0.1, 0.2}; k clusters ∈ {4, 8, 16}; inner folds K ∈ {3, 5, 10}.

## Decision analysis (E9)
Select candidates predicted to exceed the training 75th percentile using conformal p-values with Benjamini–Hochberg at q = 0.2 (Jin & Candès 2023), with random vs group-fold calibration under S-GROUP. Report realised FDR and power.

## Leakage controls
Group-disjoint folds; training-only allele frequencies for centring and G; SoyNAM environment effects estimated from check cultivars only; duplicate/near-duplicate genotype check (IBS > 0.99) between train and test reported; hyperparameters fixed a priori or tuned only inside training folds.
