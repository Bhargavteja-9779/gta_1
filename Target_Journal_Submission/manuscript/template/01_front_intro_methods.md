# Introduction

Genomic selection ranks selection candidates by their predicted genetic merit before they are phenotyped (Meuwissen et al., 2001; Heffner et al., 2009; Crossa et al., 2017). Most methodological work compares point predictors by predictive ability, usually the Pearson correlation between predictions and observed phenotypes in cross-validation (de los Campos et al., 2013; Azodi et al., 2019; Montesinos-López et al., 2021). Breeding decisions, however, are made one candidate at a time and under uncertainty. A breeder deciding whether to advance a line, or how many lines to advance from a cross, gains from a statement of the form "the phenotype of this candidate will fall within [a, b] with probability 0.90", provided the statement is actually true at that rate for the candidates being judged.

Two families of tools can produce such intervals. The first is model based. In genomic best linear unbiased prediction (GBLUP; VanRaden, 2008), the prediction-error variance (PEV) of a candidate follows from mixed-model theory (Henderson, 1975). The PEV grows as the candidate's genomic relationship to the training population weakens, which formalises the long-standing observation that prediction accuracy depends on relatedness (Habier et al., 2007; Clark et al., 2012; Pszczola et al., 2012; Rincent et al., 2012). Gaussian intervals built from the PEV are exact only if the model, including its variance components and normality, is correct. The second family is conformal prediction, which turns any point predictor into intervals with a finite-sample marginal coverage guarantee (Vovk et al., 2005; Lei et al., 2018; Angelopoulos and Bates, 2023). Split conformal prediction, CV+ and the jackknife+ (Barber et al., 2021), locally weighted variants (Papadopoulos et al., 2002; Lei et al., 2018) and conformalised quantile regression (Romano et al., 2019) all derive their guarantee from one assumption: the test candidate is exchangeable with the calibration data.

That assumption is natural in random cross-validation, but it is not how genomic selection is deployed. Candidates typically come from new bi-parental families, new breeding cycles, other genetic groups, or crosses involving parents that were never phenotyped. Random cross-validation overstates accuracy under such structure (Werner et al., 2020), and predictions across families or populations are less accurate than within them (Riedelsheimer et al., 2013). For uncertainty quantification the consequence can be more serious than lower accuracy. If calibration residuals come from individuals more closely related to the training set than the candidates are, conformal quantiles may be too small, and coverage may fail precisely for the least-related candidates, which are often the ones a breeder knows least about. Statistical theory offers routes around the failure of exchangeability: weighted conformal prediction under covariate shift (Tibshirani et al., 2019), bounds on coverage loss under non-exchangeability (Barber et al., 2023), hierarchical conformal prediction for new groups (Dunn et al., 2023), localised conformal prediction (Guan, 2023) and conditional guarantees over function classes (Gibbs et al., 2025). These methods have not been examined for genomic prediction, where the shift is defined by genomic relationships and where mixed-model theory already supplies a relatedness-dependent measure of uncertainty.

Uncertainty quantification for genomic selection has only recently been examined. In a study of five simulated sesame panels, split-conformal calibration restored nominal coverage for GBLUP and deep-learning predictors; coverage changed little for an unseen, weakly differentiated subpopulation but fell to about 0.73 in an unseen environment (Kumar et al., 2026). Other recent work has questioned whether Pearson's r captures decision-level behaviour (Wang and Yan, 2026) and has benchmarked general-purpose learners, including under leave-families-out validation (Flagel, 2026, preprint). To our knowledge, no study has asked on real breeding data (i) whether interval coverage survives the shift from random cross-validation to new families, genetic clusters or parents, (ii) whether coverage depends on a candidate's genomic relationship to the training set, and (iii) whether calibration that respects the group structure, combined with mixed-model PEV, corrects these failures.

We address these questions with five public datasets that represent different kinds of relatedness shift. They are a soybean nested association mapping population (40 bi-parental families), a rice diversity panel and a CIMMYT wheat panel (genetic clusters), a maize Dent × Flint hybrid population (untested Dent parents), and a simulated maize population with known true breeding values. On these we evaluate four point predictors and twelve interval methods. We introduce relatedness-aware conformal prediction (RACP). RACP calibrates with group-disjoint folds, normalises scores by the genomic PEV computed from each candidate's relationship to the training data, and weights groups equally. Our research questions were fixed before any experiment was run (Supplementary Material): RQ1, do standard intervals keep nominal coverage under group shift; RQ2, does coverage depend on relatedness; RQ3, does RACP restore marginal and relatedness-conditional coverage, and at what width cost; RQ4, do the results generalise across crops, designs, traits and predictors; and RQ5, do calibrated intervals change selection decisions, and what do they cost computationally?

# Materials and Methods

## Datasets

All datasets are publicly available (Table 1; Data Availability Statement). Genotype quality control used genotypes only. Markers with more than 20% missing calls or a minor allele frequency below 0.05 were removed, and remaining missing dosages were mean-imputed.

*Soybean NAM (SOY).* The SoyNAM population comprises recombinant inbred lines from 40 bi-parental families that share the common parent IA3023, evaluated in 18 environments (Song et al., 2017; Diers et al., 2018; Xavier et al., 2016). We analysed yield, plant height, days to maturity (R8), seed protein and seed oil. Environment effects were estimated from check cultivars only and subtracted from each line's records before averaging per line, so no line's phenotype was used to adjust another line. To keep the full experimental grid computationally feasible, the main analysis uses 60 randomly chosen lines per family ({{soy_n}} lines, all 40 families). All {{soyfull_n}} lines were analysed with GBLUP as a check (Supplementary Table S3).

*Rice diversity panel (RICE).* {{rice_n}} *Oryza sativa* accessions genotyped with the 44K SNP array (Zhao et al., 2011). Traits were flowering time at Arkansas, plant height, seed length, panicle length and amylose content.

*CIMMYT wheat (WHEAT).* {{wheat_n}} historical CIMMYT lines genotyped with DArT markers and evaluated for grain yield in four target environments, treated as four traits (Crossa et al., 2010; Pérez and de los Campos, 2014).

*Maize hybrids (MAIZEH).* {{maizeh_n}} single-cross hybrids between {{maizeh_dent}} Dent and 86 Flint inbred lines, phenotyped for grain yield and grain moisture (Technow et al., 2014; Covarrubias-Pazaran, 2016). Hybrid genotypes were obtained as the sum of the two parental gametes.

*Simulated maize (SIM).* {{sim_n}} doubled-haploid lines from 25 full-sib families of a simulated breeding programme with a plot heritability of 0.197 and known true breeding values (Wimmer et al., 2012). SIM provides a ground truth that real data cannot.

## Deployment scenarios and genomic relatedness

Each configuration (dataset × trait × point predictor) was evaluated under two pre-specified scenarios using five-fold outer cross-validation. In the *random* scenario (S-RAND), lines were assigned to folds at random, so candidates were exchangeable with training lines. In the *new-group* scenario (S-GROUP), entire groups were assigned to folds, so every candidate belonged to a group absent from training. The groups were families (SOY, SIM), Dent parents (MAIZEH; the Flint parent of a candidate could have been seen, as in the "T1" hybrid-prediction setting) and genetic clusters (RICE, WHEAT). Clusters were obtained by k-means on the first ten principal components of the standardised marker matrix, with k fixed in advance as round(√(n/10)) (k = 6 for RICE, k = 8 for WHEAT). Sensitivity to k (4 and 16) was evaluated separately. Groups were assigned to folds at random, balancing fold sizes. Outer partitions used seeds 0–9 for GBLUP and RKHS (ten repeats) and seeds 0–4 for LightGBM and MLP (five repeats). These seeds were fixed in advance and shared across all interval methods.

A candidate's relatedness to the training set was summarised by its maximum genomic relationship to any training line, computed from the VanRaden (2008) relationship matrix with allele frequencies estimated in the training fold only (pre-specified measure). Coverage was evaluated within quintiles of this quantity. Because the raw relationship also reflects the candidate's self-relationship, which varies with inbreeding, we repeated the relatedness analyses with the maximum relationship on the correlation scale, $\max_j G_{xj}/\sqrt{G_{xx}G_{jj}}$. This sensitivity analysis was added after the experiments and is reported as post hoc.

## Point predictors

Four point predictors were used, with hyperparameters fixed in advance or estimated inside training folds only. These were GBLUP, with variance components estimated by restricted maximum likelihood (REML; Patterson and Thompson, 1971) through a spectral decomposition (Kang et al., 2008); RKHS regression with a Gaussian kernel (bandwidth equal to the median squared Euclidean distance between training lines; variance components by REML; Gianola and van Kaam, 2008); LightGBM gradient-boosted trees (Ke et al., 2017; 300 trees, learning rate 0.05, 15 leaves, column subsampling 0.3, row subsampling 0.8); and a multilayer perceptron with one hidden layer of 128 ReLU units, L2 penalty 1.0 and early stopping (Pedregosa et al., 2011). For computational reasons, LightGBM and the MLP used at most 2,000 evenly spaced markers.

## Prediction intervals

For a candidate with genotype $x$, every method returns an interval $[\ell(x), u(x)]$ targeting $\Pr\{y \in [\ell(x),u(x)]\} \ge 1-\alpha$, with $\alpha = 0.10$ as the primary level and $\alpha \in \{0.05, 0.20\}$ for sensitivity.

*GBLUP-Gaussian (GAUSS).* Let $K$ be the training relationship matrix, $\delta = \sigma^2_e/\sigma^2_g$ the REML variance ratio, $k_x$ the vector of relationships between $x$ and the training lines and $k_{xx}$ the self-relationship. The PEV of the genetic value of a new candidate (Henderson, 1975) is

$$\mathrm{PEV}(x) = \sigma^2_g(k_{xx} - k_x^{\top} P k_x),\qquad P = (K+\delta I)^{-1} - \frac{(K+\delta I)^{-1}\mathbf{1}\mathbf{1}^{\top}(K+\delta I)^{-1}}{\mathbf{1}^{\top}(K+\delta I)^{-1}\mathbf{1}}, \qquad (1)$$

and the predictive standard deviation of the phenotype is

$$\sigma(x) = \sqrt{\mathrm{PEV}(x) + \sigma^2_e}. \qquad (2)$$

GAUSS uses $\hat f(x) \pm z_{1-\alpha/2}\,\sigma(x)$. It applies to GBLUP only.

*Split conformal prediction (SCP).* The predictor is fitted on a random 75% of the training lines, and the $\lceil(1-\alpha)(n_c+1)\rceil$-th smallest absolute residual on the remaining $n_c$ lines gives the interval half-width (Lei et al., 2018). This is the calibration approach evaluated by Kumar et al. (2026).

*CV+ (CVplus).* With $K=5$ random folds, let $\hat f_{-k}$ be the predictor fitted without fold $k$ and $R_i = |y_i - \hat f_{-k(i)}(x_i)|$ the out-of-fold residual of training line $i$. The CV+ interval (Barber et al., 2021) is

$$[\hat q^{-}_{\alpha}\{\hat f_{-k(i)}(x) - R_i\},\; \hat q^{+}_{1-\alpha}\{\hat f_{-k(i)}(x) + R_i\}], \qquad (3)$$

where $\hat q^{+}_{1-\alpha}$ is the $\lceil(1-\alpha)(n+1)\rceil$-th smallest value and $\hat q^{-}_{\alpha}$ the $\lfloor \alpha(n+1)\rfloor$-th smallest value over the $n$ training lines.

*Conformalised quantile regression (CQR).* LightGBM quantile regressions at levels $\alpha/2$ and $1-\alpha/2$ are fitted on 75% of the lines and conformalised on the remaining 25% (Romano et al., 2019). Because CQR does not use the point predictor, it was computed once per split and reported with the GBLUP configurations.

*Locally weighted conformal prediction (LWCP).* A mean model is fitted on 50% of the lines and a spread model (GBLUP regression of log absolute residuals) on a further 25%. Normalised residuals on the last 25% are then conformalised (Lei et al., 2018).

## Relatedness-aware conformal prediction (RACP)

RACP modifies CV+ in three ways, each motivated by the structure of genomic selection.

*Group-disjoint calibration folds.* The $K$ inner folds are formed from whole groups, so each out-of-fold residual is the residual of a line whose group was absent from the fitted model. This mirrors deployment: a candidate from a new family is predicted by a model that has never seen that family. If groups are exchangeable draws from a population of groups (a two-layer hierarchical model), residuals computed in this way are approximately exchangeable with the residual of a new candidate (Dunn et al., 2023). The approximation arises because fold models are fitted on fewer groups than the final model, which tends to make the intervals conservative.

*PEV-normalised scores.* Scores are standardised by the GBLUP predictive standard deviation $\sigma_{-k}(x)$ of Equation 2, computed from the relationships between a line and the fold-training set:

$$R_i = \frac{|y_i - \hat f_{-k(i)}(x_i)|}{\sigma_{-k(i)}(x_i)}, \qquad (4)$$

$$C(x) = [\hat q^{-}_{\alpha,w}\{\hat f_{-k(i)}(x) - R_i\,\sigma_{-k(i)}(x)\},\; \hat q^{+}_{1-\alpha,w}\{\hat f_{-k(i)}(x) + R_i\,\sigma_{-k(i)}(x)\}]. \qquad (5)$$

The normalisation transfers relatedness information from mixed-model theory to any point predictor: intervals widen for candidates distantly related to the training data and narrow for close relatives. $\sigma_{-k}$ is always computed with GBLUP, even when the point predictor is RKHS, LightGBM or an MLP.

*Group-balanced weights.* The weighted quantiles in Equation 5 give each training line the weight $w_i \propto 1/n_{g(i)}$, where $n_{g(i)}$ is the size of its group, so that every group contributes the same total weight. This follows the pooling of within-group empirical distributions used for new-group prediction in hierarchical conformal inference (Dunn et al., 2023) and prevents large groups from dominating calibration. The weighted quantile places a point mass equal to the mean weight at $+\infty$ (Tibshirani et al., 2019), which reduces to the usual CV+ quantile when all weights are equal.

## Ablations

Each RACP component was removed or replaced in turn: without PEV normalisation (A_noPEV); random instead of group folds (A_noGroup); uniform instead of group-balanced weights (A_noWeight); $\sigma$ replaced by $1-\rho_{\max}(x)+0.05$, where $\rho_{\max}$ is the maximum relationship correlation to the fold-training set (A_relSD); $\sigma$ learned by GBLUP regression of log absolute in-sample residuals (A_learnSD); and kinship-localised weighting instead of normalisation, $w_i(x) \propto \exp\{\rho(x,x_i)/0.1\}/n_{g(i)}$ (A_local), in the spirit of localised conformal prediction (Guan, 2023).

## Evaluation metrics

Per repeat, every line was a test candidate exactly once. We computed marginal coverage; absolute coverage error $|\text{coverage} - (1-\alpha)|$; coverage in the lowest and highest relatedness quintiles and their difference (coverage gradient); the share of held-out groups whose coverage fell more than 0.10 below nominal; mean interval width in units of the phenotypic standard deviation; and the interval score (Gneiting and Raftery, 2007), $(u-\ell) + \tfrac{2}{\alpha}(\ell-y)_+ + \tfrac{2}{\alpha}(y-u)_+$, which rewards narrow intervals and penalises misses. For SIM we also report coverage of the true breeding values. Pearson's r of the point predictions is reported for context.

## Decision analysis

Following Jin and Candès (2022, preprint), we selected candidates predicted to exceed the 75th percentile $c$ of the training phenotypes using conformal p-values with the clipped score $V(x,y) = M\,\mathbb{1}\{y>c\} + c\,\mathbb{1}\{y\le c\} - \hat f(x)$ and the Benjamini–Hochberg procedure at a false discovery rate (FDR) of $q = 0.20$ (Benjamini and Hochberg, 1995). We compared three calibration sets: a random 25% of training lines (RAND), 25% of training groups (GROUP), and GROUP with scores divided by $\sigma(x)$ (GROUP_PEV). The point model was GBLUP throughout. We report the realised FDR and power per outer fold, averaged over ten repeats.

## Statistical analysis

The unit of analysis for comparing methods was the configuration (dataset × trait × predictor) within a scenario, with metrics averaged over repeats. RACP was compared with each competitor and ablation using two-sided Wilcoxon signed-rank tests on paired configuration-level values. Holm's correction was applied within each metric and scenario (Holm, 1979). We report the median paired difference with a bootstrap 95% confidence interval (5,000 resamples), the matched-pairs rank-biserial correlation as effect size (Kerby, 2014), and the share of configurations in which RACP was better. Departure of each method's coverage from nominal was tested with one-sample Wilcoxon tests. The dependence of coverage on relatedness was estimated by logistic regression of the coverage indicator on standardised relatedness, with cluster-robust standard errors by group. Confidence intervals for coverage within a configuration were obtained by a cluster bootstrap over groups (2,000 resamples). Superiority was claimed only when the Holm-adjusted p-value was below 0.05.

## Robustness, sensitivity and computational cost

For the primary trait of each dataset (GBLUP, S-GROUP), we repeated the analysis with 50% of the training groups, with 500 or 1,000 markers, with K = 3 or 10 inner folds and, for RICE and WHEAT, with 4 or 16 genetic clusters. Wall-clock time and peak additional memory were measured on a single CPU thread for one outer split per dataset and predictor (three repeats).

## Implementation and reproducibility

All analyses were implemented in Python 3.13 (NumPy, SciPy, scikit-learn, LightGBM, statsmodels). The GBLUP predictions and PEVs were verified against brute-force mixed-model equations in unit tests. A single command (`python run_all.py --mode full`) downloads the data, verifies checksums, runs all experiments and regenerates every table, figure and number reported here. The research design, hypotheses and seeds were recorded before the experiments, and all deviations are documented (Supplementary Material).
