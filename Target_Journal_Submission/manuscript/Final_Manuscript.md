# Introduction

Genomic selection ranks selection candidates by their predicted genetic merit before they are phenotyped (Meuwissen et al., 2001; Heffner et al., 2009; Crossa et al., 2017). Most methodological work compares point predictors by predictive ability, usually the Pearson correlation between predictions and observed phenotypes in cross-validation (de los Campos et al., 2013; Azodi et al., 2019; Montesinos-López et al., 2021). Breeding decisions, however, are made one candidate at a time and under uncertainty. A breeder deciding whether to advance a line, or how many lines to advance from a cross, gains from a statement of the form "the phenotype of this candidate will fall within [a, b] with probability 0.90", provided the statement is actually true at that rate for the candidates being judged.

Two families of tools can produce such intervals. The first is model based. In genomic best linear unbiased prediction (GBLUP; VanRaden, 2008), the prediction-error variance (PEV) of a candidate follows from mixed-model theory (Henderson, 1975). The PEV grows as the candidate's genomic relationship to the training population weakens, which formalises the long-standing observation that prediction accuracy depends on relatedness (Habier et al., 2007; Clark et al., 2012; Pszczola et al., 2012; Rincent et al., 2012). Gaussian intervals built from the PEV are exact only if the model, including its variance components and normality, is correct. The second family is conformal prediction, which turns any point predictor into intervals with a finite-sample marginal coverage guarantee (Vovk et al., 2005; Lei et al., 2018; Angelopoulos and Bates, 2023). Split conformal prediction, CV+ and the jackknife+ (Barber et al., 2021), locally weighted variants (Papadopoulos et al., 2002; Lei et al., 2018) and conformalised quantile regression (Romano et al., 2019) all derive their guarantee from one assumption: the test candidate is exchangeable with the calibration data.

That assumption is natural in random cross-validation, but it is not how genomic selection is deployed. Candidates typically come from new bi-parental families, new breeding cycles, other genetic groups, or crosses involving parents that were never phenotyped. Random cross-validation overstates accuracy under such structure (Werner et al., 2020), and predictions across families or populations are less accurate than within them (Riedelsheimer et al., 2013). For uncertainty quantification the consequence can be more serious than lower accuracy. If calibration residuals come from individuals more closely related to the training set than the candidates are, conformal quantiles may be too small, and coverage may fail precisely for the least-related candidates, which are often the ones a breeder knows least about. Statistical theory offers routes around the failure of exchangeability: weighted conformal prediction under covariate shift (Tibshirani et al., 2019), bounds on coverage loss under non-exchangeability (Barber et al., 2023), hierarchical conformal prediction for new groups (Dunn et al., 2023), localised conformal prediction (Guan, 2023) and conditional guarantees over function classes (Gibbs et al., 2025). These methods have not been examined for genomic prediction, where the shift is defined by genomic relationships and where mixed-model theory already supplies a relatedness-dependent measure of uncertainty.

Uncertainty quantification for genomic selection has only recently been examined. In a study of five simulated sesame panels, split-conformal calibration restored nominal coverage for GBLUP and deep-learning predictors; coverage changed little for an unseen, weakly differentiated subpopulation but fell to about 0.73 in an unseen environment (Kumar et al., 2026). Other recent work has questioned whether Pearson's r captures decision-level behaviour (Wang and Yan, 2026) and has benchmarked general-purpose learners, including under leave-families-out validation (Flagel, 2026, preprint). To our knowledge, no study has asked on real breeding data (i) whether interval coverage survives the shift from random cross-validation to new families, genetic clusters or parents, (ii) whether coverage depends on a candidate's genomic relationship to the training set, and (iii) whether calibration that respects the group structure, combined with mixed-model PEV, corrects these failures.

We address these questions with five public datasets that represent different kinds of relatedness shift. They are a soybean nested association mapping population (40 bi-parental families), a rice diversity panel and a CIMMYT wheat panel (genetic clusters), a maize Dent × Flint hybrid population (untested Dent parents), and a simulated maize population with known true breeding values. On these we evaluate four point predictors and twelve interval methods. We introduce relatedness-aware conformal prediction (RACP). RACP calibrates with group-disjoint folds, normalises scores by the genomic PEV computed from each candidate's relationship to the training data, and weights groups equally. Our research questions were fixed before any experiment was run (Supplementary Material): RQ1, do standard intervals keep nominal coverage under group shift; RQ2, does coverage depend on relatedness; RQ3, does RACP restore marginal and relatedness-conditional coverage, and at what width cost; RQ4, do the results generalise across crops, designs, traits and predictors; and RQ5, do calibrated intervals change selection decisions, and what do they cost computationally?

# Materials and Methods

## Datasets

All datasets are publicly available (Table 1; Data Availability Statement). Genotype quality control used genotypes only. Markers with more than 20% missing calls or a minor allele frequency below 0.05 were removed, and remaining missing dosages were mean-imputed.

*Soybean NAM (SOY).* The SoyNAM population comprises recombinant inbred lines from 40 bi-parental families that share the common parent IA3023, evaluated in 18 environments (Song et al., 2017; Diers et al., 2018; Xavier et al., 2016). We analysed yield, plant height, days to maturity (R8), seed protein and seed oil. Environment effects were estimated from check cultivars only and subtracted from each line's records before averaging per line, so no line's phenotype was used to adjust another line. To keep the full experimental grid computationally feasible, the main analysis uses 60 randomly chosen lines per family (2,400 lines, all 40 families). All 5,544 lines were analysed with GBLUP as a check (Supplementary Table S3).

*Rice diversity panel (RICE).* 413 *Oryza sativa* accessions genotyped with the 44K SNP array (Zhao et al., 2011). Traits were flowering time at Arkansas, plant height, seed length, panicle length and amylose content.

*CIMMYT wheat (WHEAT).* 599 historical CIMMYT lines genotyped with DArT markers and evaluated for grain yield in four target environments, treated as four traits (Crossa et al., 2010; Pérez and de los Campos, 2014).

*Maize hybrids (MAIZEH).* 1,254 single-cross hybrids between 123 Dent and 86 Flint inbred lines, phenotyped for grain yield and grain moisture (Technow et al., 2014; Covarrubias-Pazaran, 2016). Hybrid genotypes were obtained as the sum of the two parental gametes.

*Simulated maize (SIM).* 1,250 doubled-haploid lines from 25 full-sib families of a simulated breeding programme with a plot heritability of 0.197 and known true breeding values (Wimmer et al., 2012). SIM provides a ground truth that real data cannot.

## Deployment scenarios and genomic relatedness

Each configuration (dataset × trait × point predictor) was evaluated under two pre-specified scenarios using five-fold outer cross-validation. In the *random* scenario (S-RAND), lines were assigned to folds at random, so candidates were exchangeable with training lines. In the *new-group* scenario (S-GROUP), entire groups were assigned to folds, so every candidate belonged to a group absent from training. The groups were families (SOY, SIM), Dent parents (MAIZEH; the Flint parent of a candidate could have been seen, as in the "T1" hybrid-prediction setting) and genetic clusters (RICE, WHEAT). Clusters were obtained by k-means on the first ten principal components of the standardised marker matrix, with k fixed in advance as round(√(n/10)) (k = 6 for RICE, k = 8 for WHEAT). Sensitivity to k (4 and 16) was evaluated separately. Groups were assigned to folds at random, balancing fold sizes. Outer partitions used seeds 0–9 for GBLUP and RKHS (ten repeats) and seeds 0–4 for LightGBM and MLP (five repeats). These seeds were fixed in advance and shared across all interval methods.

A candidate's relatedness to the training set was summarised by its maximum genomic relationship to any training line, computed from the VanRaden (2008) relationship matrix with allele frequencies estimated in the training fold only. Coverage was evaluated within quintiles of this quantity.

## Point predictors

Four point predictors were used, with hyperparameters fixed in advance or estimated inside training folds only. These were GBLUP, with variance components estimated by restricted maximum likelihood (REML; Patterson and Thompson, 1971) through a spectral decomposition (Kang et al., 2008); RKHS regression with a Gaussian kernel (bandwidth equal to the median squared Euclidean distance between training lines; variance components by REML; Gianola and van Kaam, 2008); LightGBM gradient-boosted trees (Ke et al., 2017; 300 trees, learning rate 0.05, 15 leaves, column subsampling 0.3, row subsampling 0.8); and a multilayer perceptron with one hidden layer of 128 ReLU units, L2 penalty 1.0 and early stopping (Pedregosa et al., 2011). For computational reasons, LightGBM and the MLP used at most 2,000 evenly spaced markers.

## Prediction intervals

For a candidate with genotype $x$, every method returns an interval $[\ell(x), u(x)]$ targeting $\Pr\{y \in [\ell(x),u(x)]\} \ge 1-\alpha$, with $\alpha = 0.10$ as the primary level and $\alpha \in \{0.05, 0.20\}$ for sensitivity.

*GBLUP-Gaussian (GAUSS).* Let $K$ be the training relationship matrix, $\delta = \sigma^2_e/\sigma^2_g$ the REML variance ratio, $k_x$ the vector of relationships between $x$ and the training lines and $k_{xx}$ the self-relationship. The PEV of the genetic value of a new candidate (Henderson, 1975) is

$$\mathrm{PEV}(x) = \sigma^2_g\left(k_{xx} - k_x^{\top} P k_x\right),\qquad P = (K+\delta I)^{-1} - \frac{(K+\delta I)^{-1}\mathbf{1}\mathbf{1}^{\top}(K+\delta I)^{-1}}{\mathbf{1}^{\top}(K+\delta I)^{-1}\mathbf{1}}, \tag{1}$$

and the predictive standard deviation of the phenotype is

$$\sigma(x) = \sqrt{\mathrm{PEV}(x) + \sigma^2_e}. \tag{2}$$

GAUSS uses $\hat f(x) \pm z_{1-\alpha/2}\,\sigma(x)$. It applies to GBLUP only.

*Split conformal prediction (SCP).* The predictor is fitted on a random 75% of the training lines, and the $\lceil(1-\alpha)(n_c+1)\rceil$-th smallest absolute residual on the remaining $n_c$ lines gives the interval half-width (Lei et al., 2018). This is the calibration approach evaluated by Kumar et al. (2026).

*CV+ (CVplus).* With $K=5$ random folds, let $\hat f_{-k}$ be the predictor fitted without fold $k$ and $R_i = |y_i - \hat f_{-k(i)}(x_i)|$ the out-of-fold residual of training line $i$. The CV+ interval (Barber et al., 2021) is

$$\left[\hat q^{-}_{\alpha}\left\{\hat f_{-k(i)}(x) - R_i\right\},\; \hat q^{+}_{1-\alpha}\left\{\hat f_{-k(i)}(x) + R_i\right\}\right], \tag{3}$$

where $\hat q^{+}_{1-\alpha}$ is the $\lceil(1-\alpha)(n+1)\rceil$-th smallest value and $\hat q^{-}_{\alpha}$ the $\lfloor \alpha(n+1)\rfloor$-th smallest value over the $n$ training lines.

*Conformalised quantile regression (CQR).* LightGBM quantile regressions at levels $\alpha/2$ and $1-\alpha/2$ are fitted on 75% of the lines and conformalised on the remaining 25% (Romano et al., 2019). Because CQR does not use the point predictor, it was computed once per split and reported with the GBLUP configurations.

*Locally weighted conformal prediction (LWCP).* A mean model is fitted on 50% of the lines and a spread model (GBLUP regression of log absolute residuals) on a further 25%. Normalised residuals on the last 25% are then conformalised (Lei et al., 2018).

## Relatedness-aware conformal prediction (RACP)

RACP modifies CV+ in three ways, each motivated by the structure of genomic selection.

*Group-disjoint calibration folds.* The $K$ inner folds are formed from whole groups, so each out-of-fold residual is the residual of a line whose group was absent from the fitted model. This mirrors deployment: a candidate from a new family is predicted by a model that has never seen that family. If groups are exchangeable draws from a population of groups (a two-layer hierarchical model), residuals computed in this way are approximately exchangeable with the residual of a new candidate (Dunn et al., 2023). The approximation arises because fold models are fitted on fewer groups than the final model, which tends to make the intervals conservative.

*PEV-normalised scores.* Scores are standardised by the GBLUP predictive standard deviation $\sigma_{-k}(x)$ of Equation 2, computed from the relationships between a line and the fold-training set:

$$R_i = \frac{|y_i - \hat f_{-k(i)}(x_i)|}{\sigma_{-k(i)}(x_i)}, \tag{4}$$

$$C(x) = \left[\hat q^{-}_{\alpha,w}\left\{\hat f_{-k(i)}(x) - R_i\,\sigma_{-k(i)}(x)\right\},\; \hat q^{+}_{1-\alpha,w}\left\{\hat f_{-k(i)}(x) + R_i\,\sigma_{-k(i)}(x)\right\}\right]. \tag{5}$$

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


# References

Angelopoulos, A.N., and Bates, S. (2023). Conformal Prediction: A Gentle Introduction. Foundations and Trends® in Machine Learning 16, 494–591. doi: 10.1561/2200000101

Azodi, C.B., Bolger, E., McCarren, A., Roantree, M., de los Campos, G., and Shiu, S.H. (2019). Benchmarking Parametric and Machine Learning Models for Genomic Prediction of Complex Traits. G3 Genes|Genomes|Genetics 9, 3691–3702. doi: 10.1534/g3.119.400498

Barber, R.F., Candès, E.J., Ramdas, A., and Tibshirani, R.J. (2021). Predictive inference with the jackknife+. The Annals of Statistics 49, 486–507. doi: 10.1214/20-aos1965

Barber, R.F., Candès, E.J., Ramdas, A., and Tibshirani, R.J. (2023). Conformal prediction beyond exchangeability. The Annals of Statistics 51, 816–845. doi: 10.1214/23-aos2276

Benjamini, Y., and Hochberg, Y. (1995). Controlling the False Discovery Rate: A Practical and Powerful Approach to Multiple Testing. Journal of the Royal Statistical Society Series B: Statistical Methodology 57, 289–300. doi: 10.1111/j.2517-6161.1995.tb02031.x

Clark, S.A., Hickey, J.M., Daetwyler, H.D., and van der Werf, J.H. (2012). The importance of information on relatives for the prediction of genomic breeding values and the implications for the makeup of reference data sets in livestock breeding schemes. Genetics Selection Evolution 44, 4. doi: 10.1186/1297-9686-44-4

Covarrubias-Pazaran, G. (2016). Genome-Assisted Prediction of Quantitative Traits Using the R Package sommer. PLOS ONE 11, e0156744. doi: 10.1371/journal.pone.0156744

Crossa, J., Campos, G.d.l., Pérez, P., Gianola, D., Burgueño, J., Araus, J.L., et al. (2010). Prediction of Genetic Values of Quantitative Traits in Plant Breeding Using Pedigree and Molecular Markers. Genetics 186, 713–724. doi: 10.1534/genetics.110.118521

Crossa, J., Pérez-Rodríguez, P., Cuevas, J., Montesinos-López, O., Jarquín, D., de los Campos, G., et al. (2017). Genomic Selection in Plant Breeding: Methods, Models, and Perspectives. Trends in Plant Science 22, 961–975. doi: 10.1016/j.tplants.2017.08.011

de los Campos, G., Hickey, J.M., Pong-Wong, R., Daetwyler, H.D., and Calus, M.P.L. (2013). Whole-Genome Regression and Prediction Methods Applied to Plant and Animal Breeding. Genetics 193, 327–345. doi: 10.1534/genetics.112.143313

Diers, B.W., Specht, J., Rainey, K.M., Cregan, P., Song, Q., Ramasubramanian, V., et al. (2018). Genetic Architecture of Soybean Yield and Agronomic Traits. G3 Genes|Genomes|Genetics 8, 3367–3375. doi: 10.1534/g3.118.200332

Dunn, R., Wasserman, L., and Ramdas, A. (2023). Distribution-Free Prediction Sets for Two-Layer Hierarchical Models. Journal of the American Statistical Association 118, 2491–2502. doi: 10.1080/01621459.2022.2060112

Flagel, L. (2026). Is the Bitter Lesson coming to genomic prediction? An untuned tabular foundation model matches or beats specialized methods. bioRxiv [Preprint]. doi: 10.64898/2026.11.03.764067

Gianola, D., and van Kaam, J.B.C.H.M. (2008). Reproducing Kernel Hilbert Spaces Regression Methods for Genomic Assisted Prediction of Quantitative Traits. Genetics 178, 2289–2303. doi: 10.1534/genetics.107.084285

Gibbs, I., Cherian, J.J., and Candès, E.J. (2025). Conformal prediction with conditional guarantees. Journal of the Royal Statistical Society Series B: Statistical Methodology 87, 1100–1126. doi: 10.1093/jrsssb/qkaf008

Gneiting, T., and Raftery, A.E. (2007). Strictly Proper Scoring Rules, Prediction, and Estimation. Journal of the American Statistical Association 102, 359–378. doi: 10.1198/016214506000001437

Guan, L. (2023). Localized conformal prediction: a generalized inference framework for conformal prediction. Biometrika 110, 33–50. doi: 10.1093/biomet/asac040

Habier, D., Fernando, R.L., and Dekkers, J.C.M. (2007). The Impact of Genetic Relationship Information on Genome-Assisted Breeding Values. Genetics 177, 2389–2397. doi: 10.1534/genetics.107.081190

Heffner, E.L., Sorrells, M.E., and Jannink, J. (2009). Genomic Selection for Crop Improvement. Crop Science 49, 1–12. doi: 10.2135/cropsci2008.08.0512

Henderson, C.R. (1975). Best Linear Unbiased Estimation and Prediction under a Selection Model. Biometrics 31, 423. doi: 10.2307/2529430

Holm, S. (1979). A simple sequentially rejective multiple test procedure. Scandinavian Journal of Statistics 6, 65–70.

Jin, Y., and Candès, E.J. (2022). Selection by Prediction with Conformal p-values. arXiv [Preprint]. https://arxiv.org/abs/2210.01408

Kang, H.M., Zaitlen, N.A., Wade, C.M., Kirby, A., Heckerman, D., Daly, M.J., et al. (2008). Efficient Control of Population Structure in Model Organism Association Mapping. Genetics 178, 1709–1723. doi: 10.1534/genetics.107.080101

Ke, G., Meng, Q., Finley, T., Wang, T., Chen, W., Ma, W., et al. (2017). LightGBM: a highly efficient gradient boosting decision tree. Advances in Neural Information Processing Systems 30.

Kerby, D.S. (2014). The Simple Difference Formula: An Approach to Teaching Nonparametric Correlation. Comprehensive Psychology 3, 11.IT.3.1. doi: 10.2466/11.it.3.1

Kumar, P., Bharteey, P.K., and Swami, P. (2026). Calibrated genomic selection: split-conformal prediction intervals for deep and linear genomic prediction in simulated sesame (Sesamum indicum L.) panels. Frontiers in Plant Science 17, 2021142. doi: 10.3389/fpls.2026.2021142

Lei, J., G’Sell, M., Rinaldo, A., Tibshirani, R.J., and Wasserman, L. (2018). Distribution-Free Predictive Inference for Regression. Journal of the American Statistical Association 113, 1094–1111. doi: 10.1080/01621459.2017.1307116

Meuwissen, T.H.E., Hayes, B.J., and Goddard, M.E. (2001). Prediction of Total Genetic Value Using Genome-Wide Dense Marker Maps. Genetics 157, 1819–1829. doi: 10.1093/genetics/157.4.1819

Montesinos-López, O.A., Montesinos-López, A., Pérez-Rodríguez, P., Barrón-López, J.A., Martini, J.W.R., Fajardo-Flores, S.B., et al. (2021). A review of deep learning applications for genomic selection. BMC Genomics 22, 19. doi: 10.1186/s12864-020-07319-x

Papadopoulos, H., Proedrou, K., Vovk, V., and Gammerman, A. (2002). Inductive Confidence Machines for Regression. Lecture Notes in Computer Science, 345–356. doi: 10.1007/3-540-36755-1_29

PATTERSON, H.D., and THOMPSON, R. (1971). Recovery of inter-block information when block sizes are unequal. Biometrika 58, 545–554. doi: 10.1093/biomet/58.3.545

Pedregosa, F., Varoquaux, G., Gramfort, A., Michel, V., Thirion, B., Grisel, O., et al. (2011). Scikit-learn: machine learning in Python. Journal of Machine Learning Research 12, 2825–2830.

Pszczola, M., Strabel, T., Mulder, H., and Calus, M. (2012). Reliability of direct genomic values for animals with different relationships within and to the reference population. Journal of Dairy Science 95, 389–400. doi: 10.3168/jds.2011-4338

Pérez, P., and de los Campos, G. (2014). Genome-Wide Regression and Prediction with the BGLR Statistical Package. Genetics 198, 483–495. doi: 10.1534/genetics.114.164442

Riedelsheimer, C., Endelman, J.B., Stange, M., Sorrells, M.E., Jannink, J.L., and Melchinger, A.E. (2013). Genomic Predictability of Interconnected Biparental Maize Populations. Genetics 194, 493–503. doi: 10.1534/genetics.113.150227

Rincent, R., Laloë, D., Nicolas, S., Altmann, T., Brunel, D., Revilla, P., et al. (2012). Maximizing the Reliability of Genomic Selection by Optimizing the Calibration Set of Reference Individuals: Comparison of Methods in Two Diverse Groups of Maize Inbreds (Zea maysL.). Genetics 192, 715–728. doi: 10.1534/genetics.112.141473

Romano, Y., Patterson, E., and Candès, E.J. (2019). Conformalized Quantile Regression. arXiv [Preprint]. https://arxiv.org/abs/1905.03222

Song, Q., Yan, L., Quigley, C., Jordan, B.D., Fickus, E., Schroeder, S., et al. (2017). Genetic Characterization of the Soybean Nested Association Mapping Population. The Plant Genome 10, plantgenome2016.10.0109. doi: 10.3835/plantgenome2016.10.0109

Technow, F., Schrag, T.A., Schipprack, W., Bauer, E., Simianer, H., and Melchinger, A.E. (2014). Genome Properties and Prospects of Genomic Prediction of Hybrid Performance in a Breeding Program of Maize. Genetics 197, 1343–1355. doi: 10.1534/genetics.114.165860

Tibshirani, R.J., Barber, R.F., Candes, E.J., and Ramdas, A. (2019). Conformal Prediction Under Covariate Shift. arXiv [Preprint]. https://arxiv.org/abs/1904.06019

VanRaden, P. (2008). Efficient Methods to Compute Genomic Predictions. Journal of Dairy Science 91, 4414–4423. doi: 10.3168/jds.2007-0980

Vovk, V., Gammerman, A., and Shafer, G. (2005). Algorithmic Learning in a Random World. New York: Springer. doi: 10.1007/b106715

Wang, X., and Yan, J. (2026). Selection-aware metrics provide complementary decision-level information in plant genomic prediction. Frontiers in Plant Science 17, 1951182. doi: 10.3389/fpls.2026.1951182

Werner, C.R., Gaynor, R.C., Gorjanc, G., Hickey, J.M., Kox, T., Abbadi, A., et al. (2020). How Population Structure Impacts Genomic Selection Accuracy in Cross-Validation: Implications for Practical Breeding. Frontiers in Plant Science 11, 592977. doi: 10.3389/fpls.2020.592977

Wimmer, V., Albrecht, T., Auinger, H.J., and Schön, C.C. (2012). synbreed: a framework for the analysis of genomic prediction data using R. Bioinformatics 28, 2086–2087. doi: 10.1093/bioinformatics/bts335

Xavier, A., Muir, W.M., and Rainey, K.M. (2016). Assessing Predictive Properties of Genome-Wide Selection in Soybeans. G3 Genes|Genomes|Genetics 6, 2611–2616. doi: 10.1534/g3.116.032268

Zhao, K., Tung, C.W., Eizenga, G.C., Wright, M.H., Ali, M.L., Price, A.H., et al. (2011). Genome-wide association mapping reveals a rich genetic architecture of complex traits in Oryza sativa. Nature Communications 2, 467. doi: 10.1038/ncomms1467
