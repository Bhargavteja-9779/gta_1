# Phase 3 — Literature matrix

All entries are in `manuscript/refs/refs_verified.json`, and their metadata was verified against Crossref, arXiv or OpenAlex. Each row describes a paper only at the level of detail confirmed when it was verified or used in the Introduction. Gaps are stated relative to this study.

| # | Reference | Problem | Data | Method | Uncertainty/metric | Gap relative to this study |
|---|---|---|---|---|---|---|
| 1 | Meuwissen et al., 2001 | Genomic prediction of breeding values | Simulated | Dense-marker regression (BLUP, Bayes) | Accuracy (r) | No prediction intervals |
| 2 | VanRaden, 2008 | Genomic relationship matrix, GBLUP | Dairy cattle | G matrix, GBLUP | Reliability | No coverage evaluation under shift |
| 3 | Henderson, 1975 | BLUP and PEV under selection | Theory | Mixed-model equations | PEV | Model-based; exact only if the model is correct |
| 4 | Habier et al., 2007; Clark et al., 2012; Pszczola et al., 2012 | Accuracy depends on relatedness to training | Simulated and animal | GBLUP | Accuracy/reliability vs relationship | Accuracy, not interval coverage |
| 5 | Rincent et al., 2012 | Optimising the calibration set | Maize | CDmean / PEV | Reliability | Training design, not intervals |
| 6 | Werner et al., 2020 | Population structure inflates CV accuracy | Plant data | CV schemes | Accuracy | Point accuracy only |
| 7 | Riedelsheimer et al., 2013 | Prediction across biparental families | Maize | GBLUP | Accuracy | Point accuracy only |
| 8 | Crossa et al., 2017; Heffner et al., 2009; de los Campos et al., 2013 | Reviews of genomic selection | — | Many | Accuracy | No conformal methods |
| 9 | Azodi et al., 2019; Montesinos-López et al., 2021 | ML/DL benchmarks for genomic prediction | Several crops | ML/DL | Accuracy | No uncertainty |
| 10 | Vovk et al., 2005; Lei et al., 2018; Angelopoulos and Bates, 2023 | Conformal prediction | General | Split/full conformal | Marginal coverage | Assumes exchangeability |
| 11 | Barber et al., 2021 | Jackknife+ / CV+ | General | CV+ | Coverage ≥ 1−2α | Assumes exchangeability; RACP builds on CV+ |
| 12 | Papadopoulos et al., 2002 | Inductive conformal | General | Normalised scores | Coverage | No group structure |
| 13 | Romano et al., 2019 | CQR | General | Quantile regression + conformal | Coverage, width | Exchangeability; included as a baseline |
| 14 | Tibshirani et al., 2019 | Covariate shift | General | Weighted conformal | Coverage under known likelihood ratio | Needs density ratio; RACP borrows the weighted quantile with +∞ mass |
| 15 | Barber et al., 2023 | Beyond exchangeability | General | Weighted conformal, coverage-gap bounds | Coverage bound | Not applied to genomic data |
| 16 | Dunn et al., 2023 | Two-layer hierarchical models (new groups) | General | Pooled within-group CDFs | Coverage for new groups | Basis for group folds and weights; not combined with PEV or genomic relatedness |
| 17 | Guan, 2023 | Localised conformal | General | Kernel-localised weights | Local coverage | Included as ablation A_local with kinship kernel |
| 18 | Gibbs et al., 2025 | Conditional guarantees | General | Function-class conditional coverage | Conditional coverage | Not applied to genomic data; cited as a limitation |
| 19 | Jin and Candès, 2022 (preprint) | Selection with conformal p-values | General | Conformal p-values + BH | FDR | Exchangeability; tested under group calibration in E9 |
| 20 | Gneiting and Raftery, 2007 | Proper scoring rules | — | Interval score | — | Used as the primary efficiency metric |
| 21 | **Kumar et al., 2026** (closest prior work) | Split-conformal intervals for GS | 5 simulated sesame panels | GBLUP + DL + split conformal | Coverage; unseen subpopulation / environment | Simulated only; split conformal only; random calibration; no real families/clusters/parents; no relatedness-conditional analysis; no group-aware method |
| 22 | Wang and Yan, 2026 | Selection-aware metrics | Plant breeding data | Decision metrics | Decision-level metrics | No intervals or coverage |
| 23 | Flagel, 2026 (preprint) | Untuned tabular foundation model for GS | Several datasets incl. leave-families-out | TabPFN | Accuracy | No intervals |
| 24 | Xavier et al., 2016; Song et al., 2017; Diers et al., 2018 | SoyNAM | Soybean NAM | GS / genetics | Accuracy | Data source |
| 25 | Zhao et al., 2011 | Rice diversity panel GWAS | 44K SNP rice | GWAS | — | Data source |
| 26 | Crossa et al., 2010; Pérez and de los Campos, 2014 | CIMMYT wheat | Wheat lines | Pedigree/marker models | Accuracy | Data source |
| 27 | Technow et al., 2014 | Hybrid prediction | Maize Dent × Flint | GBLUP | Accuracy | Data source (T1-like scenario) |
| 28 | Wimmer et al., 2012 | synbreed | Simulated maize | Framework | — | Data source with true breeding values |

## Synthesis (supports the novelty defence)
1. Relatedness-dependent **accuracy** is well established (rows 4–7), but the **coverage of intervals** under relatedness shift has not been evaluated on real breeding data.
2. Conformal theory for non-exchangeable data exists (rows 14–18) but has not been instantiated with genomic relationship matrices, mixed-model PEV or breeding group structures.
3. The only conformal genomic-selection study (row 21) used simulated data, random calibration and split conformal. Its unseen-subpopulation result showed little loss of coverage, so it remains an open question whether real family or cluster shift breaks coverage. Our study answers it.
4. Our method contributes a specific combination: group-disjoint CV+ folds, GBLUP-PEV normalisation that transfers to any predictor, and group-balanced weights. The ablations show honestly that the group folds carry most of the effect.
