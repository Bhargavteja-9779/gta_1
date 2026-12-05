# Phase 1–2: Topic discovery and stress test (internal record)

Constraints: target journal = Frontiers in Plant Science (or another qualifying Frontiers Q1 title); 4 CPU cores, no GPU; public data only.
Prior-art screening used OpenAlex queries (`oa.py`, logged in the session) and abstract reading; verdicts below.

| # | Candidate direction | Journal | Closest prior art found | Verdict |
|---|---|---|---|---|
| 1 | Split-conformal intervals for genomic selection | Plant Sci | Front. Plant Sci. 2026, doi:10.3389/fpls.2026.2021142 (simulation; conformal restores coverage) | REJECT (done) |
| 2 | Selection-aware (top-k) metrics for GS | Plant Sci | Front. Plant Sci. 2026, doi:10.3389/fpls.2026.1951182 | REJECT (done) |
| 3 | Tabular foundation model (TabPFN) for GS | Plant Sci | bioRxiv 2026, doi:10.64898/2026.11.03.764067 | REJECT (done; also GPU-heavy) |
| 4 | Nested-CV re-evaluation of DL vs GBLUP | Plant Sci | NV4GP SoftwareX 2026; BMC Genomics 2024 comparisons | REJECT (saturated) |
| 5 | Ranking-loss training for GS | Plant Sci | Blondel et al. 2015 ranking approach; 2026 selection metrics | REJECT (incremental) |
| 6 | Lab-to-field plant disease image generalization | Plant Sci | very large literature; GPU-bound | REJECT |
| 7 | Phylogeny-aware AMR prediction from genomes | Microbiol | PLoS Biol 2025 (doi:10.1371/journal.pbio.3003539); Zenodo 2026 | REJECT (done) |
| 8 | Cross-site MALDI-TOF AMR / conformal MALDI | Microbiol | J Comput Biol 2025 conformal MALDI; Antibiotics 2026 cross-site; arXiv 2026 | REJECT (crowded) |
| 9 | Microbiome cross-cohort disease classification | Microbiol | Pasolli 2016; Wirbel 2019; MMUPHin | REJECT (saturated) |
| 10 | TCR–epitope unseen-epitope generalization | Immunol | Nat Methods 2025 benchmark; BIB 2020/2024 | REJECT (known negative result) |
| 11 | Immune gene-signature prognostic models (GEO) | Immunol | thousands of papers; paper-mill risk | REJECT (integrity risk) |
| 12 | CGM glucose forecasting cross-cohort | Endocrinol | Nature 2026 CGM foundation model; GlucoBench; MetaboNet-Bench 2026 | REJECT (crowded, GPU) |
| 13 | Drug-response prediction leakage (GDSC) | Pharmacol | many cold-split papers | REJECT |
| 14 | Enzyme kcat prediction generalization | Bioeng | Kroll & Lercher 2023 already showed it | REJECT |
| 15 | PPG blood-pressure subject leakage | Physiol (4.3) | multiple 2022–24 papers | REJECT (and lower JIF) |
| 16 | Population-structure-driven CV optimism in GS | Plant Sci | Werner et al. 2020; many | REJECT |
| 17 | **Relatedness-aware conformal prediction for GS on real breeding data under family/population/parent shift** | Plant Sci | #1 is simulation-only and found little loss for a weakly differentiated subpopulation; no work found on coverage conditional on genomic relatedness, family-level (hierarchical) calibration or PEV-normalised scores in GS | **SELECT** |

## Stress test of #17 (skeptical-editor questions)
- *Incremental relative to #1?* #1 asks whether conformal calibration works (random splits, simulated panels). #17 asks whether that guarantee survives the deployment shift that defines breeding (predicting new families, populations and parents) on real data. It also tests whether the guarantee holds for the least-related candidates (conditional coverage), and introduces a calibration scheme with a stated validity condition (family-level exchangeability). If H2 below is false (no under-coverage under shift), the paper becomes a negative or confirmatory real-data result. Frontiers explicitly accepts that article type ("confirming studies and disconfirming results"), but the contribution would be weaker; this risk is recorded.
- *Established solution?* Hierarchical conformal prediction (Dunn, Wasserman & Ramdas 2022, JASA) and CV+ (Barber et al. 2021) exist in statistics. Their use with relatedness-based normalisation for genomic prediction, and evaluation against GBLUP model-based intervals under relatedness shift, was not found.
- *Simpler method achieves the same?* Directly tested: GBLUP Gaussian PEV intervals are the classical simple alternative and are a primary baseline.
- *Data size / leakage?* Five datasets with 413–5,180 lines. Leakage audit: check-based environment adjustment (SoyNAM), training-only allele frequencies, and group-disjoint folds.
- *Objectively demonstrable?* Yes: coverage and width are computed against held-out observed phenotypes, plus true breeding values in a simulated benchmark.
- *Engineering only?* No: the hypotheses concern the validity of statistical guarantees under a scientifically defined shift.
