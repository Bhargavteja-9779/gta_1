# Deviations from the pre-registered design (each logged with date and whether interval results had been seen)

1. **2026-12-05, before any interval/coverage result was computed.** LightGBM and MLP were too slow at the pre-set configuration on 25k–33k-marker datasets (50–78 s per fit; about 13 fits per outer fold). New fixed configuration, chosen only on run time (single-split accuracy was printed but did not drive the choice):
   - Both models use ≤2,000 evenly spaced markers (deterministic thinning by column index; phenotype-free).
   - LightGBM: 300 trees, learning rate 0.05, 15 leaves, colsample 0.3, subsample 0.8, min_child_samples 10.
   - MLP: one hidden layer of 128 ReLU units, L2 = 1.0, Adam lr 1e-3, batch 128, early stopping (10% internal validation, patience 8, ≤100 epochs).
   GBLUP and RKHS use all markers. Repeats: GBLUP/RKHS R = 10 (seeds 0–9); LightGBM/MLP R = 5 (seeds 0–4), as allowed by the design.

2. **2026-12-05, after ONE timing fold (SOY yield, S-GROUP, outer fold 0) had been computed.** Full SOY (5,544 lines) costs about 120 s per outer fold (about 20 h of CPU for the full grid). Change: the main SOY dataset is a phenotype-free subsample of 60 lines per family (all 40 families retained; seed 0; n = 2,400). The full SOY data are analysed with GBLUP (R = 3 repeats, all traits, both scenarios) as a check (`SOYFULL`). This choice does not depend on the direction of the fold-0 result. That fold showed GAUSS/CV+ coverage of 0.91–0.92 and group-calibrated coverage of about 0.965; it is reported here for transparency.

3. **2026-12-05, before any SOYFULL result existed.** To save compute (about 750 worker-minutes), the full-SOY check was reduced from five traits to two contrasting traits: yield (lower heritability) and R8 maturity (higher heritability). GBLUP, R = 3 repeats, both scenarios.
