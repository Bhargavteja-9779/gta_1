# Data

All data are public and downloaded automatically by `python -m src.data.download` (SHA-256 checksums in `src/data/checksums.sha256`), then prepared by `python -m src.data.prepare`.

| ID | Source | Licence / access | Original publication |
|---|---|---|---|
| SOY / SOYFULL | CRAN package SoyNAM 1.6.2 (`soynam.RData`: `gen.raw`, `data.line`, `data.check`) | GPL-3 (CRAN package) | Xavier et al. 2016 G3; Song et al. 2017 Plant Genome; Diers et al. 2018 G3 |
| RICE | Rice Diversity Panel 44K, https://www.ricediversity.org/data/sets/44kgwas/ | public download | Zhao et al. 2011 Nat Commun |
| WHEAT | CRAN package BGLR 1.1.4 (`wheat.RData`) | GPL-3 | Crossa et al. 2010 Genetics; Pérez & de los Campos 2014 |
| MAIZEH | CRAN archive sommer 4.3.7 (`DT_technow.RData`) | GPL-2/3 | Technow et al. 2014 Genetics |
| SIM | CRAN archive synbreedData 1.5 (`maize.RData`, simulated) | GPL-3 | Wimmer et al. 2012 Bioinformatics |

Processing (`src/data/prepare.py`, genotype-only QC): markers with missing rate > 0.2 or MAF < 0.05 are removed; missing dosages are mean-imputed.
- SOY phenotypes: environment effects are estimated from **check cultivars only** (`data.check`), subtracted from RIL records, and averaged per RIL. No RIL phenotype is used to adjust another RIL.
- SOY main analysis: 60 random lines per family (seed 0), keeping all 40 families. SOYFULL: all 5,544 lines.
- RICE and WHEAT groups: k-means (20 starts, seed 0) on the first 10 principal components of standardised markers (k = 6 and 8).
- MAIZEH: hybrid dosage = Dent gamete + Flint gamete; group = Dent parent.
- SIM: 25 full-sib families; true breeding values (`tbv`) are retained for ground-truth evaluation.
