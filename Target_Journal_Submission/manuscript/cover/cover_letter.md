[Date]

Editorial Office
*Frontiers in Plant Science*, Plant Bioinformatics section

Dear Editors,

We submit the Original Research article **"Prediction intervals for genomic selection fail on new families and genetic groups: diagnosis and group-aware conformal calibration on five crop datasets"** for consideration in the Plant Bioinformatics section of *Frontiers in Plant Science*.

Genomic selection is now routine in plant breeding, and attaching prediction intervals with guaranteed coverage to each candidate is starting to attract attention. Conformal prediction is the natural tool, and a recent study showed that split-conformal intervals achieve nominal coverage in simulated sesame panels. Conformal guarantees, however, assume that candidates are exchangeable with the calibration data. In breeding, candidates usually come from new families, new genetic groups or crosses with untested parents.

Our study tests what happens under these conditions on real data. Across four public crop datasets (soybean NAM, a rice diversity panel, CIMMYT wheat and maize Dent × Flint hybrids) and one simulated programme with known breeding values, 17 traits, four point predictors and twelve interval methods, we find:

1. Standard conformal intervals and mixed-model Gaussian intervals keep nominal coverage under random cross-validation but fall well below it when candidates come from new groups. Median coverage dropped to about 0.82–0.88 at a nominal 0.90, with single configurations below 0.6.
2. The loss is a group-level effect and is only weakly related to each candidate's genomic relationship to the training set.
3. A simple, practical correction restores coverage: calibration with group-disjoint folds, which we combine with GBLUP prediction-error-variance normalisation in a method we call relatedness-aware conformal prediction (RACP). RACP also gave the best interval score among the methods compared.

We report the limitations as openly as the gains. The ablations show that group-disjoint folds carry most of the improvement. RACP is conservative when candidates are exchangeable. It does not fix a rice trait with very heterogeneous error spread across clusters. Group-based calibration also did not control the false discovery rate of conformal selection.

We believe the work suits *Frontiers in Plant Science* because it gives plant breeders and bioinformaticians a validated, easy-to-implement way to quantify per-candidate uncertainty in genomic selection, together with a clear recommendation on how interval methods should be evaluated.

The research questions, seeds and analysis plan were fixed before the experiments; all deviations are documented. All data are public, and one command reproduces every table, figure and number in the manuscript from the raw downloads. In line with Frontiers policy, the use of generative AI is disclosed in the manuscript.

This manuscript is not under consideration elsewhere, has not been published previously, and all authors have approved the submission. The authors declare no competing interests.

Sincerely,

[Corresponding author name]
[Affiliation]
[E-mail]
