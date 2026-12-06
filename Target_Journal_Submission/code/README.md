# Relatedness-aware conformal prediction for genomic selection — reproducibility package

Code for: *"Prediction intervals for genomic selection fail on new families and genetic groups: diagnosis and group-aware conformal calibration on five crop datasets"* (submitted to Frontiers in Plant Science).

## 1. Install
```bash
conda env create -f environment.yml && conda activate racp-gs      # or: pip install -r requirements.txt
```
Tested with Python 3.13 on Linux (4 CPU cores, 15 GB RAM, no GPU). No GPU is required.

## 2. Reproduce everything
```bash
python run_all.py --mode quick      # ~5 min: pipeline check on 2 datasets / 2 predictors / 2 repeats -> ../results_quick
python run_all.py --mode full       # complete study (~1-2 CPU-days on 4 cores; resumable)
python experiments/decision_analysis.py   # E9 decision analysis (conformal p-values + BH)
python experiments/timing.py              # E6 computational cost
python run_all.py --mode analyse    # statistics, tables and figures from existing results
```
`--mode full` first downloads all public data (`src/data/download.py`, SHA-256 checked) and prepares them (`src/data/prepare.py`). It then runs 169 configurations with 4 worker processes. Finished configurations and finished repeats are skipped, so an interrupted run can simply be restarted.

## 3. Layout
| Path | Content |
|---|---|
| `src/data/` | download (with checksums) and preparation of SOY, RICE, WHEAT, MAIZEH, SIM |
| `src/models/gblup.py` | GBLUP/RKHS with REML and Henderson prediction-error variance (unit-tested against brute force) |
| `src/models/predictors.py` | GBLUP, RKHS, LightGBM, MLP wrappers |
| `src/conformal/methods.py` | GAUSS, SCP, CV+, CQR, LWCP, **RACP** and six ablations |
| `src/evaluation/` | metrics (coverage, relatedness-stratified coverage, width, interval score) and table generation |
| `src/statistics/analysis.py` | Wilcoxon/Holm tests, effect sizes, bootstrap CIs, logistic relatedness slopes, cluster bootstrap |
| `src/visualization/figures.py` | all figures (300 dpi PNG + PDF) |
| `experiments/` | per-configuration runner, decision analysis (E9), timing (E6) |
| `tests/` | `pytest -q tests/` |
| `config/study.yaml` | documented study constants |

## 4. Outputs
- `../results/metrics/<cfg>.csv`: per repeat × method × α metrics
- `../results/points/<cfg>.npz`: per-candidate intervals (α = 0.10)
- `../results/raw_results.csv`, `config_means.csv`, `metrics.json`, `statistics.json`
- `../tables/*.csv|md`, `../figures/*.png|pdf`
- `../manuscript/build_manuscript.py`: fills every number in the manuscript from these files (`numbers.json`); `build_docx.py` (Word, submission file), `build_pdf.py` (PDF via headless Chromium)

## 5. Using RACP on your own data
```python
from src.conformal.methods import intervals_for_split
from src.models.predictors import GBLUP
out = intervals_for_split(X_train, y_train, groups_train, X_candidates, GBLUP, seed=0, alphas=(0.1,))
lo, hi = out["bounds"][("RACP", 0.1)]
```
`groups_train` should encode the unit of shift you expect at deployment (family, cross, cycle, genetic cluster or parent).

## 6. Determinism
Outer partitions use seeds 0–9 (GBLUP, RKHS) or 0–4 (LightGBM, MLP), and inner seeds are `10000*repeat + fold`, all fixed before the experiments. BLAS thread count is set to 1 per worker. Results are deterministic up to floating-point summation order across BLAS builds.
