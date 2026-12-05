"""E6: computational cost of each interval method (wall-clock seconds, single thread), per outer split."""
import os, sys, time, json
os.environ["OMP_NUM_THREADS"] = "1"; os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np, pandas as pd
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from src.data.prepare import load
from src.models.predictors import PREDICTORS
from src.models.gblup import KernelBLUP
from src.conformal.methods import make_folds, weighted_upper_quantile, conformal_quantile, group_weights, corr_relationship
import tracemalloc

RES = os.environ.get("GS_RESULTS", os.path.join(ROOT, "..", "results"))


def tm(f):
    t = time.perf_counter(); r = f(); return r, time.perf_counter() - t


def bench(dataset, trait, predictor, rep=0, K=5, alpha=0.1):
    d = load(dataset); j = list(map(str, d["traits"])).index(trait)
    y = d["Y"][:, j].astype(float); ok = np.isfinite(y); X, y, g = d["X"][ok], y[ok], d["groups"][ok].astype(str)
    rng = np.random.default_rng(rep)
    folds, _ = make_folds(g, 5, "group", rng); tr, te = folds != 0, folds == 0
    Xtr, ytr, gtr, Xte = X[tr], y[tr], g[tr], X[te]
    P = PREDICTORS[predictor]; n, m = len(ytr), Xte.shape[0]
    res = dict(dataset=dataset, trait=trait, predictor=predictor, n_train=n, n_test=m, p=X.shape[1])
    full, t_fit = tm(lambda: P(seed=0).fit(Xtr, ytr)); res["point_fit_s"] = t_fit
    _, t_pred = tm(lambda: full.predict(Xte)); res["point_predict_s"] = t_pred
    # GAUSS (PEV) for GBLUP: difficulty model + PEV
    dif, t_dif = tm(lambda: (full.m if predictor == "GBLUP" else KernelBLUP("G").fit(Xtr, ytr)))
    _, t_pev = tm(lambda: dif.predictive_sd(Xte)); res["pev_extra_s"] = (0 if predictor == "GBLUP" else t_dif) + t_pev
    # split conformal
    def scp():
        perm = rng.permutation(n); c = int(.75 * n); ms = P(seed=0).fit(Xtr[perm[:c]], ytr[perm[:c]])
        q = conformal_quantile(np.abs(ytr[perm[c:]] - ms.predict(Xtr[perm[c:]])), alpha); f = ms.predict(Xte); return f - q, f + q
    _, res["SCP_s"] = tm(scp)
    def cvplus(scheme, normalise, weights):
        f, Kf = make_folds(gtr, K, scheme, rng); oof = np.empty(n); s = np.ones(n); TP = np.empty((m, Kf)); TS = np.ones((m, Kf))
        for k in range(Kf):
            a, b = f != k, f == k; mk = P(seed=0).fit(Xtr[a], ytr[a]); oof[b] = mk.predict(Xtr[b]); TP[:, k] = mk.predict(Xte)
            if normalise:
                dk = mk.m if predictor == "GBLUP" else KernelBLUP("G").fit(Xtr[a], ytr[a]); s[b] = dk.predictive_sd(Xtr[b]); TS[:, k] = dk.predictive_sd(Xte)
        R = np.abs(ytr - oof) / s; w = group_weights(gtr) if weights else np.ones(n)
        hi = weighted_upper_quantile(TP[:, f] + R * TS[:, f], w, alpha); lo = -weighted_upper_quantile(-(TP[:, f] - R * TS[:, f]), w, alpha)
        return lo, hi
    _, res["CVplus_s"] = tm(lambda: cvplus("rand", False, False))
    tracemalloc.start()
    _, res["RACP_s"] = tm(lambda: cvplus("group", True, True))
    res["RACP_peak_MB"] = tracemalloc.get_traced_memory()[1] / 1e6; tracemalloc.stop()
    return res


if __name__ == "__main__":
    rows = []
    for ds, tr in (("SOY", "yield"), ("MAIZEH", "grain_yield"), ("RICE", "Flowering_time_at_Arkansas"), ("WHEAT", "yield_E1"), ("SIM", "testcross_yield"), ("SOYFULL", "yield")):
        for pr in ("GBLUP", "RKHS", "LGBM", "MLP"):
            if ds == "SOYFULL" and pr != "GBLUP":
                continue
            for rep in range(3):
                r = bench(ds, tr, pr, rep); r["rep"] = rep; rows.append(r); print(r, flush=True)
    os.makedirs(os.path.join(RES, "efficiency"), exist_ok=True)
    pd.DataFrame(rows).to_csv(os.path.join(RES, "efficiency", "timing.csv"), index=False)
