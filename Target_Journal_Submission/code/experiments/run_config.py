"""Run one configuration (dataset x trait x predictor x scenario) over all repeats.

Writes
  results/metrics/<cfg>.csv   per repeat x method x alpha summary metrics
  results/points/<cfg>.npz    per-candidate arrays for alpha = 0.10 (for figures, error and statistical analyses)
"""
import os, sys, time, json, argparse
import numpy as np, pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from src.data.prepare import load
from src.models.predictors import PREDICTORS
from src.conformal.methods import intervals_for_split, make_folds
from src.evaluation.metrics import summarise

RES = os.environ.get("GS_RESULTS", os.path.join(ROOT, "..", "results"))


def run(dataset, trait, predictor, scenario, repeats, alphas=(0.05, 0.1, 0.2), K_outer=5, K_inner=5,
        tag="", max_n=None, subset_markers=None, train_frac=1.0):
    d = load(dataset)
    traits = list(map(str, d["traits"]))
    j = traits.index(trait)
    y_all = d["Y"][:, j].astype(np.float64)
    ok = np.isfinite(y_all)
    X, y, g = d["X"][ok].astype(np.float32), y_all[ok], d["groups"][ok].astype(str)
    tbv = d["tbv"][ok] if "tbv" in d else None
    if subset_markers:  # robustness: marker density (deterministic thinning)
        idx = np.unique(np.linspace(0, X.shape[1] - 1, subset_markers).astype(int)); X = X[:, idx]
    cfg = f"{dataset}__{trait}__{predictor}__{scenario}{tag}"
    os.makedirs(os.path.join(RES, "metrics"), exist_ok=True); os.makedirs(os.path.join(RES, "points"), exist_ok=True)
    P = PREDICTORS[predictor]
    sd_y = float(np.std(y))
    rows, points = [], {}
    t0 = time.time()
    pdir = os.path.join(RES, "partial"); os.makedirs(pdir, exist_ok=True)
    for rep in repeats:
        ppath = os.path.join(pdir, f"{cfg}__r{rep}.npz")
        if os.path.exists(ppath):  # resume: repeat already finished
            z = np.load(ppath, allow_pickle=True)
            rows.extend(json.loads(str(z["rows"])))
            points[rep] = {k: z[k] for k in z.files if k != "rows"}
            continue
        rep_rows_start = len(rows)
        rng = np.random.default_rng(rep)
        folds, Ko = make_folds(g, K_outer, "rand" if scenario == "rand" else "group", rng)
        n = len(y)
        bounds = {}
        diag = {k: np.full(n, np.nan) for k in ["pred", "sd", "rmax", "rho_max"]}
        fold_r = []
        for k in range(Ko):
            te = np.where(folds == k)[0]; tr = np.where(folds != k)[0]
            if train_frac < 1.0:  # robustness: fewer training groups/lines
                rs = np.random.default_rng(10_000 * rep + k + 7)
                if scenario == "rand":
                    tr = rs.choice(tr, int(train_frac * len(tr)), replace=False)
                else:
                    ug = np.unique(g[tr]); keep = rs.choice(ug, max(2, int(round(train_frac * len(ug)))), replace=False)
                    tr = tr[np.isin(g[tr], keep)]
            out = intervals_for_split(X[tr], y[tr], g[tr], X[te], P, seed=10_000 * rep + k, alphas=alphas,
                                      K=K_inner, with_cqr=(predictor == "GBLUP"))
            for key, (lo, hi) in out["bounds"].items():
                if key not in bounds:
                    bounds[key] = (np.full(n, np.nan), np.full(n, np.nan))
                bounds[key][0][te] = lo; bounds[key][1][te] = hi
            for kk in diag:
                diag[kk][te] = out["diag"][kk]
            fold_r.append(np.corrcoef(out["diag"]["pred"], y[te])[0, 1])
        r_point = float(np.corrcoef(diag["pred"], y)[0, 1])
        for (mname, a), (lo, hi) in bounds.items():
            s = summarise(y, lo, hi, a, diag["rmax"], g, sd_y)
            s.update(dataset=dataset, trait=trait, predictor=predictor, scenario=scenario, repeat=rep, method=mname,
                     alpha=a, r_point=r_point, r_point_foldmean=float(np.nanmean(fold_r)), tag=tag)
            if tbv is not None:
                s["coverage_tbv"] = float(np.mean((tbv >= lo) & (tbv <= hi)))
            rows.append(s)
        pts = {f"{mname}__lo": lo.astype(np.float32) for (mname, a), (lo, hi) in bounds.items() if a == 0.1}
        pts.update({f"{mname}__hi": hi.astype(np.float32) for (mname, a), (lo, hi) in bounds.items() if a == 0.1})
        pts.update({f"diag__{k}": v.astype(np.float32) for k, v in diag.items()}); pts["fold"] = folds.astype(np.int16)
        points[rep] = pts
        np.savez_compressed(ppath, rows=json.dumps(rows[rep_rows_start:]), **pts)
        print(f"[{cfg}] rep {rep} done {time.time()-t0:.0f}s r={r_point:.3f}", flush=True)
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(RES, "metrics", f"{cfg}.csv"), index=False)
    flat = {"y": y.astype(np.float32), "groups": g, **({"tbv": tbv} if tbv is not None else {})}
    for rep, pts in points.items():
        for k, v in pts.items():
            flat[f"r{rep}__{k}"] = v
    np.savez_compressed(os.path.join(RES, "points", f"{cfg}.npz"), **flat)
    for rep in repeats:
        pp = os.path.join(pdir, f"{cfg}__r{rep}.npz")
        if os.path.exists(pp):
            os.remove(pp)
    return df


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("dataset"); ap.add_argument("trait"); ap.add_argument("predictor"); ap.add_argument("scenario")
    ap.add_argument("--repeats", type=int, default=10)
    a = ap.parse_args()
    run(a.dataset, a.trait, a.predictor, a.scenario, range(a.repeats))
