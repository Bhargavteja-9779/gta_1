"""E9: selection with conformal p-values (Jin & Candes 2023) under random vs group calibration.

Goal: select candidates whose phenotype exceeds c = 75th percentile of training phenotypes, controlling the
false discovery rate at q = 0.2 with Benjamini-Hochberg.
Clipped monotone score V(x, y) = M*1{y > c} + c*1{y <= c} - mu(x) (Jin & Candes 2023), optionally divided by
sigma(x) = sqrt(PEV(x) + s2e) (relatedness-aware variant).
Calibration variants (point model fitted on the remaining training data):
  RAND      : random 25% of training lines as calibration
  GROUP     : 25% of training GROUPS as calibration (all lines of a calibration family held out)
  GROUP_PEV : GROUP + score normalised by sigma(x)
Metrics per repeat: realised FDP (false selections / selections; 0 if none), power, number selected.
"""
import os, sys, json
import numpy as np, pandas as pd
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from src.data.prepare import load
from src.models.gblup import KernelBLUP
from src.conformal.methods import make_folds

RES = os.environ.get("GS_RESULTS", os.path.join(ROOT, "..", "results"))
Q, M = 0.2, 1e6


def bh(p, q):
    m = len(p); o = np.argsort(p); ok = p[o] <= q * np.arange(1, m + 1) / m
    k = np.max(np.where(ok)[0]) + 1 if ok.any() else 0
    sel = np.zeros(m, bool); sel[o[:k]] = True
    return sel


def pvals(cal_y, cal_mu, cal_s, te_mu, te_s, c, rng):
    Vc = (M * (cal_y > c) + c * (cal_y <= c) - cal_mu) / cal_s
    Vt = (c - te_mu) / te_s
    Vc = np.sort(Vc)
    lt = np.searchsorted(Vc, Vt, side="left"); le = np.searchsorted(Vc, Vt, side="right")
    return (lt + rng.uniform(size=len(Vt)) * (1 + le - lt)) / (len(Vc) + 1)


def run(dataset, trait, scenario, repeats=range(10)):
    d = load(dataset); traits = list(map(str, d["traits"])); j = traits.index(trait)
    y = d["Y"][:, j].astype(float); ok = np.isfinite(y)
    X, y, g = d["X"][ok], y[ok], d["groups"][ok].astype(str)
    rows = []
    for rep in repeats:
        rng = np.random.default_rng(rep)
        folds, Ko = make_folds(g, 5, "rand" if scenario == "rand" else "group", rng)
        sel_all = {k: [] for k in ("RAND", "GROUP", "GROUP_PEV")}; truth_all = []
        for k in range(Ko):
            tr, te = np.where(folds != k)[0], np.where(folds == k)[0]
            c = np.quantile(y[tr], 0.75)
            truth_all.append(y[te] > c)
            r2 = np.random.default_rng(10_000 * rep + k)
            # random calibration split
            perm = r2.permutation(tr); cut = int(0.75 * len(tr)); pr, ca = perm[:cut], perm[cut:]
            m = KernelBLUP("G").fit(X[pr], y[pr])
            p = pvals(y[ca], m.predict(X[ca]), np.ones(len(ca)), m.predict(X[te]), np.ones(len(te)), c, r2)
            sel_all["RAND"].append(bh(p, Q))
            # group calibration split (about 25% of training groups)
            ug = r2.permutation(np.unique(g[tr])); ncal = max(1, int(round(0.25 * len(ug))))
            calg = set(ug[:ncal]); isc = np.array([gg in calg for gg in g[tr]])
            pr, ca = tr[~isc], tr[isc]
            m = KernelBLUP("G").fit(X[pr], y[pr])
            mu_c, mu_t = m.predict(X[ca]), m.predict(X[te])
            p = pvals(y[ca], mu_c, np.ones(len(ca)), mu_t, np.ones(len(te)), c, r2)
            sel_all["GROUP"].append(bh(p, Q))
            p = pvals(y[ca], mu_c, m.predictive_sd(X[ca]), mu_t, m.predictive_sd(X[te]), c, r2)
            sel_all["GROUP_PEV"].append(bh(p, Q))
        for meth, sels in sel_all.items():
            # per outer fold FDP/power, then averaged (selection happens per deployment batch = outer fold)
            fdp, pw, ns = [], [], []
            for s_, t_ in zip(sels, truth_all):
                ns.append(int(s_.sum())); fdp.append(float((s_ & ~t_).sum() / max(s_.sum(), 1)))
                pw.append(float((s_ & t_).sum() / max(t_.sum(), 1)))
            rows.append(dict(dataset=dataset, trait=trait, scenario=scenario, repeat=rep, method=meth, fdr=np.mean(fdp),
                             power=np.mean(pw), n_selected=np.mean(ns), frac_batches_empty=float(np.mean(np.array(ns) == 0))))
    return rows


if __name__ == "__main__":
    from run_all import TRAITS
    os.makedirs(os.path.join(RES, "decision"), exist_ok=True)
    out = os.path.join(RES, "decision", "decision_analysis.csv")
    done = set()
    if os.path.exists(out):
        old = pd.read_csv(out); done = set(zip(old.dataset, old.trait, old.scenario))
    for ds, traits in TRAITS.items():
        for tr in traits:
            for sc in ("group", "rand"):
                if (ds, tr, sc) in done:
                    continue
                df = pd.DataFrame(run(ds, tr, sc))
                df.to_csv(out, mode="a", header=not os.path.exists(out), index=False)
                print(ds, tr, sc, df.groupby("method")[["fdr", "power"]].mean().round(3).to_dict(), flush=True)
