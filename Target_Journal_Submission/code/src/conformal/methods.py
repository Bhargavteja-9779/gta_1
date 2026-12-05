"""Prediction-interval methods for genomic prediction.

All methods produce (lower, upper) bounds for phenotypes of test candidates at miscoverage alpha.

Baselines
  GAUSS   : GBLUP model-based interval  f(x) +/- z_{1-a/2} sqrt(PEV(x) + s2e)           [GBLUP only]
  SCP     : split conformal, random 75/25 split, absolute residual score (Lei et al. 2018)
  CVplus  : CV+ with random K folds, absolute residual (Barber et al. 2021)
  CQR     : conformalised quantile regression, LightGBM quantile models, random split (Romano et al. 2019)
  LWCP    : locally weighted split conformal with a learned spread model (Lei et al. 2018), 50/25/25 split
Proposed
  RACP    : CV+ over K GROUP-disjoint folds, scores normalised by sigma(x) = sqrt(PEV_{-k}(x) + s2e_{-k}),
            group-balanced weights w_i = 1 / n_{g(i)} (each training group contributes equal total weight)
Ablations of RACP
  A_noPEV    : group folds, unnormalised score, group weights
  A_noGroup  : random folds, PEV-normalised score, group weights
  A_noWeight : group folds, PEV-normalised score, uniform weights
  A_relSD    : group folds, sigma(x) = 1 - max_corr_relationship(x, D_-k) + 0.05, group weights
  A_learnSD  : group folds, sigma(x) learned by GBLUP regression of log|in-sample residual| on D_-k, group weights
  A_local    : group folds, unnormalised score, kinship-localised weights w_i(x) = exp(rho(x, x_i)/tau) / n_g(i)
"""
import numpy as np
from scipy.stats import norm
from ..models.gblup import KernelBLUP
from ..models.predictors import LGBM

LOCAL_TAU = 0.1
EPS_REL = 0.05
CV_METHODS = {
    # name: (fold scheme, normalisation, weights)
    "CVplus": ("rand", "none", "unif"),
    "RACP": ("group", "pev", "group"),
    "A_noPEV": ("group", "none", "group"),
    "A_noGroup": ("rand", "pev", "group"),
    "A_noWeight": ("group", "pev", "unif"),
    "A_relSD": ("group", "rel", "group"),
    "A_learnSD": ("group", "learn", "group"),
    "A_local": ("group", "none", "local"),
}


# ---------------------------------------------------------------- utilities
def weighted_upper_quantile(V, w, alpha, chunk=512):
    """Row-wise conformal (1-alpha) quantile of values V (m, n) with weights w ((n,) or (m, n)).
    A test point mass equal to the mean weight is placed at +inf (Tibshirani et al. 2019).
    Returns +inf when the quantile falls on the test mass."""
    m, n = V.shape
    out = np.empty(m)
    for s in range(0, m, chunk):
        Vc = V[s:s + chunk]
        order = np.argsort(Vc, axis=1)
        Vs = np.take_along_axis(Vc, order, 1)
        ws = w[order] if w.ndim == 1 else np.take_along_axis(w[s:s + chunk], order, 1)
        cw = np.cumsum(ws, 1)
        W = cw[:, -1]
        thr = (1 - alpha) * (W + W / n)
        ok = cw >= thr[:, None] - 1e-12
        idx = ok.argmax(1)
        res = Vs[np.arange(len(Vs)), idx]
        res[~ok.any(1)] = np.inf
        out[s:s + chunk] = res
    return out


def conformal_quantile(scores, alpha):
    n = len(scores)
    k = int(np.ceil((1 - alpha) * (n + 1)))
    return np.inf if k > n else np.sort(scores)[k - 1]


def make_folds(groups, K, scheme, rng):
    n = len(groups)
    if scheme == "rand":
        perm = rng.permutation(n)
        f = np.empty(n, int); f[perm] = np.arange(n) % K
        return f, K
    ug = np.unique(groups)
    K = min(K, len(ug))
    # assign shuffled groups to folds greedily balancing the number of individuals
    sizes = {g: int((groups == g).sum()) for g in ug}
    order = rng.permutation(ug)
    load = np.zeros(K); gf = {}
    for g in order:
        k = int(np.argmin(load)); gf[g] = k; load[k] += sizes[g]
    return np.array([gf[g] for g in groups]), K


def corr_relationship(dif, Xa, Xb_centered=None):
    """Relationship correlation rho(a, b) = G_ab / sqrt(G_aa G_bb) using training-centred markers."""
    Za = dif._center(np.asarray(Xa, np.float64))
    Zb = dif.Ztr if Xb_centered is None else Xb_centered
    G = Za @ Zb.T
    da = np.sqrt(np.maximum((Za * Za).sum(1), 1e-12)); db = np.sqrt(np.maximum((Zb * Zb).sum(1), 1e-12))
    return G / da[:, None] / db[None, :]


def group_weights(groups):
    _, inv, cnt = np.unique(groups, return_inverse=True, return_counts=True)
    w = 1.0 / cnt[inv]
    return w * len(w) / w.sum()


# ---------------------------------------------------------------- engine
def intervals_for_split(Xtr, ytr, gtr, Xte, predictor_cls, seed, alphas=(0.1,), K=5, with_cqr=False):
    """Fit everything for one outer train/test split; return dict with bounds per method/alpha and diagnostics."""
    rng = np.random.default_rng(seed)
    out = {"bounds": {}, "diag": {}}
    n, m = len(ytr), Xte.shape[0]

    def fit_pred(Xa, ya):
        mdl = predictor_cls(seed=seed).fit(Xa, ya)
        dif = mdl.m if predictor_cls.__name__ == "GBLUP" else KernelBLUP("G").fit(Xa, ya)
        return mdl, dif

    # --- full model and difficulty on the whole training set
    full, dif = fit_pred(Xtr, ytr)
    f_te = full.predict(Xte)
    sd_te = dif.predictive_sd(Xte)
    rho_te = corr_relationship(dif, Xte)          # (m, n)
    out["diag"].update(pred=f_te, sd=sd_te, rmax=dif.max_relationship(Xte), rho_max=rho_te.max(1),
                       h2=dif.s2g / (dif.s2g + dif.s2e))
    if predictor_cls.__name__ == "GBLUP":
        for a in alphas:
            z = norm.ppf(1 - a / 2)
            out["bounds"][("GAUSS", a)] = (f_te - z * sd_te, f_te + z * sd_te)

    # --- CV+ families
    gw = group_weights(gtr)
    for scheme in ("rand", "group"):
        folds, Kf = make_folds(gtr, K, scheme, rng)
        oof = np.empty(n); s_pev = np.empty(n); s_rel = np.empty(n); s_lrn = np.empty(n)
        te_pred = np.empty((m, Kf)); te_pev = np.empty((m, Kf)); te_rel = np.empty((m, Kf)); te_lrn = np.empty((m, Kf))
        for k in range(Kf):
            tr, va = folds != k, folds == k
            mk, dk = fit_pred(Xtr[tr], ytr[tr])
            oof[va] = mk.predict(Xtr[va]); te_pred[:, k] = mk.predict(Xte)
            s_pev[va] = dk.predictive_sd(Xtr[va]); te_pev[:, k] = dk.predictive_sd(Xte)
            s_rel[va] = 1 - corr_relationship(dk, Xtr[va]).max(1) + EPS_REL
            te_rel[:, k] = 1 - corr_relationship(dk, Xte).max(1) + EPS_REL
            if scheme == "group":
                res_in = np.log(np.abs(ytr[tr] - mk.predict(Xtr[tr])) + 1e-3 * np.std(ytr))
                rm = KernelBLUP("G").fit(Xtr[tr], res_in)
                s_lrn[va] = np.exp(rm.predict(Xtr[va])); te_lrn[:, k] = np.exp(rm.predict(Xte))
        absres = np.abs(ytr - oof)
        FP = te_pred[:, folds]                      # (m, n): prediction of the fold model that excluded i
        norms = {"none": (np.ones(n), np.ones((m, Kf))), "pev": (s_pev, te_pev), "rel": (s_rel, te_rel), "learn": (s_lrn, te_lrn)}
        for name, (sch, nrm, wt) in CV_METHODS.items():
            if sch != scheme:
                continue
            s_tr, s_te = norms[nrm]
            R = absres / s_tr
            ST = s_te[:, folds]
            if wt == "unif":
                w = np.ones(n)
            elif wt == "group":
                w = gw
            else:  # localised
                w = np.exp((rho_te - rho_te.max(1, keepdims=True)) / LOCAL_TAU) * gw[None, :]
            hi_vals = FP + R[None, :] * ST
            lo_vals = FP - R[None, :] * ST
            for a in alphas:
                hi = weighted_upper_quantile(hi_vals, w, a)
                lo = -weighted_upper_quantile(-lo_vals, w, a)
                out["bounds"][(name, a)] = (lo, hi)
        out["diag"][f"oof_r_{scheme}"] = float(np.corrcoef(oof, ytr)[0, 1])

    # --- split conformal (random 75/25)
    perm = rng.permutation(n); cut = int(0.75 * n)
    pr, ca = perm[:cut], perm[cut:]
    ms = predictor_cls(seed=seed).fit(Xtr[pr], ytr[pr])
    sc = np.abs(ytr[ca] - ms.predict(Xtr[ca])); fs = ms.predict(Xte)
    for a in alphas:
        q = conformal_quantile(sc, a)
        out["bounds"][("SCP", a)] = (fs - q, fs + q)

    # --- locally weighted split conformal (50% mean model / 25% spread model / 25% calibration)
    c1, c2 = int(0.5 * n), int(0.75 * n)
    p1, p2, p3 = perm[:c1], perm[c1:c2], perm[c2:]
    mu = predictor_cls(seed=seed).fit(Xtr[p1], ytr[p1])
    rr = np.log(np.abs(ytr[p2] - mu.predict(Xtr[p2])) + 1e-3 * np.std(ytr))
    rho_m = KernelBLUP("G").fit(Xtr[p2], rr)
    sc3 = np.abs(ytr[p3] - mu.predict(Xtr[p3])) / np.exp(rho_m.predict(Xtr[p3]))
    fm, sm = mu.predict(Xte), np.exp(rho_m.predict(Xte))
    for a in alphas:
        q = conformal_quantile(sc3, a)
        out["bounds"][("LWCP", a)] = (fm - q * sm, fm + q * sm)

    # --- CQR (independent of the point predictor; computed once per split)
    if with_cqr:
        for a in alphas:
            ql = LGBM(seed=seed, objective="quantile", alpha=a / 2).fit(Xtr[pr], ytr[pr])
            qh = LGBM(seed=seed, objective="quantile", alpha=1 - a / 2).fit(Xtr[pr], ytr[pr])
            e = np.maximum(ql.predict(Xtr[ca]) - ytr[ca], ytr[ca] - qh.predict(Xtr[ca]))
            q = conformal_quantile(e, a)
            out["bounds"][("CQR", a)] = (ql.predict(Xte) - q, qh.predict(Xte) + q)
    return out
