"""Statistical analysis of all experiment outputs (pre-registered plan: supplementary/design/research_design.md).

Outputs (in results/):
  raw_results.csv     every repeat x method x alpha row from every configuration
  metrics.json        configuration-level means / SDs over repeats
  statistics.json     paired tests, effect sizes, CIs, coverage-vs-relatedness slopes, cluster-bootstrap CIs
"""
import os, sys, json, glob, warnings
import numpy as np, pandas as pd
from scipy.stats import wilcoxon
warnings.filterwarnings("ignore")
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
RES = os.environ.get("GS_RESULTS", os.path.join(ROOT, "..", "results"))
MAIN_DS = ["SOY", "RICE", "WHEAT", "MAIZEH", "SIM"]
ALPHA = 0.1
COMPETITORS = ["GAUSS", "SCP", "CVplus", "CQR", "LWCP"]
ABLATIONS = ["A_noPEV", "A_noGroup", "A_noWeight", "A_relSD", "A_learnSD", "A_local"]
RNG = np.random.default_rng(20261205)


def holm(p):
    p = np.asarray(p, float); m = len(p); o = np.argsort(p); adj = np.empty(m); run = 0
    for r, i in enumerate(o):
        run = max(run, (m - r) * p[i]); adj[i] = min(1.0, run)
    return adj


def rank_biserial(d):
    d = np.asarray(d); d = d[d != 0]
    if len(d) == 0:
        return 0.0
    from scipy.stats import rankdata
    r = rankdata(np.abs(d)); return float((r[d > 0].sum() - r[d < 0].sum()) / r.sum())


def boot_median_ci(d, B=5000):
    d = np.asarray(d); idx = RNG.integers(0, len(d), (B, len(d)))
    meds = np.median(d[idx], 1); return [float(np.quantile(meds, 0.025)), float(np.quantile(meds, 0.975))]


def paired(a, b, label):
    """a = RACP values, b = competitor values (same configurations). d = a - b."""
    d = np.asarray(a) - np.asarray(b)
    if len(d) < 6 or np.allclose(d, 0):
        return dict(comparison=label, n=int(len(d)), p=np.nan)
    st = wilcoxon(a, b, zero_method="wilcox", alternative="two-sided")
    return dict(comparison=label, n=int(len(d)), median_diff=float(np.median(d)), mean_diff=float(np.mean(d)),
                ci95_median_diff=boot_median_ci(d), W=float(st.statistic), p=float(st.pvalue), rank_biserial=rank_biserial(d),
                frac_racp_better=None)


def load_all():
    files = glob.glob(os.path.join(RES, "metrics", "*.csv"))
    if not files:
        return pd.DataFrame()
    df = pd.concat([pd.read_csv(f) for f in files], ignore_index=True)
    df["tag"] = df["tag"].fillna("")
    df["lowrel_gap"] = (df["cov_lowrel"] - (1 - df["alpha"])).abs()
    return df


def config_means(df):
    keys = ["dataset", "trait", "predictor", "scenario", "tag", "method", "alpha"]
    num = [c for c in df.columns if c not in keys + ["repeat"] and pd.api.types.is_numeric_dtype(df[c])]
    g = df.groupby(keys)[num]
    m = g.mean().add_suffix("_mean"); s = g.std().add_suffix("_sd"); n = g.size().rename("n_repeats")
    return pd.concat([m, s, n], axis=1).reset_index()


def tests(cm):
    out = {}
    main = cm[(cm.tag == "") & cm.dataset.isin(MAIN_DS) & (cm.alpha == ALPHA)]
    metric_dirs = {"cov_gap_mean": "lower", "lowrel_gap_mean": "lower", "interval_score_mean": "lower", "width_mean": "lower",
                   "coverage_mean": "two-sided", "cov_lowrel_mean": "two-sided", "frac_groups_under_mean": "lower"}
    for sc in ("group", "rand"):
        sub = main[main.scenario == sc]
        piv = {m: sub.pivot_table(index=["dataset", "trait", "predictor"], columns="method", values=m) for m in metric_dirs}
        res = {}
        for metric in metric_dirs:
            P = piv[metric]
            comps = []
            for c in COMPETITORS + ABLATIONS:
                if c not in P.columns or "RACP" not in P.columns:
                    continue
                pair = P[["RACP", c]].dropna()
                r = paired(pair["RACP"], pair[c], f"RACP vs {c}")
                if metric_dirs[metric] == "lower" and len(pair):
                    r["frac_racp_better"] = float(np.mean(pair["RACP"] < pair[c]))
                comps.append(r)
            ps = [r["p"] for r in comps]
            okp = [i for i, p in enumerate(ps) if np.isfinite(p)]
            adj = holm([ps[i] for i in okp]) if okp else []
            for i, a in zip(okp, adj):
                comps[i]["p_holm"] = float(a)
            res[metric] = comps
        # one-sample: is each method's coverage below nominal across configurations?
        cov = piv["coverage_mean"]; one = {}
        for mth in cov.columns:
            v = cov[mth].dropna().to_numpy() - (1 - ALPHA)
            if len(v) >= 6:
                st = wilcoxon(v)
                one[mth] = dict(n=int(len(v)), median_coverage=float(np.median(v + 1 - ALPHA)), mean_coverage=float(np.mean(v + 1 - ALPHA)),
                                min_coverage=float(np.min(v + 1 - ALPHA)), frac_configs_below_0_88=float(np.mean(v + 1 - ALPHA < 0.88)),
                                p_vs_nominal=float(st.pvalue))
        res["coverage_vs_nominal"] = one
        out[sc] = res
    # group vs random scenario, per method (does group shift reduce coverage?)
    gv = {}
    for mth in ["GAUSS", "SCP", "CVplus", "CQR", "LWCP", "RACP"]:
        sub = main[main.method == mth].pivot_table(index=["dataset", "trait", "predictor"], columns="scenario", values="coverage_mean").dropna()
        if len(sub) >= 6:
            r = paired(sub["group"], sub["rand"], f"{mth}: group - rand coverage"); gv[mth] = r
    out["scenario_effect"] = gv
    # per-dataset descriptive summaries (GBLUP and all predictors)
    desc = main.groupby(["scenario", "dataset", "method"])[["coverage_mean", "cov_lowrel_mean", "width_mean", "interval_score_mean"]].median()
    out["per_dataset_median"] = {f"{a}|{b}|{c}": v for (a, b, c), v in desc.round(4).to_dict("index").items()}
    return out


def slopes_and_bootstrap():
    """Coverage-vs-relatedness logistic slopes and cluster-bootstrap coverage CIs (GBLUP, alpha 0.1)."""
    import statsmodels.api as sm
    res = {"slopes": [], "cluster_bootstrap": []}
    for f in sorted(glob.glob(os.path.join(RES, "points", "*__GBLUP__*.npz"))):
        cfg = os.path.basename(f)[:-4]
        ds, trait, pred, rest = cfg.split("__", 3)
        if ds not in MAIN_DS or "__" in rest:
            continue
        z = np.load(f, allow_pickle=True); y = z["y"]; groups = z["groups"]
        reps = sorted({int(k.split("__")[0][1:]) for k in z.files if k.startswith("r")})
        for mth in ["GAUSS", "SCP", "CVplus", "CQR", "LWCP", "RACP", "A_noPEV", "A_noGroup"]:
            if f"r{reps[0]}__{mth}__lo" not in z.files:
                continue
            for measure, key in (("raw", "rmax"), ("corr", "rho_max")):
                if f"r{reps[0]}__diag__{key}" not in z.files:
                    continue
                cov, rel, grp, lowq = [], [], [], []
                for r in reps:
                    lo, hi = z[f"r{r}__{mth}__lo"], z[f"r{r}__{mth}__hi"]; rm = z[f"r{r}__diag__{key}"]
                    c_ = (y >= lo) & (y <= hi)
                    cov.append(c_); rel.append((rm - rm.mean()) / rm.std()); grp.append(groups)
                    lowq.append(c_[rm <= np.quantile(rm, 0.2)].mean())
                cov = np.concatenate(cov).astype(float); rel = np.concatenate(rel); grp = np.concatenate(grp)
                try:
                    fit = sm.GLM(cov, sm.add_constant(rel), family=sm.families.Binomial()).fit(cov_type="cluster", cov_kwds={"groups": pd.factorize(grp)[0]})
                    b, se = float(fit.params[1]), float(fit.bse[1])
                except Exception:
                    b, se = np.nan, np.nan
                res["slopes"].append(dict(config=cfg, dataset=ds, trait=trait, scenario=rest, method=mth, measure=measure, slope=b, se_cluster=se,
                                          ci95=[b - 1.96 * se, b + 1.96 * se], cov_lowest_quintile=float(np.mean(lowq))))
            ug, inv = np.unique(grp, return_inverse=True)
            sums = np.bincount(inv, cov); cnts = np.bincount(inv)
            idx = RNG.integers(0, len(ug), (2000, len(ug)))
            bc = sums[idx].sum(1) / cnts[idx].sum(1)
            res["cluster_bootstrap"].append(dict(config=cfg, method=mth, coverage=float(cov.mean()),
                                                 ci95=[float(np.quantile(bc, .025)), float(np.quantile(bc, .975))], n_groups=int(len(ug))))
    return res


def main():
    df = load_all()
    if df.empty:
        print("no results yet"); return
    df.to_csv(os.path.join(RES, "raw_results.csv"), index=False)
    cm = config_means(df)
    cm.to_csv(os.path.join(RES, "config_means.csv"), index=False)
    json.dump(json.loads(cm.to_json(orient="records")), open(os.path.join(RES, "metrics.json"), "w"), indent=0)
    st = tests(cm)
    st["relatedness"] = slopes_and_bootstrap()
    dec = os.path.join(RES, "decision", "decision_analysis.csv")
    if os.path.exists(dec):
        dd = pd.read_csv(dec)
        st["decision"] = json.loads(dd.groupby(["scenario", "method"])[["fdr", "power", "n_selected", "frac_batches_empty"]].mean().reset_index().to_json(orient="records"))
        st["decision_by_dataset"] = json.loads(dd.groupby(["scenario", "dataset", "method"])[["fdr", "power"]].mean().reset_index().to_json(orient="records"))
    st["n_configurations"] = int(cm[["dataset", "trait", "predictor", "scenario", "tag"]].drop_duplicates().shape[0])
    json.dump(st, open(os.path.join(RES, "statistics.json"), "w"), indent=1, default=float)
    print("analysis written:", st["n_configurations"], "configurations")


if __name__ == "__main__":
    main()
