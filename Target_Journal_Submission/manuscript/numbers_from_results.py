"""Every number quoted in the manuscript text is computed here from machine-generated files."""
import os, json
import numpy as np, pandas as pd


def f3(x): return f"{x:.3f}"
def f2(x): return f"{x:.2f}"


def compute_numbers(RES, TAB, TS):
    N = {}
    ds = json.load(open(os.path.join(TS, "code", "data", "processed", "dataset_summary.json")))
    fmt = lambda v: f"{v:,}"
    N.update(soy_n=fmt(ds["SOY"]["n"]), soyfull_n=fmt(ds["SOYFULL"]["n"]), rice_n=fmt(ds["RICE"]["n"]), wheat_n=fmt(ds["WHEAT"]["n"]),
             maizeh_n=fmt(ds["MAIZEH"]["n"]), maizeh_dent=ds["MAIZEH"]["n_groups"], sim_n=fmt(ds["SIM"]["n"]))
    p = os.path.join(RES, "config_means.csv")
    if not os.path.exists(p):
        return N
    cm = pd.read_csv(p); cm["tag"] = cm["tag"].fillna("")
    st = json.load(open(os.path.join(RES, "statistics.json")))
    main = cm[(cm.tag == "") & cm.dataset.isin(["SOY", "RICE", "WHEAT", "MAIZEH", "SIM"]) & (cm.alpha == 0.1)]
    N["n_configs_main"] = main[["dataset", "trait", "predictor"]].drop_duplicates().shape[0]
    N["n_configs_total"] = st["n_configurations"]
    for sc in ("rand", "group"):
        s = main[main.scenario == sc]
        for m in ("GAUSS", "SCP", "CVplus", "CQR", "LWCP", "RACP", "A_noPEV", "A_noGroup", "A_noWeight", "A_relSD", "A_learnSD", "A_local"):
            v = s[s.method == m]
            if v.empty: continue
            N[f"{sc}_{m}_cov_med"] = f3(v.coverage_mean.median()); N[f"{sc}_{m}_cov_min"] = f3(v.coverage_mean.min())
            N[f"{sc}_{m}_cov_max"] = f3(v.coverage_mean.max())
            N[f"{sc}_{m}_low_med"] = f3(v.cov_lowrel_mean.median()); N[f"{sc}_{m}_width_med"] = f2(v.width_mean.median())
            N[f"{sc}_{m}_is_med"] = f2(v.interval_score_mean.median()); N[f"{sc}_{m}_grad_med"] = f3(v.cov_gradient_mean.median())
            N[f"{sc}_{m}_frac_lt088"] = f"{100*np.mean(v.coverage_mean < 0.88):.0f}"
            N[f"{sc}_{m}_n"] = len(v); N[f"{sc}_{m}_frac_under"] = f2(v.frac_groups_under_mean.median())
            for d in ("SOY", "RICE", "WHEAT", "MAIZEH", "SIM"):
                vd = v[v.dataset == d]
                if len(vd):
                    N[f"{sc}_{m}_{d}_cov_med"] = f3(vd.coverage_mean.median()); N[f"{sc}_{m}_{d}_low_med"] = f3(vd.cov_lowrel_mean.median())
                    N[f"{sc}_{m}_{d}_width_med"] = f2(vd.width_mean.median())
    N.update(extra_numbers(RES, TAB, TS, cm, st, main))
    return N


SHORTM = {"cov_gap_mean": "gap", "lowrel_gap_mean": "lowgap", "interval_score_mean": "is", "width_mean": "width",
          "coverage_mean": "cov", "cov_lowrel_mean": "low", "frac_groups_under_mean": "under"}


def pfmt(p):
    if p < 0.001: return "< 0.001"
    return f"= {p:.3f}"


def extra_numbers(RES, TAB, TS, cm, st, main):
    N = {}
    # paired tests
    for sc in ("rand", "group"):
        for met, rows in st.get(sc, {}).items():
            if met not in SHORTM: continue
            for r in rows:
                comp = r["comparison"].replace("RACP vs ", "")
                k = f"T_{sc}_{SHORTM[met]}_{comp}"
                N[k + "_md"] = f"{r['median_diff']:.3f}"; N[k + "_lo"] = f"{r['ci95_median_diff'][0]:.3f}"
                N[k + "_hi"] = f"{r['ci95_median_diff'][1]:.3f}"; N[k + "_n"] = r["n"]
                N[k + "_p"] = pfmt(r.get("p_holm", r["p"])); N[k + "_r"] = f"{r['rank_biserial']:.2f}"
                if r.get("frac_racp_better") is not None: N[k + "_fb"] = f"{100 * r['frac_racp_better']:.0f}"
    for m, r in st.get("scenario_effect", {}).items():
        N[f"SE_{m}_md"] = f"{r['median_diff']:.3f}"; N[f"SE_{m}_p"] = pfmt(r["p"]); N[f"SE_{m}_n"] = r["n"]
        N[f"SE_{m}_lo"] = f"{r['ci95_median_diff'][0]:.3f}"; N[f"SE_{m}_hi"] = f"{r['ci95_median_diff'][1]:.3f}"
    # relatedness slopes (cluster-robust logistic, GBLUP points)
    sl = pd.DataFrame(st.get("relatedness", {}).get("slopes", []))
    if len(sl):
        if "measure" not in sl: sl["measure"] = "raw"
        sl["pos"] = [c[0] > 0 for c in sl.ci95]; sl["neg"] = [c[1] < 0 for c in sl.ci95]
        N["SL_nconf"] = sl.config.nunique()
        for (meas, sc, m), g in sl.groupby(["measure", "scenario", "method"]):
            pre = "SL" if meas == "raw" else "SLC"
            N[f"{pre}_{sc}_{m}_med"] = f"{g.slope.median():.2f}"; N[f"{pre}_{sc}_{m}_pos"] = int(g.pos.sum())
            N[f"{pre}_{sc}_{m}_neg"] = int(g.neg.sum()); N[f"{pre}_{sc}_{m}_n"] = len(g)
            if "cov_lowest_quintile" in g:
                N[f"LQ{'' if meas == 'raw' else 'C'}_{sc}_{m}"] = f3(g.cov_lowest_quintile.median())
    # alpha sensitivity
    a = cm[(cm.tag == "") & cm.dataset.isin(["SOY", "RICE", "WHEAT", "MAIZEH", "SIM"])]
    for (sc, al, m), g in a.groupby(["scenario", "alpha", "method"]):
        N[f"A_{sc}_{int(round(100 * (1 - al)))}_{m}_cov"] = f3(g.coverage_mean.median())
        N[f"A_{sc}_{int(round(100 * (1 - al)))}_{m}_min"] = f3(g.coverage_mean.min())
    # point accuracy
    raw = pd.read_csv(os.path.join(RES, "raw_results.csv"), low_memory=False); raw["tag"] = raw["tag"].fillna("")
    rr = raw[(raw.tag == "") & (raw.method == "SCP") & (raw.alpha == 0.1) & raw.dataset.isin(["SOY", "RICE", "WHEAT", "MAIZEH", "SIM"])]
    if "r_point" in rr:
        for sc, g in rr.groupby("scenario"):
            cfg = g.groupby(["dataset", "trait", "predictor"]).r_point.mean()
            N[f"acc_{sc}_med"] = f2(cfg.median())
        for (sc, pr), g in rr.groupby(["scenario", "predictor"]):
            N[f"acc_{sc}_{pr}_med"] = f2(g.groupby(["dataset", "trait"]).r_point.mean().median())
    sim = raw[(raw.tag == "") & (raw.dataset == "SIM") & (raw.alpha == 0.1) & raw.coverage_tbv.notna()]
    for (sc, m), g in sim.groupby(["scenario", "method"]):
        N[f"simtbv_{sc}_{m}"] = f3(g.coverage_tbv.mean())
    # robustness (tagged configs; GBLUP primary traits)
    rb = cm[(cm.alpha == 0.1) & (cm.predictor == "GBLUP") & (cm.scenario == "group")]
    for (ds, tr, tag, m), g in rb.groupby(["dataset", "trait", "tag", "method"]):
        t = tag.replace("__", "") or "default"
        N[f"R_{ds}_{tr}_{t}_{m}_cov"] = f3(g.coverage_mean.mean())
        N[f"R_{ds}_{tr}_{t}_{m}_low"] = f3(g.cov_lowrel_mean.mean()); N[f"R_{ds}_{tr}_{t}_{m}_width"] = f2(g.width_mean.mean())
    # decision analysis
    dp = os.path.join(RES, "decision", "decision_analysis.csv")
    if os.path.exists(dp):
        d = pd.read_csv(dp)
        for (sc, m), g in d.groupby(["scenario", "method"]):
            N[f"D_{sc}_{m}_fdr"] = f3(g.fdr.mean()); N[f"D_{sc}_{m}_power"] = f3(g.power.mean())
            N[f"D_{sc}_{m}_nsel"] = f"{g.n_selected.mean():.1f}"
        N["D_nconf"] = d.groupby(["dataset", "trait", "scenario"]).ngroups
    # per-predictor ranges (S-GROUP / S-RAND)
    for (sc, m), g in main.groupby(["scenario", "method"]):
        pm = g.groupby("predictor").coverage_mean.median()
        N[f"PR_{sc}_{m}_lo"] = f3(pm.min()); N[f"PR_{sc}_{m}_hi"] = f3(pm.max())
    # rice amylose failure case
    am = main[(main.dataset == "RICE") & (main.trait == "Amylose_content") & (main.scenario == "group")]
    for (pr, m), g in am.groupby(["predictor", "method"]):
        N[f"AM_{pr}_{m}_cov"] = f3(g.coverage_mean.iloc[0]); N[f"AM_{pr}_{m}_low"] = f3(g.cov_lowrel_mean.iloc[0])
    try:
        dd = np.load(os.path.join(TS, "code", "data", "processed", "RICE.npz"), allow_pickle=True)
        t = list(dd["traits"]); y = dd["Y"][:, t.index("Amylose_content")]; gg = dd["groups"]; ok = ~np.isnan(y)
        z = (y[ok] - y[ok].mean()) / y[ok].std(); gg = gg[ok]
        sds = [z[gg == k].std() for k in np.unique(gg)]
        N["AM_sd_lo"], N["AM_sd_hi"] = f2(min(sds)), f2(max(sds)); N["AM_n_low"] = int((z < -2.5).sum())
    except Exception as e:
        print("amylose stats failed", e)
    # coverage by relatedness quintile (GBLUP, all traits, both measures) - same computation as Figure 4 / S3
    import glob
    for key, pre in (("rmax", "Q"), ("rho_max", "QC")):
        for sc in ("rand", "group"):
            for ds in ("SOY", "RICE", "WHEAT", "MAIZEH", "SIM"):
                curves = {}
                for f in sorted(glob.glob(os.path.join(RES, "points", f"{ds}__*__GBLUP__{sc}.npz"))):
                    z = np.load(f, allow_pickle=True); y = z["y"]
                    reps = sorted({int(k.split("__")[0][1:]) for k in z.files if k.startswith("r") and "__" in k})
                    for m in ("GAUSS", "SCP", "CVplus", "CQR", "RACP"):
                        if f"r{reps[0]}__{m}__lo" not in z.files: continue
                        for r in reps:
                            rm = z[f"r{r}__diag__{key}"]; b = np.digitize(rm, np.quantile(rm, [0.2, 0.4, 0.6, 0.8]))
                            cv = (y >= z[f"r{r}__{m}__lo"]) & (y <= z[f"r{r}__{m}__hi"])
                            curves.setdefault(m, []).append([cv[b == k].mean() for k in range(5)])
                for m, c in curves.items():
                    c = np.mean(c, 0)
                    N[f"{pre}_{sc}_{ds}_{m}_q1"] = f3(c[0]); N[f"{pre}_{sc}_{ds}_{m}_q5"] = f3(c[4]); N[f"{pre}_{sc}_{ds}_{m}_min"] = f3(c.min())
    for pre in ("Q", "QC"):
        for sc in ("rand", "group"):
            for m in ("GAUSS", "SCP", "CVplus", "CQR", "RACP"):
                v = [float(N[k]) for k in (f"{pre}_{sc}_{d}_{m}_min" for d in ("SOY", "RICE", "WHEAT", "MAIZEH")) if k in N]
                if v: N[f"{pre}_{sc}_{m}_realmin"] = f3(min(v))
    tp = os.path.join(RES, "efficiency", "timing.csv")
    if os.path.exists(tp):
        t = pd.read_csv(tp)
        N["timing_table"] = "available"
        for c in [c for c in t.columns if c.startswith("t_")]:
            N[f"time_{c}_max"] = f"{t[c].max():.1f}"
    return N
