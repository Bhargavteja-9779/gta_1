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
            N[f"{sc}_{m}_n"] = len(v)
            for d in ("SOY", "RICE", "WHEAT", "MAIZEH", "SIM"):
                vd = v[v.dataset == d]
                if len(vd):
                    N[f"{sc}_{m}_{d}_cov_med"] = f3(vd.coverage_mean.median()); N[f"{sc}_{m}_{d}_low_med"] = f3(vd.cov_lowrel_mean.median())
                    N[f"{sc}_{m}_{d}_width_med"] = f2(vd.width_mean.median())
    return N
