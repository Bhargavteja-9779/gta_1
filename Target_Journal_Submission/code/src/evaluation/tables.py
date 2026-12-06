"""Generate all manuscript tables from machine-readable results (CSV + Markdown in tables/)."""
import os, json
import numpy as np, pandas as pd
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
RES = os.environ.get("GS_RESULTS", os.path.join(ROOT, "..", "results"))
TAB = os.environ.get("GS_TABLES", os.path.join(ROOT, "..", "tables"))
DATA = os.path.join(ROOT, "data", "processed", "dataset_summary.json")
MAIN_DS = ["SOY", "RICE", "WHEAT", "MAIZEH", "SIM"]
DSL = {"SOY": "Soybean NAM", "RICE": "Rice diversity panel", "WHEAT": "CIMMYT wheat", "MAIZEH": "Maize Dent×Flint hybrids", "SIM": "Simulated maize DH"}
MLAB = {"RACP": "RACP (proposed)", "GAUSS": "GBLUP-Gaussian", "SCP": "Split conformal", "CVplus": "CV+ (random folds)", "CQR": "CQR (LightGBM)",
        "LWCP": "Locally weighted CP", "A_noPEV": "RACP − PEV normalisation", "A_noGroup": "RACP − group folds", "A_noWeight": "RACP − group weights",
        "A_relSD": "RACP with σ = 1 − ρmax", "A_learnSD": "RACP with learned σ", "A_local": "Kinship-localised CP (group folds)"}
BASE = ["GAUSS", "SCP", "CVplus", "CQR", "LWCP", "RACP"]
ABL = ["RACP", "A_noPEV", "A_noGroup", "A_noWeight", "A_relSD", "A_learnSD", "A_local"]


def write(df, name, floatfmt=3):
    os.makedirs(TAB, exist_ok=True)
    df.to_csv(os.path.join(TAB, name + ".csv"), index=False)
    md = df.copy()
    for c in md.columns:
        if pd.api.types.is_float_dtype(md[c]):
            md[c] = md[c].map(lambda v: "" if pd.isna(v) else f"{v:.{floatfmt}f}")
    lines = ["| " + " | ".join(map(str, md.columns)) + " |", "|" + "---|" * len(md.columns)]
    lines += ["| " + " | ".join(map(str, r)) + " |" for r in md.to_numpy()]
    open(os.path.join(TAB, name + ".md"), "w").write("\n".join(lines) + "\n"); print("table", name)


def t_datasets():
    s = json.load(open(DATA)); rows = []
    shift = {"SOY": "40 bi-parental families (60 lines each)", "RICE": "6 genetic clusters (k-means on 10 PCs)", "WHEAT": "8 genetic clusters (k-means on 10 PCs)",
             "MAIZEH": "123 Dent parents (T1: Flint parent seen)", "SIM": "25 full-sib families (true breeding values known)"}
    for ds in MAIN_DS + ["SOYFULL"]:
        if ds not in s: continue
        v = s[ds]
        rows.append({"Dataset": DSL.get(ds, "Soybean NAM (full, check analysis)"), "Lines": v["n"], "Markers (after QC)": v["markers_after_qc"],
                     "Groups": v["n_groups"], "Group size": f"{v['group_size_min']}–{v['group_size_max']}", "Shift unit": shift.get(ds, "40 families (all lines)"),
                     "Traits": ", ".join(f"{k.replace('_', ' ')} (n={n})" for k, n in v["traits"].items())})
    write(pd.DataFrame(rows), "Table1_datasets")


def t_main(cm):
    sub = cm[(cm.tag == "") & cm.dataset.isin(MAIN_DS) & (cm.alpha == 0.1) & cm.method.isin(BASE)]
    rows = []
    for sc in ("rand", "group"):
        for ds in MAIN_DS:
            for m in BASE:
                s = sub[(sub.scenario == sc) & (sub.dataset == ds) & (sub.method == m)]
                if s.empty: continue
                rows.append({"Scenario": {"rand": "Random CV", "group": "New groups"}[sc], "Dataset": DSL[ds], "Method": MLAB[m], "Configs": len(s),
                             "Coverage (median)": s.coverage_mean.median(), "Coverage (min)": s.coverage_mean.min(),
                             "Coverage, least-related 20%": s.cov_lowrel_mean.median(), "Width (SD units)": s.width_mean.median(),
                             "Interval score": s.interval_score_mean.median(), "Groups under-covered (share)": s.frac_groups_under_mean.median()})
    write(pd.DataFrame(rows), "Table2_main_results")


def t_main_summary(cm):
    """Compact main-text table: pooled over all datasets, traits and predictors."""
    sub = cm[(cm.tag == "") & cm.dataset.isin(MAIN_DS) & (cm.alpha == 0.1) & cm.method.isin(BASE)]
    rows = []
    for sc in ("rand", "group"):
        for m in BASE:
            s = sub[(sub.scenario == sc) & (sub.method == m)]
            if s.empty: continue
            rows.append({"Scenario": {"rand": "Random CV", "group": "New groups"}[sc], "Method": MLAB[m], "Configs": len(s),
                         "Coverage, median (min–max)": f"{s.coverage_mean.median():.3f} ({s.coverage_mean.min():.3f}–{s.coverage_mean.max():.3f})",
                         "Configs < 0.88 (%)": round(100 * float((s.coverage_mean < 0.88).mean())),
                         "Coverage, least-related 20%": s.cov_lowrel_mean.median(), "Groups under-covered (share)": s.frac_groups_under_mean.median(),
                         "Width (SD units)": s.width_mean.median(), "Interval score": s.interval_score_mean.median()})
    write(pd.DataFrame(rows), "Table2_summary")


def t_tests_main(st):
    rows = []
    for metric, lab in (("cov_gap_mean", "|coverage − 0.90|"), ("interval_score_mean", "Interval score"), ("width_mean", "Width")):
        for r in st.get("group", {}).get(metric, []):
            comp = r["comparison"].split(" vs ")[1]
            if comp not in BASE: continue
            rows.append({"Metric": lab, "RACP vs": MLAB[comp], "n": r["n"],
                         "Median difference [95% CI]": f"{r['median_diff']:.3f} [{r['ci95_median_diff'][0]:.3f}, {r['ci95_median_diff'][1]:.3f}]",
                         "RACP better (%)": round(100 * r["frac_racp_better"]) if r.get("frac_racp_better") is not None else "",
                         "Rank-biserial r": round(r["rank_biserial"], 2),
                         "Holm p": ("< 0.001" if r["p_holm"] < 0.001 else f"{r['p_holm']:.3f}")})
    write(pd.DataFrame(rows), "Table3_tests_main")


def t_predictors(cm):
    sub = cm[(cm.tag == "") & cm.dataset.isin(MAIN_DS) & (cm.alpha == 0.1) & cm.method.isin(["GAUSS", "CVplus", "SCP", "RACP"])]
    g = sub.groupby(["scenario", "predictor", "method"]).agg(configs=("coverage_mean", "size"), coverage=("coverage_mean", "median"),
                                                              cov_lowrel=("cov_lowrel_mean", "median"), width=("width_mean", "median"), r=("r_point_mean", "median")).reset_index()
    g["method"] = g.method.map(MLAB); g["scenario"] = g.scenario.map({"rand": "Random CV", "group": "New groups"})
    g.columns = ["Scenario", "Predictor", "Method", "Configs", "Coverage (median)", "Coverage, least-related 20%", "Width (SD units)", "Predictive ability r"]
    write(g, "Table3_by_predictor")


def t_tests(st):
    rows = []
    for sc in ("group", "rand"):
        for metric, lab in (("cov_gap_mean", "|coverage − 0.90|"), ("lowrel_gap_mean", "|least-related coverage − 0.90|"), ("interval_score_mean", "Interval score"), ("width_mean", "Width")):
            for r in st.get(sc, {}).get(metric, []):
                if not np.isfinite(r.get("p", np.nan)): continue
                rows.append({"Scenario": {"rand": "Random CV", "group": "New groups"}[sc], "Metric": lab, "Comparison": r["comparison"].replace("RACP vs ", "RACP vs "),
                             "n configs": r["n"], "Median diff (RACP − other)": r["median_diff"], "95% CI": f"[{r['ci95_median_diff'][0]:.3f}, {r['ci95_median_diff'][1]:.3f}]",
                             "Share RACP better": r.get("frac_racp_better"), "Rank-biserial r": r["rank_biserial"], "p (Wilcoxon)": r["p"], "p (Holm)": r.get("p_holm")})
    df = pd.DataFrame(rows)
    if not df.empty:
        df["Comparison"] = df["Comparison"].map(lambda c: "RACP vs " + MLAB.get(c.split(" vs ")[1], c.split(" vs ")[1]))
    write(df, "Table4_statistical_tests", floatfmt=4)
    one = []
    for sc in ("group", "rand"):
        for m, v in st.get(sc, {}).get("coverage_vs_nominal", {}).items():
            one.append({"Scenario": {"rand": "Random CV", "group": "New groups"}[sc], "Method": MLAB.get(m, m), "n configs": v["n"], "Median coverage": v["median_coverage"],
                        "Min coverage": v["min_coverage"], "Share configs < 0.88": v["frac_configs_below_0_88"], "p vs 0.90 (Wilcoxon)": v["p_vs_nominal"]})
    write(pd.DataFrame(one), "TableS1_coverage_vs_nominal", floatfmt=4)


def t_ablation(cm):
    sub = cm[(cm.tag == "") & cm.dataset.isin(MAIN_DS) & (cm.alpha == 0.1) & cm.method.isin(ABL + ["CVplus"])]
    rows = []
    for sc in ("group", "rand"):
        for m in ABL + ["CVplus"]:
            s = sub[(sub.scenario == sc) & (sub.method == m)]
            if s.empty: continue
            rows.append({"Scenario": {"rand": "Random CV", "group": "New groups"}[sc], "Variant": MLAB[m], "Configs": len(s), "Coverage (median)": s.coverage_mean.median(),
                         "|coverage − 0.90| (median)": s.cov_gap_mean.median(), "Least-related coverage (median)": s.cov_lowrel_mean.median(),
                         "Coverage gradient (top − bottom quintile)": s.cov_gradient_mean.median(), "Width (median)": s.width_mean.median(), "Interval score (median)": s.interval_score_mean.median()})
    write(pd.DataFrame(rows), "Table5_ablation")


def t_robust(cm):
    prim = {"SOY": "yield", "RICE": "Flowering_time_at_Arkansas", "WHEAT": "yield_E1", "MAIZEH": "grain_yield", "SIM": "testcross_yield"}
    lab = {"": "default", "__trainfrac0.5": "50% of training groups", "__markers500": "500 markers", "__markers1000": "1,000 markers", "__Kinner3": "K = 3 inner folds", "__Kinner10": "K = 10 inner folds"}
    rows = []
    for ds, tr in prim.items():
        for tag, l in lab.items():
            s = cm[(cm.dataset == ds) & (cm.trait == tr) & (cm.predictor == "GBLUP") & (cm.scenario == "group") & (cm.alpha == 0.1) & (cm.tag == tag)]
            for m in ("GAUSS", "CVplus", "RACP"):
                v = s[s.method == m]
                if len(v): rows.append({"Dataset": DSL[ds], "Setting": l, "Method": MLAB[m], "Coverage": v.coverage_mean.iloc[0], "Coverage SD (repeats)": v.coverage_sd.iloc[0], "Least-related coverage": v.cov_lowrel_mean.iloc[0], "Width": v.width_mean.iloc[0]})
        for k in (4, 16):
            s = cm[(cm.dataset == f"{ds}_k{k}") & (cm.scenario == "group") & (cm.alpha == 0.1)]
            for m in ("GAUSS", "CVplus", "RACP"):
                v = s[s.method == m]
                if len(v): rows.append({"Dataset": DSL[ds], "Setting": f"k = {k} clusters", "Method": MLAB[m], "Coverage": v.coverage_mean.iloc[0], "Coverage SD (repeats)": v.coverage_sd.iloc[0], "Least-related coverage": v.cov_lowrel_mean.iloc[0], "Width": v.width_mean.iloc[0]})
    write(pd.DataFrame(rows), "Table6_robustness")
    # alpha sensitivity (main grid)
    sub = cm[(cm.tag == "") & cm.dataset.isin(MAIN_DS) & cm.method.isin(BASE)]
    g = sub.groupby(["scenario", "alpha", "method"]).agg(coverage=("coverage_mean", "median"), cmin=("coverage_mean", "min"), width=("width_mean", "median")).reset_index()
    g["nominal"] = 1 - g.alpha; g["method"] = g.method.map(MLAB); g["scenario"] = g.scenario.map({"rand": "Random CV", "group": "New groups"})
    g = g[["scenario", "alpha", "nominal", "method", "coverage", "cmin", "width"]]
    g.columns = ["Scenario", "α", "Nominal", "Method", "Coverage (median)", "Coverage (min)", "Width (median)"]
    write(g, "TableS2_alpha_sensitivity")
    full = cm[(cm.dataset == "SOYFULL") & (cm.alpha == 0.1) & cm.method.isin(BASE)]
    if len(full):
        f = full.groupby(["scenario", "method"]).agg(coverage=("coverage_mean", "median"), lowrel=("cov_lowrel_mean", "median"), width=("width_mean", "median")).reset_index()
        f["method"] = f.method.map(MLAB); f.columns = ["Scenario", "Method", "Coverage (median of 5 traits)", "Least-related coverage", "Width"]
        write(f, "TableS3_soy_full_check")


def t_decision_eff():
    dec = os.path.join(RES, "decision", "decision_analysis.csv")
    if os.path.exists(dec):
        d = pd.read_csv(dec)
        g = d.groupby(["scenario", "dataset", "method"])[["fdr", "power", "n_selected", "frac_batches_empty"]].mean().reset_index()
        g["dataset"] = g.dataset.map(DSL); g["scenario"] = g.scenario.map({"rand": "Random CV", "group": "New groups"})
        g.columns = ["Scenario", "Dataset", "Calibration", "Realised FDR", "Power", "Selected per batch", "Share of empty selections"]
        write(g, "Table7_decision_analysis")
        h = d.groupby(["scenario", "method"])[["fdr", "power", "n_selected"]].mean().reset_index()
        nd = d.groupby(["scenario", "method"]).apply(lambda x: x[["dataset", "trait"]].drop_duplicates().shape[0], include_groups=False).values
        h.insert(2, "Configs", nd)
        h["scenario"] = h.scenario.map({"rand": "Random CV", "group": "New groups"})
        h["method"] = h.method.map({"RAND": "Random lines", "GROUP": "Held-out groups", "GROUP_PEV": "Held-out groups, PEV-normalised"})
        h.columns = ["Scenario", "Calibration set", "Configs", "Realised FDR (target 0.20)", "Power", "Selected per fold"]
        write(h, "Table5_decision_summary")
    tim = os.path.join(RES, "efficiency", "timing.csv")
    if os.path.exists(tim):
        t = pd.read_csv(tim)
        g = t.groupby(["dataset", "predictor"]).agg(n_train=("n_train", "first"), p=("p", "first"), fit=("point_fit_s", "mean"), scp=("SCP_s", "mean"),
                                                   cvp=("CVplus_s", "mean"), racp=("RACP_s", "mean"), mem=("RACP_peak_MB", "mean")).reset_index()
        g["RACP / single fit"] = g.racp / g.fit
        g["dataset"] = g.dataset.map(lambda x: DSL.get(x, "Soybean NAM (full)"))
        g.columns = ["Dataset", "Predictor", "n train", "Markers", "One fit (s)", "Split CP (s)", "CV+ (s)", "RACP (s)", "RACP peak extra memory (MB)", "RACP / one fit"]
        write(g, "Table8_efficiency", floatfmt=2)


def main():
    t_datasets()
    p = os.path.join(RES, "config_means.csv")
    if not os.path.exists(p): return
    cm = pd.read_csv(p); cm["tag"] = cm["tag"].fillna("")
    cm["lowrel_gap_mean"] = (cm["cov_lowrel_mean"] - (1 - cm["alpha"])).abs()
    st = json.load(open(os.path.join(RES, "statistics.json")))
    t_main(cm); t_main_summary(cm); t_tests_main(st); t_predictors(cm); t_tests(st); t_ablation(cm); t_robust(cm); t_decision_eff()


if __name__ == "__main__":
    main()
