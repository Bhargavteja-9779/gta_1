"""Publication figures generated ONLY from machine-readable result files (results/*). 300 dpi PNG + PDF.
Widths follow Frontiers guidance (85 mm single column, 180 mm double column)."""
import os, sys, json, glob
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
RES = os.environ.get("GS_RESULTS", os.path.join(ROOT, "..", "results"))
FIG = os.environ.get("GS_FIGURES", os.path.join(ROOT, "..", "figures"))
MM = 1 / 25.4
# validated categorical palette (fixed entity -> colour; never re-assigned by rank)
COL = {"RACP": "#257de0", "GAUSS": "#f47230", "SCP": "#00b894", "CVplus": "#f2a600", "CQR": "#ee7fac", "LWCP": "#008a17",
       "A_noPEV": "#6a4ce2", "A_noGroup": "#ec4647", "A_noWeight": "#8c8c8c", "A_relSD": "#4d4d4d", "A_learnSD": "#b3b3b3", "A_local": "#1a1a1a"}
MARK = {"RACP": "o", "GAUSS": "s", "SCP": "^", "CVplus": "D", "CQR": "v", "LWCP": "P", "A_noPEV": "X", "A_noGroup": "<", "A_noWeight": ">",
        "A_relSD": "h", "A_learnSD": "*", "A_local": "d"}
LABEL = {"RACP": "RACP (proposed)", "GAUSS": "GBLUP-Gaussian", "SCP": "Split conformal", "CVplus": "CV+ (random folds)", "CQR": "CQR",
         "LWCP": "Locally weighted CP", "A_noPEV": "RACP − PEV", "A_noGroup": "RACP − group folds", "A_noWeight": "RACP − group weights",
         "A_relSD": "RACP, σ = 1−ρmax", "A_learnSD": "RACP, learned σ", "A_local": "Kinship-localised CP"}
DSL = {"SOY": "Soybean NAM", "RICE": "Rice diversity", "WHEAT": "CIMMYT wheat", "MAIZEH": "Maize hybrids", "SIM": "Simulated maize"}
MAIN_DS = ["SOY", "RICE", "WHEAT", "MAIZEH", "SIM"]
BASE = ["GAUSS", "SCP", "CVplus", "CQR", "LWCP", "RACP"]
plt.rcParams.update({"font.size": 7, "axes.titlesize": 7.5, "axes.labelsize": 7, "legend.fontsize": 6.5, "xtick.labelsize": 6.5,
                     "ytick.labelsize": 6.5, "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": "#666666",
                     "axes.linewidth": 0.6, "grid.color": "#e6e6e6", "grid.linewidth": 0.5, "font.family": "DejaVu Sans",
                     "savefig.dpi": 300, "pdf.fonttype": 42})


def save(fig, name):
    os.makedirs(FIG, exist_ok=True)
    fig.savefig(os.path.join(FIG, name + ".png"), bbox_inches="tight", dpi=300)
    fig.savefig(os.path.join(FIG, name + ".pdf"), bbox_inches="tight")
    plt.close(fig); print("figure", name)


def cm():
    p = os.path.join(RES, "config_means.csv")
    d = pd.read_csv(p); d["tag"] = d["tag"].fillna(""); return d


# ---------------------------------------------------------------- Figure 1: workflow (schematic; no data)
def fig_workflow():
    fig, ax = plt.subplots(figsize=(180 * MM, 62 * MM)); ax.axis("off"); ax.set_xlim(0, 100); ax.set_ylim(0, 36)
    def box(x, y, w, h, t, fc="#f4f7fb", ec="#257de0"):
        ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.3,rounding_size=1.2", fc=fc, ec=ec, lw=0.8))
        ax.text(x + w / 2, y + h / 2, t, ha="center", va="center", fontsize=6.3, color="#191919", wrap=True)
    def arr(x1, y1, x2, y2):
        ax.annotate("", (x2, y2), (x1, y1), arrowprops=dict(arrowstyle="-|>", lw=0.7, color="#666666"))
    box(0.5, 23, 19, 10, "Training lines\n(genotyped and\nphenotyped); groups =\nfamilies/clusters/parents")
    box(1, 3, 17, 10, "Selection candidates\nfrom NEW groups\n(genotyped only)", ec="#f47230")
    box(24, 23, 22, 10, "K group-disjoint folds\n(hold out whole families)\nfit point model f₋ₖ\n(GBLUP, RKHS, LGBM, MLP)")
    box(51, 23, 21, 10, "Relatedness-aware score\nRᵢ = |yᵢ − f₋ₖ(xᵢ)| / σ₋ₖ(xᵢ)\nσ²₋ₖ(x) = PEV₋ₖ(x) + σ̂²ₑ\n(genomic BLUP theory)")
    box(78, 23, 21, 10, "Group-balanced\nweights wᵢ ∝ 1/n_g\n(two-layer hierarchical\nexchangeability)")
    box(51, 3, 48, 10, "CV+ interval for candidate x:\n[ q̂_α{ f₋ₖ₍ᵢ₎(x) − Rᵢ σ₋ₖ₍ᵢ₎(x) } ,  q̂₁₋α{ f₋ₖ₍ᵢ₎(x) + Rᵢ σ₋ₖ₍ᵢ₎(x) } ]\nwide for distant candidates, narrow for close relatives", ec="#008a17")
    arr(18, 28, 24, 28); arr(45, 28, 51, 28); arr(72, 28, 78, 28); arr(88.5, 23, 80, 13); arr(18, 8, 51, 8)
    ax.text(30, 15.5, "evaluation: coverage & width on held-out groups;\ncoverage by relatedness quintile", fontsize=6, color="#666666", ha="center")
    save(fig, "Figure1_workflow")


# ---------------------------------------------------------------- Figure 2: relatedness shift
def fig_relatedness_shift():
    fig, axs = plt.subplots(1, 5, figsize=(180 * MM, 42 * MM), sharey=False)
    for ax, ds in zip(axs, MAIN_DS):
        tr = {"SOY": "yield", "RICE": "Flowering_time_at_Arkansas", "WHEAT": "yield_E1", "MAIZEH": "grain_yield", "SIM": "testcross_yield"}[ds]
        for sc, col in (("rand", "#8c8c8c"), ("group", "#257de0")):
            f = os.path.join(RES, "points", f"{ds}__{tr}__GBLUP__{sc}.npz")
            if not os.path.exists(f):
                continue
            z = np.load(f, allow_pickle=True); v = z["r0__diag__rho_max"] if "r0__diag__rho_max" in z.files else z["r0__diag__rmax"]
            ax.hist(v, bins=30, density=True, histtype="stepfilled", alpha=0.45, color=col, label={"rand": "random CV", "group": "new groups"}[sc])
            ax.hist(v, bins=30, density=True, histtype="step", lw=0.8, color=col)
        ax.set_title(DSL[ds]); ax.set_xlabel("max relationship (corr.)\nto training set"); ax.grid(axis="y")
    axs[0].set_ylabel("density"); axs[0].legend(frameon=False, loc="upper left")
    save(fig, "Figure2_relatedness_shift")


# ---------------------------------------------------------------- Figure 3: coverage by scenario
def fig_coverage_main(d):
    sub = d[(d.tag == "") & d.dataset.isin(MAIN_DS) & (d.alpha == 0.1) & d.method.isin(BASE)]
    fig, axs = plt.subplots(2, 5, figsize=(180 * MM, 88 * MM), sharey="row")
    for j, ds in enumerate(MAIN_DS):
        for i, (sc, ttl) in enumerate((("rand", "random CV (exchangeable)"), ("group", "new groups (shift)"))):
            ax = axs[i, j]; s = sub[(sub.dataset == ds) & (sub.scenario == sc)]
            ax.axhspan(0.88, 0.92, color="#f2f2f2", lw=0); ax.axhline(0.9, color="#191919", lw=0.6, ls="--")
            for k, m in enumerate(BASE):
                v = s[s.method == m]["coverage_mean"].to_numpy()
                if len(v) == 0:
                    continue
                x = k + np.random.default_rng(k).uniform(-0.18, 0.18, len(v))
                ax.scatter(x, v, s=9, color=COL[m], marker=MARK[m], alpha=0.55, lw=0)
                ax.plot([k - 0.3, k + 0.3], [np.median(v)] * 2, color=COL[m], lw=1.6)
            ax.set_xticks(range(len(BASE))); ax.set_xticklabels([LABEL[m].replace(" (proposed)", "").replace(" (random folds)", "") for m in BASE], rotation=60, ha="right")
            if i == 0:
                ax.set_title(DSL[ds]); ax.set_xticklabels([])
            if j == 0:
                ax.set_ylabel(f"coverage, {ttl}")
            ax.grid(axis="y")
    fig.text(0.5, -0.02, "Each point = one trait × point predictor (mean of repeats); bar = median; dashed = nominal 0.90; band = ±0.02.", ha="center", fontsize=6, color="#666666")
    save(fig, "Figure3_coverage_by_scenario")


# ---------------------------------------------------------------- Figure 4: coverage vs relatedness quintile (GBLUP)
def fig_coverage_vs_relatedness():
    meths = ["GAUSS", "SCP", "CVplus", "CQR", "RACP"]
    fig, axs = plt.subplots(2, 5, figsize=(180 * MM, 80 * MM), sharey=True)
    tr = {"SOY": "yield", "RICE": "Flowering_time_at_Arkansas", "WHEAT": "yield_E1", "MAIZEH": "grain_yield", "SIM": "testcross_yield"}
    for i, sc in enumerate(("rand", "group")):
        for j, ds in enumerate(MAIN_DS):
            ax = axs[i, j]
            files = sorted(glob.glob(os.path.join(RES, "points", f"{ds}__*__GBLUP__{sc}.npz")))
            curves = {m: [] for m in meths}
            for f in files:
                z = np.load(f, allow_pickle=True); y = z["y"]
                reps = sorted({int(k.split("__")[0][1:]) for k in z.files if k.startswith("r") and "__" in k})
                for m in meths:
                    if f"r{reps[0]}__{m}__lo" not in z.files:
                        continue
                    for r in reps:
                        rm = z[f"r{r}__diag__rmax"]; q = np.quantile(rm, [0.2, 0.4, 0.6, 0.8]); b = np.digitize(rm, q)
                        cv = (y >= z[f"r{r}__{m}__lo"]) & (y <= z[f"r{r}__{m}__hi"])
                        curves[m].append([cv[b == k].mean() for k in range(5)])
            ax.axhline(0.9, color="#191919", lw=0.6, ls="--")
            for m in meths:
                if curves[m]:
                    c = np.mean(curves[m], 0)
                    ax.plot(range(1, 6), c, color=COL[m], marker=MARK[m], ms=3.2, lw=1.2, label=LABEL[m])
            ax.set_xticks(range(1, 6)); ax.grid(axis="y")
            if i == 0: ax.set_title(DSL[ds])
            if i == 1: ax.set_xlabel("relatedness quintile\n(1 = least related)")
            if j == 0: ax.set_ylabel({"rand": "coverage, random CV", "group": "coverage, new groups"}[sc])
    hl = {}
    for a in axs.flat:
        for h_, l_ in zip(*a.get_legend_handles_labels()): hl.setdefault(l_, h_)
    fig.legend(list(hl.values()), list(hl.keys()), loc="upper center", ncol=5, frameon=False, bbox_to_anchor=(0.5, 1.05))
    fig.text(0.5, -0.08, "GBLUP point predictor; curves averaged over all traits and repeats of each dataset.", ha="center", fontsize=6, color="#666666")
    save(fig, "Figure4_coverage_vs_relatedness")


# ---------------------------------------------------------------- Figure 5: efficiency (width & interval score)
def fig_width(d):
    sub = d[(d.tag == "") & d.dataset.isin(MAIN_DS) & (d.alpha == 0.1) & d.method.isin(BASE)]
    fig, axs = plt.subplots(1, 2, figsize=(180 * MM, 60 * MM))
    for ax, sc in zip(axs, ("rand", "group")):
        s = sub[sub.scenario == sc]
        for m in BASE:
            v = s[s.method == m]
            ax.scatter(v["width_mean"], v["coverage_mean"], s=10, color=COL[m], marker=MARK[m], alpha=0.6, lw=0, label=LABEL[m])
        ax.axhline(0.9, color="#191919", lw=0.6, ls="--"); ax.grid()
        ax.set_xlabel("mean interval width (phenotypic SD units)"); ax.set_ylabel("coverage")
        ax.set_title({"rand": "random CV", "group": "new groups"}[sc])
    axs[1].legend(frameon=False, loc="lower right", ncol=1)
    save(fig, "Figure5_width_vs_coverage")


# ---------------------------------------------------------------- Figure 6: ablation
def fig_ablation(d):
    meths = ["RACP", "A_noPEV", "A_noGroup", "A_noWeight", "A_relSD", "A_learnSD", "A_local", "CVplus"]
    sub = d[(d.tag == "") & d.dataset.isin(MAIN_DS) & (d.alpha == 0.1) & d.method.isin(meths) & (d.scenario == "group")]
    fig, axs = plt.subplots(1, 3, figsize=(180 * MM, 58 * MM))
    for ax, (met, lab) in zip(axs, (("cov_gap_mean", "|coverage − 0.90|"), ("lowrel_gap_mean", "|coverage − 0.90|, least-related 20%"), ("interval_score_mean", "interval score (SD units)"))):
        if met == "lowrel_gap_mean":
            sub = sub.assign(lowrel_gap_mean=(sub["cov_lowrel_mean"] - 0.9).abs())
        data = [sub[sub.method == m][met].dropna().to_numpy() for m in meths]
        bp = ax.boxplot(data, orientation="horizontal", widths=0.55, patch_artist=True, showfliers=False, medianprops=dict(color="#191919", lw=1))
        for patch, m in zip(bp["boxes"], meths):
            patch.set_facecolor(COL[m]); patch.set_alpha(0.55); patch.set_edgecolor(COL[m])
        ax.set_yticks(range(1, len(meths) + 1)); ax.set_yticklabels([LABEL[m] for m in meths] if ax is axs[0] else [])
        ax.set_xlabel(lab); ax.grid(axis="x"); ax.invert_yaxis()
    fig.suptitle("Ablation under new-group shift (all datasets, traits and predictors; lower is better)", fontsize=7, y=1.02)
    save(fig, "Figure6_ablation")


# ---------------------------------------------------------------- Figure 7: robustness / sensitivity
def fig_robustness(d):
    prim = {"SOY": "yield", "RICE": "Flowering_time_at_Arkansas", "WHEAT": "yield_E1", "MAIZEH": "grain_yield", "SIM": "testcross_yield"}
    rows = []
    for ds, tr in prim.items():
        base = d[(d.dataset == ds) & (d.trait == tr) & (d.predictor == "GBLUP") & (d.scenario == "group") & (d.alpha == 0.1)]
        for tag, lab in (("", "default"), ("__trainfrac0.5", "50% training groups"), ("__markers500", "500 markers"), ("__markers1000", "1,000 markers"),
                         ("__Kinner3", "K = 3 inner folds"), ("__Kinner10", "K = 10 inner folds")):
            s = base[base.tag == tag]
            for m in ("GAUSS", "CVplus", "RACP"):
                v = s[s.method == m]["coverage_mean"]
                if len(v): rows.append(dict(ds=ds, setting=lab, method=m, cov=float(v.iloc[0])))
        for k in (4, 16):
            s = d[(d.dataset == f"{ds}_k{k}") & (d.scenario == "group") & (d.alpha == 0.1) & (d.predictor == "GBLUP")]
            for m in ("GAUSS", "CVplus", "RACP"):
                v = s[s.method == m]["coverage_mean"]
                if len(v): rows.append(dict(ds=ds, setting=f"k = {k} clusters", method=m, cov=float(v.iloc[0])))
    r = pd.DataFrame(rows)
    if r.empty: return
    settings = list(dict.fromkeys(r.setting))
    fig, axs = plt.subplots(1, 5, figsize=(180 * MM, 55 * MM), sharey=True)
    for ax, ds in zip(axs, MAIN_DS):
        s = r[r.ds == ds]
        for j, m in enumerate(("GAUSS", "CVplus", "RACP")):
            v = s[s.method == m].set_index("setting").reindex(settings)["cov"]
            ax.scatter(v.values, np.arange(len(settings)) + (j - 1) * 0.22, color=COL[m], marker=MARK[m], s=12, label=LABEL[m])
        ax.axvline(0.9, color="#191919", lw=0.6, ls="--"); ax.set_title(DSL[ds]); ax.grid(axis="x"); ax.set_xlabel("coverage (new groups)")
        ax.set_yticks(range(len(settings))); ax.set_yticklabels(settings); ax.invert_yaxis()
    axs[-1].legend(frameon=False, loc="lower left", fontsize=5.5)
    save(fig, "Figure7_robustness")


# ---------------------------------------------------------------- Figure 8: decision analysis + efficiency
def fig_decision_efficiency():
    dec = os.path.join(RES, "decision", "decision_analysis.csv"); tim = os.path.join(RES, "efficiency", "timing.csv")
    if not (os.path.exists(dec) or os.path.exists(tim)): return
    fig, axs = plt.subplots(1, 3, figsize=(180 * MM, 55 * MM))
    if os.path.exists(dec):
        dd = pd.read_csv(dec); cols = {"RAND": "#f2a600", "GROUP": "#6a4ce2", "GROUP_PEV": "#257de0"}
        labs = {"RAND": "random calibration", "GROUP": "group calibration", "GROUP_PEV": "group calibration + PEV"}
        for ax, met, lab in ((axs[0], "fdr", "realised FDR (target 0.20)"), (axs[1], "power", "power")):
            g = dd.groupby(["scenario", "dataset", "method"])[met].mean().reset_index()
            for i, sc in enumerate(("rand", "group")):
                for j, m in enumerate(("RAND", "GROUP", "GROUP_PEV")):
                    v = g[(g.scenario == sc) & (g.method == m)][met].to_numpy()
                    x = i + (j - 1) * 0.25
                    ax.scatter(np.full(len(v), x) + np.random.default_rng(j).uniform(-0.05, 0.05, len(v)), v, color=cols[m], s=10, alpha=0.7, lw=0, label=labs[m] if i == 0 else None)
                    if len(v): ax.plot([x - 0.1, x + 0.1], [v.mean()] * 2, color=cols[m], lw=1.6)
            ax.set_xticks([0, 1]); ax.set_xticklabels(["random CV", "new groups"]); ax.set_ylabel(lab); ax.grid(axis="y")
            if met == "fdr": ax.axhline(0.2, color="#191919", lw=0.6, ls="--")
        axs[0].legend(frameon=False, fontsize=5.5, loc="upper left")
    if os.path.exists(tim):
        t = pd.read_csv(tim); g = t.groupby(["dataset", "predictor"])[["point_fit_s", "SCP_s", "CVplus_s", "RACP_s"]].mean().reset_index()
        for m, col, mk in (("SCP_s", COL["SCP"], MARK["SCP"]), ("CVplus_s", COL["CVplus"], MARK["CVplus"]), ("RACP_s", COL["RACP"], MARK["RACP"])):
            axs[2].scatter(g["point_fit_s"], g[m], color=col, marker=mk, s=12, label=LABEL[m[:-2]])
        lim = [g[["point_fit_s"]].min().min() * 0.8, g[["RACP_s"]].max().max() * 1.3]
        axs[2].plot(lim, lim, color="#8c8c8c", lw=0.5, ls=":"); axs[2].set_xscale("log"); axs[2].set_yscale("log")
        axs[2].set_xlabel("one point-model fit (s)"); axs[2].set_ylabel("interval method total (s)"); axs[2].legend(frameon=False, fontsize=5.5); axs[2].grid()
    save(fig, "Figure8_decision_efficiency")


# ---------------------------------------------------------------- Supplementary: per-group coverage & accuracy
def fig_group_coverage():
    meths = ["GAUSS", "CVplus", "RACP"]
    tr = {"SOY": "yield", "RICE": "Flowering_time_at_Arkansas", "WHEAT": "yield_E1", "MAIZEH": "grain_yield", "SIM": "testcross_yield"}
    fig, axs = plt.subplots(1, 5, figsize=(180 * MM, 50 * MM), sharey=True)
    for ax, ds in zip(axs, MAIN_DS):
        f = os.path.join(RES, "points", f"{ds}__{tr[ds]}__GBLUP__group.npz")
        if not os.path.exists(f): continue
        z = np.load(f, allow_pickle=True); y, g = z["y"], z["groups"]
        reps = sorted({int(k.split("__")[0][1:]) for k in z.files if k.startswith("r") and "__" in k})
        data = []
        for m in meths:
            cv = np.mean([(y >= z[f"r{r}__{m}__lo"]) & (y <= z[f"r{r}__{m}__hi"]) for r in reps], 0)
            data.append(pd.Series(cv).groupby(g).mean().to_numpy())
        bp = ax.boxplot(data, widths=0.55, patch_artist=True, showfliers=True, flierprops=dict(ms=2), medianprops=dict(color="#191919"))
        for p, m in zip(bp["boxes"], meths): p.set_facecolor(COL[m]); p.set_alpha(0.55)
        ax.axhline(0.9, color="#191919", lw=0.6, ls="--"); ax.set_xticks([1, 2, 3]); ax.set_xticklabels(["GBLUP-\nGaussian", "CV+", "RACP"])
        ax.set_title(DSL[ds]); ax.grid(axis="y")
    axs[0].set_ylabel("coverage within each held-out group")
    save(fig, "FigureS1_per_group_coverage")


def fig_accuracy(d):
    sub = d[(d.tag == "") & d.dataset.isin(MAIN_DS) & (d.alpha == 0.1) & (d.method == "RACP")]
    fig, axs = plt.subplots(1, 2, figsize=(180 * MM, 55 * MM), sharey=True)
    pc = {"GBLUP": "#257de0", "RKHS": "#f47230", "LGBM": "#00b894", "MLP": "#f2a600"}; pm = {"GBLUP": "o", "RKHS": "s", "LGBM": "^", "MLP": "D"}
    for ax, sc in zip(axs, ("rand", "group")):
        s = sub[sub.scenario == sc]
        for i, ds in enumerate(MAIN_DS):
            for j, p in enumerate(pc):
                v = s[(s.dataset == ds) & (s.predictor == p)]["r_point_mean"]
                ax.scatter(np.full(len(v), i + (j - 1.5) * 0.17), v, color=pc[p], marker=pm[p], s=10, label=p if i == 0 else None)
        ax.set_xticks(range(5)); ax.set_xticklabels([DSL[x] for x in MAIN_DS], rotation=30, ha="right"); ax.grid(axis="y")
        ax.set_title({"rand": "random CV", "group": "new groups"}[sc]); ax.set_ylabel("predictive ability (Pearson r)")
    axs[0].legend(frameon=False, fontsize=6)
    save(fig, "FigureS2_point_accuracy")


def main():
    fig_workflow()
    if not os.path.exists(os.path.join(RES, "config_means.csv")):
        return
    d = cm()
    for f in (fig_relatedness_shift, fig_coverage_vs_relatedness, fig_group_coverage, fig_decision_efficiency):
        try: f()
        except Exception as e: print("FAILED", f.__name__, e)
    for f in (fig_coverage_main, fig_width, fig_ablation, fig_robustness, fig_accuracy):
        try: f(d)
        except Exception as e: print("FAILED", f.__name__, e)


if __name__ == "__main__":
    main()
