"""Reproduce every experiment, statistic, table and figure.

    python run_all.py --mode quick     # ~10 min pipeline check (2 datasets, 2 predictors, 2 repeats)
    python run_all.py --mode full      # complete study (several CPU-hours; resumable)
    python run_all.py --mode analyse   # statistics, tables and figures from existing results only

Finished configurations are skipped (results/metrics/<cfg>.csv exists), so an interrupted run resumes.
"""
import os, sys, argparse, time, subprocess
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1"); os.environ.setdefault("MKL_NUM_THREADS", "1")
from multiprocessing import Pool

ROOT = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, ROOT)

TRAITS = {
    "SOY": ["yield", "height", "R8", "protein", "oil"],
    "RICE": ["Flowering_time_at_Arkansas", "Plant_height", "Seed_length", "Panicle_length", "Amylose_content"],
    "WHEAT": ["yield_E1", "yield_E2", "yield_E3", "yield_E4"],
    "MAIZEH": ["grain_yield", "grain_moisture"],
    "SIM": ["testcross_yield"],
}
PRIMARY = {"SOY": "yield", "RICE": "Flowering_time_at_Arkansas", "WHEAT": "yield_E1", "MAIZEH": "grain_yield", "SIM": "testcross_yield"}
REPEATS = {"GBLUP": 10, "RKHS": 10, "LGBM": 5, "MLP": 5}
COST = {"SOY": 6, "SOYFULL": 40, "MAIZEH": 3, "RICE": 1, "WHEAT": 1, "SIM": 2}


def tasks_full():
    T = []
    for ds, traits in TRAITS.items():
        for tr in traits:
            for pr, R in REPEATS.items():
                for sc in ("group", "rand"):
                    T.append(dict(dataset=ds, trait=tr, predictor=pr, scenario=sc, repeats=list(range(R))))
    for tr in ("yield", "R8"):
        for sc in ("group", "rand"):
            T.append(dict(dataset="SOYFULL", trait=tr, predictor="GBLUP", scenario=sc, repeats=[0, 1, 2]))
    for ds, tr in PRIMARY.items():
        T.append(dict(dataset=ds, trait=tr, predictor="GBLUP", scenario="group", repeats=list(range(10)), train_frac=0.5, tag="__trainfrac0.5"))
        for nm in (500, 1000):
            T.append(dict(dataset=ds, trait=tr, predictor="GBLUP", scenario="group", repeats=list(range(10)), subset_markers=nm, tag=f"__markers{nm}"))
        for Ki in (3, 10):
            T.append(dict(dataset=ds, trait=tr, predictor="GBLUP", scenario="group", repeats=list(range(10)), K_inner=Ki, tag=f"__Kinner{Ki}"))
    for ds in ("RICE", "WHEAT"):
        for k in (4, 16):
            T.append(dict(dataset=f"{ds}_k{k}", trait=PRIMARY[ds], predictor="GBLUP", scenario="group", repeats=list(range(10)), tag=""))
    return T


def tasks_quick():
    T = []
    for ds, tr in (("SIM", "testcross_yield"), ("WHEAT", "yield_E1")):
        for pr in ("GBLUP", "LGBM"):
            for sc in ("group", "rand"):
                T.append(dict(dataset=ds, trait=tr, predictor=pr, scenario=sc, repeats=[0, 1]))
    return T


def cfg_name(t):
    return f"{t['dataset']}__{t['trait']}__{t['predictor']}__{t['scenario']}{t.get('tag', '')}"


def _run(t):
    from experiments.run_config import run, RES
    out = os.path.join(RES, "metrics", cfg_name(t) + ".csv")
    if os.path.exists(out):
        return cfg_name(t), "skipped"
    t0 = time.time()
    kw = {k: v for k, v in t.items() if k not in ("dataset", "trait", "predictor", "scenario")}
    try:
        run(t["dataset"], t["trait"], t["predictor"], t["scenario"], **kw)
    except Exception as e:
        import traceback; traceback.print_exc()
        return cfg_name(t), f"FAILED {e!r}"
    return cfg_name(t), f"done {time.time()-t0:.0f}s"


def analyse():
    for script in ("src/statistics/analysis.py", "src/visualization/figures.py", "src/evaluation/tables.py"):
        if os.path.exists(os.path.join(ROOT, script)):
            print(">>", script, flush=True)
            subprocess.run([sys.executable, os.path.join(ROOT, script)], check=True, cwd=ROOT)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=["quick", "full", "analyse"], default="quick")
    ap.add_argument("--jobs", type=int, default=4)
    a = ap.parse_args()
    if a.mode == "quick":
        os.environ["GS_RESULTS"] = os.path.join(ROOT, "..", "results_quick")
    if a.mode != "analyse":
        from src.data.download import main as download
        download()
        T = tasks_quick() if a.mode == "quick" else tasks_full()
        # main grid first (most expensive first for load balance), robustness next, full-SOY check last
        T.sort(key=lambda t: (t["dataset"] == "SOYFULL", bool(t.get("tag")) or "_k" in t["dataset"],
                              -COST.get(t["dataset"].split("_k")[0], 1) * len(t["repeats"])))
        print(f"{len(T)} configurations", flush=True)
        with Pool(a.jobs) as pool:
            for name, status in pool.imap_unordered(_run, T):
                print(f"== {name}: {status}", flush=True)
    analyse()
