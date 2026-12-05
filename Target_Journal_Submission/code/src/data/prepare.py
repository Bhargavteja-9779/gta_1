"""Prepare analysis-ready datasets (genotype matrix, trait phenotypes, group labels).

Output: data/processed/<ID>.npz with
  X       (n, p) float32 allele dosages 0/1/2 after QC and mean imputation
  Y       (n, t) float32 phenotypes (NaN = missing)
  traits  (t,) trait names
  groups  (n,) group label (family / genetic cluster / dent parent)
  ids     (n,) line identifiers
  tbv     (n,) true breeding values (SIM only)
QC (genotype-only, no phenotypes used): drop markers with missing rate > 0.2 or MAF < 0.05,
then impute missing dosages with the marker mean.
"""
import os, warnings, json
import numpy as np, pandas as pd
import rdata
from rdata.conversion import DEFAULT_CLASS_MAP
from sklearn.cluster import KMeans

warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__))
RAW = os.path.join(HERE, "..", "..", "data", "raw")
OUT = os.path.join(HERE, "..", "..", "data", "processed")


def _read(path):
    def fac(obj, attrs):
        try:
            return DEFAULT_CLASS_MAP["factor"](obj, attrs)
        except Exception:
            return np.asarray(obj)
    cm = dict(DEFAULT_CLASS_MAP); cm["factor"] = fac
    return rdata.conversion.convert(rdata.parser.parse_file(path), cm)


def qc(X, maf_min=0.05, miss_max=0.2):
    X = np.asarray(X, dtype=np.float32)
    miss = np.isnan(X).mean(0)
    p = np.nanmean(X, 0) / 2.0
    maf = np.minimum(p, 1 - p)
    keep = (miss <= miss_max) & (maf >= maf_min)
    X = X[:, keep]
    mu = np.nanmean(X, 0)
    idx = np.where(np.isnan(X))
    X[idx] = np.take(mu, idx[1])
    return X, int(keep.sum()), int(len(keep))


def genetic_clusters(X, k, seed=0, n_pc=10):
    Z = (X - X.mean(0)) / (X.std(0) + 1e-8)
    U, s, _ = np.linalg.svd(Z, full_matrices=False)
    pcs = U[:, :n_pc] * s[:n_pc]
    return KMeans(n_clusters=k, n_init=20, random_state=seed).fit_predict(pcs)


def prep_soy():
    d = _read(os.path.join(RAW, "SoyNAM", "data", "soynam.RData"))
    G = d["gen.raw"]; ids = np.asarray(G.coords[G.dims[0]].values).astype(str)
    line, chk = d["data.line"], d["data.check"]
    traits = ["yield", "height", "R8", "protein", "oil"]
    rows = {}
    for t in traits:
        # environment effect estimated from CHECK cultivars only (leak-free w.r.t. RIL phenotypes)
        ce = chk.groupby("environ", observed=True)[t].mean()
        env_eff = ce - ce.mean()
        sub = line[["strain", "environ", t]].dropna()
        sub = sub[sub.environ.isin(env_eff.dropna().index)]
        adj = sub[t].astype(float) - sub.environ.map(env_eff).astype(float)
        rows[t] = adj.groupby(sub.strain.astype(str)).mean()
    ph = pd.DataFrame(rows)
    fam = line.groupby(line.strain.astype(str))["family"].first().astype(str)
    common = [i for i in ids if i in ph.index and i in fam.index]
    pos = {i: k for k, i in enumerate(ids)}
    X, kept, tot = qc(np.asarray(G)[[pos[i] for i in common]])
    Y = ph.loc[common, traits].to_numpy(np.float32)
    return dict(X=X, Y=Y, traits=np.array(traits), groups=fam.loc[common].to_numpy(), ids=np.array(common)), (kept, tot)


def prep_wheat():
    d = _read(os.path.join(RAW, "BGLR", "data", "wheat.RData"))
    X = np.asarray(d["wheat.X"], dtype=np.float32) * 2.0  # DArT 0/1 presence -> 0/2 dosage scale (inbred lines)
    X, kept, tot = qc(X)
    Y = np.asarray(d["wheat.Y"], dtype=np.float32)
    ids = np.array([f"W{i+1}" for i in range(X.shape[0])])
    groups = genetic_clusters(X, k=8)
    return dict(X=X, Y=Y, traits=np.array(["yield_E1", "yield_E2", "yield_E3", "yield_E4"]), groups=groups.astype(str), ids=ids), (kept, tot)


def prep_rice():
    base = os.path.join(RAW, "rice44k", "RiceDiversity_44K_Genotypes_PLINK", "sativas413")
    fam = pd.read_csv(base + ".fam", sep=r"\s+", header=None)
    raw = pd.read_csv(base + ".ped", sep=r"\s+", header=None, dtype=str).iloc[:, 6:].to_numpy()
    a1, a2 = raw[:, 0::2], raw[:, 1::2]
    n, p = a1.shape
    X = np.full((n, p), np.nan, np.float32)
    for j in range(p):
        al = np.concatenate([a1[:, j], a2[:, j]]); al = al[al != "0"]
        if len(al) == 0:
            continue
        vals, cnt = np.unique(al, return_counts=True)
        minor = vals[np.argmin(cnt)] if len(vals) > 1 else None
        ok = (a1[:, j] != "0") & (a2[:, j] != "0")
        X[ok, j] = (a1[ok, j] == minor).astype(np.float32) + (a2[ok, j] == minor).astype(np.float32)
    ph = pd.read_csv(os.path.join(RAW, "RiceDiversity_44K_Phenotypes_34traits_PLINK.txt"), sep="\t")
    ph.columns = [c.strip() for c in ph.columns]
    traits = ["Flowering time at Arkansas", "Plant height", "Seed length", "Panicle length", "Amylose content"]
    ph = ph.set_index(ph["NSFTVID"].astype(str))
    iid = fam[1].astype(str).to_numpy()
    keep = np.array([i in ph.index for i in iid])
    X, kept, tot = qc(X[keep])
    iid = iid[keep]
    Y = ph.loc[iid, traits].apply(pd.to_numeric, errors="coerce").to_numpy(np.float32)
    groups = genetic_clusters(X, k=6)
    return dict(X=X, Y=Y, traits=np.array([t.replace(" ", "_") for t in traits]), groups=groups.astype(str), ids=iid), (kept, tot)


def prep_maizeh():
    d = _read(os.path.join(RAW, "sommer", "data", "DT_technow.RData"))
    Md, Mf, dt = d["Md_technow"], d["Mf_technow"], d["DT_technow"]
    dn = list(np.asarray(Md.coords[Md.dims[0]].values).astype(str)); fn = list(np.asarray(Mf.coords[Mf.dims[0]].values).astype(str))
    Md, Mf = np.asarray(Md, np.float32), np.asarray(Mf, np.float32)
    di = [dn.index(str(x)) for x in dt.dent.astype(str)]; fi = [fn.index(str(x)) for x in dt.flint.astype(str)]
    X = Md[di] + Mf[fi]  # hybrid dosage = dent gamete + flint gamete (inbred parents coded 0/1)
    X, kept, tot = qc(X)
    Y = dt[["GY", "GM"]].to_numpy(np.float32)
    return dict(X=X, Y=Y, traits=np.array(["grain_yield", "grain_moisture"]), groups=dt.dent.astype(str).to_numpy(), ids=dt.hy.astype(str).to_numpy(),
                flint=dt.flint.astype(str).to_numpy()), (kept, tot)


def prep_sim():
    m = _read(os.path.join(RAW, "synbreedData", "data", "maize.RData"))["maize"]
    G = m["geno"]; ids = np.asarray(G.coords[G.dims[0]].values).astype(str)
    cov = m["covar"].set_index("id")
    P = m["pheno"]; pid = list(np.asarray(P.coords[P.dims[0]].values).astype(str)); pv = np.asarray(P)[:, 0, 0]
    pmap = dict(zip(pid, pv))
    X, kept, tot = qc(np.asarray(G, np.float32) * 2.0)  # DH lines coded 0/1 -> 0/2
    Y = np.array([[pmap[i]] for i in ids], np.float32)
    return dict(X=X, Y=Y, traits=np.array(["testcross_yield"]), groups=cov.loc[ids, "family"].astype(str).to_numpy(), ids=ids,
                tbv=cov.loc[ids, "tbv"].to_numpy(np.float32)), (kept, tot)


def prep_soy_sub(per_family=60, seed=0):
    d, qcinfo = prep_soy()
    rng = np.random.default_rng(seed)
    keep = np.sort(np.concatenate([rng.choice(np.where(d["groups"] == f)[0], per_family, replace=False) for f in np.unique(d["groups"])]))
    n = len(d["ids"])
    return {k: (v[keep] if len(v) == n else v) for k, v in d.items()}, qcinfo


PREP = {"SOY": prep_soy_sub, "SOYFULL": prep_soy, "RICE": prep_rice, "WHEAT": prep_wheat, "MAIZEH": prep_maizeh, "SIM": prep_sim}


def prep_regroup(base, k):
    d = load(base)
    d = dict(d); d["groups"] = genetic_clusters(d["X"], k=k).astype(str)
    return d, (d["X"].shape[1], d["X"].shape[1])


for _b in ("RICE", "WHEAT"):
    for _k in (4, 16):
        PREP[f"{_b}_k{_k}"] = (lambda b=_b, k=_k: prep_regroup(b, k))


def load(name):
    p = os.path.join(OUT, f"{name}.npz")
    if not os.path.exists(p):
        main([name])
    z = np.load(p, allow_pickle=True)
    return {k: z[k] for k in z.files}


def main(names=None):
    os.makedirs(OUT, exist_ok=True)
    summary = {}
    for name in names or PREP:
        d, (kept, tot) = PREP[name]()
        np.savez_compressed(os.path.join(OUT, f"{name}.npz"), **d)
        n, p = d["X"].shape
        summary[name] = dict(n=n, markers_after_qc=p, markers_before_qc=tot, n_groups=int(len(np.unique(d["groups"]))),
                             group_size_min=int(pd.Series(d["groups"]).value_counts().min()), group_size_max=int(pd.Series(d["groups"]).value_counts().max()),
                             traits={str(t): int(np.isfinite(d["Y"][:, j]).sum()) for j, t in enumerate(d["traits"])})
        print(name, summary[name], flush=True)
    sp = os.path.join(OUT, "dataset_summary.json")
    old = json.load(open(sp)) if os.path.exists(sp) else {}
    old.update(summary); json.dump(old, open(sp, "w"), indent=1)


if __name__ == "__main__":
    import sys
    main(sys.argv[1:] or None)
