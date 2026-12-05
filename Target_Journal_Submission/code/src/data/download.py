"""Download the public raw datasets used in the study and verify SHA-256 checksums.

Sources (all public):
- SoyNAM 1.6.2 (CRAN): soybean nested association mapping (Xavier et al. 2016)
- BGLR 1.1.4 (CRAN): CIMMYT wheat 599 lines (Crossa et al. 2010)
- sommer 4.3.7 (CRAN archive): DT_technow maize hybrids (Technow et al. 2014)
- synbreedData 1.5 (CRAN archive): simulated maize DH families with true breeding values
- Rice Diversity Panel 44K (Zhao et al. 2011): https://www.ricediversity.org/data/sets/44kgwas/
"""
import hashlib, os, tarfile, urllib.request, zipfile, sys

RAW = os.path.join(os.path.dirname(__file__), "..", "..", "data", "raw")
SOURCES = {
    "SoyNAM_1.6.2.tar.gz": "https://cran.r-project.org/src/contrib/Archive/SoyNAM/SoyNAM_1.6.2.tar.gz",
    "BGLR_1.1.4.tar.gz": "https://cran.r-project.org/src/contrib/Archive/BGLR/BGLR_1.1.4.tar.gz",
    "sommer_4.3.7.tar.gz": "https://cran.r-project.org/src/contrib/Archive/sommer/sommer_4.3.7.tar.gz",
    "synbreedData_1.5.tar.gz": "https://cran.r-project.org/src/contrib/Archive/synbreedData/synbreedData_1.5.tar.gz",
    "RiceDiversity.44K.MSU6.Genotypes_PLINK.zip": "https://www.ricediversity.org/data/sets/44kgwas/RiceDiversity.44K.MSU6.Genotypes_PLINK.zip",
    "RiceDiversity_44K_Phenotypes_34traits_PLINK.txt": "https://www.ricediversity.org/data/sets/44kgwas/RiceDiversity_44K_Phenotypes_34traits_PLINK.txt",
}
# CRAN current-version fallbacks (packages whose latest version is not in Archive)
FALLBACK = {
    "SoyNAM_1.6.2.tar.gz": "https://cran.r-project.org/src/contrib/SoyNAM_1.6.2.tar.gz",
    "BGLR_1.1.4.tar.gz": "https://cran.r-project.org/src/contrib/BGLR_1.1.4.tar.gz",
}
CHECKSUMS_FILE = os.path.join(os.path.dirname(__file__), "checksums.sha256")


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def fetch(name, url):
    dest = os.path.join(RAW, name)
    if os.path.exists(dest):
        return dest
    for u in [url, FALLBACK.get(name)]:
        if not u:
            continue
        try:
            urllib.request.urlretrieve(u, dest)
            return dest
        except Exception as e:  # try fallback
            print(f"  failed {u}: {e}")
    raise RuntimeError(f"could not download {name}")


def main(record=False):
    os.makedirs(RAW, exist_ok=True)
    known = {}
    if os.path.exists(CHECKSUMS_FILE):
        for line in open(CHECKSUMS_FILE):
            h, n = line.split()
            known[n] = h
    out = []
    for name, url in SOURCES.items():
        p = fetch(name, url)
        h = sha256(p)
        out.append(f"{h}  {name}")
        if name in known and known[name] != h:
            raise RuntimeError(f"checksum mismatch for {name}")
        print(f"ok {name} {h[:12]}")
        if name.endswith(".tar.gz"):
            with tarfile.open(p) as t:
                t.extractall(RAW, filter="data")
        elif name.endswith(".zip"):
            with zipfile.ZipFile(p) as z:
                z.extractall(os.path.join(RAW, "rice44k"))
    if record:
        open(CHECKSUMS_FILE, "w").write("\n".join(out) + "\n")


if __name__ == "__main__":
    main(record="--record" in sys.argv)
