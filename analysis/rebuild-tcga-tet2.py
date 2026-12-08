# NOTE (repo adaptation, 2026-12-08): path constants adapted from muse-5
# absolute paths (/data/home/icksh-p1/...) to repo-relative paths.
# Logic unchanged. Original muse-5 SHA256: 32a3d076faecbc708b6da6ddc58e4ccb4c841ecd87adca2a77e028a8c57ba772
# Rebuild TCGA-LAML cBioPortal mutation flags WITH TET2 (2026-12-08).
# Root cause of the original TET2 = 0: scripts/01d-cbioportal.py used
# entrezGeneId 54739 for TET2, but 54739 is XAF1 (cBioPortal /api/genes/54739).
# TET2 is entrezGeneId 54790 (cBioPortal /api/genes/54790). XAF1 has no
# mutation records in laml_tcga_pan_can_atlas_2018, so the fetch returned [].
# This script builds the rebuilt CSV from the per-gene GET JSONs already
# fetched live 2026-12-08 into raw-json/ (14 genes byte-identical to the
# 20 Nov 2026 originals; TET2 fetched with corrected id 54790), using the
# same flag logic as 01d-cbioportal.py (sampleId[:12], 1 if mutated else 0).
# It does NOT touch the original files. It verifies the result against the
# independent POST /mutations/fetch full-profile file (7,047 records).
import json, glob, os, hashlib
import pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__))
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
JSON_DIR = ROOT / "data" / "processed" / "tet2-rebuild-20261208" / "raw-json"
FULLPROFILE = ROOT / "data" / "processed" / "tet2-rebuild-20261208" / "cbioportal-mut-fullprofile-20261208.json"
OUT_CSV = ROOT / "out" / "tet2-rebuild" / "tcga-mutations-cbioportal-tet2.csv"
GENES = {"NPM1": 4869, "FLT3": 2322, "TP53": 7157, "DNMT3A": 1788, "IDH1": 3417,
         "IDH2": 3418, "TET2": 54790, "KRAS": 3845, "NRAS": 4893, "PTPN11": 5781,
         "ASXL1": 171023, "RUNX1": 861, "SRSF2": 6427, "CEBPA": 1050, "KMT2A": 4297}
ORDER = ["NPM1","FLT3","TP53","DNMT3A","IDH1","IDH2","TET2","KRAS","NRAS",
         "PTPN11","ASXL1","RUNX1","SRSF2","CEBPA","KMT2A"]
def load_gene(gene):
    # TET2 corrected file is cbioportal-mut-TET2-54790.json; others standard names
    p = os.path.join(str(JSON_DIR), "cbioportal-mut-%s-54790.json" % gene) \
        if gene == "TET2" else os.path.join(str(JSON_DIR), "cbioportal-mut-%s.json" % gene)
    d = json.load(open(p))
    assert all(x["entrezGeneId"] == GENES[gene] for x in d), "entrez mismatch %s" % gene
    return set(x["sampleId"][:12] for x in d), len(d)
flags, counts = {}, {}
for g in ORDER:
    flags[g], counts[g] = load_gene(g)
    print("%s: %d records, %d cases" % (g, counts[g], len(flags[g])))
allcases = sorted(set().union(*flags.values()))
rows = []
for c in allcases:
    r = {"case": c}
    for g in ORDER:
        r[g] = 1 if c in flags[g] else 0
    rows.append(r)
out = pd.DataFrame(rows, columns=["case"] + ORDER)
OUT_CSV.parent.mkdir(parents=True, exist_ok=True)
out.to_csv(OUT_CSV, index=False)
print("rebuilt cases: %d" % len(out))
# verification vs POST full-profile fetch
full = json.load(open(FULLPROFILE))
assert len(full) == 7047, len(full)
EZ = {v: k for k, v in GENES.items()}
post = {}
for g in ORDER:
    post[g] = set(x["sampleId"][:12] for x in full if x["entrezGeneId"] == GENES[g])
bad = [g for g in ORDER if post[g] != flags[g]]
print("POST cross-check mismatches:", bad)
assert not bad, bad
u15 = set().union(*post.values())
u14 = set().union(*[v for k, v in post.items() if k != "TET2"])
print("union15=%d union14=%d TET2-only=%s" % (len(u15), len(u14), sorted(post["TET2"] - u14)))
assert len(u15) == len(out) == 156 and len(u14) == 151
# subset A vs tcga-os.csv (read-only)
osf = pd.read_csv(ROOT / "data" / "processed" / "tcga-os.csv")
m = out.merge(osf, on="case", how="left")
sub = m[m["os_months"].notna() & m["os_status"].notna()]
cox = sub[sub["os_months"] > 0]
def deaths(df):
    return int(df["os_status"].astype(str).str.startswith("1").sum())
print("subsetA n=%d deaths=%d RUNX1=%d ASXL1=%d either=%d double=%d" % (
    len(sub), deaths(sub), int(sub["RUNX1"].sum()), int(sub["ASXL1"].sum()),
    int(((sub["RUNX1"] == 1) | (sub["ASXL1"] == 1)).sum()),
    int(((sub["RUNX1"] == 1) & (sub["ASXL1"] == 1)).sum())))
print("Cox-effective n=%d deaths=%d RUNX1=%d ASXL1=%d either=%d double=%d wt=%d" % (
    len(cox), deaths(cox), int(cox["RUNX1"].sum()), int(cox["ASXL1"].sum()),
    int(((cox["RUNX1"] == 1) | (cox["ASXL1"] == 1)).sum()),
    int(((cox["RUNX1"] == 1) & (cox["ASXL1"] == 1)).sum()),
    int(((cox["RUNX1"] == 0) & (cox["ASXL1"] == 0)).sum())))
print("TET2-only 5 OS rows:")
print(m[m["case"].isin(sorted(post["TET2"] - u14))][["case","TET2","RUNX1","ASXL1","os_months","os_status"]].to_string(index=False))
print("TET2 in subsetA:", int(sub["TET2"].sum()), "TET2 in Cox-effective:", int(cox["TET2"].sum()))
print("REBUILD DONE")
