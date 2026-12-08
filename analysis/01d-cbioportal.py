# NOTE (repo adaptation, 2026-12-08): path constants adapted from muse-5
# absolute paths (/data/home/icksh-p1/...) to repo-relative paths.
# Logic unchanged. Original muse-5 SHA256: 32bfa052ef0035b9b222f6270742d4839bcc1f696979ece811dc3a14b8d23a55
import json, subprocess, os, pandas as pd
from datetime import datetime, timezone, timedelta
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
BASE = str(ROOT / "data")
LOG = str(ROOT / "out" / "logs" / "stage1d.log")
TCGA_JSON_DIR = str(ROOT / "out" / "cbioportal")
os.makedirs(os.path.dirname(LOG), exist_ok=True)
os.makedirs(TCGA_JSON_DIR, exist_ok=True)
WIB = timezone(timedelta(hours=7))
def log(msg):
    line = "[" + datetime.now(WIB).strftime('%H:%M:%S') + "] " + msg
    print(line, flush=True)
    with open(LOG, "a") as f: f.write(line + "\n")
GENES = {"NPM1": 4869, "FLT3": 2322, "TP53": 7157, "DNMT3A": 1788, "IDH1": 3417, "IDH2": 3418, "TET2": 54739, "KRAS": 3845, "NRAS": 4893, "PTPN11": 5781, "ASXL1": 171023, "RUNX1": 861, "SRSF2": 6427, "CEBPA": 1050, "KMT2A": 4297}
flags = {}
for gene, entrez in GENES.items():
    url = ("https://www.cbioportal.org/api/molecular-profiles/laml_tcga_pan_can_atlas_2018_mutations/mutations"
           "?projection=SUMMARY&pageSize=1000&pageNumber=0&sampleListId=laml_tcga_pan_can_atlas_2018_all&entrezGeneId=" + str(entrez))
    dest = TCGA_JSON_DIR + "/cbioportal-mut-" + gene + ".json"
    r = subprocess.run(["curl", "-s", "--max-time", "60", "-o", dest, "-w", "%{http_code}", url], capture_output=True, text=True)
    try:
        d = json.load(open(dest))
        samples = set(x["sampleId"][:12] for x in d)
        flags[gene] = samples
        log("%s: %d records, %d cases" % (gene, len(d), len(samples)))
    except Exception as e:
        log("%s FAILED http %s err %s" % (gene, r.stdout.strip(), str(e)))
allcases = sorted(set().union(*flags.values())) if flags else []
rows = []
for c in allcases:
    r = {"case": c}
    for g in GENES: r[g] = 1 if c in flags.get(g, set()) else 0
    rows.append(r)
pd.DataFrame(rows).to_csv(TCGA_JSON_DIR + "/tcga-mutations-cbioportal.csv", index=False)
log("tcga-mutations-cbioportal.csv cases: %d" % len(rows))
# molecular profiles (find SV profile)
r = subprocess.run(["curl", "-s", "--max-time", "60", "https://www.cbioportal.org/api/studies/laml_tcga_pan_can_atlas_2018/molecular-profiles"], capture_output=True, text=True)
try:
    profs = json.loads(r.stdout)
    for p in profs:
        log("profile: %s | %s | %s" % (p.get("molecularProfileId"), p.get("molecularAlterationType"), p.get("datatype")))
    svp = [p["molecularProfileId"] for p in profs if p.get("molecularAlterationType") == "STRUCTURAL_VARIANT"]
    if svp:
        url = ("https://www.cbioportal.org/api/structural-variants?molecularProfileId=" + svp[0] +
               "&sampleListId=laml_tcga_pan_can_atlas_2018_all&projection=SUMMARY&pageSize=1000&pageNumber=0")
        dest = TCGA_JSON_DIR + "/cbioportal-sv.json"
        r2 = subprocess.run(["curl", "-s", "--max-time", "120", "-o", dest, "-w", "%{http_code}", url], capture_output=True, text=True)
        log("SV fetch http %s" % r2.stdout.strip())
        d = json.load(open(dest))
        log("SV records: %d" % len(d))
        kmt = [x for x in d if "KMT2A" in str(x.get("site1Gene", "")) or "KMT2A" in str(x.get("site2Gene", "")) or "MLL" in str(x.get("site1Gene", "")) or "MLL" in str(x.get("site2Gene", ""))]
        log("KMT2A SV records: %d; cases: %d" % (len(kmt), len(set(x.get("sampleId", "")[:12] for x in kmt))))
        with open(TCGA_JSON_DIR + "/tcga-kmt2a-sv.json", "w") as f: json.dump(kmt, f, indent=1)
except Exception as e:
    log("profiles/SV FAILED: %s" % str(e))
# alias mapping for gene subsets
ALIASES_TCGA = {"GPR56": "ADGRG1", "KIAA0125": "FAM30A", "NGFRAP1": "BEX3"}
ALIASES_BEAT = {"SMIM24": "C19orf44"}
tpm_path = BASE + "/processed/tcga-tpm.csv.gz"
if os.path.exists(tpm_path):
    t = pd.read_csv(BASE + "/processed/tcga-genes-subset.csv", index_col=0)
    tpm = pd.read_csv(tpm_path, index_col=0, usecols=[0, 1])
    for canon, alias in ALIASES_TCGA.items():
        if canon not in t.index and alias in tpm.index:
            pass
else:
    log("SKIP alias TCGA: tcga-tpm.csv.gz tidak ada di repo (file 18,8 MB dikeluarkan; langkah ini tidak memberi angka naskah)")
# simpler: rebuild subsets from the full matrices with alias resolution
def build_subset(full_path, aliases, out_path, index_is_gene=True):
    df = pd.read_csv(full_path, index_col=0)
    want = ["HOXA9","MEIS1","PBX3","CDK6","MEF2C","FLT3","JMJD1C","SENP6","LAMP5","BCL2","HOXA10","REEP3","ITGAM","LYZ","CD14","MEN1","KMT2A","NPM1","MYC","MYB","HOXA6","CD34","MEOX1","DNMT3B","ZBTB46","NYNRIN","ARHGAP22","LAPTM4B","MMRN1","DPYSL3","KIAA0125","CPXM1","SOCS2","SMIM24","EMP1","NGFRAP1","AKR1C3","GPR56"]
    rows = {}
    for g in want:
        src = aliases.get(g, g)
        if src in df.index:
            rows[g] = df.loc[src]
    sub = pd.DataFrame(rows).T
    sub.to_csv(out_path)
    log("%s: %d of %d genes" % (out_path, len(sub), len(want)))
    return sub
if os.path.exists(tpm_path):
    build_subset(tpm_path, ALIASES_TCGA, TCGA_JSON_DIR + "/tcga-genes-subset.csv")
else:
    log("SKIP rebuild subset TCGA: tcga-tpm.csv.gz tidak ada di repo")
# BeatAML full matrix is 281MB; read only needed rows via display_label chunking again with alias
keep_src = set([ALIASES_BEAT.get(g, g) for g in ["HOXA9","MEIS1","PBX3","CDK6","MEF2C","FLT3","JMJD1C","SENP6","LAMP5","BCL2","HOXA10","REEP3","ITGAM","LYZ","CD14","MEN1","KMT2A","NPM1","MYC","MYB","HOXA6","CD34","MEOX1","DNMT3B","ZBTB46","NYNRIN","ARHGAP22","LAPTM4B","MMRN1","DPYSL3","KIAA0125","CPXM1","SOCS2","SMIM24","EMP1","NGFRAP1","AKR1C3","GPR56"]])
exp_path = BASE + "/raw/beataml/beataml_waves1to4_norm_exp_dbgap.txt"
if os.path.exists(exp_path):
    chunks = pd.read_csv(exp_path, sep="\t", usecols=lambda c: c in ("display_label",) or c.startswith("BA"), chunksize=2000)
    out = []
    for ch in chunks:
        hit = ch[ch["display_label"].isin(keep_src)]
        if len(hit): out.append(hit)
    beat = pd.concat(out) if out else pd.DataFrame()
    if len(beat):
        inv = {v: k for k, v in ALIASES_BEAT.items()}
        beat["display_label"] = beat["display_label"].replace(inv)
        beat = beat.set_index("display_label")
        beat.to_csv(TCGA_JSON_DIR + "/beataml-genes-subset.csv")
        log("beataml-genes-subset.csv: %d genes x %d samples" % beat.shape)
else:
    log("SKIP subset BeatAML: norm_exp tidak ada di repo (file 281 MB dikeluarkan; langkah ini tidak memberi angka naskah)")
log("STAGE1D DONE")
