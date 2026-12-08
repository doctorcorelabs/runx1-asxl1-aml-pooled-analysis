#!/usr/bin/env python3
"""G3-COX TET2-REBUILD driver (2026-12-08).

Menambal scripts/week2/g3-cox-repl.py (run pengganti D-21/D-23/D-28, sudah
memuat semua perbaikan) menjadi g3-cox-repl-tet2.py lalu menjalankannya.
TIDAK mengubah g3-cox-repl.py maupun file asli 151-kasus.
Perubahan HANYA:
  1. OUT baru: .../data/icksh-gates/week2/g3-repl-tet2-20261208/
  2. Input mutasi TCGA: berkas rebuild 156-kasus DENGAN TET2
     (data/processed/tet2-rebuild-20261208/tcga-mutations-cbioportal-tet2.csv).
     Semua input kohort lain dan semua parameter/model SAMA.
  3. Ekspektasi cek hitungan TCGA-A: 129/90 -> 134/92 (r 17, a 6, dbl 3,
     eth 20, wt 109 -> 114; r_deaths 13, eth_deaths 15 tetap karena 5 kasus
     baru semuanya wild-type RUNX1/ASXL1).
  4. String ringkasan deviasi: pooled RUNX1 subjek 2401/1452 -> 2406/1454,
     baris 2437/1473 -> 2442/1475.
  5. Penanda log TET2-REBUILD.
Penyebab TET2 = 0 yang diperbaiki rebuild: 01d-cbioportal.py memakai
entrezGeneId 54739 untuk TET2, padahal 54739 = XAF1; TET2 = 54790.
"""
import os
import re
import subprocess
import sys

SRC = "/data/home/icksh-p1/scripts/week2/g3-cox-repl.py"
DST = "/data/home/icksh-p1/scripts/week2/g3-cox-repl-tet2.py"
NEW_OUT = "/data/home/icksh-p1/data/icksh-gates/week2/g3-repl-tet2-20261208/"
NEW_MUT = "/data/home/icksh-p1/data/processed/tet2-rebuild-20261208/tcga-mutations-cbioportal-tet2.csv"

src = open(SRC).read()
print("SRC bytes:", len(src), flush=True)

def rep(pat, new, label):
    global src
    src2, n = re.subn(pat, new, src, flags=re.DOTALL)
    assert n == 1, "%s: replacements=%d (harus 1)" % (label, n)
    src = src2
    print("OK", label, flush=True)

rep(r'OUT = "/data/home/icksh-p1/data/icksh-gates/week2/g3-repl/"',
    'OUT = "%s"' % NEW_OUT, "out-dir g3-repl-tet2-20261208")

rep(r'log\("G3-COX-REPLACEMENT D-21 ANY-ROW \+ D-23 overallSurvival\(hari\) \+ D-28 TCGA os_months 0,0 dikeluarkan \+ ph_test robust"\)',
    'log("G3-COX-REPLACEMENT D-21 ANY-ROW + D-23 overallSurvival(hari) + D-28 TCGA os_months 0,0 dikeluarkan + ph_test robust + TET2-REBUILD 2026-12-08 (entrez 54790; subset A 145/102; Cox 134/92)")',
    "penanda log TET2")

rep(r'mut = pd\.read_csv\(BASE \+ "tcga-mutations-cbioportal\.csv"\)',
    'mut = pd.read_csv("%s")  # TET2-REBUILD 2026-12-08: 156 kasus, TET2 entrez 54790' % NEW_MUT,
    "input mutasi TCGA rebuild-156")

rep(r'"TCGA-A": dict\(n=129, ev=90, r=17, a=6, dbl=3, eth=20, wt=109\)',
    '"TCGA-A": dict(n=134, ev=92, r=17, a=6, dbl=3, eth=20, wt=114)',
    "ekspektasi TCGA 134/92")

rep(r'assert _chk_tc == \{"n": 129, "E": 90, "r": 17, "a": 6, "dbl": 3, "eth": 20, "wt": 109,\s*"r_deaths": 13, "eth_deaths": 15\}, "Hitungan TCGA pasca-D-28 TIDAK COCOK 129/90"',
    'assert _chk_tc == {"n": 134, "E": 92, "r": 17, "a": 6, "dbl": 3, "eth": 20, "wt": 114,\n                   "r_deaths": 13, "eth_deaths": 15}, "Hitungan TCGA pasca-D-28 TIDAK COCOK 134/92"',
    "REPL-CHECK TCGA 134/92")

rep(r'D-28 TCGA os_months 0,0 dikeluarkan dari semua Cox \(n 129/E 90; pooled RUNX1 subjek 2401/1452, baris 2437/1473\)',
    'D-28 TCGA os_months 0,0 dikeluarkan dari semua Cox (n 134/E 92; pooled RUNX1 subjek 2406/1454, baris 2442/1475)',
    "string ringkasan deviasi")

open(DST, "w").write(src)
print("WROTE", DST, "bytes:", len(src), flush=True)
os.makedirs(NEW_OUT, exist_ok=True)
r = subprocess.run([sys.executable, DST])
print("RC", r.returncode, flush=True)
sys.exit(r.returncode)
