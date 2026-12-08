#!/usr/bin/env bash
# Re-run the full G3 pipeline from the frozen inputs in data/processed/.
# Run from the repo root: bash reproducibility/run-all.sh
# Re-run outputs go to out/ (git-ignored); frozen evidence in data/processed/ is never overwritten.
# Steps that need the raw downloads fail closed with a pointer to scripts/download/.
# The 01d live-fetch step needs internet; if it fails, the pipeline continues because
# its outputs are cross-checks only (the frozen 151-case file is the input of record).
# 0 em dash.
set -euo pipefail
cd "$(dirname "$0")/.."

if [ "${1:-}" = "--check-only" ]; then
  python3 reproducibility/check_env.py
  exit $?
fi

command -v python3 >/dev/null || { echo "FAIL: python3 not found"; exit 1; }
command -v Rscript >/dev/null || { echo "FAIL: Rscript not found (R 4.5.0, survival 3.8.12)"; exit 1; }

mkdir -p out/logs figures data/raw/amls-g data/raw/beataml

# Pre-check: raw AMLSG files (downloaded, SHA-verified)
for f in AMLSG_Clinical_Anon.RData AMLSG_Genetic.txt; do
  if [ ! -f "data/raw/amls-g/$f" ]; then
    echo "FAIL: data/raw/amls-g/$f missing. Run: python3 scripts/download/download-amlsg.py"
    exit 1
  fi
done

echo "=== 1. Stage 2c (R): survival scores and subject-level Beat AML ==="
Rscript analysis/02c-survival.R
Rscript analysis/02c-subject-level.R
Rscript analysis/refit-gse37642-na47.R

echo "=== 2. Original pooled pipeline (pre-rebuild, Nov 20) ==="
Rscript analysis/g3-pool.R
python3 analysis/g3-cox-python.py
Rscript analysis/g3-data-check.R
Rscript analysis/g3-sens.R
Rscript analysis/g3-logrank-rerun.R

echo "=== 3. cBioPortal fetch (live; cross-check only, may fail offline) ==="
python3 analysis/01d-cbioportal.py || echo "WARNING: 01d live fetch failed; continuing with the frozen files."

echo "=== 4. TET2 rebuild of the TCGA mutation file ==="
python3 analysis/rebuild-tcga-tet2.py

echo "=== 5. Nov-20 replication (for the 2595 comparison) ==="
python3 analysis/g3-cox-repl.py

echo "=== 6. TET2-rebuild replication (final manuscript numbers) ==="
python3 analysis/g3-cox-repl-tet2.py

echo "=== 7. KM recompute + R log-rank cross-check ==="
python3 analysis/g3-km-recompute-tet2.py
Rscript analysis/g3-logrank-recompute-tet2.R

echo "=== 8. IPD-2 FLT3 sensitivity (Python + R) ==="
python3 analysis/g3-sens-ipd2-flt3-tet2.py
Rscript analysis/g3-sens-ipd2-flt3-tet2.R

echo "=== 9. 2595 comparison + LOCO ==="
python3 analysis/g3-2595-tet2.py
python3 analysis/g3-loco-compute.py

echo "=== 10. Final figures ==="
python3 figures/g3-figs-v6.py \
  --t3 data/processed/g3-table-t3-cox-univariable.csv \
  --t4 data/processed/g3-table-t4-meta-pooled.csv \
  --t6 data/processed/g3-table-t6-sensitivity.csv \
  --km out/g3-km-recompute-tet2-20261208/g3-km-points-pooled4.csv \
  --atrisk out/g3-km-recompute-tet2-20261208/g3-km-atrisk-recompute.csv \
  --outdir figures

echo "=== 11. Verify the re-run against the frozen outputs ==="
python3 reproducibility/check_env.py --verify-rerun
echo "RUN-ALL DONE"
