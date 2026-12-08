#!/usr/bin/env python3
"""Check the G3 repo environment and, optionally, a re-run against frozen outputs.

Usage (from the repo root):
  python3 reproducibility/check_env.py                # environment + frozen inputs
  python3 reproducibility/check_env.py --verify-rerun # also compare out/ with data/processed/

Exit 0 = all checks pass; exit 1 = any failure. 0 em dash.
"""
import csv
import hashlib
import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
FAIL = []
WARN = []


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def check(name, ok, detail=""):
    print(("[OK] " if ok else "[FAIL] ") + name + ((" :: " + detail) if detail else ""))
    if not ok:
        FAIL.append(name)


def warn(name, detail=""):
    print("[WARN] " + name + ((" :: " + detail) if detail else ""))
    WARN.append(name)


def main():
    verify_rerun = "--verify-rerun" in sys.argv

    # 1. Python packages
    for pkg in ("lifelines", "pandas", "numpy", "scipy", "pyreadr", "matplotlib"):
        try:
            mod = __import__(pkg)
            print("[OK] python package %s %s" % (pkg, getattr(mod, "__version__", "?")))
        except ImportError:
            check("python package %s" % pkg, False, "not installed (see reproducibility/requirements.txt)")

    # 2. R + survival (best effort)
    try:
        r = subprocess.run(["Rscript", "-e", 'cat(as.character(packageVersion("survival")))'],
                           capture_output=True, text=True, timeout=120)
        if r.returncode == 0 and r.stdout.strip():
            print("[OK] R survival %s" % r.stdout.strip())
        else:
            warn("R survival version", "Rscript ran but survival version could not be read")
    except FileNotFoundError:
        warn("Rscript", "not on PATH; R steps of run-all.sh cannot run here")
    except subprocess.TimeoutExpired:
        warn("Rscript", "timed out while reading the survival version")

    # 3. Frozen inputs + outputs
    manifest = json.loads((ROOT / "data/manifests/frozen-inputs.json").read_text())
    bad = 0
    for entry in manifest["files"]:
        p = ROOT / entry["path"]
        if not p.exists():
            check("frozen file present: " + entry["path"], False, "missing")
            bad += 1
        elif sha256(p) != entry["sha256"]:
            check("frozen file hash: " + entry["path"], False, "SHA-256 mismatch")
            bad += 1
    if bad == 0:
        check("frozen files (%d under data/processed/)" % len(manifest["files"]), True, "all SHA-256 match")

    # 4. Raw downloads (AMLSG): required for a full re-run, absent in a fresh clone
    amls = json.loads((ROOT / "data/manifests/amlsg-raw-files.json").read_text())
    for f in amls["files"]:
        p = ROOT / "data/raw/amls-g" / f["name"]
        if not p.exists():
            warn("raw file absent: data/raw/amls-g/" + f["name"],
                 "run python3 scripts/download/download-amlsg.py")
        elif sha256(p) != f["sha256"]:
            check("raw file hash: " + f["name"], False, "SHA-256 mismatch")
        else:
            print("[OK] raw file present: " + f["name"])

    # 5. Re-run comparison
    if verify_rerun:
        meta_path = ROOT / "out/g3-repl-tet2-20261208/g3-cox-repl-meta.csv"
        if not meta_path.exists():
            check("re-run output g3-cox-repl-meta.csv", False, "run reproducibility/run-all.sh first")
        else:
            rows = {}
            with open(meta_path, newline="") as fh:
                for row in csv.DictReader(fh):
                    rows[(row["set"], row["test"])] = row
            for test, expect in (("RUNX1", 1.6930), ("ASXL1", 1.6027), ("either", 1.5366)):
                got = float(rows[("primer-subjek", test)]["fe_HR"])
                check("re-run headline %s fe_HR %.4f" % (test, got),
                      abs(got - expect) <= 0.002, "frozen value %.4f" % expect)
            check("re-run primer-subjek RUNX1 n=2406",
                  int(rows[("primer-subjek", "RUNX1")]["n_total"]) == 2406)
        counts_path = ROOT / "out/g3-repl-tet2-20261208/g3-counts-check.json"
        if counts_path.exists():
            counts = json.loads(counts_path.read_text())
            tcga = counts["TCGA-A"]["got"]
            check("re-run TCGA-A Cox-effective n=134", tcga["n"] == 134, "got %d" % tcga["n"])
            check("re-run TCGA-A deaths=92", tcga["ev"] == 92, "got %d" % tcga["ev"])
        else:
            check("re-run output g3-counts-check.json", False, "missing")
        loco_path = ROOT / "out/g3-loco-computation.json"
        if loco_path.exists():
            loco = json.loads(loco_path.read_text())
            r = [loco[k]["HR"] for k in loco if k.startswith("LOCO_subject_RUNX1")]
            e = [loco[k]["HR"] for k in loco if k.startswith("LOCO_subject_either")]
            check("re-run LOCO RUNX1 range 1.54-1.91",
                  abs(min(r) - 1.5448) <= 0.01 and abs(max(r) - 1.9134) <= 0.01,
                  "got %.4f-%.4f" % (min(r), max(r)))
            check("re-run LOCO either range 1.47-1.58",
                  abs(min(e) - 1.4659) <= 0.01 and abs(max(e) - 1.5758) <= 0.01,
                  "got %.4f-%.4f" % (min(e), max(e)))
        else:
            check("re-run output g3-loco-computation.json", False, "missing")

    print("----")
    print("failures: %d, warnings: %d" % (len(FAIL), len(WARN)))
    if FAIL:
        for name in FAIL:
            print("  FAIL: " + name)
    sys.exit(1 if FAIL else 0)


if __name__ == "__main__":
    main()
