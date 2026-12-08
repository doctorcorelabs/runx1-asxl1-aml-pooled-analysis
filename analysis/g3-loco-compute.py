#!/usr/bin/env python3
# NOTE (repo adaptation, 2026-12-08): path constants adapted from muse-5
# absolute paths (/data/home/icksh-p1/...) to repo-relative paths.
# Logic unchanged. Original muse-5 SHA256: 380f2cfac6443d5c3c5b0b633e16b97885076089ecef0ba1e0937599429f064c
"""G3-TBD-FIX: leave-one-cohort-out (LOCO) fixed-effect meta-analysis.

Method: identical to the manuscript's primary pooling (fixed-effect
inverse-variance over per-cohort univariable log-HRs, meta_dl in g3-pool.R).
SE per cohort derived from its 95% CI: SE = (ln(hi) - ln(lo)) / (2*1.96).
Input: data/processed/g3-cox-per-cohort.csv (frozen TET2-rebuild output)
Validation: the full-set FE meta must reproduce the headline values
(RUNX1 1.69, ASXL1 1.60, either 1.54) and S5 (ASXL1 w/o TCGA, row level 1.66).
"""
import csv
import json
import math
from scipy.stats import norm

from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
SRC = str(ROOT / "data" / "processed" / "g3-cox-per-cohort.csv")
OUT = str(ROOT / "out" / "g3-loco-computation.json")


def fe(items):
    """items: list of (logHR, SE). Returns dict with HR, CI, p, Q, df."""
    ws = [1.0 / se ** 2 for _, se in items]
    mu = sum(w * l for (l, _), w in zip(items, ws)) / sum(ws)
    se = math.sqrt(1.0 / sum(ws))
    z = mu / se
    p = 2.0 * norm.sf(abs(z))
    Q = sum(w * (l - mu) ** 2 for (l, _), w in zip(items, ws))
    return {"HR": math.exp(mu), "CI_low": math.exp(mu - 1.96 * se),
            "CI_high": math.exp(mu + 1.96 * se), "p": p, "Q": Q,
            "df": len(items) - 1, "logHR": mu, "SE": se}


def main():
    rows = {}
    with open(SRC) as f:
        for r in csv.DictReader(f):
            hr, lo, hi = float(r["hr"]), float(r["ci_low"]), float(r["ci_high"])
            se = (math.log(hi) - math.log(lo)) / (2 * 1.96)
            rows[(r["cohort"], r["test"])] = (math.log(hr), se)
    out = {}
    # validation: full-set reproduction
    for test, cohorts in [
            ("RUNX1", ["GSE146173", "TCGA-A", "BeatAML-subjek", "AMLSG", "GSE37642-primer"]),
            ("ASXL1", ["GSE146173", "TCGA-A", "BeatAML-subjek", "AMLSG"]),
            ("either", ["GSE146173", "TCGA-A", "BeatAML-subjek", "AMLSG"])]:
        out[f"headline_check_subject_{test}"] = fe([rows[(c, test)] for c in cohorts])
    for test, cohorts in [
            ("RUNX1", ["GSE146173", "TCGA-A", "BeatAML-baris", "AMLSG", "GSE37642-primer"]),
            ("ASXL1", ["GSE146173", "TCGA-A", "BeatAML-baris", "AMLSG"]),
            ("either", ["GSE146173", "TCGA-A", "BeatAML-baris", "AMLSG"])]:
        out[f"headline_check_row_{test}"] = fe([rows[(c, test)] for c in cohorts])
    # S5 validation: ASXL1 without TCGA, row level (must be 1.66 (1.33-2.07), p 8.30e-06)
    out["S5_check_ASXL1_noTCGA_row"] = fe(
        [rows[(c, "ASXL1")] for c in ["GSE146173", "BeatAML-baris", "AMLSG"]])
    # LOCO, subject level (headline unit) and row level (S5/T6 unit)
    for unit, beat in [("subject", "BeatAML-subjek"), ("row", "BeatAML-baris")]:
        for test, cohorts in [
                ("RUNX1", ["GSE146173", "TCGA-A", beat, "AMLSG", "GSE37642-primer"]),
                ("either", ["GSE146173", "TCGA-A", beat, "AMLSG"])]:
            for c in cohorts:
                items = [rows[(cc, test)] for cc in cohorts if cc != c]
                out[f"LOCO_{unit}_{test}_minus_{c}"] = fe(items)
    with open(OUT, "w") as f:
        json.dump(out, f, indent=2)
    for k, v in out.items():
        print(f"{k}: HR {v['HR']:.3f} ({v['CI_low']:.3f}-{v['CI_high']:.3f}) p={v['p']:.3g} Q={v['Q']:.2f}")


if __name__ == "__main__":
    main()
