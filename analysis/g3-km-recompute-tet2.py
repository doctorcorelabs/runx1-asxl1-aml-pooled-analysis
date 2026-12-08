#!/usr/bin/env python3
# NOTE (repo adaptation, 2026-12-08): path constants adapted from muse-5
# absolute paths (/data/home/icksh-p1/...) to repo-relative paths.
# Logic unchanged. Original muse-5 SHA256: 8c3fb7951ee4b9241dc7636b124f27d73da5880ab90b08ed48427b3f4df34db7
"""G3-KM-RECOMPUTE-TET2: hitung ulang median KM gabungan + log-rank gabungan
+ tabel number-at-risk Figure 2 G3 pasca TET2-rebuild (8 Des 2026).

Memakai ulang PERSIS pembangun kohort g3-cox-repl-tet2.py (repl D-21/D-23/
D-28 + input mutasi TCGA rebuild 156 kasus, TET2 entrez 54790), dipotong
sebelum seksi cek-hitungan, pola yang sama seperti g3-km-median-pooled4.py
v2 dan g3-km-atrisk-pooled4.py. LOG dialihkan ke g3-km-recompute-tet2.log
di direktori tet2.

Yang dihitung:
  (a) median OS gabungan 4 genotipe + CI 95 persen Brookmeyer-Crowley,
      level baris (n=2074) dan level subjek (n=2038), plus either-gene;
      median either-vs-neither per kohort dan gabungan 3 kohort (n=695);
  (b) silang median per kohort vs g3-km-medians.csv run tet2;
  (c) log-rank gabungan lifelines 0.30.3: pooled 3 kohort (n=695) dan
      pooled 4 kohort (n=2074), four-level (df 3) dan either vs WT (df 1),
      presisi penuh; silang independen dengan R survival (skrip terpisah);
  (d) tabel number-at-risk Figure 2 definisi baku D-C84
      n_risk = #{time >= t} langsung dari IPD, grid 0/365/730/1095/1825/
      3650 hari, pooled-4 + per kohort, dengan assert aditivitas dan
      perbandingan vs jumlah tabel lookup run tet2 (penjelas diskrepansi).
Verifikasi 5 kasus TCGA baru: selisih himpunan case berkas mutasi lama
vs rebuild + OS dari tcga-os.csv + status wild-type RUNX1/ASXL1.

Keluaran di g3-km-recompute-tet2-20261208/: g3-km-medians-recompute.csv,
g3-logrank-lifelines.csv, g3-km-atrisk-recompute.csv,
g3-ipd-pooled4.csv, g3-ipd-pooled3.csv, g3-km-points-pooled4.csv,
g3-km-recompute-verify.json, .log. 0 em dash. 8 Des 2026.
"""
import json
import math
import os

import pandas as pd
from lifelines import KaplanMeierFitter
from lifelines.statistics import logrank_test, multivariate_logrank_test

from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
REPL_PY = str(ROOT / "analysis" / "g3-cox-repl-tet2.py")
TET2_OUT = str(ROOT / "out" / "g3-repl-tet2-20261208") + "/"
OUT = str(ROOT / "out" / "g3-km-recompute-tet2-20261208") + "/"
BASE = str(ROOT / "data" / "processed") + "/"
DPM = 30.44
GRID = [0, 365, 730, 1095, 1825, 3650]
KEYS4 = ("GSE146173", "TCGA-A", "BeatAML-baris", "AMLSG")
KEYS4S = ("GSE146173", "TCGA-A", "BeatAML-subjek", "AMLSG")
KEYS3 = ("GSE146173", "TCGA-A", "BeatAML-baris")
KEYS3S = ("GSE146173", "TCGA-A", "BeatAML-subjek")
CI_METHOD = ("Brookmeyer-Crowley, inversi CI 95 persen survival "
             "log-log Greenwood; dicek silang Greenwood dari nol; "
             "median_survival_times tidak ada di lifelines 0.30.3")
SPECS = [("Wild-type keduanya", "geno 0", lambda d: d["geno"] == 0),
         ("RUNX1 saja", "geno 1", lambda d: d["geno"] == 1),
         ("ASXL1 saja", "geno 2", lambda d: d["geno"] == 2),
         ("Double-mutant", "geno 3", lambda d: d["geno"] == 3),
         ("Either-gene", "either vs WT: either", lambda d: d["either"] == 1),
         ("Tidak ada keduanya", "either vs WT: WT",
          lambda d: d["either"] == 0)]
EXPECTED = {
    "GSE146173": dict(n=205, E=114, r=34, a=25, dbl=14, eth=45, wt=160),
    "TCGA-A": dict(n=134, E=92, r=17, a=6, dbl=3, eth=20, wt=114),
    "BeatAML-baris": dict(n=356, E=169, r=31, a=21, dbl=8, eth=44, wt=312),
    "BeatAML-subjek": dict(n=320, E=148, r=26, a=20, dbl=7, eth=39, wt=281),
    "AMLSG": dict(n=1379, E=824, r=133, a=70, dbl=18, eth=185, wt=1194),
}
EXP4 = dict(n=2074, E=1199, r=215, a=122, dbl=43, eth=294, wt=1780)
EXP4S = dict(n=2038, E=1178, r=210, a=121, dbl=42, eth=289, wt=1749)
EXP3 = dict(n=695, E=375, r=82, a=52, dbl=25, eth=109, wt=586)
EXP3S = dict(n=659, E=354, r=77, a=51, dbl=24, eth=104, wt=555)
# 5 kasus TCGA baru (dari tcga-os.csv): case -> (os_months, meninggal?)
NEW_TCGA = {
    "TCGA-AB-2876": (40.08, False),
    "TCGA-AB-2937": (7.07, True),
    "TCGA-AB-2964": (41.98, False),
    "TCGA-AB-2971": (26.04, True),
    "TCGA-AB-2996": (51.98, False),
}


def counts(df):
    return {"n": int(len(df)), "E": int(df["event"].sum()),
            "r": int(df["runx1"].sum()), "a": int(df["asxl1"].sum()),
            "dbl": int(df["double"].sum()),
            "eth": int(df["either"].sum()),
            "wt": int((df["geno"] == 0).sum())}


def km_fc(df):
    """Median first-crossing hitung-ulang murni dari IPD."""
    paired = sorted(zip(df["time"].astype(float).tolist(),
                        df["event"].astype(int).tolist()))
    n_risk = len(paired)
    surv = 1.0
    npts = 1
    i = 0
    while i < len(paired):
        t = paired[i][0]
        d = 0
        c = 0
        while i < len(paired) and paired[i][0] == t:
            if paired[i][1] == 1:
                d += 1
            else:
                c += 1
            i += 1
        if d > 0:
            s_before = surv
            surv = surv * (1.0 - d / n_risk)
            npts += 1
            if surv <= 0.5:
                return t, s_before, surv, npts
        n_risk -= (d + c)
    return float("inf"), surv, surv, npts


def bc_manual(df):
    """CI median Brookmeyer-Crowley via inversi CI survival lifelines."""
    kmf = KaplanMeierFitter()
    kmf.fit(df["time"], df["event"])
    ci = kmf.confidence_interval_
    lo_col = [c for c in ci.columns if "lower" in c][0]
    hi_col = [c for c in ci.columns if "upper" in c][0]
    lo = float("inf")
    hi = float("inf")
    for t, row in ci.iterrows():
        if lo == float("inf") and float(row[lo_col]) <= 0.5:
            lo = float(t)
        if hi == float("inf") and float(row[hi_col]) <= 0.5:
            hi = float(t)
        if lo != float("inf") and hi != float("inf"):
            break
    return lo, hi


def bc_greenwood(df):
    """CI median Brookmeyer-Crowley via Greenwood log-log dari nol."""
    paired = sorted(zip(df["time"].astype(float).tolist(),
                        df["event"].astype(int).tolist()))
    n_risk = len(paired)
    surv = 1.0
    gsum = 0.0
    lo = float("inf")
    hi = float("inf")
    i = 0
    z = 1.959963984540054
    while i < len(paired):
        t = paired[i][0]
        d = 0
        c = 0
        while i < len(paired) and paired[i][0] == t:
            if paired[i][1] == 1:
                d += 1
            else:
                c += 1
            i += 1
        if d > 0:
            if n_risk - d > 0:
                gsum += d / (n_risk * (n_risk - d))
            surv = surv * (1.0 - d / n_risk)
            if surv <= 0.0:
                # Limit CI log-log saat S -> 0: kedua batas -> 0
                # (sama dengan konvensi lifelines: batas atas 0 pada
                # titik S=0, sehingga hi terestimasi di titik itu).
                s_up = 0.0
                s_lo = 0.0
                if lo == float("inf") and s_lo <= 0.5:
                    lo = t
                if hi == float("inf") and s_up <= 0.5:
                    hi = t
                break
            if 0.0 < surv < 1.0:
                theta = math.log(-math.log(surv))
                se = math.sqrt(gsum) / abs(math.log(surv))
                s_up = math.exp(-math.exp(theta - z * se))
                s_lo = math.exp(-math.exp(theta + z * se))
                if lo == float("inf") and s_lo <= 0.5:
                    lo = t
                if hi == float("inf") and s_up <= 0.5:
                    hi = t
                if lo != float("inf") and hi != float("inf"):
                    break
            if surv <= 0.0:
                break
        n_risk -= (d + c)
    return lo, hi


def combine_ci(lo, lo_m, hi, hi_m, where):
    """Gabung batas CI dari dua cara: keduanya hingga harus cocok;
    keduanya tak hingga berarti batas tidak terestimasi (None);
    satu hingga satu tak hingga berarti kedua cara tidak sepakat."""
    out = []
    diff = 0.0
    for a, b in ((lo, lo_m), (hi, hi_m)):
        if math.isfinite(a) and math.isfinite(b):
            diff = max(diff, abs(a - b))
            out.append(float(a))
        elif not math.isfinite(a) and not math.isfinite(b):
            out.append(None)
        else:
            raise AssertionError(
                f"CI {where} tidak sepakat: {a} vs {b}")
    return out[0], out[1], diff


def km_pts(gdf):
    kmf = KaplanMeierFitter()
    kmf.fit(gdf["time"], gdf["event"])
    sf = kmf.survival_function_
    return [(0.0, 1.0)] + [(float(t), float(v)) for t, v in
                           zip(sf.index, sf.iloc[:, 0].tolist())]


def atrisk(df, grid):
    """n_risk = #{time >= t} per grup, definisi baku D-C84, dari IPD."""
    out = {}
    for lab, _rlab, mask in SPECS:
        sub = df[mask(df)]
        tlist = sub["time"].astype(float).tolist()
        out[lab] = [int(sum(1 for t in tlist if t >= g)) for g in grid]
    return out


def main():
    os.makedirs(OUT, exist_ok=True)
    src = open(REPL_PY, encoding="utf-8").read()
    marker = "# ---------------- cek hitungan vs G3-DATA ----------------"
    assert src.count(marker) == 1, "marker potong tidak unik"
    prefix = src[:src.index(marker)]
    assert prefix.count("g3-cox.log") == 1, "string g3-cox.log tidak unik"
    prefix = prefix.replace("g3-cox.log", "g3-km-recompute-tet2.log")
    g = {"__name__": "__main__"}
    exec(prefix, g)
    cohorts = g["cohorts"]
    km_median = g["km_median"]
    log = g["log"]
    import lifelines
    log(f"RECOMPUTE lifelines {lifelines.__version__}")

    # --- verifikasi 5 kasus TCGA baru ---
    old_mut = pd.read_csv(BASE + "tcga-mutations-cbioportal.csv")
    new_mut = pd.read_csv(
        BASE + "tcga-mutations-cbioportal-tet2.csv")
    old_cases = set(old_mut["case"].astype(str))
    new_cases = set(new_mut["case"].astype(str))
    added = sorted(new_cases - old_cases)
    removed = sorted(old_cases - new_cases)
    assert added == sorted(NEW_TCGA.keys()), \
        f"kasus TCGA baru TIDAK COCOK: {added}"
    assert removed == [], f"kasus TCGA hilang: {removed}"
    osf = pd.read_csv(BASE + "tcga-os.csv").set_index("case")
    tcga_df = cohorts["TCGA-A"][0]
    new_check = {}
    for case, (months, dead) in NEW_TCGA.items():
        row = osf.loc[case]
        # nilai tugas dibulatkan 2 desimal; cocokkan dengan toleransi
        assert abs(float(row["os_months"]) - months) < 0.005, \
            f"{case} os_months {float(row['os_months'])} vs {months}"
        assert round(float(row["os_months"]), 2) == months, \
            f"{case} os_months pembulatan"
        is_dead = str(row["os_status"]).upper().find("DECEASED") >= 0
        assert is_dead == dead, f"{case} os_status"
        sub = tcga_df[tcga_df["case"].astype(str) == case]
        assert len(sub) == 1, f"{case} baris di TCGA-A: {len(sub)}"
        r = sub.iloc[0]
        assert int(r["RUNX1"]) == 0 and int(r["ASXL1"]) == 0, \
            f"{case} bukan wild-type"
        assert abs(float(r["time"]) - float(row["os_months"]) * DPM) < 1e-9, \
            f"{case} time"
        assert int(r["event"]) == (1 if dead else 0), f"{case} event"
        new_check[case] = {"os_months_tugas_2des": months,
                           "os_months_exact": float(row["os_months"]),
                           "meninggal": bool(dead),
                           "time_hari": float(r["time"]),
                           "runx1": 0, "asxl1": 0}
    log(f"RECOMPUTE 5 kasus TCGA baru terverifikasi: {new_check}")

    # --- hitungan kohort ---
    chk = {}
    for name, exp in EXPECTED.items():
        df = cohorts[name][0]
        c = counts(df)
        assert c == exp, f"hitungan {name} TIDAK COCOK: {c} vs {exp}"
        chk[name] = c
        assert str(df["time_unit"].iloc[0]) == "hari"
        assert int(df["time"].isna().sum() + df["event"].isna().sum()) == 0
    log(f"RECOMPUTE hitungan kohort cocok: {chk}")
    pooled4 = pd.concat([cohorts[k][0] for k in KEYS4], ignore_index=True)
    pooled4s = pd.concat([cohorts[k][0] for k in KEYS4S], ignore_index=True)
    pooled3 = pd.concat([cohorts[k][0] for k in KEYS3], ignore_index=True)
    pooled3s = pd.concat([cohorts[k][0] for k in KEYS3S], ignore_index=True)
    for df, exp, lab in ((pooled4, EXP4, "pooled-4 baris"),
                         (pooled4s, EXP4S, "pooled-4 subjek"),
                         (pooled3, EXP3, "pooled-3 baris"),
                         (pooled3s, EXP3S, "pooled-3 subjek")):
        c = counts(df)
        assert c == exp, f"hitungan {lab} TIDAK COCOK: {c} vs {exp}"
        log(f"RECOMPUTE {lab}: {c}")

    # --- silang median per kohort vs run tet2 ---
    med_ref = pd.read_csv(os.path.join(TET2_OUT, "g3-km-medians.csv"))
    med_ref = med_ref.set_index(["cohort", "group"])
    med_maxdiff = 0.0
    for k_int in ("GSE146173", "TCGA-A", "BeatAML-baris", "BeatAML-subjek",
                  "AMLSG"):
        df = cohorts[k_int][0]
        for _lab, rlab, mask in SPECS:
            med, _, _ = km_median(df[mask(df)], "time", "event")
            ref = float(med_ref.loc[(k_int, rlab), "median_os"])
            med_maxdiff = max(med_maxdiff, abs(med - ref))
    assert med_maxdiff < 1e-9, \
        f"median per kohort vs run tet2 TIDAK COCOK: {med_maxdiff}"
    log(f"RECOMPUTE silang median per kohort vs run tet2: COCOK "
        f"({med_maxdiff})")

    # --- median + CI gabungan ---
    rows = []
    points_rows = []
    ci_maxdiff = 0.0
    curve_sets = (("pooled-4-kohort", pooled4),
                  ("pooled-4-kohort-subjek", pooled4s),
                  ("pooled-3-kohort", pooled3),
                  ("pooled-3-kohort-subjek", pooled3s))
    for curve_set, df in curve_sets:
        for lab, _rlab, mask in SPECS:
            gdf = df[mask(df)]
            med, lo_nan, hi_nan = km_median(gdf, "time", "event")
            assert math.isnan(lo_nan) and math.isnan(hi_nan), \
                f"km_median CI {curve_set} {lab} bukan NaN: {lo_nan} {hi_nan}"
            med_fc, s_b, s_a, npts = km_fc(gdf)
            lo, hi = bc_manual(gdf)
            lo_m, hi_m = bc_greenwood(gdf)
            assert abs(med - med_fc) < 1e-9, \
                f"median {curve_set} {lab}: {med} vs {med_fc}"
            lo, hi, d = combine_ci(lo, lo_m, hi, hi_m,
                                    f"{curve_set} {lab}")
            ci_maxdiff = max(ci_maxdiff, d)
            rows.append({
                "cohort": curve_set.split("-kohort")[0],
                "curve_set": curve_set, "group": lab,
                "n": int(len(gdf)), "events": int(gdf["event"].sum()),
                "median_os_hari": float(med),
                "median_os_bulan": float(med) / DPM,
                "median_ci_low_hari": lo,
                "median_ci_high_hari": hi,
                "median_ci_low_bulan": (float(lo) / DPM
                                        if lo is not None else None),
                "median_ci_high_bulan": (float(hi) / DPM
                                         if hi is not None else None),
                "ci_method": CI_METHOD,
                "s_before_crossing": float(s_b),
                "s_at_crossing": float(s_a), "n_points": int(npts),
                "median_first_crossing_check_hari": float(med_fc),
                "ci_check_low_hari": float(lo_m),
                "ci_check_high_hari": float(hi_m)})
            if curve_set == "pooled-4-kohort":
                for t, s in km_pts(gdf):
                    points_rows.append({"cohort": "pooled-4", "group": lab,
                                        "time_days": t, "survival": s})
    assert ci_maxdiff < 1e-6, \
        f"CI lifelines vs Greenwood TIDAK COCOK: {ci_maxdiff}"
    log(f"RECOMPUTE median vs first-crossing COCOK; CI inversi lifelines "
        f"vs Greenwood dari nol maks {ci_maxdiff}")
    cols = ["cohort", "curve_set", "group", "n", "events",
            "median_os_hari", "median_os_bulan",
            "median_ci_low_hari", "median_ci_high_hari",
            "median_ci_low_bulan", "median_ci_high_bulan",
            "ci_method", "s_before_crossing", "s_at_crossing", "n_points",
            "median_first_crossing_check_hari",
            "ci_check_low_hari", "ci_check_high_hari"]
    out_df = pd.DataFrame(rows, columns=cols)
    out_df.to_csv(os.path.join(OUT, "g3-km-medians-recompute.csv"),
                  index=False, float_format="%.17g")
    pts_df = pd.DataFrame(points_rows, columns=[
        "cohort", "group", "time_days", "survival"])
    pts_df.to_csv(os.path.join(OUT, "g3-km-points-pooled4.csv"),
                  index=False, float_format="%.17g")
    pts_check = {}
    for (_coh, grp), sub in pts_df.groupby(["cohort", "group"]):
        sub = sub.sort_values("time_days")
        hit = sub[sub["survival"] <= 0.5]
        pts_check[grp] = float(hit["time_days"].iloc[0]) if len(hit) else None
    for r in rows:
        if r["curve_set"] == "pooled-4-kohort":
            assert pts_check[r["group"]] == r["median_os_hari"], \
                f"median titik KM {r['group']}"
    log("RECOMPUTE median dari titik KM pooled-4 yang ditulis: COCOK SEMUA")

    # --- median per kohort either vs WT (silang tet2) ---
    per_cohort_median = {}
    for k_int in ("GSE146173", "TCGA-A", "BeatAML-baris", "BeatAML-subjek",
                  "AMLSG"):
        df = cohorts[k_int][0]
        per_cohort_median[k_int] = {}
        for lab, _rlab, mask in SPECS:
            gdf = df[mask(df)]
            med, _, _ = km_median(gdf, "time", "event")
            lo, hi = bc_manual(gdf)
            lo_m, hi_m = bc_greenwood(gdf)
            lo, hi, d = combine_ci(lo, lo_m, hi, hi_m,
                                    f"per-kohort {k_int} {lab}")
            ci_maxdiff = max(ci_maxdiff, d)
            per_cohort_median[k_int][lab] = {
                "n": int(len(gdf)), "events": int(gdf["event"].sum()),
                "median_os_hari": float(med),
                "median_ci_low_hari": lo,
                "median_ci_high_hari": hi}

    # --- log-rank lifelines ---
    lr_rows = []
    lr_detail = {}
    lr_frames = (("GSE146173", cohorts["GSE146173"][0]),
                 ("TCGA-A", cohorts["TCGA-A"][0]),
                 ("BeatAML-baris", cohorts["BeatAML-baris"][0]),
                 ("BeatAML-subjek", cohorts["BeatAML-subjek"][0]),
                 ("AMLSG", cohorts["AMLSG"][0]),
                 ("pooled-3-kohort", pooled3),
                 ("pooled-3-kohort-subjek", pooled3s),
                 ("pooled-4-kohort", pooled4),
                 ("pooled-4-kohort-subjek", pooled4s))
    for key, df in lr_frames:
        res4 = multivariate_logrank_test(df["time"], df["geno"],
                                         df["event"])
        res2 = logrank_test(df.loc[df["either"] == 1, "time"],
                            df.loc[df["either"] == 0, "time"],
                            df.loc[df["either"] == 1, "event"],
                            df.loc[df["either"] == 0, "event"])
        lr_rows.append({"cohort": key, "comparison": "4 level genotipe",
                        "test_statistic": float(res4.test_statistic),
                        "p": float(res4.p_value), "df": 3,
                        "n": int(len(df)),
                        "events": int(df["event"].sum())})
        lr_rows.append({"cohort": key, "comparison": "either vs WT",
                        "test_statistic": float(res2.test_statistic),
                        "p": float(res2.p_value), "df": 1,
                        "n": int(len(df)),
                        "events": int(df["event"].sum())})
        lr_detail[key] = {
            "4_level": {"chi2": float(res4.test_statistic),
                        "p": float(res4.p_value), "df": 3},
            "either": {"chi2": float(res2.test_statistic),
                       "p": float(res2.p_value), "df": 1}}
    lr_df = pd.DataFrame(lr_rows, columns=[
        "cohort", "comparison", "test_statistic", "p", "df", "n", "events"])
    lr_df.to_csv(os.path.join(OUT, "g3-logrank-lifelines.csv"),
                 index=False, float_format="%.17g")
    log(f"RECOMPUTE log-rank lifelines pooled-4: 4 level "
        f"chi2={lr_detail['pooled-4-kohort']['4_level']['chi2']!r} "
        f"p={lr_detail['pooled-4-kohort']['4_level']['p']!r}; either "
        f"chi2={lr_detail['pooled-4-kohort']['either']['chi2']!r} "
        f"p={lr_detail['pooled-4-kohort']['either']['p']!r}")
    log(f"RECOMPUTE log-rank lifelines pooled-3: 4 level "
        f"chi2={lr_detail['pooled-3-kohort']['4_level']['chi2']!r} "
        f"p={lr_detail['pooled-3-kohort']['4_level']['p']!r}; either "
        f"chi2={lr_detail['pooled-3-kohort']['either']['chi2']!r} "
        f"p={lr_detail['pooled-3-kohort']['either']['p']!r}")

    # --- dump IPD untuk silang R ---
    def dump_ipd(df, keys, path):
        parts = []
        for k in keys:
            sub = cohorts[k][0][["time", "event", "geno", "either"]].copy()
            sub.insert(0, "cohort", k)
            parts.append(sub)
        ipd = pd.concat(parts, ignore_index=True)
        ipd.to_csv(path, index=False, float_format="%.17g")
        return len(ipd)
    n_ipd4 = dump_ipd(pooled4, KEYS4,
                      os.path.join(OUT, "g3-ipd-pooled4.csv"))
    n_ipd3 = dump_ipd(pooled3, KEYS3,
                      os.path.join(OUT, "g3-ipd-pooled3.csv"))
    assert n_ipd4 == 2074 and n_ipd3 == 695
    log(f"RECOMPUTE IPD dump: pooled-4 {n_ipd4} baris, pooled-3 {n_ipd3}")

    # --- at-risk baku pooled-4 + per kohort ---
    per_cohort_ar = {k: atrisk(cohorts[k][0], GRID) for k in KEYS4}
    pooled4_ar = atrisk(pooled4, GRID)
    for lab, _rlab, _mask in SPECS:
        for j, t in enumerate(GRID):
            s = sum(per_cohort_ar[k][lab][j] for k in KEYS4)
            assert pooled4_ar[lab][j] == s, \
                f"aditivitas {lab} t={t}: pooled {pooled4_ar[lab][j]} vs {s}"
        n0 = int(len(pooled4[_mask(pooled4)]))
        assert pooled4_ar[lab][0] == n0, f"at-risk t=0 {lab}"
    log("RECOMPUTE at-risk baku: aditivitas pooled = jumlah 4 kohort "
        "COCOK semua sel; t=0 = n grup COCOK")
    # perbandingan vs jumlah tabel LOOKUP run tet2 (penjelas diskrepansi)
    lk = pd.read_csv(os.path.join(TET2_OUT, "g3-km-atrisk.csv"))
    lookup_sum = {}
    for lab, rlab, _mask in SPECS:
        vals = []
        for t in GRID:
            s = 0
            for k in KEYS4:
                sub = lk[(lk["cohort"] == k) & (lk["group"] == rlab) &
                         (lk["time"] == t)]
                assert len(sub) == 1, f"lookup {k} {rlab} t={t}"
                s += int(sub["at_risk"].iloc[0])
            vals.append(s)
        lookup_sum[lab] = vals
    diff_lookup = {lab: [pooled4_ar[lab][j] - lookup_sum[lab][j]
                         for j in range(len(GRID))] for lab, _, _ in SPECS}
    ar_rows = []
    for lab, _rlab, _mask in SPECS:
        for j, t in enumerate(GRID):
            ar_rows.append({"cohort": "pooled-4", "group": lab,
                            "time_days": t, "n_risk": pooled4_ar[lab][j]})
    ar_df = pd.DataFrame(ar_rows, columns=["cohort", "group", "time_days",
                                           "n_risk"])
    ar_df.to_csv(os.path.join(OUT, "g3-km-atrisk-recompute.csv"),
                 index=False)
    log(f"RECOMPUTE at-risk baku pooled-4: {pooled4_ar}")
    log(f"RECOMPUTE jumlah lookup tet2 per kohort: {lookup_sum}")
    log(f"RECOMPUTE baku minus jumlah lookup: {diff_lookup}")

    verify = {
        "pekerja": "G3-KM-RECOMPUTE-TET2",
        "tanggal": "2026-12-08",
        "sumber_pipeline": "g3-cox-repl-tet2.py (potong sebelum "
                           "cek-hitungan; D-21/D-23/D-28 + TET2-rebuild "
                           "ikut)",
        "berkas_mutasi_tcga": "data/processed/tcga-mutations-cbioportal-tet2.csv",
        "berkas_mutasi_tcga_sha256": "53a2fc3777131b6756a743b4e13636cee56"
                                     "185944c4ae17444feac5f0310a3c6",
        "lifelines": lifelines.__version__,
        "konvensi_median": "first-crossing (waktu pertama S <= 0,5)",
        "ci_method": CI_METHOD,
        "definisi_atrisk": "n_risk = #{time >= t}, dihitung langsung "
                           "dari IPD (bukan lookup lifelines); definisi "
                           "baku D-C84",
        "grid_hari": GRID,
        "kasus_tcga_baru": new_check,
        "kasus_tcga_baru_ditambah": added,
        "counts_kohort": chk,
        "counts_pooled4_baris": counts(pooled4),
        "counts_pooled4_subjek": counts(pooled4s),
        "counts_pooled3_baris": counts(pooled3),
        "counts_pooled3_subjek": counts(pooled3s),
        "median_perkohort_max_abs_diff_vs_run_tet2": med_maxdiff,
        "ci_inversi_lifelines_vs_greenwood_max_abs_diff": ci_maxdiff,
        "km_median_pipeline_ci": "NaN di semua grup (KaplanMeierFitter."
        "median_survival_times tidak ada di lifelines 0.30.3)",
        "median_dari_titik_km_pooled4": pts_check,
        "medians": [{k: r[k] for k in
                     ("curve_set", "group", "n", "events",
                      "median_os_hari", "median_os_bulan",
                      "median_ci_low_hari", "median_ci_high_hari")}
                    for r in rows],
        "per_cohort_median_either_wt": per_cohort_median,
        "logrank_lifelines": lr_detail,
        "pooled4_atrisk_baku": pooled4_ar,
        "per_cohort_atrisk_baku": per_cohort_ar,
        "jumlah_lookup_tet2_per_kohort": lookup_sum,
        "baku_minus_jumlah_lookup": diff_lookup,
        "aditif_semua_sel": True,
        "rows_medians_csv": int(len(out_df)),
        "rows_points_csv": int(len(pts_df)),
        "rows_logrank_csv": int(len(lr_df)),
        "rows_atrisk_csv": int(len(ar_df)),
        "ipd_pooled4_baris": n_ipd4,
        "ipd_pooled3_baris": n_ipd3,
    }
    with open(os.path.join(OUT, "g3-km-recompute-verify.json"),
              "w") as f:
        json.dump(verify, f, indent=2)
    log(f"RECOMPUTE SELESAI: {len(out_df)} baris median, "
        f"{len(pts_df)} baris titik KM, {len(lr_df)} baris log-rank, "
        f"{len(ar_df)} baris at-risk")
    print("RECOMPUTE SELESAI")
    print(json.dumps(verify["medians"], indent=2))
    print(json.dumps(lr_detail, indent=2))
    print(json.dumps(pooled4_ar, indent=2))


if __name__ == "__main__":
    main()
