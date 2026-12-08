# NOTE (repo adaptation, 2026-12-08): path constants adapted from muse-5
# absolute paths (/data/home/icksh-p1/...) to repo-relative paths.
# Logic unchanged. Original muse-5 SHA256: 596f299e8aa9306f4034348faf3eecc435bd96077f766c3918e39c987b8f63bb
"""G3-COX: Cox per kohort Gate 3 (RUNX1/ASXL1 pooled AML), ICKSH 2027.
Dasar: ~/workspace/icksh-2027/week2/plans/g3-analysis-plan-locked.md v1.0-terkunci.
TIDAK membaca dan TIDAK memakai scripts/02c-survival.R.
Paket: Python 3, pandas, lifelines 0.30.3, scipy.
Output: CSV T3/T5 + KM + PH + JSON cek hitungan di OUTDIR.
"""
import json
import os
import sys
import warnings

import numpy as np
import pandas as pd
from lifelines import CoxPHFitter, KaplanMeierFitter
from lifelines.statistics import (logrank_test, multivariate_logrank_test,
                                  proportional_hazard_test)
from scipy import stats

from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
BASE = str(ROOT / "data" / "processed") + "/"
GATES = str(ROOT / "data" / "processed") + "/"
AMLSG = str(ROOT / "data" / "raw" / "amls-g") + "/"
OUT = str(ROOT / "out" / "g3-repl-tet2-20261208") + "/"

os.makedirs(OUT, exist_ok=True)

LOG = open(os.path.join(OUT, "g3-cox.log"), "w")
def log(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    LOG.write(s + "\n"); LOG.flush()

# ---------------- helpers ----------------
def cox_fit(df, duration, event, cols):
    cph = CoxPHFitter()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        cph.fit(df[[duration, event] + cols], duration_col=duration,
                event_col=event)
    return cph

def hr_row(cph, var):
    s = cph.summary.loc[var]
    return float(np.exp(s["coef"])), float(np.exp(s["coef lower 95%"])), \
        float(np.exp(s["coef upper 95%"])), float(s["p"])

def ph_test(cph, df, duration, event):
    # Robust: kegagalan uji PH TIDAK BOLEH menggagalkan Cox; kembalikan baris PH_ERROR.
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            res = proportional_hazard_test(cph, df, time_transform="rank")
        ts = res.test_statistic
        pv = res.p_value
        _names = list(ts.index) if hasattr(ts, "index") else list(cph.params_.index)
        _tvals = [float(x) for x in np.asarray(ts.values if hasattr(ts, "values") else ts).ravel()]
        _pvals = [float(x) for x in np.asarray(pv.values if hasattr(pv, "values") else pv).ravel()]
        if len(_pvals) != len(_tvals):
            _pvals = (_pvals + [float("nan")] * len(_tvals))[:len(_tvals)]
        tot = float(sum(_tvals))
        k = len(_tvals)
        glob_p = float(1 - stats.chi2.cdf(tot, k)) if k > 0 else float("nan")
        rows = []
        for i, var in enumerate(_names):
            rows.append({"covariate": str(var), "test_statistic": _tvals[i], "p": _pvals[i],
                         "global_chi2": tot, "global_df": k, "global_p": glob_p})
        return rows
    except Exception as e:
        log(f"PH-TEST GAGAL (dilanjutkan tanpa PH): {e}")
        return [{"covariate": "PH_ERROR", "test_statistic": float("nan"), "p": float("nan"),
                 "global_chi2": float("nan"), "global_df": 0, "global_p": float("nan")}]

def km_median(df, duration, event):
    kmf = KaplanMeierFitter()
    kmf.fit(df[duration], df[event])
    med = kmf.median_survival_time_
    try:
        ci = kmf.median_survival_times(0.95)
        lo, hi = float(ci.iloc[0, 0]), float(ci.iloc[0, 1])
    except Exception:
        lo, hi = float("nan"), float("nan")
    return (float(med) if np.isfinite(med) else float("nan"), lo, hi)

def at_risk(df, duration, event, grid):
    kmf = KaplanMeierFitter()
    kmf.fit(df[duration], df[event])
    et = kmf.event_table
    out = []
    for t in grid:
        past = et[et.index <= t]
        n = int(past["at_risk"].iloc[-1]) if len(past) else int(len(df))
        out.append((t, n))
    return out

def add_geno(df, r, a):
    df = df.copy()
    df["runx1"] = r.astype(int)
    df["asxl1"] = a.astype(int)
    df["either"] = ((df["runx1"] == 1) | (df["asxl1"] == 1)).astype(int)
    df["geno"] = np.where((df["runx1"] == 1) & (df["asxl1"] == 1), 3,
                  np.where(df["runx1"] == 1, 1,
                  np.where(df["asxl1"] == 1, 2, 0)))
    df["runx1_only"] = (df["geno"] == 1).astype(int)
    df["asxl1_only"] = (df["geno"] == 2).astype(int)
    df["double"] = (df["geno"] == 3).astype(int)
    return df

# ---------------- cohorts ----------------
log("G3-COX-REPLACEMENT D-21 ANY-ROW + D-23 overallSurvival(hari) + D-28 TCGA os_months 0,0 dikeluarkan + ph_test robust + TET2-REBUILD 2026-12-08 (entrez 54790; subset A 145/102; Cox 134/92)")
cohorts = {}

# 1. GSE146173 AMLCG-2008
g = pd.read_csv(BASE + "gse146173-clinical.csv")
d = g[g["study"].astype(str) == "AMLCG-2008"].copy()
d["time"] = pd.to_numeric(d["overall_survival__days_"], errors="coerce")
d["event"] = (d["life_status"].astype(str).str.lower() == "dead").astype(int)
d["age"] = pd.to_numeric(d["age__years_"], errors="coerce")
d["wbc_raw"] = pd.to_numeric(d["wbc"], errors="coerce")
d["log10wbc"] = np.log10(d["wbc_raw"] / 1000)  # G3-DATA: samakan satuan x10^9/L
for c in ["npm1", "flt3_itd", "tp53", "dnmt3a"]:
    d[c] = (d[c].astype(str).str.upper() == "YES").astype(int)
cyto = d["cytogenetics"].astype(str)
d["karyo_complex"] = (cyto == "Complex Cytogenetics").astype(int)  # monosomi 5/7 tunggal BUKAN monosomal
d.loc[d["cytogenetics"].isna(), "karyo_complex"] = np.nan
d = add_geno(d, (d["runx1"].astype(str).str.upper() == "YES"),
             (d["asxl1"].astype(str).str.upper() == "YES"))
d["cohort"] = "GSE146173"
d["time_unit"] = "hari"
cohorts["GSE146173"] = (d, ["age", "log10wbc", "npm1", "flt3_itd", "tp53",
                            "dnmt3a", "karyo_complex"],
                       "Model B penuh (7 kovariat)")

# 2. TCGA subset A (mutasi cBioPortal + OS tcga-os.csv)
mut = pd.read_csv(BASE + "tcga-mutations-cbioportal-tet2.csv")  # TET2-REBUILD 2026-12-08: 156 kasus, TET2 entrez 54790
osf = pd.read_csv(BASE + "tcga-os.csv")
cli = pd.read_csv(BASE + "tcga-clinical.csv")
osf2 = osf[osf["os_months"].notna() & osf["os_status"].notna()].copy()
A = mut.merge(osf2, on="case", how="inner")
A = A.merge(cli[["case", "age"]], on="case", how="left")
A = A[pd.to_numeric(A["os_months"], errors="coerce") > 0].copy()  # D-28: keluarkan 11 kasus os_months 0,0 (D-C61)
A["time"] = pd.to_numeric(A["os_months"], errors="coerce") * 30.44  # bulan -> hari
A["event"] = A["os_status"].astype(str).str.contains("DECEASED").astype(int)
A["age"] = pd.to_numeric(A["age"], errors="coerce")
for c in ["NPM1", "FLT3", "TP53", "DNMT3A"]:
    A[c.lower()] = pd.to_numeric(A[c], errors="coerce").astype(int)
A = add_geno(A, A["RUNX1"], A["ASXL1"])
A["cohort"] = "TCGA-A"
A["time_unit"] = "hari"
log("TCGA crosstab NPM1 x FLT3 (cek marginal identik 54/54):")
log(pd.crosstab(A["npm1"], A["flt3"]).to_string())
cohorts["TCGA-A"] = (A, ["age", "npm1", "flt3", "tp53", "dnmt3a"],
                    "Model B tanpa WBC dan kariotipe (tidak tersedia di file TCGA)")

# 3. Beat AML 2.0 de novo, level baris (primer) + level subjek (sensitivitas S6)
b = pd.read_csv(BASE + "beataml-prep.csv", low_memory=False,
                keep_default_na=False)
bd = b[b["isDenovo"].astype(str).str.lower().isin(["true", "1"])].copy()
bd = bd[bd["vitalStatus"].astype(str).isin(["Dead", "Alive"])].copy()
bd["time"] = pd.to_numeric(bd["overallSurvival"], errors="coerce")  # D-23: overallSurvival dlm HARI
bd["event"] = (bd["vitalStatus"].astype(str) == "Dead").astype(int)
bd["age"] = pd.to_numeric(bd["ageAtDiagnosis"], errors="coerce")
bd["wbc_raw"] = pd.to_numeric(bd["wbcCount"], errors="coerce")
bd["log10wbc"] = np.log10(bd["wbc_raw"])
bd["npm1"] = (bd["NPM1"].astype(str).str.lower() == "positive").astype(int)
bd["flt3_itd"] = (bd["FLT3-ITD"].astype(str).str.lower() == "positive").astype(int)
for c, src in [("tp53", "TP53"), ("runx1", "RUNX1"), ("asxl1", "ASXL1")]:
    bd[c] = (bd[src].astype(str).str.strip() != "").astype(int)
# DNMT3A dari WES (any variant): dnaseq -> subjek
wes = pd.read_csv(BASE + "beataml_wes_wv1to4_mutations_dbgap.txt",
                  sep="\t", low_memory=False, usecols=["dbgap_sample_id", "symbol"])
dnmt3a_dna = set(wes.loc[wes["symbol"] == "DNMT3A", "dbgap_sample_id"].astype(str))
dmap = b[["dbgap_dnaseq_sample", "dbgap_subject_id"]].copy()
dmap = dmap[dmap["dbgap_dnaseq_sample"].astype(str).str.strip() != ""]
dmap = dmap.drop_duplicates()
subj_dnmt3a = {}
for _, row in dmap.iterrows():
    sid = str(row["dbgap_subject_id"])
    if sid not in subj_dnmt3a:
        subj_dnmt3a[sid] = 0
    if str(row["dbgap_dnaseq_sample"]) in dnmt3a_dna:
        subj_dnmt3a[sid] = 1
bd["dnmt3a"] = bd["dbgap_subject_id"].astype(str).map(subj_dnmt3a)
n_no_dna = int(bd["dnmt3a"].isna().sum())
log(f"Beat AML: subjek tanpa sampel DNA di prep (dnmt3a NA): {n_no_dna} baris")
bd = add_geno(bd, bd["runx1"], bd["asxl1"])
bd["cohort"] = "BeatAML-baris"
bd["time_unit"] = "hari"
cohorts["BeatAML-baris"] = (bd, ["age", "log10wbc", "npm1", "flt3_itd", "tp53",
                                 "dnmt3a"],
                           "Model B tanpa DNMT3A prep (diturunkan dari WES, any-variant) dan tanpa kariotipe")
# level subjek: ANY-ROW D-C1 (mutan bila satu pun baris mutan); kovariat lain baris pertama
_agg = {}
for _c in bd.columns:
    _agg[_c] = "max" if _c in ("runx1", "asxl1", "tp53", "dnmt3a") else "first"
bs = bd.sort_index().groupby("dbgap_subject_id", as_index=False).agg(_agg)
bs = add_geno(bs, bs["runx1"], bs["asxl1"])  # hitung ulang either/geno/double pasca-agregasi
bs["cohort"] = "BeatAML-subjek"
cohorts["BeatAML-subjek"] = (bs, ["age", "log10wbc", "npm1", "flt3_itd", "tp53",
                                  "dnmt3a"],
                            "Sensitivitas S6: level subjek, agregasi baris pertama per subjek (g3c)")

# 4. AMLSG irisan genetik + klinis
import pyreadr
res = pyreadr.read_r(AMLSG + "AMLSG_Clinical_Anon.RData")
clin = res["clinicalData"].copy()
clin["PDID"] = clin["PDID"].astype(str)
gen = pd.read_csv(AMLSG + "AMLSG_Genetic.txt", sep="\t")
log("AMLSG FINAL_CALL non-OK per gen target:")
for gg in ["RUNX1", "ASXL1", "NPM1", "TP53", "DNMT3A", "FLT3"]:
    sub = gen[gen["GENE"] == gg]
    log(f"  {gg}: total baris {len(sub)}, FINAL_CALL: {sub['FINAL_CALL'].value_counts(dropna=False).to_dict()}")
gen_ok = gen[gen["FINAL_CALL"] == "OK"].copy()
def gene_patients(gene):
    return set(gen_ok.loc[gen_ok["GENE"] == gene, "SAMPLE_NAME"].astype(str))
am = clin[clin["PDID"].isin(set(gen["SAMPLE_NAME"].astype(str)))].copy()
am["time"] = pd.to_numeric(am["OS"], errors="coerce")
am["event"] = pd.to_numeric(am["Status"], errors="coerce").astype(int)
am["age"] = pd.to_numeric(am["AOD"], errors="coerce")
am["wbc_raw"] = pd.to_numeric(am["wbc"], errors="coerce")
am["log10wbc"] = np.log10(am["wbc_raw"])
am["npm1"] = pd.to_numeric(am["NPM1"], errors="coerce").astype(int)
am["flt3_itd"] = pd.to_numeric(am["FLT3_ITD"], errors="coerce").astype(int)
am["karyo_complex"] = pd.to_numeric(am["complex"], errors="coerce")
for gg in ["TP53", "DNMT3A"]:
    am[gg.lower()] = am["PDID"].isin(gene_patients(gg)).astype(int)
# cek silang NPM1 klinis vs genetik
npm1_gen = am["PDID"].isin(gene_patients("NPM1")).astype(int)
log(f"AMLSG NPM1 klinis vs genetik: cocok {int((am['npm1'] == npm1_gen).sum())} dari {len(am)}, "
    f"klinis-mut {int(am['npm1'].sum())}, genetik-mut {int(npm1_gen.sum())}")
am = add_geno(am, am["PDID"].isin(gene_patients("RUNX1")),
              am["PDID"].isin(gene_patients("ASXL1")))
am["cohort"] = "AMLSG"
am["time_unit"] = "hari"
cohorts["AMLSG"] = (am, ["age", "log10wbc", "npm1", "flt3_itd", "tp53",
                         "dnmt3a", "karyo_complex"],
                   "Model B penuh (7 kovariat); karyo = kolom complex (monosomal tidak tersedia terpisah); TP53/DNMT3A dari file genetik FINAL_CALL OK")

# 5. GSE37642 RUNX1 saja: primer K-06 (2 dual dikeluarkan), sensitivitas (dual sebagai mutan)
h = pd.read_csv(BASE + "gse37642-gpl96-clinical.csv")
h2 = h[h["os_days"].notna() & h["os_status"].astype(str).isin(["dead", "alive"])].copy()
h2["time"] = pd.to_numeric(h2["os_days"], errors="coerce")
h2["event"] = (h2["os_status"].astype(str) == "dead").astype(int)
h2["age"] = pd.to_numeric(h2["age"], errors="coerce")
h2["runx1_known"] = h2["runx1_mut"].astype(str).isin(["Yes", "No"])
h2["runx1"] = (h2["runx1_mut"].astype(str) == "Yes").astype(int)
h2["fus"] = (h2["runx1t1_fus"].astype(str) == "Yes").astype(int)
hp = h2[h2["runx1_known"] & ~((h2["runx1"] == 1) & (h2["fus"] == 1))].copy()
hp["asxl1"] = 0
hp = add_geno(hp, hp["runx1"], hp["asxl1"])
hp["cohort"] = "GSE37642-primer"
hp["time_unit"] = "hari"
cohorts["GSE37642-primer"] = (hp, ["age"], "Hanya RUNX1; Model B = penyesuaian usia saja (tidak ada NPM1/FLT3/TP53/DNMT3A/WBC/kariotipe di file)")
hs = h2[h2["runx1_known"]].copy()
hs["asxl1"] = 0
hs = add_geno(hs, hs["runx1"], hs["asxl1"])
hs["cohort"] = "GSE37642-sens-dual"
hs["time_unit"] = "hari"
cohorts["GSE37642-sens-dual"] = (hs, ["age"], "Sensitivitas K-06: 2 sampel dual dihitung sebagai mutan (n=370)")
h3 = h2[h2["runx1_known"] & (h2["fus"] == 0)].copy()
h3["asxl1"] = 0
h3 = add_geno(h3, h3["runx1"], h3["asxl1"])
h3["cohort"] = "GSE37642-S3"
h3["time_unit"] = "hari"
cohorts["GSE37642-S3"] = (h3, ["age"], "Sensitivitas S3: semua pembawa fusi dikeluarkan (n=348)")

# ---------------- cek hitungan vs G3-DATA ----------------
expected = {
    "GSE146173": dict(n=205, ev=114, r=34, a=25, dbl=14, eth=45, wt=160),
    "TCGA-A": dict(n=134, ev=92, r=17, a=6, dbl=3, eth=20, wt=114),
    "BeatAML-baris": dict(n=356, ev=169, r=31, a=21, dbl=8, eth=44, wt=312),
    "BeatAML-subjek": dict(n=320, ev=148, r=26, a=20, dbl=7, eth=39, wt=281),
    "AMLSG": dict(n=1379, ev=824, r=133, a=70, dbl=18, eth=185, wt=1194),
    "GSE37642-primer": dict(n=368, ev=276, r=57),
    "GSE37642-sens-dual": dict(n=370, ev=277, r=59),
    "GSE37642-S3": dict(n=348, ev=266, r=57),
}
checks = {}
hard_fail = False
for name, (df, _, _) in cohorts.items():
    got = dict(n=len(df), ev=int(df["event"].sum()),
               r=int(df["runx1"].sum()), a=int(df["asxl1"].sum()),
               dbl=int(df["double"].sum()), eth=int(df["either"].sum()),
               wt=int((df["geno"] == 0).sum()))
    exp = expected[name]
    ok = all(got[k] == exp[k] for k in exp)
    checks[name] = {"got": got, "expected": exp, "match": bool(ok)}
    log(f"CHECK {name}: got={got} expected={exp} match={ok}")
    if not ok and name != "BeatAML-subjek":
        hard_fail = True
    if not ok and name == "BeatAML-subjek":
        log("PERINGATAN: selisih level subjek Beat AML dicatat, analisis tetap jalan "
            "dengan aturan baris pertama per subjek (g3c); selisih 1 subjek 2354 sudah "
            "diketahui di plan terkunci Bagian 13 butir 1.")
with open(os.path.join(OUT, "g3-counts-check.json"), "w") as f:
    json.dump(checks, f, indent=2)
if hard_fail:
    log("HARD FAIL: hitungan tidak cocok dengan G3-DATA. STOP.")
    sys.exit(2)

# ---------------- Cox univariabel + Model B + PH ----------------
t3_rows, t5_rows, ph_rows, geno4_rows = [], [], [], []
tests = [("RUNX1", "runx1"), ("ASXL1", "asxl1"), ("either", "either")]
for name, (df, covs, covnote) in cohorts.items():
    unit = df["time_unit"].iloc[0]
    has_asxl1 = name not in ("GSE37642-primer", "GSE37642-sens-dual", "GSE37642-S3")
    for label, var in tests:
        if label in ("ASXL1", "either") and not has_asxl1:
            continue
        sub = df[["time", "event", var]].dropna()
        cph = cox_fit(sub, "time", "event", [var])
        hr, lo, hi, p = hr_row(cph, var)
        t3_rows.append(dict(cohort=name, test=label, n=len(sub),
                            events=int(sub["event"].sum()),
                            n_exposed=int(sub[var].sum()),
                            events_exposed=int(sub.loc[sub[var] == 1, "event"].sum()),
                            hr=hr, ci_low=lo, ci_high=hi, p=p,
                            time_unit=unit))
        for r in ph_test(cph, sub, "time", "event"):
            ph_rows.append(dict(cohort=name, model=f"univariabel {label}",
                                exposure=label, **r))
    # genotipe 4 level (eksploratori): RUNX1 saja, ASXL1 saja, double vs WT
    if has_asxl1:
        sub = df[["time", "event", "runx1_only", "asxl1_only", "double"]].dropna()
        cph = cox_fit(sub, "time", "event",
                      ["runx1_only", "asxl1_only", "double"])
        for var, lab in [("runx1_only", "RUNX1 saja vs WT"),
                         ("asxl1_only", "ASXL1 saja vs WT"),
                         ("double", "double-mutant vs WT")]:
            hr, lo, hi, p = hr_row(cph, var)
            geno4_rows.append(dict(cohort=name, test=lab, n=len(sub),
                                   events=int(sub["event"].sum()),
                                   n_exposed=int(sub[var].sum()),
                                   events_exposed=int(sub.loc[sub[var] == 1, "event"].sum()),
                                   hr=hr, ci_low=lo, ci_high=hi, p=p,
                                   time_unit=unit,
                                   note="EKSPLORATORI"))
    # Model B per uji ko-primer
    for label, var in tests:
        if label in ("ASXL1", "either") and not has_asxl1:
            continue
        cols = [var] + covs
        sub = df[["time", "event"] + cols].dropna()
        npar = len(cols)
        ev = int(sub["event"].sum())
        epv = ev / npar
        used_covs, note = list(covs), covnote
        if epv < 10:
            keep = [c for c in covs if c in ("age", "npm1", "flt3_itd", "flt3")]
            cols2 = [var] + keep
            sub = df[["time", "event"] + cols2].dropna()
            npar = len(cols2); ev = int(sub["event"].sum()); epv = ev / npar
            used_covs = keep
            note = (covnote + " | EPV model penuh <10, dikurangi ke kovariat minimal "
                    "usia + NPM1 + FLT3 (aturan pra-spesifikasi).")
            cols = cols2
        cph = cox_fit(sub, "time", "event", cols)
        hr, lo, hi, p = hr_row(cph, var)
        t5_rows.append(dict(cohort=name, test=label, exposure=var,
                            n_used=len(sub), events_used=ev,
                            n_params=npar, epv=round(epv, 2),
                            hr_adj=hr, ci_low=lo, ci_high=hi, p=p,
                            covariates_used=";".join(used_covs),
                            time_unit=unit, note=note))
        phs = ph_test(cph, sub, "time", "event")
        for r in phs:
            ph_rows.append(dict(cohort=name, model=f"Model B {label}",
                                exposure=label, **r))
        # Remedi PH: bila ada kovariat biner yang melanggar, fit stratifikasi
        viol = [r["covariate"] for r in phs if r["p"] < 0.05]
        log(f"PH {name} Model B {label}: global_p={phs[0]['global_p']:.4g} "
            f"pelanggar={viol}")
        binviol = [v for v in viol if v in ("npm1", "flt3_itd", "flt3", "tp53",
                                            "dnmt3a", "karyo_complex") and v != var]
        if binviol and phs[0]["global_p"] < 0.05:
            sv = binviol[0]
            sub2 = sub.copy()
            cph2 = CoxPHFitter()
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                cph2.fit(sub2, duration_col="time", event_col="event",
                         strata=[sv])
            hr2, lo2, hi2, p2 = hr_row(cph2, var)
            t5_rows.append(dict(cohort=name, test=label + " (stratifikasi PH)",
                                exposure=var, n_used=len(sub2),
                                events_used=int(sub2["event"].sum()),
                                n_params=npar, epv=round(ev / npar, 2),
                                hr_adj=hr2, ci_low=lo2, ci_high=hi2, p=p2,
                                covariates_used=";".join(used_covs),
                                time_unit=unit,
                                note=f"REMEDI PH: stratifikasi atas {sv} "
                                     f"(pelanggar PH, p Schoenfeld <0,05); "
                                     f"model primer tetap dilaporkan apa adanya."))

pd.DataFrame(t3_rows).to_csv(os.path.join(OUT, "g3-cox-per-cohort.csv"), index=False)
pd.DataFrame(t5_rows).to_csv(os.path.join(OUT, "g3-modelb.csv"), index=False)
pd.DataFrame(ph_rows).to_csv(os.path.join(OUT, "g3-ph-tests.csv"), index=False)
pd.DataFrame(geno4_rows).to_csv(os.path.join(OUT, "g3-geno4.csv"), index=False)
log(f"T3 rows: {len(t3_rows)}; T5 rows: {len(t5_rows)}; "
    f"PH rows: {len(ph_rows)}; geno4 rows: {len(geno4_rows)}")

# ---------------- KM: median OS + at risk + log-rank ----------------
km_rows, atrisk_rows, lr_rows = [], [], []
geno_labels = {0: "WT keduanya", 1: "RUNX1 saja", 2: "ASXL1 saja",
               3: "double-mutant"}
for name, (df, covs, _) in cohorts.items():
    unit = df["time_unit"].iloc[0]
    grid = [0, 12, 24, 36, 60, 120] if unit == "bulan" else [0, 365, 730, 1095, 1825, 3650]
    has_asxl1 = name not in ("GSE37642-primer", "GSE37642-sens-dual", "GSE37642-S3")
    groups = [(f"geno {g}", df[df["geno"] == g]) for g in range(4)] if has_asxl1 \
        else [(f"geno 0 (WT)", df[df["geno"] == 0]),
              (f"geno 1 (RUNX1-mut)", df[df["geno"] == 1])]
    if has_asxl1:
        groups += [("either vs WT: either", df[df["either"] == 1]),
                   ("either vs WT: WT", df[df["either"] == 0])]
    for glab, gdf in groups:
        med, lo, hi = km_median(gdf, "time", "event")
        med_m = med / 30.44 if unit == "hari" else med
        lo_m = lo / 30.44 if unit == "hari" else lo
        hi_m = hi / 30.44 if unit == "hari" else hi
        km_rows.append(dict(cohort=name, group=glab, n=len(gdf),
                            events=int(gdf["event"].sum()),
                            median_os=med, median_ci_low=lo, median_ci_high=hi,
                            median_os_bulan=med_m, median_ci_low_bulan=lo_m,
                            median_ci_high_bulan=hi_m, time_unit=unit))
        for t, n in at_risk(gdf, "time", "event", grid):
            atrisk_rows.append(dict(cohort=name, group=glab, time=t,
                                    at_risk=n, time_unit=unit))
    # log-rank
    if has_asxl1:
        res = multivariate_logrank_test(df["time"], df["geno"], df["event"])
        lr_rows.append(dict(cohort=name, comparison="4 level genotipe",
                            test_statistic=float(res.test_statistic),
                            p=float(res.p_value)))
        res2 = logrank_test(df.loc[df["either"] == 1, "time"],
                            df.loc[df["either"] == 0, "time"],
                            df.loc[df["either"] == 1, "event"],
                            df.loc[df["either"] == 0, "event"])
        lr_rows.append(dict(cohort=name, comparison="either vs WT",
                            test_statistic=float(res2.test_statistic),
                            p=float(res2.p_value)))
    else:
        res2 = logrank_test(df.loc[df["runx1"] == 1, "time"],
                            df.loc[df["runx1"] == 0, "time"],
                            df.loc[df["runx1"] == 1, "event"],
                            df.loc[df["runx1"] == 0, "event"])
        lr_rows.append(dict(cohort=name, comparison="RUNX1-mut vs WT",
                            test_statistic=float(res2.test_statistic),
                            p=float(res2.p_value)))
pd.DataFrame(km_rows).to_csv(os.path.join(OUT, "g3-km-medians.csv"), index=False)
pd.DataFrame(atrisk_rows).to_csv(os.path.join(OUT, "g3-km-atrisk.csv"), index=False)
pd.DataFrame(lr_rows).to_csv(os.path.join(OUT, "g3-logrank.csv"), index=False)
log("KM rows: %d; at-risk rows: %d; log-rank rows: %d"
    % (len(km_rows), len(atrisk_rows), len(lr_rows)))

# ---------------- ringkasan JSON ----------------
summary = {
    "t3": t3_rows, "t5": t5_rows,
    "ph_violations": [r for r in ph_rows if r["p"] < 0.05],
    "ph_global": sorted({(r["cohort"], r["model"], r["global_p"]) for r in ph_rows}),
    "logrank": lr_rows,
}
with open(os.path.join(OUT, "g3-cox-summary.json"), "w") as f:
    json.dump(summary, f, indent=2, default=str)
log("G3-COX SELESAI")
LOG.close()

# ================= G3-COX-REPLACEMENT APPENDIX: meta + Holm + IPD =================
# Skrip utama menutup LOG di akhir; buka log appendix sendiri.
LOG = open(os.path.join(OUT, "g3-cox-repl-appendix.log"), "w")
log("REPL-APPENDIX dimulai (meta fixed/random + Holm + IPD strata + eksploratori)")
import math as _math
from scipy import stats as _st


def _se_ci(_lo, _hi):
    return (_math.log(_hi) - _math.log(_lo)) / (2.0 * 1.96)


def _uni(_df, _col, _label):
    _d = _df[["time", "event", _col]].dropna().copy()
    # D-28: 11 kasus TCGA ber-os_months 0,0 sudah dikeluarkan di hulu (df A
    # terfilter sebelum Cox); TIDAK ada filter time>0 tambahan di sini.
    # Epsilon 0,5 hari TIDAK dipakai sebagai primer (hanya diagnostik, D-C61).
    if len(_d) == 0 or _d[_col].nunique() < 2:
        return None
    _cph = cox_fit(_d, "time", "event", [_col])
    _hr, _lo, _hi, _p = hr_row(_cph, _col)
    return {"cohort": _label, "n": int(len(_d)), "E": int(_d["event"].sum()),
            "n_exp": int(_d[_col].sum()), "E_exp": int(_d["event"][_d[_col] == 1].sum()),
            "logHR": _math.log(_hr), "se": _se_ci(_lo, _hi), "HR": _hr,
            "lo": _lo, "hi": _hi, "p": _p}


def _meta(_rows):
    _k = len(_rows)
    _w = [1.0 / (r["se"] ** 2) for r in _rows]
    _sw = sum(_w)
    _fe = sum(wi * r["logHR"] for wi, r in zip(_w, _rows)) / _sw
    _fese = _math.sqrt(1.0 / _sw)
    _fp = float(2.0 * _st.norm.sf(abs(_fe / _fese)))
    _Q = sum(wi * (r["logHR"] - _fe) ** 2 for wi, r in zip(_w, _rows))
    _df = _k - 1
    _pq = float(_st.chi2.sf(_Q, _df)) if _df > 0 else float("nan")
    _i2 = max(0.0, (_Q - _df) / _Q) * 100.0 if _Q > 0 else 0.0
    _den = _sw - sum(wi * wi for wi in _w) / _sw
    _tau2 = max(0.0, (_Q - _df) / _den) if _den > 0 else 0.0
    _wr = [1.0 / (r["se"] ** 2 + _tau2) for r in _rows]
    _swr = sum(_wr)
    _re = sum(wi * r["logHR"] for wi, r in zip(_wr, _rows)) / _swr
    _rese = _math.sqrt(1.0 / _swr)
    _rp = float(2.0 * _st.norm.sf(abs(_re / _rese)))
    return {"k": _k, "fe_HR": _math.exp(_fe), "fe_lo": _math.exp(_fe - 1.96 * _fese),
            "fe_hi": _math.exp(_fe + 1.96 * _fese), "fe_p": _fp,
            "re_HR": _math.exp(_re), "re_lo": _math.exp(_re - 1.96 * _rese),
            "re_hi": _math.exp(_re + 1.96 * _rese), "re_p": _rp,
            "Q": _Q, "df": _df, "p_Q": _pq, "I2": _i2, "tau2": _tau2}


def _holm(_ps):
    _n = len(_ps)
    _order = sorted(range(_n), key=lambda i: _ps[i])
    _adj = [0.0] * _n
    _run = 0.0
    for _rank, _i in enumerate(_order):
        _run = max(_run, _ps[_i] * (_n - _rank))
        _adj[_i] = min(1.0, _run)
    return _adj


# Verifikasi eksplisit hitungan TCGA pasca-D-28 SEBELUM meta (D-C61)
_tc = cohorts["TCGA-A"][0]
_chk_tc = {"n": int(len(_tc)), "E": int(_tc["event"].sum()), "r": int(_tc["runx1"].sum()),
           "a": int(_tc["asxl1"].sum()), "dbl": int(_tc["double"].sum()),
           "eth": int(_tc["either"].sum()), "wt": int((_tc["geno"] == 0).sum()),
           "r_deaths": int(_tc["event"][_tc["runx1"] == 1].sum()),
           "eth_deaths": int(_tc["event"][_tc["either"] == 1].sum())}
log(f"REPL-CHECK TCGA-A pasca-D-28: {_chk_tc}")
assert _chk_tc == {"n": 134, "E": 92, "r": 17, "a": 6, "dbl": 3, "eth": 20, "wt": 114,
                   "r_deaths": 13, "eth_deaths": 15}, "Hitungan TCGA pasca-D-28 TIDAK COCOK 134/92"

# Verifikasi eksplisit hitungan subjek ANY-ROW SEBELUM meta (D-21)
_bs = cohorts["BeatAML-subjek"][0]
_chk = {"n": int(len(_bs)), "E": int(_bs["event"].sum()), "r": int(_bs["runx1"].sum()),
        "a": int(_bs["asxl1"].sum()), "dbl": int(_bs["double"].sum()),
        "eth": int(_bs["either"].sum()), "wt": int((_bs["geno"] == 0).sum()),
        "r_deaths": int(_bs["event"][_bs["runx1"] == 1].sum()),
        "eth_deaths": int(_bs["event"][_bs["either"] == 1].sum())}
log(f"REPL-CHECK BeatAML-subjek ANY-ROW: {_chk}")
assert _chk == {"n": 320, "E": 148, "r": 26, "a": 20, "dbl": 7, "eth": 39, "wt": 281,
                "r_deaths": 16, "eth_deaths": 22}, "Hitungan subjek ANY-ROW TIDAK COCOK 26/39/281"

_COLMAP = {"RUNX1": "runx1", "ASXL1": "asxl1", "either": "either"}
_SETS = {
    "primer-subjek": {"RUNX1": ["GSE146173", "TCGA-A", "BeatAML-subjek", "AMLSG", "GSE37642-primer"],
                      "ASXL1": ["GSE146173", "TCGA-A", "BeatAML-subjek", "AMLSG"],
                      "either": ["GSE146173", "TCGA-A", "BeatAML-subjek", "AMLSG"]},
    "pembanding-baris": {"RUNX1": ["GSE146173", "TCGA-A", "BeatAML-baris", "AMLSG", "GSE37642-primer"],
                         "ASXL1": ["GSE146173", "TCGA-A", "BeatAML-baris", "AMLSG"],
                         "either": ["GSE146173", "TCGA-A", "BeatAML-baris", "AMLSG"]},
    "3kohort-subjek": {"RUNX1": ["GSE146173", "TCGA-A", "BeatAML-subjek"],
                       "ASXL1": ["GSE146173", "TCGA-A", "BeatAML-subjek"],
                       "either": ["GSE146173", "TCGA-A", "BeatAML-subjek"]},
    "3kohort-baris": {"RUNX1": ["GSE146173", "TCGA-A", "BeatAML-baris"],
                      "ASXL1": ["GSE146173", "TCGA-A", "BeatAML-baris"],
                      "either": ["GSE146173", "TCGA-A", "BeatAML-baris"]},
}
_meta_rows = []
_percohort_meta = []
for _setname, _sets in _SETS.items():
    for _test, _keys in _sets.items():
        _col = _COLMAP[_test]
        _rs = []
        for _k in _keys:
            _r = _uni(cohorts[_k][0], _col, _k)
            assert _r is not None, f"uni gagal {_test} {_k}"
            _rs.append(_r)
            _percohort_meta.append({"set": _setname, "test": _test, **_r})
        _m = _meta(_rs)
        _n_tot = sum(r["n"] for r in _rs)
        _e_tot = sum(r["E"] for r in _rs)
        _meta_rows.append({"set": _setname, "test": _test, "n_total": _n_tot, "E_total": _e_tot, **_m})
        log(f"REPL-META {_setname} {_test}: k={_m['k']} n={_n_tot} E={_e_tot} "
            f"FE HR={_m['fe_HR']:.4f} ({_m['fe_lo']:.4f}-{_m['fe_hi']:.4f}) p={_m['fe_p']:.4g} "
            f"RE HR={_m['re_HR']:.4f} Q={_m['Q']:.3f} df={_m['df']} pQ={_m['p_Q']:.4g} I2={_m['I2']:.1f}%")

# Holm PRIMER: atas 3 nilai p mentah fixed-effect set primer-subjek (plan seksi 7)
_prim = [r for r in _meta_rows if r["set"] == "primer-subjek"]
assert [r["test"] for r in _prim] == ["RUNX1", "ASXL1", "either"]
_holm_prim = _holm([r["fe_p"] for r in _prim])
for _r, _hp in zip(_prim, _holm_prim):
    _r["p_holm"] = _hp
    log(f"REPL-HOLM primer {_r['test']}: p mentah={_r['fe_p']:.4g} Holm-adjusted={_hp:.4g}")
for _r in _meta_rows:
    _r.setdefault("p_holm", float("nan"))

# Meta atas Model B (pendukung, dibaca dari CSV yang baru ditulis skrip utama)
_mb = pd.read_csv(os.path.join(OUT, "g3-modelb.csv"))
_mb_rows = []
for _test in ["RUNX1", "ASXL1", "either"]:
    _keys = _SETS["primer-subjek"][_test]
    _rs = []
    for _k in _keys:
        _sel = _mb[(_mb["cohort"] == _k) & (_mb["test"] == _test)]
        assert len(_sel) == 1, f"ModelB baris tidak unik: {_test} {_k} -> {len(_sel)}"
        _row = _sel.iloc[0]
        _rs.append({"cohort": _k, "n": int(_row["n_used"]), "E": int(_row["events_used"]),
                    "n_exp": float("nan"), "E_exp": float("nan"),
                    "logHR": _math.log(float(_row["hr_adj"])),
                    "se": _se_ci(float(_row["ci_low"]), float(_row["ci_high"])),
                    "HR": float(_row["hr_adj"]), "lo": float(_row["ci_low"]),
                    "hi": float(_row["ci_high"]), "p": float(_row["p"])})
    _m = _meta(_rs)
    _mb_rows.append({"set": "primer-subjek-ModelB", "test": _test,
                     "n_total": sum(r["n"] for r in _rs), "E_total": sum(r["E"] for r in _rs), **_m})
_holm_mb = _holm([r["fe_p"] for r in _mb_rows])
for _r, _hp in zip(_mb_rows, _holm_mb):
    _r["p_holm"] = _hp
    log(f"REPL-HOLM ModelB {_r['test']}: p mentah={_r['fe_p']:.4g} Holm-adjusted={_hp:.4g}")

# ---- Pooled IPD dengan strata kohort ----
def _ipd_frame(_keys):
    _fr = []
    for _k in _keys:
        _d = cohorts[_k][0]
        _flt = _d["flt3"] if "flt3" in _d.columns else (_d["flt3_itd"] if "flt3_itd" in _d.columns else pd.Series(np.nan, index=_d.index))
        _dd = pd.DataFrame({
            "time": pd.to_numeric(_d["time"], errors="coerce"),
            "event": pd.to_numeric(_d["event"], errors="coerce"),
            "runx1": pd.to_numeric(_d["runx1"], errors="coerce"),
            "asxl1": pd.to_numeric(_d["asxl1"], errors="coerce"),
            "either": pd.to_numeric(_d["either"], errors="coerce"),
            "double": pd.to_numeric(_d["double"], errors="coerce"),
            "age": pd.to_numeric(_d["age"], errors="coerce") if "age" in _d.columns else np.nan,
            "npm1": pd.to_numeric(_d["npm1"], errors="coerce") if "npm1" in _d.columns else np.nan,
            "flt3": pd.to_numeric(_flt, errors="coerce"),
            "tp53": pd.to_numeric(_d["tp53"], errors="coerce") if "tp53" in _d.columns else np.nan,
            "cohort": _k})
        _fr.append(_dd)
    return pd.concat(_fr, ignore_index=True)


def _ipd_fit(_df, _exp, _covs, _label):
    _use = _df[["time", "event", "cohort", _exp] + _covs].dropna().copy()
    _cph = CoxPHFitter()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        _cph.fit(_use, duration_col="time", event_col="event", strata=["cohort"])
    _hr, _lo, _hi, _p = hr_row(_cph, _exp)
    _ph = ph_test(_cph, _use[["time", "event", "cohort", _exp] + _covs], "time", "event")
    _gp = _ph[0]["global_p"] if _ph else float("nan")
    return {"model": _label, "exposure": _exp, "n": int(len(_use)), "E": int(_use["event"].sum()),
            "n_exp": int(_use[_exp].sum()), "E_exp": int(_use["event"][_use[_exp] == 1].sum()),
            "covariates": "+".join(_covs) if _covs else "(tidak ada)",
            "HR": _hr, "lo": _lo, "hi": _hi, "p": _p, "ph_global_p": _gp}


_ipd_rows = []
for _test in ["RUNX1", "ASXL1", "either"]:
    _col = _COLMAP[_test]
    _keys5 = _SETS["primer-subjek"][_test]
    _keys4 = [k for k in _keys5 if k != "GSE37642-primer"]
    _df5 = _ipd_frame(_keys5)
    _df4 = _ipd_frame(_keys4)
    _ipd_rows.append(_ipd_fit(_df5, _col, [], f"IPD-univariabel-strata ({len(_keys5)} kohort)"))
    _ipd_rows.append(_ipd_fit(_df5, _col, ["age"], f"IPD-1 strata+usia ({len(_keys5)} kohort)"))
    _ipd_rows.append(_ipd_fit(_df4, _col, ["age", "npm1", "flt3", "tp53"], "IPD-2 strata+usia+NPM1+FLT3+TP53 (4 kohort)"))
for _r in _ipd_rows:
    log(f"REPL-IPD {_r['model']} {_r['exposure']}: n={_r['n']} E={_r['E']} HR={_r['HR']:.4f} "
        f"({_r['lo']:.4f}-{_r['hi']:.4f}) p={_r['p']:.4g} PHglobal={_r['ph_global_p']:.4g}")
_holm_ipd2 = _holm([r["p"] for r in _ipd_rows if r["model"].startswith("IPD-2")])
for _r, _hp in zip([r for r in _ipd_rows if r["model"].startswith("IPD-2")], _holm_ipd2):
    _r["p_holm"] = _hp
for _r in _ipd_rows:
    _r.setdefault("p_holm", float("nan"))

# ---- Eksploratori: double-mutant vs WT + interaksi RUNX1 x ASXL1 ----
_exp_rows = []
for _k in ["GSE146173", "TCGA-A", "BeatAML-subjek", "AMLSG"]:
    _d = cohorts[_k][0]
    _sub = _d[_d["geno"].isin([0, 3])].copy()
    _r = _uni(_sub, "double", _k)
    if _r is not None:
        _exp_rows.append({"analisis": "double-vs-WT univariabel", "cohort": _k, **_r})
_mdbl = _meta([{k: r[k] for k in ("logHR", "se")} for r in _exp_rows])
_exp_rows.append({"analisis": "double-vs-WT META fixed primer-subjek", "cohort": "pooled-4kohort",
                  "n": sum(r["n"] for r in _exp_rows), "E": sum(r["E"] for r in _exp_rows),
                  "n_exp": sum(r["n_exp"] for r in _exp_rows), "E_exp": sum(r["E_exp"] for r in _exp_rows),
                  "logHR": _math.log(_mdbl["fe_HR"]), "se": float("nan"), "HR": _mdbl["fe_HR"],
                  "lo": _mdbl["fe_lo"], "hi": _mdbl["fe_hi"], "p": _mdbl["fe_p"]})
_df4i = _ipd_frame(["GSE146173", "TCGA-A", "BeatAML-subjek", "AMLSG"])
_df4i["inter"] = _df4i["runx1"] * _df4i["asxl1"]
_use = _df4i[["time", "event", "cohort", "runx1", "asxl1", "inter", "age"]].dropna()
_cphi = CoxPHFitter()
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    _cphi.fit(_use, duration_col="time", event_col="event", strata=["cohort"])
_hr_i, _lo_i, _hi_i, _p_i = hr_row(_cphi, "inter")
_exp_rows.append({"analisis": "interaksi RUNX1xASXL1 IPD strata+usia (4 kohort)", "cohort": "pooled-4kohort",
                  "n": int(len(_use)), "E": int(_use["event"].sum()),
                  "n_exp": int(_use["inter"].sum()), "E_exp": int(_use["event"][_use["inter"] == 1].sum()),
                  "logHR": _math.log(_hr_i), "se": _se_ci(_lo_i, _hi_i), "HR": _hr_i,
                  "lo": _lo_i, "hi": _hi_i, "p": _p_i})
log(f"REPL-EKSPLORATORI double META FE HR={_mdbl['fe_HR']:.4f} p={_mdbl['fe_p']:.4g}; "
    f"interaksi HR={_hr_i:.4f} p={_p_i:.4g}")

# ---- Tulis output appendix ----
pd.DataFrame(_percohort_meta).to_csv(os.path.join(OUT, "g3-cox-repl-per-cohort-meta-input.csv"), index=False)
pd.DataFrame(_meta_rows).to_csv(os.path.join(OUT, "g3-cox-repl-meta.csv"), index=False)
pd.DataFrame(_mb_rows).to_csv(os.path.join(OUT, "g3-cox-repl-meta-modelb.csv"), index=False)
pd.DataFrame(_ipd_rows).to_csv(os.path.join(OUT, "g3-cox-repl-ipd.csv"), index=False)
pd.DataFrame(_exp_rows).to_csv(os.path.join(OUT, "g3-cox-repl-exploratory.csv"), index=False)
_counts = {}
for _name, (_dfc, _cv, _nt) in cohorts.items():
    _counts[_name] = {"n": int(len(_dfc)), "E": int(_dfc["event"].sum()),
                      "runx1": int(_dfc["runx1"].sum()), "asxl1": int(_dfc["asxl1"].sum()),
                      "double": int(_dfc["double"].sum()), "either": int(_dfc["either"].sum()),
                      "wt": int((_dfc["geno"] == 0).sum())}
_summary = {
    "pekerja": "G3-COX-REPLACEMENT",
    "deviasi_diperbaiki": ["D-21 ANY-ROW subjek Beat AML 26/39/281 (bukan first-row 25/38/282)",
                           "D-23 waktu Beat AML overallSurvival hari (bukan os_days)",
                           "D-28 TCGA os_months 0,0 dikeluarkan dari semua Cox (n 134/E 92; pooled RUNX1 subjek 2406/1454, baris 2442/1475)",
                           "GSE146173 log10wbc wbc/1000", "GSE146173 karyo complex-only",
                           "TCGA bulan x30,44 ke hari", "ph_test robust lifelines"],
    "counts": _counts,
    "meta_primer": [{k: r[k] for k in ("set", "test", "n_total", "E_total", "k", "fe_HR", "fe_lo", "fe_hi",
                                       "fe_p", "re_HR", "re_lo", "re_hi", "re_p", "Q", "df", "p_Q", "I2",
                                       "tau2", "p_holm")} for r in _prim],
    "meta_modelb_primer": _mb_rows,
    "ipd": _ipd_rows,
    "lifelines": __import__("lifelines").__version__,
}
with open(os.path.join(OUT, "g3-cox-repl-summary.json"), "w") as _f:
    json.dump(_summary, _f, indent=2)
log("REPL-APPENDIX SELESAI")
LOG.close()
