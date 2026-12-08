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

BASE = "/data/home/icksh-p1/data/processed/"
GATES = "/data/home/icksh-p1/data/icksh-gates/"
AMLSG = "/data/home/icksh-p1/data/amls-g/"
OUT = "/data/home/icksh-p1/data/icksh-gates/week2/g3/"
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
    # lifelines 0.30.3: proportional_hazard_test mengembalikan StatisticalResult;
    # test_statistic berupa Series berindeks kovariat, p_value berupa ndarray
    # sebaris dengan urutan Series tersebut.
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        res = proportional_hazard_test(cph, df, time_transform="rank")
    ts = res.test_statistic
    pv = np.asarray(res.p_value).ravel()
    tot = float(ts.sum())
    k = len(ts)
    glob_p = float(1 - stats.chi2.cdf(tot, k)) if k > 0 else float("nan")
    rows = []
    for i, var in enumerate(ts.index):
        rows.append({"covariate": str(var),
                     "test_statistic": float(ts.iloc[i]),
                     "p": float(pv[i]),
                     "global_chi2": tot, "global_df": k, "global_p": glob_p})
    return rows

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
cohorts = {}

# 1. GSE146173 AMLCG-2008
g = pd.read_csv(BASE + "gse146173-clinical.csv")
d = g[g["study"].astype(str) == "AMLCG-2008"].copy()
d["time"] = pd.to_numeric(d["overall_survival__days_"], errors="coerce")
d["event"] = (d["life_status"].astype(str).str.lower() == "dead").astype(int)
d["age"] = pd.to_numeric(d["age__years_"], errors="coerce")
d["wbc_raw"] = pd.to_numeric(d["wbc"], errors="coerce")
d["log10wbc"] = np.log10(d["wbc_raw"])
for c in ["npm1", "flt3_itd", "tp53", "dnmt3a"]:
    d[c] = (d[c].astype(str).str.upper() == "YES").astype(int)
cyto = d["cytogenetics"].astype(str)
d["karyo_complex"] = ((cyto == "Complex Cytogenetics") |
                      cyto.str.contains("monosom", case=False, na=False)).astype(int)
d.loc[d["cytogenetics"].isna(), "karyo_complex"] = np.nan
d = add_geno(d, (d["runx1"].astype(str).str.upper() == "YES"),
             (d["asxl1"].astype(str).str.upper() == "YES"))
d["cohort"] = "GSE146173"
d["time_unit"] = "hari"
cohorts["GSE146173"] = (d, ["age", "log10wbc", "npm1", "flt3_itd", "tp53",
                            "dnmt3a", "karyo_complex"],
                       "Model B penuh (7 kovariat)")

# 2. TCGA subset A (mutasi cBioPortal + OS tcga-os.csv)
mut = pd.read_csv(BASE + "tcga-mutations-cbioportal.csv")
osf = pd.read_csv(BASE + "tcga-os.csv")
cli = pd.read_csv(BASE + "tcga-clinical.csv")
osf2 = osf[osf["os_months"].notna() & osf["os_status"].notna()].copy()
A = mut.merge(osf2, on="case", how="inner")
A = A.merge(cli[["case", "age"]], on="case", how="left")
A["time"] = pd.to_numeric(A["os_months"], errors="coerce")
A["event"] = A["os_status"].astype(str).str.contains("DECEASED").astype(int)
A["age"] = pd.to_numeric(A["age"], errors="coerce")
for c in ["NPM1", "FLT3", "TP53", "DNMT3A"]:
    A[c.lower()] = pd.to_numeric(A[c], errors="coerce").astype(int)
A = add_geno(A, A["RUNX1"], A["ASXL1"])
A["cohort"] = "TCGA-A"
A["time_unit"] = "bulan"
log("TCGA crosstab NPM1 x FLT3 (cek marginal identik 54/54):")
log(pd.crosstab(A["npm1"], A["flt3"]).to_string())
cohorts["TCGA-A"] = (A, ["age", "npm1", "flt3", "tp53", "dnmt3a"],
                    "Model B tanpa WBC dan kariotipe (tidak tersedia di file TCGA)")

# 3. Beat AML 2.0 de novo, level baris (primer) + level subjek (sensitivitas S6)
b = pd.read_csv(BASE + "beataml-prep.csv", low_memory=False,
                keep_default_na=False)
bd = b[b["isDenovo"].astype(str).str.lower().isin(["true", "1"])].copy()
bd = bd[bd["vitalStatus"].astype(str).isin(["Dead", "Alive"])].copy()
bd["time"] = pd.to_numeric(bd["os_days"], errors="coerce")
bd["event"] = (bd["vitalStatus"].astype(str) == "Dead").astype(int)
bd["age"] = pd.to_numeric(bd["ageAtDiagnosis"], errors="coerce")
bd["wbc_raw"] = pd.to_numeric(bd["wbcCount"], errors="coerce")
bd["log10wbc"] = np.log10(bd["wbc_raw"])
bd["npm1"] = (bd["NPM1"].astype(str).str.lower() == "positive").astype(int)
bd["flt3_itd"] = (bd["FLT3-ITD"].astype(str).str.lower() == "positive").astype(int)
for c, src in [("tp53", "TP53"), ("runx1", "RUNX1"), ("asxl1", "ASXL1")]:
    bd[c] = (bd[src].astype(str).str.strip() != "").astype(int)
# DNMT3A dari WES (any variant): dnaseq -> subjek
wes = pd.read_csv("/data/home/icksh-p1/data/beataml/beataml_wes_wv1to4_mutations_dbgap.txt",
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
# level subjek: baris pertama per subjek dalam urutan file (aturan g3c)
bs = bd.sort_index().drop_duplicates(subset=["dbgap_subject_id"], keep="first").copy()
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
    "TCGA-A": dict(n=140, ev=100, r=18, a=6, dbl=3, eth=21, wt=119),
    "BeatAML-baris": dict(n=356, ev=169, r=31, a=21, dbl=8, eth=44, wt=312),
    "BeatAML-subjek": dict(n=320, ev=148, r=25, a=20, dbl=7, eth=38, wt=282),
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
