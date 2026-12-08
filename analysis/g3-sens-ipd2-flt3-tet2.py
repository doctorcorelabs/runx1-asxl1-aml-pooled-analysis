# NOTE (repo adaptation, 2026-12-08): path constants adapted from muse-5
# absolute paths (/data/home/icksh-p1/...) to repo-relative paths.
# Logic unchanged. Original muse-5 SHA256: f4e404468f94fe2380cb7a55e539b70ff7f4cbe286252c22657fe6f0c9c3a730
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

LOG = open(os.path.join(OUT, "g3-sens-ipd2-flt3.log"), "w")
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
log("G3-COX-REPLACEMENT D-21 ANY-ROW + D-23 overallSurvival(hari) + D-28 TCGA os_months 0,0 dikeluarkan + ph_test robust")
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


# ---- G3-SENS-IPD2-FLT3: sensitivitas IPD-2 terstratifikasi FLT3-ITD ----
# Metode: IPD-2 (strata kohort + usia + NPM1 + FLT3 + TP53, 4 kohort) diulang
# dengan FLT3-ITD sebagai STRATUM (strata kohort + strata FLT3), bukan kovariat.
# Kovariat tersisa: eksposur + usia + NPM1 + TP53. Kasus lengkap sama seperti
# IPD-2 (dropna atas time/event/cohort/eksposur/kovariat/flt3).
# Referensi primer yang harus direproduksi dulu (g3-cox-repl-ipd.csv):
# RUNX1 1,3439 (1,1213-1,6107) p=0,00138; ASXL1 1,3774 (1,0976-1,7286)
# p=0,00571; either 1,3542 (1,1508-1,5935) p=0,0002611; n=1999 E=1150.
log("G3-SENS-IPD2-FLT3-TET2-REBUILD dimulai (stratifikasi FLT3-ITD atas IPD-2; TCGA rebuild 156 kasus)")
_KEYS4 = ["GSE146173", "TCGA-A", "BeatAML-subjek", "AMLSG"]
_COLMAP = {"RUNX1": "runx1", "ASXL1": "asxl1", "either": "either"}
_df4 = _ipd_frame(_KEYS4)
log("IPD-2 frame mentah: n=%d E=%d" % (len(_df4), int(_df4["event"].sum())))
for _k in _KEYS4:
    _s = _df4[_df4["cohort"] == _k]
    log("  kohort %s: n=%d E=%d flt3-mut=%d" % (_k, len(_s), int(_s["event"].sum()), int(_s["flt3"].sum())))

def _fit_strat(_df, _exp, _covs, _label):
    _use = _df[["time", "event", "cohort", "flt3", _exp] + _covs].dropna().copy()
    _cph = CoxPHFitter()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        _cph.fit(_use, duration_col="time", event_col="event",
                 strata=["cohort", "flt3"])
    _hr, _lo, _hi, _p = hr_row(_cph, _exp)
    _ph = ph_test(_cph, _use[["time", "event", "cohort", "flt3", _exp] + _covs],
                  "time", "event")
    _gp = _ph[0]["global_p"] if _ph else float("nan")
    return {"model": _label, "exposure": _exp, "n": int(len(_use)),
            "E": int(_use["event"].sum()),
            "n_exp": int(_use[_exp].sum()),
            "E_exp": int(_use["event"][_use[_exp] == 1].sum()),
            "covariates": "+".join(_covs) if _covs else "(tidak ada)",
            "HR": _hr, "lo": _lo, "hi": _hi, "p": _p, "ph_global_p": _gp}

_rows = []
for _test in ["RUNX1", "ASXL1", "either"]:
    _col = _COLMAP[_test]
    _r0 = _ipd_fit(_df4, _col, ["age", "npm1", "flt3", "tp53"],
                   "IPD-2-reproduksi strata+usia+NPM1+FLT3+TP53 (4 kohort)")
    _rows.append(_r0)
    log("REPRO-IPD2 %s: n=%d E=%d HR=%.4f (%.4f-%.4f) p=%.4g PHglobal=%.4g"
        % (_test, _r0["n"], _r0["E"], _r0["HR"], _r0["lo"], _r0["hi"],
           _r0["p"], _r0["ph_global_p"]))
    _r1 = _fit_strat(_df4, _col, ["age", "npm1", "tp53"],
                     "IPD-2-stratFLT3 strata+kohort+FLT3+usia+NPM1+TP53 (4 kohort)")
    _rows.append(_r1)
    log("SENS-FLT3 %s: n=%d E=%d HR=%.4f (%.4f-%.4f) p=%.4g PHglobal(rank)=%.4g"
        % (_test, _r1["n"], _r1["E"], _r1["HR"], _r1["lo"], _r1["hi"],
           _r1["p"], _r1["ph_global_p"]))
pd.DataFrame(_rows).to_csv(os.path.join(OUT, "g3-sens-ipd2-flt3.csv"),
                           index=False)
_use4 = _df4[["time", "event", "runx1", "asxl1", "either", "age", "npm1",
              "flt3", "tp53", "cohort"]].dropna().copy()
_use4.to_csv(os.path.join(OUT, "g3-sens-ipd2-flt3-ipd.csv"), index=False)
log("IPD lengkap tersimpan: n=%d E=%d (untuk R coxph + cox.zph)"
    % (len(_use4), int(_use4["event"].sum())))
log("G3-SENS-IPD2-FLT3-PY SELESAI")
LOG.close()
