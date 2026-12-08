# NOTE (repo adaptation, 2026-12-08): path constants adapted from muse-5
# absolute paths (/data/home/icksh-p1/...) to repo-relative paths.
# Logic unchanged. Original muse-5 SHA256: 6eec3690ab9529a11565fc075488b19ecee24716cbf3bcd609f25cca69b5147c
"""G3-COX-PYTHON: hitung ulang independen Cox primer Gate 3 (RUNX1/ASXL1 pooled AML).
Python lifelines 0.30.3. Primer: Beat AML level BARIS (n=356); S6 level subjek ANY-ROW.
Pooled primer: 4 kohort + GSE37642 (RUNX1 saja). Meta FE inverse-variance (primer)
+ DL random effects + IPD Cox strata kohort. Holm atas 3 uji ko-primer.
Output: g3-cox-python.json + g3-cox-python.csv di direktori yang sama.
"""
import json, math, warnings
import numpy as np
import pandas as pd
from lifelines import CoxPHFitter
from lifelines.statistics import proportional_hazard_test
from scipy.stats import norm, chi2

warnings.filterwarnings("ignore")
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
BASE = str(ROOT / "data") + "/"
GATES = str(ROOT / "data" / "processed") + "/"
OUTJ = str(ROOT / "out" / "g3-cox-python.json")
OUTC = str(ROOT / "out" / "g3-cox-python.csv")
DAY = 30.4375  # konversi bulan ke hari (TCGA)

def yes(v):
    if pd.isna(v): return np.nan
    return 1.0 if str(v).strip().upper() in ("YES", "Y", "TRUE", "1", "POSITIVE") else 0.0

def cox(df, cols, label):
    """Cox univariabel/multivariabel. cols[0] = paparan genotipe."""
    d = df[["t", "e"] + cols].dropna().copy()
    for c in cols:
        d[c] = pd.to_numeric(d[c], errors="coerce")
    d = d.dropna()
    res = {"label": label, "n": int(len(d)), "E": int(d["e"].sum()),
           "n_mut": int(d[cols[0]].sum()) if len(d) else 0}
    if len(d) == 0 or d["e"].sum() < 5 or d[cols[0]].nunique() < 2:
        res["error"] = "n/E/mutan tidak cukup"
        return res
    try:
        cph = CoxPHFitter()
        cph.fit(d, duration_col="t", event_col="e")
        s = cph.summary.loc[cols[0]]
        res.update({"logHR": float(s["coef"]), "se": float(s["se(coef)"]),
                    "HR": float(np.exp(s["coef"])),
                    "lo": float(np.exp(s["coef"] - 1.96 * s["se(coef)"])),
                    "hi": float(np.exp(s["coef"] + 1.96 * s["se(coef)"])),
                    "p": float(s["p"]), "converged": bool(cph._model_converged_) if hasattr(cph, "_model_converged_") else None})
        try:
            ph = proportional_hazard_test(cph, d, time_transform="rank")
            res["ph_p_exposure"] = float(ph.summary.loc[cols[0], "p"])
            res["ph_p_global"] = float(ph.test_statistic["p"].iloc[0]) if "p" in ph.test_statistic else None
        except Exception as ex:
            res["ph_error"] = str(ex)[:120]
    except Exception as ex:
        res["error"] = str(ex)[:200]
    return res

# ---------------- 1. GSE146173 ----------------
g = pd.read_csv(BASE + "processed/gse146173-clinical.csv")
g = g[g["study"] == "AMLCG-2008"].copy()
g["t"] = pd.to_numeric(g["overall_survival__days_"], errors="coerce")
g["e"] = (g["life_status"].astype(str).str.lower() == "dead").astype(float)
g = g.dropna(subset=["t"])
g["runx1"] = g["runx1"].map(yes); g["asxl1"] = g["asxl1"].map(yes)
g["either"] = ((g["runx1"] == 1) | (g["asxl1"] == 1)).astype(float)
g["age"] = pd.to_numeric(g["age__years_"], errors="coerce")
g["sex"] = (g["gender"].astype(str).str.lower() == "male").astype(float)
g["logwbc"] = np.log10(pd.to_numeric(g["wbc"], errors="coerce") / 1000.0)
for c in ["npm1", "flt3_itd", "tp53", "dnmt3a"]:
    g[c] = g[c].map(yes)
g["complex"] = np.where(g["cytogenetics"].astype(str) == "Complex Cytogenetics", 1.0,
                        np.where(g["cytogenetics"].astype(str).isin(["NA", "nan"]), np.nan, 0.0))
g["cohort"] = "GSE146173"
GSE = g

# ---------------- 2. TCGA subset A ----------------
mut = pd.read_csv(BASE + "processed/tcga-mutations-cbioportal.csv")
osf = pd.read_csv(BASE + "processed/tcga-os.csv")
clin = pd.read_csv(BASE + "processed/tcga-clinical.csv")
tc = mut.merge(osf, on="case", how="inner")
tc["t"] = pd.to_numeric(tc["os_months"], errors="coerce") * DAY
tc["e"] = tc["os_status"].astype(str).str.startswith("1").astype(float)
tc = tc.dropna(subset=["t"])
tc["runx1"] = pd.to_numeric(tc["RUNX1"], errors="coerce")
tc["asxl1"] = pd.to_numeric(tc["ASXL1"], errors="coerce")
tc["either"] = ((tc["runx1"] == 1) | (tc["asxl1"] == 1)).astype(float)
tc["sex"] = (tc["sex"].astype(str).str.lower() == "male").astype(float)
for c in ["npm1", "tp53", "dnmt3a"]:
    tc[c] = pd.to_numeric(tc[c.upper()], errors="coerce")
tc["flt3_any"] = pd.to_numeric(tc["FLT3"], errors="coerce")
age_map = clin.set_index("case")["age"]
tc["age"] = tc["case"].map(age_map)
tc["age"] = pd.to_numeric(tc["age"], errors="coerce")
tc["logwbc"] = np.nan; tc["complex"] = np.nan; tc["flt3_itd"] = np.nan
tc["cohort"] = "TCGA"
TCGA = tc

# ---------------- 3. Beat AML baris (primer) + subjek (S6) ----------------
prep = pd.read_csv(BASE + "processed/beataml-prep.csv", low_memory=False)
prep = prep.drop_duplicates(subset=["dbgap_rnaseq_sample"], keep="first")  # prep 908 baris, 707 sampel unik: cegah join mengganda
prep = prep.set_index("dbgap_rnaseq_sample")
def beat_cov(df):
    df["age"] = pd.to_numeric(df["ageAtDiagnosis"], errors="coerce")
    df["sex"] = (df["consensus_sex"].astype(str).str.lower() == "male").astype(float)
    df["logwbc"] = np.log10(pd.to_numeric(df["wbcCount"], errors="coerce"))
    df["npm1"] = df["NPM1"].astype(str).str.lower().map({"positive": 1.0, "negative": 0.0})
    df["flt3_itd"] = df["FLT3-ITD"].astype(str).str.lower().map({"positive": 1.0, "negative": 0.0})
    df["tp53"] = df["TP53"].notna() & (df["TP53"].astype(str).str.strip() != "")
    df["tp53"] = df["tp53"].astype(float)
    df["dnmt3a"] = np.nan; df["complex"] = np.nan
    return df

br = pd.read_csv(GATES + "g3c-beataml-subset.csv")
br = br.join(prep[["ageAtDiagnosis", "consensus_sex", "wbcCount", "NPM1", "FLT3-ITD", "TP53"]],
             on="dbgap_rnaseq_sample", rsuffix="_p")
br["t"] = pd.to_numeric(br["overallSurvival"], errors="coerce")  # D-23: overallSurvival = HARI; os_days salah satuan (x30,44)
br["e"] = pd.to_numeric(br["os_event"], errors="coerce")
br = br.dropna(subset=["t", "e"])
br["runx1"] = (br["RUNX1"].notna() & (br["RUNX1"].astype(str).str.strip() != "")).astype(float)
br["asxl1"] = (br["ASXL1"].notna() & (br["ASXL1"].astype(str).str.strip() != "")).astype(float)
br["either"] = ((br["runx1"] == 1) | (br["asxl1"] == 1)).astype(float)
br = beat_cov(br)
br["cohort"] = "BeatAML-row"
BEAT_R = br

sb = pd.read_csv(GATES + "g3c-beataml-subset-subjects.csv")
sb = sb.join(prep[["ageAtDiagnosis", "consensus_sex", "wbcCount", "NPM1", "FLT3-ITD", "TP53"]],
             on="dbgap_rnaseq_sample", rsuffix="_p")
sb["t"] = pd.to_numeric(sb["overallSurvival"], errors="coerce")  # D-23: overallSurvival = HARI
sb["e"] = pd.to_numeric(sb["os_event"], errors="coerce")
sb = sb.dropna(subset=["t", "e"])
sb["runx1"] = pd.to_numeric(sb["cons_r"], errors="coerce")
sb["asxl1"] = pd.to_numeric(sb["cons_a"], errors="coerce")
sb["either"] = ((sb["runx1"] == 1) | (sb["asxl1"] == 1)).astype(float)
sb = beat_cov(sb)
sb["cohort"] = "BeatAML-subj"
BEAT_S = sb

# ---------------- 4. GSE37642 primer (n=368) ----------------
h = pd.read_csv(BASE + "processed/gse37642-gpl96-clinical.csv")
h["t"] = pd.to_numeric(h["os_days"], errors="coerce")
h["e"] = (h["os_status"].astype(str).str.lower() == "dead").astype(float)
h = h.dropna(subset=["t"])
h["runx1_raw"] = h["runx1_mut"].astype(str)
h = h[~h["runx1_raw"].isin(["NA", "nan", "None"])].copy()
dual = (h["runx1_raw"] == "Yes") & (h["runx1t1_fus"].astype(str) == "Yes")
h = h[~dual].copy()
h["runx1"] = (h["runx1_raw"] == "Yes").astype(float)
h["fus_only"] = ((h["runx1_raw"] == "No") & (h["runx1t1_fus"].astype(str) == "Yes")).astype(float)
h["age"] = pd.to_numeric(h["age"], errors="coerce")
h["sex"] = np.nan; h["logwbc"] = np.nan; h["npm1"] = np.nan
h["flt3_itd"] = np.nan; h["tp53"] = np.nan; h["dnmt3a"] = np.nan; h["complex"] = np.nan
h["asxl1"] = np.nan; h["either"] = np.nan
h["cohort"] = "GSE37642"
GSE37 = h
GSE37_S3 = h[h["fus_only"] == 0].copy()  # S3: keluarkan semua fusi

# ---------------- 5. AMLSG ----------------
import pyreadr
r = pyreadr.read_r(str(ROOT / "data" / "raw" / "amls-g" / "AMLSG_Clinical_Anon.RData"))
clinA = list(r.values())[0]
gen = pd.read_csv(str(ROOT / "data" / "raw" / "amls-g" / "AMLSG_Genetic.txt"), sep="\t", low_memory=False)
gen = gen[gen["FINAL_CALL"].astype(str).str.strip() == "OK"].copy()
def gene_flag(gene):
    s = gen[gen["GENE"] == gene].groupby("SAMPLE_NAME").size()
    return s
am = clinA.copy()
am = am.rename(columns={"PDID": "pid"})
for gene, col in [("RUNX1", "runx1"), ("ASXL1", "asxl1"), ("TP53", "tp53"), ("DNMT3A", "dnmt3a")]:
    f = gene_flag(gene)
    am[col] = am["pid"].map(f).notna().astype(float)
am["either"] = ((am["runx1"] == 1) | (am["asxl1"] == 1)).astype(float)
# ONCOGENIC-only (S8)
gen_o = gen[gen["Result"].astype(str).str.strip() == "ONCOGENIC"].copy()
for gene, col in [("RUNX1", "runx1_onc"), ("ASXL1", "asxl1_onc")]:
    f = gen_o[gen_o["GENE"] == gene].groupby("SAMPLE_NAME").size()
    am[col] = am["pid"].map(f).notna().astype(float)
am["either_onc"] = ((am["runx1_onc"] == 1) | (am["asxl1_onc"] == 1)).astype(float)
am["t"] = pd.to_numeric(am["OS"], errors="coerce")
am["e"] = pd.to_numeric(am["Status"], errors="coerce")
am = am.dropna(subset=["t", "e"])
am = am[am["pid"].isin(set(gen["SAMPLE_NAME"]))].copy()  # irisan genetik+klinis
am["age"] = pd.to_numeric(am["AOD"], errors="coerce")
am["sex"] = (am["gender"].astype(str).str.lower().isin(["male", "m", "1"])).astype(float)
am["logwbc"] = np.log10(pd.to_numeric(am["wbc"], errors="coerce"))
am["npm1"] = pd.to_numeric(am["NPM1"], errors="coerce")
am["flt3_itd"] = pd.to_numeric(am["FLT3_ITD"], errors="coerce")
am["complex"] = pd.to_numeric(am["complex"], errors="coerce")
am["cohort"] = "AMLSG"
AMLSG = am
AMLSG_DENOVO = am[am["TypeAML"].astype(str) == "AML"].copy()  # S9

COHORTS = {"GSE146173": GSE, "TCGA": TCGA, "BeatAML-row": BEAT_R,
           "BeatAML-subj": BEAT_S, "GSE37642": GSE37, "AMLSG": AMLSG}

# ---------------- verifikasi ANY-ROW independen (D-21/D-C1) ----------------
# Hitung ulang agregasi subjek LANGSUNG dari file BARIS (bukan dari file subjek),
# lalu bandingkan per-subjek dengan file subjek tertambal. Bukan self-check.
_any = {}
for sid, grp in BEAT_R.groupby("dbgap_subject_id"):
    _any[sid] = {
        "runx1_any": bool(((grp["RUNX1"].notna()) & (grp["RUNX1"].astype(str).str.strip() != "")).any()),
        "asxl1_any": bool(((grp["ASXL1"].notna()) & (grp["ASXL1"].astype(str).str.strip() != "")).any()),
        "n_rows": int(len(grp)),
    }
_subj = BEAT_S.set_index("dbgap_subject_id")
_mismatch = []
for sid, v in _any.items():
    if sid not in _subj.index:
        _mismatch.append((sid, "tidak ada di file subjek"))
        continue
    _r = _subj.loc[sid, "runx1"]; _a = _subj.loc[sid, "asxl1"]
    _r = float(np.ravel(_r)[0]); _a = float(np.ravel(_a)[0])
    if bool(_r == 1) != v["runx1_any"]:
        _mismatch.append((sid, "RUNX1"))
    if bool(_a == 1) != v["asxl1_any"]:
        _mismatch.append((sid, "ASXL1"))
_n_r = sum(1 for v in _any.values() if v["runx1_any"])
_n_a = sum(1 for v in _any.values() if v["asxl1_any"])
_n_e = sum(1 for v in _any.values() if v["runx1_any"] or v["asxl1_any"])
_n_d = sum(1 for v in _any.values() if v["runx1_any"] and v["asxl1_any"])
anyrow_verify = {
    "sumber": "agregasi ANY-ROW dihitung ulang dari g3c-beataml-subset.csv (356 baris) per dbgap_subject_id",
    "n_subjek": len(_any),
    "RUNX1_mut": _n_r, "ASXL1_mut": _n_a, "either": _n_e, "double": _n_d,
    "WT": len(_any) - _n_e,
    "cocok_D-C1_26_39_281": (_n_r, _n_e, len(_any) - _n_e) == (26, 39, 281),
    "mismatch_vs_file_subjek": _mismatch,
    "subjek_2354": _any.get(2354),
    "median_overallSurvival_hari": float(BEAT_R["overallSurvival"].median()),
    "median_os_days_file": float(BEAT_R["os_days"].median()),
}

# ---------------- verifikasi hitungan ----------------
qc = {}
for k, d in COHORTS.items():
    qc[k] = {"n": int(len(d)), "E": int(d["e"].sum()),
             "runx1": int(d["runx1"].sum()), "asxl1": (int(d["asxl1"].sum()) if d["asxl1"].notna().any() else None),
             "either": (int(d["either"].sum()) if d["either"].notna().any() else None)}
EXPECTED = {"GSE146173": (205, 114, 34, 25, 45), "TCGA": (140, 100, 18, 6, 21),
            "BeatAML-row": (356, 169, 31, 21, 44), "BeatAML-subj": (320, 148, 26, 20, 39),
            "GSE37642": (368, 276, 57, None, None), "AMLSG": (1379, 824, 133, 70, 185)}
qc_check = {}
for k, exp in EXPECTED.items():
    got = (qc[k]["n"], qc[k]["E"], qc[k]["runx1"], qc[k]["asxl1"], qc[k]["either"])
    qc_check[k] = {"expected": exp, "got": got, "match": got == exp}

# ---------------- Cox per kohort ----------------
TESTS = [("runx1", "RUNX1"), ("asxl1", "ASXL1"), ("either", "either")]
MODELS = {
    "univ": lambda df, g: [g],
    "A": lambda df, g: [g, "age"] + (["sex"] if df["sex"].notna().any() else []),
    "B": lambda df, g: [g] + [c for c in ["age", "logwbc", "npm1", "flt3_itd", "tp53", "dnmt3a", "complex"]
                          if c in df.columns and df[c].notna().any()],
}
# TCGA: FLT3 apa saja sebagai pengganti FLT3-ITD (label dicatat)
TCGA["flt3_itd"] = TCGA["flt3_any"]
rows = []
per_cohort = {}
for cname, d in COHORTS.items():
    per_cohort[cname] = {}
    for gcol, gname in TESTS:
        if gcol not in d.columns or d[gcol].isna().all():
            continue
        for mname, mfun in MODELS.items():
            cols = mfun(d, gcol)
            r = cox(d, cols, f"{cname}|{gname}|{mname}")
            r.update({"cohort": cname, "test": gname, "model": mname, "cols": cols})
            per_cohort[cname][f"{gname}|{mname}"] = r
            rows.append(r)

def meta(ests):
    """ests: list dict logHR/se. FE + DL RE + Q/I2."""
    ests = [e for e in ests if "logHR" in e and e.get("se") and e["se"] > 0]
    if len(ests) < 2:
        return {"k": len(ests), "error": "kurang dari 2 estimasi"}
    b = np.array([e["logHR"] for e in ests]); se = np.array([e["se"] for e in ests])
    w = 1.0 / se ** 2
    b_fe = float(np.sum(w * b) / np.sum(w)); se_fe = float(np.sqrt(1 / np.sum(w)))
    z = b_fe / se_fe; p = float(2 * norm.sf(abs(z)))
    Q = float(np.sum(w * (b - b_fe) ** 2)); dfree = len(ests) - 1
    pQ = float(chi2.sf(Q, dfree))
    I2 = float(max(0.0, (Q - dfree) / Q) * 100) if Q > 0 else 0.0
    tau2 = max(0.0, (Q - dfree) / (np.sum(w) - np.sum(w ** 2) / np.sum(w)))
    w2 = 1.0 / (se ** 2 + tau2)
    b_re = float(np.sum(w2 * b) / np.sum(w2)); se_re = float(np.sqrt(1 / np.sum(w2)))
    z2 = b_re / se_re; p_re = float(2 * norm.sf(abs(z2)))
    return {"k": len(ests), "FE": {"HR": float(np.exp(b_fe)), "lo": float(np.exp(b_fe - 1.96 * se_fe)),
                                    "hi": float(np.exp(b_fe + 1.96 * se_fe)), "p": p, "logHR": b_fe, "se": se_fe},
            "RE": {"HR": float(np.exp(b_re)), "lo": float(np.exp(b_re - 1.96 * se_re)),
                   "hi": float(np.exp(b_re + 1.96 * se_re)), "p": p_re, "logHR": b_re, "se": se_re,
                   "tau2": float(tau2)},
            "Q": Q, "df": dfree, "p_Q": pQ, "I2": I2}

# meta primer: RUNX1 5 kohort, ASXL1/either 4 kohort (tanpa GSE37642)
META_COHORTS = {"RUNX1": ["GSE146173", "TCGA", "BeatAML-row", "GSE37642", "AMLSG"],
                "ASXL1": ["GSE146173", "TCGA", "BeatAML-row", "AMLSG"],
                "either": ["GSE146173", "TCGA", "BeatAML-row", "AMLSG"]}
pooled = {}
for gname, clist in META_COHORTS.items():
    pooled[gname] = {}
    for mname in ["univ", "A", "B"]:
        ests = []
        for c in clist:
            r = per_cohort.get(c, {}).get(f"{gname}|{mname}")
            if r and "logHR" in r:
                ests.append({"cohort": c, **r})
        pooled[gname][mname] = meta(ests)
        pooled[gname][mname]["cohorts_used"] = [e["cohort"] for e in ests]

# Holm atas 3 p primer (FE univ)
pvals = [(g, pooled[g]["univ"]["FE"]["p"]) for g in ["RUNX1", "ASXL1", "either"]]
srt = sorted(pvals, key=lambda x: x[1])
holm = {}
m = 3
for i, (g, p) in enumerate(srt):
    holm[g] = min(1.0, p * (m - i))
    # penyesuaian monoton Holm
for i in range(1, len(srt)):
    g_prev, g_cur = srt[i - 1][0], srt[i][0]
    holm[g_cur] = max(holm[g_cur], holm[g_prev])
for g in holm:
    pooled[g]["univ"]["FE"]["p_holm"] = holm[g]

# ---------------- IPD pooled strata kohort ----------------
def ipd(dfs, cols_fun, label):
    d = pd.concat(dfs, ignore_index=True)
    out = {}
    for gcol, gname in TESTS:
        if gcol not in d.columns:
            continue
        cols = cols_fun(d, gcol)
        dd = d[["t", "e", "cohort"] + cols].dropna().copy()
        for c in cols:
            dd[c] = pd.to_numeric(dd[c], errors="coerce")
        dd = dd.dropna()
        r = {"label": label, "n": int(len(dd)), "E": int(dd["e"].sum()),
             "n_mut": int(dd[gcol].sum()), "cohorts": sorted(dd["cohort"].unique().tolist())}
        if len(dd) and dd["e"].sum() >= 5 and dd[gcol].nunique() > 1:
            try:
                cph = CoxPHFitter()
                cph.fit(dd, duration_col="t", event_col="e", strata=["cohort"])
                s = cph.summary.loc[gcol]
                r.update({"logHR": float(s["coef"]), "se": float(s["se(coef)"]),
                          "HR": float(np.exp(s["coef"])),
                          "lo": float(np.exp(s["coef"] - 1.96 * s["se(coef)"])),
                          "hi": float(np.exp(s["coef"] + 1.96 * s["se(coef)"])),
                          "p": float(s["p"])})
            except Exception as ex:
                r["error"] = str(ex)[:200]
        out[gname] = r
    return out

IPD_ROW = {
    "univ": ipd([GSE, TCGA, BEAT_R, GSE37, AMLSG], lambda d, g: [g], "IPD-row univ"),
    "A": ipd([GSE, TCGA, BEAT_R, GSE37, AMLSG], lambda d, g: [g, "age"] + (["sex"] if d["sex"].notna().any() else []), "IPD-row A"),
    "B-core": ipd([GSE, TCGA, BEAT_R, GSE37, AMLSG],
                  lambda d, g: [g] + [c for c in ["age", "logwbc", "npm1", "flt3_itd"] if c in d.columns], "IPD-row B-core"),
}
IPD_SUBJ = {
    "univ": ipd([GSE, TCGA, BEAT_S, GSE37, AMLSG], lambda d, g: [g], "IPD-subj univ"),
}

# ---------------- sensitivitas meta univ ----------------
def meta_univ_for(test, cohort_dfs):
    ests = []
    for cname, d in cohort_dfs:
        if test not in d.columns or d[test].isna().all():
            continue
        r = cox(d, [test], f"sens|{cname}|{test}")
        if "logHR" in r:
            ests.append({"cohort": cname, **r})
    return meta(ests)

SENS = {}
# S6: Beat subjek
SENS["S6-subj"] = {
    "RUNX1": meta_univ_for("runx1", [("GSE146173", GSE), ("TCGA", TCGA), ("BeatAML-subj", BEAT_S), ("GSE37642", GSE37), ("AMLSG", AMLSG)]),
    "ASXL1": meta_univ_for("asxl1", [("GSE146173", GSE), ("TCGA", TCGA), ("BeatAML-subj", BEAT_S), ("AMLSG", AMLSG)]),
    "either": meta_univ_for("either", [("GSE146173", GSE), ("TCGA", TCGA), ("BeatAML-subj", BEAT_S), ("AMLSG", AMLSG)]),
}
# S3: GSE37642 tanpa fusi
SENS["S3-nofusion"] = {"RUNX1": meta_univ_for("runx1", [("GSE146173", GSE), ("TCGA", TCGA), ("BeatAML-row", BEAT_R), ("GSE37642-S3", GSE37_S3), ("AMLSG", AMLSG)])}
# S5: ASXL1 tanpa TCGA
SENS["S5-noTCGA"] = {"ASXL1": meta_univ_for("asxl1", [("GSE146173", GSE), ("BeatAML-row", BEAT_R), ("AMLSG", AMLSG)])}
# S8: AMLSG ONCOGENIC-only
am8 = AMLSG.copy()
am8["runx1"] = am8["runx1_onc"]; am8["asxl1"] = am8["asxl1_onc"]; am8["either"] = am8["either_onc"]
SENS["S8-oncogenic"] = {
    "RUNX1": meta_univ_for("runx1", [("GSE146173", GSE), ("TCGA", TCGA), ("BeatAML-row", BEAT_R), ("GSE37642", GSE37), ("AMLSG-onc", am8)]),
    "ASXL1": meta_univ_for("asxl1", [("GSE146173", GSE), ("TCGA", TCGA), ("BeatAML-row", BEAT_R), ("AMLSG-onc", am8)]),
    "either": meta_univ_for("either", [("GSE146173", GSE), ("TCGA", TCGA), ("BeatAML-row", BEAT_R), ("AMLSG-onc", am8)]),
}
# S9: AMLSG de novo saja
SENS["S9-amls-denovo"] = {
    "RUNX1": meta_univ_for("runx1", [("GSE146173", GSE), ("TCGA", TCGA), ("BeatAML-row", BEAT_R), ("GSE37642", GSE37), ("AMLSG-denovo", AMLSG_DENOVO)]),
    "ASXL1": meta_univ_for("asxl1", [("GSE146173", GSE), ("TCGA", TCGA), ("BeatAML-row", BEAT_R), ("AMLSG-denovo", AMLSG_DENOVO)]),
    "either": meta_univ_for("either", [("GSE146173", GSE), ("TCGA", TCGA), ("BeatAML-row", BEAT_R), ("AMLSG-denovo", AMLSG_DENOVO)]),
}

# median OS either vs WT per kohort (KaplanMeier)
from lifelines import KaplanMeierFitter
med = {}
for cname, d in COHORTS.items():
    if "either" not in d.columns or d["either"].isna().all():
        continue
    med[cname] = {}
    for grp, sub in [("either", d[d["either"] == 1]), ("wt", d[d["either"] == 0])]:
        kmf = KaplanMeierFitter()
        try:
            kmf.fit(sub["t"], sub["e"])
            med[cname][grp] = float(kmf.median_survival_time_) if np.isfinite(kmf.median_survival_time_) else None
        except Exception:
            med[cname][grp] = None

result = {"qc_counts": qc, "qc_check": qc_check, "anyrow_verify": anyrow_verify, "per_cohort": per_cohort,
          "pooled_meta": pooled, "holm": holm, "ipd_row": IPD_ROW, "ipd_subj": IPD_SUBJ,
          "sensitivities": SENS, "median_os_days": med,
          "notes": [
              "Primer Beat AML level BARIS (n=356); S6 level subjek ANY-ROW (n=320).",
              "GSE37642 primer n=368: NA dikeluarkan, 2 dual mutasi+fusi dikeluarkan; 20 fusi-saja masuk kelompok referensi non-mutan; S3 mengeluarkan semua fusi (n=348).",
              "TCGA: FLT3 apa saja dipakai sebagai pengganti FLT3-ITD di Model B (label FLT3-any); usia hanya 104/140 sehingga Model B TCGA complete-case n=104.",
              "AMLSG: TP53/DNMT3A diturunkan dari file genetik (baris varian FINAL_CALL OK per pasien), bukan file klinis; AOD dipakai sebagai usia (label belum terkonfirmasi).",
              "Model B per kohort memakai kovariat yang tersedia saja; Model A = usia + jenis kelamin bila tersedia.",
              "IPD B-core = usia + logWBC + NPM1 + FLT3-ITD (complete-case; kohort tanpa kovariat itu keluar dari model).",
              "OS TCGA dikonversi bulan ke hari x30,4375; OS Beat AML = overallSurvival (HARI, D-23); os_days file g3c SALAH satuan (x30,44) dan TIDAK dipakai.",
              "D-21/D-C1: agregasi subjek ANY-ROW diverifikasi independen dari file baris (lihat anyrow_verify).",
              "Satuan WBC diseragamkan ke x10^9/L (GSE146173 dibagi 1000) sebelum log10.",
          ]}
with open(OUTJ, "w") as f:
    json.dump(result, f, indent=1, default=str)

# CSV ringkas: per-kohort + meta + IPD
crows = []
for r in rows:
    crows.append({"analisis": "per-kohort", "cohort": r["cohort"], "test": r["test"], "model": r["model"],
                  "n": r["n"], "E": r["E"], "n_mut": r["n_mut"],
                  "HR": r.get("HR"), "lo": r.get("lo"), "hi": r.get("hi"), "p": r.get("p"),
                  "se_logHR": r.get("se"), "ph_p": r.get("ph_p_exposure"), "error": r.get("error", "")})
for gname, mm in pooled.items():
    for mname, m in mm.items():
        if "FE" in m:
            crows.append({"analisis": "meta-pooled", "cohort": "pooled-" + gname, "test": gname, "model": mname,
                          "n": "", "E": "", "n_mut": "", "HR": m["FE"]["HR"], "lo": m["FE"]["lo"], "hi": m["FE"]["hi"],
                          "p": m["FE"]["p"], "se_logHR": m["FE"]["se"], "ph_p": "",
                          "error": f"FE p_holm={m['FE'].get('p_holm','')} Q={m.get('Q')} I2={m.get('I2')} p_Q={m.get('p_Q')} RE_HR={m['RE']['HR']} RE_p={m['RE']['p']}"})
for mname, tests in IPD_ROW.items():
    for gname, r in tests.items():
        crows.append({"analisis": "IPD-strata", "cohort": "pooled-IPD-row", "test": gname, "model": mname,
                      "n": r["n"], "E": r["E"], "n_mut": r["n_mut"], "HR": r.get("HR"), "lo": r.get("lo"),
                      "hi": r.get("hi"), "p": r.get("p"), "se_logHR": r.get("se"), "ph_p": "", "error": r.get("error", "")})
for sname, tests in SENS.items():
    for gname, m in tests.items():
        if "FE" in m:
            crows.append({"analisis": "sens-" + sname, "cohort": "pooled", "test": gname, "model": "univ",
                          "n": "", "E": "", "n_mut": "", "HR": m["FE"]["HR"], "lo": m["FE"]["lo"], "hi": m["FE"]["hi"],
                          "p": m["FE"]["p"], "se_logHR": m["FE"]["se"], "ph_p": "",
                          "error": f"Q={m.get('Q')} I2={m.get('I2')} RE_HR={m['RE']['HR']} RE_p={m['RE']['p']}"})
pd.DataFrame(crows).to_csv(OUTC, index=False)
print("QC_CHECK:", json.dumps(qc_check))
print("HOLM:", json.dumps(holm))
for gname in ["RUNX1", "ASXL1", "either"]:
    fe = pooled[gname]["univ"]["FE"]
    print(f"POOLED-UNIV {gname}: HR={fe['HR']:.3f} {fe['lo']:.3f}-{fe['hi']:.3f} p={fe['p']:.4g} p_holm={fe.get('p_holm')} I2={pooled[gname]['univ'].get('I2'):.1f}")
print("ROWS_CSV:", len(crows))
print("DONE", OUTJ, OUTC)
