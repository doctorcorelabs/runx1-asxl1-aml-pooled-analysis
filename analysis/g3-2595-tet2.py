# NOTE (repo adaptation, 2026-12-08): path constants adapted from muse-5
# absolute paths (/data/home/icksh-p1/...) to repo-relative paths.
# Logic unchanged. Original muse-5 SHA256: d2675e6fc4835722bb694e97e9786ce04b28d989426540afc666e63818711579
"""G3-2595-TET2: re-run eksklusi ambiguous-lineage subjek 2595 / ketiga subjek
atas data TCGA rebuild (tet2, 156 kasus). Metode = repair-g3-subj2595.md seksi (b)
+ rantai kanonis g3-cox-repl.py: Cox univariabel lifelines per kohort Beat AML
level subjek, lalu meta fixed-effect inverse-variance (SE dari CI) + Holm.
Per kohort lain diambil dari g3-cox-per-cohort.csv (lama vs tet2); HANYA TCGA
berubah. Validasi: (A) baseline lama harus reproduksi meta lama 1.6879/1.5984/
1.5308; (B) eksklusi lama harus reproduksi repair note 1.689/1.599/1.532 dan
1.687/1.597/1.530. TIDAK mengubah berkas proyek lain; output ke OUT tet2.
"""
import json, math, os, warnings
import numpy as np, pandas as pd
from lifelines import CoxPHFitter
from scipy import stats as _st

from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
BASE = str(ROOT / "data" / "processed") + "/"
OLD = str(ROOT / "data" / "processed" / "g3-repl-20261120") + "/"
NEW = str(ROOT / "out" / "g3-repl-tet2-20261208") + "/"
OUT = NEW
LOG = open(os.path.join(OUT, "g3-2595-tet2.log"), "w")
def log(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.write(s + "\n"); LOG.flush()

def cox_fit(df, duration, event, cols):
    cph = CoxPHFitter()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        cph.fit(df[[duration, event] + cols], duration_col=duration, event_col=event)
    return cph
def hr_row(cph, var):
    s = cph.summary.loc[var]
    return float(np.exp(s["coef"])), float(np.exp(s["coef lower 95%"])), float(np.exp(s["coef upper 95%"])), float(s["p"])
def add_geno(df, r, a):
    df = df.copy()
    df["runx1"] = r.astype(int); df["asxl1"] = a.astype(int)
    df["either"] = ((df["runx1"] == 1) | (df["asxl1"] == 1)).astype(int)
    df["geno"] = np.where((df["runx1"] == 1) & (df["asxl1"] == 1), 3,
                  np.where(df["runx1"] == 1, 1, np.where(df["asxl1"] == 1, 2, 0)))
    df["runx1_only"] = (df["geno"] == 1).astype(int)
    df["asxl1_only"] = (df["geno"] == 2).astype(int)
    df["double"] = (df["geno"] == 3).astype(int)
    return df
def _se_ci(lo, hi): return (math.log(hi) - math.log(lo)) / (2.0 * 1.96)
def _meta(rows):
    k = len(rows); w = [1.0 / (r["se"] ** 2) for r in rows]; sw = sum(w)
    fe = sum(wi * r["logHR"] for wi, r in zip(w, rows)) / sw
    fese = math.sqrt(1.0 / sw); fp = float(2.0 * _st.norm.sf(abs(fe / fese)))
    Q = sum(wi * (r["logHR"] - fe) ** 2 for wi, r in zip(w, rows)); df = k - 1
    pq = float(_st.chi2.sf(Q, df)) if df > 0 else float("nan")
    i2 = max(0.0, (Q - df) / Q) * 100.0 if Q > 0 else 0.0
    return {"k": k, "fe_HR": math.exp(fe), "fe_lo": math.exp(fe - 1.96 * fese),
            "fe_hi": math.exp(fe + 1.96 * fese), "fe_p": fp, "Q": Q, "df": df, "p_Q": pq, "I2": i2}
def _holm(ps):
    n = len(ps); order = sorted(range(n), key=lambda i: ps[i]); adj = [0.0] * n; run = 0.0
    for rank, i in enumerate(order):
        run = max(run, ps[i] * (n - rank)); adj[i] = min(1.0, run)
    return adj

log("G3-2595-TET2 dimulai (eksklusi ambiguous-lineage atas data TCGA rebuild)")
# ---- Beat AML level subjek, konstruksi identik g3-sens-ipd2-flt3-tet2.py ----
b = pd.read_csv(BASE + "beataml-prep.csv", low_memory=False, keep_default_na=False)
bd = b[b["isDenovo"].astype(str).str.lower().isin(["true", "1"])].copy()
bd = bd[bd["vitalStatus"].astype(str).isin(["Dead", "Alive"])].copy()
bd["time"] = pd.to_numeric(bd["overallSurvival"], errors="coerce")
bd["event"] = (bd["vitalStatus"].astype(str) == "Dead").astype(int)
bd["age"] = pd.to_numeric(bd["ageAtDiagnosis"], errors="coerce")
bd["wbc_raw"] = pd.to_numeric(bd["wbcCount"], errors="coerce")
bd["log10wbc"] = np.log10(bd["wbc_raw"])
bd["npm1"] = (bd["NPM1"].astype(str).str.lower() == "positive").astype(int)
bd["flt3_itd"] = (bd["FLT3-ITD"].astype(str).str.lower() == "positive").astype(int)
for c, src in [("tp53", "TP53"), ("runx1", "RUNX1"), ("asxl1", "ASXL1")]:
    bd[c] = (bd[src].astype(str).str.strip() != "").astype(int)
wes = pd.read_csv(BASE + "beataml_wes_wv1to4_mutations_dbgap.txt",
                  sep="\t", low_memory=False, usecols=["dbgap_sample_id", "symbol"])
dnmt3a_dna = set(wes.loc[wes["symbol"] == "DNMT3A", "dbgap_sample_id"].astype(str))
dmap = b[["dbgap_dnaseq_sample", "dbgap_subject_id"]].copy()
dmap = dmap[dmap["dbgap_dnaseq_sample"].astype(str).str.strip() != ""].drop_duplicates()
subj_dnmt3a = {}
for _, row in dmap.iterrows():
    sid = str(row["dbgap_subject_id"])
    if sid not in subj_dnmt3a: subj_dnmt3a[sid] = 0
    if str(row["dbgap_dnaseq_sample"]) in dnmt3a_dna: subj_dnmt3a[sid] = 1
bd["dnmt3a"] = bd["dbgap_subject_id"].astype(str).map(subj_dnmt3a)
bd = add_geno(bd, bd["runx1"], bd["asxl1"])
_agg = {}
for _c in bd.columns:
    _agg[_c] = "max" if _c in ("runx1", "asxl1", "tp53", "dnmt3a") else "first"
bs = bd.sort_index().groupby("dbgap_subject_id", as_index=False).agg(_agg)
bs = add_geno(bs, bs["runx1"], bs["asxl1"])
log("BeatAML-subjek frame: n=%d E=%d r=%d a=%d eth=%d wt=%d" % (len(bs), int(bs["event"].sum()),
    int(bs["runx1"].sum()), int(bs["asxl1"].sum()), int(bs["either"].sum()), int((bs["geno"] == 0).sum())))
bs["sid_str"] = bs["dbgap_subject_id"].astype(str)
for sid in ["2595", "2606", "2664"]:
    _r = bs[bs["sid_str"] == sid]
    assert len(_r) == 1, "subjek %s: baris=%d" % (sid, len(_r))
    _r = _r.iloc[0]
    log("Subjek %s: time=%s event=%d runx1=%d asxl1=%d" % (sid, _r["time"], int(_r["event"]), int(_r["runx1"]), int(_r["asxl1"])))

def uni(df, col):
    d = df[["time", "event", col]].dropna().copy()
    cph = cox_fit(d, "time", "event", [col])
    hr, lo, hi, p = hr_row(cph, col)
    return {"n": int(len(d)), "E": int(d["event"].sum()), "n_exp": int(d[col].sum()),
            "E_exp": int(d["event"][d[col] == 1].sum()), "logHR": math.log(hr),
            "se": _se_ci(lo, hi), "HR": hr, "lo": lo, "hi": hi, "p": p}

SETS = {"RUNX1": ["GSE146173", "TCGA-A", "BeatAML-subjek", "AMLSG", "GSE37642-primer"],
        "ASXL1": ["GSE146173", "TCGA-A", "BeatAML-subjek", "AMLSG"],
        "either": ["GSE146173", "TCGA-A", "BeatAML-subjek", "AMLSG"]}
COLMAP = {"RUNX1": "runx1", "ASXL1": "asxl1", "either": "either"}
old_pc = pd.read_csv(os.path.join(OLD, "g3-cox-per-cohort.csv"))
new_pc = pd.read_csv(os.path.join(NEW, "g3-cox-per-cohort.csv"))
_m = old_pc.merge(new_pc, on=["cohort", "test"], suffixes=("_old", "_new"))
_diff = _m[(_m["hr_old"] != _m["hr_new"]) | (_m["ci_low_old"] != _m["ci_low_new"])]
log("Per-cohort rows berubah lama->baru: %d (kohort: %s)" % (len(_diff), sorted(set(_diff["cohort"]))))
assert set(_diff["cohort"]) == {"TCGA-A"}, "perubahan di luar TCGA!"

variants = {"baseline": [], "excl-2595": ["2595"], "excl-all3": ["2595", "2606", "2664"]}
beat_fits = {}
for vname, drop in variants.items():
    sub = bs[~bs["sid_str"].isin(drop)].copy() if drop else bs
    beat_fits[vname] = {}
    for test, col in COLMAP.items():
        beat_fits[vname][test] = uni(sub, col)
        _f = beat_fits[vname][test]
        log("BEAT-SUBJ %s %s: n=%d E=%d HR=%.4f (%.4f-%.4f) p=%.4g" % (vname, test, _f["n"], _f["E"], _f["HR"], _f["lo"], _f["hi"], _f["p"]))

def pool(pc, vname):
    out = {}
    for test, keys in SETS.items():
        rows = []
        n_tot = 0; e_tot = 0
        for k in keys:
            if k == "BeatAML-subjek":
                f = beat_fits[vname][test]
                rows.append({"cohort": k, "logHR": f["logHR"], "se": f["se"]})
                n_tot += f["n"]; e_tot += f["E"]
            else:
                sel = pc[(pc["cohort"] == k) & (pc["test"] == test)]
                assert len(sel) == 1, (k, test, len(sel))
                r = sel.iloc[0]
                rows.append({"cohort": k, "logHR": math.log(float(r["hr"])), "se": _se_ci(float(r["ci_low"]), float(r["ci_high"]))})
                n_tot += int(r["n"]); e_tot += int(r["events"])
        m = _meta(rows)
        m["n_total"] = n_tot; m["E_total"] = e_tot
        out[test] = m
    ps = [out[t]["fe_p"] for t in ["RUNX1", "ASXL1", "either"]]
    holm = _holm(ps)
    for t, h in zip(["RUNX1", "ASXL1", "either"], holm):
        out[t]["p_holm"] = h
    return out

results = {}
for tag, pc in [("old", old_pc), ("new", new_pc)]:
    for vname in variants:
        pooled = pool(pc, vname)
        results["%s-%s" % (tag, vname)] = pooled
        for t in ["RUNX1", "ASXL1", "either"]:
            m = pooled[t]
            log("POOL-%s-%s %s: n=%d E=%d FE HR=%.4f (%.4f-%.4f) p=%.4g Holm=%.4g Q=%.3f I2=%.1f%%" % (
                tag, vname, t, m["n_total"], m["E_total"], m["fe_HR"], m["fe_lo"], m["fe_hi"], m["fe_p"], m["p_holm"], m["Q"], m["I2"]))

exp_old = {"RUNX1": 1.6879421717502259, "ASXL1": 1.5983751189814774, "either": 1.5307983428965568}
for t, exp in exp_old.items():
    got = results["old-baseline"][t]["fe_HR"]
    log("VALIDASI-A %s: hitung=%.7f terbitan=%.7f selisih=%.2e %s" % (t, got, exp, abs(got - exp), "LOLOS" if abs(got - exp) < 1e-6 else "GAGAL"))
    assert abs(got - exp) < 1e-6, "validasi A gagal %s" % t
exp_b = {"excl-2595": {"RUNX1": 1.689, "ASXL1": 1.599, "either": 1.532},
         "excl-all3": {"RUNX1": 1.687, "ASXL1": 1.597, "either": 1.530}}
for vname, exps in exp_b.items():
    for t, exp in exps.items():
        got = results["old-" + vname][t]["fe_HR"]
        log("VALIDASI-B %s %s: hitung=%.4f repair-note=%.3f pembulatan-3desimal=%s" % (vname, t, got, exp, "LOLOS" if round(got, 3) == exp else "GAGAL"))
        assert round(got, 3) == exp, "validasi B gagal %s %s" % (vname, t)
exp_new = {"RUNX1": 1.6930452392441877, "ASXL1": 1.6027380548074281, "either": 1.536590436071621}
for t, exp in exp_new.items():
    got = results["new-baseline"][t]["fe_HR"]
    log("VALIDASI-C %s: hitung=%.7f tet2-meta=%.7f selisih=%.2e %s" % (t, got, exp, abs(got - exp), "LOLOS" if abs(got - exp) < 1e-6 else "GAGAL"))
    assert abs(got - exp) < 1e-6, "validasi C gagal %s" % t
log("SEMUA VALIDASI LOLOS")
json.dump({"beat_fits": beat_fits, "pooled": results}, open(os.path.join(OUT, "g3-2595-tet2.json"), "w"), indent=2, default=float)
log("G3-2595-TET2 SELESAI")
LOG.close()
