#!/usr/bin/env python3
"""G3-COX-REPLACEMENT driver (D-C48).

Menambal /data/home/icksh-p1/scripts/week2/g3-cox.py (pekerja lama, ERRORED)
menjadi g3-cox-repl.py lalu menjalankannya. TIDAK mengubah file lama.
Perbaikan wajib D-C48:
  D-21: agregasi Beat AML level subjek FIRST-ROW -> ANY-ROW (mutan bila satu
        pun baris mutan); ekspektasi cek hitungan 25/38/282 -> 26/39/281;
        ph_test dibuat robust utk lifelines terinstal (kegagalan PH tidak
        boleh menggagalkan Cox).
  D-23: waktu Beat AML = overallSurvival (HARI, median de novo 402,0),
        BUKAN os_days (median 12236,88, menggelembung 30,44x).
  D-28 (D-C61): TCGA subset A keluarkan 11 kasus os_months 0,0 dari SEMUA
        Cox (TCGA analisis n=129, E=90; verifikasi diagnostik sebelum Cox:
        zero RUNX1 1/ASXL1 0/double 0/either 1; post n 129 E 90 r 17 a 6
        dbl 3 eth 20 wt 109). JANGAN pakai epsilon 0,5 hari sebagai primer.
  Tambahan: GSE146173 log10wbc memakai wbc/1000 (satuan x10^9/L);
        karyo_complex GSE146173 = "Complex Cytogenetics" saja (bukan monosomi);
        waktu TCGA bulan x 30,44 ke hari (konsisten KM/median).
  Appendix: meta-analisis fixed (primer) + random DL + Q/I2 + Holm atas
        3 nilai p primer + model pooled IPD strata kohort + eksploratori.
Output baru di .../data/icksh-gates/week2/g3-repl/ (file lama tidak disentuh).
"""
import os
import re
import subprocess
import sys

SRC = "/data/home/icksh-p1/scripts/week2/g3-cox.py"
DST = "/data/home/icksh-p1/scripts/week2/g3-cox-repl.py"
NEW_OUT = "/data/home/icksh-p1/data/icksh-gates/week2/g3-repl/"

src = open(SRC).read()
print("SRC bytes:", len(src), flush=True)


def rep(pat, new, label):
    global src
    src2, n = re.subn(pat, new, src, flags=re.DOTALL)
    assert n == 1, "%s: replacements=%d (harus 1)" % (label, n)
    src = src2
    print("OK", label, flush=True)


# 0. OUT baru (arsip file lama utuh)
rep(r'OUT = "/data/home/icksh-p1/data/icksh-gates/week2/g3/"',
    'OUT = "%s"' % NEW_OUT, "out-dir g3-repl")

# 0b. Penanda di log
rep(r'cohorts = \{\}',
    'log("G3-COX-REPLACEMENT D-21 ANY-ROW + D-23 overallSurvival(hari) + D-28 TCGA os_months 0,0 dikeluarkan + ph_test robust")\ncohorts = {}',
    "penanda log")

# 1. D-23: Beat AML time = overallSurvival (hari), bukan os_days
rep(r'bd\["time"\] = pd\.to_numeric\(bd\["os_days"\], errors="coerce"\)',
    'bd["time"] = pd.to_numeric(bd["overallSurvival"], errors="coerce")  # D-23: overallSurvival dlm HARI',
    "D-23 beat time")

# 2. D-21: subjek ANY-ROW
rep(r'# level subjek: baris pertama per subjek dalam urutan file \(aturan g3c\)\s*'
    r'bs = bd\.sort_index\(\)\.drop_duplicates\(subset=\["dbgap_subject_id"\], keep="first"\)\.copy\(\)\s*'
    r'bs\["cohort"\] = "BeatAML-subjek"',
    '# level subjek: ANY-ROW D-C1 (mutan bila satu pun baris mutan); kovariat lain baris pertama\n'
    '_agg = {}\n'
    'for _c in bd.columns:\n'
    '    _agg[_c] = "max" if _c in ("runx1", "asxl1", "tp53", "dnmt3a") else "first"\n'
    'bs = bd.sort_index().groupby("dbgap_subject_id", as_index=False).agg(_agg)\n'
    'bs = add_geno(bs, bs["runx1"], bs["asxl1"])  # hitung ulang either/geno/double pasca-agregasi\n'
    'bs["cohort"] = "BeatAML-subjek"',
    "D-21 any-row")

# 3. D-21: ekspektasi cek hitungan subjek 26/39/281
rep(r'"BeatAML-subjek": dict\(n=320, ev=148, r=25, a=20, dbl=7, eth=38, wt=282\)',
    '"BeatAML-subjek": dict(n=320, ev=148, r=26, a=20, dbl=7, eth=39, wt=281)',
    "D-21 ekspektasi 26/39/281")

# 4. GSE146173 log10wbc: wbc mentah (sel/mikroliter) / 1000 -> x10^9/L
rep(r'd\["log10wbc"\] = np\.log10\(d\["wbc_raw"\]\)',
    'd["log10wbc"] = np.log10(d["wbc_raw"] / 1000)  # G3-DATA: samakan satuan x10^9/L',
    "GSE log10wbc /1000")

# 5. GSE146173 karyo_complex: hanya "Complex Cytogenetics"
rep(r'd\["karyo_complex"\] = \(\(cyto == "Complex Cytogenetics"\) \|\s*'
    r'cyto\.str\.contains\("monosom", case=False, na=False\)\)\.astype\(int\)',
    'd["karyo_complex"] = (cyto == "Complex Cytogenetics").astype(int)  # monosomi 5/7 tunggal BUKAN monosomal',
    "GSE karyo complex-only")

# 6b. D-28 (D-C61): TCGA keluarkan 11 kasus os_months 0,0 dari SEMUA Cox.
# Disisipkan sesudah merge klinis, sebelum time/event: semua pemakaian
# hilir (Cox univariabel, Model B, KM, PH, meta, IPD, eksploratori)
# memakai df A yang sudah terfilter. Verifikasi diagnostik: n 129 E 90.
rep(r'A = A\.merge\(cli\[\["case", "age"\]\], on="case", how="left"\)\s*'
    r'A\["time"\] = pd\.to_numeric\(A\["os_months"\], errors="coerce"\)',
    'A = A.merge(cli[["case", "age"]], on="case", how="left")\n'
    'A = A[pd.to_numeric(A["os_months"], errors="coerce") > 0].copy()  # D-28: keluarkan 11 kasus os_months 0,0 (D-C61)\n'
    'A["time"] = pd.to_numeric(A["os_months"], errors="coerce")',
    "D-28 TCGA os_months 0,0 dikeluarkan")

# 6c. D-28: ekspektasi cek hitungan TCGA-A 140/100 -> 129/90
rep(r'"TCGA-A": dict\(n=140, ev=100, r=18, a=6, dbl=3, eth=21, wt=119\)',
    '"TCGA-A": dict(n=129, ev=90, r=17, a=6, dbl=3, eth=20, wt=109)',
    "D-28 ekspektasi TCGA 129/90")

# 6. TCGA waktu bulan -> hari (x30,44) agar KM/median konsisten
rep(r'A\["time"\] = pd\.to_numeric\(A\["os_months"\], errors="coerce"\)',
    'A["time"] = pd.to_numeric(A["os_months"], errors="coerce") * 30.44  # bulan -> hari',
    "TCGA bulan->hari")
rep(r'A\["time_unit"\] = "bulan"',
    'A["time_unit"] = "hari"',
    "TCGA time_unit hari")

# 7. ph_test robust (lifelines 0.30.x: test_statistic/p_value bisa DataFrame/Series/ndarray)
_NEW_PH = '''def ph_test(cph, df, duration, event):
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
'''
rep(r'def ph_test\(cph, df, duration, event\):.*?def km_median',
    _NEW_PH + '\ndef km_median', "ph_test robust")

APPENDIX = r'''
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
assert _chk_tc == {"n": 129, "E": 90, "r": 17, "a": 6, "dbl": 3, "eth": 20, "wt": 109,
                   "r_deaths": 13, "eth_deaths": 15}, "Hitungan TCGA pasca-D-28 TIDAK COCOK 129/90"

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
                           "D-28 TCGA os_months 0,0 dikeluarkan dari semua Cox (n 129/E 90; pooled RUNX1 subjek 2401/1452, baris 2437/1473)",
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
'''

src += APPENDIX
open(DST, "w").write(src)
print("WROTE", DST, "bytes:", len(src), flush=True)

r = subprocess.run([sys.executable, DST])
print("RC", r.returncode, flush=True)
sys.exit(r.returncode)
