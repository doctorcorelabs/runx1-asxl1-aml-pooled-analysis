#!/usr/bin/env python3
# NOTE (repo adaptation, 2026-12-08): path constants adapted from muse-5
# absolute paths (/data/home/icksh-p1/...) to repo-relative paths.
# Logic unchanged. Original muse-5 SHA256: 3d486f556c5965007decf8f0297cef37790621f62737f76425a20569df923885
"""G3-FIGTAB: gambar figur F1-F4 Gate 3 (RUNX1/ASXL1 pooled AML, ICKSH 2027).

Status: SKRIP SIAP, BELUM DAPAT DIJALANKAN PENUH karena hasil Cox/KM pekerja
analisis (G3-COX) belum masuk ke week2/results/g3/ dan week2/tables/g3/.
Jalankan `python3 g3-figs.py --check` untuk memeriksa ketersediaan input.
Bila input belum lengkap, skrip berhenti dengan pesan jelas (bukan gambar kosong).

Kontrak input:
- F1 membaca CSV Cox per kohort (format g3-table-t3-cox-univariable.csv
  SETELAH kolom HR diisi angka, bukan "MENUNGGU") dan CSV meta pooled
  (g3-table-t4-meta-pooled.csv setelah HR/Q/I2 diisi). Format kolom HR:
  "1,67 (1,20-2,32)" atau "1.67 (1.20-2.32)" - koma desimal Indonesia diterima.
- F4 membaca HR ASXL1 dengan TCGA dari T4 (baris pooled 3 kohort) dan HR
  ASXL1 tanpa TCGA (S5) dari T6 (g3-table-t6-sensitivity.csv, baris S5,
  kolom "HR pooled primer vs sensitivitas"). Keputusan A4/D-C23: satu tempat
  untuk baris S5 adalah T6, bukan T4 (catatan kaki T4 menyatakan estimasi S5
  "ada di T6 dan F4, bukan di tabel ini"). Bila sel S5 memuat dua HR
  ("primer vs sensitivitas"), dipakai segmen sesudah "vs" (nilai sensitivitas).
  T6 tidak punya kolom random-effects untuk S5, jadi panel tanpa TCGA hanya
  menggambar pooled fixed-effect.
- F2 dan F3 membaca CSV titik KM: kolom cohort, group, time_days, survival
  (fungsi tangga, satu baris per titik), plus CSV number at risk: kolom
  cohort, group, time_days, n_risk.
- Semua teks gambar 0 em dash. Satuan waktu: hari; label sumbu memakai bulan
  (hari / 30,44) bila diinginkan lewat --months.

Contoh:
  python3 g3-figs.py --check
  python3 g3-figs.py --t3 g3-table-t3-cox-univariable.csv \\
      --t4 g3-table-t4-meta-pooled.csv --t6 g3-table-t6-sensitivity.csv \\
      --outdir figures/g3
  python3 g3-figs.py --km km-points.csv --atrisk km-atrisk.csv --outdir figures/g3

Penulis: G3-FIGTAB, 20 Nov 2026. Lokasi kanonis:
 figures/g3-figs-v6.py (repo ini).
"""
import argparse
import csv
import math
import re
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 10,
    "axes.titlesize": 11,
    "axes.labelsize": 10,
    "xtick.labelsize": 9,
    "ytick.labelsize": 9,
})

# Regex hanya memakai hyphen (temuan audit A4/a): en dash (U+2013) pada input
# dinormalisasi menjadi hyphen di parse_hr sebelum pencocokan, jadi tidak
# ada en dash di berkas ini maupun di teks gambar.
HR_RE = re.compile(
    r"(\d+(?:[.,]\d+)?)\s*\(\s*(\d+(?:[.,]\d+)?)\s*-\s*(\d+(?:[.,]\d+)?)\s*\)"
)

def parse_hr(s):
    """Kembalikan (hr, lo, hi) atau None bila sel masih MENUNGGU/kosong."""
    if s is None:
        return None
    s = str(s).strip()
    if not s or s.upper().startswith("MENUNGGU"):
        return None
    m = HR_RE.search(s.replace(",", ".").replace("\u2013", "-"))
    if not m:
        return None
    return float(m.group(1)), float(m.group(2)), float(m.group(3))

def read_csv(path):
    with open(path, newline="", encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))

# ------------------------------------------------------------------ F1/F4
PANELS = [
    ("RUNX1-mut vs wild-type", "RUNX1"),
    ("ASXL1-mut vs wild-type", "ASXL1"),
    ("Either-gene vs tidak ada keduanya", "Either"),
]

def forest_rows(t3_rows, test_key):
    """Ambil baris T3 untuk satu uji: daftar (label, hr, lo, hi).

    Baris level subjek ("Beat AML (subjek, ANY-ROW)") adalah sensitivitas
    S6, BUKAN kohort terpisah; disengaja diplot berdampingan dengan baris
    primer "Beat AML (baris)" agar pembaca melihat keduanya, dan diberi
    label (S6) yang jelas di figur (temuan audit A4/b).
    """
    out = []
    for r in t3_rows:
        if r["Uji"].strip() != test_key:
            continue
        hr = parse_hr(r["HR (95% CI)"])
        if hr is None:
            return None  # belum lengkap
        label = r["Kohort"]
        if "subjek" in label.lower():
            label = label + " (S6)"
        out.append((label, hr))
    return out

def draw_forest(ax, title, rows, pooled_fixed=None, pooled_random=None,
                i2=None, q=None, xmax=4.0):
    """rows: list (label, (hr, lo, hi)). Pooled digambar sebagai diamond."""
    labels = [r[0] for r in rows]
    if pooled_fixed is not None:
        labels.append("Pooled (fixed effect)")
    if pooled_random is not None:
        labels.append("Pooled (random effects)")
    n = len(labels)
    ys = list(range(n, 0, -1))
    ax.set_xscale("log")
    ax.set_xlim(0.25, xmax)
    ax.axvline(1.0, color="#888888", lw=1.0, ls="--", zorder=1)
    ax.set_yticks(ys)
    ax.set_yticklabels(labels)
    ax.set_xlabel("Hazard ratio (skala log)")
    ax.set_title(title, loc="left", fontweight="bold")
    ax.grid(True, axis="x", color="#E5E7EB", lw=0.7, zorder=0)
    ax.set_axisbelow(True)
    for (label, (hr, lo, hi)), y in zip(rows, ys[:len(rows)]):
        ax.plot([lo, hi], [y, y], color="#1F4E79", lw=1.6, zorder=3)
        ax.plot([hr], [y], marker="s", color="#1F4E79", ms=7, zorder=4)
        ax.text(xmax * 0.98, y, f"{hr:.2f} ({lo:.2f}-{hi:.2f})",
                va="center", ha="right", fontsize=9,
                bbox=dict(boxstyle="round,pad=0.15", fc="white",
                          ec="none", alpha=0.9))
    y = ys[len(rows)] if pooled_fixed is not None else None
    if pooled_fixed is not None:
        hr, lo, hi = pooled_fixed
        ax.plot([lo, hi], [y, y], color="#B45309", lw=2.2, zorder=3)
        ax.plot([hr], [y], marker="D", color="#B45309", ms=8, zorder=4)
        ax.text(xmax * 0.98, y, f"{hr:.2f} ({lo:.2f}-{hi:.2f})",
                va="center", ha="right", fontsize=9, fontweight="bold",
                bbox=dict(boxstyle="round,pad=0.15", fc="white",
                          ec="none", alpha=0.9))
    if pooled_random is not None:
        y2 = ys[len(rows) + (1 if pooled_fixed is not None else 0)]
        hr, lo, hi = pooled_random
        ax.plot([lo, hi], [y2, y2], color="#6D28D9", lw=2.2, zorder=3)
        ax.plot([hr], [y2], marker="D", color="#6D28D9", ms=8, zorder=4)
        ax.text(xmax * 0.98, y2, f"{hr:.2f} ({lo:.2f}-{hi:.2f})",
                va="center", ha="right", fontsize=9, fontweight="bold",
                bbox=dict(boxstyle="round,pad=0.15", fc="white",
                          ec="none", alpha=0.9))
    ax.invert_yaxis()
    stats = []
    if i2 is not None:
        i2 = i2.strip()
        stats.append(i2 if i2.upper().startswith("I") else f"I2 = {i2}")
    if q is not None:
        q = q.strip()
        stats.append(q if q.upper().startswith("Q") else f"Q = {q}")
    # Kotak I2/Q diletakkan di celah antara dua baris terbawah (y = 1/n dalam
    # koordinat axes, tepat di tengah celah), bukan di dasar axes: penempatan
    # lama (y = 0,02) menumpang garis CI baris terbawah (temuan QA F1,
    # G3-FIGRENDER 20 Nov 2026). Di celah antar-baris tidak ada garis CI.
    if stats:
        ax.text(0.26, 1.0 / n, "; ".join(stats), transform=ax.transAxes,
                fontsize=9, va="center", ha="left",
                bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#D1D5DB"))
    for s in ["top", "right"]:
        ax.spines[s].set_visible(False)

def fig_f1(t3_path, t4_path, outdir):
    t3 = read_csv(t3_path)
    t4 = read_csv(t4_path)
    fig, axes = plt.subplots(3, 1, figsize=(10, 12), sharex=True)
    fig.suptitle("Forest plot primer: RUNX1, ASXL1, dan either-gene vs overall survival",
                 fontsize=13, fontweight="bold", y=0.98)
    for ax, (test_key, short) in zip(axes, PANELS):
        rows = forest_rows(t3, test_key)
        if rows is None:
            raise SystemExit(f"F1 BLOKIR: HR {test_key} di {t3_path} belum terisi.")
        pf = pr = i2 = q = None
        for r in t4:
            if r["Uji ko-primer"].strip() == test_key and "3 kohort (baris)" in r["Pooled"]:
                pf = parse_hr(r["HR fixed effect (95% CI)"])
                pr = parse_hr(r["HR random effects (95% CI)"])
                i2 = r.get("I2", "").strip() or None
                q = r.get("Q (df, p)", "").strip() or None
        if pf is None:
            raise SystemExit(f"F1 BLOKIR: HR pooled {test_key} di {t4_path} belum terisi.")
        draw_forest(ax, f"Panel {short}: {test_key}", rows, pf, pr, i2, q)
    axes[-1].set_xlabel("Hazard ratio (skala log) - garis putus-putus = HR 1 (tidak ada efek)")
    fig.text(0.01, 0.005,
             "Catatan: baris subjek (S6) adalah sensitivitas level subjek Beat AML, "
             "bukan kohort terpisah; primer adalah baris 'Beat AML (baris)'.",
             fontsize=8, ha="left", va="bottom")
    fig.tight_layout(rect=[0, 0.02, 1, 0.96])
    out = Path(outdir) / "g3-fig1-forest-primer.png"
    fig.savefig(out, dpi=300, bbox_inches="tight")
    # Pendamping SVG (G3-FIGRENDER 20 Nov 2026): tiap figur disimpan PNG + SVG.
    fig.savefig(out.with_suffix(".svg"), bbox_inches="tight")
    plt.close(fig)
    return out

def parse_s5_hr(cell):
    """Ambil HR sensitivitas dari sel T6 baris S5.

    Sel berisi satu HR ("1,67 (1,20-2,32)") atau pasangan
    "primer vs sensitivitas"; dipakai segmen sesudah "vs".
    """
    if cell is None:
        return None
    s = str(cell)
    if "vs" in s.lower():
        s = s.lower().split("vs")[-1]
    return parse_hr(s)


def fig_f4(t3_path, t4_path, t6_path, outdir):
    """F4: forest ASXL1 dengan dan tanpa TCGA berdampingan (S5).

    Keputusan A4/D-C23: baris S5 dibaca dari T6 (satu tempat, sesuai
    catatan kaki T4), bukan dari T4. T6 tidak punya kolom random-effects
    untuk S5, jadi panel tanpa TCGA hanya memakai pooled fixed-effect.
    """
    t3 = read_csv(t3_path)
    t4 = read_csv(t4_path)
    rows_all = forest_rows(t3, "ASXL1-mut vs wild-type")
    if rows_all is None:
        raise SystemExit(f"F4 BLOKIR: HR ASXL1 di {t3_path} belum terisi.")
    rows_no_tcga = [(lab, hr) for lab, hr in rows_all if "TCGA" not in lab]
    pf_all = pr_all = None
    for r in t4:
        if r["Uji ko-primer"].strip() != "ASXL1-mut vs wild-type":
            continue
        if "3 kohort (baris)" in r["Pooled"]:
            pf_all = parse_hr(r["HR fixed effect (95% CI)"])
            pr_all = parse_hr(r["HR random effects (95% CI)"])
    if pf_all is None:
        raise SystemExit("F4 BLOKIR: HR pooled ASXL1 dengan TCGA "
                         f"di {t4_path} belum terisi.")
    if not Path(t6_path).exists():
        raise SystemExit(f"F4 BLOKIR: file T6 {t6_path} TIDAK ADA "
                         "(baris S5 dibaca dari T6, keputusan A4/D-C23).")
    t6 = read_csv(t6_path)
    pf_no = None
    for r in t6:
        if r["Sensitivitas"].strip().startswith("S5"):
            pf_no = parse_s5_hr(r.get("HR pooled primer vs sensitivitas"))
            break
    if pf_no is None:
        raise SystemExit("F4 BLOKIR: HR S5 (ASXL1 tanpa TCGA) di "
                         f"{t6_path} belum terisi.")
    fig, axes = plt.subplots(1, 2, figsize=(14, 6), sharex=True, sharey=False)
    fig.suptitle("Forest plot sensitivitas S5: ASXL1 dengan dan tanpa TCGA",
                 fontsize=13, fontweight="bold")
    draw_forest(axes[0], "Dengan TCGA (primer)", rows_all, pf_all, pr_all)
    draw_forest(axes[1], "Tanpa TCGA (S5)", rows_no_tcga, pf_no, None)
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    out = Path(outdir) / "g3-fig4-forest-asxl1-s5.png"
    fig.savefig(out, dpi=300, bbox_inches="tight")
    # Pendamping SVG (G3-FIGRENDER 20 Nov 2026): tiap figur disimpan PNG + SVG.
    fig.savefig(out.with_suffix(".svg"), bbox_inches="tight")
    plt.close(fig)
    return out

# ------------------------------------------------------------------ F2/F3
def read_km(km_path, atrisk_path):
    km = read_csv(km_path)
    ar = read_csv(atrisk_path)
    curves = {}
    for r in km:
        key = (r["cohort"], r["group"])
        curves.setdefault(key, []).append((float(r["time_days"]),
                                           float(r["survival"])))
    for k in curves:
        curves[k].sort()
    atrisk = {}
    for r in ar:
        key = (r["cohort"], r["group"])
        atrisk.setdefault(key, []).append((float(r["time_days"]),
                                           int(float(r["n_risk"]))))
    for k in atrisk:
        atrisk[k].sort()
    return curves, atrisk

COLORS = {"RUNX1 saja": "#1F4E79", "ASXL1 saja": "#B45309",
          "Double-mutant": "#6D28D9", "Wild-type keduanya": "#4B5563",
          "Either-gene": "#1F4E79", "Tidak ada keduanya": "#4B5563"}

def draw_km(ax, curves, atrisk, cohort, groups, title, xmax_days, months=False):
    for g in groups:
        pts = curves.get((cohort, g))
        if not pts:
            raise SystemExit(f"KM BLOKIR: kurva {cohort} / {g} tidak ada di file KM.")
        xs = [p[0] for p in pts]
        ys = [p[1] for p in pts]
        if months:
            xs = [x / 30.44 for x in xs]
        ax.step(xs, ys, where="post", label=g, color=COLORS.get(g, "#333333"), lw=1.8)
    ax.set_ylim(-0.03, 1.03)
    ax.set_xlim(0, xmax_days / 30.44 if months else xmax_days)
    ax.set_ylabel("Probabilitas survival")
    ax.set_xlabel("Waktu (bulan)" if months else "Waktu (hari)")
    ax.set_title(title, loc="left", fontweight="bold")
    ax.grid(True, color="#E5E7EB", lw=0.7)
    ax.legend(frameon=False, loc="lower left")
    for s in ["top", "right"]:
        ax.spines[s].set_visible(False)
    return ax

def fig_f2(km_path, atrisk_path, outdir, months=False):
    """F2 v2 (G3-KM-FIGRENDER-2): tabel at-risk definisi baku D-C84.

    Membaca CSV at-risk v2 (g3-km-atrisk-fig-v2.csv): n_risk = #{time >= t}
    dihitung langsung dari IPD, aditif antar kohort. Kurva tidak berubah:
    titik KM yang sama dengan v1 (g3-km-points.csv, terverifikasi
    KM-VERIFY-2). Footnote menyatakan definisi at-risk di badan figur.
    Output memakai akhiran -v2; berkas v1 tidak ditimpa.
    """
    curves, atrisk = read_km(km_path, atrisk_path)
    groups = ["RUNX1 saja", "ASXL1 saja", "Double-mutant", "Wild-type keduanya"]
    xmax = max(t for (c, g), pts in curves.items()
               for t, _ in pts if c == "pooled")
    fig, (ax, axr) = plt.subplots(2, 1, figsize=(10, 8),
                                  gridspec_kw={"height_ratios": [3, 1]})
    fig.suptitle("Kaplan-Meier pooled: overall survival per 4 level genotipe",
                 fontsize=13, fontweight="bold")
    draw_km(ax, curves, atrisk, "pooled", groups,
            "Pooled 3 kohort (level baris; strata kohort dicatat di Metode)", xmax, months)
    # number at risk
    axr.axis("off")
    times = sorted(set(t for (c, g), pts in atrisk.items()
                       for t, _ in pts if c == "pooled"))
    if months:
        times = [t for t in times]
    header = ["Kelompok"] + [f"{int(t / 30.44)} bln" if months else f"{int(t)} hr"
                             for t in times]
    rows = []
    for g in groups:
        d = dict(atrisk.get(("pooled", g), []))
        rows.append([g] + [str(d.get(t, "")) for t in times])
    table = axr.table(cellText=[header] + rows, loc="center", cellLoc="center")
    table.auto_set_font_size(False)
    table.set_fontsize(9)
    axr.set_title("Number at risk", loc="left", fontsize=10)
    fig.text(0.01, 0.005,
             "Number at risk: jumlah subjek dengan waktu tindak lanjut >= t "
             "(definisi baku D-C84, aditif antar kohort). Nilai lookup "
             "pipeline v1 (non-aditif) didokumentasikan sebagai catatan "
             "metode dan tidak dipakai untuk pooled.",
             fontsize=8, ha="left", va="bottom")
    fig.tight_layout(rect=[0, 0.03, 1, 0.95])
    out = Path(outdir) / "g3-fig2-km-pooled-4level-v2.png"
    fig.savefig(out, dpi=300, bbox_inches="tight")
    # Pendamping SVG (G3-FIGRENDER 20 Nov 2026): tiap figur disimpan PNG + SVG.
    fig.savefig(out.with_suffix(".svg"), bbox_inches="tight")
    plt.close(fig)
    return out

def fig_f3(km_path, atrisk_path, outdir, months=False):
    """F3 v2 (G3-KM-FIGRENDER-2): render ulang tanpa perubahan kurva.

    F3 tidak menampilkan tabel at-risk sehingga D-C84 tidak mengubah
    angkanya; v2 hanya menambah footnote yang menyatakan hal itu.
    Kurva memakai titik KM yang sama dengan v1.
    """
    curves, atrisk = read_km(km_path, atrisk_path)
    groups = ["Either-gene", "Tidak ada keduanya"]
    cohorts = ["GSE146173", "TCGA", "Beat AML", "pooled"]
    labels = {"GSE146173": "GSE146173 (n = 205)", "TCGA": "TCGA (n = 129, pasca-D-28)",
              "Beat AML": "Beat AML baris (n = 356)", "pooled": "Pooled (n = 690)"}
    fig, axes = plt.subplots(2, 2, figsize=(12, 9), sharex=True, sharey=True)
    fig.suptitle("Kaplan-Meier: either-gene vs tidak ada keduanya, per kohort dan pooled",
                 fontsize=13, fontweight="bold")
    xmax = 0
    for (c, g), pts in curves.items():
        xmax = max(xmax, max(t for t, _ in pts))
    for ax, c in zip(axes.flat, cohorts):
        draw_km(ax, curves, atrisk, c, groups, labels[c], xmax, months)
    fig.text(0.01, 0.005,
             "Kurva Kaplan-Meier dari titik KM terverifikasi (KM-VERIFY-2). "
             "Figur ini tidak menampilkan tabel number at risk; definisi "
             "at-risk baku D-C84 (jumlah subjek dengan waktu >= t) berlaku "
             "untuk tabel F2.",
             fontsize=8, ha="left", va="bottom")
    fig.tight_layout(rect=[0, 0.03, 1, 0.95])
    out = Path(outdir) / "g3-fig3-km-either-per-cohort-v2.png"
    fig.savefig(out, dpi=300, bbox_inches="tight")
    # Pendamping SVG (G3-FIGRENDER 20 Nov 2026): tiap figur disimpan PNG + SVG.
    fig.savefig(out.with_suffix(".svg"), bbox_inches="tight")
    plt.close(fig)
    return out

# ------------------------------------------------------------------ main
def check_inputs(args):
    missing = []
    for label, p in [("T3 (Cox per kohort)", args.t3),
                     ("T4 (meta pooled)", args.t4)]:
        if not Path(p).exists():
            missing.append(f"{label}: file {p} TIDAK ADA")
            continue
        rows = read_csv(p)
        n_missing = sum(1 for r in rows
                        for v in r.values()
                        if isinstance(v, str) and v.strip().upper().startswith("MENUNGGU"))
        if n_missing:
            missing.append(f"{label}: {n_missing} sel masih MENUNGGU di {p}")
    for label, p in [("KM points", args.km), ("KM at-risk", args.atrisk)]:
        if args.km and not Path(p).exists():
            missing.append(f"{label}: file {p} TIDAK ADA")
    # T6: hanya baris S5 yang dipakai F4 (keputusan A4/D-C23); sel MENUNGGU
    # lain di T6 (S1-S9) bukan penghalang F4.
    if Path(args.t6).exists():
        t6 = read_csv(args.t6)
        s5 = None
        for r in t6:
            if r["Sensitivitas"].strip().startswith("S5"):
                s5 = r.get("HR pooled primer vs sensitivitas", "")
                break
        if s5 is None:
            missing.append(f"T6 (sensitivitas): baris S5 TIDAK ADA di {args.t6}")
        elif parse_s5_hr(s5) is None:
            missing.append("T6 (sensitivitas): HR S5 (ASXL1 tanpa TCGA) "
                           f"masih MENUNGGU di {args.t6}")
    else:
        missing.append(f"T6 (sensitivitas): file {args.t6} TIDAK ADA")
    if missing:
        print("INPUT BELUM LENGKAP - figur belum dapat dirender:")
        for m in missing:
            print(" - " + m)
        return 1
    print("INPUT LENGKAP - semua figur dapat dirender.")
    return 0

def main():
    ap = argparse.ArgumentParser(description="Gambar figur F1-F4 Gate 3")
    ap.add_argument("--check", action="store_true", help="periksa input saja")
    ap.add_argument("--t3", default="g3-table-t3-cox-univariable.csv")
    ap.add_argument("--t4", default="g3-table-t4-meta-pooled.csv")
    ap.add_argument("--t6", default="g3-table-t6-sensitivity.csv")
    ap.add_argument("--km", default=None)
    ap.add_argument("--atrisk", default=None)
    ap.add_argument("--months", action="store_true", help="sumbu waktu KM dalam bulan")
    ap.add_argument("--outdir", default=".")
    args = ap.parse_args()
    if args.check:
        return check_inputs(args)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    made = []
    # v6 HANYA merender KM (F2/F3). F1/F4 tidak disentuh di sini.
    if args.km and args.atrisk:
        made.append(fig_f2(args.km, args.atrisk, outdir, args.months))
        made.append(fig_f3(args.km, args.atrisk, outdir, args.months))
    if not made:
        print("Tidak ada figur dibuat: beri --t3/--t4 untuk F1/F4 atau --km/--atrisk untuk F2/F3.")
        return 1
    for m in made:
        print("Dibuat:", m)
    return 0

if __name__ == "__main__":
    sys.exit(main())
