# G3-VERIFICATION - Verifikasi Independen Gate 3 (RUNX1/ASXL1 Pooled AML)

- Pekerja: G3-VERIFY-2 (pengganti G3-VERIFY, error token cap)
- Tanggal: 20 November 2026
- Bahasa: Indonesia. 0 em dash.
- Sifat: read-only. Tidak menyentuh 02c-survival.R, abstract-icksh-2027.md, file gate-day1, DepMap 24Q4, atau file pekerja lain.
- Sumber: muse-5 `/data/home/icksh-p1/data/icksh-gates/g3-cox-python.json` + `g3-cox-python.csv`; muse-5 `/data/home/icksh-p1/scripts/week2/g3-pool.R` (md5 run4); lokal `week2/results/g3/*.csv` dan `week2/tables/g3/*.csv`.
- Ringkas atas permintaan koordinator. Angka dikutip sampai 4 desimal kecuali dinyatakan lain.

## 1. Vonis per butir

| Butir | Isi | Vonis |
|---|---|---|
| (a) | HR pooled COX-PYTHON + univariabel per kohort | TERVERIFIKASI |
| (b) | Angka T4/T7 POOL vs CSV checkpoint | TERVERIFIKASI (T4 primer + T7; lihat §3) |
| (c) | D-28 waktu-nol TCGA | TERVERIFIKASI (simpulan §4) |
| (d) | Selisih Model B Beat AML 4 pasien | TERVERIFIKASI (penyebab ditemukan, §5) |
| (e) | D-25 staging os_days | TERVERIFIKASI |
| (f) | T4 df 4 vs 3 (k-1) | TERVERIFIKASI untuk baris primer; 3 baris 3-kohort subjek TIDAK COCOK (§7) |
| (g) | md5 g3-pool.R vs run4 | TERVERIFIKASI (hanya komentar A4) |
| (h) | Perbaikan D-19/D-20 di tabel | TERVERIFIKASI |
| D-C62 | Label kunci median_os_days di JSON | TERVERIFIKASI (label benar, §10) |
| D-C68 | Run Cox pengganti R (g3-repl/) | TERVERIFIKASI (selisih wajar, §12) |

## 2. (a) HR pooled COX-PYTHON (level baris) vs R POOL run4

| Uji ko-primer | Python FE HR (95% CI) | Python p Holm | R FE HR (95% CI) | R p Holm | Q (df) |
|---|---|---|---|---|---|
| RUNX1, 5 kohort, 2448 (1483) | 1,7149 (1,4826-1,9837) | 1,1569e-12 | 1,7149 (1,4826-1,9837) | 1,1576e-12 | 7,3847 (4) |
| ASXL1, 4 kohort, 2080 (1207) | 1,6047 (1,2931-1,9913) | 1,7526e-05 | 1,6047 (1,2931-1,9913) | 1,7534e-05 | 2,3756 (3) |
| Either, 4 kohort, 2080 (1207) | 1,5546 (1,3405-1,8029) | 1,0720e-08 | 1,5546 (1,3405-1,8029) | 1,0724e-08 | 2,9356 (3) |

Selisih HR pooled Python vs R di bawah 0,0001 pada ketiganya. I2: RUNX1 45,83 persen (keduanya), ASXL1/either 0 persen.
Cox univariabel per kohort, HR Python vs R (3 desimal):

| Kohort | RUNX1 PY / R | ASXL1 PY / R | Either PY / R |
|---|---|---|---|
| GSE146173 (205/114) | 1,988 / 1,988 | 1,309 / 1,309 | 1,759 / 1,759 |
| TCGA-A (140/100) | 1,147 / 1,147 | 0,938 / 0,938 | 1,012 / 1,012 |
| Beat AML baris (356/169) | 1,920 / 1,920 | 1,745 / 1,745 | 1,671 / 1,671 |
| Beat AML subjek (320/148) | 1,536 / 1,536 | 1,630 / 1,630 | 1,401 / 1,401 |
| GSE37642 (368/276) | 2,249 / 2,249 | - | - |
| AMLSG (1379/824) | 1,496 / 1,496 | 1,744 / 1,744 | 1,571 / 1,571 |

Pembanding subjek memakai g3-cox-primary.csv (repl lifelines). Satu-satunya selisih di desimal ke-4: Beat ASXL1 (PY 1,74499 vs R 1,74487); ke-3 desimal sama. IPD univariabel strata juga cocok: RUNX1 1,6929 vs 1,6929; ASXL1 1,5835 vs 1,5835; either 1,5462 vs 1,5462. Meta subjek S6 cocok: RUNX1 1,6801 vs 1,6801; ASXL1 1,5896 vs 1,5896; either 1,5225 vs 1,5225.

## 3. (b) T4/T7 POOL vs CSV checkpoint

- `tables/g3/g3-meta-pooled.csv` IDENTIK dengan `results/g3/g3-meta-pooled-T4.csv` (diff kosong). Isinya = baris R pada §2.
- `g3-ipd.csv`: IPD-0 RUNX1 1,6929 p 1,0746e-12; ASXL1 1,5835 p 3,1594e-05; either 1,5462 p 8,0575e-09. Cocok dengan JSON IPD-strata (selisih di bawah 1e-05).
- `g3-exploratory.csv` vs T7: double vs WT 2,1530 (1,5349-3,0200) p 8,9419e-06; double vs sisanya 2,0270 (1,4478-2,8377) p 3,8615e-05; interaksi RUNX1 x ASXL1 1,0097 (0,6357-1,6039) p 0,9672. Median pooled-4 di `g3-km-medians.csv`: WT 849, RUNX1 saja 536, ASXL1 saja 396, double 379, either 470 hari. Semua cocok dengan T7.
- Baris T7 WES trunc-only, AMLSG ketat/de novo, dan TCGA subset A vs B bersumber g3c/g3h/g3b, di luar cakupan CSV checkpoint ini (tidak diverifikasi di sini).
- T5 IPD-2 cocok dengan `g3-ipd.csv`: RUNX1 1,3797 p 0,000397; ASXL1 1,3837 p 0,00477; either 1,3807 p 8,23e-05. T5 Beat AML Model B cocok dengan `g3-percohort.csv`: RUNX1 2,1985 p 0,0022; ASXL1 1,5975 p 0,139; either 1,8188 p 0,0107.

## 4. (c) D-28 waktu-nol TCGA

- Fakta: 11 kasus TCGA subset A ber-os_months 0,0 (10 meninggal, 1 RUNX1-mut, 0 ASXL1-mut).
- POOL R run4: TCGA univariabel n=140, HR RUNX1 1,1474 (waktu-nol dipertahankan). Python lifelines: n=140, HR 1,1474. Repl lifelines: semua-baris 1,147 vs tanpa-ke-11 1,197.
- SENS (g3-sensitivities.md): ke-11 kasus dikeluarkan dari SEMUA Cox: TCGA n=129, E=90, HR RUNX1 1,20. Diagnostik epsilon 0,5 hari: HR 1,15.
- Simpulan: survival::coxph dan lifelines SAMA-SAMA memasukkan t=0 secara diam-diam; tidak ada yang mengeluarkan. Selisih 1,20 vs 1,15 berasal dari aturan eksklusi eksplisit SENS, bukan perilaku engine. Meta primer subjek bergeser 1,68 menjadi 1,69 bila ke-11 kasus dikeluarkan; vonis tidak berubah.

## 5. (d) Selisih Model B Beat AML: Python n=312/152 HR 2,1604 vs R n=308/150 HR 2,1985

- 4 pasien (sampel RNA-seq): BA2011R, BA2094R, BA2561R, BA2644R. Subjek 2280 (hidup, OS 306 hari) dan subjek 2231 (meninggal, OS 335 hari).
- Kovariat penyebab: wbcCount. File prep memuat 147 sampel ganda; 35 di antaranya ber-pola NA-wbc diskordan antar salinan.
- Mekanisme: tiap sampel di atas punya 2 baris prep TRUE, satu ber-wbc berisi (4,67 untuk subjek 2231; 9,28 untuk subjek 2280) dan satu ber-wbc NA. R memfilter prep langsung: salinan NA gugur di complete-case, salinan berisi lolos (1x per sampel). Python menduplikasi prep keep-first (salinan berisi) lalu join ke g3c yang memuat tiap sampel 2x, sehingga kedua salinan g3c mewarisi wbc berisi (2x per sampel).
- Hitungan: selisih tepat 4 baris dan 2 event; n_exp sama di kedua engine (RUNX1 29, ASXL1 17, either 39) karena ke-4 sampel wild-type untuk keduanya. Kedua set complete-case memuat 298 sampel unik yang sama.
- Vonis: selisih dijelaskan penuh oleh penggandaan ini. Catatan: 21 sampel ganda lain ber-FLT3-ITD diskordan antar salinan prep; nilai kovariat per baris dapat berbeda antar engine, walau tidak mengubah himpunan complete-case di sini.

## 6. (e) D-25 staging: os_days di g3-verify-staging.py

- Baris 248-267: waktu Beat AML = overallSurvival (os_surv_n). os_days hanya dipakai untuk rasio diagnostik os_days/overallSurvival (median 30,44x, baris 266-267).
- Baris 214-215: waktu GSE37642 = os_days, benar sebagai hari (rentang 1-5023, median 316, per komentar A4).
- Klaim POOL TERVERIFIKASI: os_days tidak pernah dipakai sebagai waktu Beat AML.

## 7. (f) T4 df 4 vs 3

- Baris primer benar k-1: RUNX1 k=5, df=4; ASXL1/either k=4, df=3 (g3-meta-pooled-T4.csv dan baris primer T4).
- TEMUAN (TIDAK COCOK): 3 baris "3 kohort (subjek, ANY-ROW)" di T4 (csv + md) memakai nilai meta primer-subjek, bukan meta 3-kohort. n 665 (362) benar, tapi HR/p/Q/df salah: RUNX1 1,68 Q 7,25 df 4; ASXL1 1,59 Q 2,29 df 3; either 1,52 Q 2,95 df 3.
- Nilai benar (g3-cox-primary.csv): RUNX1 1,596 (1,198-2,128) p 0,00143 Q 2,295 df 2; ASXL1 1,339 (0,928-1,932) p 0,119 Q 0,997 df 2; either 1,426 (1,095-1,856) p 0,00844 Q 2,594 df 2.
- Baris "3 kohort (baris)" T4 benar (df 2; RUNX1 1,73 p 1,05e-04; ASXL1 1,38 p 0,079; either 1,52 p 0,0012). Baris primer-subjek (n 2412/2044) tidak tampil sebagai baris sendiri di T4.

## 8. (g) md5 g3-pool.R

- Lokal saat ini: 7c11f8c74f06b4863630daa2ff3a3e86. Run4 di muse-5: 5424a030a2607c5dd2725ff6bc072b32.
- Hash kode-saja (buang baris kosong + baris komentar penuh) IDENTIK di kedua salinan: bc1bf19e0d914b550fcf79f1cd71e317, 511 baris kode.
- Perbedaan hanya komentar A4: muse-5 versi pendek (3 baris); lokal versi diperkuat (6 baris: D-23 DIRATIFIKASI + verifikasi os_days GSE37642). TERVERIFIKASI: hanya komentar A4, kode eksekusi identik.

## 9. (h) Perbaikan D-19/D-20 di tabel

- D-19 (GSE37642 n analisis 368, bukan 370/417): T3 368 (57/311; kematian 56/220) TERVERIFIKASI; T1 baseline 368 TERVERIFIKASI; T5 368 (276) TERVERIFIKASI.
- D-20 (denominator primer): T4 RUNX1 4-kohort 1069 (659) = 701 + 368 TERVERIFIKASI; 5-kohort 2448 (1483) = 1069 + 1379 TERVERIFIKASI.

## 10. D-C62: label kunci median_os_days di g3-cox-python.json

- Nilai JSON (hari): GSE146173 either 607 / WT 1382; TCGA 489,33 / 365,25; Beat AML baris 386 / 864; Beat AML subjek 470 / 870; AMLSG 480 / 888.
- Satuan benar hari: Beat AML dari overallSurvival (hari, D-23); TCGA bulan x 30,4375 (489,33 = 16,08 bln; 365,25 = 12,00 bln). Catatan JSON menegaskan satuan ini.
- Cocok persis dengan g3-cox-python-check.md §10. Silang R: WT Beat 864 = km-medians 864; WT GSE 1382 = 1382; WT TCGA 365,25 vs 365,28 (selisih pembulatan 0,03 hari).
- Label TIDAK menyesatkan. Batas: median either-gene per kohort tidak punya pembanding langsung di km-medians R (hanya pecahan geno4); AMLSG either 480 hanya dari Python.

## 11. Tindak lanjut untuk koordinator

1. Perbaiki 3 baris "3 kohort (subjek)" T4 dengan nilai §7 sebelum finalisasi (blocking untuk T4, bukan untuk vonis primer).
2. Putuskan penanganan duplikat prep Beat AML untuk Model B (R 1x vs Python 2x per sampel ganda): selisih HR 0,04 tidak mengubah vonis, tapi definisi set analisis harus satu.
3. T1 masih 10 MENUNGGU (di luar butir verifikasi ini).
4. Bila T4 diperbarui ke basis pengganti (subjek pasca-D-28), pakai nilai §12 (3-kohort subjek 1,624/1,360/1,449; n=654), bukan nilai §7 yang pra-D-28.

## 12. D-C68: Verifikasi run Cox pengganti R (g3-repl/)

- Status: SELESAI penuh sekitar 09:05 UTC. 18 file output di muse-5 `.../week2/g3-repl/`, semua 09:05 UTC. Verifikasi ini membaca file CSV/JSON-nya langsung, bukan hanya log.
- Assert lolos (g3-counts-check.json, semua match=true): TCGA-A pasca-D-28 129/90 (RUNX1 17, ASXL1 6, either 20, WT 109); BeatAML-subjek ANY-ROW 320/148 (RUNX1 26, ASXL1 20, either 39, WT 281); GSE37642 primer 368/276.
- Per kohort univariabel (g3-cox-per-cohort.csv): TCGA-A pasca-D-28 RUNX1 1,1974 p 0,55; ASXL1 1,0287 p 0,95; either 1,0567 p 0,85. Kohort lain identik dengan POOL run4 (GSE 1,9877; Beat-baris 1,9200; Beat-subjek 1,5361; AMLSG 1,4961; GSE37642 2,2488).

Meta primer FE HR, p mentah (dari g3-cox-repl-meta.csv):

| Uji | Repl subjek pasca-D-28 (n) | Repl baris pasca-D-28 (n) | POOL baris pra-D-28 (n) | Subjek pra-D-28 (n) |
|---|---|---|---|---|
| RUNX1 | 1,6879 (1,4562-1,9565) p 3,68e-12 (2401) | 1,7229 (1,4889-1,9937) p 2,78e-13 (2437) | 1,7149 (1,4826-1,9837) p 3,86e-13 (2448) | 1,6801 p 5,02e-12 (2412) |
| ASXL1 | 1,5984 (1,2864-1,9860) p 2,30e-05 (2033) | 1,6135 (1,3002-2,0023) p 1,40e-05 (2069) | 1,6047 (1,2931-1,9913) p 1,75e-05 (2080) | 1,5896 p 2,86e-05 (2044) |
| Either | 1,5308 (1,3172-1,7791) p 2,82e-08 (2033) | 1,5631 (1,3473-1,8135) p 3,82e-09 (2069) | 1,5546 (1,3405-1,8029) p 5,36e-09 (2080) | 1,5225 p 3,87e-08 (2044) |

- Holm repl subjek: 1,105e-11 / 2,304e-05 / 5,633e-08 (cocok dengan file). Ketiganya tetap signifikan.
- Urai selisih RUNX1 1,7149 ke 1,6879 (net -0,027): (i) unit baris ke subjek pra-D-28: 1,7149 ke 1,6801 (-0,035; Beat-baris HR 1,92 diganti Beat-subjek 1,54); (ii) D-28 subjek pra ke pasca: 1,6801 ke 1,6879 (+0,008; TCGA 1,147 ke 1,197). ASXL1 net -0,006 (-0,015 unit; +0,009 D-28). Either net -0,024 (-0,032 unit; +0,008 D-28). Semua di bawah 0,04, arah sesuai prediksi, orde p sama. WAJAR.
- Q/I2 repl subjek: RUNX1 Q 6,77 df 4 I2 41,0 persen (POOL baris: Q 7,38 I2 45,8 persen); ASXL1/either I2 0 persen. Wajar.

IPD-2 (strata + usia + NPM1 + FLT3 + TP53), repl vs POOL:

| Uji | Repl subjek pasca-D-28 (1999/1150) | POOL baris pra-D-28 (2043/1178) |
|---|---|---|
| RUNX1 | 1,3439 (1,1213-1,6107) p 0,00138 | 1,3797 (1,1546-1,6487) p 0,000397 |
| ASXL1 | 1,3774 (1,0976-1,7286) p 0,00571 | 1,3837 (1,1043-1,7337) p 0,00477 |
| Either | 1,3542 (1,1508-1,5935) p 0,000261 | 1,3807 (1,1759-1,6212) p 8,23e-05 |

- Urai selisih n 44 (2043 ke 1999): 36 dari unit (Beat baris ke subjek pada complete-case IPD-2) + 8 dari D-28 (8 dari 11 kasus waktu-nol TCGA punya kovariat IPD-2 lengkap; terkonfirmasi independen: log lokal g3-ph-modelb menyebut IPD-2 baris pasca-D-28 n=2035, tepat 2043-8). Selisih E 28 = 21 (unit) + 7 (D-28). Semua HR turun kurang dari 0,04; signifikansi tidak berubah. WAJAR.
- Silang engine: IPD-2 lifelines (g3-cox-primary.csv, n=1999) identik sampai 3 desimal dengan repl R (1,344/1,377/1,354; p 0,00138/0,00571/0,000261). IPD univariat dan IPD-1 juga identik (RUNX1 1,668 p 8,33e-12; IPD-1 1,334 p 0,000169). Catatan kecil: teks g3-cox-primary.md §0 menulis p ASXL1 IPD-2 0,00634, menyimpang dari csv-nya sendiri (0,00571) dan dari repl R; angka csv yang benar. 3-kohort subjek pasca-D-28 (repl meta): RUNX1 1,6238 p 0,00107; ASXL1 1,3598 p 0,101; either 1,4486 p 0,00636; n=654 E=352.

PH Model B, global_p (g3-ph-tests.csv):

| Kohort | RUNX1 | ASXL1 | Either | Vonis |
|---|---|---|---|---|
| BeatAML-subjek | 0,0033 | 0,0012 | 0,0020 | DILANGGAR |
| BeatAML-baris | 0,00019 | 0,00015 | 0,00048 | DILANGGAR (lebih kuat) |
| GSE146173 | 0,909 | 0,805 | 0,925 | Tidak |
| TCGA-A | 0,134 | 0,511 | 0,194 | Tidak |
| AMLSG | 0,277 | 0,253 | 0,291 | Tidak |
| GSE37642 | 0,373 | - | - | Tidak |

- Silang lifelines lokal (g3-ph-modelb.csv, 37 baris, DONE 09:10:46 UTC): arah sama, BeatAML-subjek dilanggar (global_p KM 0,00065/0,00063/0,00056; rank 0,00061/0,00054/0,00049). Nilai p berbeda antar engine (R cox.zph vs lifelines), vonis sama.
- Nuansa: pelanggar di BeatAML-subjek adalah kovariat (usia p sekitar 0,009; log10wbc sekitar 0,02; FLT3-ITD sekitar 0,006-0,009), BUKAN paparan genotipe (RUNX1 p 0,87; ASXL1 p 0,17; either p 0,37). PH univariabel subjek tidak dilanggar (0,66/0,66/0,42). Sekunder: PH univariabel ASXL1 Beat-baris dilanggar (p 0,0024).
- Vonis D-C68: TERVERIFIKASI. Selisih meta/IPD-2 terhadap POOL sepenuhnya dijelaskan unit + D-28, wajar, tidak menandakan masalah. Angka pengganti konsisten lintas engine (R vs lifelines) dan layak dipakai sebagai kanonis.
