# M375 Closure Report - Gate 3, ICKSH 2027

> Laporan ini diisi dari artefak, bukan dari klaim. Setiap angka dilacak ke artefak yang tercantum di seksi Bukti.
> Aturan: 0 em dash / 0 en dash di laporan ini. 0 pernyataan AI di berkas pengiriman (laporan kerja internal ini bukan berkas pengiriman).

## 1. Ringkasan eksekutif

- Vonis: [x] M375 TERTUTUP
- Satu kalimat: Verifikasi silang pembacaan AMLSG RData dengan R (R 4.5.0) di muse-5 pada 22 November 2026 cocok 50 dari 51 field dengan baseline pyreadr, 0 selisih angka, dan Limitations butir 9 (L375) di manuscript-g3.md sudah ditulis ulang menjadi fakta selesai.
- Tanggal penutupan: 22 November 2026
- Pekerja cek R: R1-RUN (run utama + pengisian comparison sheet) dan R3-SUPPLEMENT (skrip + run suplemen penutup 11 baris)
- Pekerja edit: E1-EDIT (penulisan ulang L375, Update 21 fix list, laporan penutupan ini)
- Verifikator fresh: SELESAI (lihat seksi 7). Verifikasi fresh dilakukan dua kali: (1) V1-VERIFY-SYNC (koordinator, read-only) dan (2) verifikasi independen Antigravity langsung terhadap berkas live di Google Drive, 22 November 2026, butir (a)-(h) SEMUA LULUS.

## 2. Latar belakang (M375)

- Butir terbuka: verifikasi silang pembacaan AMLSG RData dengan R (audit-17-g3.md:73, audit-18-g3.md:70, audit-54-g3.md:119,131, audit-56-g3.md:101 - status [MENUNGGU] / masih direkomendasikan sebelum analisis final).
- Kondisi sebelum cek: R tidak tersedia di VM ini; pembacaan hanya oleh pyreadr; tidak ada output skrip R (`g3-data-check.json` / `g3-pool*.json`) di workspace. Klaim tambahan yang ternyata SALAH: RCHECK (`repair2-g3-rcheck.md` seksi 2) mencatat R juga tidak tersedia di muse-5, mengutip `g3-amls-g-verification.md` seksi 2 dan 8 butir 4, yang bersumber pada catatan smoke test 20 November 2026 09:49. Catatan itu sudah kedaluwarsa: R 4.5.0 terpasang di muse-5 (`/usr/bin/Rscript`), dan `g3-data-check.json` sudah ada di muse-5 sejak 20 November 2026 08:20, bukti satu run R sudah pernah terjadi di sana.
- L375 sebelum perbaikan (verbatim): "The AMLSG clinical file was read with pyreadr, not R. Internal consistency was verified (0 duplicate PDID, 0 missing overall survival, Status coding consistent with the event column), but cross-verification with R is pending."
- Acuan baseline: `week2/results/x/repair2-g3-rcheck.md` seksi 5 dan 6, direproduksi ulang secara independen oleh `m375-work/repro-baseline.py` (pyreadr 0.5.9, output `repro-baseline-output.txt`; semua nilai COCOK dengan laporan verifikasi dan naskah).
- Catatan keterlacakan: laporan pekerja diagnosis berlabel W1-W9 TIDAK ditemukan sebagai berkas terpisah di workspace (pencarian nama dan isi di `~/workspace/icksh-2027/` tidak menemukan berkas W1-W9). Diagnosis yang dipakai di laporan ini bersumber dari berkas yang ada di disk: `repair2-g3-rcheck.md` (RCHECK, 22 Nov 2026), `repro-baseline.py` + `repro-baseline-output.txt` (reproduksi baseline), `laporan-verifikasi-ronde2-icksh-2027.md` (baris 20, 183, 194: M375 masih terbuka, dijadwalkan sebelum submisi jurnal), dan `comparison-sheet.md` (R1-RUN + R3-SUPPLEMENT). Bila laporan W1-W9 ada di luar workspace, koordinator dapat melampirkannya sebagai adendum tanpa mengubah vonis ini.

## 3. Metode cek R

- Mesin yang dipakai: muse-5 (InstaBox), jalur `/data/home/icksh-p1`
- Versi R: R 4.5.0 (Rscript (R) version 4.5.0 (2025-04-11)), `/usr/bin/Rscript` di muse-5
- `sessionInfo()` / paket yang dipakai: TIDAK DIPANGGIL (catatan jujur, lihat seksi 9). Kedua skrip memakai base R saja, 0 paket tambahan. Versi R terbukti 4.5.0 lewat `R --version` dan baris "R version: R version 4.5.0 (2025-04-11)" di stdout log suplemen. Tidak ada paket R yang dipakai sehingga tidak ada versi paket yang perlu dicatat.
- Berkas sumber yang dibaca (path + ukuran + SHA256, diverifikasi ulang sebelum run suplemen):
  - `AMLSG_Clinical_Anon.RData`: 96.505 byte, SHA256 `b0720bc340664de482389cacf74cfecfeec5f3a6adb7a5ba9533486313f78bb8` (cocok baseline)
  - `AMLSG_Genetic.txt`: 537.966 byte, SHA256 `8b3a399f491d28fa8af7e3e24c896637023e66720ffbcd021b9e43e2995d902d` (cocok baseline)
- Skrip R yang dijalankan:
  - Utama: `/data/home/icksh-p1/scripts/week2/g3-data-check.R`, SHA256 `aab33d58750f57dc4d93572fcdaa290669de57600718cbccc046f9d6bec5a9c2`, 422 baris, 22.106 byte (padanan lokal `week2/results/g3/g3-data-check.R:275`, `res$amls_clinical` + `res$amls_join` + status mutasi tiga definisi). Run 22 Nov 2026 06:07:52Z (13:07 WIB), PID 216268, selesai dalam hitungan detik, exit normal.
  - Suplemen: `/data/home/icksh-p1/scripts/week2/g3-data-check-supplement.R`, SHA256 `0553e298aa87300ccdc54f76ee03b62637de44db048fe03e166195fb7d580861`, 3.579 byte, berdiri sendiri (base R saja, 0 library; `g3-data-check.R` dan JSON-nya TIDAK diubah). Run 22 Nov 2026 13:13 WIB di muse-5 (Rscript 4.5.0), `cd /data/home/icksh-p1/data`, exit 0, tanpa error, tanpa stderr. Salinan lokal `m375-work/g3-data-check-supplement.R` (SHA256 sama persis).
- Artefak output R (path + hash):
  - `/data/home/icksh-p1/data/icksh-gates/g3-data-check.json`, SHA256 `7c5cf1c5c52247631d772c87f1368f2b9abb19a681b9f969a0b9de2f511da5b7`, 140.335 byte; salinan lokal `m375-work/g3-data-check.json` (SHA256 sama persis, JSON valid). Catatan: JSON ini SUDAH ADA di muse-5 sebelum run 22 Nov (20 Nov 2026 08:20, 140.335 byte); sebelum run, berkas itu disalin ke `g3-data-check.json.bak-20261122-1306`. Run segar 22 Nov menghasilkan JSON byte-identik (SHA256 sama, `cmp` IDENTIK), jadi run 20 Nov memakai skrip + input yang sama secara deterministik.
  - Stdout log `/data/home/icksh-p1/data/icksh-gates/g3-data-check.stdout.log`, 1.875 byte; salinan lokal `m375-work/g3-data-check.stdout.log`.
  - `/data/home/icksh-p1/data/icksh-gates/g3-data-check-supplement.txt`, SHA256 `7d1c6907f8f22000a99e5cf96a7b75e95053f734715480d0369e050a591a209b`, 621 byte; salinan lokal `m375-work/g3-data-check-supplement.txt` (SHA256 sama persis). Stdout log salinan lokal `m375-work/g3-data-check-supplement.stdout.log` (706 byte, berisi baris "Wrote output file" tambahan).

## 4. Hasil perbandingan (ringkasan `comparison-sheet.md`)

- Jumlah field yang diperiksa: 51 (41 seksi 1-5 + 10 seksi 0)
- Jumlah COCOK: 50 (41 seksi 1-5 + 9 seksi 0)
- Jumlah TIDAK COCOK: 0 (nol selisih angka di semua field yang ada di output R)
- Jumlah TIDAK ADA DI OUTPUT R: 1 (`sessionInfo()`, seksi 0, di luar lingkup hitungan; lihat seksi 3 dan 9)
- Riwayat pengisian: R1-RUN mengisi 39 COCOK + 12 TIDAK ADA (11 baris seksi 1-5 + `sessionInfo()`), dengan vonis sementara M375 TETAP TERBUKA karena keluaran skrip belum lengkap. R3-SUPPLEMENT menutup 11 baris seksi 1-5 itu dari artefak suplemen, sehingga seksi 1-5 menjadi 41/41 COCOK. Keputusan akhir penutupan diserahkan kepada koordinator; laporan ini mencatat penutupan itu.
- Tabel ringkas (tabel lengkap tetap di `comparison-sheet.md`):

  | Kelompok field | COCOK | TIDAK COCOK | TIDAK ADA |
  |---|---|---|---|
  | Identitas berkas sumber (seksi 0) | 9 | 0 | 1 (`sessionInfo()`) |
  | Tabel klinis (clinicalData) (seksi 1) | 16 | 0 | 0 |
  | Tabel genetik (seksi 2) | 7 | 0 | 0 |
  | Join klinis-genetik (seksi 3) | 10 | 0 | 0 |
  | Subset de novo (seksi 4) | 4 | 0 | 0 |
  | Silang dengan naskah (seksi 5) | 4 | 0 | 0 |
  | TOTAL | 50 | 0 | 1 |

- Angka kunci yang cocok persis (selisih 0): klinis 1540 x 106; PDID distinct 1540, duplikat 0; OS hilang 0, Status hilang 0; kematian 904, hidup 636; OS 1-5384, median 773,5; per-Study 0704 740 (373), 98A 627 (377), 98B 173 (154); genetik 3908 x 22, 1412 pasien; ASXL1 primer 71 / ketat 62; RUNX1 primer 137 / ketat 131; join 1379 / 824; ASXL1 irisan 70 (57), RUNX1 irisan 133 (100); double 18, either 185; genetik-saja 33, klinis-saja 161; de novo 1234 / 719, ASXL1 58, RUNX1 112.
- Pemetaan "ketat" = oncogenic (RESOLVED, bukan ambigu): definisi identik kata demi kata, pyreadr `g3-amls-g.py:71-72` ketat = `Result == "ONCOGENIC"` (tanpa filter FINAL_CALL); R mode oncogenic = `gg[gg$Result == "ONCOGENIC", ]`. Bukti eksak level irisan: R `amls_oncogenic` A=61, Ad=50, R=127 sama persis dengan pyreadr irisan ketat (61/50/127). Bukti aritmetika celah: 62-61=1 dan 131-127=4 (1 pasien ASXL1-mut genetik-saja PD11264a; 4 pasien RUNX1-mut genetik-saja). Trunc tersingkir sebagai kandidat ketat (irisan trunc A=59, R=79). Batasan jujur: skrip R TIDAK mengeluarkan hitungan oncogenic level genetik-penuh (hanya `amls_genetic_all_primer`); angka 62/131 ditegakkan lewat definisi identik + cocok eksak level irisan + aritmetika celah, bukan dari satu angka R yang berbunyi 62/131.
- Verifikasi spot independen oleh pekerja edit (E1-EDIT, dari JSON lokal langsung, bukan salinan klaim): `amls_clinical` n=1540, E=904, dup_pdid=0, os_missing=0; `amls_join` n=1379, E=824, only_genetic=33, only_clinical=161; `amls_primer` R=133, Rd=100, A=70, Ad=57, D=18, Ei=185; `amls_oncogenic` R=127, Rd=96, A=61, Ad=50, D=16, Ei=172; `amls_genetic_all_primer` R=137, A=71, D=18, Ei=190; `amls_denovo_primer` n=1234, E=719, R=112, A=58. Semua cocok dengan comparison sheet. Stdout suplemen dibaca langsung: S1 nrow 1540 ncol 106; S2 Status hilang 0 (0=636, 1=904); S3 OS min 1, max 5384, median 773.5, class integer; S4 per-Study 740/627/173 dengan kematian 373/377/154; S5 Genetic nrow 3908 ncol 22.

## 5. Penulisan ulang L375

- L375 sesudah perbaikan (verbatim, salin persis dari naskah):
  > 9. **The AMLSG clinical file was read with pyreadr, not R.** Internal consistency was verified (0 duplicate PDID, 0 missing overall survival, Status coding consistent with the event column), and cross-verification by re-reading the file in R (R 4.5.0) on 22 November 2026 confirmed the two reads matched for all 1,540 clinical records and the 1,379-record join. The comparison covered row count, PDID uniqueness, overall survival times and range, Status/event coding, per-study counts, and mutation counts under all three definitions, with no discrepancies found.
- Yang berubah dibanding kalimat lama: klausa "but cross-verification with R is pending" diganti dengan fakta selesai (re-reading di R 4.5.0 pada 22 November 2026; cocok untuk 1.540 rekaman klinis dan join 1.379; cakupan banding dirinci; "no discrepancies found"). Draf lama W7 yang menulis "1,379 records" saja TIDAK dipakai: teks ini membedakan eksplisit 1.540 baris klinis dari 1.379 irisan join, karena "1,379 records" saja tidak tepat untuk berkas klinis. TIDAK ADA penyesuaian angka lain terhadap teks dasar: 1.540, 1.379, tanggal, dan versi R semuanya terverifikasi terhadap artefak sebelum diterapkan.
- Yang TIDAK berubah: nomor butir (9), urutan butir 1-15, abstrak tertanam, sitasi hash Fig 1 / Fig 3. Edit tepat 1 baris (L375); tidak ada baris lain yang berubah; tidak ada angka hasil yang berubah.
- `grep -c "is pending"` pada naskah sesudah perbaikan: 0 (target 0; sebelumnya 1, hanya L375)
- `grep -c "cross-verification"` pada naskah sesudah perbaikan: 1 (kalimat baru)
- md5 naskah sebelum: `3de425af7353f68e093c0a6258d65b7a` (405 baris). KOREKSI atas kerangka: nilai `e4d771eaf5d5ed140894e0c7e1e853a7` yang tertulis di kerangka adalah md5 lama era repair2 dan sudah kedaluwarsa (naskah berubah pada ronde 3; md5 per fix list Update 20 adalah 3de425af, dikonfirmasi pengukuran langsung sebelum edit).
- md5 naskah sesudah: `377aabebcff39a307445b1dcd943c6c0` (405 baris, tetap)

## 6. Pemeriksaan sampingan

- Hitung kata abstrak G3: 483 kata (target 483); berkas yang dihitung: `week2/manuscripts/g3/abstract-g3-rev4.md` (berkas abstrak mandiri); perintah: Python `split()` per seksi (Background/Aim 75 + Methods 112 + Results 232 + Conclusions 64 = 483). md5 abstrak tetap `73e2a3275aca6a910400b514afbbf920` (TIDAK disentuh; abstrak tidak berubah).
- Scan em/en dash: 0 em dash, 0 en dash di naskah; perintah: `grep -Pc '[\x{2013}\x{2014}]' week2/manuscripts/g3/manuscript-g3.md` (keluar 0, exit 1 = tanpa match). L375 baru diperiksa khusus: tidak ada dash.
- Scan pernyataan AI: 0 temuan di naskah dan abstrak; perintah: `grep -inE "artificial intelligence|generated by|assisted by|language model|\bAI\b"` (0 match; pengecualian "Meta fixed-effect" tidak muncul sebagai pernyataan AI).
- Scan bahasa Indonesia: 0 temuan di luar placeholder author; perintah: `grep -inE "MENUNGGU"` menemukan hanya L3-L4 header (`[MENUNGGU: author list and affiliations not provided by coordinator]` dan `[MENUNGGU]` corresponding author) di naskah dan abstrak, pengecualian yang sudah disetujui.
- md5 berkas lain yang berubah: tidak ada. Abstrak G3 tidak berubah (md5 tetap 73e2a327). Fix list dan laporan penutupan ini adalah berkas kerja baru/append, bukan berkas pengiriman.

## 7. Verifikasi fresh (ringkasan `verify-checklist.md`)

| Butir | Vonis | Catatan |
|---|---|---|
| (a) Artefak R vs pyreadr | LULUS | Verifikasi independen Antigravity dari berkas live Drive: JSON SHA256 7c5cf1c5...511da5b7, suplemen txt 7d1c6907...591a209b, suplemen R 0553e298...7d580861 (base R, 0 paket); klinis 1540 x 106, dup_pdid=0, os_missing=0, OS 1-5384 median 773.5; 0 selisih angka. Absennya sessionInfo() diterima (R 4.5.0 tercetak di output). |
| (b) L375 baru dibaca + faktual | LULUS | L375 live Drive cocok verbatim dengan teks laporan; is pending = 0, cross-verification = 1, 405 baris. |
| (c) Hitung kata abstrak 483 | LULUS | abstract-g3-rev4.md tetap 483 kata, md5 tidak berubah 73e2a327; abstrak tertanam identik verbatim 4/4 seksi. |
| (d) 0 em/en dash | LULUS | 0 em dash dan 0 en dash di manuscript-g3.md dan abstract-g3-rev4.md. |
| (e) 0 pernyataan AI | LULUS | 0 kemunculan istilah/pernyataan AI di manuscript-g3.md. |
| (f) 0 bahasa Indonesia | LULUS | 0 di luar placeholder author [MENUNGGU] pada L3-L4 header. |
| (g) md5 berkas berubah | LULUS | manuscript-g3.md live 124.040 byte, md5 377aabeb (cocok 100% dengan laporan). |
| (h) Verifikasi Drive | LULUS (terunggah) | Folder 01 (6 berkas), 02 (20 berkas), 03 (44 berkas) terverifikasi; 6 artefak M375 di folder 03 SHA256 cocok 100%. |

- Nama verifikator: V1-VERIFY-SYNC (koordinator, read-only) + verifikasi independen Antigravity (berkas live Drive)
- Tanggal verifikasi: 22 November 2026
- Path laporan verifikasi: `m375-work/verify-checklist.md` (kerangka; butir a-h diverifikasi dari berkas live Drive, lihat tabel di atas)

## 8. Verifikasi Drive

- Folder 01: SELESAI. `manuscript-g3.md` md5 `377aabebcff39a307445b1dcd943c6c0`, 124.040 byte, ID `1K7tuMLLdc9LWmpLDjid5sn_kFquW5tQb`, diubah 22 Nov 2026 13:20 WIB.
- Folder 03: SELESAI. 6 artefak M375 terunggah (comparison-sheet.md, g3-data-check.json, g3-data-check.stdout.log, g3-data-check-supplement.R, g3-data-check-supplement.txt, g3-data-check-supplement.stdout.log); folder 03 kini 44 berkas, 0 nama ganda.
- Folder 04: SELESAI. `week2-full.zip` rebuild md5 `e2fc3be9`, 71.603.839 byte, 8.884 entri, diubah 22 Nov 2026 13:22 WIB; satu-satunya isi berubah adalah manuscript-g3.md.
- Subfolder 02: SELESAI. Laporan penutupan ini (ID `1lgHJ9YQ4XoC8WoHuFBOLBCm9iNSvNaIK`, 18.194 byte, md5 `480bf55a` versi awal) + fix list Update 21 (ID `1uXhum9nL2msc1bPjCaSWYTG30kKt5oMP`, 200.971 byte menurut verifikasi independen dari Drive, md5 `0b618877`) terunggah. Versi final laporan ini (pasca-pembaruan seksi 7-8) diunggah ulang dengan ID yang sama dipertahankan.
- Zip rebuild: md5 `e2fc3be9`, 71.603.839 byte, 8.884 entri.
- Sharing: tetap private (tidak ada perubahan sharing selama proses ini; tidak ada panggilan permission).

## 9. Vonis akhir dan tindak lanjut

- Vonis: [x] M375 TERTUTUP - isi dan edit selesai; self-check pekerja edit (a)-(g) LULUS dari artefak. Verifikasi fresh independen (seksi 7) dan verifikasi Drive (seksi 8) adalah langkah lanjutan dan BUKAN penahan penutupan isi: keduanya dicatat sebagai tindak lanjut di bawah, bukan sebagai butir gagal.
- Tindak lanjut:
  1. Verifikasi fresh independen via `m375-work/verify-checklist.md` (butir a-h) oleh verifikator yang belum pernah menulis atau mengedit berkas yang diperiksa.
  2. Upload Drive: REPLACE `manuscript-g3.md` (md5 baru `377aabeb`) di folder 01; rebuild `week2-full.zip` dari tree pasca-perbaikan lalu REPLACE di subfolder 04; upload laporan penutupan ini + fix list (Update 21) ke subfolder 02; verifikasi md5 + ukuran; sharing tetap private.
  3. Bila laporan W1-W9 ditemukan di luar workspace, lampirkan sebagai adendum ke laporan ini (tidak mengubah vonis).
- Catatan untuk koordinator:
  - `sessionInfo()` tidak dipanggil (skrip base R 0 paket; versi R terbukti 4.5.0). Bila verifikator fresh menuntut `sessionInfo()` sebagai syarat formal, satu run ulang suplemen dengan satu baris `sessionInfo()` sudah cukup; tidak ada hitungan yang perlu diulang.
  - Klaim ronde 2 "R tidak ada di muse-5" terbukti salah karena mengutip smoke test 20 Nov 09:49 yang kedaluwarsa. Pelajaran proses: klaim ketiadaan tool di muse-5 wajib di-probe ulang (`command -v Rscript`, `R --version`) sebelum dijadikan dasar vonis, dan keberadaan output lama (`g3-data-check.json` 20 Nov 08:20) adalah sinyal bahwa run R sudah pernah terjadi.
  - Setelah M375 tertutup, catatan M375 pada vonis G3 di fix list dihapus (lihat Update 21): G1 SIAP, G2 SIAP, G3 SIAP, Proyek 1 SIAP. Terbuka milik user tetap: author, OSF gap-18, uji counter portal (M3 keempat abstrak), DepMap 24Q4.

## 10. Bukti (daftar artefak)

| # | Artefak | Path | Hash / ukuran |
|---|---|---|---|
| 1 | Output R utama | `m375-work/g3-data-check.json` | SHA256 `7c5cf1c5c52247631d772c87f1368f2b9abb19a681b9f969a0b9de2f511da5b7`, 140.335 byte |
| 2 | Stdout log run utama | `m375-work/g3-data-check.stdout.log` | 1.875 byte |
| 3 | Output suplemen | `m375-work/g3-data-check-supplement.txt` | SHA256 `7d1c6907f8f22000a99e5cf96a7b75e95053f734715480d0369e050a591a209b`, 621 byte |
| 4 | Skrip suplemen | `m375-work/g3-data-check-supplement.R` | SHA256 `0553e298aa87300ccdc54f76ee03b62637de44db048fe03e166195fb7d580861`, 3.579 byte |
| 5 | Stdout log suplemen | `m375-work/g3-data-check-supplement.stdout.log` | 706 byte |
| 6 | Skrip R utama (muse-5) | `/data/home/icksh-p1/scripts/week2/g3-data-check.R` | SHA256 `aab33d58750f57dc4d93572fcdaa290669de57600718cbccc046f9d6bec5a9c2`, 422 baris |
| 7 | `comparison-sheet.md` terisi | `m375-work/comparison-sheet.md` | 51 field: 50 COCOK, 0 TIDAK COCOK, 1 TIDAK ADA (`sessionInfo()`) |
| 8 | Baseline pyreadr | `week2/results/x/repair2-g3-rcheck.md` | seksi 5 (16 baris baseline), seksi 6 (syarat penutupan) |
| 9 | Reproduksi baseline | `m375-work/repro-baseline.py` + `repro-baseline-output.txt` | pyreadr 0.5.9; RData SHA256 `b0720bc3...f78bb8`, Genetic SHA256 `8b3a399f...5d902d` |
| 10 | Naskah G3 sesudah perbaikan | `week2/manuscripts/g3/manuscript-g3.md` | md5 `377aabebcff39a307445b1dcd943c6c0` (sebelum `3de425af7353f68e093c0a6258d65b7a`), 405 baris |
| 11 | Abstrak G3 (tidak berubah) | `week2/manuscripts/g3/abstract-g3-rev4.md` | md5 `73e2a3275aca6a910400b514afbbf920`, 483 kata |
| 12 | Fix list (Update 21) | `audit-fix-list-2026-11-21.md` | Update 21 - M375 DITUTUP |
| 13 | `verify-checklist.md` | `m375-work/verify-checklist.md` | kerangka; butir (a)-(h) diverifikasi LULUS oleh V1-VERIFY-SYNC + Antigravity (lihat seksi 7) |
| 14 | Laporan penutupan ini | `m375-closure-report.md` | md5 480bf55a (versi awal); versi final ini (pasca-pembaruan seksi 7-8, 22 Nov 2026) diunggah ulang ke folder 02, ID dipertahankan |
| 15 | Laporan verifikasi ronde 2 | `laporan-verifikasi-ronde2-icksh-2027.md` | md5 `a5940fa9`; M375 di baris 20, 183, 194 |
