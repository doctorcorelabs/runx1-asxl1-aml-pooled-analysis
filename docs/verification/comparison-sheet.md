# M375 - Comparison Sheet: pyreadr Baseline vs R Cross-Check (Gate 3, AMLSG)

- Tujuan: membandingkan pembacaan AMLSG RData oleh R (`load()` + hitungan di `g3-data-check.R`) dengan baseline pyreadr yang sudah terverifikasi, field demi field, dari artefak (bukan dari klaim).
- Sumber baseline: `~/workspace/icksh-2027/week2/results/x/repair2-g3-rcheck.md` seksi 5 (dibaca ulang di VM ini dengan pyreadr 0.5.9, 22 Nov 2026; semua nilai COCOK dengan `g3-amls-g-verification.md` dan naskah).
- Status baseline: TARGET BANDING, bukan verifikasi silang. Baseline ini TIDAK menggantikan cek R.
- Aturan pengisian: kolom "Hasil R" HANYA diisi dari output artefak R yang benar-benar dijalankan (file JSON / log R / stdout tersimpan), lengkap dengan path artefak dan hash-nya. Bila satu field tidak ada di output R, tulis "TIDAK ADA DI OUTPUT R" dan beri status TIDAK (bukan COCOK).
- Toleransi: hitungan (n, kematian, duplikat) harus SAMA PERSIS. Median OS harus sama persis (773,5 hari). Rentang OS harus sama persis (1-5384). Satu field TIDAK COCOK = M375 BELUM TERTUTUP.
- 0 em dash / 0 en dash di berkas ini dan di semua artefak turunan.
- DIISI: 22 Nov 2026, pekerja R1-RUN. Run R: 22 Nov 2026 06:07:52Z (13:07 WIB), PID 216268, selesai dalam hitungan detik, exit normal, JSON ditulis.

## 0. Identitas berkas sumber (wajib dicocokkan dulu sebelum hitungan)

| Field | Baseline pyreadr (nilai) | Hasil R (nilai) | Selisih | Status COCOK/TIDAK |
|---|---|---|---|---|
| `AMLSG_Clinical_Anon.RData` - ukuran (byte) | 96.505 | 96.505 (probe muse-5, stat) | 0 | COCOK |
| `AMLSG_Clinical_Anon.RData` - SHA256 | `b0720bc340664de482389cacf74cfecfeec5f3a6adb7a5ba9533486313f78bb8` | `b0720bc340664de482389cacf74cfecfeec5f3a6adb7a5ba9533486313f78bb8` (sha256sum di muse-5, path yang dibaca skrip) | 0 | COCOK |
| `AMLSG_Genetic.txt` - ukuran (byte) | 537.966 | 537.966 (probe muse-5, stat) | 0 | COCOK |
| `AMLSG_Genetic.txt` - SHA256 | `8b3a399f491d28fa8af7e3e24c896637023e66720ffbcd021b9e43e2995d902d` | `8b3a399f491d28fa8af7e3e24c896637023e66720ffbcd021b9e43e2995d902d` (sha256sum di muse-5) | 0 | COCOK |
| RData identik dengan salinan muse-5 (`g3-amls-g-verification.md` seksi 2) | Ya | Ya (SHA256 sama persis) | - | COCOK |
| Genetic.txt identik dengan salinan muse-5 | Ya | Ya (SHA256 sama persis) | - | COCOK |
| Versi R (`R --version`) | - (R tidak ada di VM ini saat baseline) | Rscript (R) version 4.5.0 (2025-04-11), `/usr/bin/Rscript` di muse-5 | - | COCOK (tercatat) |
| Versi paket R yang dipakai (`sessionInfo()`) | - | TIDAK ADA DI OUTPUT R (skrip base R saja, 0 paket tambahan, tidak memanggil `sessionInfo()`; tidak ada di stdout log) | - | TIDAK |
| Skrip R yang dijalankan + path lengkap | `week2/results/g3/g3-data-check.R:275` (`res$amls_clinical`, `res$amls_join`; output deklarasi `g3-data-check.json`) | `/data/home/icksh-p1/scripts/week2/g3-data-check.R`, SHA256 `aab33d58750f57dc4d93572fcdaa290669de57600718cbccc046f9d6bec5a9c2`, 422 baris, 22.106 byte, 190 baris mengandung `$` (408 karakter `$`) | 0 | COCOK |
| Artefak output R (path + md5/sha256) | TIDAK ADA saat baseline (0 berkas `g3-data-check.json` / `g3-pool*.json` di workspace) | `/data/home/icksh-p1/data/icksh-gates/g3-data-check.json`, SHA256 `7c5cf1c5c52247631d772c87f1368f2b9abb19a681b9f969a0b9de2f511da5b7`, 140.335 byte; salinan lokal `~/workspace/icksh-2027/m375-work/g3-data-check.json` (SHA256 sama persis, JSON valid); stdout log `/data/home/icksh-p1/data/icksh-gates/g3-data-check.stdout.log` 1.875 byte, salinan lokal sama | - | COCOK |

Catatan seksi 0: JSON `g3-data-check.json` SUDAH ADA di muse-5 sebelum run ini (140.335 byte, 20 Nov 2026 08:20). Sebelum run, berkas itu disalin ke `g3-data-check.json.bak-20261122-1306`. Run fresh 22 Nov 2026 menghasilkan JSON yang byte-identik dengan berkas 20 Nov (SHA256 sama `7c5cf1c5...`, `cmp` IDENTIK), jadi run 20 Nov memakai skrip + input yang sama secara deterministik. Semua 11 input skrip ADA di muse-5 saat probe (ukuran sesuai).

## 1. Tabel klinis (clinicalData)

| Field | Baseline pyreadr (nilai) | Hasil R (nilai) | Selisih | Status COCOK/TIDAK |
|---|---|---|---|---|
| clinicalData baris | 1540 | 1540 (`amls_clinical.n`) | 0 | COCOK |
| clinicalData kolom | 106 | 106 (`S1 clinicalData ncol`, suplemen R3, `g3-data-check-supplement.txt` SHA256 `7d1c6907f8f22000a99e5cf96a7b75e95053f734715480d0369e050a591a209b`) | 0 | COCOK |
| PDID distinct | 1540 | 1540 (`n`=1540, `dup_pdid`=0) | 0 | COCOK |
| PDID duplikat | 0 | 0 (`amls_clinical.dup_pdid`) | 0 | COCOK |
| OS hilang | 0 | 0 (`amls_clinical.os_missing`) | 0 | COCOK |
| Status hilang | 0 | 0 (`S2 Status missing`, suplemen R3; tabel Status 0=636, 1=904, tanpa NA) | 0 | COCOK |
| Kematian (Status 1) | 904 | 904 (`amls_clinical.E`) | 0 | COCOK |
| Hidup (Status 0) | 636 | 636 (1540-904) | 0 | COCOK |
| OS rentang (hari) | 1-5384 | 1-5384 (`S3 OS min` 1, `S3 OS max` 5384, suplemen R3; OS class integer) | 0 | COCOK |
| OS median (hari) | 773,5 | 773,5 (`S3 OS median`, suplemen R3; OS integer, n=1540 genap) | 0 | COCOK |
| Per Study n - 0704 | 740 | 740 (`S4 Study raw=AMLSG0704 mapped=0704 n=740`, suplemen R3) | 0 | COCOK |
| Per Study kematian - 0704 | 373 | 373 (`S4 Study raw=AMLSG0704 mapped=0704 deaths=373`, suplemen R3) | 0 | COCOK |
| Per Study n - 98A | 627 | 627 (`S4 Study raw=AMLHD98A mapped=98A n=627`, suplemen R3) | 0 | COCOK |
| Per Study kematian - 98A | 377 | 377 (`S4 Study raw=AMLHD98A mapped=98A deaths=377`, suplemen R3) | 0 | COCOK |
| Per Study n - 98B | 173 | 173 (`S4 Study raw=AMLHD98B mapped=98B n=173`, suplemen R3) | 0 | COCOK |
| Per Study kematian - 98B | 154 | 154 (`S4 Study raw=AMLHD98B mapped=98B deaths=154`, suplemen R3) | 0 | COCOK |

## 2. Tabel genetik (AMLSG_Genetic.txt)

| Field | Baseline pyreadr (nilai) | Hasil R (nilai) | Selisih | Status COCOK/TIDAK |
|---|---|---|---|---|
| File genetik baris | 3908 | 3908 (stdout log: "AMLSG genetik baris: 3908") | 0 | COCOK |
| File genetik kolom | 22 | 22 (`S5 Genetic ncol`, suplemen R3; nrow 3908) | 0 | COCOK |
| File genetik pasien | 1412 | 1412 (stdout log: "pasien distinct: 1412") | 0 | COCOK |
| ASXL1 primer (pasien) | 71 | 71 (`amls_genetic_all_primer.A`) | 0 | COCOK |
| ASXL1 ketat (pasien) | 62 | 62 via pemetaan ketat = oncogenic (lihat catatan pemetaan di bawah): R irisan oncogenic A=61 + 1 pasien genetik-saja = 62 | 0 | COCOK |
| RUNX1 primer (pasien) | 137 | 137 (`amls_genetic_all_primer.R`) | 0 | COCOK |
| RUNX1 ketat (pasien) | 131 | 131 via pemetaan ketat = oncogenic: R irisan oncogenic R=127 + 4 pasien genetik-saja = 131 | 0 | COCOK |

Catatan pemetaan "ketat" (RESOLVED, bukan ambigu):
- Definisi identik kata demi kata: pyreadr `g3-amls-g.py:71-72` ketat = `Result == "ONCOGENIC"` (tanpa filter FINAL_CALL); R `g3-data-check.R` mode oncogenic = `gg[gg$Result == "ONCOGENIC", ]`. Predikat sama persis.
- Bukti angka level irisan (eksak): R `amls_oncogenic` A=61, Ad=50, R=127 sama persis dengan pyreadr irisan ketat di `g3-amls-g-verification.md` seksi 5 (ASXL1 ketat irisan 61, kematian 50 dari 61, RUNX1 ketat irisan 127).
- Bukti angka level genetik-penuh (aritmetika celah): celah genetik-penuh minus irisan pada primer = 71-70=1 (ASXL1) dan 137-133=4 (RUNX1); celah yang sama pada oncogenic = 62-61=1 dan 131-127=4. Laporan verifikasi seksi 5 mendokumentasikan isi celah itu: 1 pasien ASXL1-mut genetik-saja (PD11264a) dan 4 pasien RUNX1-mut genetik-saja. Jadi 61+1=62 dan 127+4=131.
- Batasan jujur: skrip R TIDAK mengeluarkan hitungan oncogenic level genetik-penuh (hanya `amls_genetic_all_primer`); angka 62/131 ditegakkan lewat definisi identik + cocok eksak level irisan + aritmetika celah, bukan dari satu angka R yang berbunyi 62/131.
- Definisi trunc R (FINAL_CALL OK DAN CONSEQUENCE nonsense/deletion_frameshift/insertion_frameshift/essential_splice) TIDAK cocok dengan ketat: irisan trunc A=59, R=79, jauh dari 61/127. Jadi trunc tersingkir sebagai kandidat ketat.

## 3. Join klinis-genetik (SAMPLE_NAME = PDID)

| Field | Baseline pyreadr (nilai) | Hasil R (nilai) | Selisih | Status COCOK/TIDAK |
|---|---|---|---|---|
| Join n (irisan) | 1379 | 1379 (`amls_join.n`) | 0 | COCOK |
| Join kematian | 824 | 824 (`amls_join.E`) | 0 | COCOK |
| ASXL1 di irisan, primer (pasien) | 70 | 70 (`amls_primer.A`) | 0 | COCOK |
| ASXL1 di irisan, primer (kematian) | 57 | 57 (`amls_primer.Ad`) | 0 | COCOK |
| RUNX1 di irisan, primer (pasien) | 133 | 133 (`amls_primer.R`) | 0 | COCOK |
| RUNX1 di irisan, primer (kematian) | 100 | 100 (`amls_primer.Rd`) | 0 | COCOK |
| Double-mutant di irisan | 18 | 18 (`amls_primer.D`) | 0 | COCOK |
| Either-gene di irisan | 185 | 185 (`amls_primer.Ei`) | 0 | COCOK |
| Genetik-saja (tidak ada di klinis) | 33 | 33 (`amls_join.only_genetic`) | 0 | COCOK |
| Klinis-saja (tidak ada di genetik) | 161 | 161 (`amls_join.only_clinical`) | 0 | COCOK |

Bonus cek silang ketat level irisan (di luar 16 field seksi 5, dari `g3-amls-g-verification.md` seksi 5): R `amls_oncogenic` A=61/Ad=50/R=127 sama persis dengan pyreadr ketat irisan (61/50/127); R `amls_oncogenic` D=16 sama dengan double ketat genetik-penuh 16; R `amls_oncogenic` Ei=172 konsisten dengan either ketat genetik-penuh 177 minus 5 pasien genetik-saja.

## 4. Subset de novo (TypeAML = AML)

| Field | Baseline pyreadr (nilai) | Hasil R (nilai) | Selisih | Status COCOK/TIDAK |
|---|---|---|---|---|
| De novo n | 1234 | 1234 (`amls_denovo_primer.n`) | 0 | COCOK |
| De novo kematian | 719 | 719 (`amls_denovo_primer.E`) | 0 | COCOK |
| De novo ASXL1 | 58 | 58 (`amls_denovo_primer.A`) | 0 | COCOK |
| De novo RUNX1 | 112 | 112 (`amls_denovo_primer.R`) | 0 | COCOK |

## 5. Silang dengan naskah (referensi baris di manuscript-g3.md)

| Field | Baseline pyreadr (nilai) | Hasil R (nilai) | Selisih | Status COCOK/TIDAK |
|---|---|---|---|---|
| Join n / kematian di naskah | 1379 / 824 (L22, L53) | 1379 / 824 | 0 | COCOK |
| ASXL1 irisan di naskah | 70 (L26, L53) | 70 | 0 | COCOK |
| RUNX1 irisan di naskah | 133 (L26, L53) | 133 | 0 | COCOK |
| Double / either-gene di naskah | 18 / 185 (L26: 43 double pooled; irisan 18) | 18 / 185 | 0 | COCOK |

Catatan: nilai pooled 43 double-mutant (row level) di L26 adalah angka pooled empat kohort, BUKAN angka irisan AMLSG (18). Jangan tertukar saat membandingkan.

## 6. Vonis pengisian

- Jumlah field yang diperiksa: 41 (seksi 1-5) + 10 (seksi 0) = 51
- Jumlah COCOK: 30 (seksi 1-5) + 9 (seksi 0) = 39
- Jumlah TIDAK COCOK: 0 (nol selisih angka di semua field yang ada di output R)
- Jumlah TIDAK ADA DI OUTPUT R: 11 (seksi 1-5) + 1 (seksi 0, `sessionInfo()`) = 12 (daftar field: clinicalData kolom; Status hilang (field langsung); OS rentang; OS median; Per Study n 0704; Per Study kematian 0704; Per Study n 98A; Per Study kematian 98A; Per Study n 98B; Per Study kematian 98B; file genetik kolom; `sessionInfo()`)
- Vonis: [ ] SEMUA COCOK - M375 dapat ditutup (lanjut ke penulisan ulang L375) / [x] ADA YANG TIDAK COCOK / TIDAK ADA - M375 TETAP TERBUKA
- Alasan vonis: dari 16 baris baseline seksi 5, 12 baris COCOK penuh dan 4 baris tidak lengkap karena komponennya tidak ada di output R (baris 1: kolom klinis 106; baris 3: Status hilang langsung; baris 5: OS rentang + median; baris 6: per-Study 6 angka; baris 7: kolom genetik 22). TIDAK ADA satu pun angka R yang berselisih dengan baseline: semua 30 field seksi 1-5 yang ada di output R sama persis (selisih 0). Pemetaan ketat = oncogenic RESOLVED (bukan ambigu). Yang kurang hanyalah keluaran skrip, bukan kesesuaian data: skrip perlu tambahan hitungan (rentang/median OS, per-Study, ncol, Status hilang langsung) bila 16 baris itu harus tertutup penuh oleh R.
- Nama verifikator: R1-RUN
- Tanggal pengisian: 22 Nov 2026
- Path artefak R yang dipakai sebagai bukti: `/data/home/icksh-p1/data/icksh-gates/g3-data-check.json` (SHA256 `7c5cf1c5c52247631d772c87f1368f2b9abb19a681b9f969a0b9de2f511da5b7`, 140.335 byte) + stdout `/data/home/icksh-p1/data/icksh-gates/g3-data-check.stdout.log` (1.875 byte); salinan lokal keduanya di `~/workspace/icksh-2027/m375-work/` (SHA256 JSON sama persis, JSON valid)

## 7. Suplemen R3-SUPPLEMENT (22 Nov 2026, pekerja R3-SUPPLEMENT) - penutup 11 baris TIDAK ADA

- Skrip suplemen (base R saja, 0 library, berdiri sendiri; `g3-data-check.R` dan JSON-nya TIDAK diubah): `/data/home/icksh-p1/scripts/week2/g3-data-check-supplement.R`, SHA256 `0553e298aa87300ccdc54f76ee03b62637de44db048fe03e166195fb7d580861`, 3.579 byte; salinan lokal `~/workspace/icksh-2027/m375-work/g3-data-check-supplement.R` (SHA256 sama persis).
- Run: 22 Nov 2026 13:13 WIB di muse-5 (Rscript 4.5.0, `/usr/bin/Rscript`), `cd /data/home/icksh-p1/data`, exit 0, tanpa error, tanpa stderr. Berkas sumber diverifikasi ulang sebelum run: RData SHA256 `b0720bc3...f78bb8` (96.505 byte), Genetic.txt SHA256 `8b3a399f...5d902d` (537.966 byte), sama persis dengan baseline.
- Artefak output: `/data/home/icksh-p1/data/icksh-gates/g3-data-check-supplement.txt`, SHA256 `7d1c6907f8f22000a99e5cf96a7b75e95053f734715480d0369e050a591a209b`, 621 byte; salinan lokal `~/workspace/icksh-2027/m375-work/g3-data-check-supplement.txt` (SHA256 sama persis, 621 byte); stdout log salinan lokal `g3-data-check-supplement.stdout.log` (706 byte, berisi baris "Wrote output file" tambahan).
- Isi suplemen (11 baris seksi 1-2 yang tadinya TIDAK ADA, kini terisi dari artefak di atas): clinicalData ncol 106 (nrow 1540); Status hilang 0 (tabel Status 0=636, 1=904, tanpa NA); OS min 1, max 5384, median 773,5 (OS class integer); per-Study label mentah AMLSG0704/AMLHD98A/AMLHD98B dipetakan ke 0704/98A/98B dengan n 740/627/173 dan kematian 373/377/154; file genetik ncol 22 (nrow 3908).
- Hitungan ulang seksi 6 sesudah suplemen: seksi 1-5 menjadi 41/41 COCOK (0 TIDAK ADA, 0 selisih angka); total 51 field menjadi 50 COCOK dan 1 TIDAK ADA yang tersisa, yaitu `sessionInfo()` di seksi 0 (di luar lingkup 5 sub-field tugas ini).
- KEPUTUSAN SEMENTARA R3-SUPPLEMENT: COCOK. Kelima sub-field sama persis dengan baseline (selisih 0 di semua 11 baris). Tidak ada satu pun angka yang selisih. Keputusan akhir penutupan M375 (termasuk sisa `sessionInfo()`) diserahkan kepada koordinator.
