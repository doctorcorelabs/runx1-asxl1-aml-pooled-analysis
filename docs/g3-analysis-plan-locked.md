# ANALYSIS PLAN TERKUNCI - GATE 3 (RUNX1/ASXL1 POOLED AML), ICKSH 2027

- Pekerja: G3-PLAN
- Tanggal penguncian: 20 November 2026
- Topik: Mutasi RUNX1 dan ASXL1 vs overall survival (OS) di AML, pooled empat kohort
- Deadline abstrak ICKSH 2027: 11 Desember 2026
- Status: TERKUNCI. Dokumen rencana pra-registrasi internal. Dokumen rencana saja, BUKAN hasil analisis. Tidak ada satu pun model Cox primer minggu 2 yang dijalankan sebelum dokumen ini dikunci.
- Versi: v1.0-terkunci (20 November 2026). Draf dasar: `g3i-analysis-plan.md` (pekerja g3i, 20 November 2026). Setiap perubahan sesudah penguncian ini dicatat di Bagian 12 sebagai deviasi, lengkap dengan tanggal, alasan, dan dampak pada interpretasi.
- Lokasi kerja: `~/workspace/icksh-2027/week2/`
- Keputusan user yang menjadi dasar penguncian ini: U1 DIPUTUS 20 November 2026 pukul 14:15 WIB, opsi (c) tambah kohort keempat AMLSG, skenario primer semua TypeAML, definisi ASXL1-mut semua FINAL_CALL OK, AMLSG dipakai untuk RUNX1 dan either-gene juga.

## 0. Prinsip dan status pra-registrasi

1. Dokumen ini mengunci keputusan analisis sebelum Cox primer minggu 2 dijalankan. Tujuannya agar hasil tidak dipilih sesudah dilihat.
2. Semua angka acuan di dokumen ini berasal dari laporan tim Gate 3 hari 1 yang dibaca (g3a, g3b, g3c, g3d, g3e, g3f, g3g, g3h) dan laporan akhir gate hari 1 (`gate-day1-top3-2026-11-20.md` seksi Gate 3). Setiap angka diberi sumbernya. Tidak ada angka yang dikarang.
3. Angka pooled di draf g3i SUDAH KEDALUWARSA dan diganti di dokumen ini. Yang diganti: event pooled tiga kohort 370 menjadi 383, event RUNX1 saja 678 menjadi 691, dan seluruh angka pooled sesudah AMLSG ditambahkan. Angka lama 370 dan 678 DITARIK dan dilarang dikutip sebagai angka analisis (lihat Bagian 11).
4. Dokumen ini BUKAN hasil analisis. Tidak ada satu pun model Cox yang dijalankan untuk menyusun dokumen ini.

## 1. Keputusan yang dikunci

| No | Keputusan | Status | Rujukan |
|---|---|---|---|
| K-01 | U1: tambah kohort keempat AMLSG; skenario PRIMER semua TypeAML; definisi ASXL1-mut semua FINAL_CALL OK; AMLSG dipakai untuk RUNX1 dan either-gene juga | TERKUNCI (putusan user 14:15 WIB) | Bagian 2 |
| K-02 | Angka pooled TERKUNCI: 3 kohort n=701, E=383; RUNX1 saja + GSE37642 n=1.118, E=691; 4 kohort n=2.080, E=1.207 | TERKUNCI | Bagian 2 |
| K-03 | Denominator TCGA subset A (n=140, 100 kematian), BUKAN subset B (87 kematian) | TERKUNCI | Bagian 2.1 |
| K-04 | Unit Beat AML PRIMER level baris (n=356, 169 kematian); level subjek (n=320, 148 kematian) sebagai sensitivitas | TERKUNCI | Bagian 2.2 |
| K-05 | RUNX1 NA GSE37642 (47 sampel) DIKELUARKAN dari perbandingan RUNX1 (n analisis GSE37642 370); jangan perlakukan sebagai wild-type | TERKUNCI | Bagian 2.3 |
| K-06 | 2 sampel GSE37642 mutasi RUNX1 DAN fusi RUNX1-RUNX1T1: DIKELUARKAN dari analisis primer RUNX1; dilaporkan terpisah; sensitivitas dihitung sebagai mutan | TERKUNCI (putusan koordinator) | Bagian 2.3 |
| K-07 | Koreksi multiplisitas: Holm atas 3 uji ko-primer (p mentah + Holm-adjusted) | TERKUNCI | Bagian 7 |
| K-08 | Definisi mutasi primer: status apa adanya tiap kohort (Beat AML konsensus: kolom tidak kosong = mutan, RUNX1 31 baris); trunc-only HANYA sensitivitas | TERKUNCI | Bagian 3 |
| K-09 | JANGAN masukkan ELN ke model yang sama dengan RUNX1/ASXL1 (kolinearitas) | TERKUNCI | Bagian 5 |
| K-10 | Sensitivitas wajib: S1-S5 g3i + trunc-only + ONCOGENIC-only + AMLSG de novo saja | TERKUNCI | Bagian 8 |
| K-11 | Framing: VALIDASI POOLED + KUANTIFIKASI GABUNGAN, BUKAN penemuan; jangan klaim "independen" bila multivariabel null; jangan klaim generalisasi Asia; double-mutant eksploratori saja | TERKUNCI | Bagian 9 |
| K-12 | 161 pasien klinis AMLSG tanpa baris genetik DIKELUARKAN karena status TIDAK DIKETAHUI, bukan wild-type | TERKUNCI | Bagian 2.4 |
| K-13 | Meta-analisis: RUNX1 = 5 kohort, ASXL1/either = 4 kohort | TERKUNCI | Bagian 4.3 |
| K-14 | Tabel T1-T7 dan figur F1-F4 (F4 = forest ASXL1 dengan/tanpa TCGA) adalah target deliverable wajib | TERKUNCI | Bagian 10 |
| K-15 | Tabel deviasi kosong (Bagian 12); perubahan sesudah kunci dicatat di sana | TERKUNCI | Bagian 12 |

## 2. Definisi pooled

### 2.1 Kohort yang dipakai

| Kohort | Peran | n analisis (OS) | Event kematian | RUNX1-mut | ASXL1-mut | Sumber |
|---|---|---|---|---|---|---|
| GSE146173, subset AMLCG-2008 (discovery) | Discovery | 205 | 114 | 34 (16,6 persen) | 25 (12,2 persen) | g3a |
| TCGA-LAML subset A (validasi 2) | Validasi | 140 | 100 | 18 (12,9 persen) | 6 (4,3 persen) | g3b |
| Beat AML 2.0, subset de novo, level baris (validasi 3) | Validasi | 356 | 169 | 31 (8,7 persen) | 21 (5,9 persen) | g3c |
| AMLSG, irisan genetik + klinis (validasi 4) | Validasi | 1.379 | 824 | 133 (9,6 persen) | 70 (5,1 persen) | g3h |
| GSE37642-GPL96 (validasi 1) | Validasi RUNX1 saja | 417 | 308 | 59 (14,1 persen) | TIDAK ADA | g3b |

Kematian per genotipe (yang dilaporkan sumber; yang tidak dilaporkan sumber TIDAK diisi di sini, dihitung saat analisis):

| Kohort | Kematian RUNX1-mut | Kematian ASXL1-mut | Kematian double-mutant | Kematian either-gene | Kematian wild-type keduanya |
|---|---|---|---|---|---|
| GSE146173 | 27 dari 34 | 16 dari 25 | 10 dari 14 | 33 dari 45 | 81 dari 160 |
| TCGA subset A | 14 dari 18 | 5 dari 6 | 3 dari 3 | 16 dari 21 | 84 dari 119 |
| Beat AML baris | 21 dari 31 | 12 dari 21 | 6 dari 8 | 27 dari 44 | 142 dari 312 |
| AMLSG | 100 dari 133 | 57 dari 70 | TIDAK DILAPORKAN g3h, dihitung saat analisis | TIDAK DILAPORKAN g3h, dihitung saat analisis | TIDAK DILAPORKAN g3h, dihitung saat analisis |
| GSE37642 | 57 dari 59 | TIDAK ADA | TIDAK ADA | TIDAK ADA | 220 dari 311 status No (lihat Bagian 2.3) |

### 2.2 Ukuran pooled TERKUNCI

Perhitungan diverifikasi aritmetik dari angka per kohort di atas:

- Pooled kedua gen, 3 kohort (GSE146173 + TCGA + Beat AML baris): n = 205 + 140 + 356 = 701; event = 114 + 100 + 169 = 383. RUNX1-mut 83 (11,84 persen), ASXL1-mut 52 (7,42 persen), either-gene 110 (15,69 persen), double-mutant 25 (3,57 persen), wild-type keduanya 591. Kematian either-gene 76 (33 + 16 + 27). Sumber: g3d seksi 2a-2b, laporan akhir Gate 3 seksi 4.2.
- Pooled 4 kohort (3 kohort + AMLSG): n = 701 + 1.379 = 2.080; event = 383 + 824 = 1.207. RUNX1-mut 216 (10,38 persen), ASXL1-mut 122 (5,87 persen), either-gene 295 (14,18 persen), double-mutant 43 (2,07 persen), wild-type keduanya 1.785. Sumber: g3h seksi 5-6, laporan akhir Gate 3 seksi 4.6.
- Pooled RUNX1 saja + GSE37642 (denominator OS lengkap): n = 701 + 417 = 1.118; event = 383 + 308 = 691; RUNX1-mut 142 (12,70 persen). Sumber: g3d seksi 4, laporan akhir Gate 3 seksi 4.2.
- N analisis perbandingan PRIMER RUNX1 (sesudah K-05 dan K-06 diterapkan, lihat Bagian 2.3): GSE37642 menyumbang 368 pasien (417 dikurangi 47 NA dikurangi 2 dual), 276 kematian, 57 mutan. Pooled primer RUNX1: n = 701 + 368 = 1.069; event = 383 + 276 = 659; RUNX1-mut 140 (83 + 57). Angka 1.118/691 adalah denominator OS lengkap, angka 1.069/659 adalah n analisis perbandingan primer. Keduanya dilaporkan di Metode; jangan dicampur.
- Pooled RUNX1 saja bila hanya NA dikeluarkan (tanpa K-06): n = 701 + 370 = 1.071; event = 383 + 277 = 660; RUNX1-mut 142. Angka ini hanya jembatan aritmetik, bukan angka primer.

### 2.3 Aturan GSE37642: NA dan 2 sampel mutasi-plus-fusi

- Status RUNX1 NA: 47 sampel (11,3 persen dari subset n=417) dengan 31 kematian (66,0 persen). DIKELUARKAN dari perbandingan RUNX1 sehingga n analisis RUNX1 GSE37642 menjadi 370 (59 mutan dari 370 yang diketahui statusnya, 15,9 persen). Jangan perlakukan sebagai wild-type. Kelompok NA dilaporkan terpisah di tabel baseline dengan jumlah dan kematiannya. Sumber: g3b, laporan akhir Gate 3 seksi 4.3.4.
- 2 sampel mutasi RUNX1 DAN fusi RUNX1-RUNX1T1 sekaligus (1 kematian): DIPUTUS KOORDINATOR: DIKELUARKAN dari analisis primer RUNX1 (bukan mutan, bukan wild-type, bukan fusi); dilaporkan terpisah dengan alasan; sensitivitas: dihitung sebagai mutan. Alasan: fusi RUNX1-RUNX1T1 adalah t(8;21), kelompok favorable, sedangkan mutasi RUNX1 adverse; biologinya bertentangan sehingga mencampur keduanya mengaburkan arah efek. Dampak kecil karena n=2 (1 kematian). Sumber: g3b seksi 4c dan 6, laporan akhir Gate 3 seksi 4.3.4.
- Rincian GSE37642 untuk audit: mutasi tanpa fusi 57 sampel (56 kematian); fusi tanpa mutasi 20 sampel (10 kematian); mutasi dan fusi 2 sampel (1 kematian); bukan mutasi dan bukan fusi 291 sampel (210 kematian); fusi total 23 sampel (11 kematian) termasuk 1 sampel fusi dengan status mutasi NA; status mutasi No 311 sampel (220 kematian), Yes 59, NA 52 di seluruh file 422 baris (5 NA dikeluarkan karena OS tidak lengkap). Cek: 57 + 20 + 2 + 291 + 47 = 417; kematian 56 + 10 + 1 + 210 + 31 = 308. Sumber: g3b seksi 4, terverifikasi g3e.
- Sensitivitas S3 (Bagian 8) mengeluarkan SEMUA pembawa fusi dari analisis RUNX1: primer sudah mengeluarkan 2 dual, S3 mengeluarkan tambahan 20 fusi-tanpa-mutasi (1 fusi-dengan-NA sudah keluar lewat K-05), sehingga n GSE37642 di S3 menjadi 348.

### 2.4 Kohort keempat AMLSG (U1, opsi c)

- Sumber file (g3h seksi 2): repo publik GitHub gerstung-lab/AML-multistage, branch master, folder data, diunduh 20 Nov 2026 sekitar 13:11 WIB ke `~/workspace/icksh-2027/gate-day1/amls-g/`. File `AMLSG_Genetic.txt` (537.966 byte, SHA256 8b3a399f491d28fa8af7e3e24c896637023e66720ffbcd021b9e43e2995d902d) dan `AMLSG_Clinical_Anon.RData` (96.505 byte, SHA256 b0720bc340664de482389cacf74cfecfeec5f3a6adb7a5ba9533486313f78bb8).
- File genetik: 3.908 baris varian, 21 kolom, 1.412 pasien distinct. File klinis: satu data frame `clinicalData`, 1.540 baris x 106 kolom, 0 PDID duplikat, OS lengkap 1.540 (100 persen), kematian 904 (58,70 persen). Kunci join `SAMPLE_NAME` = `PDID`.
- Irisan kedua file = 1.379 pasien dengan status genetik diketahui DAN OS lengkap, 824 kematian. Inilah denominator AMLSG yang dipakai. BUKAN 1.540.
- 161 pasien klinis tanpa baris genetik DIKELUARKAN karena status TIDAK DIKETAHUI, bukan wild-type (K-12). Menghitung mereka sebagai wild-type mengasumsikan ketiadaan baris sama dengan ketiadaan mutasi, asumsi yang belum terverifikasi dari README repo. 33 pasien hanya ada di file genetik (tidak ada OS, termasuk 1 ASXL1-mut dan 4 RUNX1-mut) juga dikeluarkan.
- Definisi mutan AMLSG PRIMER (K-01): semua FINAL_CALL OK. Semua 71 baris ASXL1 dan semua 151 baris RUNX1 di file genetik ber-FINAL_CALL OK, jadi definisi primer sama dengan semua baris varian yang tercantum. Di dalam irisan: ASXL1-mut 70 (5,08 persen), RUNX1-mut 133 (9,64 persen), double-mutant 18, either-gene 185 (13,41 persen). Definisi ketat ONCOGENIC-only hanya sensitivitas (Bagian 8): ASXL1 61, RUNX1 127 di dalam irisan; 9 baris ASXL1 POSSIBLE semuanya missense.
- Skenario PRIMER AMLSG (K-01): semua TypeAML. Komposisi klinis penuh 1.540 pasien: AML (de novo) 1.376 (785 kematian), tAML 68 (47 kematian), sAML 61 (47 kematian), oAML 35 (25 kematian); per trial AMLSG0704 740, AMLHD98A 627, AMLHD98B 173. Sumber: g3h seksi 4.
- Verifikasi silang RData dengan R bila tersedia tetap disarankan sebelum analisis final (g3h memakai pyreadr karena R tidak tersedia di VM itu); hasil konsisten internal (0 PDID duplikat, 0 OS hilang, kode Status konsisten dengan kolom ereignart).

### 2.5 Kriteria inklusi tiap kohort dan aturan overlap

- GSE146173: pasien AMLCG-2008 (NCT01382147) dengan OS lengkap dan status RUNX1/ASXL1 per pasien. 41 sampel AMLCG-1999 DIKELUARKAN (keputusan Proyek 1, D-03), sehingga n analisis 205 (g3a).
- TCGA-LAML subset A: kasus di file mutasi cBioPortal (151 kasus) yang juga punya OS lengkap di `tcga-os.csv`. n=140, 100 kematian. Sumber mutasi WAJIB cBioPortal, bukan GDC masked MAF (MAF under-call sistematis, D-05). Subset B (file clinical, 87 kematian) BUKAN set analisis mutasi karena 36 dari 140 kasusnya tidak punya data mutasi cBioPortal; irisan A dan B hanya 104 kasus.
- Beat AML 2.0: subset de novo dengan OS lengkap dan consensus call mutasi, mengikuti `scripts/02c-survival.R` baris 248 Proyek 1 secara harfiah (isDenovo TRUE, os_days tidak kosong, os_event tidak kosong, score4 tersedia). n analisis baris 356 (g3c).
- AMLSG: irisan 1.379 pasien (Bagian 2.4).
- GSE37642: pasien dengan OS lengkap dan status RUNX1-mut. ASXL1 tidak tersedia di kohort ini, jadi kohort ini hanya masuk analisis RUNX1, dan ASXL1 TIDAK diimputasi.
- Overlap: GSE146173 discovery dibatasi AMLCG-2008 (n=205) sehingga tidak tumpang tindih dengan GSE37642 AMLCG-1999 (D-03). TCGA dan Beat AML independen terhadap GSE146173 dan GSE37642. Beat AML 1.0 TIDAK ditambahkan sebagai kohort terpisah karena sudah tercakup di Beat AML 2.0. GSE71014 TIDAK dipakai karena tidak ada data mutasi RUNX1/ASXL1; GSE6891 TIDAK dipakai karena OS tidak dapat dipulihkan (D-03). AMLSG adalah kohort trial Jerman (Papaemmanuil 2016 / Gerstung 2017) yang berbeda dari keempat kohort di atas; sebelum analisis, verifikasi tidak ada pasien yang sama antar kohort lewat pengenal sampel; bila ditemukan duplikat, pasien dipertahankan di satu kohort saja dan alasannya dicatat.
- GSE146173: kolom RUNX1/ASXL1 ADA per pasien (nilai YES/NO, 0 nilai hilang pada subset AMLCG-2008). Definisi mutasi di GSE146173 (panel sekuensing, ambang VAF minimum, kriteria patogenik vs VUS) TIDAK tercantum di series matrix dan wajib dicek di artikel pendamping GSE146173 (Herold dkk.) sebelum analisis final; status YES hanya berarti "mutasi tercatat oleh penyedia data". Suplemen Metzeler 2016 TIDAK berhasil didapat lewat 16 jalur (g3g); lihat Bagian 13 butir terbuka.

## 3. Definisi genotipe

### 3.1 Variabel genotipe 4 level (variabel utama)

Satu variabel kategorik dengan 4 level, referensi = tidak ada keduanya. Angka GSE146173 dari g3a; angka pooled 4 kohort adalah jumlah aritmetik per kohort (AMLSG double 18, either 185).

| Level | Definisi | n di GSE146173 (g3a) | Kematian di GSE146173 (g3a) |
|---|---|---|---|
| 0 - Tidak ada keduanya (referensi) | RUNX1 wild-type DAN ASXL1 wild-type | 160 (78,0 persen) | 81 |
| 1 - RUNX1 saja | RUNX1-mut DAN ASXL1 wild-type | 20 (34 - 14) | 17 (27 - 10) |
| 2 - ASXL1 saja | ASXL1-mut DAN RUNX1 wild-type | 11 (25 - 14) | 6 (16 - 10) |
| 3 - Keduanya (double-mutant) | RUNX1-mut DAN ASXL1-mut | 14 (6,8 persen) | 10 |

Catatan: n dan kematian level 1 dan 2 di atas adalah turunan aritmetika dari angka g3a (34 + 25 - 14 = 45 either; 205 - 45 = 160 wild-type), bukan hitungan langsung g3a.

### 3.2 Tiga uji ko-primer (biner)

Ketiga uji ini ditentukan sebelumnya dan diperlakukan setara sebagai uji primer:

1. RUNX1-mut vs RUNX1 wild-type (semua pasien, tanpa memandang ASXL1).
2. ASXL1-mut vs ASXL1 wild-type (semua pasien, tanpa memandang RUNX1).
3. Either-gene (RUNX1-mut ATAU ASXL1-mut) vs tidak ada keduanya.

Alasan desain: either-gene adalah penyelamat desain karena prevalensi sekitar 16 persen dan power 95,5 persen pada HR 1,67 di pooled 3 kohort (E=383). Uji ini ditentukan sebelumnya sebagai ko-primer, bukan dipilih setelah melihat hasil.

### 3.3 Double-mutant: eksploratori saja

- Perbandingan double-mutant (level 3) vs tidak ada keduanya, dan vs semua pasien lain, dilaporkan sebagai deskriptif (median OS per genotipe + kurva Kaplan-Meier) dan uji eksploratori.
- Alasan: n double-mutant pooled 4 kohort 43 pasien; patokan w54 (power 46 persen pada HR 1,67, HR minimal terdeteksi 2,16 pada power 80 persen) memakai prevalensi 3,7 persen dan belum dihitung ulang dengan prevalensi teramati 4 kohort; uji ini hampir pasti tidak signifikan secara formal meski arahnya benar, dan TIDAK boleh diklaim sebagai temuan primer.
- Uji interaksi RUNX1 x ASXL1 juga eksploratori saja, dengan catatan power interaksi jauh lebih rendah dari power efek utama.

### 3.4 Definisi mutasi lintas kohort (K-08)

- Status mutasi dipakai apa adanya dari sumber tiap kohort: GSE146173 YES/NO dari series matrix (g3a); TCGA flag cBioPortal PanCanAtlas 2018; Beat AML 2.0 consensus call (kolom anotasi tidak kosong = mutan; RUNX1 31 baris, ASXL1 21 baris pada level baris); GSE37642 status RUNX1-mut + fusi RUNX1-RUNX1T1; AMLSG semua FINAL_CALL OK (ASXL1 70, RUNX1 133 di dalam irisan).
- Definisi mutasi TIDAK SAMA antar kohort dan wajib dinyatakan sebagai limitasi di Metode abstrak (g3f). Perbedaan terverifikasi: GSE146173 memakai panel target 68 gen TANPA normal pasangan, sedangkan TCGA memakai WGS/WES DENGAN normal pasangan dan Beat AML memakai WES dengan kurasi high-confidence; panel Metzeler 2016 mendeteksi mutasi VAF di bawah 10 persen (21 persen mutasi driver) yang kemungkinan terlewat oleh WES/WGS standar; cakupan gen berbeda (varian di luar daerah panel 68 gen tidak terdeteksi di GSE146173).
- JANGAN karang ambang VAF. Ambang VAF minimum TIDAK DITEMUKAN di teks utama Metzeler 2016; jangan memakai ambang 5 persen dari paper t(8;21) AML (Blood 2019, panel berbeda) sebagai pengganti; jangan memakai median VAF 0,36 sebagai ambang minimum (itu median observasi, bukan kriteria inklusi varian).
- Trunc-only HANYA sensitivitas (Bagian 8). Alasan: trunc-only hanya dapat dihitung untuk Beat AML (hanya Beat AML yang menyediakan anotasi varian per baris); GSE146173 hanya menyediakan status YES/NO tanpa kolom VAF atau anotasi varian, dan TCGA tidak dihitung varian trunc-only; menerapkan trunc-only pada satu kohort pooled berarti mencampur definisi yang berbeda di dalam satu estimasi pooled.
- Satu anotasi konsensus Beat AML berbunyi `RUNX1 (loss)`; g3c menghitungnya sebagai mutan (kolom tidak kosong). Statusnya BELUM TERKUNCI (Bagian 13); bila koordinator memutus sebaliknya sebelum G3-1, catat sebagai deviasi.

## 4. Endpoint primer, analisis per kohort, meta-analisis, dan model pooled IPD

### 4.1 Endpoint primer

- Endpoint primer: overall survival (OS), yaitu waktu dari diagnosis (atau dari awal pengamatan sesuai definisi tiap kohort Proyek 1) sampai kematian dari sebab apapun; pasien hidup disensor pada follow-up terakhir. Satuan waktu AMLSG adalah hari (kolom OS, rentang 1 sampai 5.384 hari, median 773,5 hari); Status 1 = meninggal, Status 0 = hidup/sensor.
- Endpoint sekunder (bila tersedia per kohort dan dicatat sebelum analisis): EFS dan RFS. Keduanya sekunder saja dan tidak menggantikan OS sebagai primer.

### 4.2 Analisis per kohort

- Untuk tiap kohort dan tiap definisi genotipe (Bagian 3.1 dan 3.2), jalankan Cox univariabel dengan OS sebagai endpoint. Laporkan HR, 95% CI, dan nilai p per kohort.
- Lalu jalankan Cox multivariabel Model B per kohort (lihat Bagian 5).
- Kurva Kaplan-Meier per kohort untuk 4 level genotipe dan untuk either-gene vs tidak ada keduanya, lengkap dengan jumlah pasien at risk.
- Median OS per level genotipe per kohort dilaporkan dengan 95% CI bila dapat dihitung.

### 4.3 Meta-analisis estimasi per kohort (analisis primer pooled)

- Ambil estimasi log HR dan standard error dari Cox per kohort, lalu gabungkan dengan meta-analisis:
  - Primer: fixed effect (inverse variance).
  - Sensitivitas: random effects (DerSimonian-Laird).
- Heterogenitas dilaporkan dengan statistik Q (uji Cochran) dan I2, beserta nilai p Q.
- Jumlah kohort meta-analisis (K-13): pooled RUNX1 memakai 5 kohort (GSE146173 + TCGA + Beat AML + GSE37642 + AMLSG); pooled ASXL1 dan either-gene memakai 4 kohort (tanpa GSE37642, karena kohort itu tidak punya ASXL1).
- Patokan efek yang diharapkan dari literatur (bukan hasil proyek ini): pooled multivariabel ASXL1 HR 1,67 (95% CI 1,34-2,09) dari meta-analisis 2024 dengan I2=58,8 persen. Heterogenitas terapi antar kohort (trial intensif era lama vs real-world Beat AML) dapat menaikkan I2; bila I2 tinggi, laporkan dan bahas, jangan disembunyikan.

### 4.4 Model pooled individual participant data (IPD)

- Cox pooled atas data partisipan individual gabungan dengan STRATA kohort (bukan satu baseline hazard gabungan mentah), karena platform dan era terapi berbeda antar kohort.
- Kovariat model pooled IPD sama dengan Model B (Bagian 5).
- Model pooled IPD dilaporkan berdampingan dengan meta-analisis fixed effect; bila keduanya tidak sejalan, keduanya dilaporkan dan perbedaan dibahas, bukan dipilih yang signifikan.
- Uji interaksi RUNX1 x ASXL1 di model pooled IPD hanya eksploratori (Bagian 3.3).

### 4.5 Power yang direncanakan (Schoenfeld, alpha 0,05 dua sisi)

Pooled 3 kohort (g3d, E=383, n=701):

| Uji ko-primer | Mutan (p) | Power HR 1,67 | Power HR 1,50 | HR minimal power 80 persen | Event butuh (HR 1,67, power 80 persen) | Vonis |
|---|---|---|---|---|---|---|
| RUNX1 | 83 (11,84 persen) | 90,0 persen | 72,7 persen | 1,56 | 286 | CUKUP |
| ASXL1 | 52 (7,42 persen) | 74,9 persen | 54,8 persen | 1,73 | 435 (defisit 52 dari 383) | TIDAK CUKUP |
| Either-gene | 110 (15,69 persen) | 95,5 persen | 82,3 persen | 1,48 | 226 | CUKUP |
| RUNX1 + GSE37642 | 142 (12,70 persen) | 99,4 persen | 94,4 persen | 1,38 | - | CUKUP |

Pooled 4 kohort (g3h, E=1.207, n=2.080, rumus Schoenfeld yang sama; baseline g3d direproduksi sebagai cek: E=383, p=52/701 memberi power 74,9 persen dan E butuh 434, cocok):

| Uji ko-primer | Mutan (p) | Power HR 1,67 | Power HR 1,50 | HR minimal power 80 persen | Event butuh (HR 1,67, power 80 persen) | Vonis |
|---|---|---|---|---|---|---|
| RUNX1 | 216 (10,38 persen) | 100,0 persen (pembulatan satu desimal) | TIDAK DIHITUNG g3h | TIDAK DILAPORKAN g3h | TIDAK DILAPORKAN g3h | CUKUP |
| ASXL1 | 122 (5,87 persen) | 98,7 persen | 91,1 persen | 1,41 | 540 (surplus 667 event) | CUKUP |
| Either-gene | 295 (14,18 persen) | 100,0 persen (pembulatan satu desimal) | TIDAK DIHITUNG g3h | TIDAK DILAPORKAN g3h | TIDAK DILAPORKAN g3h | CUKUP |

- Sensitivitas power ASXL1 pooled 4 kohort (g3h): ONCOGENIC-only 98,1 persen (113 mutan, 5,43 persen, E butuh 580, HR minimal 1,43); AMLSG de novo saja 97,6 persen (n pooled 1.935, E 1.102, ASXL1-mut 110, 5,68 persen, E butuh 556, HR minimal 1,44). Vonis tidak bergantung pada pilihan definisi maupun filter ini.
- Sensitivitas power lain (g3d): level subjek Beat AML (n=665, E=362): RUNX1 87,7 persen, ASXL1 73,8 persen, either 94,3 persen; RUNX1 + GSE37642 bila NA dikeluarkan (n=1.071): 99,5 persen; Bonferroni (alfa 0,0167) pooled 3 kohort: RUNX1 80,2 persen (masih CUKUP, tipis), ASXL1 59,3 persen, either 89,6 persen.
- Power di bawah Holm BELUM dihitung (Bagian 13); tim minggu 2 wajib menghitungnya untuk definisi primer dan sensitivitas trunc-only sebelum abstrak mengklaim signifikansi, karena kombinasi trunc-only + Bonferroni membalik vonis RUNX1 (74,3 persen baris, 72,0 persen subjek, TIDAK CUKUP) padahal dengan definisi konsensus masih lolos tipis (80,2 persen).
- Implikasi: dengan AMLSG, ketiga uji ko-primer CUKUP power pada HR 1,67 di pooled 4 kohort. Patokan lama w54 sebesar 405 event SUDAH DIGANTI angka g3d sebesar 435 event untuk pooled 3 kohort; defisit yang berlaku di pooled 3 kohort adalah 52 event, bukan 22 event.

## 5. Model multivariabel (Model B)

- Model B (dari file 07 Proyek 1) dipakai sebagai model multivariabel untuk tiap uji ko-primer, per kohort dan pooled IPD. Kovariat Model B:
  1. Usia (kontinu, dalam tahun; periksa juga bentuk kategorik <60 vs 60+ hanya sebagai sensitivitas, Bagian 8).
  2. WBC log10 (log10 dari leukosit awal).
  3. NPM1-mut (biner).
  4. FLT3-ITD (biner).
  5. TP53-mut (biner).
  6. DNMT3A-mut (biner).
  7. Kariotipe kompleks/monosomal (biner, bila tersedia di kohort tersebut).
- JANGAN masukkan ELN (2022 atau 2017) ke model yang sama dengan RUNX1/ASXL1, karena ELN sudah mengandung keduanya sebagai kriteria adverse-risk sehingga terjadi kolinearitas (K-09). Model A (skor + ELN) tidak relevan untuk topik ini.
- ELN hanya dipakai sebagai stratifikasi deskriptif (mis. tabulasi distribusi genotipe per kategori ELN), bukan sebagai kovariat bersama RUNX1/ASXL1.
- Ketersediaan kovariat per kohort dicatat sebelum analisis: GSE146173 memuat kolom NPM1, FLT3-ITD, TP53, DNMT3A, dan sitogenetika termasuk KMT2A-r (g3a, daftar kolom). Ketersediaan kovariat Model B di TCGA, Beat AML, AMLSG, dan GSE37642 WAJIB diverifikasi tim G3-1 dari file masing-masing sebelum Model B dijalankan di kohort itu; bila satu kovariat tidak tersedia di satu kohort, model kohort itu memakai kovariat yang tersedia dan perbedaannya dilaporkan di catatan kaki tabel. Catatan: bug derivasi Model B Beat AML Proyek 1 (baris 243-245 `02c-survival.R`, `mut_runx1`/`mut_asxl1`/`mut_tp53` bernilai 0 di semua 356 baris karena syarat `== "positive"` tidak cocok dengan kolom anotasi varian) TIDAK boleh diulang; derivasi mutasi Beat AML untuk Gate 3 memakai definisi konsensus Bagian 3.4 (kolom tidak kosong = mutan), dan derivasi itu diverifikasi sebelum Cox Model B dijalankan.
- Peringatan interpretasi: efek RUNX1 pada OS multivariabel HILANG signifikansinya di kohort terbesar yang pernah diterbitkan (Gaidzik 2016, n=2439, hanya EFS yang dipertahankan pada multivariabel, P=0,01). Bila pooled multivariabel ikut null, klaim "independen" gugur dan yang tersisa adalah hasil univariabel; hal ini dilaporkan apa adanya.

## 6. Uji proportional hazards dan aturan events per variable

### 6.1 Uji proportional hazards (PH)

- Uji asumsi PH dengan residual Schoenfeld untuk tiap kovariat dan uji global, per kohort dan pada model pooled IPD.
- Bila asumsi PH dilanggar: laporkan pelanggaran secara eksplisit (kovariat mana, nilai p uji Schoenfeld, dan pola residual), lalu pakai stratifikasi atas kovariat pelanggar atau koefisien bergantung waktu (time-varying coefficient). Pelanggaran JANGAN disembunyikan dan JANGAN diatasi diam-diam dengan mengganti model tanpa catatan.
- Pemeriksaan visual: plot residual Schoenfeld dan plot log-log survival sebagai pendukung uji formal.

### 6.2 Aturan events per variable (EPV)

- Minimal 10 event per kovariat di Model B.
- Model B penuh memakai 7 kovariat (+ paparan genotipe), sehingga butuh minimal sekitar 80 event untuk model penuh per analisis.
- Per kohort: GSE146173 114 event (cukup untuk model penuh), TCGA 100 event (cukup untuk model penuh, tetapi sempit untuk analisis ASXL1 karena mutan sedikit: 6 pasien), Beat AML 169 event (cukup), GSE37642 308 event (cukup untuk RUNX1), AMLSG 824 event (cukup untuk model penuh).
- Bila EPV tidak tercapai di satu kohort (terutama analisis ASXL1 di TCGA), kurangi kovariat dengan aturan yang ditentukan sebelumnya: pertahankan usia + NPM1 + FLT3-ITD sebagai kovariat minimal, lalu tambahkan kovariat lain hanya bila EPV mengizinkan. Setiap pengurangan dilaporkan alasannya; model penuh JANGAN dipaksakan.
- Pada model pooled IPD 4 kohort (1.207 event) dan pooled RUNX1 saja (691 event denominator, 659 event analisis primer), EPV model penuh terpenuhi.

## 7. Koreksi multiplisitas (K-07)

- Tiga uji ko-primer (RUNX1, ASXL1, either-gene) dilaporkan dengan nilai p mentah DAN nilai p Holm-adjusted.
- Prosedur Holm diterapkan atas tiga nilai p primer dari analisis pooled (meta-analisis fixed effect sebagai sumber p primer; model pooled IPD dilaporkan sebagai pendukung dengan Holm yang sama bila dipakai sebagai uji primer kedua, dan dicatat mana yang menjadi sumber p primer sebelum analisis). Sumber p primer yang dipakai di sini: meta-analisis fixed effect.
- Ambang signifikansi: alpha 0,05 dua sisi setelah penyesuaian Holm.
- Uji double-mutant dan uji interaksi RUNX1 x ASXL1 dilabeli EKSPLORATORI tanpa klaim signifikansi formal; nilai p-nya dilaporkan mentah tanpa penyesuaian dan tanpa bintang signifikansi.
- Analisis sensitivitas (Bagian 8) TIDAK dikenai koreksi multipel tambahan; hasilnya dilaporkan sebagai pendukung/konsistensi, bukan sebagai uji primer baru.
- Catatan: power di bawah Holm BELUM dihitung (Bagian 13). Bonferroni dihitung g3d hanya sebagai sensitivitas (RUNX1 80,2 persen, ASXL1 59,3 persen, either 89,6 persen pada pooled 3 kohort); Holm dipakai sebagai koreksi primer, bukan Bonferroni.

## 8. Analisis sensitivitas yang ditentukan sebelumnya

Semua sensitivitas di bawah dijalankan apa pun hasil primernya, dan hasilnya dilaporkan dua-duanya (dengan dan tanpa sensitivitas), bukan hanya yang menguntungkan.

| No | Sensitivitas | Definisi | Alasan |
|---|---|---|---|
| S1 | Hanya AML de novo | Keluarkan AML sekunder / therapy-related / transformed; analisis diulang pada subset de novo saja | RUNX1/ASXL1 adalah gen secondary-type; efeknya sebagian adalah efek AML sekunder secara umum. Beat AML 2.0 memakai subset de novo n=356 sebagai analisis utama, sehingga S1 terutama menguji GSE146173, TCGA, dan AMLSG |
| S2 | Usia <60 vs 60+ | Analisis diulang terpisah pada usia di bawah 60 tahun dan 60 tahun ke atas, plus uji interaksi genotipe x kelompok usia (eksploratori) | Efek RUNX1/ASXL1 lebih kuat pada usia tua di literatur: RUNX1-mut 8,5 persen usia 16-59 vs 15,1 persen usia 60+ (Gaidzik 2016); ASXL1-mut 5 kali lebih sering pada usia 60+ (16,2 persen vs 3,2 persen, Metzeler 2011) |
| S3 | Keluarkan RUNX1-RUNX1T1 dari analisis RUNX1-mut GSE37642 | Pasien dengan fusi RUNX1-RUNX1T1 dikeluarkan dari analisis RUNX1 (bukan dihitung sebagai RUNX1-mut maupun sebagai wild-type) | Fusi favorable, bukan mutasi adverse; jangan dicampur. Primer sudah mengeluarkan 2 sampel dual; S3 mengeluarkan tambahan 20 sampel fusi-tanpa-mutasi, sehingga n GSE37642 di S3 menjadi 348 |
| S4 | Keluarkan NPM1-mut | Analisis diulang pada pasien NPM1 wild-type saja | RUNX1/ASXL1 hampir mutually exclusive dengan NPM1-mut; S4 menguji apakah efek bertahan tanpa pasien NPM1-mut |
| S5 | TCGA dikeluarkan dari forest plot ASXL1 | Meta-analisis ASXL1 diulang tanpa TCGA dan kedua hasil dilaporkan | Jumlah ASXL1-mut TCGA hanya 6 pasien, sehingga estimasi per kohort TCGA punya CI sangat lebar dan tidak boleh berdiri sendiri. Estimasi ASXL1 TCGA saja TIDAK dihitung di gate hari 1; bila S5 dijalankan, estimasi itu dihitung dan dilaporkan apa adanya |
| S6 | Beat AML level subjek | Analisis primer diulang pada level subjek (n=320, 148 kematian; konsensus RUNX1-mut 25, ASXL1-mut 20, double 7, either 38, wild-type 282 menurut g3c) sebagai pengganti level baris; pooled 3 kohort menjadi n=665, E=362; pooled 4 kohort menjadi n=2.044, E=1.186 | Level baris menghitung 36 baris duplikat subjek dua kali; level subjek adalah unit pasien yang benar. Aturan agregasi baris ganda per subjek BELUM TERKUNCI (Bagian 13, selisih 1 subjek 2354) |
| S7 | Trunc-only (Beat AML saja) | Definisi mutasi Beat AML diganti ke WES trunc-only (RUNX1-mut baris 20, subjek 17; ASXL1 praktis tidak berubah); kohort lain tetap definisi primer | Menguji apakah efek RUNX1 bertahan bila hanya varian truncating (hampir pasti loss-of-function) yang dihitung. Total pooled RUNX1-mut trunc-only 72 dari 701 (10,27 persen) level baris; power RUNX1 trunc-only 86,1 persen baris / 84,5 persen subjek pada HR 1,67 (alfa 0,05 tanpa koreksi) |
| S8 | ONCOGENIC-only (AMLSG saja) | Definisi mutan AMLSG diganti ke hanya Result ONCOGENIC (ASXL1 61, RUNX1 127 di dalam irisan); kohort lain tetap definisi primer | Menguji apakah 9 baris ASXL1 POSSIBLE (semua missense) memengaruhi hasil. Power ASXL1 pooled 98,1 persen, E butuh 580, HR minimal 1,43 |
| S9 | AMLSG de novo saja | AMLSG dibatasi TypeAML = AML (de novo): irisan de novo 1.234 pasien, 719 kematian, ASXL1-mut 58 (47 kematian), RUNX1-mut 112, either-gene 157, double 13; pooled 4 kohort menjadi n=1.935, E=1.102, ASXL1-mut 110 (5,68 persen) | Menguji apakah efek bertahan tanpa AML sekunder/therapy-related di AMLSG. Power ASXL1 97,6 persen, E butuh 556, HR minimal 1,44 |

- Catatan: w54 juga menyebut sensitivitas "hanya terapi intensif bila datanya ada". Item ini TIDAK dihitung dalam 9 sensitivitas di atas karena bergantung pada ketersediaan data terapi per kohort; bila data terapi tersedia, ia dijalankan sebagai sensitivitas tambahan dan dilabeli kondisional, dengan alasan prognosis ASXL1 bergantung konteks terapi.
- Catatan S6: angka subjek g3c (RUNX1-mut 25) berbeda 1 subjek dari hitung ulang g3e (26) karena subjek 2354 (lihat Bagian 13). Angka S6 di atas mengikuti g3c sebagai angka yang dikutip laporan akhir; bila aturan agregasi diputus memakai aturan any-row g3e, angka subjek menjadi RUNX1-mut 26, either 39, wild-type 281, dan pooled subjek menjadi RUNX1 78, either 105. Putusan agregasi wajib dicatat sebelum S6 dijalankan.

## 9. Framing abstrak yang jujur (K-11)

- Framing yang dipakai: VALIDASI POOLED + KUANTIFIKASI GABUNGAN, BUKAN penemuan efek RUNX1/ASXL1.
- Alasan: efek prognostik RUNX1 dan ASXL1 masing-masing sudah diterbitkan di kohort ribuan pasien (Gaidzik 2016 n=2439; Papaemmanuil 2016 n=1540; meta-analisis ASXL1 2024, 27 studi, 8953 partisipan). Nilai tambah abstrak ini hanyalah replikasi multi-kohort dengan data yang sama-sama publik plus kuantifikasi double-mutant, bukan penemuan baru.
- Kalimat framing yang direncanakan (draf, bukan klaim hasil): "Kami memvalidasi secara pooled asosiasi mutasi RUNX1 dan ASXL1 dengan OS di empat kohort AML publik dan mengkuantifikasi stratifikasi gabungan keduanya."
- Yang TIDAK boleh diklaim:
  - "Penemuan" atau "novel" untuk efek RUNX1/ASXL1.
  - "Independen" bila hasil multivariabel null (lihat Bagian 5).
  - Efek double-mutant sebagai temuan primer bila uji eksploratorinya tidak signifikan (lihat Bagian 3.3).
  - Generalisasi ke populasi Asia: tidak ada kohort Asia dengan data mutasi untuk topik ini; GSE71014 tidak punya data mutasi, jadi tidak ada validasi Asia untuk topik ini; generalisasi ke audiens ICKSH dinyatakan hati-hati.
- Bila hasil primer null, abstrak tetap ditulis dengan hasil null dilaporkan apa adanya (seperti abstrak Proyek 1 yang primernya negatif), dan framing tetap validasi pooled, bukan penemuan.
- Topik ini adalah kandidat abstrak kedua yang terpisah, BUKAN revisi abstrak Proyek 1 yang sudah ditulis.

## 10. Daftar tabel dan figur

### 10.1 Tabel

| No | Tabel | Isi |
|---|---|---|
| T1 | Karakteristik baseline per kohort | n, usia, jenis kelamin, WBC, ELN, kariotipe, status NPM1/FLT3-ITD/TP53/DNMT3A, dan prevalensi RUNX1/ASXL1 per kohort; kolom pooled 4 kohort; kelompok NA GSE37642 dan 161 pasien AMLSG tanpa genetik dilaporkan terpisah, bukan digabung diam-diam |
| T2 | Distribusi genotipe 4 level | n dan persen per level genotipe per kohort dan pooled; jumlah kematian per level (GSE146173: wild-type 160/81 kematian, RUNX1 saja 20/17, ASXL1 saja 11/6, double 14/10; turunan dari g3a) |
| T3 | Cox univariabel per kohort (primer) | HR, 95% CI, nilai p untuk RUNX1, ASXL1, dan either-gene, per kohort (5 kohort untuk RUNX1, 4 kohort untuk ASXL1/either) |
| T4 | Meta-analisis pooled (primer) | HR pooled fixed effect dan random effects, 95% CI, nilai p mentah dan Holm-adjusted, Q dan I2, untuk ketiga uji ko-primer |
| T5 | Cox multivariabel Model B | HR adjusted per kohort dan pooled IPD untuk ketiga uji ko-primer; daftar kovariat dan catatan EPV bila model dikurangi |
| T6 | Analisis sensitivitas | HR pooled untuk S1-S9 berdampingan dengan hasil primer |
| T7 | Analisis eksploratori | Double-mutant vs referensi dan vs sisanya, interaksi RUNX1 x ASXL1, median OS per genotipe; dilabeli eksploratori |

### 10.2 Figur

| No | Figur | Isi |
|---|---|---|
| F1 | Forest plot primer (figur utama abstrak) | Satu gambar: tiga panel atau tiga baris kelompok untuk RUNX1, ASXL1, dan either-gene; estimasi per kohort + pooled fixed effect (primer) dan random effects; I2 dan Q per panel |
| F2 | Kurva Kaplan-Meier pooled | OS per 4 level genotipe (strata kohort ditampilkan atau KM pooled dengan catatan strata); jumlah at risk |
| F3 | Kurva Kaplan-Meier either-gene | OS either-gene vs tidak ada keduanya, per kohort (panel kecil) dan pooled |
| F4 | Forest plot sensitivitas S5 | Forest plot ASXL1 dengan dan tanpa TCGA, berdampingan |

- F1 adalah figur utama abstrak. TCGA dikeluarkan dari forest plot ASXL1 hanya sebagai sensitivitas S5, dan kedua versi dilaporkan (F1 dan F4).

## 11. Angka terlarang dan aturan sitasi

- Daftar lengkap 22 angka terlarang ada di `gate-day1/g0-citation-cheatsheet.md`; yang relevan untuk Gate 3 dan dilarang dikutip tanpa label yang benar di dokumen ini dan di abstrak:
  - 370 event pooled dan 678 event RUNX1 saja (versi lama draf g3i, memakai kematian TCGA 87); pengganti yang benar: 383 event pooled 3 kohort (n=701) dan 691 event RUNX1 saja (n=1.118), bila subset A dipakai; 1.207 event pooled 4 kohort (n=2.080).
  - 87 kematian TCGA sebagai kematian analisis mutasi (subset B, file clinical); pengganti yang benar: 100 kematian dari TCGA subset A (n=140).
  - 356 Beat AML tanpa label unit (356 adalah level baris, bukan pasien unik; level subjeknya 320); selalu tulis label unit.
  - Status mutasi RUNX1/ASXL1 pooled seolah definisinya identik antar kohort; tulis definisi operasional apa adanya per kohort dan nyatakan heterogenitas sebagai limitasi; jangan karang ambang VAF.
  - 405 event sebagai kebutuhan ASXL1 (patokan lama w54); pengganti yang benar: 435 event pada pooled 3 kohort (g3d), 540 event pada pooled 4 kohort (g3h).
- Angka 3.191, 3.711 sebagai isi cBioPortal, 754 pasien Jepang dari cBioPortal, 297 sebagai N analisis FAB, dan 226 sebagai N Zhang juga terlarang tanpa label (lihat cheatsheet); semuanya tidak dipakai di Gate 3 dan tidak boleh masuk abstrak Gate 3.
- Aturan abstrak ICKSH 2027 (salinan crawl 27 Okt 2026; cek ulang live sebelum submit): body maks 500 kata, judul maks 30 kata, maks 6 keywords, maks 1 tabel ATAU 1 gambar, struktur Background/Aim, Methods, Results, Conclusions, deadline submisi 11 Desember 2026.

## 12. Tabel deviasi (kosong saat penguncian)

| No | Tanggal | Perubahan | Alasan | Dampak pada interpretasi |
|---|---|---|---|---|
| - | - | (belum ada; tabel ini kosong) | - | - |

Aturan: perubahan definisi apa pun sesudah penguncian ini (termasuk putusan atas butir terbuka Bagian 13) dicatat di tabel ini sebelum analisis yang menyentuhnya dijalankan. Perubahan sesudah melihat hasil dicatat dengan label tambahan "SESUDAH MELIHAT HASIL" dan alasannya.

## 13. Hal yang tidak bisa dikunci dan alasannya

1. Aturan agregasi baris ganda per subjek untuk analisis level subjek Beat AML (S6). Alasan: g3c (baris pertama per subjek) memberi RUNX1-mut subjek 25, either 38, wild-type 282; hitung ulang independen g3e (mutan bila ada satu baris mutan) memberi 26, 39, 281. Penyebab terverifikasi: 1 subjek (`dbgap_subject_id` 2354, meninggal) punya dua baris subset dengan anotasi RUNX1 berbeda antar baris, sampel RNA sama BA2405R, satu baris kosong dan satu baris `RUNX1 (p.Q262*; 72.4%)`. ASXL1 tidak punya subjek campuran (0 subjek). Dampak nihil pada vonis (1 dari 320 subjek, 0,3 persen), tetapi aturannya wajib diputus koordinator sebelum S6 dijalankan; rekomendasi pekerja ini: aturan any-row g3e (mutan bila ada satu baris mutan), karena satu baris mutan adalah bukti varian ada. Sampai diputus, angka subjek yang dikutip mengikuti g3c dengan catatan kaki selisih ini.
2. Status anotasi konsensus Beat AML `RUNX1 (loss)`. Alasan: g3c menghitungnya sebagai mutan (kolom tidak kosong), tetapi belum diputus apakah itu delesi atau varian; n=1 baris sehingga dampaknya kecil, tetapi putusan wajib tertulis sebelum G3-1.
3. Power di bawah koreksi Holm (definisi primer dan sensitivitas trunc-only). Alasan: g3d menghitung power Bonferroni, bukan Holm; kombinasi trunc-only + Bonferroni membalik vonis RUNX1 (74,3 persen baris, 72,0 persen subjek), sehingga angka Holm wajib dihitung minggu 2 sebelum abstrak mengklaim signifikansi.
4. Ketersediaan kovariat Model B per kohort di luar GSE146173 (TCGA, Beat AML, AMLSG, GSE37642). Alasan: draf g3i menandai kelengkapan kovariat TCGA dan Beat AML sebagai [MENUNGGU g3b/g3c]; gate hari 1 memberi bukti parsial (TCGA Model B n=104, Beat AML Model B n=80 di Proyek 1) tetapi tim G3-1 wajib memverifikasi dari file masing-masing sebelum Model B dijalankan di kohort itu, termasuk apakah AMLSG punya NPM1, FLT3-ITD, TP53, DNMT3A, WBC, dan kariotipe yang dibutuhkan.
5. Definisi mutasi GSE146173 (ambang VAF minimum, kriteria patogenik vs VUS, status coding-lengkap vs hotspot RUNX1/ASXL1). Alasan: suplemen Metzeler 2016 TIDAK berhasil didapat lewat 16 jalur (g3g: tidak ada PMCID, Cloudflare memblokir domain ASH, Wayback dan Common Crawl gagal); tindak lanjut lewat live browser manusia atau kontak penulis korespondensi berada di luar wewenang subagent. Sampai didapat, definisi GSE146173 ditulis apa adanya ("mutasi tercatat oleh penyedia data") dan heterogenitas dicatat sebagai limitasi.
6. Kematian per genotipe AMLSG untuk either-gene, double-mutant, dan wild-type. Alasan: g3h hanya melaporkan kematian ASXL1-mut (57 dari 70) dan RUNX1-mut (100 dari 133); angka either/double/wild-type TIDAK DILAPORKAN di g3h dan TIDAK dikarang di dokumen ini; dihitung dari file AMLSG saat analisis.
7. Estimasi ASXL1 TCGA saja (untuk S5) dan power double-mutant/interaksi dengan prevalensi teramati 4 kohort. Alasan: tidak dihitung di gate hari 1; dihitung minggu 2 bila S5 dan analisis eksploratori dijalankan.

## 14. Urutan kerja yang direncanakan (bukan analisis)

1. G3-0 (blocking, sudah selesai lewat dokumen ini): kunci putusan di atas; verifikasi kelengkapan kovariat Model B per kohort; tetapkan satu definisi mutasi tertulis lintas kohort. Masukan: g3a, g3b, g3c, g3d-power.md, g3f-mutation-def.md, g3h-amls-g-counts.md.
2. G3-1: Cox per kohort, univariabel tiga uji ko-primer lalu Model B multivariabel; uji proportional hazards Schoenfeld; periksa events per variable (minimal 10 per kovariat, model penuh butuh sekitar 80 event). Masukan: hasil G3-0. Perhatian: derivasi mutasi Beat AML memakai definisi konsensus Bagian 3.4, BUKAN derivasi `== "positive"` Proyek 1 yang terbukti bug.
3. G3-2: meta-analisis fixed effect (primer) dan random effects, Q dan I2, lalu model pooled IPD Cox dengan strata kohort; laporkan keduanya berdampingan bila tidak sejalan. Masukan: hasil G3-1.
4. G3-3: koreksi Holm atas tiga nilai p primer pooled; double-mutant dan interaksi RUNX1 x ASXL1 hanya eksploratori, p mentah tanpa bintang. Masukan: hasil G3-2.
5. G3-4: sensitivitas S1-S9. Masukan: hasil G3-2.
6. Tabel T1-T7 dan figur F1-F4, lalu draf abstrak dengan framing Bagian 9. Titik go/no-go bersama: Selasa 1 Desember 2026 siang, sesudah analisis primer ketiga gate selesai.

## 15. Keterbatasan yang sudah diketahui sebelum analisis

- Definisi mutasi GSE146173 tidak tercantum di series matrix (g3a); suplemen Metzeler 2016 tidak berhasil didapat (g3g).
- ASXL1 di TCGA sangat sedikit (6 pasien dari 140, 4,3 persen).
- Efek RUNX1 multivariabel pernah hilang di kohort terbesar (Gaidzik 2016).
- Heterogenitas terapi antar kohort (trial intensif vs real-world Beat AML) dapat menaikkan I2.
- Tidak ada kohort Asia dengan data mutasi untuk topik ini.
- Double-mutant underpowered (patokan w54: power 46 persen pada HR 1,67; HR minimal 2,16 pada power 80 persen).
- Rumus Schoenfeld mengasumsikan proportional hazards, tanpa kovariat penyesuaian, dan tanpa heterogenitas antar kohort; power riil dalam model Cox multivariabel atau meta-analisis per kohort dapat sedikit lebih rendah.
- Pembacaan RData AMLSG memakai pyreadr (g3h), bukan R; verifikasi silang dengan R disarankan sebelum analisis final.

## Sumber

- g3a: `~/workspace/icksh-2027/gate-day1/g3a-gse146173.md` (20 Nov 2026). Angka GSE146173: n=205, RUNX1-mut 34, ASXL1-mut 25, double-mutant 14, either-gene 45, wild-type 160, kematian 114, OS lengkap 205/205.
- g3b: `~/workspace/icksh-2027/gate-day1/g3b-tcga-gse37642.md` (20 Nov 2026). TCGA subset A n=140, kematian 100, RUNX1-mut 18, ASXL1-mut 6, double 3, either 21; subset B n=140, kematian 87; GSE37642 n=417, kematian 308, RUNX1-mut 59, fusi 23, NA 47, keduanya 2.
- g3c: `~/workspace/icksh-2027/gate-day1/g3c-beataml.md` (20 Nov 2026). Beat AML baris n=356, kematian 169, RUNX1-mut 31, ASXL1-mut 21, double 8, either 44; subjek n=320, kematian 148, RUNX1-mut 25, ASXL1-mut 20, double 7, either 38; bug Model B seksi 5.
- g3d: `~/workspace/icksh-2027/gate-day1/g3d-power.md` (20 Nov 2026). Power pooled 3 kohort dengan prevalensi teramati; ASXL1 74,9 persen, defisit 52 event; RUNX1 + GSE37642 99,4 persen.
- g3e: `~/workspace/icksh-2027/gate-day1/g3e-verify.md` (20 Nov 2026). Verifikasi independen hitungan pooled; SELISIH KECIL (1 subjek 2354, RUNX1 subjek 25 vs 26).
- g3f: `~/workspace/icksh-2027/gate-day1/g3f-mutation-def.md` (20 Nov 2026). Definisi mutasi tidak sama antar kohort; ambang VAF tidak ditemukan di teks utama Metzeler 2016.
- g3g: `~/workspace/icksh-2027/gate-day1/g3g-metzeler-supp.md` (20 Nov 2026). Suplemen Metzeler 2016 TIDAK berhasil didapat lewat 16 jalur.
- g3h: `~/workspace/icksh-2027/gate-day1/g3h-amls-g-counts.md` (20 Nov 2026). Hitungan observasi AMLSG; irisan 1.379 pasien, 824 kematian; power ASXL1 pooled baru 98,7 persen. File di `~/workspace/icksh-2027/gate-day1/amls-g/`.
- g3i: `~/workspace/icksh-2027/gate-day1/g3i-analysis-plan.md` (20 Nov 2026). Draf analysis plan; angka brief lama n=701, event 370 (TCGA 87), n RUNX1-only 1.118, event 678; angka-angka itu DIGANTI di dokumen ini.
- Laporan akhir gate hari 1: `~/workspace/icksh-2027/gate-day1-top3-2026-11-20.md` seksi 4 (Gate 3) dan seksi 5 (putusan koordinator).
- Cheatsheet sitasi: `~/workspace/icksh-2027/gate-day1/g0-citation-cheatsheet.md` (22 angka terlarang).
- w54: `~/workspace/icksh-2027/significant-topics/w54-runx1-asxl1.md` (20 Nov 2026), seksi 3-5 (ukuran kohort dan pooled, power Schoenfeld, pra-registrasi). Angka power w54 dikutip sebagai patokan, bukan hasil baru.
