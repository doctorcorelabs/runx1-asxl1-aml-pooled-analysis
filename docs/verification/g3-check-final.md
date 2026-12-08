Kamu pekerja CHECK-FINAL-G3

# CHECK-FINAL-G3 - Verifikasi final tunggal Gate 3 ICKSH 2027 (RUNX1/ASXL1 pooled AML)

- Tanggal: 21 November 2026, 12:47-13:05 WIB
- Naskah yang diverifikasi: `manuscripts/g3/manuscript-g3-rev4.md`
- Sifat: read-only terhadap naskah dan berkas kanonis; tidak ada edit yang dilakukan
- Berkas yang TIDAK disentuh: `manuscripts/g3/manuscript-g3.md`, `manuscripts/g3/manuscript-g3-draft-early-20261120.md`, `02c-survival.R`, `abstract-icksh-2027.md`, naskah G1/G2

## 1. Identitas berkas rev4 - COCOK

- md5: `4baa20e76f32268a4615a1eec6d47cec` (cocok dengan baseline `4baa20e7`)
- Baris: 361 (cocok dengan baseline)
- Verifikasi dilakukan terhadap versi ini; tidak ada perbedaan versi.

## 2. Angka kunci primer - SEMUA COCOK dengan berkas kanonis

Sumber kanonis: `results/g3/g3-repl-local/g3-cox-repl-meta.csv` (md5 `85275250beb90e28da96506851e09692`, sama dengan md5 yang disitasi di catatan kaki T4), baris `primer-subjek`; silang dengan `tables/g3/g3-table-t4-meta-pooled.md` dan `results/g3/g3-amls-g-verification.md`.

| Uji ko-primer | rev4 (L26, L215-L217) | Kanonis repl (presisi penuh) | Pembulatan |
|---|---|---|---|
| RUNX1 | HR 1.69 (1.46-1.96), p Holm 1.10e-11 | FE 1.68794 (1.45623-1.95653), p Holm 1.10455e-11 | cocok |
| ASXL1 | HR 1.60 (1.29-1.99), p Holm 2.30e-05 | FE 1.59838 (1.28639-1.98602), p Holm 2.30447e-05 | cocok |
| Either-gene | HR 1.53 (1.32-1.78), p Holm 5.63e-08 | FE 1.53080 (1.31717-1.77907), p Holm 5.63306e-08 | cocok |

- Ketiga uji signifikan sesudah koreksi Holm (semua p Holm jauh di bawah 0.05).
- Pooled set: n = 2.080, E = 1.207, ASXL1-mut 122 (rev4 L26) - cocok dengan `g3-amls-g-verification.md` seksi 1 (n = 2.080, E = 1.207, ASXL1-mut = 122) dan grid T2 rev4 L191 (Total 2,080 (1,207)).
- Catatan basis: nilai headline adalah basis subjek pasca-D-28 dari run pengganti Python/lifelines (G3-COX-REPLACEMENT); basis baris run4 (1.72/1.61/1.56) dipertahankan di rev4 sebagai sensitivitas (L219) dan di T4 - konsisten, bukan selisih.

## 3. Perbaikan FASE 1 - KEDUANYA TERKONFIRMASI ADA DI REV4 (TERTUTUP)

- N251 (F4 v2): rev4 L354 menyebut SVG md5 `36a21002` 108.890 byte dan PNG md5 `09727f13` 344.709 byte. Cocok dengan berkas di disk: `figures/g3/g3-fig4-forest-asxl1-s5.svg` md5 `36a210028f3150f0679c979b5543dfdf`, 108.890 byte; `.png` md5 `09727f13c1826ec43f071b4f75d0df7d`, 344.709 byte. COCOK.
- N257 (label design n): rev4 L180 memuat "total 701 (383 deaths; design n)" dan L191 memuat "| Total (design n) |". COCOK.
- Kedua butir tetap TERTUTUP; tidak dibuka ulang sebagai temuan.

## 4. N245 item 7 - TERTUTUP (pemeriksaan RData dengan R, dikerjakan pada putaran ini)

Klausa butir 7 L356 "Remaining: cross-verification of the AMLSG RData read with R" sudah dikerjakan:

- R/Rscript ternyata TERSEDIA di muse-5 (`/usr/bin/R`, `/usr/bin/Rscript`), berbeda dengan catatan lama di `g3-amls-g-verification.md` yang menyebut R tidak tersedia.
- Berkas yang dibaca: `/data/home/icksh-p1/amls-g/AMLSG_Clinical_Anon.RData`, SHA256 `b0720bc340664de482389cacf74cfecfeec5f3a6adb7a5ba9533486313f78bb8` - sama persis dengan yang dicatat g3h dan hasil pyreadr.
- Hasil baca R (`load`, objek `clinicalData`): 1.540 baris x 106 kolom; kolom PDID, OS, Status ada; 0 PDID duplikat; 0 OS hilang; OS rentang 1-5.384 hari, median 773,5 hari; Status 0 = 636, 1 = 904 kematian; TypeAML AML 1.376 (785 kematian), oAML 35 (25), sAML 61 (47), tAML 68 (47); kolom Study: AMLSG0704 740, AMLHD98A 627, AMLHD98B 173.
- Semua angka di atas COCOK dengan hasil baca pyreadr di `g3-amls-g-verification.md` dan dengan rev4 L63.
- N245 item 7 dinyatakan TERTUTUP oleh pemeriksaan ini. Non-blocking terpenuhi, bukan outstanding.

## 5. N246 - TERKONFIRMASI TIDAK ADA residu F5 (TERTUTUP untuk rev4 sebagai VOID-premis)

- Grep "F5": 0 kemunculan di `manuscripts/g3/manuscript-g3-rev4.md`, 0 di `tables/g3/g3-table-t5-model-b.md`, 0 di seluruh `tables/g3/*.md` dan `*.csv` non-bak, 0 di `plans/`.
- Figur hanya F1-F4 per K-14; tidak ada residu F5 di mana pun. TERKONFIRMASI TIDAK ADA.

## 6. Abstrak G3 - status SIAP terkonfirmasi

- `manuscripts/g3/abstract-g3-rev4.md`, md5 `1eca2aa769f103d5ad9af8dc60fa0259` (cocok dengan `1eca2aa7`).
- Jumlah kata: 474 kata isi (tanpa heading seksi Background/Aim, Methods, Results, Conclusions) - cocok dengan angka 474 kata yang dicatat.
- Angka kunci abstrak (L hasil: 1.69/1.60/1.53, p Holm 1.10e-11/2.30e-05/5.63e-08; n 2.080, E 1.207) identik dengan rev4 L26.
- Daftar author masih `[MENUNGGU]` (T-03, sama seperti naskah).

## 7. Observasi minor non-blocking (bukan penahan, diserahkan ke parent)

- `tables/g3/g3-table-t5-model-b.md` L3 diawali "Status: LENGKAP." (sesuai klaim rev28/rev4 L3), tetapi di tengah baris yang sama masih ada klausa "PROVISIONAL: finalisasi menunggu konfirmasi G3-VERIFY + cross-check R (G3-COX-REPLACEMENT) dan penanganan pelanggaran asumsi PH pada Model B Beat AML diputus D-C61/D-C30a". Kondisi-kondisi klausa itu sudah terpenuhi (REPLACEMENT-VERIFY TERVERIFIKASI; D-C61/D-C30a diputus), jadi klausa tersebut tampak sebagai sisa historis. Ini bukan penahan vonis; parent yang memutuskan apakah klausa itu perlu dibersihkan.

## 8. Pemeriksaan tambahan

- Em dash di rev4: 0 kemunculan.
- Satu-satunya `[MENUNGGU]` yang masih terbuka di rev4 adalah butir 8 L356/L357 (daftar author); semua `[MENUNGGU]` lain di Appendix C sudah berstatus DONE atau historis.
- Tidak ada nama lengkap atau afiliasi author yang ditulis ke naskah (T-03 dihormati).

## 9. VONIS AKHIR

**SIAP minus author (T-03).**

Penahan tersisa, eksplisit dan tunggal:

1. T-03: daftar nama lengkap dan afiliasi author untuk abstrak dan naskah (butir 8 L356, `[MENUNGGU: coordinator]`) - hanya user yang dapat mengisi; bukan urusan verifikasi.

Tidak ada penahan angka, tabel, figur, sitasi, atau verifikasi yang tersisa. N245 item 7 (RData dengan R) dan N246 (residu F5) keduanya TERTUTUP pada putaran final ini. N251 dan N257 terkonfirmasi ada di rev4.

CHECK-FINAL-G3 SELESAI
