# Fetch log: TCGA-LAML cBioPortal TET2 rebuild, 2026-12-08

All fetches live from https://www.cbioportal.org/api, study laml_tcga_pan_can_atlas_2018,
molecular profile laml_tcga_pan_can_atlas_2018_mutations. Times UTC (WIB = UTC+7).
No original file was overwritten; all outputs are in this directory.

## 1. Per-gene GET, same endpoint and params as scripts/01d-cbioportal.py
URL pattern: /api/molecular-profiles/laml_tcga_pan_can_atlas_2018_mutations/mutations?projection=SUMMARY&pageSize=1000&pageNumber=0&sampleListId=laml_tcga_pan_can_atlas_2018_all&entrezGeneId=<id>
Fetched 2026-12-08 04:49 UTC (11:49 WIB), all HTTP 200, into raw-json/:
NPM1 4869 (56 rec, 54 cases), FLT3 2322 (61, 59), TP53 7157 (20, 16),
DNMT3A 1788 (56, 50), IDH1 3417 (19, 19), IDH2 3418 (21, 21),
TET2 54739 (0 rec, 0 cases; file is "[]", 3 bytes),
KRAS 3845 (10, 10), NRAS 4893 (16, 16), PTPN11 5781 (10, 10),
ASXL1 171023 (7, 7), RUNX1 861 (22, 19), SRSF2 6427 (3, 3),
CEBPA 1050 (19, 13), KMT2A 4297 (2, 2).
Result: all 15 files byte-identical (SHA256) to the 20 Nov 2026 originals in
/data/home/icksh-p1/data/tcga/cbioportal-mut-<gene>.json, including TET2 "[]".
A faithful re-run of 01d-cbioportal.py therefore still yields 151 cases.

## 2. Root cause: wrong entrezGeneId for TET2
cBioPortal /api/genes/54739 returns hugoGeneSymbol XAF1 (protein-coding).
cBioPortal /api/genes/54790 returns hugoGeneSymbol TET2 (protein-coding).
XAF1 has 0 mutation records in this study, so entrez 54739 correctly returns [].
01d-cbioportal.py GENES dict used TET2: 54739 (digit transposition of 54790).

## 3. Per-gene GET with corrected id, 2026-12-08 04:50 UTC
entrezGeneId=54790 -> raw-json/cbioportal-mut-TET2-54790.json, HTTP 200,
19,663 bytes, 27 records, 17 samples, all mutationStatus Somatic,
all validationStatus Valid. Types: Frame_Shift_Del 10, Nonsense_Mutation 8,
Frame_Shift_Ins 4, Missense_Mutation 4, Splice_Region 1.
SHA256 c4df232d1f6ebdc0d22e0b925bdf718fc8360ce0ad585823a4ba97ac772bbcfb.

## 4. Independent cross-check: POST /mutations/fetch, full profile
POST /api/molecular-profiles/laml_tcga_pan_can_atlas_2018_mutations/mutations/fetch?projection=SUMMARY&pageSize=100000&pageNumber=0
body {"sampleListId": "laml_tcga_pan_can_atlas_2018_all"}
2026-12-08 04:49 UTC, HTTP 200, 5,408,415 bytes -> cbioportal-mut-fullprofile-20261208.json
SHA256 3469da59cb03b88c4a309747e6ed7fdc53e5807d89acd1c8ec031363eaa9fd51.
7,047 records, 199 samples. TET2 (entrez 54790): 27 records, 17 samples.
Same fetch with projection=DETAILED, 04:50 UTC, HTTP 200, 5,964,010 bytes ->
cbioportal-mut-fullprofile-DETAILED-20261208.json
SHA256 245888d9ada86291e4d4d9bd069ba099f2df70669bd1bbd9288d8214c981d0e9.
7,047 records; TET2 identical 27 records / 17 samples.
Per-gene sample sets from the POST file match the per-gene GET files exactly
(0 mismatches across all 15 genes).

## 5. Rebuilt file
Built by rebuild-tcga-tet2.py (same flag logic as 01d: sampleId[:12]):
tcga-mutations-cbioportal-tet2.csv, 156 cases, TET2 = 17 samples.
SHA256 53a2fc3777131b6756a743b4e13636cee56185944c4ae17444feac5f0310a3c6.
Union 15 genes = 156; union 14 genes without TET2 = 151 (matches original file).
TET2-only cases (5): TCGA-AB-2876, TCGA-AB-2937, TCGA-AB-2964, TCGA-AB-2971,
TCGA-AB-2996. All 5 have complete OS in tcga-os.csv (see rebuild script output).
