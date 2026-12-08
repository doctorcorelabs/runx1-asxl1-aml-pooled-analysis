# PACKAGE-README: Gate 3 public repository, snapshot 2026-12-08

Curation record for the public repository of the Gate 3 manuscript
(RUNX1/ASXL1 pooled AML). Snapshot date 2026-12-08. No em dash, no en dash.

## 1. What this package is

The complete analysis package for the manuscript: every script the manuscript
cites, the TET2-rebuild chain that produced the final numbers, the frozen
inputs the scripts read, the frozen final outputs, the final Tables T3-T7
and power table, the cBioPortal API responses behind the rebuild, the locked
analysis plan and verification reports, and the reproducibility tooling
(environment pins, environment checker, full re-run script, raw-data
downloaders).

The manuscript itself is NOT in this repo.

## 2. Completeness check: every manuscript-cited script is present

| Script cited by the manuscript | Location in this repo | Status |
| --- | --- | --- |
| `scripts/02c-survival.R` | `analysis/02c-survival.R` | present, paths adapted |
| `scripts/02c-subject-level.R` | `analysis/02c-subject-level.R` | present, paths adapted |
| `refit-gse37642-na47.R` | `analysis/refit-gse37642-na47.R` | present, paths adapted |
| `g3-pool.R` | `analysis/g3-pool.R` | present, paths adapted |
| `g3-cox-repl.py` | `analysis/g3-cox-repl.py` | present, reconstructed from the original (see section 4), paths adapted |
| `g3-loco-compute.py` | `analysis/g3-loco-compute.py` | present, paths adapted |
| `01d-cbioportal.py` | `analysis/01d-cbioportal.py` | present, recovered from the original, paths adapted + guarded subset steps (see section 4) |

The data-sharing statement of the manuscript also cites the TET2-rebuild
chain (`rebuild-tcga-tet2.py`, `g3-cox-repl-tet2.py` and its driver,
`g3-km-recompute-tet2.py`, `g3-logrank-recompute-tet2.R`,
`g3-sens-ipd2-flt3-tet2.py/.R`, `g3-2595-tet2.py`); all are present in
`analysis/`.

## 3. File inventory

Every file in the repo with SHA-256, MD5, size, and line count (lines only
for files under 20 MB). Hashes computed from the staged files.

| File | Bytes | SHA-256 (first 16) | MD5 | Lines |
| --- | ---: | --- | --- | ---: |
| `analysis/01d-cbioportal.py` | 6598 | 696feb012c58a188 | 7c3977f1457d14c379f2a055df9ea265 | 107 |
| `analysis/02c-subject-level.R` | 18295 | b22811e0e96b8a8c | 69dd6c0ab296296779e13d132e39815f | 273 |
| `analysis/02c-survival.R` | 21242 | 4b73750be9d884bb | a14a3c0ac04646a28d5f42feff3d232b | 314 |
| `analysis/g3-2595-tet2.py` | 10301 | 9df356c7a4a1f327 | dd5bfbe171ab37d29c1926c8ba1ce9d2 | 187 |
| `analysis/g3-cox-python.py` | 24860 | 7c4115a4095df241 | fbafaf0095d80944b96cbdf6e18024bf | 468 |
| `analysis/g3-cox-repl-tet2.py` | 38960 | 0602f862413160a1 | 4ea0262e7426dc914b91731d3fa39c8b | 740 |
| `analysis/g3-cox-repl.py` | 38822 | 36dfea1cb8e10a18 | 7db2d887b44510db9b57acd6bcb43049 | 740 |
| `analysis/g3-data-check.R` | 22292 | 76f4188e837c2bcc | 1a2e821ceadbf59bdd5b74199236d591 | 425 |
| `analysis/g3-km-recompute-tet2.py` | 26220 | 49dffa9b969e62f1 | 8cebdda012502b998d0611a4ba8fccc9 | 581 |
| `analysis/g3-loco-compute.py` | 3586 | 4f3cb604bb69afa7 | c844bbe11a2c4b1817b3a9005d99c957 | 75 |
| `analysis/g3-logrank-recompute-tet2.R` | 3436 | 5d345c3cee24c0b1 | 9137f821ca5229bd5927ccf06d0b23d3 | 77 |
| `analysis/g3-logrank-rerun.R` | 3260 | 863d9ef5a295e2ce | 5c63d4a4f1d52829891ea64e009c5d16 | 76 |
| `analysis/g3-pool.R` | 33105 | 307de94ad8590f90 | be939adef667098ce34d4f75bfdf342a | 610 |
| `analysis/g3-sens-ipd2-flt3-tet2.R` | 3156 | a76892f33fa68c08 | 01360f7958e32a86157a86284b0434e8 | 66 |
| `analysis/g3-sens-ipd2-flt3-tet2.py` | 18448 | 5c0a604660aa3bad | 7edffe9fc9f26fb57c19141601166b11 | 362 |
| `analysis/g3-sens.R` | 29713 | fff0bbf9940c14a4 | 29ce3cfdc97c9ec04516dbfc4637cbc0 | 613 |
| `analysis/rebuild-tcga-tet2.py` | 4661 | 6b416e42683ac918 | f1c916584a952f105187c3ae2131a143 | 83 |
| `analysis/refit-gse37642-na47.R` | 4642 | 8f7d2ca43da37fb3 | 9a7cbe3918f9b7ce8eafd05254d317f8 | 75 |
| `data/manifests/amlsg-raw-files.json` | 621 | 19961bf0e0d834bb | fe3a7f1acfc1f655c4c0cefad48fce45 | 18 |
| `data/manifests/beataml2-raw-files.json` | 1448 | 9e8c636ea7ca2065 | dad94b46b17cea3f59f18e83bbeadb81 | 27 |
| `data/manifests/frozen-inputs.json` | 20720 | 37273beccc1cd092 | e2ef36790c380852430fd80f88af7c37 | 546 |
| `data/manifests/geo-cbioportal-access.json` | 835 | b6432e7b1c5e7610 | 64013b62b92b2b9ff37b53599771f273 | 21 |
| `data/processed/beataml-genes.csv` | 463371 | 4d5fb1edb89add73 | ec16d4cacb01d2cab2a2aab87c0482fd | 39 |
| `data/processed/beataml-prep.csv` | 997190 | b5190541b6ab94de | bc15f9ad489f84c230a454aa9e963b2a | 909 |
| `data/processed/beataml_wes_wv1to4_mutations_dbgap.txt` | 3668996 | 5a5a5eb8f492b138 | aed2e5a49914d73c8cb30c931a647604 | 11722 |
| `data/processed/driver-tet2.log` | 7354 | 8a1103ff2304e363 | 975bc95ec1de4720759bad42523471a0 | 85 |
| `data/processed/g3-2595-tet2.json` | 10111 | 88e4931da697b501 | 972fb954cfe72a4f688cb9c31f6135a9 | 384 |
| `data/processed/g3-2595-tet2.log` | 4044 | 005f4be9972cfc19 | f568cd66570416c8366141ac8fbfd6d2 | 47 |
| `data/processed/g3-counts-check.json` | 2303 | 4215f507decbe8f3 | 2c00ee2a084b68e8dcf60976ba143e43 | 158 |
| `data/processed/g3-cox-per-cohort.csv` | 2121 | 0bfce5adce1c60bb | e2fe89b4dd10c69c649471d8c0978919 | 19 |
| `data/processed/g3-cox-repl-appendix.log` | 3540 | ef97eadd934de3d7 | 416985844371061ee2cd3a5550e21270 | 32 |
| `data/processed/g3-cox-repl-exploratory.csv` | 1054 | c5fe98d381782530 | 42ca2c9f862899ab4e9edf12a13ca9eb | 7 |
| `data/processed/g3-cox-repl-ipd.csv` | 1667 | fb2e3437d961bb67 | 6dfe0b28dafce6d844b0993fd86ca912 | 10 |
| `data/processed/g3-cox-repl-meta-modelb.csv` | 894 | 711dc92b1a32fd50 | c16ab4f62b8cb2b289f880b918ca1ac5 | 4 |
| `data/processed/g3-cox-repl-meta.csv` | 3074 | 7c0b1bfeb3cafbb6 | fb2bb2677e93cb0449a4fd4138784f5f | 13 |
| `data/processed/g3-cox-repl-per-cohort-meta-input.csv` | 7144 | fe5102617f6dcebf | 4fab0f6b3c79d9cd0c0d2bf97bb40c29 | 45 |
| `data/processed/g3-cox-repl-summary.json` | 8811 | c569e47c45f9c205 | 03358bc10d3dd9600b698da8d0510312 | 354 |
| `data/processed/g3-cox-summary.json` | 30248 | 6e83f890ffbe8e73 | 5eed48d93261c63b70ea36c07f398ecc | 1130 |
| `data/processed/g3-cox.log` | 3553 | e6b134d892c058e9 | b365241c4beb34e72b82a45ad174fdf5 | 44 |
| `data/processed/g3-geno4.csv` | 2121 | 5677d65200b55f8b | 536fae61fc9fc1e431899599cfba75fd | 16 |
| `data/processed/g3-ipd-pooled3.csv` | 16969 | c6d0a9ad43a5d059 | ce4994f83c7b5148dc7f58a13cb7846a | 696 |
| `data/processed/g3-ipd-pooled4.csv` | 39469 | 1d099eb54b2438b3 | 0968463b563803737c2dbfac4e869da6 | 2075 |
| `data/processed/g3-km-atrisk-recompute.csv` | 1141 | 1af64e0449431afb | d425123dbf7d843718e9675707f6670f | 37 |
| `data/processed/g3-km-atrisk.csv` | 7578 | 1a49fd10f5c27c85 | 1d821f6e1319709d29fed7c672ef4e13 | 217 |
| `data/processed/g3-km-medians-recompute.csv` | 8476 | 8f5ff6fd4e4a298e | 03afda77bd3829418c6572a33d6a098a | 25 |
| `data/processed/g3-km-medians.csv` | 2412 | 5b87a3dec09e8265 | 15a17ab31baef34694a41e12b17e1622 | 37 |
| `data/processed/g3-km-points-pooled4.csv` | 154096 | 087804dd5219b75b | 21ff9d24c655af34e37e2d7bfa8add5d | 2979 |
| `data/processed/g3-km-recompute-run.out` | 12829 | 19ef76acceb9a9d1 | 3c35d3b072f462ebd93b41a013e83ddd | 436 |
| `data/processed/g3-km-recompute-tet2.log` | 4181 | 14aac2e3a6139308 | 5af4c319846d220429da2a05c6755edf | 33 |
| `data/processed/g3-km-recompute-verify.json` | 22922 | c9855609bc6f5fc6 | a84923f95318367d4d33f19464c2db44 | 1095 |
| `data/processed/g3-loco-computation.json` | 6966 | 8e56dc24c899a8f8 | c63675c6c2e131bd14ca2a449b87d605 | 252 |
| `data/processed/g3-logrank-R-run.out` | 1223 | eb00b86aca3e4afe | 0407170e3ab6f50046f43e6ba819b83f | 17 |
| `data/processed/g3-logrank-R.csv` | 994 | 5e44c49b880df3bb | 83536a9b4c2963814e36c421e1ca852c | 13 |
| `data/processed/g3-logrank-R.log` | 1223 | eb00b86aca3e4afe | 0407170e3ab6f50046f43e6ba819b83f | 17 |
| `data/processed/g3-logrank-lifelines.csv` | 1500 | 4add860585e5a0d7 | 99f2c864b37503471ce4e812bc1fef75 | 19 |
| `data/processed/g3-logrank-rerun-R.csv` | 656 | 44964e39c86d2792 | 407d49048d7da2762ffa38a3ba775cdc | 9 |
| `data/processed/g3-logrank-rerun-R.log` | 813 | e5cbec0a984c3b5c | 9530730f14293d340a5cda85d723396d | 13 |
| `data/processed/g3-logrank-rerun-counts.json` | 477 | 07c73abfef23b1f3 | c2858de3a4a3c4f3a533939577582a52 | 38 |
| `data/processed/g3-logrank-rerun-dump.log` | 672 | 185f339098d351ce | 2857d5219194bcb7db2af3905aebba1f | 10 |
| `data/processed/g3-logrank-rerun-ipd.csv` | 17658 | 623d971cf3c7078e | 0b19ed4a91e3373a4e869c64ae92b42b | 691 |
| `data/processed/g3-logrank.csv` | 903 | 14351fd16683f380 | 913c61048d8c9bc0919b64a971a4aa4d | 14 |
| `data/processed/g3-modelb.csv` | 6073 | 247fd8ca7735764d | 2ea36f424df7414bcbeff34d6a65c914 | 25 |
| `data/processed/g3-ph-tests.csv` | 15607 | 56a7b9b9f105bbd8 | bf8e809ec323161b4aaffa74f9914ceb | 133 |
| `data/processed/g3-power.csv` | 17536 | a666499640dbd9b3 | 33474787304c7cf3aa116ff4cb1e921c | 85 |
| `data/processed/g3-repl-20261120/g3-cox-per-cohort.csv` | 2120 | f314d4b67c11a6f3 | 24a1c746a98496530b014b45999f02a2 | 19 |
| `data/processed/g3-sens-ipd2-flt3-R.csv` | 850 | 1cbc4df1c4375b2f | d11cf66037f91260e212fd119202a022 | 4 |
| `data/processed/g3-sens-ipd2-flt3-R.log` | 1619 | 318770a63740b053 | 53252fef875f45a782f9236fc55ce541 | 56 |
| `data/processed/g3-sens-ipd2-flt3-ipd.csv` | 67496 | 6c239eb2149c406b | 752610f63d453f645aa9de509b0eebb7 | 2004 |
| `data/processed/g3-sens-ipd2-flt3.csv` | 1245 | 96e2353a392b1ef0 | 2307b9cabaeed2bb8916874b87805aca | 7 |
| `data/processed/g3-sens-ipd2-flt3.log` | 1639 | 6ebf87383eec809d | 7bc792f944ef62e09a5a1dfce0211336 | 29 |
| `data/processed/g3-table-t3-cox-univariable.csv` | 1491 | cb5eb93ca629e62a | a9eebe98c227eab3321278f51112281e | 17 |
| `data/processed/g3-table-t4-meta-pooled.csv` | 2756 | 5987cfc8e1bf16b3 | bb99d59c896604589a08dd87439d0343 | 17 |
| `data/processed/g3-table-t5-model-b.csv` | 5113 | fb155c62ea81df7e | b4dbed28a1f157fd721e882788518607 | 20 |
| `data/processed/g3-table-t6-sensitivity.csv` | 6417 | e0a56480eecaa66f | 5d7b4414ca78923252607ceb3ecca39b | 15 |
| `data/processed/g3-table-t7-exploratory.csv` | 3711 | 9de81c701c33b688 | 6e4b110a183c413582366464345e9d0b | 14 |
| `data/processed/g3c-beataml-counts.csv` | 1488 | ba9c93f3dabc9999 | 6df8b037d0a07fdf05b5428406083940 | 19 |
| `data/processed/g3c-beataml-subset-subjects-v1-g3c.csv` | 27739 | 77b5982c87f09b9f | de8a2670e0083ff7a602115ac6c43b84 | 321 |
| `data/processed/g3c-beataml-subset-subjects.csv` | 23044 | 55fca2faec0f2c25 | 04a653934af45946ec377e499f383543 | 321 |
| `data/processed/g3c-beataml-subset.csv` | 39399 | 42468a3a1ed61b75 | 2ca0be8f470e8161d5cf151bf73dff5b | 357 |
| `data/processed/gse146173-clinical.csv` | 99345 | d4cd7d5f9020777e | dd4517ae851cd6a3f926326081cd3062 | 247 |
| `data/processed/gse146173-prep.rds` | 26873168 | 08b48d17064c772f | 4f4ec7a1362de40992f2ef78b39e10dc | - |
| `data/processed/gse37642-gpl96-clinical.csv` | 66396 | c53e93bd1326da53 | e0331a2257209d2f509893f3a3539d53 | 423 |
| `data/processed/gse37642-gpl96-prep.rds` | 59712 | 1c5df7f1f77fec21 | 3c0fd10adb42afa5d892b4b2468c39e4 | 147 |
| `data/processed/gse6891-clinical.csv` | 96498 | c74c5b9c1a59176d | 49504bab118c26a26168437e38309351 | 538 |
| `data/processed/gse6891-prep.rds` | 126515 | 991c464ef9d03622 | 6cca9d4d6481a15978253a2b5b6db522 | 410 |
| `data/processed/gse71014-clinical.csv` | 17705 | fa2316bc47ff076c | 96d0a9746208b33ce27ccdd4abf46db1 | 105 |
| `data/processed/gse71014-prep.rds` | 23568 | 1669d90e9509302a | 8d243a6fd3937c78c1a1f35dd24ed401 | 83 |
| `data/processed/tcga-clinical.csv` | 38172 | 65e9960b5ba64b60 | 60fb865e5abf63c6e6eb8b2b5bcbd62a | 152 |
| `data/processed/tcga-genes-subset.csv` | 50708 | 112b0018054057e4 | 59462fe1d3d9273e88319ff893453ed9 | 39 |
| `data/processed/tcga-mutations-cbioportal-tet2.csv` | 6797 | 53a2fc3777131b67 | 99cbc1771189d53f520b854d07e6a6fe | 157 |
| `data/processed/tcga-mutations-cbioportal.csv` | 6582 | 5a8ad79ddb89e913 | f6336ef886f0495fa0b8e1bbc932acf3 | 152 |
| `data/processed/tcga-mutations.csv` | 2196 | cd01298352078e84 | 964c6299f8ac94c647bf26ca6b539e4a | 50 |
| `data/processed/tcga-os.csv` | 10547 | 355c318c1602cf4a | 05202b22955d1ba6608f1059bcb43871 | 201 |
| `data/processed/tcga-prep.rds` | 43199153 | e130f4b94d651ea5 | 77a00d8f9dba5e37d380bdd6c2bfe84f | - |
| `data/processed/tet2-rebuild-20261208/FETCH-LOG.md` | 3312 | 08487e37fc939619 | c66032f1de5a676dafd3219e561172c5 | 52 |
| `data/processed/tet2-rebuild-20261208/cbioportal-mut-fullprofile-20261208.json` | 5408415 | 3469da59cb03b88c | 7832bf935037f3c560699b707558323f | 1 |
| `data/processed/tet2-rebuild-20261208/raw-json/cbioportal-mut-ASXL1.json` | 5190 | 860df8266ef6f1e2 | d0af1d872cccaed777eb6b8a8169f603 | 1 |
| `data/processed/tet2-rebuild-20261208/raw-json/cbioportal-mut-CEBPA.json` | 13549 | 73d4b5c7afb4bd6e | f5afefc0a8243ccffa023a6c95291e35 | 1 |
| `data/processed/tet2-rebuild-20261208/raw-json/cbioportal-mut-DNMT3A.json` | 40540 | 3e3bf6465c6c6987 | aa325d8e29eb5bbf0b41ad26b8b27b51 | 1 |
| `data/processed/tet2-rebuild-20261208/raw-json/cbioportal-mut-FLT3.json` | 45283 | c164d9020f2b812f | 436005d2f6603932b76117c62a7371aa | 1 |
| `data/processed/tet2-rebuild-20261208/raw-json/cbioportal-mut-IDH1.json` | 13768 | fe2bd57e1bb37323 | b1e94ea42158be6505051e2836c11804 | 1 |
| `data/processed/tet2-rebuild-20261208/raw-json/cbioportal-mut-IDH2.json` | 15251 | 1826e28a03be4077 | 735db4e9761a246bfce050e8c30f1a03 | 1 |
| `data/processed/tet2-rebuild-20261208/raw-json/cbioportal-mut-KMT2A.json` | 1568 | 140b74b53cc102cc | 7af732f0771a1367c641ab0ec7069451 | 1 |
| `data/processed/tet2-rebuild-20261208/raw-json/cbioportal-mut-KRAS.json` | 7306 | 64365fd7799de9b2 | a347762ffdc3015b6f9bc81943f13df5 | 1 |
| `data/processed/tet2-rebuild-20261208/raw-json/cbioportal-mut-NPM1.json` | 40780 | 422ff7b6edb50820 | e5920d6b21d78168135855644883bc9f | 1 |
| `data/processed/tet2-rebuild-20261208/raw-json/cbioportal-mut-NRAS.json` | 11578 | c8b0fc0313ff4c82 | 52fd4459fd9775b25f94332b3421b4b7 | 1 |
| `data/processed/tet2-rebuild-20261208/raw-json/cbioportal-mut-PTPN11.json` | 7311 | 31fa871f2ebb3d49 | 7336bd648a260b596a4805224f02d8bd | 1 |
| `data/processed/tet2-rebuild-20261208/raw-json/cbioportal-mut-RUNX1.json` | 15809 | 3081353417a572f4 | 8d4f6d5553ceaddc02e6f259cafa9d7b | 1 |
| `data/processed/tet2-rebuild-20261208/raw-json/cbioportal-mut-SRSF2.json` | 2318 | ce05fe58ed2ae599 | fc0dc04186e02cadf455998968675362 | 1 |
| `data/processed/tet2-rebuild-20261208/raw-json/cbioportal-mut-TET2-54790.json` | 19663 | c4df232d1f6ebdc0 | 7f136eeb081f26a1d8a62e086bfe13d5 | 1 |
| `data/processed/tet2-rebuild-20261208/raw-json/cbioportal-mut-TET2.json` | 3 | 37517e5f3dc66819 | 58e0494c51d30eb3494f7c9198986bb9 | 1 |
| `data/processed/tet2-rebuild-20261208/raw-json/cbioportal-mut-TP53.json` | 14431 | 8c99d2c00c83073b | f55959774748c652d7d6850dc78f1470 | 1 |
| `docs/g3-analysis-plan-locked.md` | 45114 | 2b18450f1e98f295 | aec2e93cca3145f1a785b3cea2732db2 | 350 |
| `docs/verification/comparison-sheet.md` | 14101 | 6fd32d014db2d41c | fdd12827938c8b1ab89656f5cf002460 | 124 |
| `docs/verification/deviation-log.md` | 156873 | 991a1cf4867839f2 | 6e1acbd85c49a45f7f3c908f6cdc59e5 | 547 |
| `docs/verification/g3-check-final.md` | 5971 | 5be4849c6cb02df0 | 2dc74738ad95e983a6499d7b611693b3 | 78 |
| `docs/verification/g3-verification.md` | 13759 | 1df5d875440e8968 | 7dcaec1b15856e84b6d87700d1498a17 | 150 |
| `docs/verification/m375-closure-report.md` | 19330 | 730d6f506d87e8e8 | c55a2155cf847ba34ca30c8eaf576aa8 | 137 |
| `figures/g3-figs-v6.py` | 20931 | 45fb7bec9bf14363 | 4b4333133c883132d7ad89061084a9a1 | 468 |
| `figures/g3-figs.py` | 19737 | 218cd9c61b322f90 | d5c04e0611107df130224ac914872675 | 447 |
| `provenance/g3-cox-repl-tet2-driver.py` | 3431 | c6a9dffcf247380b | f0534bce268ce1f9c84baf298d8160b5 | 69 |
| `provenance/g3-cox-replacement-driver.py` | 21960 | cc205f13a20ebadd | 17830c18255d2fd37aedcd4eb831f37e | 421 |
| `provenance/g3-cox.py` | 22748 | 8ab3b72f92b772b0 | 05d6619b9ddaddb343371029bc7a7242 | 452 |

Total: 123 files, 82768410 bytes. Full SHA-256 values are in `data/manifests/frozen-inputs.json` (for `data/processed/`) and in the per-file records above (first 16 hex chars shown; full hashes available via `sha256sum`). `PACKAGE-README.md` itself is excluded from this table because its hash changes when the table is inserted.

## 4. Adaptation log: original vs packaged

Runtime scripts were adapted from absolute muse-5 paths
(`/data/home/icksh-p1/...`) to repo-relative paths. Only path literals
changed, plus the two guarded steps in `01d-cbioportal.py` and the
`discovery-analysis.rds` output location in `02c-survival.R` (now `out/`
instead of `data/processed/`, so a re-run never overwrites a frozen input).
The LOCO script docstring was updated from the pre-rebuild headline
(either 1.53) to the post-rebuild headline (either 1.54) because it now
runs on the frozen TET2 per-cohort file.

The drivers and the errored original script in `provenance/` are
BYTE-IDENTICAL (their search strings must match the original text).
The docs in `docs/` are BYTE-IDENTICAL historical records.

| File | Original SHA-256 | Packaged SHA-256 | Change |
| --- | --- | --- | --- |
| `analysis/01d-cbioportal.py` | `32bfa052ef0035b9` | `696feb012c58a188` | path constants + guarded subset steps |
| `analysis/g3-cox-repl.py` | `7093c61b711beeea` | `36dfea1cb8e10a18` | path constants only |
| `analysis/g3-cox-repl-tet2.py` | `596f299e8aa9306f` | `0602f862413160a1` | path constants only |
| `analysis/rebuild-tcga-tet2.py` | `32a3d076faecbc70` | `6b416e42683ac918` | path constants only |
| `analysis/g3-km-recompute-tet2.py` | `8c3fb7951ee4b924` | `49dffa9b969e62f1` | path constants only |
| `analysis/g3-logrank-recompute-tet2.R` | `07e7f1c986511f5c` | `5d345c3cee24c0b1` | path constants only |
| `analysis/g3-sens-ipd2-flt3-tet2.py` | `f4e404468f94fe23` | `5c0a604660aa3bad` | path constants only |
| `analysis/g3-sens-ipd2-flt3-tet2.R` | `90175b7ef0dba783` | `a76892f33fa68c08` | path constants only |
| `analysis/g3-2595-tet2.py` | `d2675e6fc4835722` | `9df356c7a4a1f327` | path constants only |
| `analysis/02c-survival.R` | `e4639282128fdb88` | `4b73750be9d884bb` | path constants + discovery-analysis.rds now to out/ |
| `analysis/02c-subject-level.R` | `e713659c18f2fb1c` | `b22811e0e96b8a8c` | path constants only |
| `analysis/refit-gse37642-na47.R` | `c2a5d161f1c9c5d0` | `8f7d2ca43da37fb3` | path constants only |
| `analysis/g3-pool.R` | `b3db539b1ef699d7` | `307de94ad8590f90` | path constants only |
| `analysis/g3-cox-python.py` | `6eec3690ab9529a1` | `7c4115a4095df241` | path constants only |
| `analysis/g3-data-check.R` | `aab33d58750f57dc` | `76f4188e837c2bcc` | path constants only |
| `analysis/g3-sens.R` | `5dee08a3723a3e04` | `fff0bbf9940c14a4` | path constants only |
| `analysis/g3-logrank-rerun.R` | `b0bf62a4ea2fcf2a` | `863d9ef5a295e2ce` | path constants only |
| `analysis/g3-loco-compute.py` | `380f2cfac6443d5c` | `4f3cb604bb69afa7` | path constants + docstring headline 1.53 to 1.54 |
| `figures/g3-figs.py` | `1424736e732ed6fc` | `218cd9c61b322f90` | path constants only |
| `figures/g3-figs-v6.py` | `3d486f556c596500` | `45fb7bec9bf14363` | path constants only |

Byte-identical (no adaptation header, no changes): `provenance/g3-cox.py`, `provenance/g3-cox-replacement-driver.py`, `provenance/g3-cox-repl-tet2-driver.py`, all files under `docs/`.

Full hashes: original values above are the muse-5 / internal-tree SHA-256 values recorded at packaging; packaged values are the SHA-256 of the files in this repo.

## 5. How the recovered files were verified

- `01d-cbioportal.py`, `rebuild-tcga-tet2.py`, `g3-cox-repl-tet2-driver.py`,
  `g3-km-recompute-tet2.py`, `g3-logrank-recompute-tet2.R`,
  `g3-sens-ipd2-flt3-tet2.py/.R`, `g3-2595-tet2.py`, the rebuilt TCGA
  mutation CSV, `tcga-os.csv`, and the cBioPortal raw JSONs were transferred
  from the analysis machine (muse-5) over a byte-exact channel and verified
  SHA-256 against the values recorded on that machine before packaging.
- `g3-cox-repl.py` and `g3-cox-repl-tet2.py` were reconstructed locally by
  running the frozen replacement drivers; all driver assertions passed and
  the outputs match the muse-5 SHA-256 values exactly.
- The LOCO JSON in `data/processed/g3-loco-computation.json` is a fresh
  recompute from the frozen TET2 per-cohort file (run locally 2026-12-08,
  scipy 1.11.4). It reproduces the manuscript exactly: headline RUNX1
  1.6930, ASXL1 1.6027, either 1.5366; LOCO subject RUNX1 1.5448-1.9134,
  either 1.4659-1.5758; max p 5.17e-07 (RUNX1) and 0.00484 (either).
  The older pre-rebuild LOCO JSON is NOT included.
- One 1-digit rounding difference to note: the LOCO cross-check gives
  S5 (ASXL1 without TCGA, row level) p = 8.29e-06, while the manuscript
  and Table T6 quote p = 8.30e-06 from the primary meta computation.
  The LOCO script derives standard errors from confidence intervals, so
  its p values are approximations; the manuscript value is authoritative.

## 6. Exclusions (with reasons)

- Mass check/verify artifacts (`g3-check-*`, `g3-figtab-verify-*`,
  `g3-abstract-verify-*`, work notes, per-check JSON/log results):
  hundreds of intermediate QA files, not part of the analysis.
- Pre-rebuild `tables/g3/` CSVs (`g3-cox-primary.csv`,
  `g3-table-t1-baseline.csv`, `g3-meta-pooled.csv`, `g3-ipd.csv`,
  `g3-exploratory.csv`, `g3-sensitivities.csv`, `g3-cohort-counts.csv`,
  `g3-data-check.csv`, `g3-cox-python-check.csv`, `g3-amls-g-power.csv`,
  `g3-table-t6-sensitivity-power.csv`, `g3-table-t3-t4-t5-d28.md`,
  `g3-table-t2-genotype-4level.csv`, `g3-table-t2.csv`): superseded by
  the TET2-rebuild outputs and the Dec-8 Tables T3-T7. Exception:
  `g3-power.csv` IS included because it holds the POST-D28-NEW rows the
  manuscript cites; note its three-cohort BASE rows are pre-rebuild
  (n=690, E=373) while the manuscript quotes post-rebuild denominators
  (n=695, E=375) with power percentages unchanged at 1-decimal precision.
- Table `.md` renders: manuscript-package artifacts, regenerable from the
  CSVs.
- Draft `manuscript-g3.md` and `abstract-g3-rev4.md`: the manuscript is not
  in the repo.
- Final figure PNG/SVG renders: regenerated by `figures/g3-figs-v6.py`;
  their SHA-256 values are cited in the manuscript.
- Raw/large data: Beat AML clinical xlsx (488,278 B), Beat AML norm_exp
  (281 MB), counts (122 MB), probit (19 MB), mapping file, raw inhibitor
  file (49 MB), `tcga-tpm.csv.gz` (18.8 MB), AMLSG raw files. All are
  downloadable SHA-verified via `scripts/download/` (see
  `data/manifests/`). The TPM file and the norm_exp file feed only the
  expression-subset steps of `01d-cbioportal.py`, which produce no
  manuscript number; those steps are guarded to skip when the files are
  absent. The DETAILED full-profile cBioPortal JSON (5.96 MB) is a
  redundant copy of the frozen full-profile JSON and is not shipped.
- The 151-case mutation file IS included (needed by `g3-pool.R`,
  `g3-sens.R`, `g3-data-check.R`, `g3-cox-python.py`); it is labeled
  pre-rebuild and superseded for TCGA Cox by the 156-case rebuild.

## 7. Final numbers the frozen outputs support

- Primer-subjek RUNX1 fe_HR 1.6930 (manuscript 1.69), ASXL1 1.6027 (1.60),
  either 1.5366 (1.54); Q 6.43 df 4 p 0.169, I2 37.79; n 2406/2038,
  E 1454/1178.
- TCGA per-cohort post-rebuild: RUNX1 134/92 HR 1.258, ASXL1 1.079,
  either 1.115.
- Subset A n=145 (102 deaths), Cox-effective n=134 (92 deaths),
  11 zero-survival exclusions, mutation file 156 cases.
- TCGA fetch: 156 cases (union of 15 genes), 151 without TET2.

## 8. What was NOT verified in this push

- A full pipeline re-run from this repo was not executed here (the raw
  AMLSG/Beat AML files were not present locally). The frozen outputs are
  the evidence for the manuscript numbers; `run-all.sh` + `check_env.py
  --verify-rerun` exist to perform the re-run.
- R syntax of the adapted `.R` files was not parsed locally (no R on the
  packaging machine); the adaptations are string-literal replacements only.
- The Zenodo/AMLSG downloaders were not executed end to end in this push.

## 9. Snapshot provenance

- Snapshot date: 2026-12-08. Manuscript version at snapshot: v6
  (SHA cc7ac67c1051cc31d811c2af319779e7dcbd7b61c95a97f97b13d81d1b8df7ca).
- Analysis machine: muse-5, revision 950. Python 3.13.5, lifelines 0.30.3,
  pandas 2.3.3, numpy 2.5.5, scipy 1.18.1, pyreadr 0.5.9,
  matplotlib 3.11.2; R 4.5.0, survival 3.8.12.
- Repo owner: doctorcorelabs. License: MIT.
