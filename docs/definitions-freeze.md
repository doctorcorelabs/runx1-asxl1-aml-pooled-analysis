# Frozen definitions, Gate 3 (RUNX1/ASXL1 pooled AML)

Summary of the locked analysis plan (`docs/g3-analysis-plan-locked.md`, v1.0-terkunci,
20 November 2026) and the deviations recorded in `docs/verification/deviation-log.md`.
The plan is a pre-registration document; its design numbers are the pre-rebuild ones.
Post-rebuild values (8 December 2026) are marked as such.

## Locked decisions (plan section 1, K-01 to K-15)

- K-01: add a fourth cohort, AMLSG; primary scenario all TypeAML; ASXL1-mutant
  definition all FINAL_CALL OK; AMLSG used for RUNX1 and either-gene too.
- K-02: pooled design numbers (pre-rebuild): 3 cohorts n=701, E=383; RUNX1-only
  + GSE37642 n=1,118, E=691; 4 cohorts n=2,080, E=1,207.
- K-03: TCGA denominator is subset A (clinical + mutation data), not subset B.
- K-04: Beat AML primary unit is row level (n=356, E=169); subject level
  (n=320, E=148) is a sensitivity.
- K-05: RUNX1 NA in GSE37642 (47 samples) excluded from the RUNX1 comparison,
  never treated as wild-type.
- K-06: 2 GSE37642 samples with both a RUNX1 mutation and a RUNX1-RUNX1T1
  fusion excluded from the primary RUNX1 analysis, reported separately.
- K-07: multiplicity correction Holm over the 3 co-primary tests.
- K-08: primary mutation definition is the as-recorded status per cohort
  (Beat AML consensus: non-empty column = mutant, RUNX1 31 rows); trunc-only
  is sensitivity only.
- K-09: do not put ELN in the same model as RUNX1/ASXL1 (collinearity).
- K-10: mandatory sensitivities S1-S5 + trunc-only + ONCOGENIC-only + AMLSG
  de novo only.
- K-11: framing is pooled validation + combined quantification, not discovery;
  no "independent" claim when multivariable is null; no Asia generalisation;
  double-mutant exploratory only.
- K-12: 161 AMLSG clinical patients without a genetic row excluded because
  their status is UNKNOWN, not wild-type.
- K-13: meta-analysis RUNX1 = 5 cohorts, ASXL1/either = 4 cohorts.
- K-14: deliverables Tables T1-T7 and Figures F1-F4 (F4 = ASXL1 forest
  with/without TCGA).
- K-15: deviation table empty at locking; every later change recorded in
  plan section 12.

## Cohort definitions (plan section 2)

- GSE146173: n=205, 114 deaths. RUNX1/ASXL1 columns present per patient
  (YES/NO). Mutation definition as recorded by the data provider.
- TCGA: subset A = cases with both mutation flags and overall-survival data.
  Pre-rebuild subset A n=140 (100 deaths); post-rebuild subset A n=145
  (102 deaths) after the TET2 rebuild added 5 cases. Cox-effective set =
  subset A minus 11 zero-survival-time cases: pre-rebuild n=129 (90 deaths),
  post-rebuild n=134 (92 deaths). Subset B (clinical file only) n=140
  (87 deaths) is a different set and is not the analysis denominator.
- Beat AML: rows n=356 (169 deaths); subjects n=320 (148 deaths, ANY-ROW
  aggregation). WES file SHA-256 5a5a5eb8f492b1385aebe85c490b9333f65590f09391a7c1951b04dd1dba1680.
- AMLSG: genetic file 3,908 variant rows, 1,412 distinct patients; clinical
  file 1,540 rows, OS complete, 904 deaths. Join key SAMPLE_NAME = PDID.
  Primary mutant definition all FINAL_CALL OK: ASXL1-mut 70, RUNX1-mut 133,
  double-mutant 18, either-gene 185 in the joined set (n=1,379, E=824).
  ONCOGENIC-only is sensitivity only (ASXL1 61, RUNX1 127).
- GSE37642 (GPL96): RUNX1-only cohort, 368 rows; 47 RUNX1-NA excluded (K-05);
  2 RUNX1-mutant + RUNX1-RUNX1T1 fusion excluded from primary (K-06).

## Genotype levels (plan section 3)

Four levels: neither, RUNX1 only, ASXL1 only, double-mutant. Either-gene =
RUNX1 or ASXL1 mutated. Mutation definitions are NOT identical across
cohorts (different panels, with/without matched normal, different VAF
coverage); this is stated as a limitation in the manuscript.

## Analysis (plan sections 4-8)

- Per-cohort univariable Cox (RUNX1, ASXL1, either-gene), then fixed-effect
  inverse-variance pooling (primary) + random-effects as sensitivity.
- Model B: Cox with age + log10 WBC + NPM1 + FLT3-ITD + TP53, time-averaged
  hazard ratios where proportional hazards fails.
- LOCO (leave-one-cohort-out) on the subject-level pooled set.
- Power: Schoenfeld formula, observed prevalences and events, Holm steps
  alpha 0.0167 / 0.025 / 0.05; headline is the middle Holm step (alpha 0.025).

## Deviations after locking (deviation log)

- D-21: the original `g3-cox.py` run errored at the token cap; the
  replacement driver re-ran it from a frozen checkpoint (`provenance/`).
- D-23: Beat AML time handling fixed (days, not months).
- D-28: 11 TCGA cases with os_months = 0 excluded from the Cox-effective set.
- TET2 rebuild (8 December 2026): `01d-cbioportal.py` used entrezGeneId 54739
  for TET2, but 54739 is XAF1 (0 records in this study). Correct TET2 is
  54790 (27 records, 17 samples). The rebuilt mutation file has 156 cases
  (union of 15 genes) vs 151 before; all headline numbers in the manuscript
  are the post-rebuild ones. See `data/processed/tet2-rebuild-20261208/FETCH-LOG.md`.
