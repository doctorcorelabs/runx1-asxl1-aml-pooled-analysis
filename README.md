# RUNX1 and ASXL1 mutations and survival in acute myeloid leukemia: a pooled analysis of five cohorts

Public analysis repository for the Gate 3 manuscript (ICKSH 2027): pooled
survival analysis of RUNX1 and ASXL1 mutations in acute myeloid leukemia
across five cohorts (GSE146173, TCGA, Beat AML, AMLSG, GSE37642).

Authors: [TBD] (the companion manuscript is under preparation; author names
and affiliations are not yet confirmed).

## Research question

Do RUNX1 mutations, ASXL1 mutations, or a mutation in either gene predict
worse overall survival in AML, and does the association survive
leave-one-cohort-out checks, a multivariable model, and stricter mutation
definitions?

## Headline results (post-TET2-rebuild, subject level, fixed effect)

- RUNX1-mutant vs wild-type: HR 1.69 (95% CI 1.46-1.96), Holm-adjusted p = 8.26e-12
- ASXL1-mutant vs wild-type: HR 1.60 (95% CI 1.29-1.99), p = 2.06e-05
- Either-gene vs neither: HR 1.54 (95% CI 1.32-1.79), p = 4.22e-08
- Double-mutant vs neither: HR 2.18
- Leave-one-cohort-out: RUNX1 HR 1.54-1.91, either-gene HR 1.47-1.58
- Pooled set: 2,406 subjects (1,454 deaths) for RUNX1; 2,038 subjects
  (1,178 deaths) for ASXL1/either-gene

## What is in this repository

- `analysis/` - all analysis scripts: the original pooled pipeline, the
  Nov-20 replication, the TET2-rebuild replication that produced the final
  numbers, KM/log-rank recomputes, FLT3 sensitivity, the 2595 comparison,
  the LOCO computation, the cBioPortal fetch, and the TCGA rebuild script.
- `figures/` - the figure render scripts (final version `g3-figs-v6.py`).
- `provenance/` - byte-identical records of the errored original run and
  the drivers that rebuilt it (not run by the pipeline).
- `data/processed/` - frozen inputs and frozen final outputs (every file
  hashed in `data/manifests/frozen-inputs.json`), the final Tables T3-T7
  and power table, and the cBioPortal API responses behind the TET2 rebuild.
- `data/manifests/` - raw-data manifests (AMLSG, Beat AML 2.0, GEO/cBioPortal)
  with SHA-256 values for download verification.
- `data/raw/` - download target for files too large or controlled to ship
  here (git-ignored; fetch with `scripts/download/`).
- `docs/` - the locked analysis plan, the frozen-definitions summary, and
  the verification reports (verification, check-final, deviation log,
  comparison sheet, M375 closure report).
- `reproducibility/` - environment pins, `check_env.py`, and `run-all.sh`.
- `scripts/download/` - downloaders for the AMLSG and Beat AML 2.0 raw files.
- `PACKAGE-README.md` - full inventory (every file, hash, line count),
  the adaptation log, and the exclusion list with reasons.

## Data

Frozen inputs in `data/processed/` include the prepared cohort files, the
small `.rds` objects, the Beat AML WES mutation file (3.6 MB), and the two
large `.rds` objects (`gse146173-prep.rds` 26.9 MB, `tcga-prep.rds` 43.2 MB)
needed to run the stage-2c R scripts end to end.

Not shipped (download on demand, SHA-verified): the AMLSG raw files
(GitHub gerstung-lab/AML-multistage), the Beat AML clinical xlsx and the
281 MB expression matrix (Zenodo 10654808, dbGaP phs001657.v2.p1), the
18.8 MB TCGA TPM matrix, and the DETAILED full-profile cBioPortal JSON
(a redundant copy of the frozen full-profile JSON).

## How to obtain the raw data

```bash
python3 scripts/download/download-amlsg.py     # -> data/raw/amls-g/
python3 scripts/download/download-beataml2.py  # -> data/raw/beataml/
```

## How to run the analysis

From the repo root, with Python 3.13 and R 4.5 installed
(see `reproducibility/requirements.txt`):

```bash
python3 reproducibility/check_env.py          # environment + frozen inputs
bash reproducibility/run-all.sh               # full re-run into out/
python3 reproducibility/check_env.py --verify-rerun
```

`run-all.sh` runs the pipeline in order: stage 2c (R), the original pooled
pipeline, the cBioPortal fetch (live; a failure there does not stop the run
because the frozen files are the input of record), the TET2 rebuild, the
Nov-20 replication, the TET2-rebuild replication, KM/log-rank recomputes,
the FLT3 sensitivity, the 2595 comparison, LOCO, and the final figures.
Re-run outputs land in `out/` and are compared with the frozen outputs by
`check_env.py --verify-rerun` (headline HRs within 0.002, LOCO ranges
within 0.01).

## Expected results

The re-run should reproduce: primer-subjek RUNX1 fe_HR 1.6930, ASXL1 1.6027,
either 1.5366; TCGA-A Cox-effective n=134, 92 deaths; subset A n=145;
LOCO subject RUNX1 HR 1.5448-1.9134, either 1.4659-1.5758. The frozen
outputs in `data/processed/` are the evidence for the manuscript numbers.

## Frozen definitions (summary)

Full text in `docs/definitions-freeze.md` and the locked plan
(`docs/g3-analysis-plan-locked.md`).

- Cohorts: GSE146173 n=205; TCGA subset A n=145 (Cox-effective 134 after
  excluding 11 zero-survival cases); Beat AML rows n=356, subjects n=320;
  AMLSG n=1,379; GSE37642 RUNX1-only, 368 rows.
- Primary mutation definition is the as-recorded status per cohort; AMLSG
  ASXL1-mutant = all FINAL_CALL OK; trunc-only and ONCOGENIC-only are
  sensitivities only.
- Pooling: fixed-effect inverse-variance (primary), random-effects as
  sensitivity; Holm over the 3 co-primary tests.

## Notes on this snapshot

- The TET2 story. The original fetch (`01d-cbioportal.py`) used
  entrezGeneId 54739 for TET2, but 54739 is XAF1, which has 0 mutation
  records in study `laml_tcga_pan_can_atlas_2018`. Correct TET2 is 54790
  (27 records, 17 samples). The rebuild (`analysis/rebuild-tcga-tet2.py`)
  gives a 156-case mutation file vs 151 before; all headline numbers are
  the post-rebuild ones. The original script is kept as-is (bug included)
  with the fix documented in `docs/definitions-freeze.md` and
  `data/processed/tet2-rebuild-20261208/FETCH-LOG.md`.
- The pre-rebuild pipeline (`g3-pool.R`, `g3-cox-repl.py`) is kept because
  the manuscript cites it; its outputs are superseded for the headline
  numbers by the TET2-rebuild replication.
- Path constants in the runtime scripts were adapted from the original
  absolute muse-5 paths to repo-relative paths; the drivers and the
  errored original script in `provenance/` are byte-identical. See
  `PACKAGE-README.md` for the per-file adaptation log.
- A full pipeline re-run from this repo was not executed as part of this
  push (the raw AMLSG/Beat AML files were not present locally); the frozen
  outputs in `data/processed/` are the evidence for the manuscript numbers.
  The LOCO computation was re-run locally from the frozen per-cohort file
  and reproduces the manuscript ranges exactly.

## Data availability and citations

- GEO: GSE146173, GSE37642 (GPL96), GSE6891, GSE71014.
- cBioPortal: study `laml_tcga_pan_can_atlas_2018`, molecular profile
  `laml_tcga_pan_can_atlas_2018_mutations`, sample list
  `laml_tcga_pan_can_atlas_2018_all`, import 2026-10-30.
- Beat AML 2.0 (Tyner et al.): Zenodo record 10654808,
  DOI 10.5281/zenodo.10654808, CC-BY-4.0; dbGaP phs001657.v2.p1.
- AMLSG cohort: GitHub gerstung-lab/AML-multistage.
- The manuscript cites the AMLSG file SHA-256 values in its Methods 2.2.2;
  the same values are in `data/manifests/amlsg-raw-files.json`.

## License

MIT. See `LICENSE`.
