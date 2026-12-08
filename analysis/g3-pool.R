# NOTE (repo adaptation, 2026-12-08): path constants adapted from muse-5
# absolute paths (/data/home/icksh-p1/...) to repo-relative paths.
# Logic unchanged. Original SHA256: b3db539b1ef699d7ecddc482f97df08bd8f41738e4dcfa636927dd2ea6083ed9
# G3-POOL: meta-analisis pooled + model pooled IPD + koreksi Holm
# Topik: RUNX1/ASXL1 vs OS di AML, pooled 5 kohort (RUNX1) / 4 kohort (ASXL1, either-gene)
# Rencana acuan: g3i-analysis-plan.md seksi 3.3, 3.4, 6; putusan koordinator g0-coordinator-decisions.md
#   butir 1 (TCGA subset A), 2 (Beat AML baris primer, subjek sensitivitas), 3 (GSE37642 NA dikeluarkan)
#   dan putusan user U1: AMLSG skenario primer = semua TypeAML + definisi mutan semua FINAL_CALL OK +
#   AMLSG dipakai untuk RUNX1 dan either-gene juga.
# Aturan pra-spesifikasi tambahan yang diputus SEBELUM melihat hasil (dicatat di sini):
#   A1. Meta-analisis PRIMER (T4) memakai estimasi Cox UNIVARIABEL per kohort, sesuai catatan kaki
#       T4 butir 1 (fixed effect atas estimasi univariabel); meta atas Model B dilaporkan
#       berdampingan sebagai pendamping adjusted. Holm atas 3 nilai p primer pooled univariabel
#       (fixed effect, set primer U1: RUNX1 5 kohort, ASXL1/either 4 kohort); Holm atas meta
#       Model B dilaporkan terpisah sebagai pendukung.
#   A2. GSE37642 (K-06 TERKUNCI, D-C0a): 2 sampel mutasi + fusi DIKELUARKAN dari analisis primer
#       RUNX1, sehingga n analisis primer 368, mutan 57, kematian 276 (set pasca-NA sebelum K-06
#       adalah 370/59/277 dan TIDAK dipakai sebagai headline). Sensitivitas S3 mengeluarkan semua
#       pasien fusi-positif (n = 348; 57 mutan vs 291 wild-type).
#   A3. IPD pooled: Model B penuh tidak dapat dipasang sebagai satu model karena WBC/DNMT3A/kompleks
#       hilang struktural di seluruh kohort tertentu; maka IPD-1 = strata kohort + paparan + usia
#       (satu-satunya kovariat Model B yang ada di semua kohort) pada semua kohort; IPD-2 = strata +
#       paparan + usia + NPM1 + FLT3 + TP53 (Model B-common) pada 4 kohort yang memilikinya
#       (GSE146173, TCGA, Beat AML, AMLSG); GSE37642 hanya masuk IPD-1. Meta-analisis Model B
#       per kohort dilaporkan sebagai pendamping adjusted; IPD-2 adalah model pooled adjusted.
#   A4. Waktu semua kohort dalam hari. D-23 DIRATIFIKASI (20 Nov 2026): Beat AML memakai
#       overallSurvival langsung sebagai hari (median de novo 420,5 hari); os_days =
#       overallSurvival x 30,44 sehingga os_days BUKAN hari dan TIDAK PERNAH dipakai untuk
#       Beat AML di skrip ini (dipakai hanya sebagai nama kolom os_days milik GSE37642, yang
#       memang dalam hari: rentang 1-5023, median 316, terverifikasi di muse-5).
#       TCGA: os_months x 30,44. GSE146173: wbc per mikroliter dibagi 1000 menjadi x10^9/L.
#   A5. TCGA kolom FLT3 adalah mutasi FLT3 apapun (bukan ITD spesifik); dipakai sebagai proksi FLT3
#       di Model B TCGA dan dilabeli demikian. GSE146173 kompleks/monosomal = sitogenetika
#       "Complex Cytogenetics" saja (monosomi 5/7 tunggal tidak dihitung sebagai monosomal).
#   A6. Beat AML: kolom RUNX1/ASXL1/TP53 kosong = wild-type (sesuai g3c v2); NPM1/FLT3-ITD NA =
#       benar-benar hilang (complete-case di Model B). Kariotipe kompleks tidak diturunkan dari
#       teks ISCN Beat AML; DNMT3A tidak tersedia di file prep Beat AML.
#   A7. Holm atas 3 nilai p primer pooled dari meta-analisis fixed effect Model B; IPD pendukung
#       memakai Holm yang sama dan dilabeli pendukung.
#   A8. Eksploratori (double-mutant, interaksi): p mentah, tanpa penyesuaian, tanpa bintang.
# HANYA BACA file sumber; tidak menyentuh 02c-survival.R, abstract, gate-day1, file pekerja lain.
# Hindari operator $ di R (pakai [[]]) agar skrip aman ditransfer via base64.

suppressPackageStartupMessages(library(survival))
options(stringsAsFactors = FALSE)

OUTDIR <- "out/g3-pool"
dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)
LOG <- file.path(OUTDIR, "g3-pool.log")
sink(LOG, split = TRUE)

cat("G3-POOL dimulai\n")
cat("R:", as.character(getRversion()), " | survival:", as.character(packageVersion("survival")), "\n")

## ---------- helper ----------
cox_est <- function(dat, exposure, covars, label) {
  # dat: data frame dgn kolom time, event, exposure, dan kovariat; complete-case di dalam coxph
  f <- as.formula(paste("Surv(time, event) ~", paste(c(exposure, covars), collapse = " + ")))
  fit <- coxph(f, data = dat, x = TRUE)
  s <- summary(fit)
  co <- s[["coefficients"]]
  ci <- s[["conf.int"]]
  row <- co[exposure, ]
  cirow <- ci[exposure, ]
  n_used <- fit[["n"]]
  # event dan paparan pada baris yang dipakai model: dari fit[["y"]] (Surv) dan fit[["x"]]
  ev_used <- sum(fit[["y"]][, 2] == 1)
  n_exp <- sum(fit[["x"]][, exposure] == 1)
  ev_exp <- sum(fit[["y"]][fit[["x"]][, exposure] == 1, 2] == 1)
  zph <- tryCatch(cox.zph(fit), error = function(e) NULL)
  zph_global <- if (is.null(zph)) NA_real_ else zph[["table"]]["GLOBAL", "p"]
  zph_exp <- if (is.null(zph)) NA_real_ else zph[["table"]][exposure, "p"]
  data.frame(
    label = label, exposure = exposure, model = if (length(covars) == 0) "univariabel" else paste("ModelB:", paste(covars, collapse = "+")),
    n = n_used, events = ev_used, n_exp = n_exp, events_exp = ev_exp,
    logHR = unname(row["coef"]), SE = unname(row["se(coef)"]),
    HR = unname(cirow["exp(coef)"]), CI_low = unname(cirow["lower .95"]), CI_high = unname(cirow["upper .95"]),
    p = unname(row["Pr(>|z|)"]), zph_global_p = zph_global, zph_exp_p = zph_exp,
    stringsAsFactors = FALSE
  )
}

meta_dl <- function(logHR, SE) {
  # fixed effect inverse variance + DerSimonian-Laird random effects + Q + I2
  k <- length(logHR)
  w <- 1 / SE^2
  fe_log <- sum(w * logHR) / sum(w)
  fe_se <- sqrt(1 / sum(w))
  fe_z <- fe_log / fe_se
  fe_p <- 2 * pnorm(-abs(fe_z))
  Q <- sum(w * (logHR - fe_log)^2)
  df <- k - 1
  p_Q <- pchisq(Q, df, lower.tail = FALSE)
  I2 <- max(0, (Q - df) / Q) * 100
  tau2 <- max(0, (Q - df) / (sum(w) - sum(w^2) / sum(w)))
  wr <- 1 / (SE^2 + tau2)
  re_log <- sum(wr * logHR) / sum(wr)
  re_se <- sqrt(1 / sum(wr))
  re_z <- re_log / re_se
  re_p <- 2 * pnorm(-abs(re_z))
  list(k = k, fe_HR = exp(fe_log), fe_low = exp(fe_log - 1.96 * fe_se), fe_high = exp(fe_log + 1.96 * fe_se),
       fe_p = fe_p, re_HR = exp(re_log), re_low = exp(re_log - 1.96 * re_se), re_high = exp(re_log + 1.96 * re_se),
       re_p = re_p, Q = Q, df = df, p_Q = p_Q, I2 = I2, tau2 = tau2,
       fe_logHR = fe_log, fe_SE = fe_se, re_logHR = re_log, re_SE = re_se)
}

## ---------- 1. GSE146173 ----------
g <- read.csv("data/processed/gse146173-clinical.csv", stringsAsFactors = FALSE)
g <- g[g[["study"]] == "AMLCG-2008", ]
d_gse <- data.frame(
  cohort = "GSE146173",
  time = g[["overall_survival__days_"]],
  event = as.integer(g[["life_status"]] == "dead"),
  runx1 = as.integer(g[["runx1"]] == "YES"),
  asxl1 = as.integer(g[["asxl1"]] == "YES"),
  age = g[["age__years_"]],
  log10wbc = log10(g[["wbc"]] / 1000),
  npm1 = as.integer(g[["npm1"]] == "YES"),
  flt3 = as.integer(g[["flt3_itd"]] == "YES"),
  tp53 = as.integer(g[["tp53"]] == "YES"),
  dnmt3a = as.integer(g[["dnmt3a"]] == "YES"),
  complex = as.integer(g[["cytogenetics"]] == "Complex Cytogenetics"),
  stringsAsFactors = FALSE
)
d_gse[["either"]] <- as.integer(d_gse[["runx1"]] == 1 | d_gse[["asxl1"]] == 1)
d_gse[["double"]] <- as.integer(d_gse[["runx1"]] == 1 & d_gse[["asxl1"]] == 1)
stopifnot(nrow(d_gse) == 205, sum(d_gse[["event"]]) == 114, sum(d_gse[["runx1"]]) == 34,
          sum(d_gse[["asxl1"]]) == 25, sum(d_gse[["double"]]) == 14, sum(d_gse[["either"]]) == 45)
cat("GSE146173 OK: n=205 E=114 RUNX1=34 ASXL1=25 double=14 either=45\n")

## ---------- 2. TCGA subset A ----------
mut <- read.csv("data/processed/tcga-mutations-cbioportal.csv", stringsAsFactors = FALSE)
osf <- read.csv("data/processed/tcga-os.csv", stringsAsFactors = FALSE)
clin <- read.csv("data/processed/tcga-clinical.csv", stringsAsFactors = FALSE)
subA <- merge(mut, osf, by = "case")
subA <- subA[!is.na(subA[["os_months"]]) & !is.na(subA[["os_status"]]), ]
age_map <- clin[, c("case", "age")]
names(age_map) <- c("case", "age_tcga")
subA <- merge(subA, age_map, by = "case", all.x = TRUE)
d_tcga <- data.frame(
  cohort = "TCGA",
  time = subA[["os_months"]] * 30.44,
  event = as.integer(subA[["os_status"]] == "1:DECEASED"),
  runx1 = as.integer(subA[["RUNX1"]] == 1),
  asxl1 = as.integer(subA[["ASXL1"]] == 1),
  age = subA[["age_tcga"]],
  log10wbc = NA_real_,
  npm1 = as.integer(subA[["NPM1"]] == 1),
  flt3 = as.integer(subA[["FLT3"]] == 1),
  tp53 = as.integer(subA[["TP53"]] == 1),
  dnmt3a = as.integer(subA[["DNMT3A"]] == 1),
  complex = NA_integer_,
  stringsAsFactors = FALSE
)
d_tcga[["either"]] <- as.integer(d_tcga[["runx1"]] == 1 | d_tcga[["asxl1"]] == 1)
d_tcga[["double"]] <- as.integer(d_tcga[["runx1"]] == 1 & d_tcga[["asxl1"]] == 1)
stopifnot(nrow(d_tcga) == 140, sum(d_tcga[["event"]]) == 100, sum(d_tcga[["runx1"]]) == 18,
          sum(d_tcga[["asxl1"]]) == 6, sum(d_tcga[["double"]]) == 3, sum(d_tcga[["either"]]) == 21)
cat("TCGA subset A OK: n=140 E=100 RUNX1=18 ASXL1=6 double=3 either=21; dgn usia n=",
    sum(!is.na(d_tcga[["age"]])), "\n")

## ---------- 3. Beat AML baris (primer) ----------
b <- read.csv("data/processed/beataml-prep.csv", stringsAsFactors = FALSE,
             na.strings = "NA", check.names = FALSE)
b <- b[tolower(as.character(b[["isDenovo"]])) %in% c("true", "1") &
       !is.na(b[["overallSurvival"]]) & !is.na(b[["vitalStatus"]]) & b[["vitalStatus"]] != "Unknown", ]
d_beat <- data.frame(
  cohort = "BeatAML",
  time = b[["overallSurvival"]],
  event = as.integer(b[["vitalStatus"]] == "Dead"),
  runx1 = as.integer(!is.na(b[["RUNX1"]]) & b[["RUNX1"]] != ""),
  asxl1 = as.integer(!is.na(b[["ASXL1"]]) & b[["ASXL1"]] != ""),
  age = b[["ageAtDiagnosis"]],
  log10wbc = log10(b[["wbcCount"]]),
  npm1 = ifelse(is.na(b[["NPM1"]]), NA_integer_, as.integer(b[["NPM1"]] == "positive")),
  flt3 = ifelse(is.na(b[["FLT3-ITD"]]), NA_integer_, as.integer(b[["FLT3-ITD"]] == "positive")),
  tp53 = as.integer(!is.na(b[["TP53"]]) & b[["TP53"]] != ""),
  dnmt3a = NA_integer_,
  complex = NA_integer_,
  stringsAsFactors = FALSE
)
d_beat[["either"]] <- as.integer(d_beat[["runx1"]] == 1 | d_beat[["asxl1"]] == 1)
d_beat[["double"]] <- as.integer(d_beat[["runx1"]] == 1 & d_beat[["asxl1"]] == 1)
stopifnot(nrow(d_beat) == 356, sum(d_beat[["event"]]) == 169, sum(d_beat[["runx1"]]) == 31,
          sum(d_beat[["asxl1"]]) == 21, sum(d_beat[["double"]]) == 8, sum(d_beat[["either"]]) == 44)
cat("Beat AML baris OK: n=356 E=169 RUNX1=31 ASXL1=21 double=8 either=44\n")

## ---------- 4. GSE37642 (RUNX1 saja) ----------
h <- read.csv("data/processed/gse37642-gpl96-clinical.csv", stringsAsFactors = FALSE)
h <- h[!is.na(h[["os_days"]]) & !is.na(h[["os_status"]]) & h[["os_status"]] != "NA", ]
stopifnot(nrow(h) == 417, sum(h[["os_status"]] == "dead") == 308)
h_known <- h[!is.na(h[["runx1_mut"]]), ]
d_gse37642 <- data.frame(
  cohort = "GSE37642",
  time = h_known[["os_days"]],
  event = as.integer(h_known[["os_status"]] == "dead"),
  runx1 = as.integer(h_known[["runx1_mut"]] == "Yes"),
  asxl1 = NA_integer_,
  age = h_known[["age"]],
  log10wbc = NA_real_,
  npm1 = NA_integer_,
  flt3 = NA_integer_,
  tp53 = NA_integer_,
  dnmt3a = NA_integer_,
  complex = NA_integer_,
  fusion = as.integer(h_known[["runx1t1_fus"]] == "Yes"),
  stringsAsFactors = FALSE
)
d_gse37642[["either"]] <- NA_integer_
d_gse37642[["double"]] <- NA_integer_
stopifnot(nrow(d_gse37642) == 370, sum(d_gse37642[["event"]]) == 277, sum(d_gse37642[["runx1"]]) == 59)
# K-06 TERKUNCI (D-C0a, temuan audit S5): keluarkan 2 sampel mutasi + fusi dari analisis primer
d_gse37642 <- d_gse37642[!(d_gse37642[["runx1"]] == 1 & d_gse37642[["fusion"]] == 1), ]
stopifnot(nrow(d_gse37642) == 368, sum(d_gse37642[["event"]]) == 276, sum(d_gse37642[["runx1"]]) == 57,
          sum(d_gse37642[["event"]][d_gse37642[["runx1"]] == 1]) == 56)
cat("GSE37642 OK: OS-lengkap n=417 E=308; status RUNX1 diketahui n=370 E=277; PRIMER K-06 n=368 E=276 RUNX1-mut=57 (56 kematian); fusi-positif tersisa 20\n")

## ---------- 5. AMLSG (semua TypeAML, FINAL_CALL OK) ----------
load("data/raw/amls-g/AMLSG_Clinical_Anon.RData")
cd <- clinicalData
gen <- read.delim("data/raw/amls-g/AMLSG_Genetic.txt", stringsAsFactors = FALSE)
gen_ok <- gen[gen[["FINAL_CALL"]] == "OK", ]
flag_gene <- function(gene) {
  pats <- unique(gen_ok[gen_ok[["GENE"]] == gene, "SAMPLE_NAME"])
  out <- as.integer(cd[["PDID"]] %in% pats)
  out
}
d_amls <- data.frame(
  cohort = "AMLSG",
  time = cd[["OS"]],
  event = as.integer(cd[["Status"]] == 1),
  runx1 = flag_gene("RUNX1"),
  asxl1 = flag_gene("ASXL1"),
  age = cd[["AOD"]],
  log10wbc = log10(cd[["wbc"]]),
  npm1 = as.integer(cd[["NPM1"]] == 1),
  flt3 = as.integer(cd[["FLT3_ITD"]] == 1),
  tp53 = flag_gene("TP53"),
  dnmt3a = flag_gene("DNMT3A"),
  complex = as.integer(cd[["complex"]] == 1),
  stringsAsFactors = FALSE
)
# hanya pasien dgn status genetik diketahui: ada di file genetik (SAMPLE_NAME manapun)
d_amls <- d_amls[cd[["PDID"]] %in% unique(gen[["SAMPLE_NAME"]]), ]
d_amls[["either"]] <- as.integer(d_amls[["runx1"]] == 1 | d_amls[["asxl1"]] == 1)
d_amls[["double"]] <- as.integer(d_amls[["runx1"]] == 1 & d_amls[["asxl1"]] == 1)
stopifnot(nrow(d_amls) == 1379, sum(d_amls[["event"]]) == 824, sum(d_amls[["runx1"]]) == 133,
          sum(d_amls[["asxl1"]]) == 70, sum(d_amls[["double"]]) == 18, sum(d_amls[["either"]]) == 185)
cat("AMLSG OK: irisan n=1379 E=824 RUNX1=133 ASXL1=70 double=18 either=185\n")
cat("AMLSG kematian ASXL1-mut:", sum(d_amls[["event"]][d_amls[["asxl1"]] == 1]),
    " RUNX1-mut:", sum(d_amls[["event"]][d_amls[["runx1"]] == 1]), "\n")

## ---------- definisi Model B per kohort ----------
cov_gse <- c("age", "log10wbc", "npm1", "flt3", "tp53", "dnmt3a", "complex")
cov_tcga <- c("age", "npm1", "flt3", "tp53", "dnmt3a")
cov_beat <- c("age", "log10wbc", "npm1", "flt3", "tp53")
cov_gse37642 <- c("age")
cov_amls <- c("age", "log10wbc", "npm1", "flt3", "tp53", "dnmt3a", "complex")

## ---------- Cox per kohort ----------
res_list <- list()
add_res <- function(dat, exposure, covars, label) {
  r1 <- cox_est(dat, exposure, character(0), label)
  res_list[[length(res_list) + 1]] <<- r1
  if (length(covars) > 0) {
    r2 <- cox_est(dat, exposure, covars, label)
    res_list[[length(res_list) + 1]] <<- r2
  }
}
for (ex in c("runx1", "asxl1", "either")) {
  add_res(d_gse, ex, cov_gse, "GSE146173")
  add_res(d_tcga, ex, cov_tcga, "TCGA")
  add_res(d_beat, ex, cov_beat, "BeatAML")
  add_res(d_amls, ex, cov_amls, "AMLSG")
}
add_res(d_gse37642, "runx1", cov_gse37642, "GSE37642")
percohort <- do.call(rbind, res_list)
write.csv(percohort, file.path(OUTDIR, "g3-percohort.csv"), row.names = FALSE)
cat("\n=== Cox per kohort selesai ===\n")
print(percohort[, c("label", "exposure", "model", "n", "events", "n_exp", "events_exp", "HR", "CI_low", "CI_high", "p")])

## ---------- meta-analisis primer (Model B) + pendukung (univariabel) ----------
meta_one <- function(exposure, model_type, cohorts_runx1 = c("GSE146173", "TCGA", "BeatAML", "AMLSG", "GSE37642"),
                     cohorts_other = c("GSE146173", "TCGA", "BeatAML", "AMLSG")) {
  sub <- percohort[percohort[["exposure"]] == exposure, ]
  if (model_type == "ModelB") {
    sub <- sub[grepl("^ModelB", sub[["model"]]), ]
  } else {
    sub <- sub[sub[["model"]] == "univariabel", ]
  }
  cohorts <- if (exposure == "runx1") cohorts_runx1 else cohorts_other
  sub <- sub[sub[["label"]] %in% cohorts, ]
  sub <- sub[match(cohorts, sub[["label"]]), ]
  stopifnot(nrow(sub) == length(cohorts), all(!is.na(sub[["logHR"]])))
  m <- meta_dl(sub[["logHR"]], sub[["SE"]])
  data.frame(
    exposure = exposure, model_type = model_type, k = m$k,
    n_pooled = sum(sub[["n"]]), events_pooled = sum(sub[["events"]]),
    fe_HR = m$fe_HR, fe_low = m$fe_low, fe_high = m$fe_high, fe_p = m$fe_p,
    re_HR = m$re_HR, re_low = m$re_low, re_high = m$re_high, re_p = m$re_p,
    Q = m$Q, df = m$df, p_Q = m$p_Q, I2 = m$I2, tau2 = m$tau2,
    stringsAsFactors = FALSE
  )
}
meta_rows <- list()
for (ex in c("runx1", "asxl1", "either")) {
  meta_rows[[length(meta_rows) + 1]] <- meta_one(ex, "univariabel")
  meta_rows[[length(meta_rows) + 1]] <- meta_one(ex, "ModelB")
}
meta_all <- do.call(rbind, meta_rows)
# Holm PRIMER atas 3 p fixed effect univariabel (set primer U1: RUNX1 5 kohort, ASXL1/either 4 kohort)
prim <- meta_all[meta_all[["model_type"]] == "univariabel", ]
prim <- prim[match(c("runx1", "asxl1", "either"), prim[["exposure"]]), ]
holm_p <- p.adjust(prim[["fe_p"]], method = "holm")
holm_re <- p.adjust(prim[["re_p"]], method = "holm")
# Holm PENDUKUNG atas 3 p fixed effect Model B (dilabeli pendukung, bukan sumber p primer)
prim_mb <- meta_all[meta_all[["model_type"]] == "ModelB", ]
prim_mb <- prim_mb[match(c("runx1", "asxl1", "either"), prim_mb[["exposure"]]), ]
holm_mb_p <- p.adjust(prim_mb[["fe_p"]], method = "holm")
holm_mb_re <- p.adjust(prim_mb[["re_p"]], method = "holm")
meta_all[["fe_p_holm"]] <- NA_real_
meta_all[["re_p_holm"]] <- NA_real_
rows_prim <- which(meta_all[["model_type"]] == "univariabel")
meta_all[rows_prim, "fe_p_holm"] <- holm_p
meta_all[rows_prim, "re_p_holm"] <- holm_re
rows_mb <- which(meta_all[["model_type"]] == "ModelB")
meta_all[rows_mb, "fe_p_holm"] <- holm_mb_p
meta_all[rows_mb, "re_p_holm"] <- holm_mb_re
meta_all[["holm_status"]] <- ifelse(meta_all[["model_type"]] == "univariabel", "PRIMER", "PENDUKUNG")
write.csv(meta_all, file.path(OUTDIR, "g3-meta-all.csv"), row.names = FALSE)
cat("\n=== Meta-analisis ===\n")
print(meta_all)

## ---------- sensitivitas ----------
# S3: GSE37642 tanpa fusi (RUNX1)
d_gse37642_s3 <- d_gse37642[d_gse37642[["fusion"]] == 0, ]
stopifnot(nrow(d_gse37642_s3) == 348, sum(d_gse37642_s3[["event"]]) == 266,
          sum(d_gse37642_s3[["runx1"]]) == 57)
s3_uni <- cox_est(d_gse37642_s3, "runx1", character(0), "GSE37642-S3")
s3_mb <- cox_est(d_gse37642_s3, "runx1", cov_gse37642, "GSE37642-S3")
cat("\nS3 GSE37642 tanpa fusi: n=", nrow(d_gse37642_s3), " E=", sum(d_gse37642_s3[["event"]]),
    " mut=", sum(d_gse37642_s3[["runx1"]]), "\n")
print(rbind(s3_uni, s3_mb))
# meta RUNX1 Model B dgn S3
sub_r <- percohort[percohort[["exposure"]] == "runx1" & grepl("^ModelB", percohort[["model"]]) &
                   percohort[["label"]] != "GSE37642", ]
sub_r <- rbind(sub_r, s3_mb[, names(sub_r)])
m_s3 <- meta_dl(sub_r[["logHR"]], sub_r[["SE"]])
cat("Meta RUNX1 ModelB S3: fe_HR=", m_s3$fe_HR, " fe_p=", m_s3$fe_p, " re_HR=", m_s3$re_HR,
    " Q=", m_s3$Q, " I2=", m_s3$I2, "\n")

# Beat AML level subjek (univariabel saja; file subjek tanpa kovariat)
f_subj <- "data/processed/g3c-beataml-subset-subjects.csv"
stopifnot(file.exists(f_subj))
s <- read.csv(f_subj, stringsAsFactors = FALSE, na.strings = "NA", check.names = FALSE)
d_beat_subj <- data.frame(
  cohort = "BeatAML-subjek",
  time = s[["overallSurvival"]],
  event = as.integer(s[["os_event"]] == 1),
  runx1 = as.integer(s[["cons_r"]] == 1),
  asxl1 = as.integer(s[["cons_a"]] == 1),
  stringsAsFactors = FALSE
)
d_beat_subj[["either"]] <- as.integer(d_beat_subj[["runx1"]] == 1 | d_beat_subj[["asxl1"]] == 1)
stopifnot(nrow(d_beat_subj) == 320, sum(d_beat_subj[["event"]]) == 148,
          sum(d_beat_subj[["runx1"]]) == 26, sum(d_beat_subj[["asxl1"]]) == 20)
cat("Beat AML subjek OK: n=320 E=148 RUNX1=26 ASXL1=20 either=39\n")
subj_rows <- list()
for (ex in c("runx1", "asxl1", "either")) {
  subj_rows[[length(subj_rows) + 1]] <- cox_est(d_beat_subj, ex, character(0), "BeatAML-subjek")
}
subj_df <- do.call(rbind, subj_rows)
print(subj_df[, c("exposure", "n", "events", "HR", "CI_low", "CI_high", "p")])
# meta univariabel dgn Beat subjek menggantikan baris
meta_subj_rows <- list()
for (ex in c("runx1", "asxl1", "either")) {
  sub <- percohort[percohort[["exposure"]] == ex & percohort[["model"]] == "univariabel", ]
  cohorts <- if (ex == "runx1") c("GSE146173", "TCGA", "BeatAML", "AMLSG", "GSE37642") else c("GSE146173", "TCGA", "BeatAML", "AMLSG")
  sub <- sub[sub[["label"]] %in% cohorts, ]
  sub <- sub[sub[["label"]] != "BeatAML", ]
  sub <- rbind(sub, subj_df[subj_df[["exposure"]] == ex, names(sub)])
  m <- meta_dl(sub[["logHR"]], sub[["SE"]])
  meta_subj_rows[[length(meta_subj_rows) + 1]] <- data.frame(
    exposure = ex, k = m$k, fe_HR = m$fe_HR, fe_low = m$fe_low, fe_high = m$fe_high, fe_p = m$fe_p,
    re_HR = m$re_HR, re_low = m$re_low, re_high = m$re_high, re_p = m$re_p,
    Q = m$Q, df = m$df, p_Q = m$p_Q, I2 = m$I2, stringsAsFactors = FALSE)
}
meta_subj <- do.call(rbind, meta_subj_rows)
write.csv(meta_subj, file.path(OUTDIR, "g3-meta-subject-sens.csv"), row.names = FALSE)
cat("Meta univariabel dgn Beat AML level subjek:\n")
print(meta_subj)

# AMLSG definisi ketat ONCOGENIC-only (paparan saja ketat; kovariat TP53/DNMT3A tetap primer)
flag_gene_strict <- function(gene) {
  pats <- unique(gen_ok[gen_ok[["GENE"]] == gene & gen_ok[["Result"]] == "ONCOGENIC", "SAMPLE_NAME"])
  as.integer(cd[["PDID"]] %in% pats)
}
d_amls_strict <- d_amls
d_amls_strict[["runx1"]] <- flag_gene_strict("RUNX1")[cd[["PDID"]] %in% unique(gen[["SAMPLE_NAME"]])]
d_amls_strict[["asxl1"]] <- flag_gene_strict("ASXL1")[cd[["PDID"]] %in% unique(gen[["SAMPLE_NAME"]])]
d_amls_strict[["either"]] <- as.integer(d_amls_strict[["runx1"]] == 1 | d_amls_strict[["asxl1"]] == 1)
d_amls_strict[["double"]] <- as.integer(d_amls_strict[["runx1"]] == 1 & d_amls_strict[["asxl1"]] == 1)
cat("AMLSG ketat: RUNX1=", sum(d_amls_strict[["runx1"]]), " ASXL1=", sum(d_amls_strict[["asxl1"]]),
    " either=", sum(d_amls_strict[["either"]]), " double=", sum(d_amls_strict[["double"]]), "\n")
strict_rows <- list()
for (ex in c("runx1", "asxl1", "either")) {
  strict_rows[[length(strict_rows) + 1]] <- cox_est(d_amls_strict, ex, character(0), "AMLSG-ketat")
  strict_rows[[length(strict_rows) + 1]] <- cox_est(d_amls_strict, ex, cov_amls, "AMLSG-ketat")
}
strict_df <- do.call(rbind, strict_rows)
write.csv(strict_df, file.path(OUTDIR, "g3-amls-strict.csv"), row.names = FALSE)
meta_strict_rows <- list()
for (ex in c("runx1", "asxl1", "either")) {
  sub <- percohort[percohort[["exposure"]] == ex & grepl("^ModelB", percohort[["model"]]), ]
  cohorts <- if (ex == "runx1") c("GSE146173", "TCGA", "BeatAML", "AMLSG", "GSE37642") else c("GSE146173", "TCGA", "BeatAML", "AMLSG")
  sub <- sub[sub[["label"]] %in% cohorts, ]
  sub <- sub[sub[["label"]] != "AMLSG", ]
  st <- strict_df[strict_df[["exposure"]] == ex & grepl("^ModelB", strict_df[["model"]]), names(sub)]
  sub <- rbind(sub, st)
  m <- meta_dl(sub[["logHR"]], sub[["SE"]])
  meta_strict_rows[[length(meta_strict_rows) + 1]] <- data.frame(
    exposure = ex, k = m$k, fe_HR = m$fe_HR, fe_low = m$fe_low, fe_high = m$fe_high, fe_p = m$fe_p,
    re_HR = m$re_HR, re_low = m$re_low, re_high = m$re_high, re_p = m$re_p,
    Q = m$Q, df = m$df, p_Q = m$p_Q, I2 = m$I2, stringsAsFactors = FALSE)
}
meta_strict <- do.call(rbind, meta_strict_rows)
write.csv(meta_strict, file.path(OUTDIR, "g3-meta-strict-sens.csv"), row.names = FALSE)
cat("Meta ModelB dgn AMLSG definisi ketat ONCOGENIC-only:\n")
print(meta_strict)

## ---------- IPD pooled ----------
pool4 <- rbind(d_gse[, c("cohort", "time", "event", "runx1", "asxl1", "either", "double", "age", "log10wbc", "npm1", "flt3", "tp53", "dnmt3a", "complex")],
               d_tcga[, c("cohort", "time", "event", "runx1", "asxl1", "either", "double", "age", "log10wbc", "npm1", "flt3", "tp53", "dnmt3a", "complex")],
               d_beat[, c("cohort", "time", "event", "runx1", "asxl1", "either", "double", "age", "log10wbc", "npm1", "flt3", "tp53", "dnmt3a", "complex")],
               d_amls[, c("cohort", "time", "event", "runx1", "asxl1", "either", "double", "age", "log10wbc", "npm1", "flt3", "tp53", "dnmt3a", "complex")])
g5 <- d_gse37642[, c("cohort", "time", "event", "runx1", "age")]
g5[["asxl1"]] <- NA_integer_; g5[["either"]] <- NA_integer_; g5[["double"]] <- NA_integer_
g5[["log10wbc"]] <- NA_real_; g5[["npm1"]] <- NA_integer_; g5[["flt3"]] <- NA_integer_
g5[["tp53"]] <- NA_integer_; g5[["dnmt3a"]] <- NA_integer_; g5[["complex"]] <- NA_integer_
g5 <- g5[, names(pool4)]
pool5 <- rbind(pool4, g5)
cat("\nIPD pooled: 4 kohort n=", nrow(pool4), " E=", sum(pool4[["event"]]),
    "; 5 kohort (RUNX1) n=", nrow(pool5), " E=", sum(pool5[["event"]]), "\n")

ipd_fit <- function(dat, exposure, covars, label) {
  f <- as.formula(paste("Surv(time, event) ~", exposure, "+ strata(cohort)",
                        if (length(covars) > 0) paste("+", paste(covars, collapse = " + ")) else ""))
  fit <- coxph(f, data = dat, x = TRUE)
  s <- summary(fit)
  co <- s[["coefficients"]]
  ci <- s[["conf.int"]]
  row <- co[exposure, ]
  cirow <- ci[exposure, ]
  mf <- fit[["y"]]
  zph <- tryCatch(cox.zph(fit), error = function(e) NULL)
  zph_global <- if (is.null(zph)) NA_real_ else zph[["table"]]["GLOBAL", "p"]
  data.frame(
    label = label, exposure = exposure,
    model = if (length(covars) == 0) "IPD-univariabel-strata" else paste("IPD-strata+", paste(covars, collapse = "+")),
    n = fit[["n"]], events = sum(fit[["y"]][, 2] == 1),
    n_exp = sum(fit[["x"]][, exposure] == 1), events_exp = sum(fit[["y"]][fit[["x"]][, exposure] == 1, 2] == 1),
    logHR = unname(row["coef"]), SE = unname(row["se(coef)"]),
    HR = unname(cirow["exp(coef)"]), CI_low = unname(cirow["lower .95"]), CI_high = unname(cirow["upper .95"]),
    p = unname(row["Pr(>|z|)"]), zph_global_p = zph_global,
    stringsAsFactors = FALSE
  )
}
ipd_rows <- list()
for (ex in c("runx1", "asxl1", "either")) {
  dat5 <- if (ex == "runx1") pool5 else pool4
  ipd_rows[[length(ipd_rows) + 1]] <- ipd_fit(dat5, ex, character(0), "IPD-0")
  ipd_rows[[length(ipd_rows) + 1]] <- ipd_fit(dat5, ex, c("age"), "IPD-1")
  ipd_rows[[length(ipd_rows) + 1]] <- ipd_fit(pool4, ex, c("age", "npm1", "flt3", "tp53"), "IPD-2")
}
ipd_df <- do.call(rbind, ipd_rows)
# Holm pendukung atas p IPD-1 (usia) dan IPD-2 (Model B-common), per model
for (mdl in c("IPD-1", "IPD-2")) {
  sel <- ipd_df[["label"]] == mdl
  ipd_df[sel, "p_holm"] <- p.adjust(ipd_df[sel, "p"], method = "holm")
}
ipd_df[["p_holm"]][is.na(ipd_df[["p_holm"]])] <- NA_real_
write.csv(ipd_df, file.path(OUTDIR, "g3-ipd.csv"), row.names = FALSE)
cat("\n=== IPD pooled ===\n")
print(ipd_df)

## ---------- eksploratori ----------
# double vs referensi (tidak ada keduanya) dan vs sisanya; interaksi RUNX1 x ASXL1
pool4[["geno4"]] <- factor(ifelse(pool4[["double"]] == 1, "double",
                           ifelse(pool4[["runx1"]] == 1, "RUNX1 saja",
                           ifelse(pool4[["asxl1"]] == 1, "ASXL1 saja", "tidak ada keduanya"))),
                           levels = c("tidak ada keduanya", "RUNX1 saja", "ASXL1 saja", "double"))
pool4[["double_vs_rest"]] <- as.integer(pool4[["double"]] == 1)
d_ref <- pool4[pool4[["double"]] == 1 | (pool4[["runx1"]] == 0 & pool4[["asxl1"]] == 0), ]
expl_rows <- list()
# double vs referensi, univariabel strata + usia
f1 <- coxph(Surv(time, event) ~ double + strata(cohort), data = d_ref)
s1 <- summary(f1)
expl_rows[[1]] <- data.frame(perbandingan = "double vs tidak ada keduanya", model = "IPD strata univariabel",
  n = f1[["n"]], events = sum(f1[["y"]][, 2] == 1),
  HR = unname(s1[["conf.int"]]["double", "exp(coef)"]),
  CI_low = unname(s1[["conf.int"]]["double", "lower .95"]),
  CI_high = unname(s1[["conf.int"]]["double", "upper .95"]),
  p_mentah = unname(s1[["coefficients"]]["double", "Pr(>|z|)"]), stringsAsFactors = FALSE)
f1a <- coxph(Surv(time, event) ~ double + age + strata(cohort), data = d_ref)
s1a <- summary(f1a)
expl_rows[[2]] <- data.frame(perbandingan = "double vs tidak ada keduanya", model = "IPD strata + usia",
  n = f1a[["n"]], events = sum(f1a[["y"]][, 2] == 1),
  HR = unname(s1a[["conf.int"]]["double", "exp(coef)"]),
  CI_low = unname(s1a[["conf.int"]]["double", "lower .95"]),
  CI_high = unname(s1a[["conf.int"]]["double", "upper .95"]),
  p_mentah = unname(s1a[["coefficients"]]["double", "Pr(>|z|)"]), stringsAsFactors = FALSE)
# double vs sisanya
f2 <- coxph(Surv(time, event) ~ double_vs_rest + strata(cohort), data = pool4)
s2 <- summary(f2)
expl_rows[[3]] <- data.frame(perbandingan = "double vs semua sisanya", model = "IPD strata univariabel",
  n = f2[["n"]], events = sum(f2[["y"]][, 2] == 1),
  HR = unname(s2[["conf.int"]]["double_vs_rest", "exp(coef)"]),
  CI_low = unname(s2[["conf.int"]]["double_vs_rest", "lower .95"]),
  CI_high = unname(s2[["conf.int"]]["double_vs_rest", "upper .95"]),
  p_mentah = unname(s2[["coefficients"]]["double_vs_rest", "Pr(>|z|)"]), stringsAsFactors = FALSE)
f2a <- coxph(Surv(time, event) ~ double_vs_rest + age + strata(cohort), data = pool4)
s2a <- summary(f2a)
expl_rows[[4]] <- data.frame(perbandingan = "double vs semua sisanya", model = "IPD strata + usia",
  n = f2a[["n"]], events = sum(f2a[["y"]][, 2] == 1),
  HR = unname(s2a[["conf.int"]]["double_vs_rest", "exp(coef)"]),
  CI_low = unname(s2a[["conf.int"]]["double_vs_rest", "lower .95"]),
  CI_high = unname(s2a[["conf.int"]]["double_vs_rest", "upper .95"]),
  p_mentah = unname(s2a[["coefficients"]]["double_vs_rest", "Pr(>|z|)"]), stringsAsFactors = FALSE)
# interaksi RUNX1 x ASXL1 (strata, univariabel + usia)
f3 <- coxph(Surv(time, event) ~ runx1 * asxl1 + strata(cohort), data = pool4)
s3 <- summary(f3)
expl_rows[[5]] <- data.frame(perbandingan = "interaksi RUNX1 x ASXL1", model = "IPD strata univariabel",
  n = f3[["n"]], events = sum(f3[["y"]][, 2] == 1),
  HR = unname(s3[["conf.int"]]["runx1:asxl1", "exp(coef)"]),
  CI_low = unname(s3[["conf.int"]]["runx1:asxl1", "lower .95"]),
  CI_high = unname(s3[["conf.int"]]["runx1:asxl1", "upper .95"]),
  p_mentah = unname(s3[["coefficients"]]["runx1:asxl1", "Pr(>|z|)"]), stringsAsFactors = FALSE)
f3a <- coxph(Surv(time, event) ~ runx1 * asxl1 + age + strata(cohort), data = pool4)
s3a <- summary(f3a)
expl_rows[[6]] <- data.frame(perbandingan = "interaksi RUNX1 x ASXL1", model = "IPD strata + usia",
  n = f3a[["n"]], events = sum(f3a[["y"]][, 2] == 1),
  HR = unname(s3a[["conf.int"]]["runx1:asxl1", "exp(coef)"]),
  CI_low = unname(s3a[["conf.int"]]["runx1:asxl1", "lower .95"]),
  CI_high = unname(s3a[["conf.int"]]["runx1:asxl1", "upper .95"]),
  p_mentah = unname(s3a[["coefficients"]]["runx1:asxl1", "Pr(>|z|)"]), stringsAsFactors = FALSE)
expl_df <- do.call(rbind, expl_rows)
cat("\n=== Eksploratori ===\n")
print(expl_df)

## ---------- median OS per genotipe (pooled deskriptif + per kohort) ----------
km_pool <- survfit(Surv(time, event) ~ geno4, data = pool4)
tab <- summary(km_pool)[["table"]]
km_rows <- data.frame(
  kohort = "Pooled-4",
  genotipe = rownames(tab),
  n = tab[, "records"], events = tab[, "events"],
  median_OS_hari = tab[, "median"],
  CI_low_hari = tab[, "0.95LCL"], CI_high_hari = tab[, "0.95UCL"],
  stringsAsFactors = FALSE
)
rownames(km_rows) <- NULL
# either vs tidak ada keduanya, pooled
pool4[["either_lab"]] <- ifelse(pool4[["either"]] == 1, "either-gene", "tidak ada keduanya")
km_e <- survfit(Surv(time, event) ~ either_lab, data = pool4)
tab_e <- summary(km_e)[["table"]]
km_rows <- rbind(km_rows, data.frame(
  kohort = "Pooled-4", genotipe = rownames(tab_e),
  n = tab_e[, "records"], events = tab_e[, "events"],
  median_OS_hari = tab_e[, "median"],
  CI_low_hari = tab_e[, "0.95LCL"], CI_high_hari = tab_e[, "0.95UCL"],
  stringsAsFactors = FALSE
))
# per kohort, 4 level
for (co in c("GSE146173", "TCGA", "BeatAML", "AMLSG")) {
  dd <- pool4[pool4[["cohort"]] == co, ]
  km_c <- survfit(Surv(time, event) ~ geno4, data = dd)
  tab_c <- summary(km_c)[["table"]]
  km_rows <- rbind(km_rows, data.frame(
    kohort = co, genotipe = rownames(tab_c),
    n = tab_c[, "records"], events = tab_c[, "events"],
    median_OS_hari = tab_c[, "median"],
    CI_low_hari = tab_c[, "0.95LCL"], CI_high_hari = tab_c[, "0.95UCL"],
    stringsAsFactors = FALSE
  ))
}
km_rows[["median_OS_bulan"]] <- km_rows[["median_OS_hari"]] / 30.44
km_rows[["CI_low_bulan"]] <- km_rows[["CI_low_hari"]] / 30.44
km_rows[["CI_high_bulan"]] <- km_rows[["CI_high_hari"]] / 30.44
write.csv(km_rows, file.path(OUTDIR, "g3-km-medians.csv"), row.names = FALSE)
cat("\n=== Median OS ===\n")
print(km_rows)

## ---------- gabung eksploratori + median ke T7 ----------
expl_out <- expl_df
expl_out[["catatan"]] <- "EKSPLORATORI: p mentah tanpa penyesuaian, tanpa klaim signifikansi"
write.csv(expl_out, file.path(OUTDIR, "g3-exploratory.csv"), row.names = FALSE)

## ---------- T4 final (primer = univariabel, set U1; Model B sebagai pendamping) ----------
t4 <- meta_all[, c("exposure", "model_type", "holm_status", "k", "n_pooled", "events_pooled",
                 "fe_HR", "fe_low", "fe_high", "fe_p", "fe_p_holm",
                 "re_HR", "re_low", "re_high", "re_p", "re_p_holm",
                 "Q", "df", "p_Q", "I2", "tau2")]
t4 <- t4[order(match(t4[["exposure"]], c("runx1", "asxl1", "either")),
               match(t4[["model_type"]], c("univariabel", "ModelB"))), ]
write.csv(t4, file.path(OUTDIR, "g3-meta-pooled-T4.csv"), row.names = FALSE)
cat("\n=== T4 (primer univariabel + pendamping Model B) ===\n")
print(t4)

cat("\nG3-POOL SELESAI\n")
sink()
