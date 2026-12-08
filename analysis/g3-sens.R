# NOTE (repo adaptation, 2026-12-08): path constants adapted from muse-5
# absolute paths (/data/home/icksh-p1/...) to repo-relative paths.
# Logic unchanged. Original SHA256: 5dee08a3723a3e04e6dc91d93ed52b1125d3469a74033111920a07c913e14575
# g3-sens.R - Analisis sensitivitas Gate 3 (RUNX1/ASXL1 pooled AML), minggu 2 ICKSH 2027
# Pekerja: G3-SENS.
# Plan terkunci: ~/workspace/icksh-2027/week2/plans/g3-analysis-plan-locked.md seksi 8 (S1-S9).
# Penomoran tambahan (di luar plan, dicatat eksplisit di laporan):
#   S10 = 2 sampel dual GSE37642 dihitung sebagai mutan (K-06, koordinator-decisions D-C0a/K-06).
#   S11 = anotasi konsensus Beat AML RUNX1 (loss) dihitung wild-type (D-C2).
#   S12 = hanya terapi intensif (kondisional; skrip ini hanya mendiagnosis ketersediaan data).
# Primer: meta-analisis fixed effect (inverse variance) atas Cox univariabel per kohort;
#   pendukung: Cox IPD dengan strata kohort. Sensitivitas TANPA koreksi multipel tambahan.
# Semua angka berasal dari file di muse-5; tidak ada angka karangan.
suppressMessages(library(survival))

BASE <- "."
PROC <- file.path(BASE, "data/processed")
GATE <- "data/processed"
OUTD <- "out/g3-sens"
dir.create(OUTD, showWarnings = FALSE, recursive = TRUE)

## ---------------- util ----------------
mut_flag <- function(x) { as.integer(!is.na(x) & x != "") }

cox1 <- function(time, event, x) {
  x <- suppressWarnings(as.numeric(x))
  ok <- !is.na(time) & !is.na(event) & !is.na(x) & time > 0
  time <- time[ok]; event <- event[ok]; x <- x[ok]
  n <- length(time); E <- sum(event == 1)
  n1 <- sum(x == 1); E1 <- sum(event[x == 1] == 1)
  out <- list(n = n, E = E, n_mut = n1, E_mut = E1,
              logHR = NA_real_, se = NA_real_, HR = NA_real_,
              lo = NA_real_, hi = NA_real_, p = NA_real_)
  if (n1 == 0 || n1 == n || E1 == 0 || E1 == E) return(out)
  fit <- tryCatch(suppressWarnings(coxph(Surv(time, event) ~ x)),
                  error = function(e) NULL)
  if (is.null(fit)) return(out)
  cf <- tryCatch(summary(fit)[["coefficients"]], error = function(e) NULL)
  if (is.null(cf)) return(out)
  b <- cf[1, "coef"]; s <- cf[1, "se(coef)"]; p <- cf[1, "Pr(>|z|)"]
  if (!all(is.finite(c(b, s, p)))) return(out)
  out[["logHR"]] <- b; out[["se"]] <- s; out[["HR"]] <- exp(b)
  out[["lo"]] <- exp(b - 1.96 * s); out[["hi"]] <- exp(b + 1.96 * s)
  out[["p"]] <- p
  out
}

meta_pool <- function(loghr, se) {
  ok <- !is.na(loghr) & !is.na(se) & se > 0
  loghr <- loghr[ok]; se <- se[ok]; k <- length(loghr)
  res <- list(k = k, HR_FE = NA_real_, lo_FE = NA_real_, hi_FE = NA_real_, p_FE = NA_real_,
              HR_RE = NA_real_, lo_RE = NA_real_, hi_RE = NA_real_, p_RE = NA_real_,
              Q = NA_real_, df_Q = NA_real_, p_Q = NA_real_, I2 = NA_real_)
  if (k == 0) return(res)
  if (k == 1) {
    res[["HR_FE"]] <- exp(loghr[1]); res[["lo_FE"]] <- exp(loghr[1] - 1.96 * se[1])
    res[["hi_FE"]] <- exp(loghr[1] + 1.96 * se[1])
    res[["p_FE"]] <- 2 * pnorm(-abs(loghr[1] / se[1]))
    res[["HR_RE"]] <- res[["HR_FE"]]; res[["lo_RE"]] <- res[["lo_FE"]]
    res[["hi_RE"]] <- res[["hi_FE"]]; res[["p_RE"]] <- res[["p_FE"]]
    res[["Q"]] <- 0; res[["df_Q"]] <- 0; res[["p_Q"]] <- 1; res[["I2"]] <- 0
    return(res)
  }
  w <- 1 / se^2
  est <- sum(w * loghr) / sum(w)
  se_est <- sqrt(1 / sum(w))
  Q <- sum(w * (loghr - est)^2)
  df <- k - 1
  pQ <- pchisq(Q, df, lower.tail = FALSE)
  I2 <- max(0, (Q - df) / Q) * 100
  tau2 <- max(0, (Q - df) / (sum(w) - sum(w^2) / sum(w)))
  w_re <- 1 / (se^2 + tau2)
  est_re <- sum(w_re * loghr) / sum(w_re)
  se_re <- sqrt(1 / sum(w_re))
  res[["HR_FE"]] <- exp(est); res[["lo_FE"]] <- exp(est - 1.96 * se_est)
  res[["hi_FE"]] <- exp(est + 1.96 * se_est)
  res[["p_FE"]] <- 2 * pnorm(-abs(est / se_est))
  res[["HR_RE"]] <- exp(est_re); res[["lo_RE"]] <- exp(est_re - 1.96 * se_re)
  res[["hi_RE"]] <- exp(est_re + 1.96 * se_re)
  res[["p_RE"]] <- 2 * pnorm(-abs(est_re / se_re))
  res[["Q"]] <- Q; res[["df_Q"]] <- df; res[["p_Q"]] <- pQ; res[["I2"]] <- I2
  res
}

ipd_cox <- function(dflist, gene) {
  parts <- lapply(dflist, function(d) {
    data.frame(cohort = d[["cohort"]][1], time = d[["time"]], event = d[["event"]],
               x = d[[gene]], stringsAsFactors = FALSE)
  })
  ipd <- do.call(rbind, parts)
  ipd <- ipd[!is.na(ipd[["time"]]) & !is.na(ipd[["event"]]) & !is.na(ipd[["x"]]) & ipd[["time"]] > 0, ]
  out <- list(HR = NA_real_, lo = NA_real_, hi = NA_real_, p = NA_real_, PH_p = NA_real_,
              n = nrow(ipd), E = sum(ipd[["event"]] == 1))
  if (length(unique(ipd[["x"]])) < 2) return(out)
  fit <- tryCatch(suppressWarnings(coxph(Surv(time, event) ~ x + strata(cohort), data = ipd)),
                  error = function(e) NULL)
  if (is.null(fit)) return(out)
  cf <- tryCatch(summary(fit)[["coefficients"]], error = function(e) NULL)
  if (is.null(cf)) return(out)
  b <- cf[1, "coef"]; s <- cf[1, "se(coef)"]; p <- cf[1, "Pr(>|z|)"]
  if (!all(is.finite(c(b, s, p)))) return(out)
  out[["HR"]] <- exp(b); out[["lo"]] <- exp(b - 1.96 * s)
  out[["hi"]] <- exp(b + 1.96 * s); out[["p"]] <- p
  zph <- tryCatch(suppressWarnings(cox.zph(fit)), error = function(e) NULL)
  if (!is.null(zph)) {
    tab <- tryCatch(zph[["table"]], error = function(e) NULL)
    if (!is.null(tab) && "GLOBAL" %in% rownames(tab)) out[["PH_p"]] <- tab["GLOBAL", "p"]
  }
  out
}

power_schoenfeld <- function(E, p, hr = 1.67) {
  if (is.na(E) || is.na(p) || E <= 0 || p <= 0 || p >= 1) {
    return(list(power167 = NA_real_, HRmin80 = NA_real_))
  }
  z <- sqrt(E * p * (1 - p)) * abs(log(hr)) - 1.96
  list(power167 = pnorm(z), HRmin80 = exp(sqrt(7.84 / (E * p * (1 - p)))))
}

## ---------------- muat kohort ----------------
cat("=== MEMUAT KOHORT ===\n")

# GSE146173 (discovery AMLCG-2008, n=205)
g <- read.csv(file.path(PROC, "gse146173-clinical.csv"), stringsAsFactors = FALSE)
g <- g[g[["study"]] == "AMLCG-2008", ]
d_gse <- data.frame(
  cohort = "GSE146173",
  time = g[["overall_survival__days_"]],
  event = ifelse(g[["life_status"]] == "dead", 1L,
                 ifelse(g[["life_status"]] == "alive", 0L, NA_integer_)),
  runx1 = ifelse(g[["runx1"]] == "YES", 1L, 0L),
  asxl1 = ifelse(g[["asxl1"]] == "YES", 1L, 0L),
  age = g[["age__years_"]],
  npm1 = ifelse(g[["npm1"]] == "YES", 1L, 0L),
  denovo = g[["diagnosis"]] == "primary_AML",
  stringsAsFactors = FALSE)
d_gse[["either"]] <- as.integer(d_gse[["runx1"]] == 1L | d_gse[["asxl1"]] == 1L)

# TCGA subset A (mutasi cBioPortal + OS lengkap di tcga-os.csv)
mut <- read.csv(file.path(PROC, "tcga-mutations-cbioportal.csv"), stringsAsFactors = FALSE)
osf <- read.csv(file.path(PROC, "tcga-os.csv"), stringsAsFactors = FALSE)
clin <- read.csv(file.path(PROC, "tcga-clinical.csv"), stringsAsFactors = FALSE)
cat("TCGA os_status values:", paste(unique(osf[["os_status"]]), collapse = ", "), "\n")
m <- merge(mut, osf, by = "case")
m <- m[!is.na(m[["os_months"]]) & !is.na(m[["os_status"]]), ]
cat("TCGA subset A n (cek: 140):", nrow(m), "\n")
m <- merge(m, clin[, c("case", "age")], by = "case", all.x = TRUE)
d_tcga <- data.frame(
  cohort = "TCGA",
  time = m[["os_months"]] * 30.44,
  event = ifelse(m[["os_status"]] == "1:DECEASED", 1L, 0L),
  runx1 = m[["RUNX1"]],
  asxl1 = m[["ASXL1"]],
  age = m[["age"]],
  npm1 = m[["NPM1"]],
  denovo = NA,
  stringsAsFactors = FALSE)
d_tcga[["either"]] <- as.integer(d_tcga[["runx1"]] == 1L | d_tcga[["asxl1"]] == 1L)
cat("TCGA subset A tanpa usia (cek, dari 140):", sum(is.na(d_tcga[["age"]])), "\n")
# Aturan waktu-nol TCGA: 11 kasus subset A ber-os_months 0 (10 kematian, 1 RUNX1-mut;
# os_days klinis juga 0 pada 8 dari 11). Cox butuh time>0, jadi mereka keluar dari
# analisis Cox (TCGA analisis n=129, E=90, bukan 140/100). Diagnostik epsilon di bawah
# menguji ketahanan aturan ini.
cat("TCGA waktu-nol (os_months==0):", sum(d_tcga[["time"]] == 0),
    " kasus, kematian:", sum(d_tcga[["event"]][d_tcga[["time"]] == 0] == 1),
    " RUNX1-mut:", sum(d_tcga[["runx1"]][d_tcga[["time"]] == 0] == 1), "\n")
cat("TCGA analisis n sesudah keluarkan waktu-nol:", sum(d_tcga[["time"]] > 0),
    " E:", sum(d_tcga[["event"]][d_tcga[["time"]] > 0] == 1), "\n")
tcga_eps <- d_tcga
tcga_eps[["time"]] <- pmax(tcga_eps[["time"]], 0.5)
for (gg in c("runx1", "asxl1", "either")) {
  r0 <- cox1(d_tcga[["time"]], d_tcga[["event"]], d_tcga[[gg]])
  r1 <- cox1(tcga_eps[["time"]], tcga_eps[["event"]], tcga_eps[[gg]])
  cat(sprintf("TCGA diagnostik %s: tanpa waktu-nol HR=%.2f | epsilon 0,5 hari HR=%.2f\n",
              gg, r0[["HR"]], r1[["HR"]]))
}

# Beat AML 2.0 level baris (subset de novo Proyek 1, mengikuti 02c baris 248)
b <- read.csv(file.path(PROC, "beataml-prep.csv"), stringsAsFactors = FALSE)
is_dn <- tolower(as.character(b[["isDenovo"]])) %in% c("true", "1")
os_ok <- !is.na(b[["os_days"]]) & b[["os_days"]] != "" &
  !is.na(b[["vitalStatus"]]) & b[["vitalStatus"]] %in% c("Dead", "Alive")
b <- b[is_dn & os_ok, ]
cat("Beat AML baris subset n (cek: 356):", nrow(b), "\n")
d_beat <- data.frame(
  cohort = "BeatAML-row",
  time = as.numeric(b[["os_days"]]),
  event = ifelse(b[["vitalStatus"]] == "Dead", 1L, 0L),
  runx1 = mut_flag(b[["RUNX1"]]),
  asxl1 = mut_flag(b[["ASXL1"]]),
  age = as.numeric(b[["ageAtDiagnosis"]]),
  npm1 = ifelse(tolower(as.character(b[["NPM1"]])) == "positive", 1L, 0L),
  denovo = TRUE,
  subj = b[["dbgap_subject_id"]],
  rnaseq = b[["dbgap_rnaseq_sample"]],
  loss_r = as.integer(grepl("loss", b[["RUNX1"]], ignore.case = TRUE)),
  therapy = b[["typeInductionTx"]],
  stringsAsFactors = FALSE)
d_beat[["either"]] <- as.integer(d_beat[["runx1"]] == 1L | d_beat[["asxl1"]] == 1L)
cat("Beat AML baris RUNX1 (loss) (cek: 0 di subset de novo):",
    sum(d_beat[["loss_r"]]), "\n")
cat("Beat AML baris usia 0 (cek):", sum(d_beat[["age"]] == 0, na.rm = TRUE), "\n")
cat("Beat AML baris usia NA:", sum(is.na(d_beat[["age"]])), "\n")
# flag trunc-only WES dari file subset g3c (per baris, kunci dnaseq).
# PERBAIKAN 20 Nov 2026: kolom flag di file g3c tersimpan sebagai string pandas
# ("True"/"False"), BUKAN 0/1 numerik; parse eksplisit. 19 baris tanpa sampel DNA
# di file g3c berkode "False" (bukan kosong), jadi S7 tetap n=356; baris tanpa DNA
# itu terhitung wild-type (keterbatasan, dicatat di laporan).
parse_flag <- function(v) {
  s <- tolower(trimws(as.character(v)))
  ifelse(s %in% c("true", "1", "t", "yes"), 1L,
         ifelse(s %in% c("false", "0", "f", "no"), 0L, NA_integer_))
}
subf <- read.csv(file.path(GATE, "g3c-beataml-subset.csv"), stringsAsFactors = FALSE)
cat("g3c subset file n (cek: 356):", nrow(subf), "\n")
# Gabung POSISI (bukan match rnaseq): urutan baris file g3c identik dengan subset prep
# (rnaseq + subject terverifikasi identik 20 Nov 2026). Match-by-rnaseq kehilangan 1 flag
# True: subjek 2354, sampel BA2405R ganda dengan flag diskordan antar baris (False/True);
# match mengambil baris pertama (False). Gabung posisi memulihkan hitungan g3c (20/21/36).
stopifnot(identical(as.character(d_beat[["rnaseq"]]), as.character(subf[["dbgap_rnaseq_sample"]])))
stopifnot(identical(as.character(d_beat[["subj"]]), as.character(subf[["dbgap_subject_id"]])))
cat("Beat AML baris tanpa sampel dnaseq (cek: 19):",
    sum(is.na(subf[["dbgap_dnaseq_sample"]]) | subf[["dbgap_dnaseq_sample"]] == ""), "\n")
d_beat[["trunc_r"]] <- parse_flag(subf[["wes_r_trunc_dnaseq"]])
d_beat[["trunc_a"]] <- parse_flag(subf[["wes_a_trunc_dnaseq"]])
cat("Beat AML trunc-only baris RUNX1 (cek: 20):", sum(d_beat[["trunc_r"]] == 1, na.rm = TRUE),
    " ASXL1 (cek: 21):", sum(d_beat[["trunc_a"]] == 1, na.rm = TRUE), "\n")

# Beat AML level subjek, agregasi ANY-ROW (D-C1)
sp <- split(seq_len(nrow(d_beat)), d_beat[["subj"]])
pick <- sapply(sp, function(ix) ix[1])
subj_ids <- names(sp)
ms <- match(subj_ids, subf[["dbgap_subject_id"]])
d_subj <- data.frame(
  cohort = "BeatAML-subj",
  time = d_beat[["time"]][pick],
  event = d_beat[["event"]][pick],
  runx1 = sapply(sp, function(ix) as.integer(any(d_beat[["runx1"]][ix] == 1L))),
  asxl1 = sapply(sp, function(ix) as.integer(any(d_beat[["asxl1"]][ix] == 1L))),
  age = d_beat[["age"]][pick],
  npm1 = sapply(sp, function(ix) as.integer(any(d_beat[["npm1"]][ix] == 1L))),
  denovo = TRUE,
  trunc_r = parse_flag(subf[["wes_r_trunc_subj"]][ms]),
  trunc_a = parse_flag(subf[["wes_a_trunc_subj"]][ms]),
  stringsAsFactors = FALSE)
d_subj[["either"]] <- as.integer(d_subj[["runx1"]] == 1L | d_subj[["asxl1"]] == 1L)
cat("Beat AML subjek n (cek: 320):", nrow(d_subj),
    " RUNX1 ANY-ROW (cek: 26):", sum(d_subj[["runx1"]] == 1),
    " ASXL1 (cek: 20):", sum(d_subj[["asxl1"]] == 1),
    " either (cek: 39):", sum(d_subj[["either"]] == 1),
    " kematian (cek: 148):", sum(d_subj[["event"]] == 1), "\n")
cat("Beat AML subjek trunc-only RUNX1 (cek: 17):",
    sum(d_subj[["trunc_r"]] == 1, na.rm = TRUE),
    " ASXL1 (cek: 21):", sum(d_subj[["trunc_a"]] == 1, na.rm = TRUE), "\n")

# GSE37642 (RUNX1 saja)
h <- read.csv(file.path(PROC, "gse37642-gpl96-clinical.csv"), stringsAsFactors = FALSE)
h <- h[!is.na(h[["os_days"]]) & !is.na(h[["os_status"]]) &
         h[["os_status"]] %in% c("dead", "alive"), ]
cat("GSE37642 subset OS n (cek: 417):", nrow(h), "\n")
d_h <- data.frame(
  cohort = "GSE37642",
  time = h[["os_days"]],
  event = ifelse(h[["os_status"]] == "dead", 1L, 0L),
  runx1 = ifelse(h[["runx1_mut"]] == "Yes", 1L,
                 ifelse(h[["runx1_mut"]] == "No", 0L, NA_integer_)),
  fusion = ifelse(h[["runx1t1_fus"]] == "Yes", 1L, 0L),
  age = h[["age"]],
  stringsAsFactors = FALSE)
d_h[["asxl1"]] <- NA_integer_
d_h[["either"]] <- NA_integer_
d_h[["npm1"]] <- NA_integer_
d_h[["denovo"]] <- NA
cat("GSE37642 RUNX1 NA (cek: 47):", sum(is.na(d_h[["runx1"]])), "\n")
cat("GSE37642 dual mutasi+fusi (cek: 2):",
    sum(d_h[["runx1"]] == 1 & d_h[["fusion"]] == 1, na.rm = TRUE), "\n")

# AMLSG (irisan genetik + klinis)
load(file.path("data/raw/amls-g", "AMLSG_Clinical_Anon.RData"))
gen <- read.delim(file.path("data/raw/amls-g", "AMLSG_Genetic.txt"), stringsAsFactors = FALSE)
cat("AMLSG Result values:", paste(sort(unique(gen[["Result"]])), collapse = ", "), "\n")
mkflag <- function(gene, result = NULL) {
  gg <- gen[gen[["GENE"]] == gene, ]
  if (!is.null(result)) gg <- gg[gg[["Result"]] %in% result, ]
  unique(gg[["SAMPLE_NAME"]])
}
r_any <- mkflag("RUNX1"); a_any <- mkflag("ASXL1")
r_onc <- mkflag("RUNX1", "ONCOGENIC"); a_onc <- mkflag("ASXL1", "ONCOGENIC")
cd <- clinicalData
cat("AMLSG klinis n:", nrow(cd), " PDID unik:", length(unique(cd[["PDID"]])), "\n")
cat("AMLSG AOD ringkasan:\n"); print(summary(cd[["AOD"]]))
cat("AMLSG AOD NA:", sum(is.na(cd[["AOD"]])), "\n")
cat("AMLSG NPM1 klinis:\n"); print(table(cd[["NPM1"]], useNA = "ifany"))
cat("AMLSG BaselineTherapy_:\n"); print(table(cd[["BaselineTherapy_"]], useNA = "ifany"))
cat("AMLSG Study1:\n"); print(table(cd[["Study1"]], useNA = "ifany"))
npm1_raw <- cd[["NPM1"]]
if (is.numeric(npm1_raw)) {
  npm1_v <- ifelse(npm1_raw == 1, 1L, ifelse(npm1_raw == 0, 0L, NA_integer_))
} else {
  npm1_v <- ifelse(toupper(as.character(npm1_raw)) %in% c("YES", "Y", "MUT", "1", "POSITIVE"), 1L, 0L)
}
gen_npm1 <- unique(gen[["SAMPLE_NAME"]][gen[["GENE"]] == "NPM1"])
clin_npm1 <- cd[["PDID"]][!is.na(npm1_v) & npm1_v == 1]
cat("AMLSG NPM1: klinis mutan", length(clin_npm1),
    " genetik mutan (semua pasien file genetik)", length(gen_npm1), "\n")
d_am <- data.frame(
  cohort = "AMLSG",
  time = cd[["OS"]],
  event = ifelse(cd[["Status"]] == 1, 1L, 0L),
  runx1 = as.integer(cd[["PDID"]] %in% r_any),
  asxl1 = as.integer(cd[["PDID"]] %in% a_any),
  runx1_onc = as.integer(cd[["PDID"]] %in% r_onc),
  asxl1_onc = as.integer(cd[["PDID"]] %in% a_onc),
  age = cd[["AOD"]],
  npm1 = npm1_v,
  denovo = cd[["TypeAML"]] == "AML",
  therapy = cd[["BaselineTherapy_"]],
  stringsAsFactors = FALSE)
d_am[["either"]] <- as.integer(d_am[["runx1"]] == 1L | d_am[["asxl1"]] == 1L)
d_am[["either_onc"]] <- as.integer(d_am[["runx1_onc"]] == 1L | d_am[["asxl1_onc"]] == 1L)
has_gen <- cd[["PDID"]] %in% unique(gen[["SAMPLE_NAME"]])
d_am <- d_am[has_gen, ]
cat("AMLSG irisan n (cek: 1379):", nrow(d_am),
    " kematian (cek: 824):", sum(d_am[["event"]] == 1),
    " RUNX1 (cek: 133):", sum(d_am[["runx1"]] == 1),
    " ASXL1 (cek: 70):", sum(d_am[["asxl1"]] == 1),
    " either (cek: 185):", sum(d_am[["either"]] == 1),
    " double (cek: 18):", sum(d_am[["runx1"]] == 1 & d_am[["asxl1"]] == 1), "\n")
cat("AMLSG ONCOGENIC RUNX1 (cek: 127):", sum(d_am[["runx1_onc"]] == 1),
    " ASXL1 (cek: 61):", sum(d_am[["asxl1_onc"]] == 1),
    " either_onc:", sum(d_am[["either_onc"]] == 1), "\n")
cat("AMLSG de novo irisan n (cek: 1234):", sum(d_am[["denovo"]]),
    " kematian (cek: 719):", sum(d_am[["event"]][d_am[["denovo"]]] == 1),
    " RUNX1 (cek: 112):", sum(d_am[["runx1"]][d_am[["denovo"]]] == 1),
    " ASXL1 (cek: 58):", sum(d_am[["asxl1"]][d_am[["denovo"]]] == 1),
    " either (cek: 157):", sum(d_am[["either"]][d_am[["denovo"]]] == 1), "\n")
cat("AMLSG usia NA di irisan:", sum(is.na(d_am[["age"]])), "\n")
cat("AMLSG NPM1 NA di irisan:", sum(is.na(d_am[["npm1"]])), "\n")

## ---------------- cek pooled primer ----------------
cat("=== CEK POOLED PRIMER ===\n")
n4 <- nrow(d_gse) + nrow(d_tcga) + nrow(d_beat) + nrow(d_am)
e4 <- sum(d_gse[["event"]] == 1) + sum(d_tcga[["event"]] == 1) +
  sum(d_beat[["event"]] == 1) + sum(d_am[["event"]] == 1)
cat("Pooled 4 kohort n (cek: 2080):", n4, " E (cek: 1207):", e4, "\n")
cat("Pooled 4 kohort RUNX1-mut (cek: 216):",
    sum(d_gse[["runx1"]] == 1) + sum(d_tcga[["runx1"]] == 1) +
    sum(d_beat[["runx1"]] == 1) + sum(d_am[["runx1"]] == 1), "\n")
cat("Pooled 4 kohort ASXL1-mut (cek: 122):",
    sum(d_gse[["asxl1"]] == 1) + sum(d_tcga[["asxl1"]] == 1) +
    sum(d_beat[["asxl1"]] == 1) + sum(d_am[["asxl1"]] == 1), "\n")
cat("Pooled 4 kohort either (cek: 295):",
    sum(d_gse[["either"]] == 1) + sum(d_tcga[["either"]] == 1) +
    sum(d_beat[["either"]] == 1) + sum(d_am[["either"]] == 1), "\n")

## ---------------- mesin analisis ----------------
res_rows <- list()
pc_rows <- list()
cnt_rows <- list()

run_analysis <- function(sens, gene, dflist) {
  per <- lapply(names(dflist), function(nm) {
    d <- dflist[[nm]]
    r <- cox1(d[["time"]], d[["event"]], d[[gene]])
    data.frame(sens = sens, gene = gene, cohort = nm,
               n = r[["n"]], E = r[["E"]], n_mut = r[["n_mut"]], E_mut = r[["E_mut"]],
               HR = r[["HR"]], lo = r[["lo"]], hi = r[["hi"]], p = r[["p"]],
               stringsAsFactors = FALSE)
  })
  per_df <- do.call(rbind, per)
  pc_rows[[length(pc_rows) + 1]] <<- per_df
  mp <- meta_pool(log(per_df[["HR"]]),
                  (log(per_df[["hi"]]) - log(per_df[["lo"]])) / (2 * 1.96))
  ipd <- ipd_cox(dflist, gene)
  n_tot <- sum(per_df[["n"]]); E_tot <- sum(per_df[["E"]])
  n_mut <- sum(per_df[["n_mut"]]); E_mut <- sum(per_df[["E_mut"]])
  pw <- power_schoenfeld(E_tot, n_mut / n_tot, 1.67)
  row <- data.frame(
    sens = sens, gene = gene, k_cohorts = mp[["k"]],
    n = n_tot, E = E_tot, n_mut = n_mut, E_mut = E_mut,
    HR_FE = mp[["HR_FE"]], lo_FE = mp[["lo_FE"]], hi_FE = mp[["hi_FE"]], p_FE = mp[["p_FE"]],
    HR_RE = mp[["HR_RE"]], lo_RE = mp[["lo_RE"]], hi_RE = mp[["hi_RE"]], p_RE = mp[["p_RE"]],
    Q = mp[["Q"]], df_Q = mp[["df_Q"]], p_Q = mp[["p_Q"]], I2 = mp[["I2"]],
    HR_IPD = ipd[["HR"]], lo_IPD = ipd[["lo"]], hi_IPD = ipd[["hi"]], p_IPD = ipd[["p"]],
    PH_p_IPD = ipd[["PH_p"]],
    power167 = pw[["power167"]], HRmin80 = pw[["HRmin80"]],
    stringsAsFactors = FALSE)
  res_rows[[length(res_rows) + 1]] <<- row
  cat(sprintf("%s %s: n=%d E=%d mut=%d FE HR=%.2f (%.2f-%.2f) p=%s | IPD HR=%.2f p=%s | I2=%.0f%%\n",
              sens, gene, n_tot, E_tot, n_mut,
              mp[["HR_FE"]], mp[["lo_FE"]], mp[["hi_FE"]],
              ifelse(is.na(mp[["p_FE"]]), "NA", sprintf("%.4g", mp[["p_FE"]])),
              ipd[["HR"]], ifelse(is.na(ipd[["p"]]), "NA", sprintf("%.4g", ipd[["p"]])),
              mp[["I2"]]))
  invisible(row)
}

# varian GSE37642
h_primer <- d_h
h_primer[["runx1"]][is.na(h_primer[["runx1"]]) |
                     (h_primer[["runx1"]] == 1 & h_primer[["fusion"]] == 1)] <- NA_integer_
h_nodual_excl <- h_primer
cat("GSE37642 primer n analisis (cek: 368):",
    sum(!is.na(h_primer[["runx1"]])), " E (cek: 276):",
    sum(h_primer[["event"]][!is.na(h_primer[["runx1"]])] == 1),
    " mut (cek: 57):", sum(h_primer[["runx1"]] == 1, na.rm = TRUE), "\n")
h_s3 <- h_primer
h_s3[["runx1"]][h_s3[["fusion"]] == 1] <- NA_integer_
cat("GSE37642 S3 n (cek: 348):", sum(!is.na(h_s3[["runx1"]])), "\n")
h_s10 <- d_h  # dual tetap mutan; hanya NA yang keluar (sudah NA di d_h)
cat("GSE37642 S10 n (cek: 370):", sum(!is.na(h_s10[["runx1"]])), "\n")

primer4 <- list(GSE146173 = d_gse, TCGA = d_tcga, BeatAML = d_beat, AMLSG = d_am)
primer5 <- c(primer4, list(GSE37642 = h_primer))

## ---------------- PRIMER (baseline) ----------------
cat("=== PRIMER ===\n")
run_analysis("PRIMER", "runx1", primer5)
run_analysis("PRIMER", "asxl1", primer4)
run_analysis("PRIMER", "either", primer4)

## ---------------- S1: hanya AML de novo ----------------
cat("=== S1 de novo ===\n")
s1_4 <- list(
  GSE146173 = d_gse[d_gse[["denovo"]], ],
  TCGA = d_tcga,
  BeatAML = d_beat,
  AMLSG = d_am[d_am[["denovo"]], ])
s1_5 <- c(s1_4, list(GSE37642 = h_primer))
run_analysis("S1", "runx1", s1_5)
run_analysis("S1", "asxl1", s1_4)
run_analysis("S1", "either", s1_4)

## ---------------- S3: keluarkan semua fusi GSE37642 ----------------
cat("=== S3 tanpa fusi ===\n")
run_analysis("S3", "runx1", c(primer4, list(GSE37642 = h_s3)))

## ---------------- S4: hanya NPM1 wild-type ----------------
cat("=== S4 NPM1 WT ===\n")
s4_4 <- list(
  GSE146173 = d_gse[d_gse[["npm1"]] == 0, ],
  TCGA = d_tcga[d_tcga[["npm1"]] == 0, ],
  BeatAML = d_beat[d_beat[["npm1"]] == 0, ],
  AMLSG = d_am[d_am[["npm1"]] == 0, ])
run_analysis("S4", "runx1", s4_4)
run_analysis("S4", "asxl1", s4_4)
run_analysis("S4", "either", s4_4)

## ---------------- S5: ASXL1 tanpa TCGA ----------------
cat("=== S5 ASXL1 tanpa TCGA ===\n")
run_analysis("S5", "asxl1", list(GSE146173 = d_gse, BeatAML = d_beat, AMLSG = d_am))

## ---------------- S6: Beat AML level subjek (ANY-ROW, D-C1) ----------------
cat("=== S6 level subjek ===\n")
s6_4 <- list(GSE146173 = d_gse, TCGA = d_tcga, BeatAML = d_subj, AMLSG = d_am)
s6_5 <- c(s6_4, list(GSE37642 = h_primer))
run_analysis("S6", "runx1", s6_5)
run_analysis("S6", "asxl1", s6_4)
run_analysis("S6", "either", s6_4)

## ---------------- S7: trunc-only Beat AML ----------------
cat("=== S7 trunc-only ===\n")
b_trunc <- d_beat
b_trunc[["runx1"]] <- b_trunc[["trunc_r"]]
b_trunc[["asxl1"]] <- b_trunc[["trunc_a"]]
b_trunc[["either"]] <- as.integer(b_trunc[["trunc_r"]] == 1L | b_trunc[["trunc_a"]] == 1L)
s7_4 <- list(GSE146173 = d_gse, TCGA = d_tcga, BeatAML = b_trunc, AMLSG = d_am)
s7_5 <- c(s7_4, list(GSE37642 = h_primer))
run_analysis("S7", "runx1", s7_5)
run_analysis("S7", "asxl1", s7_4)
run_analysis("S7", "either", s7_4)
# S7b: trunc-only level subjek
b_trunc_s <- d_subj
b_trunc_s[["runx1"]] <- b_trunc_s[["trunc_r"]]
b_trunc_s[["asxl1"]] <- b_trunc_s[["trunc_a"]]
b_trunc_s[["either"]] <- as.integer(b_trunc_s[["trunc_r"]] == 1L | b_trunc_s[["trunc_a"]] == 1L)
s7b_4 <- list(GSE146173 = d_gse, TCGA = d_tcga, BeatAML = b_trunc_s, AMLSG = d_am)
s7b_5 <- c(s7b_4, list(GSE37642 = h_primer))
run_analysis("S7b", "runx1", s7b_5)
run_analysis("S7b", "asxl1", s7b_4)
run_analysis("S7b", "either", s7b_4)

## ---------------- S8: ONCOGENIC-only AMLSG ----------------
cat("=== S8 ONCOGENIC-only ===\n")
am_onc <- d_am
am_onc[["runx1"]] <- am_onc[["runx1_onc"]]
am_onc[["asxl1"]] <- am_onc[["asxl1_onc"]]
am_onc[["either"]] <- am_onc[["either_onc"]]
s8_4 <- list(GSE146173 = d_gse, TCGA = d_tcga, BeatAML = d_beat, AMLSG = am_onc)
s8_5 <- c(s8_4, list(GSE37642 = h_primer))
run_analysis("S8", "runx1", s8_5)
run_analysis("S8", "asxl1", s8_4)
run_analysis("S8", "either", s8_4)

## ---------------- S9: AMLSG de novo saja ----------------
cat("=== S9 AMLSG de novo ===\n")
s9_4 <- list(GSE146173 = d_gse, TCGA = d_tcga, BeatAML = d_beat,
             AMLSG = d_am[d_am[["denovo"]], ])
s9_5 <- c(s9_4, list(GSE37642 = h_primer))
run_analysis("S9", "runx1", s9_5)
run_analysis("S9", "asxl1", s9_4)
run_analysis("S9", "either", s9_4)

## ---------------- S10: dual GSE37642 sebagai mutan (K-06) ----------------
cat("=== S10 dual sebagai mutan ===\n")
run_analysis("S10", "runx1", c(primer4, list(GSE37642 = h_s10)))

## ---------------- S11: RUNX1 (loss) Beat AML sebagai wild-type (D-C2) ----------------
cat("=== S11 loss sebagai WT ===\n")
b_loss <- d_beat
b_loss[["runx1"]][b_loss[["loss_r"]] == 1] <- 0L
b_loss[["either"]] <- as.integer(b_loss[["runx1"]] == 1L | b_loss[["asxl1"]] == 1L)
s11_4 <- list(GSE146173 = d_gse, TCGA = d_tcga, BeatAML = b_loss, AMLSG = d_am)
s11_5 <- c(s11_4, list(GSE37642 = h_primer))
run_analysis("S11", "runx1", s11_5)
run_analysis("S11", "asxl1", s11_4)
run_analysis("S11", "either", s11_4)

## ---------------- S2: usia <60 vs 60+ + interaksi ----------------
cat("=== S2 usia ===\n")
s2_rows <- list()
for (gene in c("runx1", "asxl1", "either")) {
  cohorts_use <- if (gene == "runx1") primer5 else primer4
  for (grp in c("<60", "60+")) {
    sub_list <- lapply(cohorts_use, function(d) {
      if (grp == "<60") d[!is.na(d[["age"]]) & d[["age"]] < 60, ]
      else d[!is.na(d[["age"]]) & d[["age"]] >= 60, ]
    })
    names(sub_list) <- names(cohorts_use)
    per <- lapply(names(sub_list), function(nm) {
      d <- sub_list[[nm]]
      r <- cox1(d[["time"]], d[["event"]], d[[gene]])
      data.frame(sens = paste0("S2-", grp), gene = gene, cohort = nm,
                 n = r[["n"]], E = r[["E"]], n_mut = r[["n_mut"]], E_mut = r[["E_mut"]],
                 HR = r[["HR"]], lo = r[["lo"]], hi = r[["hi"]], p = r[["p"]],
                 stringsAsFactors = FALSE)
    })
    per_df <- do.call(rbind, per)
    pc_rows[[length(pc_rows) + 1]] <- per_df
    mp <- meta_pool(log(per_df[["HR"]]),
                    (log(per_df[["hi"]]) - log(per_df[["lo"]])) / (2 * 1.96))
    ipd <- ipd_cox(sub_list, gene)
    n_tot <- sum(per_df[["n"]]); E_tot <- sum(per_df[["E"]])
    n_mut <- sum(per_df[["n_mut"]])
    pw <- power_schoenfeld(E_tot, n_mut / n_tot, 1.67)
    res_rows[[length(res_rows) + 1]] <- data.frame(
      sens = paste0("S2-", grp), gene = gene, k_cohorts = mp[["k"]],
      n = n_tot, E = E_tot, n_mut = n_mut, E_mut = sum(per_df[["E_mut"]]),
      HR_FE = mp[["HR_FE"]], lo_FE = mp[["lo_FE"]], hi_FE = mp[["hi_FE"]], p_FE = mp[["p_FE"]],
      HR_RE = mp[["HR_RE"]], lo_RE = mp[["lo_RE"]], hi_RE = mp[["hi_RE"]], p_RE = mp[["p_RE"]],
      Q = mp[["Q"]], df_Q = mp[["df_Q"]], p_Q = mp[["p_Q"]], I2 = mp[["I2"]],
      HR_IPD = ipd[["HR"]], lo_IPD = ipd[["lo"]], hi_IPD = ipd[["hi"]], p_IPD = ipd[["p"]],
      PH_p_IPD = ipd[["PH_p"]],
      power167 = pw[["power167"]], HRmin80 = pw[["HRmin80"]],
      stringsAsFactors = FALSE)
    cat(sprintf("S2-%s %s: n=%d E=%d mut=%d FE HR=%.2f (%.2f-%.2f) p=%s | I2=%.0f%%\n",
                grp, gene, n_tot, E_tot, n_mut,
                mp[["HR_FE"]], mp[["lo_FE"]], mp[["hi_FE"]],
                ifelse(is.na(mp[["p_FE"]]), "NA", sprintf("%.4g", mp[["p_FE"]])), mp[["I2"]]))
  }
  # uji interaksi genotipe x kelompok usia pada IPD primer (strata kohort)
  parts <- lapply(cohorts_use, function(d) {
    data.frame(cohort = d[["cohort"]][1], time = d[["time"]], event = d[["event"]],
               x = d[[gene]], age = d[["age"]], stringsAsFactors = FALSE)
  })
  ipd <- do.call(rbind, parts)
  ipd <- ipd[!is.na(ipd[["time"]]) & !is.na(ipd[["event"]]) & !is.na(ipd[["x"]]) &
              !is.na(ipd[["age"]]) & ipd[["time"]] > 0, ]
  ipd[["agegrp"]] <- factor(ifelse(ipd[["age"]] >= 60, "60+", "<60"), levels = c("<60", "60+"))
  fit <- tryCatch(suppressWarnings(coxph(Surv(time, event) ~ x * agegrp + strata(cohort), data = ipd)),
                  error = function(e) NULL)
  pint <- NA_real_; hr_int <- NA_real_
  if (!is.null(fit)) {
    cf <- tryCatch(summary(fit)[["coefficients"]], error = function(e) NULL)
    if (!is.null(cf)) {
      rn <- rownames(cf)
      ii <- grep(":", rn)
      if (length(ii) > 0) {
        pint <- cf[ii[1], "Pr(>|z|)"]
        hr_int <- exp(cf[ii[1], "coef"])
      }
    }
  }
  s2_rows[[length(s2_rows) + 1]] <- data.frame(
    gene = gene, n_ipd = nrow(ipd), E_ipd = sum(ipd[["event"]] == 1),
    HR_interaction = hr_int, p_interaction = pint, stringsAsFactors = FALSE)
  cat(sprintf("S2 interaksi %s: n=%d HR_int=%.2f p=%s\n", gene, nrow(ipd), hr_int,
              ifelse(is.na(pint), "NA", sprintf("%.4g", pint))))
}

## ---------------- diagnosis ketersediaan data terapi (S12) ----------------
cat("=== DIAGNOSIS S12 terapi intensif ===\n")
cat("Beat AML typeInductionTx (subset de novo 356 baris):\n")
print(table(d_beat[["therapy"]], useNA = "ifany"))
cat("AMLSG BaselineTherapy_ (irisan):\n")
print(table(d_am[["therapy"]], useNA = "ifany"))
cat("GSE146173 respons induksi non-NA (cek: 205):",
    sum(!is.na(g[["resonse_to_induction_treatment"]])), "\n")
cat("TCGA: tidak ada kolom terapi di file tcga-os/tcga-clinical/tcga-mutations.\n")
cat("GSE37642: tidak ada kolom terapi di file klinis.\n")

## ---------------- tulis output ----------------
res_df <- do.call(rbind, res_rows)
pc_df <- do.call(rbind, pc_rows)
write.csv(res_df, file.path(OUTD, "g3-sens-results.csv"), row.names = FALSE)
write.csv(pc_df, file.path(OUTD, "g3-sens-percohort.csv"), row.names = FALSE)
if (length(s2_rows) > 0) {
  write.csv(do.call(rbind, s2_rows), file.path(OUTD, "g3-sens-s2-interaction.csv"),
            row.names = FALSE)
}
cat("=== SELESAI ===\n")
cat("Baris hasil:", nrow(res_df), " baris per-kohort:", nrow(pc_df), "\n")
print(res_df[, c("sens", "gene", "n", "E", "n_mut", "HR_FE", "lo_FE", "hi_FE", "p_FE", "I2")])
