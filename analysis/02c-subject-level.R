# NOTE (repo adaptation, 2026-12-08): path constants adapted from muse-5
# absolute paths (/data/home/icksh-p1/...) to repo-relative paths.
# Logic unchanged. Original SHA256: e713659c18f2fb1c0ee2c95cc5a0318b887480b242811cc4ae6b12ec6ce75b5a
# 02c-subject-level: Beat AML 2.0 Cox at SUBJECT level (Proyek 1, varian persiapan R-11 / keputusan D)
# Re-audit independen 22 Nov 2026, temuan R-11 (BLOCKING): Beat AML 2.0 disajikan
# sebagai n=356 baris spesimen tanpa label unit dan tanpa deduplikasi subjek
# (356 baris dari 320 pasien unik = 36 baris ganda tanpa koreksi klaster).
# Skrip ini MENJALANKAN ULANG Cox Beat AML 2.0 pada level subjek unik (n=320)
# sebagai persiapan varian (a) keputusan D. Keputusan user MASIH PENDING:
# skrip ini TIDAK mengubah abstract-icksh-2027.md dan TIDAK mengubah
# forest-4gene-os. Hanya menambah hasil baru:
#   out/cox-validation3-beataml-subject.csv
#   out/cox-validation3-beataml-subject-dedup-audit.csv
#   out/beataml-subject-analytic.csv
#   out/logs/stage2c-subject-level-beataml.log
# Mirror dari 02c-survival.R bagian Validation 3 (Beat AML 2.0): input sama,
# skor dihitung dengan cara sama (z di dalam matriks RNA-seq Beat AML penuh,
# sebelum dedup), filter set analitik sama, model Cox sama, ditambah:
#   (1) REPRO: ulangi fit level baris dan bandingkan dengan
#       cox-validation3-beataml.csv (bukti skrip ini mereproduksi 02c);
#   (2) DEDUP satu baris per subjek (aturan K-07 konvensi G2, lihat bawah);
#   (3) uni_lsc17 (LSC17 tidak dihitung untuk Beat AML di 02c; definisi
#       disalin dari 02a-prep.R: 17 gen Ng et al. + koefisien, skor mentah
#       tertimbang; Cox memakai I(score_lsc17 / sd(score_lsc17)) di dalam
#       frame analitik, sama seperti kohort lain di 02c).
# ATURAN DEDUP (K-07, konvensi G2; g2-mediate-v2.R fungsi pick_one):
#   Per subjek (dbgap_subject_id), dari baris-baris set analitik:
#   (a) utamakan spesimen diagnosis awal: specimenGroups mengandung
#       "Initial Acute Leukemia Diagnosis" (grepl fixed). Bila subjek tidak
#       punya baris diagnosis awal, pakai semua baris subjek itu.
#   (b) dari kandidat, pilih waktu pengumpulan spesimen paling awal
#       (timeOfSampleCollectionRelativeToInclusion minimum, dalam hari
#       relatif terhadap inklusi). Bila semua waktu NA, pakai baris pertama.
#   (c) bila masih seri, pakai baris pertama dalam urutan frame (frame hasil
#       merge() R yang terurut menurut dbgap_rnaseq_sample; efektif: ID
#       sampel RNA-seq terkecil secara alfabetis).
#   Duplikat teknis (baris klinis ganda pada SATU sampel RNA-seq yang sama)
#   tidak mengubah skor karena skor ditentukan oleh sampel RNA-seq; baris
#   pertama dari sampel terpilih dipakai (kovariat/OS identik antar baris
#   sampel yang sama; diverifikasi di log).
#   Dedup diterapkan SETELAH filter set analitik (de novo + OS diketahui +
#   skor diketahui), sehingga tiap subjek yang tersisa diwakili satu
#   spesimen yang memang teranalisis.
# No dollar-sign indexing in this file (transport strips bare dollar vars); use [[]] everywhere.
BASE <- "data"
PROC <- file.path(BASE, "processed")
RES <- "out"
dir.create(RES, showWarnings = FALSE, recursive = TRUE)
LOG <- "out/logs/stage2c-subject-level-beataml.log"
if (file.exists(LOG)) file.remove(LOG)
logmsg <- function(msg) {
  line <- paste0("[", format(Sys.time(), "%H:%M:%S"), "] ", msg)
  cat(line, "\n")
  cat(line, "\n", file = LOG, append = TRUE)
}
suppressPackageStartupMessages(library(survival))
GENES4 <- c("HOXA9", "MEIS1", "PBX3", "CDK6")
zscore_set <- function(mat, genes) {
  gg <- intersect(genes, rownames(mat))
  if (length(gg) == 0) return(rep(NA_real_, ncol(mat)))
  sub <- mat[gg, , drop = FALSE]
  z <- t(apply(sub, 1, function(r) { s <- sd(r, na.rm = TRUE); if (is.na(s) || s == 0) rep(0, length(r)) else (r - mean(r, na.rm = TRUE)) / s }))
  colMeans(z, na.rm = TRUE)
}
cox_row <- function(fit, term) {
  s <- summary(fit)
  co <- s[["coefficients"]]
  ci <- s[["conf.int"]]
  if (!term %in% rownames(co) || !term %in% rownames(ci)) return(NULL)
  if (is.na(co[term, "coef"])) {
    return(data.frame(term = term, hr = NA_real_, l95 = NA_real_, u95 = NA_real_, p = NA_real_,
                      cindex = s[["concordance"]][1], n = fit[["n"]], nevents = fit[["nevent"]], stringsAsFactors = FALSE))
  }
  cindex <- s[["concordance"]][1]
  cn <- colnames(ci)
  hcol <- grep("exp(coef)", cn, fixed = TRUE)[1]
  lcol <- grep("lower", cn, value = TRUE)[1]
  ucol <- grep("upper", cn, value = TRUE)[1]
  data.frame(term = term, hr = ci[term, hcol], l95 = ci[term, lcol], u95 = ci[term, ucol], p = co[term, "Pr(>|z|)"], cindex = cindex, n = fit[["n"]], nevents = fit[["nevent"]], stringsAsFactors = FALSE)
}
# --- LSC17 (disalin dari 02a-prep.R baris 122-143) ---
LSC17_GENES <- c("DNMT3B", "ZBTB46", "NYNRIN", "ARHGAP22", "LAPTM4B", "MMRN1", "DPYSL3", "KIAA0125", "CDK6", "CPXM1", "SOCS2", "SMIM24", "EMP1", "NGFRAP1", "CD34", "AKR1C3", "GPR56")
LSC17_COEF <- c(DNMT3B = 0.0874, ZBTB46 = -0.0347, NYNRIN = 0.00865, ARHGAP22 = -0.0138, LAPTM4B = 0.00582, MMRN1 = 0.0258, DPYSL3 = 0.0284, KIAA0125 = 0.0196, CDK6 = -0.0704, CPXM1 = -0.0258, SOCS2 = 0.0271, SMIM24 = -0.0226, EMP1 = 0.0146, NGFRAP1 = 0.0465, CD34 = 0.0338, AKR1C3 = -0.0402, GPR56 = 0.0501)
ALIAS_MAP <- c(FAM30A = "KIAA0125", ADGRG1 = "GPR56", BEX3 = "NGFRAP1", C19orf44 = "SMIM24")
canon_alias <- function(mat) {
  rn <- rownames(mat)
  hit <- rn %in% names(ALIAS_MAP)
  rn[hit] <- ALIAS_MAP[rn[hit]]
  rownames(mat) <- rn
  return(mat)
}
lsc17_score <- function(mat) {
  gg <- intersect(LSC17_GENES, rownames(mat))
  cf <- LSC17_COEF[gg]
  raw <- as.numeric(t(mat[gg, , drop = FALSE]) %*% cf)
  return(list(raw = raw, n_genes = length(gg), missing = setdiff(LSC17_GENES, gg)))
}

logmsg("02c-subject-level START (R-11 varian persiapan, keputusan D pending; abstrak/forest TIDAK diubah)")
# ================= CUT/SD discovery (verifikasi ulang dari 02c) =================
obj146 <- readRDS(file.path(PROC, "gse146173-prep.rds"))
logcpm <- obj146[["logcpm"]]
clin146 <- obj146[["clin"]]
disc_idx <- clin146[["study"]] == "AMLCG-2008"
disc <- clin146[disc_idx, ]
disc_mat <- logcpm[, disc[["gsm"]], drop = FALSE]
disc_score4 <- zscore_set(disc_mat, GENES4)
CUT_DISC <- median(disc_score4, na.rm = TRUE)
SD_DISC <- sd(disc_score4, na.rm = TRUE)
params <- readLines(file.path(RES, "discovery-params.txt"))
logmsg(paste0("CUT_DISC recomputed=", CUT_DISC, "; SD_DISC recomputed=", SD_DISC))
logmsg(paste0("discovery-params.txt: ", paste(params, collapse = " | ")))
stopifnot(abs(CUT_DISC - 0.0103210846183709) < 1e-9, abs(SD_DISC - 0.761525825582264) < 1e-9)
logmsg("CUT/SD discovery COCOK dengan discovery-params.txt")

# ================= Beat AML 2.0: bangun frame (mirror 02c Validation 3) =================
beat_clin <- read.csv(file.path(PROC, "beataml-prep.csv"), stringsAsFactors = FALSE, check.names = FALSE)
beat_genes <- read.csv(file.path(PROC, "beataml-genes.csv"), row.names = 1, check.names = FALSE)
logmsg(paste0("BeatAML: prep rows=", nrow(beat_clin), "; genes mat=", paste(dim(beat_genes), collapse = " x ")))
bg <- as.matrix(beat_genes)
rownames(bg) <- sub("\\..*", "", rownames(bg))
bg_scores <- data.frame(sample = colnames(bg), stringsAsFactors = FALSE)
bg_scores[["score4"]] <- zscore_set(bg, GENES4)
bg_scores[["score_s1"]] <- zscore_set(bg, c(GENES4, "MEF2C", "FLT3", "JMJD1C", "SENP6", "LAMP5"))
bg_scores[["score_s2"]] <- zscore_set(bg, c(GENES4, "MEF2C", "JMJD1C", "FLT3", "BCL2", "HOXA10", "REEP3"))
bg_scores[["score_nc"]] <- zscore_set(bg, c("ITGAM", "LYZ", "CD14"))
bg_scores[["score_dickson"]] <- zscore_set(bg, c("HOXA6", "HOXA9", "PBX3", "MEIS1"))
l17 <- lsc17_score(canon_alias(bg))
bg_scores[["score_lsc17"]] <- l17[["raw"]]
logmsg(paste0("LSC17 BeatAML: gen hadir=", l17[["n_genes"]], "/17; hilang: ", paste(l17[["missing"]], collapse = ",")))
vb <- merge(beat_clin, bg_scores, by.x = "dbgap_rnaseq_sample", by.y = "sample", all.x = TRUE)
vb[["os_event"]] <- ifelse(tolower(vb[["vitalStatus"]]) == "dead", 1, ifelse(tolower(vb[["vitalStatus"]]) == "alive", 0, NA))
vb[["age"]] <- vb[["ageAtDiagnosis"]]
vb[["logwbc"]] <- log(as.numeric(vb[["wbcCount"]]))
vb[["sex_bin"]] <- ifelse(tolower(vb[["consensus_sex"]]) == "male", 1, 0)
vb[["eln"]] <- factor(vb[["ELN2017"]], levels = c("Favorable", "Intermediate", "Adverse"))
vb[["mut_npm1"]] <- ifelse(tolower(vb[["NPM1"]]) == "positive", 1, 0)
vb[["mut_flt3itd"]] <- ifelse(tolower(vb[["FLT3-ITD"]]) == "positive", 1, 0)
vb[["mut_tp53"]] <- ifelse(!is.na(vb[["TP53"]]) & nzchar(trimws(as.character(vb[["TP53"]]))), 1, 0)
vb[["mut_runx1"]] <- ifelse(!is.na(vb[["RUNX1"]]) & nzchar(trimws(as.character(vb[["RUNX1"]]))), 1, 0)
vb[["mut_asxl1"]] <- ifelse(!is.na(vb[["ASXL1"]]) & nzchar(trimws(as.character(vb[["ASXL1"]]))), 1, 0)
vb[["score4_sd"]] <- vb[["score4"]] / SD_DISC
vb_an <- vb[tolower(as.character(vb[["isDenovo"]])) %in% c("true", "1") & !is.na(vb[["os_days"]]) & !is.na(vb[["os_event"]]) & !is.na(vb[["score4"]]), ]
logmsg(paste0("BeatAML analytic set level baris: n=", nrow(vb_an), "; events=", sum(vb_an[["os_event"]] == 1), "; subjek unik=", length(unique(vb_an[["dbgap_subject_id"]])), "; sampel RNA-seq unik=", length(unique(vb_an[["dbgap_rnaseq_sample"]]))))
logmsg(paste0("BeatAML analytic set stage: ", paste(names(table(vb_an[["diseaseStageAtSpecimenCollection"]], useNA = "ifany")), table(vb_an[["diseaseStageAtSpecimenCollection"]], useNA = "ifany"), sep = "=", collapse = ", ")))

# ---- helper: fit semua model Cox pada satu frame (mirror 02c) ----
fit_all <- function(d) {
  m <- list()
  m[["uni_score4"]] <- coxph(Surv(os_days, os_event) ~ score4_sd, data = d)
  m[["uni_score4_grp"]] <- coxph(Surv(os_days, os_event) ~ I(ifelse(score4 >= CUT_DISC, "High", "Low")), data = d)
  m[["modelA"]] <- coxph(Surv(os_days, os_event) ~ score4_sd + age + logwbc + eln, data = d)
  m[["modelB"]] <- coxph(Surv(os_days, os_event) ~ score4_sd + age + logwbc + mut_npm1 + mut_flt3itd + mut_tp53 + mut_runx1 + mut_asxl1 + kmt2a_r, data = d)
  m[["uni_s1"]] <- coxph(Surv(os_days, os_event) ~ I(score_s1 / sd(score_s1, na.rm = TRUE)), data = d)
  m[["uni_s2"]] <- coxph(Surv(os_days, os_event) ~ I(score_s2 / sd(score_s2, na.rm = TRUE)), data = d)
  m[["uni_nc"]] <- coxph(Surv(os_days, os_event) ~ I(score_nc / sd(score_nc, na.rm = TRUE)), data = d)
  m[["uni_dickson"]] <- coxph(Surv(os_days, os_event) ~ I(score_dickson / sd(score_dickson, na.rm = TRUE)), data = d)
  m[["uni_lsc17"]] <- coxph(Surv(os_days, os_event) ~ I(score_lsc17 / sd(score_lsc17, na.rm = TRUE)), data = d)
  return(m)
}
rows_from_fits <- function(m, cohort_label) {
  do.call(rbind, lapply(names(m), function(nm) {
    fit <- m[[nm]]
    terms_all <- rownames(summary(fit)[["coefficients"]])
    cand <- grep("score", terms_all, value = TRUE)[1]
    r <- cox_row(fit, cand)
    if (is.null(r)) return(NULL)
    r[["model"]] <- nm; r[["endpoint"]] <- "OS"; r[["cohort"]] <- cohort_label
    return(r)
  }))
}

# ================= (1) REPRO level baris vs cox-validation3-beataml.csv =================
cox_vb_repro <- fit_all(vb_an)
rows_repro <- rows_from_fits(cox_vb_repro, "BeatAML2")
old <- read.csv(file.path(RES, "cox-validation3-beataml.csv"), stringsAsFactors = FALSE)
logmsg("REPRO level baris vs cox-validation3-beataml.csv (toleransi rel 1e-6 HR/p, eksak n/events):")
n_pass <- 0; n_cmp <- 0
for (i in seq_len(nrow(rows_repro))) {
  nm <- rows_repro[["model"]][i]
  o <- old[old[["model"]] == nm, ]
  if (nrow(o) == 0) {
    logmsg(paste0("  REPRO ", nm, ": BARU (tidak ada di CSV lama) HR=", sprintf("%.5f", rows_repro[["hr"]][i]), " p=", sprintf("%.4g", rows_repro[["p"]][i]), " n=", rows_repro[["n"]][i], " E=", rows_repro[["nevents"]][i]))
    next
  }
  n_cmp <- n_cmp + 1
  ok <- abs(rows_repro[["hr"]][i] - o[["hr"]][1]) / o[["hr"]][1] < 1e-6 &&
        abs(rows_repro[["p"]][i] - o[["p"]][1]) / max(o[["p"]][1], 1e-12) < 1e-6 &&
        rows_repro[["n"]][i] == o[["n"]][1] && rows_repro[["nevents"]][i] == o[["nevents"]][1]
  if (isTRUE(ok)) n_pass <- n_pass + 1
  logmsg(paste0("  REPRO ", nm, ": ", if (isTRUE(ok)) "PASS" else "FAIL",
                " HR baru=", sprintf("%.6f", rows_repro[["hr"]][i]), " lama=", sprintf("%.6f", o[["hr"]][1]),
                " p baru=", sprintf("%.4g", rows_repro[["p"]][i]), " lama=", sprintf("%.4g", o[["p"]][1]),
                " n=", rows_repro[["n"]][i], "/", o[["n"]][1], " E=", rows_repro[["nevents"]][i], "/", o[["nevents"]][1]))
}
logmsg(paste0("REPRO ringkasan: ", n_pass, "/", n_cmp, " model cocok"))
stopifnot(n_pass == n_cmp)

# ================= (2) DEDUP K-07 satu baris per subjek =================
vb_an[["is_init"]] <- !is.na(vb_an[["specimenGroups"]]) & grepl("Initial Acute Leukemia Diagnosis", vb_an[["specimenGroups"]], fixed = TRUE)
subjects <- unique(vb_an[["dbgap_subject_id"]])
logmsg(paste0("Dedup: subjek unik di set analitik=", length(subjects)))
pick_one <- function(sid) {
  sub <- vb_an[vb_an[["dbgap_subject_id"]] == sid, ]
  cand <- sub[sub[["is_init"]] == TRUE, ]
  rule <- "init+earliest-time"
  if (nrow(cand) == 0L) { cand <- sub; rule <- "no-init+earliest-time" }
  tvals <- cand[["timeOfSampleCollectionRelativeToInclusion"]]
  if (all(is.na(tvals))) {
    pick_row <- cand[1L, ]
    rule <- paste0(rule, "+first-row(all-time-NA)")
    tmin <- NA_real_; n_tied <- NA_integer_
  } else {
    tmin <- min(tvals, na.rm = TRUE)
    cand_t <- cand[tvals == tmin, ]
    cand_t <- cand_t[is.na(cand_t[["timeOfSampleCollectionRelativeToInclusion"]]) == FALSE, ]
    pick_row <- cand_t[1L, ]
    n_tied <- nrow(cand_t)
    if (n_tied > 1L) rule <- paste0(rule, "+first-row(tie-n=", n_tied, ")")
  }
  sc_range <- if (nrow(sub) > 1L) diff(range(sub[["score4"]], na.rm = TRUE)) else 0
  data.frame(subject = sid, n_rows = nrow(sub), n_init = sum(sub[["is_init"]] == TRUE),
             min_time = tmin, n_tied_min_time = n_tied, rule = rule,
             picked_sample = pick_row[["dbgap_rnaseq_sample"]],
             picked_score4 = pick_row[["score4"]], score4_range_candidates = sc_range,
             picked_os_days = pick_row[["os_days"]], picked_os_event = pick_row[["os_event"]],
             stringsAsFactors = FALSE)
}
audit <- do.call(rbind, lapply(subjects, pick_one))
write.csv(audit, file.path(RES, "cox-validation3-beataml-subject-dedup-audit.csv"), row.names = FALSE)
dup_audit <- audit[audit[["n_rows"]] > 1L, ]
logmsg(paste0("Dedup: subjek dengan >1 baris=", nrow(dup_audit), " (baris ganda terbuang=", sum(audit[["n_rows"]]) - nrow(audit), ")"))
logmsg(paste0("Dedup: distribusi aturan: ", paste(names(table(audit[["rule"]])), table(audit[["rule"]]), sep = "=", collapse = ", ")))
logmsg(paste0("Dedup: subjek semua-waktu-NA (pakai baris pertama)=", sum(grepl("all-time-NA", audit[["rule"]]))))
logmsg(paste0("Dedup: subjek tanpa baris diagnosis awal=", sum(grepl("no-init", audit[["rule"]]))))
logmsg(paste0("Dedup: rentang score4 antar kandidat pada subjek ganda: median=", sprintf("%.4f", median(dup_audit[["score4_range_candidates"]])), "; maks=", sprintf("%.4f", max(dup_audit[["score4_range_candidates"]])), "; subjek dengan rentang >0.5: ", paste(dup_audit[["subject"]][dup_audit[["score4_range_candidates"]] > 0.5], collapse = ",")))
logmsg(paste0("Dedup: sampel terpilih subjek ganda: ", paste(dup_audit[["picked_sample"]], collapse = ",")))
# verifikasi: kovariat/OS identik antar baris dengan sampel RNA-seq sama
same_samp <- vb_an[duplicated(vb_an[["dbgap_rnaseq_sample"]]) | duplicated(vb_an[["dbgap_rnaseq_sample"]], fromLast = TRUE), ]
chk_os <- all(tapply(same_samp[["os_days"]], same_samp[["dbgap_rnaseq_sample"]], function(x) length(unique(x))) == 1)
chk_ev <- all(tapply(same_samp[["os_event"]], same_samp[["dbgap_rnaseq_sample"]], function(x) length(unique(x))) == 1)
logmsg(paste0("Verifikasi duplikat teknis (", nrow(same_samp), " baris, ", length(unique(same_samp[["dbgap_rnaseq_sample"]])), " sampel): os_days identik=", chk_os, "; os_event identik=", chk_ev))
vb_sub <- vb_an[match(audit[["picked_sample"]], vb_an[["dbgap_rnaseq_sample"]]), ]
# match() pada sampel: bila satu sampel muncul >1 baris, match ambil baris pertama sampel itu; pastikan subjeknya cocok
stopifnot(nrow(vb_sub) == 320, length(unique(vb_sub[["dbgap_subject_id"]])) == 320)
stopifnot(all(sort(vb_sub[["dbgap_subject_id"]]) == sort(subjects)))
logmsg(paste0("Set analitik level subjek: n=", nrow(vb_sub), "; events=", sum(vb_sub[["os_event"]] == 1), "; subjek unik=", length(unique(vb_sub[["dbgap_subject_id"]]))))
logmsg(paste0("Set analitik level subjek: usia median=", sprintf("%.1f", median(vb_sub[["age"]], na.rm = TRUE)), "; perempuan=", sum(tolower(vb_sub[["consensus_sex"]]) == "female", na.rm = TRUE)))

# ================= (3) Cox level subjek =================
cox_vb_sub <- fit_all(vb_sub)
rows_sub <- rows_from_fits(cox_vb_sub, "BeatAML2-subject")
write.csv(rows_sub, file.path(RES, "cox-validation3-beataml-subject.csv"), row.names = FALSE)
for (i in seq_len(nrow(rows_sub))) {
  logmsg(paste0("SUBJECT ", rows_sub[["model"]][i], ": HR=", sprintf("%.5f", rows_sub[["hr"]][i]),
                " 95%CI ", sprintf("%.5f", rows_sub[["l95"]][i]), "-", sprintf("%.5f", rows_sub[["u95"]][i]),
                " p=", sprintf("%.4g", rows_sub[["p"]][i]), " C=", sprintf("%.4f", rows_sub[["cindex"]][i]),
                " n=", rows_sub[["n"]][i], " E=", rows_sub[["nevents"]][i]))
}
# PH check level subjek (diagnostik)
for (nm in c("uni_score4", "modelA", "modelB")) {
  zph <- cox.zph(cox_vb_sub[[nm]])
  logmsg(paste0("SUBJECT PH ", nm, ": score4 p=", round(zph[["table"]]["score4_sd", "p"], 4), "; global p=", round(zph[["table"]]["GLOBAL", "p"], 4)))
}
# simpan frame analitik level subjek (audit)
keep_cols <- c("dbgap_subject_id", "dbgap_rnaseq_sample", "os_days", "os_event", "score4", "score4_sd",
               "score_lsc17", "score_s1", "score_s2", "score_nc", "score_dickson",
               "age", "logwbc", "eln", "sex_bin", "mut_npm1", "mut_flt3itd", "mut_tp53",
               "mut_runx1", "mut_asxl1", "kmt2a_r", "diseaseStageAtSpecimenCollection",
               "specimenGroups", "timeOfSampleCollectionRelativeToInclusion")
write.csv(vb_sub[, keep_cols], file.path(RES, "beataml-subject-analytic.csv"), row.names = FALSE)
logmsg("CSV ditulis: cox-validation3-beataml-subject.csv + dedup-audit + beataml-subject-analytic.csv")
logmsg("02C-SUBJECT-LEVEL DONE")
