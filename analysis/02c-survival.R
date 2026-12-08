# NOTE (repo adaptation, 2026-12-08): path constants adapted from muse-5
# absolute paths (/data/home/icksh-p1/...) to repo-relative paths.
# Logic unchanged. Original SHA256: e4639282128fdb881a10d973d838310d307831b2b716864f53b8aed06d789498
# 02c-survival: primary + validation Cox/KM analysis (Proyek 1, protokol v1.0 + D-03)
# Discovery: GSE146173 AMLCG-2008 (n=205). Validations: GSE37642-GPL96, TCGA-LAML, Beat AML 2.0.
# No dollar-sign indexing in this file (transport strips bare dollar vars); use [[]] everywhere.
BASE <- "data"
PROC <- file.path(BASE, "processed")
RES <- "out"
FIG <- "figures"
dir.create(RES, showWarnings = FALSE, recursive = TRUE)
dir.create(FIG, showWarnings = FALSE, recursive = TRUE)
LOG <- "out/logs/stage2c-survival.log"
logmsg <- function(msg) {
  line <- paste0("[", format(Sys.time(), "%H:%M:%S"), "] ", msg)
  cat(line, "\n")
  cat(line, "\n", file = LOG, append = TRUE)
}
suppressPackageStartupMessages(library(survival))
suppressPackageStartupMessages(library(survminer))
GENES4 <- c("HOXA9", "MEIS1", "PBX3", "CDK6")
zscore_set <- function(mat, genes) {
  gg <- intersect(genes, rownames(mat))
  if (length(gg) == 0) return(rep(NA_real_, ncol(mat)))
  sub <- mat[gg, , drop = FALSE]
  z <- t(apply(sub, 1, function(r) { s <- sd(r, na.rm = TRUE); if (is.na(s) || s == 0) rep(0, length(r)) else (r - mean(r, na.rm = TRUE)) / s }))
  colMeans(z, na.rm = TRUE)
}
# Cox wrapper: returns one-row summary for a fitted model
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
# KM plot (median split) + save
km_plot <- function(df, time_col, event_col, score_col, cut, title, fname) {
  d <- df[!is.na(df[[time_col]]) & !is.na(df[[event_col]]) & !is.na(df[[score_col]]), ]
  if (nrow(d) < 20 || length(unique(d[[event_col]])) < 2) { logmsg(paste0("KM skip ", fname, ": n=", nrow(d))); return(NULL) }
  d[["grp"]] <- ifelse(d[[score_col]] >= cut, "High", "Low")
  f <- as.formula(paste0("Surv(", time_col, ", ", event_col, ") ~ grp"))
  fit <- do.call(survfit, list(formula = f, data = d))
  png(file.path(FIG, fname), width = 900, height = 700)
  print(ggsurvplot(fit, data = d, pval = TRUE, risk.table = TRUE, title = title, legend.labs = c("Low", "High"), palette = c("#1F77B4", "#D62728")))
  dev.off()
  logmsg(paste0("KM saved: ", fname, " (n=", nrow(d), ", High=", sum(d[["grp"]] == "High"), ", Low=", sum(d[["grp"]] == "Low"), ")"))
  return(fit)
}
logmsg("02c-survival START")
# ================= DISCOVERY: GSE146173 AMLCG-2008 =================
obj146 <- readRDS(file.path(PROC, "gse146173-prep.rds"))
logcpm <- obj146[["logcpm"]]
clin146 <- obj146[["clin"]]
disc_idx <- clin146[["study"]] == "AMLCG-2008"
disc <- clin146[disc_idx, ]
disc_mat <- logcpm[, disc[["gsm"]], drop = FALSE]
logmsg(paste0("Discovery: AMLCG-2008 n=", nrow(disc), "; mat genes=", nrow(disc_mat)))
# recompute scores WITHIN discovery subset (protocol: z per cohort)
disc[["score4"]] <- zscore_set(disc_mat, GENES4)
disc[["score_s1"]] <- zscore_set(disc_mat, c(GENES4, "MEF2C", "FLT3", "JMJD1C", "SENP6", "LAMP5"))
disc[["score_s2"]] <- zscore_set(disc_mat, c(GENES4, "MEF2C", "JMJD1C", "FLT3", "BCL2", "HOXA10", "REEP3"))
disc[["score_nc"]] <- zscore_set(disc_mat, c("ITGAM", "LYZ", "CD14"))
disc[["score_dickson"]] <- zscore_set(disc_mat, c("HOXA6", "HOXA9", "PBX3", "MEIS1"))
CUT_DISC <- median(disc[["score4"]], na.rm = TRUE)
SD_DISC <- sd(disc[["score4"]], na.rm = TRUE)
disc[["score4_sd"]] <- disc[["score4"]] / SD_DISC
disc[["score4_grp"]] <- ifelse(disc[["score4"]] >= CUT_DISC, "High", "Low")
logmsg(paste0("Discovery cutpoint (median score4): ", round(CUT_DISC, 4), "; SD: ", round(SD_DISC, 4)))
writeLines(c(paste0("cut_discovery_median=", CUT_DISC), paste0("sd_discovery=", SD_DISC)), file.path(RES, "discovery-params.txt"))
# survival + covariates
disc[["os_time"]] <- disc[["overall_survival__days_"]]
disc[["os_event"]] <- ifelse(tolower(disc[["life_status"]]) == "dead", 1, 0)
disc[["efs_time"]] <- disc[["event_free_survival__days_"]]
disc[["efs_event"]] <- ifelse(tolower(disc[["event_efs"]]) == "yes", 1, 0)
disc[["age"]] <- disc[["age__years_"]]
disc[["logwbc"]] <- log(as.numeric(disc[["wbc"]]))
disc[["eln"]] <- factor(disc[["eln2017"]], levels = c("Favorable", "Intermediate", "Adverse"))
bin_mut <- function(v) {
  if (is.null(v)) return(NULL)
  if (is.numeric(v)) return(ifelse(v %in% c(0, 1), v, NA_real_))
  lv <- tolower(as.character(v))
  out <- rep(NA_real_, length(v))
  out[grepl("mut|pos|yes|1", lv) & !grepl("wild|neg|no|wt", lv)] <- 1
  out[grepl("wild|neg|no|^wt$|^0$", lv)] <- 0
  return(out)
}
MUTS <- c("npm1", "flt3_itd", "flt3_tkd", "dnmt3a", "idh1", "idh2", "tet2", "tp53", "runx1", "asxl1")
for (m in MUTS) {
  if (m %in% colnames(disc)) {
    disc[[paste0("mut_", m)]] <- bin_mut(disc[[m]])
    logmsg(paste0("Discovery ", m, ": ", paste(names(table(disc[[m]], useNA = "ifany")), table(disc[[m]], useNA = "ifany"), sep = "=", collapse = ", "), " -> mut1=", sum(disc[[paste0("mut_", m)]] == 1, na.rm = TRUE)))
  }
}
disc[["mut_kmt2a"]] <- disc[["kmt2a_r"]]
# --- Cox discovery OS ---
cox_disc <- list()
f_uni <- Surv(os_time, os_event) ~ score4_sd
cox_disc[["uni_score4"]] <- coxph(f_uni, data = disc)
cox_disc[["uni_score4_grp"]] <- coxph(Surv(os_time, os_event) ~ score4_grp, data = disc)
cox_disc[["modelA"]] <- coxph(Surv(os_time, os_event) ~ score4_sd + age + logwbc + eln, data = disc)
cox_disc[["modelB"]] <- coxph(Surv(os_time, os_event) ~ score4_sd + age + logwbc + mut_npm1 + mut_flt3_itd + mut_dnmt3a + mut_idh1 + mut_idh2 + mut_tet2 + mut_tp53 + mut_runx1 + mut_asxl1 + mut_kmt2a, data = disc)
cox_disc[["uni_s1"]] <- coxph(Surv(os_time, os_event) ~ I(score_s1 / sd(score_s1, na.rm = TRUE)), data = disc)
cox_disc[["uni_s2"]] <- coxph(Surv(os_time, os_event) ~ I(score_s2 / sd(score_s2, na.rm = TRUE)), data = disc)
cox_disc[["uni_nc"]] <- coxph(Surv(os_time, os_event) ~ I(score_nc / sd(score_nc, na.rm = TRUE)), data = disc)
cox_disc[["uni_dickson"]] <- coxph(Surv(os_time, os_event) ~ I(score_dickson / sd(score_dickson, na.rm = TRUE)), data = disc)
cox_disc[["uni_lsc17"]] <- coxph(Surv(os_time, os_event) ~ I(score_lsc17 / sd(score_lsc17, na.rm = TRUE)), data = disc)
# EFS univariable + Model A
cox_disc[["efs_uni"]] <- coxph(Surv(efs_time, efs_event) ~ score4_sd, data = disc)
cox_disc[["efs_modelA"]] <- coxph(Surv(efs_time, efs_event) ~ score4_sd + age + logwbc + eln, data = disc)
rows_disc <- do.call(rbind, lapply(names(cox_disc), function(nm) {
  fit <- cox_disc[[nm]]
  term <- if (nm %in% c("uni_score4", "modelA", "modelB", "efs_uni", "efs_modelA")) "score4_sd" else if (nm == "uni_score4_grp") "score4_grpLow" else "I(score_s1/sd(score_s1, na.rm = TRUE))"
  r <- cox_row(fit, term)
  if (is.null(r)) { # fallback: first score-like term
    terms_all <- rownames(summary(fit)[["coefficients"]])
    cand <- grep("score", terms_all, value = TRUE)[1]
    r <- cox_row(fit, cand)
  }
  if (is.null(r)) return(NULL)
  r[["model"]] <- nm
  r[["endpoint"]] <- ifelse(grepl("^efs", nm), "EFS", "OS")
  return(r)
}))
write.csv(rows_disc, file.path(RES, "cox-discovery.csv"), row.names = FALSE)
logmsg(paste0("Discovery Cox done: ", nrow(rows_disc), " rows"))
# PH check
for (nm in c("uni_score4", "modelA", "modelB")) {
  zph <- cox.zph(cox_disc[[nm]])
  logmsg(paste0("Discovery PH ", nm, ": score4 p=", round(zph[["table"]]["score4_sd", "p"], 4), "; global p=", round(zph[["table"]]["GLOBAL", "p"], 4)))
}
# KM OS + EFS
km_plot(disc, "os_time", "os_event", "score4", CUT_DISC, "Discovery GSE146173 AMLCG-2008: OS by 4-gene score (median split)", "km-discovery-os.png")
km_plot(disc, "efs_time", "efs_event", "score4", CUT_DISC, "Discovery GSE146173 AMLCG-2008: EFS by 4-gene score (median split)", "km-discovery-efs.png")
# score distribution by mutation (Wilcoxon)
dist_rows <- do.call(rbind, lapply(c(paste0("mut_", MUTS), "mut_kmt2a"), function(mv) {
  if (!mv %in% colnames(disc)) return(NULL)
  d2 <- disc[!is.na(disc[[mv]]) & !is.na(disc[["score4"]]), ]
  if (nrow(d2) < 10 || length(unique(d2[[mv]])) < 2) return(NULL)
  w <- wilcox.test(score4 ~ d2[[mv]], data = d2)
  data.frame(variable = mv, n_mut = sum(d2[[mv]] == 1), n_wt = sum(d2[[mv]] == 0), median_mut = median(d2[["score4"]][d2[[mv]] == 1]), median_wt = median(d2[["score4"]][d2[[mv]] == 0]), p_wilcox = w[["p.value"]], stringsAsFactors = FALSE)
}))
write.csv(dist_rows, file.path(RES, "score-by-mutation-discovery.csv"), row.names = FALSE)
logmsg("Discovery score-by-mutation done")
# interaction score x NPM1
fit_int <- coxph(Surv(os_time, os_event) ~ score4_sd * mut_npm1 + age + logwbc + eln, data = disc)
fit_noint <- coxph(Surv(os_time, os_event) ~ score4_sd + mut_npm1 + age + logwbc + eln, data = disc)
lrt <- anova(fit_noint, fit_int)
logmsg(paste0("Discovery score x NPM1 interaction LRT p=", round(as.numeric(lrt[2, 4]), 4)))
saveRDS(disc, file.path(RES, "discovery-analysis.rds"))
logmsg("DISCOVERY DONE")
# ================= VALIDATION 1: GSE37642-GPL96 =================
obj376 <- readRDS(file.path(PROC, "gse37642-gpl96-prep.rds"))
v1 <- obj376[["clin"]]
v1[["os_time"]] <- v1[["os_days"]]
v1[["os_event"]] <- ifelse(tolower(v1[["os_status"]]) == "dead", 1, 0)
v1[["score4_sd"]] <- v1[["score4"]] / SD_DISC
v1[["runx1_mut_bin"]] <- ifelse(tolower(v1[["runx1_mut"]]) == "yes", 1, 0)
v1[["runx1t1_bin"]] <- ifelse(tolower(v1[["runx1t1_fus"]]) == "yes", 1, 0)
cox_v1 <- list()
cox_v1[["uni_score4"]] <- coxph(Surv(os_time, os_event) ~ score4_sd, data = v1)
cox_v1[["uni_score4_grp"]] <- coxph(Surv(os_time, os_event) ~ I(ifelse(score4 >= CUT_DISC, "High", "Low")), data = v1)
cox_v1[["modelA"]] <- coxph(Surv(os_time, os_event) ~ score4_sd + age + runx1_mut_bin + runx1t1_bin, data = v1)
cox_v1[["uni_s1"]] <- coxph(Surv(os_time, os_event) ~ I(score_s1 / sd(score_s1, na.rm = TRUE)), data = v1)
cox_v1[["uni_s2"]] <- coxph(Surv(os_time, os_event) ~ I(score_s2 / sd(score_s2, na.rm = TRUE)), data = v1)
cox_v1[["uni_nc"]] <- coxph(Surv(os_time, os_event) ~ I(score_nc / sd(score_nc, na.rm = TRUE)), data = v1)
cox_v1[["uni_dickson"]] <- coxph(Surv(os_time, os_event) ~ I(score_dickson / sd(score_dickson, na.rm = TRUE)), data = v1)
cox_v1[["uni_lsc17"]] <- coxph(Surv(os_time, os_event) ~ I(score_lsc17 / sd(score_lsc17, na.rm = TRUE)), data = v1)
rows_v1 <- do.call(rbind, lapply(names(cox_v1), function(nm) {
  fit <- cox_v1[[nm]]
  terms_all <- rownames(summary(fit)[["coefficients"]])
  cand <- grep("score", terms_all, value = TRUE)[1]
  r <- cox_row(fit, cand)
  if (is.null(r)) return(NULL)
  r[["model"]] <- nm; r[["endpoint"]] <- "OS"; r[["cohort"]] <- "GSE37642-GPL96"
  return(r)
}))
write.csv(rows_v1, file.path(RES, "cox-validation1-gse37642.csv"), row.names = FALSE)
km_plot(v1, "os_time", "os_event", "score4", CUT_DISC, "Validation 1 GSE37642-GPL96: OS by 4-gene score (discovery median)", "km-validation1-os.png")
logmsg(paste0("Validation 1 done: n=", nrow(v1), "; OS events=", sum(v1[["os_event"]] == 1, na.rm = TRUE)))
# ================= VALIDATION 2: TCGA-LAML =================
objT <- readRDS(file.path(PROC, "tcga-prep.rds"))
vt <- objT[["clin"]]
vt[["os_time"]] <- vt[["os_days"]]
vt[["os_event"]] <- ifelse(tolower(vt[["os_status"]]) == "dead", 1, 0)
vt[["score4_sd"]] <- vt[["score4"]] / SD_DISC
vt[["sex_bin"]] <- ifelse(tolower(vt[["sex"]]) == "male", 1, 0)
mut_cols <- c("NPM1", "FLT3", "DNMT3A", "IDH1", "IDH2", "TP53", "RUNX1", "ASXL1", "KRAS", "NRAS", "PTPN11", "CEBPA")
for (mc in mut_cols) {
  if (mc %in% colnames(vt)) vt[[paste0("mut_", tolower(mc))]] <- suppressWarnings(as.numeric(vt[[mc]]))
}
cox_vt <- list()
cox_vt[["uni_score4"]] <- coxph(Surv(os_time, os_event) ~ score4_sd, data = vt)
cox_vt[["uni_score4_grp"]] <- coxph(Surv(os_time, os_event) ~ I(ifelse(score4 >= CUT_DISC, "High", "Low")), data = vt)
cox_vt[["modelA"]] <- coxph(Surv(os_time, os_event) ~ score4_sd + age + sex_bin, data = vt)
cox_vt[["modelB"]] <- coxph(Surv(os_time, os_event) ~ score4_sd + age + sex_bin + mut_npm1 + mut_flt3 + mut_dnmt3a + mut_idh1 + mut_idh2 + mut_tp53 + mut_runx1 + mut_asxl1 + mut_kras + mut_nras + mut_ptpn11 + mut_cebpa, data = vt)
cox_vt[["uni_s1"]] <- coxph(Surv(os_time, os_event) ~ I(score_s1 / sd(score_s1, na.rm = TRUE)), data = vt)
cox_vt[["uni_s2"]] <- coxph(Surv(os_time, os_event) ~ I(score_s2 / sd(score_s2, na.rm = TRUE)), data = vt)
cox_vt[["uni_nc"]] <- coxph(Surv(os_time, os_event) ~ I(score_nc / sd(score_nc, na.rm = TRUE)), data = vt)
cox_vt[["uni_dickson"]] <- coxph(Surv(os_time, os_event) ~ I(score_dickson / sd(score_dickson, na.rm = TRUE)), data = vt)
cox_vt[["uni_lsc17"]] <- coxph(Surv(os_time, os_event) ~ I(score_lsc17 / sd(score_lsc17, na.rm = TRUE)), data = vt)
rows_vt <- do.call(rbind, lapply(names(cox_vt), function(nm) {
  fit <- cox_vt[[nm]]
  terms_all <- rownames(summary(fit)[["coefficients"]])
  cand <- grep("score", terms_all, value = TRUE)[1]
  r <- cox_row(fit, cand)
  if (is.null(r)) return(NULL)
  r[["model"]] <- nm; r[["endpoint"]] <- "OS"; r[["cohort"]] <- "TCGA-LAML"
  return(r)
}))
write.csv(rows_vt, file.path(RES, "cox-validation2-tcga.csv"), row.names = FALSE)
km_plot(vt, "os_time", "os_event", "score4", CUT_DISC, "Validation 2 TCGA-LAML: OS by 4-gene score (discovery median)", "km-validation2-os.png")
logmsg(paste0("Validation 2 done: n=", nrow(vt), "; OS events=", sum(vt[["os_event"]] == 1, na.rm = TRUE)))
# ================= VALIDATION 3: Beat AML 2.0 =================
beat_clin <- read.csv(file.path(PROC, "beataml-prep.csv"), stringsAsFactors = FALSE, check.names = FALSE)
beat_genes <- read.csv(file.path(PROC, "beataml-genes.csv"), row.names = 1, check.names = FALSE)
logmsg(paste0("BeatAML: prep rows=", nrow(beat_clin), "; genes mat=", paste(dim(beat_genes), collapse = " x ")))
logmsg(paste0("BeatAML used_manuscript_analyses: ", paste(names(table(beat_clin[["used_manuscript_analyses"]], useNA = "ifany")), table(beat_clin[["used_manuscript_analyses"]], useNA = "ifany"), sep = "=", collapse = ", ")))
logmsg(paste0("BeatAML isDenovo: ", paste(names(table(beat_clin[["isDenovo"]], useNA = "ifany")), table(beat_clin[["isDenovo"]], useNA = "ifany"), sep = "=", collapse = ", ")))
# scores from gene matrix (z within BeatAML RNA-seq samples)
bg <- as.matrix(beat_genes)
rownames(bg) <- sub("\\..*$", "", rownames(bg))
bg_scores <- data.frame(sample = colnames(bg), stringsAsFactors = FALSE)
bg_scores[["score4"]] <- zscore_set(bg, GENES4)
bg_scores[["score_s1"]] <- zscore_set(bg, c(GENES4, "MEF2C", "FLT3", "JMJD1C", "SENP6", "LAMP5"))
bg_scores[["score_s2"]] <- zscore_set(bg, c(GENES4, "MEF2C", "JMJD1C", "FLT3", "BCL2", "HOXA10", "REEP3"))
bg_scores[["score_nc"]] <- zscore_set(bg, c("ITGAM", "LYZ", "CD14"))
bg_scores[["score_dickson"]] <- zscore_set(bg, c("HOXA6", "HOXA9", "PBX3", "MEIS1"))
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
# analytic set: de novo, OS known, score known
vb_an <- vb[tolower(as.character(vb[["isDenovo"]])) %in% c("true", "1") & !is.na(vb[["os_days"]]) & !is.na(vb[["os_event"]]) & !is.na(vb[["score4"]]), ]
logmsg(paste0("BeatAML analytic set (de novo + OS + score): n=", nrow(vb_an), "; events=", sum(vb_an[["os_event"]] == 1)))
cox_vb <- list()
cox_vb[["uni_score4"]] <- coxph(Surv(os_days, os_event) ~ score4_sd, data = vb_an)
cox_vb[["uni_score4_grp"]] <- coxph(Surv(os_days, os_event) ~ I(ifelse(score4 >= CUT_DISC, "High", "Low")), data = vb_an)
cox_vb[["modelA"]] <- coxph(Surv(os_days, os_event) ~ score4_sd + age + logwbc + eln, data = vb_an)
cox_vb[["modelB"]] <- coxph(Surv(os_days, os_event) ~ score4_sd + age + logwbc + mut_npm1 + mut_flt3itd + mut_tp53 + mut_runx1 + mut_asxl1 + kmt2a_r, data = vb_an)
cox_vb[["uni_s1"]] <- coxph(Surv(os_days, os_event) ~ I(score_s1 / sd(score_s1, na.rm = TRUE)), data = vb_an)
cox_vb[["uni_s2"]] <- coxph(Surv(os_days, os_event) ~ I(score_s2 / sd(score_s2, na.rm = TRUE)), data = vb_an)
cox_vb[["uni_nc"]] <- coxph(Surv(os_days, os_event) ~ I(score_nc / sd(score_nc, na.rm = TRUE)), data = vb_an)
cox_vb[["uni_dickson"]] <- coxph(Surv(os_days, os_event) ~ I(score_dickson / sd(score_dickson, na.rm = TRUE)), data = vb_an)
rows_vb <- do.call(rbind, lapply(names(cox_vb), function(nm) {
  fit <- cox_vb[[nm]]
  terms_all <- rownames(summary(fit)[["coefficients"]])
  cand <- grep("score", terms_all, value = TRUE)[1]
  r <- cox_row(fit, cand)
  if (is.null(r)) return(NULL)
  r[["model"]] <- nm; r[["endpoint"]] <- "OS"; r[["cohort"]] <- "BeatAML2"
  return(r)
}))
write.csv(rows_vb, file.path(RES, "cox-validation3-beataml.csv"), row.names = FALSE)
km_plot(vb_an, "os_days", "os_event", "score4", CUT_DISC, "Validation 3 Beat AML 2.0: OS by 4-gene score (discovery median)", "km-validation3-os.png")
logmsg("Validation 3 done")
# --- venetoclax (BeatAML ex vivo, primary) ---
ven_df <- vb_an[!is.na(vb_an[["ven_auc"]]) & !is.na(vb_an[["score4"]]), ]
sp <- cor.test(ven_df[["score4"]], ven_df[["ven_auc"]], method = "spearman")
logmsg(paste0("Venetoclax BeatAML: n=", nrow(ven_df), "; Spearman rho=", round(sp[["estimate"]], 3), "; p=", signif(sp[["p.value"]], 3), " (AUC higher = less responsive)"))
ven_out <- data.frame(cohort = "BeatAML2", endpoint = "venetoclax_AUC", n = nrow(ven_df), spearman_rho = sp[["estimate"]], p = sp[["p.value"]], stringsAsFactors = FALSE)
write.csv(ven_out, file.path(RES, "venetoclax-beataml.csv"), row.names = FALSE)
png(file.path(FIG, "venetoclax-beataml.png"), width = 800, height = 600)
plot(ven_df[["score4"]], ven_df[["ven_auc"]], xlab = "4-gene score (z)", ylab = "Venetoclax AUC (higher = less responsive)", main = "Beat AML 2.0: 4-gene score vs venetoclax ex vivo AUC", pch = 16, col = rgb(0.1, 0.3, 0.6, 0.5))
abline(lm(ven_auc ~ score4, data = ven_df), col = "red", lwd = 2)
dev.off()
logmsg("Venetoclax plot saved")
# ================= ASIAN SENSITIVITY: GSE71014 =================
obj710 <- readRDS(file.path(PROC, "gse71014-prep.rds"))
v710 <- obj710[["clin"]]
v710[["os_time"]] <- v710[["os_days"]]
ev710 <- v710[["os_status"]]
ev_chr <- as.character(ev710)
ev_num <- suppressWarnings(as.numeric(sub("^.*: *", "", ev_chr)))
v710[["os_event"]] <- ifelse(!is.na(ev_num), ev_num, ifelse(tolower(ev_chr) %in% c("dead", "1", "yes"), 1, 0))
v710[["score4_sd"]] <- v710[["score4"]] / SD_DISC
cox710 <- coxph(Surv(os_time, os_event) ~ score4_sd, data = v710)
r710 <- cox_row(cox710, "score4_sd")
r710[["model"]] <- "uni_score4"; r710[["endpoint"]] <- "OS"; r710[["cohort"]] <- "GSE71014-Taiwan"
write.csv(r710, file.path(RES, "cox-asian-gse71014.csv"), row.names = FALSE)
km_plot(v710, "os_time", "os_event", "score4", CUT_DISC, "Asian sensitivity GSE71014 (Taiwan): OS by 4-gene score", "km-asian-gse71014-os.png")
logmsg(paste0("Asian sensitivity done: n=", nrow(v710), "; events=", sum(v710[["os_event"]] == 1, na.rm = TRUE)))
# ================= GSE6891 score distribution (no survival) =================
obj6891 <- readRDS(file.path(PROC, "gse6891-prep.rds"))
g6891 <- obj6891[["clin"]]
dist6891 <- do.call(rbind, lapply(c("npm1", "flt3_itd", "karyotype", "risk"), function(vv) {
  if (!vv %in% colnames(g6891)) return(NULL)
  d2 <- g6891[!is.na(g6891[[vv]]) & !is.na(g6891[["score4"]]), ]
  lv <- unique(d2[[vv]])
  if (length(lv) < 2) return(NULL)
  data.frame(variable = vv, level = lv, n = as.numeric(table(d2[[vv]])[lv]), median_score4 = as.numeric(tapply(d2[["score4"]], d2[[vv]], median, na.rm = TRUE)[lv]), stringsAsFactors = FALSE)
}))
write.csv(dist6891, file.path(RES, "score-distribution-gse6891.csv"), row.names = FALSE)
logmsg("GSE6891 distribution done")
# ================= session info + DONE =================
writeLines(capture.output(sessionInfo()), file.path(RES, "session-info.txt"))
logmsg("02C-SURVIVAL DONE")
