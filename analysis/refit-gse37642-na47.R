# NOTE (repo adaptation, 2026-12-08): path constants adapted from muse-5
# absolute paths (/data/home/icksh-p1/...) to repo-relative paths.
# Logic unchanged. Original SHA256: c2a5d161f1c9c5d0fa04f9ead3c7a4d3c945a04c6fc6c3a363cf01fdc469fd82
# refit-gse37642-na47.R - Refit Model A GSE37642 tanpa 47 sampel RUNX1-unknown (V2-08 / R-12)
# Pekerja polesan ronde 3, 22 Nov 2026. Read-only terhadap data prep; menulis
# results/cox-validation1-gse37642-na47.csv + logs/refit-gse37642-na47.log di muse-5.
# Acuan: repair2-p1-gse37642.md seksi 5 (uji sensitivitas NA-excluded:
# HR 1.110, 95% CI 0.970-1.271, p=0.129, n=370, E=277) dan rumus persis
# 02c-survival.R L158-170. SD discovery 0.761525825582264 dari
# results/discovery-params.txt. Tanpa dollar-sign indexing (transport
# menelan $ telanjang); pakai [[]] di mana-mana.
BASE <- "data"
PROC <- file.path(BASE, "processed")
RES <- "out"
LOG <- "out/logs/refit-gse37642-na47.log"
if (file.exists(LOG)) file.remove(LOG)
logmsg <- function(msg) {
  line <- paste0("[", format(Sys.time(), "%H:%M:%S"), "] ", msg)
  cat(line, "\n")
  cat(line, "\n", file = LOG, append = TRUE)
}
suppressPackageStartupMessages(library(survival))
SD_DISC <- 0.761525825582264
# Cox wrapper: salinan persis cox_row dari 02c-survival.R L31-48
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
logmsg("REFIT-NA47 START")
obj376 <- readRDS(file.path(PROC, "gse37642-gpl96-prep.rds"))
v1 <- obj376[["clin"]]
v1[["os_time"]] <- v1[["os_days"]]
v1[["os_event"]] <- ifelse(tolower(v1[["os_status"]]) == "dead", 1, 0)
v1[["score4_sd"]] <- v1[["score4"]] / SD_DISC
v1[["runx1_mut_bin"]] <- ifelse(tolower(v1[["runx1_mut"]]) == "yes", 1, 0)
v1[["runx1t1_bin"]] <- ifelse(tolower(v1[["runx1t1_fus"]]) == "yes", 1, 0)
logmsg(paste0("raw n=", nrow(v1), "; runx1_mut NA-string=", sum(tolower(v1[["runx1_mut"]]) == "na"), "; No=", sum(tolower(v1[["runx1_mut"]]) == "no"), "; Yes=", sum(tolower(v1[["runx1_mut"]]) == "yes")))
logmsg(paste0("os_status NA-string=", sum(tolower(v1[["os_status"]]) == "na")))
# REPRO as-run Model A (harus cocok cox-validation1-gse37642.csv baris modelA)
fit_full <- coxph(Surv(os_time, os_event) ~ score4_sd + age + runx1_mut_bin + runx1t1_bin, data = v1)
r_full <- cox_row(fit_full, "score4_sd")
logmsg(paste0("REPRO as-run modelA: n=", r_full[["n"]], "; E=", r_full[["nevents"]], "; HR=", sprintf("%.6f", r_full[["hr"]]), "; l95=", sprintf("%.6f", r_full[["l95"]]), "; u95=", sprintf("%.6f", r_full[["u95"]]), "; p=", sprintf("%.6g", r_full[["p"]])))
stopifnot(r_full[["n"]] == 417)
stopifnot(r_full[["nevents"]] == 308)
stopifnot(abs(r_full[["hr"]] - 1.13794321457026) < 1e-6)
stopifnot(abs(r_full[["p"]] - 0.0376685992222344) < 1e-6)
logmsg("REPRO as-run PASS (cocok CSV modelA sampai 6 desimal)")
# NA-excluded: buang 47 baris RUNX1-unknown (string NA)
v1x <- v1[tolower(v1[["runx1_mut"]]) != "na", ]
logmsg(paste0("NA-excluded rows=", nrow(v1x), "; runx1 Yes=", sum(v1x[["runx1_mut_bin"]] == 1), "; No=", sum(v1x[["runx1_mut_bin"]] == 0)))
fit_na <- coxph(Surv(os_time, os_event) ~ score4_sd + age + runx1_mut_bin + runx1t1_bin, data = v1x)
r_na <- cox_row(fit_na, "score4_sd")
r_na[["model"]] <- "modelA_NAexcl"
r_na[["endpoint"]] <- "OS"
r_na[["cohort"]] <- "GSE37642-GPL96"
logmsg(paste0("NA-EXCLUDED modelA: n=", r_na[["n"]], "; E=", r_na[["nevents"]], "; HR=", sprintf("%.6f", r_na[["hr"]]), "; l95=", sprintf("%.6f", r_na[["l95"]]), "; u95=", sprintf("%.6f", r_na[["u95"]]), "; p=", sprintf("%.6g", r_na[["p"]]), "; cindex=", sprintf("%.6f", r_na[["cindex"]])))
stopifnot(r_na[["n"]] == 370)
stopifnot(r_na[["nevents"]] == 277)
stopifnot(abs(round(r_na[["hr"]], 2) - 1.11) < 1e-9)
stopifnot(abs(round(r_na[["p"]], 2) - 0.13) < 1e-9)
write.csv(r_na, file.path(RES, "cox-validation1-gse37642-na47.csv"), row.names = FALSE)
logmsg("WROTE results/cox-validation1-gse37642-na47.csv")
logmsg("REFIT-NA47 DONE")
