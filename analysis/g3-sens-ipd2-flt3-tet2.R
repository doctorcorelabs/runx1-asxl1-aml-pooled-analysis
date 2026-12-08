# NOTE (repo adaptation, 2026-12-08): path constants adapted from muse-5
# absolute paths (/data/home/icksh-p1/...) to repo-relative paths.
# Logic unchanged. Original SHA256: 90175b7ef0dba7832e361e670c046abfaa436628a3bec9e9b4a4026b5b08b4b3
# G3-SENS-IPD2-FLT3 (R): Cox IPD-2 terstratifikasi FLT3-ITD + cox.zph km + rank
# Model: Surv(time, event) ~ eksposur + age + npm1 + tp53 + strata(cohort) + strata(flt3)
# Data: g3-sens-ipd2-flt3-ipd.csv (kasus lengkap IPD-2, n=1999, E=1150).
# cox.zph default R memakai transformasi km; rank sebagai pembanding.
# Indeks numerik dipakai untuk kolom summary (bukan nama) agar tahan versi.
suppressMessages(library(survival))
OUT <- "out/g3-repl-tet2-20261208"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
ipd <- read.csv(paste0(OUT, "g3-sens-ipd2-flt3-ipd.csv"))
ipd[["cohort"]] <- factor(ipd[["cohort"]])
ipd[["flt3"]] <- factor(ipd[["flt3"]])
con <- file(paste0(OUT, "g3-sens-ipd2-flt3-R.log"), open = "wt")
w <- function(...) { s <- paste0(...); cat(s, "\n"); writeLines(s, con) }
w("G3-SENS-IPD2-FLT3-R dimulai")
w("R ", R.version.string, " survival ", as.character(packageVersion("survival")))
w("IPD: n=", nrow(ipd), " E=", sum(ipd[["event"]]))
w("FLT3-ITD: mut=", sum(ipd[["flt3"]] == 1), " wt=", sum(ipd[["flt3"]] == 0))
rows <- list()
for (ex in c("runx1", "asxl1", "either")) {
  f <- as.formula(paste0("Surv(time, event) ~ ", ex, " + age + npm1 + tp53 + strata(cohort) + strata(flt3)"))
  fit <- coxph(f, data = ipd)
  s <- summary(fit)
  co <- s[["coefficients"]][ex, ]
  hr <- exp(co[1])
  lo <- exp(co[1] - 1.96 * co[3])
  hi <- exp(co[1] + 1.96 * co[3])
  p <- co[5]
  zkm <- cox.zph(fit)
  zrk <- cox.zph(fit, transform = "rank")
  tkm <- zkm[["table"]]
  trk <- zrk[["table"]]
  gkm <- nrow(tkm)
  grk <- nrow(trk)
  rkm <- match(ex, rownames(tkm))
  rrk <- match(ex, rownames(trk))
  w("R-FIT ", ex, ": n=", fit[["n"]], " nevent=", fit[["nevent"]],
    " HR=", sprintf("%.4f", hr),
    " (", sprintf("%.4f", lo), "-", sprintf("%.4f", hi),
    ") p=", format(p, digits = 4))
  w("  PH km: global chi2=", sprintf("%.3f", tkm[gkm, 1]),
    " df=", tkm[gkm, 2], " p=", format(tkm[gkm, 3], digits = 4),
    " | eksposur p=", format(tkm[rkm, 3], digits = 4))
  w("  PH rank: global chi2=", sprintf("%.3f", trk[grk, 1]),
    " df=", trk[grk, 2], " p=", format(trk[grk, 3], digits = 4),
    " | eksposur p=", format(trk[rrk, 3], digits = 4))
  writeLines(c(paste0("  zph-km ", ex, ":"), capture.output(zkm)), con)
  writeLines(c(paste0("  zph-rank ", ex, ":"), capture.output(zrk)), con)
  rows[[ex]] <- data.frame(model = "IPD-2-stratFLT3-R", exposure = ex,
    n = fit[["n"]], E = fit[["nevent"]],
    HR = hr, lo = lo, hi = hi, p = p,
    ph_km_global_chi2 = tkm[gkm, 1],
    ph_km_global_df = tkm[gkm, 2],
    ph_km_global_p = tkm[gkm, 3],
    ph_km_exp_p = tkm[rkm, 3],
    ph_rank_global_chi2 = trk[grk, 1],
    ph_rank_global_df = trk[grk, 2],
    ph_rank_global_p = trk[grk, 3],
    ph_rank_exp_p = trk[rrk, 3], stringsAsFactors = FALSE)
}
out <- do.call(rbind, rows)
write.csv(out, paste0(OUT, "g3-sens-ipd2-flt3-R.csv"), row.names = FALSE)
w("G3-SENS-IPD2-FLT3-R SELESAI")
close(con)
