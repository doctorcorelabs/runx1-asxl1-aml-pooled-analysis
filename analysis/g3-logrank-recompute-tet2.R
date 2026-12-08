#!/usr/bin/env Rscript
# NOTE (repo adaptation, 2026-12-08): path constants adapted from muse-5
# absolute paths (/data/home/icksh-p1/...) to repo-relative paths.
# Logic unchanged. Original SHA256: 07e7f1c986511f5c9714203dc0a0114b18ab0b26c2ccc80ce8208c8b1f714340
# G3-KM-RECOMPUTE-TET2 (silang R): hitung ulang logrank Gate 3 pasca
# TET2-rebuild dari IPD mentah dengan R survival::survdiff (rho = 0).
# Mesin BERBEDA dari implementasi asal (Python lifelines).
#
# Input : g3-ipd-pooled4.csv dan g3-ipd-pooled3.csv
#         (cohort,time,event,geno,either) dari skrip Python recompute.
# Output: g3-logrank-R.csv (cohort,comparison,test_statistic,p,df,n,events)
#         g3-logrank-R.log
# 0 em dash. 8 Des 2026.
options(digits = 17)
suppressMessages(library(survival))
workdir <- "out/g3-km-recompute-tet2-20261208"
dir.create(workdir, showWarnings = FALSE, recursive = TRUE)
logf <- file(file.path(workdir, "g3-logrank-R.log"), open = "wt")
logline <- function(...) {
  s <- paste(..., sep = " ")
  cat(s, "\n", sep = "")
  cat(s, "\n", file = logf, sep = "")
  flush(logf)
}
logline("R:", R.version.string)
logline("survival:", as.character(packageVersion("survival")))
ipd4 <- read.csv(file.path(workdir, "g3-ipd-pooled4.csv"),
                 stringsAsFactors = FALSE)
ipd3 <- read.csv(file.path(workdir, "g3-ipd-pooled3.csv"),
                 stringsAsFactors = FALSE)
logline("ipd pooled-4 baris:", nrow(ipd4))
logline("ipd pooled-3 baris:", nrow(ipd3))
stopifnot(all(ipd4[["event"]] %in% c(0, 1)))
stopifnot(all(ipd4[["geno"]] %in% c(0, 1, 2, 3)))
stopifnot(all(ipd4[["either"]] %in% c(0, 1)))
stopifnot(all(!is.na(ipd4[["time"]]) & !is.na(ipd4[["event"]])))
stopifnot(all(ipd3[["event"]] %in% c(0, 1)))
frames <- list(
  list(key = "GSE146173", df = ipd4[ipd4[["cohort"]] == "GSE146173", ]),
  list(key = "TCGA-A", df = ipd4[ipd4[["cohort"]] == "TCGA-A", ]),
  list(key = "BeatAML-baris", df = ipd4[ipd4[["cohort"]] == "BeatAML-baris", ]),
  list(key = "AMLSG", df = ipd4[ipd4[["cohort"]] == "AMLSG", ]),
  list(key = "pooled-3-kohort", df = ipd3),
  list(key = "pooled-4-kohort", df = ipd4)
)
rows <- list()
for (fr in frames) {
  df <- fr[["df"]]
  n <- nrow(df)
  ev <- sum(df[["event"]])
  s4 <- survdiff(Surv(time, event) ~ factor(geno, levels = c(0, 1, 2, 3)),
                 data = df, rho = 0)
  chi4 <- as.numeric(s4[["chisq"]])
  p4 <- pchisq(chi4, df = 3, lower.tail = FALSE)
  logline(fr[["key"]], "4 level: n =", n, "E =", ev,
          "chi2 =", format(chi4, digits = 17),
          "p =", format(p4, digits = 17))
  rows[[length(rows) + 1]] <- data.frame(
    cohort = fr[["key"]], comparison = "4 level genotipe",
    test_statistic = chi4, p = p4, df = 3L, n = n, events = ev,
    stringsAsFactors = FALSE)
  s2 <- survdiff(Surv(time, event) ~ factor(either, levels = c(0, 1)),
                 data = df, rho = 0)
  chi2 <- as.numeric(s2[["chisq"]])
  p2 <- pchisq(chi2, df = 1, lower.tail = FALSE)
  logline(fr[["key"]], "either vs WT: n =", n, "E =", ev,
          "chi2 =", format(chi2, digits = 17),
          "p =", format(p2, digits = 17))
  rows[[length(rows) + 1]] <- data.frame(
    cohort = fr[["key"]], comparison = "either vs WT",
    test_statistic = chi2, p = p2, df = 1L, n = n, events = ev,
    stringsAsFactors = FALSE)
}
out <- do.call(rbind, rows)
write.csv(out, file.path(workdir, "g3-logrank-R.csv"), row.names = FALSE)
logline("R LOGRANK SELESAI:", nrow(out), "baris")
close(logf)
