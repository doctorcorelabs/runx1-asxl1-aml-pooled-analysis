#!/usr/bin/env Rscript
# NOTE (repo adaptation, 2026-12-08): path constants adapted from muse-5
# absolute paths (/data/home/icksh-p1/...) to repo-relative paths.
# Logic unchanged. Original SHA256: b0bf62a4ea2fcf2abe4dfe302c9cd20fba465df70c29950e7d59ca15fa42a779
# G3-LOGRANK-RERUN: hitung ulang logrank Gate 3 dari IPD mentah dengan
# R survival::survdiff (rho = 0, logrank baku). Implementasi ini BERBEDA
# dari implementasi asal (Python lifelines multivariate_logrank_test /
# logrank_test). Jalan di muse-5.
#
# Input : g3-logrank-rerun-ipd.csv (cohort,time,event,geno,either)
# Output: g3-logrank-rerun-R.csv (cohort,comparison,test_statistic,p,df,n,events)
#         g3-logrank-rerun-R.log
# 0 em dash. Penulis: G3-LOGRANK-RERUN, 20 Nov 2026.
options(digits = 17)
suppressMessages(library(survival))
indir <- "data/processed"
workdir <- "out/g3-logrank-rerun"
dir.create(workdir, showWarnings = FALSE, recursive = TRUE)
logf <- file(file.path(workdir, "g3-logrank-rerun-R.log"), open = "wt")
logline <- function(...) {
  s <- paste(..., sep = " ")
  cat(s, "\n", sep = "")
  cat(s, "\n", file = logf, sep = "")
  flush(logf)
}
logline("R:", R.version.string)
logline("survival:", as.character(packageVersion("survival")))
ipd_path <- file.path(indir, "g3-logrank-rerun-ipd.csv")
ipd <- read.csv(ipd_path, stringsAsFactors = FALSE)
logline("ipd baris:", nrow(ipd))
stopifnot(all(ipd[["event"]] %in% c(0, 1)))
stopifnot(all(ipd[["geno"]] %in% c(0, 1, 2, 3)))
stopifnot(all(ipd[["either"]] %in% c(0, 1)))
stopifnot(all(!is.na(ipd[["time"]]) & !is.na(ipd[["event"]])))
frames <- list(
  list(key = "GSE146173", df = ipd[ipd[["cohort"]] == "GSE146173", ]),
  list(key = "TCGA-A", df = ipd[ipd[["cohort"]] == "TCGA-A", ]),
  list(key = "BeatAML-baris", df = ipd[ipd[["cohort"]] == "BeatAML-baris", ]),
  list(key = "pooled", df = ipd)
)
rows <- list()
for (fr in frames) {
  df <- fr[["df"]]
  n <- nrow(df)
  ev <- sum(df[["event"]])
  # 4 level genotipe, df = 3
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
  # either vs WT, df = 1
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
write.csv(out, file.path(workdir, "g3-logrank-rerun-R.csv"),
          row.names = FALSE)
logline("baris hasil:", nrow(out))
logline("G3-LOGRANK-RERUN-R SELESAI")
close(logf)
