# NOTE (repo adaptation, 2026-12-08): path constants adapted from muse-5
# absolute paths (/data/home/icksh-p1/...) to repo-relative paths.
# Logic unchanged. Original SHA256: aab33d58750f57dc4d93572fcdaa290669de57600718cbccc046f9d6bec5a9c2
# g3-data-check.R - Hitung ulang INDEPENDEN G3-DATA (Gate 3 RUNX1/ASXL1 pooled AML)
# Pekerja: G3-DATA-CHECK. Ditulis dari nol dalam R (base saja), metode berbeda dari
# g3-data-qc-final.py (Python/pandas) milik G3-DATA. Tidak memakai ulang skrip itu.
# Membaca file mentah di muse-5, menghitung ulang semua hitungan primer per kohort,
# pooled, patch D-C1, dan koreksi AMLSG WT. 0 em dash. Tidak ada angka karangan:
# setiap angka di JSON output berasal dari file yang dibaca di sini.
# Jalankan: Rscript g3-data-check.R  (dari root repo)

base <- "data"
out_json <- "out/g3-data-check.json"

## ---------- util ----------
# ringkasan genotipe: r = RUNX1 mutan (logikal), a = ASXL1 mutan, d = mati (0/1)
geno <- function(r, a, d) {
  r <- as.logical(r); a <- as.logical(a); d <- as.integer(d)
  dbl <- r & a
  list(
    n = length(r), E = sum(d),
    R = sum(r), Rd = sum(d[r]),
    A = sum(a), Ad = sum(d[a]),
    D = sum(dbl), Dd = sum(d[dbl]),
    Ei = sum(r | a), Eid = sum(d[r | a]),
    Ro = sum(r & !a), Rod = sum(d[r & !a]),
    Ao = sum(a & !r), Aod = sum(d[a & !r]),
    Wt = sum(!r & !a), Wtd = sum(d[!r & !a])
  )
}
# konsistensi internal: R + A - D = Ei ; Ei + Wt = n ; dan versi kematian
consist <- function(g) {
  c(
    R_A_D_Ei = (g$R + g$A - g$D) == g$Ei,
    Ei_Wt_n = (g$Ei + g$Wt) == g$n,
    Rd_Ad_Dd_Eid = (g$Rd + g$Ad - g$Dd) == g$Eid,
    Eid_Wtd_E = (g$Eid + g$Wtd) == g$E,
    Ro_Ao_D_Wt = (g$Ro + g$Ao + g$D + g$Wt) == g$n
  )
}
res <- list()
note <- function(...) cat(sprintf(...), "\n")

## ================= 1. GSE146173 =================
g <- read.csv(file.path(base, "processed/gse146173-clinical.csv"),
              stringsAsFactors = FALSE, na.strings = c("NA", ""))
note("GSE146173 baris file: %d ; study unik: %s", nrow(g),
     paste(sort(unique(g$study)), collapse = ","))
g08 <- g[g$study == "AMLCG-2008" & !is.na(g$overall_survival__days_), ]
g99 <- g[g$study == "AMLCG-1999" & !is.na(g$overall_survival__days_), ]
g1 <- geno(g08$runx1 == "YES", g08$asxl1 == "YES",
           g08$life_status == "dead")
g1$consist <- as.list(consist(g1))
g99c <- geno(g99$runx1 == "YES", g99$asxl1 == "YES", g99$life_status == "dead")
res$gse146173_2008 <- g1
res$gse146173_1999_excluded <- g99c
res$gse146173_na_mut <- sum(is.na(g08$runx1) | is.na(g08$asxl1))
note("GSE146173 2008: n=%d E=%d R=%d A=%d D=%d Ei=%d Wt=%d", g1$n, g1$E, g1$R, g1$A, g1$D, g1$Ei, g1$Wt)
note("GSE146173 1999 (dikeluarkan): n=%d E=%d R=%d A=%d D=%d Ei=%d", g99c$n, g99c$E, g99c$R, g99c$A, g99c$D, g99c$Ei)

## ================= 2. TCGA =================
mut <- read.csv(file.path(base, "processed/tcga-mutations-cbioportal.csv"),
                stringsAsFactors = FALSE)
osf <- read.csv(file.path(base, "processed/tcga-os.csv"),
                stringsAsFactors = FALSE, na.strings = c("NA", ""))
clin_raw <- read.csv(file.path(base, "processed/tcga-clinical.csv"),
                     stringsAsFactors = FALSE, colClasses = "character",
                     na.strings = "")
note("TCGA file mutasi: %d kasus ; file os: %d ; file clinical: %d",
     nrow(mut), nrow(osf), nrow(clin_raw))
note("TCGA duplikat case mutasi: %d ; duplikat case os: %d",
     sum(duplicated(mut$case)), sum(duplicated(osf$case)))
# subset A: ada di mutasi DAN os lengkap di tcga-os.csv
mrg <- merge(mut, osf, by = "case")
mrg <- mrg[!is.na(mrg$os_months), ]
deadA <- grepl("DECEASED", mrg$os_status)
g2 <- geno(mrg$RUNX1 == 1, mrg$ASXL1 == 1, deadA)
g2$consist <- as.list(consist(g2))
res$tcga_subsetA <- g2
note("TCGA subset A: n=%d E=%d R=%d A=%d D=%d Ei=%d Wt=%d", g2$n, g2$E, g2$R, g2$A, g2$D, g2$Ei, g2$Wt)
# subset B: clinical dengan os_months bukan literal "NA"
na_lit <- clin_raw$os_months == "NA"
res$tcga_clinical_na_literal <- sum(na_lit, na.rm = TRUE)
res$tcga_clinical_na_literal_deaths <- sum(clin_raw$os_status[na_lit] == "dead", na.rm = TRUE)
clinB <- clin_raw[!na_lit, ]
deadB <- clinB$os_status == "dead"
g2b <- list(n = nrow(clinB), E = sum(deadB, na.rm = TRUE))
res$tcga_subsetB <- g2b
note("TCGA subset B: n=%d E=%d ; literal NA os_months: %d (mati %d)",
     g2b$n, g2b$E, res$tcga_clinical_na_literal, res$tcga_clinical_na_literal_deaths)
# rekonsiliasi A vs B: irisan atas case
inA <- unique(mrg$case); inB <- unique(clinB$case)
inter <- intersect(inA, inB)
res$tcga_AB <- list(A_only = length(setdiff(inA, inB)),
                    B_only = length(setdiff(inB, inA)),
                    inter = length(inter))
note("TCGA A saja %d, B saja %d, irisan %d",
     res$tcga_AB$A_only, res$tcga_AB$B_only, res$tcga_AB$inter)
# 11 kasus mutasi tanpa OS lengkap di tcga-os.csv
no_os <- setdiff(mut$case, osf$case[!is.na(osf$os_months)])
res$tcga_mut_no_os_cases <- sort(no_os)
note("TCGA kasus mutasi tanpa OS lengkap: %d", length(no_os))
# seluruh file mutasi tanpa filter OS
g2full <- geno(mut$RUNX1 == 1, mut$ASXL1 == 1, rep(0L, nrow(mut)))
res$tcga_mut_all <- list(n = nrow(mut), R = g2full$R, A = g2full$A,
                         D = g2full$D, Ei = g2full$Ei)
# file clinical tanpa filter: kematian mentah
res$tcga_clinical_all <- list(n = nrow(clin_raw),
                              E = sum(clin_raw$os_status == "dead", na.rm = TRUE))

## ================= 3. GSE37642 =================
s <- read.csv(file.path(base, "processed/gse37642-gpl96-clinical.csv"),
              stringsAsFactors = FALSE, na.strings = c("NA", ""))
s_os <- s[!is.na(s$os_days), ]
note("GSE37642 baris file: %d ; OS lengkap: %d", nrow(s), nrow(s_os))
deadS <- s_os$os_status == "dead"
# tabulasi silang mutasi x fusi (NA dipertahankan)
ct <- table(s_os$runx1_mut, s_os$runx1t1_fus, useNA = "ifany")
res$gse37642_crosstab <- list(
  Yes_No = sum(s_os$runx1_mut == "Yes" & s_os$runx1t1_fus == "No", na.rm = TRUE),
  Yes_Yes = sum(s_os$runx1_mut == "Yes" & s_os$runx1t1_fus == "Yes", na.rm = TRUE),
  No_No = sum(s_os$runx1_mut == "No" & s_os$runx1t1_fus == "No", na.rm = TRUE),
  No_Yes = sum(s_os$runx1_mut == "No" & s_os$runx1t1_fus == "Yes", na.rm = TRUE),
  NA_No = sum(is.na(s_os$runx1_mut) & s_os$runx1t1_fus == "No", na.rm = TRUE),
  NA_Yes = sum(is.na(s_os$runx1_mut) & s_os$runx1t1_fus == "Yes", na.rm = TRUE)
)
g3all <- list(n = nrow(s_os), E = sum(deadS),
              R = sum(s_os$runx1_mut == "Yes", na.rm = TRUE),
              Rd = sum(deadS[s_os$runx1_mut == "Yes"], na.rm = TRUE),
              F = sum(s_os$runx1t1_fus == "Yes", na.rm = TRUE),
              Fd = sum(deadS[s_os$runx1t1_fus == "Yes"], na.rm = TRUE),
              NA_n = sum(is.na(s_os$runx1_mut)),
              NA_d = sum(deadS[is.na(s_os$runx1_mut)]))
res$gse37642_oscomplete <- g3all
# primer D-C0a: keluarkan NA dan dual
dual <- s_os$runx1_mut == "Yes" & s_os$runx1t1_fus == "Yes"
dual[is.na(dual)] <- FALSE
res$gse37642_dual_gsm <- sort(s_os$gsm[dual])
res$gse37642_dual_deaths <- sum(deadS[dual])
prim <- s_os[!is.na(s_os$runx1_mut) & !dual, ]
g3p <- geno(prim$runx1_mut == "Yes", rep(FALSE, nrow(prim)),
            prim$os_status == "dead")
g3p$fus_only <- sum(prim$runx1t1_fus == "Yes")
g3p$fus_only_deaths <- sum((prim$os_status == "dead")[prim$runx1t1_fus == "Yes"])
# WT versi CSV G3-DATA untuk kohort ini = bukan mutasi DAN bukan fusi
neither <- prim$runx1_mut == "No" & prim$runx1t1_fus == "No"
g3p$wt_neither <- sum(neither)
g3p$wt_neither_deaths <- sum((prim$os_status == "dead")[neither])
g3p$consist <- as.list(consist(g3p))
res$gse37642_primer <- g3p
res$gse37642_na_gsm <- sort(s_os$gsm[is.na(s_os$runx1_mut)])
res$gse37642_no_os_gsm <- sort(s$gsm[is.na(s$os_days)])
note("GSE37642 OS-lengkap n=%d E=%d R=%d F=%d NA=%d ; primer n=%d E=%d R=%d Wt-bukan-mutasi-bukan-fusi=%d (%d mati) ; dual=%d",
     g3all$n, g3all$E, g3all$R, g3all$F, g3all$NA_n, g3p$n, g3p$E, g3p$R,
     g3p$wt_neither, g3p$wt_neither_deaths, sum(dual))

## ================= 4. Beat AML =================
prep <- read.csv(file.path(base, "processed/beataml-prep.csv"),
                 stringsAsFactors = FALSE, na.strings = c("NA", ""))
note("Beat AML prep baris: %d ; kolom os_event ada: %s ; kolom score4 ada: %s",
     nrow(prep), "os_event" %in% names(prep), "score4" %in% names(prep))
# D-C2: anotasi RUNX1 (loss) di seluruh prep dan di subset
res$dc2_loss_all_prep <- sum(prep$RUNX1 == "RUNX1 (loss)", na.rm = TRUE)
res$dc2_loss_subject <- na.omit(unique(prep$dbgap_subject_id[prep$RUNX1 == "RUNX1 (loss)"]))
# subset de novo dari prep langsung (derivasi independen dari g3c)
sub <- prep[prep$isDenovo == TRUE & !is.na(prep$os_days) &
            prep$vitalStatus %in% c("Dead", "Alive"), ]
note("Beat AML subset dari prep: %d baris ; vitalStatus Unknown dikeluarkan: %d",
     nrow(sub), sum(prep$isDenovo == TRUE & !is.na(prep$os_days) &
                    prep$vitalStatus == "Unknown", na.rm = TRUE))
res$dc2_loss_in_subset <- sum(sub$RUNX1 == "RUNX1 (loss)", na.rm = TRUE)
g4row_prep <- geno(!is.na(sub$RUNX1), !is.na(sub$ASXL1), sub$vitalStatus == "Dead")
g4row_prep$consist <- as.list(consist(g4row_prep))
res$beataml_row_from_prep <- g4row_prep
note("Beat AML baris (dari prep): n=%d E=%d R=%d A=%d D=%d Ei=%d Wt=%d",
     g4row_prep$n, g4row_prep$E, g4row_prep$R, g4row_prep$A, g4row_prep$D,
     g4row_prep$Ei, g4row_prep$Wt)
# bandingkan dengan file subset g3c (356 baris)
gc <- read.csv(file.path(base, "processed/g3c-beataml-subset.csv"),
               stringsAsFactors = FALSE, na.strings = c("NA", ""))
gc$os_event <- as.numeric(gc$os_event)
g4row <- geno(!is.na(gc$RUNX1), !is.na(gc$ASXL1), gc$os_event == 1)
g4row$consist <- as.list(consist(g4row))
res$beataml_row_from_g3c <- g4row
res$beataml_row_prep_vs_g3c_same_n <- nrow(sub) == nrow(gc)
res$beataml_row_prep_vs_g3c_same_samples <-
  identical(sort(sub$dbgap_rnaseq_sample), sort(gc$dbgap_rnaseq_sample))
note("Beat AML baris (file g3c): n=%d E=%d R=%d A=%d D=%d Ei=%d Wt=%d ; sama n dengan prep: %s ; sama sampel: %s",
     g4row$n, g4row$E, g4row$R, g4row$A, g4row$D, g4row$Ei, g4row$Wt,
     res$beataml_row_prep_vs_g3c_same_n, res$beataml_row_prep_vs_g3c_same_samples)
# agregasi ANY-ROW per subjek dari file g3c (356 baris)
agg <- do.call(rbind, lapply(split(gc, gc$dbgap_subject_id), function(x) {
  data.frame(subj = x$dbgap_subject_id[1],
             nrow = nrow(x),
             R = any(!is.na(x$RUNX1)),
             A = any(!is.na(x$ASXL1)),
             E = max(x$os_event),
             stringsAsFactors = FALSE)
}))
g4subj <- geno(agg$R, agg$A, agg$E)
g4subj$consist <- as.list(consist(g4subj))
g4subj$rows_per_subject <- as.list(table(agg$nrow))
res$beataml_subj_anyrow_from_g3c <- g4subj
note("Beat AML subjek ANY-ROW (dari g3c): n=%d E=%d R=%d A=%d D=%d Ei=%d Wt=%d",
     g4subj$n, g4subj$E, g4subj$R, g4subj$A, g4subj$D, g4subj$Ei, g4subj$Wt)
# agregasi baris-pertama (pembanding g3c v1)
first <- gc[!duplicated(gc$dbgap_subject_id), ]
g4first <- geno(!is.na(first$RUNX1), !is.na(first$ASXL1), first$os_event == 1)
g4first$consist <- as.list(consist(g4first))
res$beataml_subj_firstrow <- g4first
# file subjek tertambal vs backup v1: diff baris demi baris
subj_now <- read.csv(file.path(base, "processed/g3c-beataml-subset-subjects.csv"),
                     stringsAsFactors = FALSE, na.strings = c("NA", ""))
subj_v1 <- read.csv(file.path(base, "processed/g3c-beataml-subset-subjects-v1-g3c.csv"),
                    stringsAsFactors = FALSE, na.strings = c("NA", ""))
res$patch_md5_now <- tools::md5sum(file.path(base, "processed/g3c-beataml-subset-subjects.csv"))[[1]]
res$patch_md5_v1 <- tools::md5sum(file.path(base, "processed/g3c-beataml-subset-subjects-v1-g3c.csv"))[[1]]
res$patch_same_subjects <- identical(sort(subj_now$dbgap_subject_id),
                                     sort(subj_v1$dbgap_subject_id))
res$patch_same_row_order <- identical(subj_now$dbgap_subject_id, subj_v1$dbgap_subject_id)
# bandingkan kolom per kolom (NA dianggap sama dengan NA; numerik pakai toleransi)
num_eq <- function(a, b) {
  if (is.numeric(a) && is.numeric(b)) {
    (is.na(a) & is.na(b)) |
      (!is.na(a) & !is.na(b) & abs(a - b) <= 1e-9 * pmax(1, abs(a), abs(b)))
  } else {
    (is.na(a) & is.na(b)) | (!is.na(a) & !is.na(b) & a == b)
  }
}
eq_mat <- mapply(num_eq, subj_now, subj_v1)
res$patch_diff_per_column <- as.list(colSums(!eq_mat))
diff_rows <- which(apply(!eq_mat, 1, any))
# diff hanya pada kolom bermakna analisis (mutasi / OS / ID)
key_cols <- c("dbgap_subject_id", "RUNX1", "ASXL1", "cons_r", "cons_a",
              "os_event", "vitalStatus", "os_days", "overallSurvival")
key_cols <- intersect(key_cols, names(subj_now))
eq_key <- mapply(num_eq, subj_now[, key_cols, drop = FALSE],
                 subj_v1[, key_cols, drop = FALSE])
res$patch_diff_keycol_rows <- which(apply(!eq_key, 1, any))
res$patch_n_changed_subjects_keycol <- length(res$patch_diff_keycol_rows)
res$patch_changed_subjects_keycol <- sort(subj_now$dbgap_subject_id[res$patch_diff_keycol_rows])
res$patch_n_changed_subjects <- length(diff_rows)
res$patch_changed_subjects <- sort(subj_now$dbgap_subject_id[diff_rows])
# kolom apa yang berubah pada subjek yang berubah (semua kolom, toleransi numerik)
if (length(diff_rows) > 0) {
  ch <- list()
  for (i in diff_rows) {
    cols <- names(subj_now)[!eq_mat[i, ]]
    ch[[as.character(subj_now$dbgap_subject_id[i])]] <- list(
      cols = cols,
      now = as.list(subj_now[i, cols, drop = FALSE]),
      v1 = as.list(subj_v1[i, cols, drop = FALSE]))
  }
  res$patch_changed_detail <- ch
}
# hitungan dari file subjek tertambal (kolom cons_r / cons_a)
g4file <- geno(subj_now$cons_r == 1, subj_now$cons_a == 1,
               as.numeric(subj_now$os_event) == 1)
g4file$consist <- as.list(consist(g4file))
res$beataml_subj_from_patched_file <- g4file
g4file_v1 <- geno(subj_v1$cons_r == 1, subj_v1$cons_a == 1,
                  as.numeric(subj_v1$os_event) == 1)
res$beataml_subj_from_v1_file <- g4file_v1
note("Patch D-C1: md5 sekarang %s ; md5 v1 %s ; baris berubah (semua kolom, toleransi) %d ; baris berubah (kolom kunci) %d (%s)",
     res$patch_md5_now, res$patch_md5_v1, res$patch_n_changed_subjects,
     res$patch_n_changed_subjects_keycol,
     paste(res$patch_changed_subjects_keycol, collapse = ","))
note("Beat AML subjek file tertambal: n=%d E=%d R=%d A=%d D=%d Ei=%d Wt=%d ; v1: R=%d Ei=%d Wt=%d",
     g4file$n, g4file$E, g4file$R, g4file$A, g4file$D, g4file$Ei, g4file$Wt,
     g4file_v1$R, g4file_v1$Ei, g4file_v1$Wt)
# subjek 2354: dua baris di file g3c
r2354 <- gc[gc$dbgap_subject_id == 2354, c("dbgap_rnaseq_sample", "RUNX1", "vitalStatus", "os_event")]
res$subject_2354_rows_g3c <- lapply(seq_len(nrow(r2354)), function(i) as.list(r2354[i, ]))

## ================= 5. AMLSG =================
gen <- read.delim(file.path(base, "raw/amls-g/AMLSG_Genetic.txt"),
                  stringsAsFactors = FALSE)
load(file.path(base, "raw/amls-g/AMLSG_Clinical_Anon.RData"))  # clinicalData
note("AMLSG genetik baris: %d ; pasien distinct: %d ; klinis baris: %d",
     nrow(gen), length(unique(gen$SAMPLE_NAME)), nrow(clinicalData))
note("AMLSG FINAL_CALL unik: %s ; Result unik: %s",
     paste(sort(unique(gen$FINAL_CALL)), collapse = ","),
     paste(sort(unique(gen$Result)), collapse = ","))
res$amls_gen_consequence_by_gene <- lapply(
  split(gen$CONSEQUENCE, gen$GENE)[c("RUNX1", "ASXL1")],
  function(x) as.list(table(x)))
clin <- clinicalData
res$amls_clinical <- list(n = nrow(clin), E = sum(clin$Status == 1),
                          dup_pdid = sum(duplicated(clin$PDID)),
                          os_missing = sum(is.na(clin$OS)))
join <- merge(gen, clin, by.x = "SAMPLE_NAME", by.y = "PDID")
pid_join <- unique(join$SAMPLE_NAME)
res$amls_join <- list(n = length(pid_join),
                      E = sum(clin$Status[match(pid_join, clin$PDID)] == 1),
                      only_genetic = length(setdiff(unique(gen$SAMPLE_NAME), clin$PDID)),
                      only_clinical = length(setdiff(clin$PDID, unique(gen$SAMPLE_NAME))))
note("AMLSG join: n=%d E=%d ; hanya genetik %d ; hanya klinis %d",
     res$amls_join$n, res$amls_join$E, res$amls_join$only_genetic, res$amls_join$only_clinical)
# status mutasi per pasien irisan, tiga definisi
mk_status <- function(gene, mode) {
  gg <- gen[gen$GENE == gene, ]
  if (mode == "primer") gg <- gg[gg$FINAL_CALL == "OK", ]
  if (mode == "oncogenic") gg <- gg[gg$Result == "ONCOGENIC", ]
  if (mode == "trunc") {
    gg <- gg[gg$FINAL_CALL == "OK" &
             gg$CONSEQUENCE %in% c("nonsense", "deletion_frameshift",
                                   "insertion_frameshift", "essential_splice"), ]
  }
  unique(gg$SAMPLE_NAME)
}
dead_of <- function(pids) {
  st <- clin$Status[match(pids, clin$PDID)]
  sum(st == 1, na.rm = TRUE)
}
amls_one <- function(mode) {
  R <- intersect(mk_status("RUNX1", mode), pid_join)
  A <- intersect(mk_status("ASXL1", mode), pid_join)
  D <- intersect(R, A)
  Ei <- union(R, A)
  Wt <- setdiff(pid_join, Ei)
  list(R = length(R), Rd = dead_of(R), A = length(A), Ad = dead_of(A),
       D = length(D), Dd = dead_of(D), Ei = length(Ei), Eid = dead_of(Ei),
       Ro = length(setdiff(R, A)), Rod = dead_of(setdiff(R, A)),
       Ao = length(setdiff(A, R)), Aod = dead_of(setdiff(A, R)),
       Wt = length(Wt), Wtd = dead_of(Wt))
}
res$amls_primer <- amls_one("primer")
res$amls_oncogenic <- amls_one("oncogenic")
res$amls_trunc <- amls_one("trunc")
# genetik penuh (tanpa irisan) primer
Rall <- mk_status("RUNX1", "primer"); Aall <- mk_status("ASXL1", "primer")
res$amls_genetic_all_primer <- list(R = length(Rall), A = length(Aall),
                                    D = length(intersect(Rall, Aall)),
                                    Ei = length(union(Rall, Aall)))
# de novo saja (TypeAML == "AML")
pid_dn <- clin$PDID[clin$TypeAML == "AML"]
pid_join_dn <- intersect(pid_join, pid_dn)
amls_dn <- function(mode) {
  R <- intersect(intersect(mk_status("RUNX1", mode), pid_join), pid_dn)
  A <- intersect(intersect(mk_status("ASXL1", mode), pid_join), pid_dn)
  D <- intersect(R, A); Ei <- union(R, A); Wt <- setdiff(pid_join_dn, Ei)
  list(n = length(pid_join_dn), E = sum(clin$Status[match(pid_join_dn, clin$PDID)] == 1),
       R = length(R), Rd = dead_of(R), A = length(A), Ad = dead_of(A),
       D = length(D), Dd = dead_of(D), Ei = length(Ei), Eid = dead_of(Ei),
       Ro = length(setdiff(R, A)), Rod = dead_of(setdiff(R, A)),
       Ao = length(setdiff(A, R)), Aod = dead_of(setdiff(A, R)),
       Wt = length(Wt), Wtd = dead_of(Wt))
}
res$amls_denovo_primer <- amls_dn("primer")
res$amls_denovo_oncogenic <- amls_dn("oncogenic")
res$amls_denovo_trunc <- amls_dn("trunc")
res$amls_typeaml_clinical <- as.list(table(clin$TypeAML))
res$amls_typeaml_deaths <- lapply(split(clin$Status == 1, clin$TypeAML), sum)
note("AMLSG primer join: R=%d A=%d D=%d Ei=%d Wt=%d E=%d",
     res$amls_primer$R, res$amls_primer$A, res$amls_primer$D,
     res$amls_primer$Ei, res$amls_primer$Wt, res$amls_join$E)
note("AMLSG de novo primer: n=%d E=%d R=%d A=%d D=%d Ei=%d Wt=%d",
     res$amls_denovo_primer$n, res$amls_denovo_primer$E, res$amls_denovo_primer$R,
     res$amls_denovo_primer$A, res$amls_denovo_primer$D,
     res$amls_denovo_primer$Ei, res$amls_denovo_primer$Wt)

## ================= 6. Pooled (dijumlah dari hitungan di atas) =================
pool_add <- function(...) {
  xs <- list(...)
  f <- c("n", "E", "R", "Rd", "A", "Ad", "D", "Dd", "Ei", "Eid",
         "Ro", "Rod", "Ao", "Aod", "Wt", "Wtd")
  out <- lapply(f, function(k) sum(sapply(xs, function(x) x[[k]])))
  names(out) <- f
  out$consist <- as.list(consist(out))
  out
}
res$pooled_4_subj <- pool_add(g1, g2, g4subj, c(res$amls_join[c("n", "E")],
                                                res$amls_primer))
res$pooled_4_row <- pool_add(g1, g2, g4row, c(res$amls_join[c("n", "E")],
                                              res$amls_primer))
res$pooled_3_subj <- pool_add(g1, g2, g4subj)
res$pooled_3_row <- pool_add(g1, g2, g4row)
# pooled RUNX1 saja: GSE37642 hanya menyumbang RUNX1 (tanpa ASXL1), jadi hanya
# n/E/R/Rd yang bermakna; field A/Ei/Wt tidak didefinisikan untuk baris ini
res$pooled_runx1_only_4_plus_gse37642 <- list(
  n = g1$n + g2$n + g4subj$n + res$amls_join$n + g3p$n,
  E = g1$E + g2$E + g4subj$E + res$amls_join$E + g3p$E,
  R = g1$R + g2$R + g4subj$R + res$amls_primer$R + g3p$R,
  Rd = g1$Rd + g2$Rd + g4subj$Rd + res$amls_primer$Rd + g3p$Rd)
res$pooled_denovo_strict <- pool_add(g1, g4subj, res$amls_denovo_primer)
note("Pooled 4 subjek: n=%d E=%d R=%d A=%d Ei=%d Wt=%d",
     res$pooled_4_subj$n, res$pooled_4_subj$E, res$pooled_4_subj$R,
     res$pooled_4_subj$A, res$pooled_4_subj$Ei, res$pooled_4_subj$Wt)
note("Pooled 4 baris: n=%d E=%d R=%d A=%d Ei=%d Wt=%d",
     res$pooled_4_row$n, res$pooled_4_row$E, res$pooled_4_row$R,
     res$pooled_4_row$A, res$pooled_4_row$Ei, res$pooled_4_row$Wt)

## ---------- tulis JSON (tanpa paket tambahan) ----------
to_json <- function(x, ind = 0) {
  pad <- paste(rep("  ", ind), collapse = "")
  pad2 <- paste(rep("  ", ind + 1), collapse = "")
  if (is.list(x)) {
    if (length(x) == 0) return("{}")
    nm <- names(x)
    if (is.null(nm)) {
      items <- sapply(x, function(v) to_json(v, ind + 1))
      return(paste0("[\n", pad2, paste(items, collapse = paste0(",\n", pad2)),
                    "\n", pad, "]"))
    }
    items <- mapply(function(k, v) paste0("\"", k, "\": ", to_json(v, ind + 1)),
                    nm, x, SIMPLIFY = TRUE)
    return(paste0("{\n", pad2, paste(items, collapse = paste0(",\n", pad2)),
                  "\n", pad, "}"))
  }
  if (is.logical(x)) return(ifelse(is.na(x), "null", ifelse(x, "true", "false")))
  if (is.numeric(x)) {
    if (length(x) == 0) return("[]")
    if (length(x) == 1) return(ifelse(is.na(x), "null", as.character(x)))
    return(paste0("[", paste(ifelse(is.na(x), "null", as.character(x)), collapse = ", "), "]"))
  }
  if (is.character(x)) {
    if (length(x) == 0) return("[]")
    if (length(x) == 1) return(paste0("\"", gsub("\"", "\\\\\"", x), "\""))
    return(paste0("[", paste(paste0("\"", gsub("\"", "\\\\\"", x), "\""), collapse = ", "), "]"))
  }
  if (is.null(x)) return("null")
  paste0("\"", as.character(x), "\"")
}
writeLines(to_json(res), out_json)
cat("JSON ditulis ke", out_json, "\n")
