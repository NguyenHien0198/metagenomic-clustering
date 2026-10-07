# Noi dung 1 — Xay dung bo du lieu nghien cuu tu curatedMetagenomicData.
#
# Dau ra (data/processed/):
#   {crc,ibd}_metadata.csv          metadata cua cac mau duoc chon (1 mau / ca the)
#   {crc,ibd}_abundance.csv.gz      do phong phu tuong doi muc loai (hang = mau, cot = loai), MetaPhlAn 3
#   selection_flow.csv              so mau con lai sau tung buoc loc, theo cohort
#   cohort_summary.csv              tong hop cohort va co du dieu kien cho tung phan tich
# Dau ra (results/): sessionInfo_01.txt
#
# Chay tu thu muc goc du an: Rscript R/01_build_dataset.R

suppressMessages({
  library(curatedMetagenomicData)
  library(data.table)
})

MIN_PER_CLASS <- 20   # nguong toi thieu moi lop trong mot cohort (dang ky truoc tren OSF)
dir.create("data/processed", recursive = TRUE, showWarnings = FALSE)
dir.create("results", showWarnings = FALSE)

meta_all <- as.data.table(sampleMetadata)
flow <- list()
log_step <- function(dt, cond, step) {
  flow[[length(flow) + 1]] <<- dt[, .(n_samples = .N, n_subjects = uniqueN(subject_id),
                                      n_case = sum(label == 1), n_control = sum(label == 0)),
                                  by = study_name][, `:=`(disease_set = cond, step = step)]
}

select_cohorts <- function(cond) {
  # Luu y: khong dat ten tham so la `disease` vi trung ten cot trong sampleMetadata
  studies <- meta_all[study_condition == cond, unique(study_name)]
  d <- meta_all[study_name %in% studies]
  d[, label := fifelse(study_condition == cond, 1L, fifelse(study_condition == "control", 0L, NA_integer_))]
  log_step(copy(d)[is.na(label), label := -1L], cond, "0_all_samples_in_study")

  d <- d[!is.na(label)]                                   # bo adenoma, T2D, ...
  log_step(d, cond, "1_case_or_healthy_control")
  d <- d[body_site == "stool"]
  log_step(d, cond, "2_stool")
  d <- d[age_category %in% c("adult", "senior") | (!is.na(age) & age >= 18)]
  log_step(d, cond, "3_adult")
  d <- d[is.na(antibiotics_current_use) | antibiotics_current_use != "yes"]
  log_step(d, cond, "4_no_current_antibiotics")

  # 1 mau / ca the: lan thu som nhat
  setorder(d, study_name, subject_id, days_from_first_collection, visit_number, na.last = TRUE)
  d <- d[, .SD[1], by = .(study_name, subject_id)]
  log_step(d, cond, "5_one_sample_per_subject")

  d[, disease_set := cond]
  d
}

crc <- select_cohorts("CRC")
ibd <- select_cohorts("IBD")

# Dieu kien theo cohort:
#  - diagnosis: >= MIN_PER_CLASS benh VA >= MIN_PER_CLASS doi chung -> dung cho phan lop + LOCO
#  - patients : >= MIN_PER_CLASS benh nhan -> dung cho gom cum trong nhom benh (H1, H2)
summarise <- function(dd) {
  s <- dd[, .(n = .N, n_case = sum(label == 1), n_control = sum(label == 0),
              country = paste(sort(unique(country)), collapse = ","),
              subtype = paste(sort(unique(na.omit(disease_subtype))), collapse = ",")),
          by = .(disease_set, study_name)]
  s[, eligible_diagnosis := n_case >= MIN_PER_CLASS & n_control >= MIN_PER_CLASS]
  s[, eligible_patients := n_case >= MIN_PER_CLASS]
  setorder(s, disease_set, -n)
  s
}
summ <- summarise(rbind(crc, ibd))

keep <- function(d) {
  ok <- summ[disease_set == d$disease_set[1] & (eligible_diagnosis | eligible_patients), study_name]
  d <- d[study_name %in% ok]
  log_step(d, d$disease_set[1], "6_cohort_eligible")
  d
}
crc <- keep(crc)
ibd <- keep(ibd)

meta_cols <- c("sample_id", "subject_id", "study_name", "disease_set", "label", "study_condition",
               "disease_subtype", "age", "age_category", "gender", "BMI", "country", "non_westernized",
               "sequencing_platform", "DNA_extraction_kit", "number_reads", "median_read_length",
               "days_from_first_collection", "visit_number", "antibiotics_current_use")

DUP_R <- 0.99   # tuong quan Pearson (log10 do phong phu) tren nguong nay = cung mot mau/ca the

# Mot so nghien cuu trong curatedMetagenomicData dung lai mau cua nghien cuu khac
# (vd. ThomasAM_2019_c la mot phan cohort YachidaS_2019). Mau trung giua cac cohort
# gay ro ri du lieu trong LOCO, nen phai loai truoc moi phan tich.
# Quy tac: cap trung giua hai cohort -> bo mau cua cohort nho hon; cap trung trong cung cohort -> bo mau sau.
find_duplicates <- function(ab, d) {
  L <- log10(ab / rowSums(ab) + 1e-5)
  C <- cor(t(L))
  C[lower.tri(C, diag = TRUE)] <- NA
  hit <- which(C > DUP_R, arr.ind = TRUE)
  if (!nrow(hit)) return(data.table())
  size <- d[, .N, by = study_name]
  p <- data.table(a = rownames(ab)[hit[, 1]], b = rownames(ab)[hit[, 2]], r = C[hit])
  p[, `:=`(study_a = d$study_name[match(a, d$sample_id)], study_b = d$study_name[match(b, d$sample_id)])]
  p[, `:=`(n_a = size$N[match(study_a, size$study_name)], n_b = size$N[match(study_b, size$study_name)])]
  p[, drop := fifelse(study_a != study_b & n_a < n_b, a, b)]
  p
}

export <- function(d, prefix) {
  # returnSamples tai bang do phong phu tuong doi (MetaPhlAn 3) tu ExperimentHub va gop cac cohort
  tse <- returnSamples(as.data.frame(d), dataType = "relative_abundance", counts = FALSE, rownames = "short")
  ab <- t(as.matrix(SummarizedExperiment::assay(tse)))
  ab <- ab[d$sample_id, , drop = FALSE]
  ab[is.na(ab)] <- 0

  dups <- find_duplicates(ab, d)
  if (nrow(dups)) {
    fwrite(dups, sprintf("results/tables/%s_near_duplicates.csv", prefix))
    print(dups[, .N, by = .(study_a, study_b)])
    d <- d[!sample_id %in% dups$drop]
    ab <- ab[d$sample_id, , drop = FALSE]
  }
  log_step(d, d$disease_set[1], "7_remove_near_duplicates")

  # Kiem tra lai dieu kien cohort sau khi loai mau trung (vd. ThomasAM_2019_c chi con 2 mau)
  ok <- summarise(d)[eligible_diagnosis | eligible_patients, study_name]
  d <- d[study_name %in% ok]
  ab <- ab[d$sample_id, , drop = FALSE]
  log_step(d, d$disease_set[1], "8_cohort_eligible_after_dedup")

  ab <- ab[, colSums(ab) > 0, drop = FALSE]
  fwrite(d[, ..meta_cols], sprintf("data/processed/%s_metadata.csv", prefix))
  fwrite(data.table(sample_id = rownames(ab), ab), sprintf("data/processed/%s_abundance.csv.gz", prefix))
  cat(sprintf("%s: %d samples x %d species
", prefix, nrow(ab), ncol(ab)))
  d
}
crc <- export(crc, "crc")
ibd <- export(ibd, "ibd")

# Bang tong hop va luong chon mau sau khi loai mau trung
summ_final <- summarise(rbind(crc, ibd))
fwrite(summ_final, "results/tables/cohort_summary.csv")
print(summ_final)
fwrite(rbindlist(flow), "results/tables/selection_flow.csv")

writeLines(c(capture.output(sessionInfo()),
             paste("curatedMetagenomicData:", packageVersion("curatedMetagenomicData")),
             paste("Bioconductor:", BiocManager::version()),
             paste("Date:", Sys.time())),
           "results/sessionInfo_01.txt")
