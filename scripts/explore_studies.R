# Dem mau theo nghien cuu cho CRC va IBD (mau phan, nguoi lon), truoc khi chot tieu chi chon.
suppressMessages({library(curatedMetagenomicData); library(data.table)})
m <- as.data.table(sampleMetadata)[body_site == "stool"]
target <- m[, any(study_condition %in% c("CRC", "IBD")), by = study_name][V1 == TRUE, study_name]
s <- m[study_name %in% target]
tab <- s[, .(
  n = .N, subjects = uniqueN(subject_id),
  CRC = sum(study_condition == "CRC", na.rm = TRUE),
  IBD = sum(study_condition == "IBD", na.rm = TRUE),
  control = sum(study_condition == "control", na.rm = TRUE),
  other = sum(!study_condition %in% c("CRC", "IBD", "control")),
  ctrl_subj = uniqueN(subject_id[study_condition == "control"]),
  case_subj = uniqueN(subject_id[study_condition %in% c("CRC", "IBD")]),
  adult = sum(age_category %in% c("adult", "senior")),
  country = paste(unique(country), collapse = ","),
  multi_visit = any(duplicated(subject_id))
), by = study_name][order(-CRC, -IBD)]
fwrite(tab, sep = "|")
cat("\nIBD disease_subtype:\n"); print(s[study_condition == "IBD", .N, by = .(study_name, disease_subtype)], nrows = 100)
cat("\nOther conditions in these studies:\n"); print(s[!study_condition %in% c("CRC", "IBD", "control"), .N, by = .(study_name, study_condition)], nrows = 100)
