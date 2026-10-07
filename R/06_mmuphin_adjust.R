# Hieu chinh hieu ung lo bang MMUPHin (adjust_batch), batch = cohort, KHONG dung nhan benh (label-free).
#
# Chay: Rscript R/06_mmuphin_adjust.R <abundance.csv.gz> <metadata.csv> <output.csv.gz>
#   abundance: hang = mau (cot dau sample_id), cot = loai; metadata co cot sample_id, study_name.

suppressMessages({library(MMUPHin); library(data.table)})
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 3)
ab <- fread(args[1]); meta <- fread(args[2])
stopifnot(identical(ab$sample_id, meta$sample_id))
feat <- t(as.matrix(ab[, -1])); colnames(feat) <- ab$sample_id     # loai x mau
feat <- feat / rep(colSums(feat), each = nrow(feat))                # do phong phu tuong doi
md <- data.frame(study_name = factor(meta$study_name), row.names = meta$sample_id)
fit <- adjust_batch(feature_abd = feat, batch = "study_name", data = md,
                    control = list(verbose = FALSE, diagnostic_plot = NULL))
adj <- t(fit$feature_abd_adj)
fwrite(data.table(sample_id = rownames(adj), adj), args[3])
cat("MMUPHin-adjusted:", nrow(adj), "samples x", ncol(adj), "features ->", args[3], "\n")
