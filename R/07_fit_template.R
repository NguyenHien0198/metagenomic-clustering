# Thi nghiem 0 (ban dang ky) — fit template SparseDOSSA2 tren cac mau doi chung CRC.
#
# Day la uoc luong phan phoi (khong phai gom cum hay giam chieu) va da duoc khai bao trong ke hoach
# (docs/analysis_plan.md §6). Loai giu lai: pho bien >= 10% trong mau doi chung (217 loai).
# lambda = 0.1: cung muc phat voi template "Stool" (HMP) co san cua SparseDOSSA2, la template dung
# trong giai doan phat trien; lambda = 1 se gia dinh cac loai doc lap (khong co tuong quan).
#
# EM cua SparseDOSSA2 dung future.apply: chay song song bang plan(multisession). Template luu lai
# (rds) la ket qua chinh thuc; chay lai co the cho ket qua hoi khac do sinh so ngau nhien song song.
#
# Chay: Rscript R/07_fit_template.R [n_workers]
# Dau ra: data/sim_registered/template_crc_controls.rds

suppressMessages({library(SparseDOSSA2); library(data.table); library(future)})
N_WORKERS <- if (length(commandArgs(TRUE)) >= 1) as.integer(commandArgs(TRUE)[1]) else 16
plan(multisession, workers = N_WORKERS)
set.seed(2026)
LAMBDA <- 0.1
MIN_PREV <- 0.10
out_dir <- "data/sim_registered"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

meta <- fread("data/processed/crc_metadata.csv")
ab <- fread("data/processed/crc_abundance.csv.gz")
ab <- ab[sample_id %in% meta[label == 0, sample_id]]
X <- as.matrix(ab[, -1]); rownames(X) <- ab$sample_id
X <- X[, colMeans(X > 0) >= MIN_PREV, drop = FALSE]
X <- X / rowSums(X)                                   # ti le, tong = 1 moi mau
colnames(X) <- sub("^species:", "", colnames(X))
cat(nrow(X), "control samples x", ncol(X), "species; lambda =", LAMBDA, "\n")

t0 <- Sys.time()
fit <- fit_SparseDOSSA2(data = t(X), lambda = LAMBDA, control = list(verbose = TRUE))
cat("fit elapsed:", format(Sys.time() - t0), "\n")
saveRDS(fit, file.path(out_dir, "template_crc_controls.rds"))
writeLines(c(capture.output(sessionInfo()), paste("lambda:", LAMBDA), paste("n_samples:", nrow(X)),
             paste("n_species:", ncol(X)), paste("Date:", Sys.time())),
           "results/sessionInfo_07_template.txt")
