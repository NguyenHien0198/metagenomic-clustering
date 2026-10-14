# Thi nghiem 0 — sinh du lieu mo phong de hieu chuan duong ong gom cum.
#
# Kich ban:
#   null_plain      : mot template, khong co cau truc
#   null_gradient   : bien thien lien tuc (mot bien lien tuc ~ N(0,1) tac dong len mot phan loai)
#   clusters_k{2,3,4}_s{1,2,3}: k cum that (bien phan loai one-hot), muc tach biet s
#
# Ban phat trien dung template co san "Stool" (HMP) de KHONG cham vao du lieu that.
# Ban dang ky (OSF): template duoc fit tren cac mau doi chung CRC (R/07_fit_template.R).
#
# Chay: Rscript R/03_simulate_e0.R [n_rep] [n_sample] [template] [out_dir] [rep_from]
#   template = "Stool" (co san) hoac duong dan toi file .rds tu fit_SparseDOSSA2
#   rep_from: so thu tu lan lap dau tien (de chia viec cho nhieu tien trinh); seed chi phu thuoc
#             vao (lan lap, kich ban) nen ket qua khong doi khi chia viec.
# Dau ra: <out_dir>/<scenario>_rep<r>.csv.gz (hang = mau, cot = loai, do phong phu tuong doi)
#         <out_dir>/<scenario>_rep<r>_truth.csv (nhan cum that / gia tri gradient)

suppressMessages({library(SparseDOSSA2); library(data.table)})
args <- commandArgs(trailingOnly = TRUE)
N_REP     <- if (length(args) >= 1) as.integer(args[1]) else 5
N_SAMPLE  <- if (length(args) >= 2) as.integer(args[2]) else 600
TMPL_NAME <- if (length(args) >= 3) args[3] else "Stool"
OUT_DIR   <- if (length(args) >= 4) args[4] else "data/sim"
REP_FROM  <- if (length(args) >= 5) as.integer(args[5]) else 1L
TEMPLATE  <- if (grepl("\\.rds$", TMPL_NAME)) readRDS(TMPL_NAME) else TMPL_NAME

N_CANDIDATE <- 60   # loai bi tac dong duoc chon trong 60 loai pho bien nhat cua template
# Muc tach biet = (so loai bi tac dong moi chieu metadata, kich thuoc hieu ung, dau +/- ngau nhien).
# Chon bang scripts/debug_grid.R sao cho ARI cua k-means/PCA-GMM khi biet k dung la ~0.2-0.4 (s1),
# ~0.5-0.65 (s2), ~0.9 (s3) -> tu kho phat hien den ro rang.
SEPARATION <- list(s1 = c(n = 20, eff = 8), s2 = c(n = 40, eff = 4), s3 = c(n = 40, eff = 8))
GRADIENT   <- c(n = 40, eff = 4)   # gradient lien tuc co cung do manh voi s2
# Ghi chu: neu de SparseDOSSA2 tu chon loai (perc_feature_spiked_metadata), phan lon roi vao loai hiem
# (prevalence ~0.2) va khac biet giua cac cum gan nhu bang 0 (scripts/debug_spike.R). Enterotype that
# do cac chi pho bien quyet dinh, nen tin hieu duoc cai vao cac loai pho bien.

out_dir <- OUT_DIR
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

set.seed(1)
base <- SparseDOSSA2(template = TEMPLATE, n_sample = 1000, new_features = FALSE, verbose = FALSE)
prevalence <- rowMeans(base$simulated_matrices$rel > 0)
candidates <- names(sort(prevalence, decreasing = TRUE))[seq_len(N_CANDIDATE)]

spike_table <- function(n_dims, strength) {
  n_sp <- strength[["n"]]
  rbindlist(lapply(seq_len(n_dims), function(j) {
    data.table(metadata_datum = j, feature_spiked = sample(candidates, n_sp),
               associated_property = "abundance",
               effect_size = strength[["eff"]] * sample(c(-1, 1), n_sp, replace = TRUE))
  }))
}

simulate <- function(metadata = NULL, strength = NULL, seed) {
  set.seed(seed)
  if (is.null(metadata)) {
    sim <- SparseDOSSA2(template = TEMPLATE, n_sample = N_SAMPLE, new_features = FALSE, verbose = FALSE)
  } else {
    sim <- SparseDOSSA2(template = TEMPLATE, n_sample = N_SAMPLE, new_features = FALSE,
                        spike_metadata = as.data.frame(spike_table(ncol(metadata), strength)),
                        metadata_matrix = metadata, verbose = FALSE)
  }
  rel <- t(sim$simulated_matrices$rel)            # mau x loai
  rel <- rel[rowSums(rel) > 0, , drop = FALSE]
  list(rel = rel, keep = rowSums(t(sim$simulated_matrices$rel)) > 0)
}

save <- function(res, truth, name, r) {
  base <- file.path(out_dir, sprintf("%s_rep%02d", name, r))
  fwrite(data.table(sample_id = sprintf("S%04d", seq_len(nrow(res$rel))), res$rel), paste0(base, ".csv.gz"))
  fwrite(data.table(sample_id = sprintf("S%04d", seq_len(nrow(res$rel))), truth = truth[res$keep]),
         paste0(base, "_truth.csv"))
}

one_hot <- function(lab, k) {
  m <- sapply(2:k, function(j) as.numeric(lab == j))      # cum 1 la tham chieu
  matrix(m, ncol = k - 1)
}

N_SCEN <- 11L   # null_plain, null_gradient, 9 kich ban co cum
for (r in REP_FROM:(REP_FROM + N_REP - 1L)) {
  seed <- 2026L + (r - 1L) * N_SCEN          # kich ban thu j dung seed + j
  save(simulate(seed = seed + 1L), rep(1L, N_SAMPLE), "null_plain", r)

  set.seed(seed + 100000L); g <- rnorm(N_SAMPLE)
  save(simulate(matrix(g, ncol = 1), GRADIENT, seed + 2L), g, "null_gradient", r)

  j <- 2L
  for (k in 2:4) for (s in names(SEPARATION)) {
    lab <- rep_len(seq_len(k), N_SAMPLE)
    j <- j + 1L
    save(simulate(one_hot(lab, k), SEPARATION[[s]], seed + j), lab, sprintf("clusters_k%d_%s", k, s), r)
  }
  cat("replicate", r, "done\n")
}
writeLines(c(capture.output(sessionInfo()), paste("template:", TMPL_NAME), paste("n_sample:", N_SAMPLE),
             paste("Date:", Sys.time())),
           file.path(out_dir, sprintf("sessionInfo_03_sim_rep%02d.txt", REP_FROM)))
