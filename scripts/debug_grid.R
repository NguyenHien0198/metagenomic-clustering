# Quet (so loai bi tac dong x kich thuoc hieu ung) de chon muc tach biet cho Thi nghiem 0.
suppressMessages({library(SparseDOSSA2); library(data.table)})
out <- "data/sim_grid"; dir.create(out, recursive = TRUE, showWarnings = FALSE)
set.seed(1)
base <- SparseDOSSA2(template = "Stool", n_sample = 1000, new_features = FALSE, verbose = FALSE)
prev <- rowMeans(base$simulated_matrices$rel > 0)
cand <- names(sort(prev, decreasing = TRUE))[1:60]
n <- 600; k <- 3
lab <- rep_len(seq_len(k), n)
md <- sapply(2:k, function(j) as.numeric(lab == j))
for (ns in c(10, 20, 40)) for (eff in c(2, 4, 8)) {
  set.seed(ns * 100 + eff)
  sp <- rbindlist(lapply(1:(k - 1), function(j) data.table(metadata_datum = j, feature_spiked = sample(cand, ns),
        associated_property = "abundance", effect_size = eff * sample(c(-1, 1), ns, replace = TRUE))))
  sim <- SparseDOSSA2(template = "Stool", n_sample = n, new_features = FALSE,
                      spike_metadata = as.data.frame(sp), metadata_matrix = md, verbose = FALSE)
  rel <- t(sim$simulated_matrices$rel)
  fwrite(data.table(truth = lab, rel), file.path(out, sprintf("ns%02d_eff%d.csv.gz", ns, eff)))
}
