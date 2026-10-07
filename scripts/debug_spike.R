# Chan doan: cai tin hieu cum vao cac loai PHO BIEN (thay vi chon ngau nhien, thuong roi vao loai hiem).
suppressMessages({library(SparseDOSSA2); library(data.table)})
set.seed(1)
n <- 600; k <- 3
lab <- rep_len(seq_len(k), n)
md <- sapply(2:k, function(j) as.numeric(lab == j))

base <- SparseDOSSA2(template = "Stool", n_sample = 500, new_features = FALSE, verbose = FALSE)
prev <- rowMeans(base$simulated_matrices$rel > 0)
cand <- names(sort(prev, decreasing = TRUE))[1:60]
cat("candidate prevalence range:", round(range(prev[cand]), 2), "\n")

spike_df <- function(eff, n_feat = 10) {
  rbindlist(lapply(seq_len(ncol(md)), function(j) {
    f <- sample(cand, n_feat)
    data.table(metadata_datum = j, feature_spiked = f, associated_property = "abundance",
               effect_size = eff * sample(c(-1, 1), n_feat, replace = TRUE))
  }))
}
for (eff in c(0.5, 1, 2)) {
  sp <- spike_df(eff)
  sim <- SparseDOSSA2(template = "Stool", n_sample = n, new_features = FALSE,
                      spike_metadata = as.data.frame(sp), metadata_matrix = md, verbose = FALSE)
  rel <- sim$simulated_matrices$rel
  f <- sp[metadata_datum == 1, feature_spiked]
  L <- log10(rel[f, , drop = FALSE] + 1e-6)
  d <- sapply(f, function(x) abs(mean(L[x, lab == 2]) - mean(L[x, lab == 1])))
  cat(sprintf("effect=%g  median |dlog10| (cluster 2 vs 1, spiked) = %.3f\n", eff, median(d)))
}
