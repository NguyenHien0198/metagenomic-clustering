# ANCOM-BC2 signatures of the AE-16 k = 2 partition, compared with enterotype drivers
# (exploratory; docs/analysis_plan.md v1.2.1 §9).
#
# Genus-level pseudo-counts (relative abundance closed per sample x 10^4, as for DMM in R/08_e1_classical.R),
# prevalence >= 10%. Model: genus ~ cluster + disease (CRC-all) or ~ cluster (IBD-patients), random intercept
# for cohort. Cluster = AE-16 + diagonal GMM partition of seed 2026 at k = 2, unadjusted data; coded 1 = the
# cluster with the higher mean Bacteroides CLR (sign convention only).
# Comparison: LFC of Bacteroides, Prevotella, Ruminococcus (enterotype drivers, Arumugam 2011) and
# Faecalibacterium (low in Bact2, Vieira-Silva 2020); ARI of the AE partition with PAM-JSD k = 2 (E1).
#
# Run: Rscript R/10_ancombc2_enterotype.R
# Out: results/tables/ancombc2_<dataset>.csv, results/tables/ancombc2_enterotype_drivers.csv

suppressMessages({library(data.table); library(ANCOMBC); library(TreeSummarizedExperiment)})
DRIVERS <- c("Bacteroides", "Prevotella", "Ruminococcus", "Faecalibacterium")
ari <- function(a, b) {
  tab <- table(a, b); s <- function(x) sum(choose(x, 2)); n <- sum(tab)
  e <- s(rowSums(tab)) * s(colSums(tab)) / choose(n, 2)
  (s(tab) - e) / ((s(rowSums(tab)) + s(colSums(tab))) / 2 - e)
}

drivers <- rbindlist(lapply(c("crc_all", "ibd_patients"), function(d) {
  meta <- fread(sprintf("data/e1/%s_metadata.csv", d))
  ab <- fread(sprintf("data/e1/%s_unadjusted.csv.gz", d))
  stopifnot(identical(ab$sample_id, meta$sample_id))
  rel <- as.matrix(ab[, -1]); rel[rel < 0] <- 0
  genus <- sub(" .*$", "", sub("^species:", "", colnames(rel)))
  G <- t(rowsum(t(rel), genus))
  G <- G[, colMeans(G > 0) >= 0.10, drop = FALSE]
  C <- round(G / rowSums(G) * 1e4)
  lab <- fread(sprintf("results/e1/%s__unadjusted__ae__2026_labels.csv", d))[match(meta$sample_id, sample_id), cluster]
  clr_b <- log(G[, "Bacteroides"] + 1e-6); clr_b <- clr_b - rowMeans(log(G + 1e-6))
  if (mean(clr_b[lab == 1]) < mean(clr_b[lab == 0])) lab <- 1L - lab
  cd <- DataFrame(cluster = factor(lab), disease = factor(meta$label), cohort = meta$study_name,
                  row.names = meta$sample_id)
  tse <- TreeSummarizedExperiment(assays = list(counts = t(C)), colData = cd)
  fix <- if (length(unique(meta$label)) > 1) "cluster + disease" else "cluster"
  set.seed(2026)
  fit <- ancombc2(data = tse, assay_name = "counts", fix_formula = fix, rand_formula = "(1 | cohort)",
                  p_adj_method = "holm", prv_cut = 0, group = NULL, struc_zero = FALSE, neg_lb = FALSE,
                  alpha = 0.05, pseudo_sens = FALSE, n_cl = 4, verbose = FALSE)
  res <- as.data.table(fit$res)[, dataset := d]
  fwrite(res, sprintf("results/tables/ancombc2_%s.csv", d))
  pam <- fread(sprintf("results/e1/classical/%s__unadjusted__pam_jsd_labels.csv", d))
  stopifnot(identical(pam$sample_id, meta$sample_id))
  cat(d, ": genera", ncol(C), "| cluster sizes", tabulate(lab + 1), "| ARI(AE, PAM-JSD k=2) =",
      round(ari(lab, pam$cluster), 3), "| significant (Holm 0.05):", sum(res$diff_cluster1), "\n")
  dr <- res[taxon %in% DRIVERS, .(dataset = d, taxon, lfc = lfc_cluster1, se = se_cluster1,
                                  q = q_cluster1, significant = diff_cluster1)]
  top <- res[order(-abs(lfc_cluster1))][diff_cluster1 == TRUE][1:10, .(taxon, lfc = round(lfc_cluster1, 2))]
  cat("  top genera by |LFC|:\n"); print(top)
  dr[, ari_ae_pam := ari(lab, pam$cluster)]
}))
fwrite(drivers, "results/tables/ancombc2_enterotype_drivers.csv")
print(drivers)
writeLines(capture.output(sessionInfo()), "results/sessionInfo_10_ancombc2.txt")
