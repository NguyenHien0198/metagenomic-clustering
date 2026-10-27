# MaAsLin2 cluster x disease interaction, CRC-all (exploratory; docs/analysis_plan.md v1.2.1 §6, E2).
#
# Model per species (CLR, prevalence >= 10%, computed in scripts/11_maaslin2_input.py):
#   CLR ~ cluster + disease + cluster_x_disease + (1 | cohort)       (linear mixed model, MaAsLin2 "LM")
# cluster = AE-16 + diagonal GMM partition (seed 2026, k = 2; 1 = CRC-enriched half), disease = CRC (1) vs
# control (0). The interaction coefficient is the difference in the CRC-vs-control CLR shift between the two
# halves. MaAsLin2 1.x has no formula interface, so the product term is given as a numeric covariate.
# Already transformed: normalization = NONE, transform = NONE, no standardisation. BH q < 0.25 (default).
#
# Run: Rscript R/09_maaslin2_interaction.R
# Out: results/maaslin2/<version>/ (MaAsLin2 output), results/tables/maaslin2_interaction_summary.csv

suppressMessages({library(Maaslin2); library(data.table)})
dir.create("results/maaslin2", recursive = TRUE, showWarnings = FALSE)
summ <- rbindlist(lapply(c("unadjusted", "mmuphin"), function(v) {
  feat <- read.delim(sprintf("data/maaslin2/crc_all_%s_clr.tsv", v), row.names = 1, check.names = FALSE)
  meta <- read.delim(sprintf("data/maaslin2/crc_all_%s_metadata.tsv", v), row.names = 1)
  out <- file.path("results/maaslin2", v)
  fit <- Maaslin2(feat, meta, out, min_prevalence = 0, min_abundance = -Inf, normalization = "NONE",
                  transform = "NONE", standardize = FALSE, analysis_method = "LM",
                  fixed_effects = c("cluster", "disease", "cluster_x_disease"), random_effects = "cohort",
                  max_significance = 0.25, plot_heatmap = FALSE, plot_scatter = FALSE, cores = 4)
  r <- as.data.table(fit$results)[, version := v]
  fwrite(r, file.path(out, "all_results_with_version.tsv"), sep = "\t")
  r
}))
fwrite(summ, "results/tables/maaslin2_all_results.csv")
cat("\nSignificant (q < 0.25) by term:\n")
print(summ[qval < 0.25, .N, by = .(version, metadata)])
cat("\nInteraction terms, q < 0.25:\n")
print(summ[metadata == "cluster_x_disease" & qval < 0.25][order(version, qval),
           .(version, feature, coef = signif(coef, 3), stderr = signif(stderr, 3), qval = signif(qval, 3))])
both <- intersect(summ[version == "unadjusted" & metadata == "cluster_x_disease" & qval < 0.25, feature],
                  summ[version == "mmuphin" & metadata == "cluster_x_disease" & qval < 0.25, feature])
cat("\nInteraction q < 0.25 in both versions:", length(both), "\n"); print(both)
fwrite(summ[metadata == "cluster_x_disease"][order(version, qval)], "results/tables/maaslin2_interaction_summary.csv")
writeLines(capture.output(sessionInfo()), "results/sessionInfo_09_maaslin2.txt")
