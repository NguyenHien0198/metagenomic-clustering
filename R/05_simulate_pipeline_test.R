# Bo du lieu mo phong de kiem thu dau-cuoi Thi nghiem 1 va 2 (KHONG dung du lieu that).
# Cau truc giong du lieu CRC: 10 cohort gia (hieu ung lo), 2 cum that, nhan benh/khoe.
#
# Chay: Rscript R/05_simulate_pipeline_test.R [variant]
#   variant = "independent" (mac dinh): tin hieu benh doc lap voi cum (H3 phai KHONG duoc ung ho)
#   variant = "interaction": tin hieu benh chi co o cum 2 (doi chung duong cho H3)
# Dau ra: data/sim_pipeline[_interaction]/{abundance.csv.gz, metadata.csv}

suppressMessages({library(SparseDOSSA2); library(data.table)})
VARIANT <- if (length(commandArgs(TRUE)) >= 1) commandArgs(TRUE)[1] else "independent"
set.seed(7)
N_COHORT <- 10; N_PER <- 130; N <- N_COHORT * N_PER
out <- if (VARIANT == "interaction") "data/sim_pipeline_interaction" else "data/sim_pipeline"
dir.create(out, recursive = TRUE, showWarnings = FALSE)

base <- SparseDOSSA2(template = "Stool", n_sample = 1000, new_features = FALSE, verbose = FALSE)
cand <- names(sort(rowMeans(base$simulated_matrices$rel > 0), decreasing = TRUE))[1:60]

cohort  <- rep(seq_len(N_COHORT), each = N_PER)
cluster <- sample(1:2, N, replace = TRUE)
label   <- rbinom(N, 1, 0.5)

md <- cbind(sapply(2:N_COHORT, function(j) as.numeric(cohort == j)),   # 9 cot: hieu ung lo
            as.numeric(cluster == 2),                                  # 1 cot: cum
            if (VARIANT == "interaction") label * (cluster == 2) else label)  # 1 cot: benh
spike <- function(col, n, eff) data.table(metadata_datum = col, feature_spiked = sample(cand, n),
                                          associated_property = "abundance",
                                          effect_size = eff * sample(c(-1, 1), n, replace = TRUE))
sp <- rbindlist(c(lapply(1:(N_COHORT - 1), function(j) spike(j, 10, 2)),   # lo: yeu-vua
                  list(spike(N_COHORT, 40, 8)),                            # cum: tach biet ro (s3)
                  list(spike(N_COHORT + 1, 20, if (VARIANT == "interaction") 4 else 2))))  # benh
sim <- SparseDOSSA2(template = "Stool", n_sample = N, new_features = FALSE,
                    spike_metadata = as.data.frame(sp), metadata_matrix = md, verbose = FALSE)
rel <- t(sim$simulated_matrices$rel)
keep <- rowSums(rel) > 0
ids <- sprintf("P%04d", seq_len(N))[keep]
fwrite(data.table(sample_id = ids, rel[keep, ]), file.path(out, "abundance.csv.gz"))
fwrite(data.table(sample_id = ids, study_name = sprintf("cohort%02d", cohort[keep]),
                  label = label[keep], truth_cluster = cluster[keep]), file.path(out, "metadata.csv"))
cat("pipeline test data:", sum(keep), "samples x", ncol(rel), "species\n")
