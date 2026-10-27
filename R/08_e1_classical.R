# E1 tren du lieu that — hai phuong phap gom cum co dien (docs/analysis_plan.md v1.2.1 §5, §6).
#
#   pam_jsd : PAM tren khoang cach Jensen-Shannon cua ho so muc chi; k* theo prediction strength
#             (50 lan chia, nguong 0,8); Calinski-Harabasz bao cao them.
#   dmm     : Dirichlet-multinomial mixture tren pseudo-count muc chi (do sau 10^4); k* theo Laplace.
#   LOCO    : voi moi cohort giu lai, fit tren cac cohort con lai roi gan nhan cho cohort giu lai
#             (PAM: medoid gan nhat; DMM: hau nghiem lon nhat), so voi gom cum rieng cohort do cung k:
#             ARI, NMI, transfer prediction strength. k dung cho LOCO = k* neu k* >= 2, nguoc lai k >= 2
#             co PS cao nhat (PAM) hoac 2 (DMM) — giong quy uoc cua AE/PCA (k_tested).
#
# Chay: Rscript R/08_e1_classical.R [n_workers]
# Vao:  data/e1/<dataset>_{unadjusted,mmuphin}.csv.gz, data/e1/<dataset>_metadata.csv
# Ra:   results/e1/classical/<dataset>__<version>__<method>.csv (tom tat), *_loco.csv, *_labels.csv

suppressMessages({library(data.table); library(parallel)})
args <- commandArgs(trailingOnly = TRUE)
N_WORKERS <- if (length(args) >= 1) as.integer(args[1]) else 12
OUT <- "results/e1/classical"
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
jobs <- CJ(dataset = c("crc_all", "crc_patients", "ibd_patients"), version = c("unadjusted", "mmuphin"),
           method = c("dmm", "pam_jsd"))
jobs <- jobs[!file.exists(file.path(OUT, paste0(dataset, "__", version, "__", method, ".csv")))]

worker <- function(dataset, version, method) {
  suppressMessages({library(data.table); library(cluster); library(DirichletMultinomial)})
  KS <- 1:8; PS_REPEATS <- 50; PS_THRESHOLD <- 0.8; MIN_PREV <- 0.10; DEPTH <- 1e4
  set.seed(2026)
  t0 <- Sys.time()
  ari <- function(a, b) {
    tab <- table(a, b); s <- function(x) sum(choose(x, 2)); n <- sum(tab)
    e <- s(rowSums(tab)) * s(colSums(tab)) / choose(n, 2)
    den <- (s(rowSums(tab)) + s(colSums(tab))) / 2 - e
    if (den == 0) return(0); (s(tab) - e) / den
  }
  nmi <- function(a, b) {
    p <- table(a, b) / length(a); pa <- rowSums(p); pb <- colSums(p)
    h <- function(q) -sum(q[q > 0] * log(q[q > 0]))
    mi <- sum(ifelse(p > 0, p * log(p / outer(pa, pb)), 0))
    if (h(pa) == 0 || h(pb) == 0) return(0); mi / sqrt(h(pa) * h(pb))   # chuan hoa trung binh nhan
  }
  jsd_matrix <- function(P) {
    n <- nrow(P); D <- matrix(0, n, n)
    for (i in 1:(n - 1)) {
      B <- P[(i + 1):n, , drop = FALSE]; A <- matrix(P[i, ], nrow(B), ncol(P), byrow = TRUE); M <- (A + B) / 2
      kl <- function(X) rowSums(ifelse(X > 0, X * log(X / M), 0))
      D[i, (i + 1):n] <- D[(i + 1):n, i] <- sqrt(pmax(0.5 * kl(A) + 0.5 * kl(B), 0))
    }
    D
  }
  ps_strength <- function(test_lab, pred) {
    s <- sapply(unique(test_lab), function(c) {
      idx <- which(test_lab == c); m <- length(idx)
      if (m < 2) return(NA); cnt <- table(pred[idx]); sum(cnt * (cnt - 1)) / (m * (m - 1))
    })
    if (all(is.na(s))) 0 else min(s, na.rm = TRUE)
  }
  ps_pam <- function(D, k, reps) {
    if (k == 1) return(1)
    n <- nrow(D)
    mean(replicate(reps, {
      perm <- sample(n); a <- perm[1:(n %/% 2)]; b <- perm[(n %/% 2 + 1):n]
      med <- a[pam(as.dist(D[a, a]), k, diss = TRUE)$id.med]
      ps_strength(pam(as.dist(D[b, b]), k, diss = TRUE)$clustering, apply(D[b, med, drop = FALSE], 1, which.min))
    }))
  }
  ch_index <- function(X, lab) {
    k <- length(unique(lab)); n <- nrow(X); mu <- colMeans(X)
    B <- sum(sapply(unique(lab), function(c) { m <- lab == c; sum(m) * sum((colMeans(X[m, , drop = FALSE]) - mu)^2) }))
    W <- sum(sapply(unique(lab), function(c) { m <- lab == c; sum(sweep(X[m, , drop = FALSE], 2, colMeans(X[m, , drop = FALSE]))^2) }))
    (B / (k - 1)) / (W / (n - k))
  }

  meta <- fread(sprintf("data/e1/%s_metadata.csv", dataset))
  ab <- fread(sprintf("data/e1/%s_%s.csv.gz", dataset, version))
  stopifnot(identical(ab$sample_id, meta$sample_id))
  rel <- as.matrix(ab[, -1]); rel[rel < 0] <- 0
  genus <- sub(" .*$", "", sub("^species:", "", colnames(rel)))     # "species:Genus species" -> Genus
  G <- t(rowsum(t(rel), genus))
  G <- G[, colMeans(G > 0) >= MIN_PREV, drop = FALSE]
  P <- G / rowSums(G)
  cohort <- meta$study_name

  if (method == "pam_jsd") {
    D <- jsd_matrix(P)
    ps <- sapply(KS, function(k) ps_pam(D, k, PS_REPEATS))
    k_star <- max(KS[ps >= PS_THRESHOLD])
    k_test <- if (k_star > 1) k_star else KS[-1][which.max(ps[-1])]
    ch <- sapply(KS[-1], function(k) ch_index(P, pam(as.dist(D), k, diss = TRUE)$clustering))
    lab <- pam(as.dist(D), k_test, diss = TRUE)$clustering
    fit_transfer <- function(src, tgt) {
      med <- src[pam(as.dist(D[src, src]), k_test, diss = TRUE)$id.med]
      list(transferred = apply(D[tgt, med, drop = FALSE], 1, which.min),
           de_novo = pam(as.dist(D[tgt, tgt]), k_test, diss = TRUE)$clustering)
    }
    extra <- data.table(k_ch = KS[-1][which.max(ch)])
    extra[, paste0("ps_k", KS) := as.list(ps)]
  } else {
    C <- round(P * DEPTH)
    fits <- lapply(KS, function(k) dmn(C, k, verbose = FALSE))
    lap <- sapply(fits, laplace)
    k_star <- KS[which.min(lap)]
    k_test <- max(k_star, 2L)
    lab <- apply(mixture(fits[[k_test]]), 1, which.max)
    fit_transfer <- function(src, tgt) {
      f <- dmn(C[src, ], k_test, verbose = FALSE)
      list(transferred = apply(predict(f, C[tgt, ]), 1, which.max),
           de_novo = apply(mixture(dmn(C[tgt, ], k_test, verbose = FALSE)), 1, which.max))
    }
    extra <- data.table(k_ch = NA_integer_)
    extra[, paste0("laplace_k", KS) := as.list(lap)]
  }

  loco <- rbindlist(lapply(sort(unique(cohort)), function(g) {
    src <- which(cohort != g); tgt <- which(cohort == g)
    r <- fit_transfer(src, tgt)
    data.table(kind = method, held_out = g, n = length(tgt), k = k_test,
               ari = ari(r$transferred, r$de_novo), nmi = nmi(r$transferred, r$de_novo),
               ps_transfer = ps_strength(r$de_novo, r$transferred))
  }))
  base <- paste0(dataset, "__", version, "__", method)
  fwrite(loco[, `:=`(dataset = dataset, version = version, method = method)], file.path(OUT, paste0(base, "_loco.csv")))
  fwrite(data.table(sample_id = meta$sample_id, cluster = lab), file.path(OUT, paste0(base, "_labels.csv")))
  summ <- data.table(dataset, version, method, n = nrow(P), n_genera = ncol(P), k_star, k_tested = k_test,
                     loco_median_ari = median(loco$ari), loco_median_ps_transfer = median(loco$ps_transfer),
                     nmi_cluster_cohort = nmi(cohort, lab),
                     cluster_sizes = paste(tabulate(lab), collapse = ";"),
                     minutes = round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), extra)
  fwrite(summ, file.path(OUT, paste0(base, ".csv")))      # cuoi cung: danh dau da xong
  summ
}

cat(nrow(jobs), "jobs to do,", N_WORKERS, "workers\n")
if (nrow(jobs)) {
  cl <- makeCluster(min(N_WORKERS, nrow(jobs)))
  clusterExport(cl, "OUT")
  res <- parLapplyLB(cl, seq_len(nrow(jobs)), function(i, jobs, worker) worker(jobs$dataset[i], jobs$version[i], jobs$method[i]),
                     jobs = jobs, worker = worker)
  stopCluster(cl)
}
all <- rbindlist(lapply(list.files(OUT, pattern = "__(dmm|pam_jsd)\\.csv$", full.names = TRUE), fread), fill = TRUE)
fwrite(all, "results/tables/e1_classical_summary.csv")
print(all[, .(dataset, version, method, k_star, k_tested, loco_median_ari, loco_median_ps_transfer, nmi_cluster_cohort, minutes)])
writeLines(capture.output(sessionInfo()), "results/sessionInfo_08_e1_classical.txt")
