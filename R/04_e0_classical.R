# Thi nghiem 0 — hieu chuan hai phuong phap gom cum co dien tren du lieu mo phong.
#
#   pam_jsd : PAM tren khoang cach Jensen-Shannon cua ho so muc chi (Arumugam et al. 2011).
#             k* theo prediction strength (cung quy tac voi cac phuong phap khac); bao cao them
#             k theo chi so Calinski-Harabasz (tieu chi goc cua Arumugam).
#   dmm     : Dirichlet-multinomial mixture (Holmes et al. 2012) tren pseudo-count muc chi.
#             k* theo xap xi Laplace (tieu chi goc; k = 1 la lua chon hop le) vi prediction strength
#             can ~200 lan fit DMM moi bo du lieu (khong kha thi); PS duoc tinh them tai k*.
#
# Chay: Rscript R/04_e0_classical.R [n_workers] [ps_repeats] [file_glob] [sim_dir] [tag] [k_max] [dmm_ps_repeats]
#   Ban thu (pilot): mac dinh -> data/sim, results/e0_classical/, results/tables/e0_classical_runs.csv
#   Ban dang ky:     Rscript R/04_e0_classical.R 18 50 "*.csv.gz" data/sim_registered/n650 registered_n650 8
#                    -> results/e0_registered/classical_<tag>/, results/tables/e0_classical_runs_<tag>.csv

suppressMessages({library(data.table); library(parallel)})
args <- commandArgs(trailingOnly = TRUE)
N_WORKERS  <- if (length(args) >= 1) as.integer(args[1]) else 12
PS_REPEATS <- if (length(args) >= 2) as.integer(args[2]) else 20
GLOB       <- if (length(args) >= 3) args[3] else "*.csv.gz"
SIM_DIR    <- if (length(args) >= 4) args[4] else "data/sim"
TAG        <- if (length(args) >= 5) args[5] else ""
K_MAX      <- if (length(args) >= 6) as.integer(args[6]) else 6L
KS <- 1:K_MAX
PS_THRESHOLD <- 0.8
MIN_PREV <- 0.10
DEPTH <- 1e4      # do sau pseudo-count cho DMM
DMM_PS_REPEATS <- if (length(args) >= 7) as.integer(args[7]) else 5   # PS tai k* chi la chi so phu cho DMM
# (khong thuoc ket qua dang ky); moi lan lap can 2 lan fit DMM (cham). 0 = bo qua (ban dang ky n = 1.300).
CKPT <- if (TAG == "") "results/e0_classical" else file.path("results/e0_registered", paste0("classical_", TAG))
OUT  <- if (TAG == "") "results/tables/e0_classical_runs.csv" else sprintf("results/tables/e0_classical_runs_%s.csv", TAG)
dir.create(CKPT, recursive = TRUE, showWarnings = FALSE)

files <- Sys.glob(file.path(SIM_DIR, GLOB))
files <- files[!grepl("_truth", files)]
done <- sub("\\.csv$", "", list.files(CKPT, pattern = "\\.csv$"))
todo <- files[!sub("\\.csv\\.gz$", "", basename(files)) %in% done]

worker <- function(path) {
  suppressMessages({library(data.table); library(cluster); library(DirichletMultinomial)})
  ari <- function(a, b) {
    tab <- table(a, b); s <- function(x) sum(choose(x, 2)); n <- sum(tab)
    e <- s(rowSums(tab)) * s(colSums(tab)) / choose(n, 2)
    den <- (s(rowSums(tab)) + s(colSums(tab))) / 2 - e
    if (den == 0) return(0); (s(tab) - e) / den
  }
  jsd_matrix <- function(P) {
    P <- P / rowSums(P); n <- nrow(P); D <- matrix(0, n, n)
    for (i in 1:(n - 1)) {
      A <- P[i, ]; B <- P[(i + 1):n, , drop = FALSE]
      M <- (matrix(A, nrow(B), length(A), byrow = TRUE) + B) / 2
      klA <- rowSums(ifelse(matrix(A, nrow(B), length(A), byrow = TRUE) > 0,
                            matrix(A, nrow(B), length(A), byrow = TRUE) * log(matrix(A, nrow(B), length(A), byrow = TRUE) / M), 0))
      klB <- rowSums(ifelse(B > 0, B * log(B / M), 0))
      D[i, (i + 1):n] <- D[(i + 1):n, i] <- sqrt(pmax(0.5 * klA + 0.5 * klB, 0))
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
      fa <- pam(as.dist(D[a, a]), k, diss = TRUE); med <- a[fa$id.med]
      pred <- apply(D[b, med, drop = FALSE], 1, which.min)
      ps_strength(pam(as.dist(D[b, b]), k, diss = TRUE)$clustering, pred)
    }))
  }
  ps_dmm <- function(C, k, reps) {
    if (k == 1) return(1)
    n <- nrow(C)
    mean(replicate(reps, {
      perm <- sample(n); a <- perm[1:(n %/% 2)]; b <- perm[(n %/% 2 + 1):n]
      fa <- dmn(C[a, ], k, verbose = FALSE)
      pred <- apply(predict(fa, C[b, ]), 1, which.max)
      ps_strength(apply(mixture(dmn(C[b, ], k, verbose = FALSE)), 1, which.max), pred)
    }))
  }
  ch_index <- function(X, lab) {
    k <- length(unique(lab)); n <- nrow(X); mu <- colMeans(X)
    B <- sum(sapply(unique(lab), function(c) { m <- lab == c; sum(m) * sum((colMeans(X[m, , drop = FALSE]) - mu)^2) }))
    W <- sum(sapply(unique(lab), function(c) { m <- lab == c; sum(sweep(X[m, , drop = FALSE], 2, colMeans(X[m, , drop = FALSE]))^2) }))
    (B / (k - 1)) / (W / (n - k))
  }

  name <- sub("\\.csv\\.gz$", "", basename(path))
  scenario <- sub("_rep\\d+$", "", name); rep <- as.integer(sub(".*_rep", "", name))
  truth <- fread(sub("\\.csv\\.gz$", "_truth.csv", path))$truth
  rel <- as.matrix(fread(path)[, -1])
  true_k <- if (startsWith(scenario, "clusters")) as.integer(sub(".*_k(\\d)_.*", "\\1", scenario)) else 1L
  set.seed(2026 + rep)

  # chi: "k__...|g__X|s__X_y" (template HMP) hoac "X y" (template CRC) -> X
  genus <- if (any(grepl("|s__", colnames(rel), fixed = TRUE))) sub("\\|s__.*$", "", colnames(rel)) else sub(" .*$", "", colnames(rel))
  G <- t(rowsum(t(rel), genus))
  G <- G[, colMeans(G > 0) >= MIN_PREV, drop = FALSE]
  G <- G[rowSums(G) > 0, , drop = FALSE]; truth <- truth[seq_len(nrow(G))]
  P <- G / rowSums(G)

  # PAM-JSD
  D <- jsd_matrix(P)
  ps <- sapply(KS, function(k) ps_pam(D, k, PS_REPEATS))
  ok <- KS[ps >= PS_THRESHOLD]; k_ps <- max(ok)
  ch <- sapply(KS[-1], function(k) ch_index(P, pam(as.dist(D), k, diss = TRUE)$clustering))
  pam_row <- data.table(scenario, rep, method = "pam_jsd", true_k, k_star = k_ps, k_alt = KS[-1][which.max(ch)],
                        ari_at_true_k = if (true_k > 1) ari(truth, pam(as.dist(D), true_k, diss = TRUE)$clustering) else NA_real_)
  pam_row[, paste0("ps_k", KS) := as.list(ps)]

  # DMM
  C <- round(P * DEPTH)
  fits <- lapply(KS, function(k) dmn(C, k, verbose = FALSE))
  lap <- sapply(fits, laplace); k_lap <- KS[which.min(lap)]
  dmm_row <- data.table(scenario, rep, method = "dmm", true_k, k_star = k_lap,
                        k_alt = NA_integer_,
                        ari_at_true_k = if (true_k > 1) ari(truth, apply(mixture(fits[[true_k]]), 1, which.max)) else NA_real_,
                        ps_at_kstar = if (DMM_PS_REPEATS > 0) ps_dmm(C, k_lap, DMM_PS_REPEATS) else NA_real_)
  out <- rbind(pam_row, dmm_row, fill = TRUE)
  fwrite(out, file.path(CKPT, paste0(name, ".csv")))      # checkpoint: chay lai se bo qua bo da xong
  out
}

cat(length(files), "datasets,", length(todo), "to do,", N_WORKERS, "workers\n")
if (length(todo)) {
  cl <- makeCluster(N_WORKERS)
  clusterExport(cl, c("KS", "PS_THRESHOLD", "MIN_PREV", "DEPTH", "PS_REPEATS", "DMM_PS_REPEATS", "CKPT"))
  t0 <- Sys.time()
  invisible(parLapplyLB(cl, todo, worker))
  stopCluster(cl)
  cat("elapsed:", format(Sys.time() - t0), "\n")
}
res <- rbindlist(lapply(list.files(CKPT, pattern = "\\.csv$", full.names = TRUE), fread), fill = TRUE)
res <- res[paste0(scenario, "_rep", sprintf("%02d", rep)) %in% sub("\\.csv\\.gz$", "", basename(files))]
fwrite(res, OUT)
res[, `:=`(det = k_star == true_k, fp = k_star > 1)]
print(res[true_k == 1, .(fpr = mean(fp)), by = .(method, scenario)])
print(res[true_k > 1, .(detection = mean(det), ari_true_k = mean(ari_at_true_k)), by = method])
