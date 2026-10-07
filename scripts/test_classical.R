# Kiem tra API va thoi gian chay cua PAM-JSD va DMM tren mot bo du lieu mo phong (khong dung du lieu that).
suppressMessages({library(DirichletMultinomial); library(cluster); library(data.table)})
d <- fread("data/sim/clusters_k3_s3_rep01.csv.gz")
truth <- fread("data/sim/clusters_k3_s3_rep01_truth.csv")$truth
rel <- as.matrix(d[, -1])
genus <- sub("\\|s__.*$", "", colnames(rel))
G <- t(rowsum(t(rel), genus))                          # mau x chi
cat("species:", ncol(rel), " genera:", ncol(G), "\n")
G <- G[, colMeans(G > 0) >= 0.1, drop = FALSE]
cat("genera after 10% prevalence:", ncol(G), "\n")

jsd <- function(P) {                                  # khoang cach Jensen-Shannon (sqrt JSD) giua cac hang
  P <- P / rowSums(P); n <- nrow(P); D <- matrix(0, n, n)
  kl <- function(a, b) { m <- a > 0; sum(a[m] * log(a[m] / b[m])) }
  for (i in 1:(n - 1)) for (j in (i + 1):n) {
    m <- (P[i, ] + P[j, ]) / 2
    D[i, j] <- D[j, i] <- sqrt(0.5 * kl(P[i, ], m) + 0.5 * kl(P[j, ], m))
  }
  as.dist(D)
}
t0 <- Sys.time(); D <- jsd(G); cat("JSD", format(Sys.time() - t0), "\n")
t0 <- Sys.time(); p <- pam(D, 3, diss = TRUE); cat("PAM k=3", format(Sys.time() - t0), " ARI vs truth:",
  mclust_ari <- {tab <- table(p$clustering, truth); n <- sum(tab); s <- function(x) sum(choose(x, 2));
  e <- s(rowSums(tab)) * s(colSums(tab)) / choose(n, 2); (s(tab) - e) / ((s(rowSums(tab)) + s(colSums(tab))) / 2 - e)}, "\n")

C <- round(G / rowSums(G) * 1e4)                      # pseudo-counts (do sau 10.000) cho DMM
t0 <- Sys.time(); fits <- lapply(1:4, function(k) dmn(C, k, verbose = FALSE)); cat("DMM k=1..4", format(Sys.time() - t0), "\n")
print(sapply(fits, laplace))
pr <- predict(fits[[3]], C[1:5, ])
print(round(pr, 3))
