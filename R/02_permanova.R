# Noi dung 1 — Ty le bien thien do cohort va do benh (PERMANOVA, khoang cach Aitchison).
# Day la thong tin mo ta can co TRUOC khi dang ky ke hoach phan tich: neu cohort giai thich
# nhieu hon benh, hieu chinh hieu ung lo phai la mot phan cua phan tich chinh.
#
# Dau ra: results/tables/permanova.csv
# Chay: Rscript R/02_permanova.R

suppressMessages({library(data.table); library(vegan)})
set.seed(2026)
MIN_PREV <- 0.10
NPERM <- 999

aitchison <- function(ab) {
  ab <- as.matrix(ab)
  ab <- ab[, colMeans(ab > 0) >= MIN_PREV, drop = FALSE]
  P <- ab / rowSums(ab)
  P[P == 0] <- 0.5 * min(P[P > 0])          # pseudo-count = 1/2 gia tri khac 0 nho nhat
  L <- log(P / rowSums(P))
  dist(L - rowMeans(L))                     # Euclid tren CLR = khoang cach Aitchison
}

run <- function(prefix, subset_label, keep, formula_rhs) {
  meta <- fread(sprintf("data/processed/%s_metadata.csv", prefix))
  ab <- fread(sprintf("data/processed/%s_abundance.csv.gz", prefix))
  stopifnot(identical(ab$sample_id, meta$sample_id))
  idx <- keep(meta)
  meta <- meta[idx]
  d <- aitchison(ab[idx, -1])
  meta[, `:=`(cohort = factor(study_name), disease = factor(label))]
  fit <- adonis2(as.formula(paste("d ~", formula_rhs)), data = meta, by = "margin", permutations = NPERM)
  data.table(disease_set = toupper(prefix), subset = subset_label, n = nrow(meta),
             term = rownames(fit), df = fit$Df, R2 = round(fit$R2, 4), p = fit$`Pr(>F)`)
}

res <- rbind(
  # CRC: tat ca cohort deu co ca benh va doi chung -> tach duoc cohort va benh
  run("crc", "all", function(m) rep(TRUE, nrow(m)), "cohort + disease"),
  run("crc", "patients", function(m) m$label == 1, "cohort"),
  # IBD: chi NielsenHB_2014 co du doi chung; nhom benh nhan dung cho gom cum trong benh
  run("ibd", "patients", function(m) m$label == 1, "cohort"),
  run("ibd", "NielsenHB_2014", function(m) m$study_name == "NielsenHB_2014", "disease")
)
fwrite(res, "results/tables/permanova.csv")
print(res)
