# Cai dat cac goi R can thiet.
# Chay: Rscript R/00_install_packages.R

options(repos = c(CRAN = "https://cloud.r-project.org"), Ncpus = 1)  # Ncpus > 1 can make (Rtools) ngay ca voi goi thuan R

lib <- Sys.getenv("R_LIBS_USER")
dir.create(lib, recursive = TRUE, showWarnings = FALSE)
.libPaths(c(lib, .libPaths()))

if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager", lib = lib)

cran_pkgs <- c("data.table", "R.utils", "vegan", "jsonlite", "sessioninfo", "tmvtnorm", "future")
bioc_pkgs <- c(
  "curatedMetagenomicData",  # du lieu chinh (MetaPhlAn 3)
  "mia",                     # tien ich TreeSummarizedExperiment
  "MMUPHin",                 # hieu chinh hieu ung lo, danh gia cau truc lien nghien cuu
  "ANCOMBC",                 # dien giai sinh hoc (Noi dung 5)
  "DirichletMultinomial"     # doi chung DMM (Noi dung 2)
)

need <- setdiff(c(cran_pkgs, bioc_pkgs), rownames(installed.packages()))
if (length(need)) BiocManager::install(need, lib = lib, ask = FALSE, update = FALSE)

ok <- vapply(c(cran_pkgs, bioc_pkgs), requireNamespace, logical(1), quietly = TRUE)
print(ok)
cat("Bioconductor:", as.character(BiocManager::version()), "\n")
if (!all(ok)) quit(status = 1)

# SparseDOSSA2 (Thi nghiem 0) da bi go khoi Bioconductor 3.23; cai tu GitHub khi den Noi dung 3:
#   BiocManager::install("biobakery/SparseDOSSA2")  # can Rtools neu goi co ma C/C++
