# SparseDOSSA2 (Thi nghiem 0) da bi go khoi Bioconductor 3.23 -> cai tu GitHub.
# Chay: Rscript R/00b_install_sparsedossa2.R

options(repos = c(CRAN = "https://cloud.r-project.org"), Ncpus = 1)
lib <- Sys.getenv("R_LIBS_USER")
if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes", lib = lib)
remotes::install_github("biobakery/SparseDOSSA2", lib = lib, upgrade = "never",
                        dependencies = TRUE, build_vignettes = FALSE)
library(SparseDOSSA2)
cat("SparseDOSSA2", as.character(packageVersion("SparseDOSSA2")), "OK\n")
