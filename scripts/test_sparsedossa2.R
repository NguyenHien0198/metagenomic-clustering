# Kiem tra nhanh SparseDOSSA2 voi template co san (HMP Stool) — khong dung du lieu that.
suppressMessages(library(SparseDOSSA2))
t0 <- Sys.time()
sim <- SparseDOSSA2(template = "Stool", n_sample = 200, new_features = FALSE, verbose = FALSE)
print(Sys.time() - t0)
str(sim, max.level = 1)
cat("rel abundance dims:", dim(sim$simulated_matrices$rel), "\n")
cat("zero fraction:", mean(sim$simulated_matrices$rel == 0), "\n")
print(names(formals(SparseDOSSA2)))
