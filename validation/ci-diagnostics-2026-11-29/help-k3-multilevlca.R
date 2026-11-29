# equivalence/lca-packages, case help_k3: multilevLCA 2.1.7 from its own initialisations under seeds
# 1-10 (kmea = TRUE: k-means on principal-component scores; kmea = FALSE: k-modes), against lca().
# Run on ci: R CMD INSTALL . && Rscript validation/ci-diagnostics-2026-11-29/help-k3-multilevlca.R
suppressPackageStartupMessages(library(latents))
setwd("equivalence")
source(file.path("lca-packages", "compare-functions.R"))
case <- Filter(function(item) identical(item$name, "help_k3"), lca_cases())[[1L]]
data <- case$data[case$items]
starts <- expand.grid(seed = seq_len(10L), kmea = c(TRUE, FALSE))
rows <- do.call(rbind, Map(function(seed, kmea) {
  fit <- withr::with_seed(seed, multilevLCA::multiLCA(data, case$items, case$classes,
    numFreeCores = 1L, sequential = TRUE, tol = 1e-12, maxIter = 100000L, kmea = kmea, verbose = FALSE))
  data.frame(seed = seed, kmea = kmea, log_likelihood = utils::tail(as.numeric(fit$LLKSeries), 1L),
             shares = paste(sprintf("%.6f", sort(fit$vPi)), collapse = " "))
}, starts$seed, starts$kmea))
print(rows, digits = 12, row.names = FALSE)
# Unseeded, as the kit called it before: the stream left by whatever ran first in the session.
unseeded <- multilevLCA::multiLCA(data, case$items, case$classes, numFreeCores = 1L, sequential = TRUE,
                                  tol = 1e-12, maxIter = 100000L, verbose = FALSE)
cat(sprintf("unseeded call: log likelihood %.10f\n", utils::tail(as.numeric(unseeded$LLKSeries), 1L)))
ours <- fit_latents_lca(case)
cat(sprintf("lca(): log likelihood %.10f\n", ours$log_likelihood))
comparison <- compare_solution(case, "multilevLCA", ours, fit_multilevlca(case))
print(comparison, digits = 6, row.names = FALSE)
print(sessionInfo()$platform); print(extSoftVersion()[["BLAS"]])
