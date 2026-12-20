# Writes fixtures/methods-fit-mplus.json: what Mplus 9.1.1 prints of the sample
# and of the fit in runs whose estimates are already stored in the fixtures of
# their own models (multivariate-outcomes-mplus.json, growth-integrated-mplus.json,
# multilevel-random-mplus.json, joint-survival-mplus.json,
# survival-mixture-mplus.json): the number of observations and of clusters, the
# number of free parameters, the log likelihood, AIC, BIC, the sample-size
# adjusted BIC and the entropy. The reference of nobs() and of the fit table of
# summary() in test-methods-*.R.
#
# One row per run: kit (the folder under equivalence/), run (the output file
# without .out), n_observations, n_clusters (NA for a single-level run),
# n_parameters, log_likelihood, aic, bic, sabic, entropy (NA with one class).
# Every number is as Mplus prints it (three decimals).
#
# Run from the package root with the kits restored (equivalence/README.md), or
# with LATENTS_KITS naming the folder that holds them:
#   Rscript tests/equivalence/fixtures/make-methods-fit-mplus.R

kits <- Sys.getenv("LATENTS_KITS", "equivalence")
stopifnot("run from the package root" = file.exists("DESCRIPTION"),
          "the kits are restored" = dir.exists(kits))

runs <- data.frame(
  kit = c("multivariate-outcomes", "multivariate-outcomes", "growth-integrated",
          "growth-integrated", "multilevel-parametric", "multilevel-parametric",
          "multilevel-parametric", "joint-survival", "survival-mixtures",
          "survival-mixtures", "survival-mixtures", "survival-mixtures"),
  run = c("mvreg-equal", "parallel-equal", "ex8.3fine", "ex8.4fine", "reg09_a_fine",
          "ml04_lca2_fine", "ml04_lpa_fine", "jointcox2", "cox1", "cox2ml", "exponential2",
          "discrete2"),
  data = c("multivariate-outcomes-mvreg.csv", "multivariate-outcomes-parallel.csv",
           "growth-integrated-ex8.3.dat", "growth-integrated-ex8.4.dat",
           "multilevel-random-rega.csv", "multilevel-random-ex106.csv",
           "multilevel-random-lpa.csv", "joint-survival-short.csv", "survival-aft-weibull.csv",
           "survival-aft-weibull.csv", "survival-aft-exponential.csv", "survival-discrete.csv"),
  stringsAsFactors = FALSE)

read_fit <- function(kit, run) {
  lines <- readLines(file.path(kits, kit, "mplus", paste0(run, ".out")))
  value <- function(pattern) {
    found <- grep(pattern, lines, value = TRUE)
    if (!length(found)) return(NA_real_)
    as.numeric(sub(".*\\s(-?[0-9.]+)\\s*$", "\\1", found[[1L]]))
  }
  data.frame(kit = kit, run = run,
             n_observations = value("^Number of observations"),
             n_clusters = value("^\\s+Number of clusters"),
             n_parameters = value("^Number of Free Parameters"),
             log_likelihood = value("^\\s+H0 Value"),
             aic = value("Akaike \\(AIC\\)"),
             bic = value("Bayesian \\(BIC\\)"),
             sabic = value("Sample-Size Adjusted BIC"),
             entropy = value("^\\s+Entropy\\s"),
             version = sub("^Mplus VERSION ([0-9.]+).*$", "\\1",
                           grep("^Mplus VERSION", lines, value = TRUE)[[1L]]),
             stringsAsFactors = FALSE)
}
fit <- do.call(rbind, Map(read_fit, runs$kit, runs$run))
rownames(fit) <- NULL
stopifnot("one Mplus version" = length(unique(fit$version)) == 1L,
          "every run states its sample and its fit" =
            !anyNA(fit[c("n_observations", "n_parameters", "log_likelihood", "aic", "bic")]))

inputs <- file.path("tests", "equivalence", "data", unique(runs$data))
stopifnot("the data of every run are in tests/equivalence/data" = all(file.exists(inputs)))
content <- list(
  fit = fit[setdiff(names(fit), "version")],
  provenance = list(
    program = "Mplus", version = fit$version[[1L]],
    generated_by = "tests/equivalence/fixtures/make-methods-fit-mplus.R",
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    data = lapply(inputs, \(path) list(path = path, sha256 = unname(tools::sha256sum(path)))),
    source = paste("Mplus 9.1.1 outputs (*.out) of the kits equivalence/multivariate-outcomes,",
                   "growth-integrated, multilevel-parametric, joint-survival and",
                   "survival-mixtures: the SUMMARY OF ANALYSIS and MODEL FIT INFORMATION",
                   "sections")))
jsonlite::write_json(content, file.path("tests", "equivalence", "fixtures",
                                        "methods-fit-mplus.json"),
                     auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
