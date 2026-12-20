# Writes fixtures/survey-design-verbs-mplus.json, the stored reference of the
# Mplus comparisons in test-survey-design-verbs.R, from the SAVEDATA RESULTS
# files of equivalence/mplus-complex-verbs/ (make-kit.R, run-kit.sh; files in
# returned/), and copies the kit's data to tests/equivalence/data/.
#
#   v01  regression mixture, 2 classes: strata, clusters, weights, SFRACTION
#   v02  v01 on a subpopulation (SUBPOPULATION)
#   v03  profile model, 2 classes, of the same subpopulation
#   v04  transition model, 2 occasions: strata, clusters (schools), SFRACTION
#   v05  transition model: strata and person weights
#   v06  factor mixture, 2 classes: strata of rows, weights, POPULATION
#
#   values  case, position (Mplus's parameter number, TECH1), estimate,
#           standard_error, as written to RESULTS (8 significant digits)
#   fit     case, n_parameters, log_likelihood, scaling_correction
#
# Run from the package root:
#   Rscript tests/equivalence/fixtures/make-survey-design-verbs-mplus.R
kit <- file.path("equivalence", "mplus-complex-verbs")
stopifnot("run from the package root" = file.exists("DESCRIPTION"),
          "equivalence/mplus-complex-verbs/returned is restored" =
            dir.exists(file.path(kit, "returned")))
data_dir <- file.path("tests", "equivalence", "data")
copies <- c("regression.csv" = "complex-regression.csv",
            "transition-long.csv" = "complex-transition.csv",
            "factor.csv" = "complex-factor.csv")
data <- lapply(names(copies), \(name) {
  target <- file.path(data_dir, copies[[name]])
  stopifnot("the kit's data are copied" =
              file.copy(file.path(kit, "kit", name), target, overwrite = TRUE))
  list(path = target, sha256 = unname(tools::sha256sum(target)))
})
cases <- sprintf("v%02d", 1:6)
read_results <- function(case) {
  values <- scan(file.path(kit, "returned", paste0(case, "-results.dat")), quiet = TRUE)
  # Estimates, their standard errors, then eight statistics of the fit, the
  # first of them the number of free parameters.
  n_parameters <- (length(values) - 8L) / 2L
  stopifnot("the parameter count matches" = values[[2L * n_parameters + 1L]] == n_parameters)
  list(values = data.frame(case = case, position = seq_len(n_parameters),
                           estimate = values[seq_len(n_parameters)],
                           standard_error = values[n_parameters + seq_len(n_parameters)]),
       fit = data.frame(case = case, n_parameters = n_parameters,
                        log_likelihood = values[[2L * n_parameters + 2L]],
                        scaling_correction = values[[2L * n_parameters + 3L]]))
}
results <- lapply(cases, read_results)
content <- list(
  values = do.call(rbind, lapply(results, `[[`, "values")),
  fit = do.call(rbind, lapply(results, `[[`, "fit")),
  provenance = list(
    program = "Mplus", version = "9.1.1 (Mac)",
    generated_by = "tests/equivalence/fixtures/make-survey-design-verbs-mplus.R",
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    data = data,
    source = paste("equivalence/mplus-complex-verbs (v01-v06), Mplus 9.1.1,",
                   "TYPE = COMPLEX MIXTURE, ESTIMATOR = MLR, STRATIFICATION with",
                   "CLUSTER, WEIGHT, FINITE (SFRACTION, POPULATION) and",
                   "SUBPOPULATION; values from SAVEDATA RESULTS (8 significant digits)")))
jsonlite::write_json(content, file.path("tests", "equivalence", "fixtures",
                                        "survey-design-verbs-mplus.json"),
                     auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
