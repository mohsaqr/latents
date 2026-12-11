# Writes fixtures/survey-design-mplus.json, the stored reference of the Mplus
# comparisons in test-survey-design.R, from the SAVEDATA RESULTS files of
# equivalence/mplus-complex-strata/ (make-kit.R, run-kit.sh; files in
# returned/), and copies the kit's data to tests/equivalence/data/.
#
#   s01  3 strata x 8 clusters, 2-class profile model (VVI)
#   s02  s01 with cluster weights and FINITE = sampling fraction (SFRACTION)
#   s03  4 strata of rows, no clusters, FINITE = population size (POPULATION)
#   s04  s02's design, one class
#
#   values  case, parameter, class (Mplus's), indicator, estimate,
#           standard_error, as written to RESULTS (8 significant digits)
#   fit     case, log_likelihood, scaling_correction
#
# Run from the package root: Rscript tests/equivalence/fixtures/make-survey-design-mplus.R
kit <- file.path("equivalence", "mplus-complex-strata")
stopifnot("run from the package root" = file.exists("DESCRIPTION"),
          "equivalence/mplus-complex-strata/returned is restored" =
            dir.exists(file.path(kit, "returned")))
source(file.path(kit, "cases.R"))
data_dir <- file.path("tests", "equivalence", "data")
copies <- c(clustered = "strata-clustered.csv", rows = "strata-rows.csv")
data <- lapply(names(copies), \(name) {
  target <- file.path(data_dir, copies[[name]])
  utils::write.csv(readRDS(file.path(kit, "kit", paste0(name, ".rds"))), target,
                   row.names = FALSE)
  list(path = target, sha256 = unname(tools::sha256sum(target)))
})
results <- lapply(names(strata_cases), \(name) {
  read_mplus_results(file.path(kit, "returned", paste0(name, "-results.dat")),
                     strata_cases[[name]]$n_profiles)
})
names(results) <- names(strata_cases)
values <- do.call(rbind, lapply(names(results), \(name) {
  data.frame(case = name, results[[name]]$parameters)
}))
fit <- data.frame(case = names(results),
                  log_likelihood = vapply(results, `[[`, numeric(1), "log_likelihood"),
                  scaling_correction = vapply(results, `[[`, numeric(1), "scaling_correction"))
cases <- data.frame(case = names(strata_cases),
                    data = copies[vapply(strata_cases, `[[`, "", "data")],
                    n_profiles = vapply(strata_cases, `[[`, integer(1), "n_profiles"),
                    id = vapply(strata_cases, \(case) case$id %||% NA_character_, ""),
                    weights = vapply(strata_cases, \(case) case$weights %||% NA_character_, ""),
                    fpc = vapply(strata_cases, \(case) case$fpc %||% NA_character_, ""))
content <- list(
  values = values, fit = fit, cases = cases,
  provenance = list(
    program = "Mplus", version = "9.1.1 Demo (Mac)",
    generated_by = "tests/equivalence/fixtures/make-survey-design-mplus.R",
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    data = data,
    source = paste("equivalence/mplus-complex-strata (s01-s04), Mplus Demo 9.1.1,",
                   "TYPE = COMPLEX MIXTURE, ESTIMATOR = MLR, STRATIFICATION with",
                   "CLUSTER, WEIGHT and FINITE (SFRACTION, POPULATION); values from",
                   "SAVEDATA RESULTS (8 significant digits)")))
jsonlite::write_json(content, file.path("tests", "equivalence", "fixtures",
                                        "survey-design-mplus.json"),
                     auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
