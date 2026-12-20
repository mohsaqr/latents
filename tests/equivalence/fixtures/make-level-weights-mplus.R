# Writes fixtures/level-weights-mplus.json, the stored reference of
# test-level-weights-mplus.R, from the SAVEDATA RESULTS files of
# equivalence/mplus-level-weights/ (make-kit.R, run-kit.sh; files in
# returned/), and copies the kit's data to tests/equivalence/data/.
#
# Mplus 9.1.1, TYPE = TWOLEVEL MIXTURE, ESTIMATOR = MLR, CLASSES = cb(B) cw(K)
# with BETWEEN = cb: three datasets (w1, w2, w3), each under eleven
# weightings (WEIGHT and BWEIGHT with WTSCALE x BWTSCALE; WEIGHT alone;
# BWEIGHT alone).
#
#   values  case, parameter (mean, variance, class_logit [cb#b],
#           profile_intercept [cw#k], profile_on_class cw#k ON cb#b), profile
#           and group_class (Mplus's numbering), indicator, estimate,
#           standard_error, as written to RESULTS (8 significant digits)
#   fit     case, log_likelihood, scaling_correction
#   cases   case, data, the model's sizes and the weighting
#
# Run from the package root: Rscript tests/equivalence/fixtures/make-level-weights-mplus.R
kit <- file.path("equivalence", "mplus-level-weights")
stopifnot("run from the package root" = file.exists("DESCRIPTION"),
          "equivalence/mplus-level-weights/returned is restored" =
            dir.exists(file.path(kit, "returned")))
source(file.path(kit, "cases.R"))
data_dir <- file.path("tests", "equivalence", "data")
copies <- stats::setNames(sprintf("level-weights-%s.csv", names(level_designs)),
                          names(level_designs))
data <- lapply(names(copies), \(name) {
  target <- file.path(data_dir, copies[[name]])
  file.copy(file.path(kit, "kit", paste0(name, ".csv")), target, overwrite = TRUE)
  list(path = target, sha256 = unname(tools::sha256sum(target)))
})
results <- lapply(stats::setNames(nm = level_cases$case), \(name) {
  read_level_results(file.path(kit, "returned", paste0(name, "-results.dat")),
                     level_designs[[level_cases$data[level_cases$case == name]]])
})
values <- do.call(rbind, lapply(names(results), \(name) {
  data.frame(case = name, results[[name]]$parameters)
}))
fit <- data.frame(case = names(results),
                  log_likelihood = vapply(results, `[[`, numeric(1), "log_likelihood"),
                  scaling_correction = vapply(results, `[[`, numeric(1), "scaling_correction"),
                  row.names = NULL)
sizes <- \(field) vapply(level_designs[level_cases$data], `[[`, integer(1), field)
cases <- data.frame(level_cases, file = unname(copies[level_cases$data]),
                    n_indicators = sizes("n_indicators"), n_profiles = sizes("n_profiles"),
                    n_group_classes = sizes("n_group_classes"), row.names = NULL)
content <- list(
  values = values, fit = fit, cases = cases,
  provenance = list(
    program = "Mplus", version = "9.1.1 (Mac)",
    generated_by = "tests/equivalence/fixtures/make-level-weights-mplus.R",
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    data = data,
    source = paste("equivalence/mplus-level-weights, Mplus 9.1.1, TYPE = TWOLEVEL",
                   "MIXTURE, ESTIMATOR = MLR, CLASSES = cb cw with BETWEEN = cb, WEIGHT,",
                   "BWEIGHT, WTSCALE (CLUSTER, ECLUSTER, UNSCALED) and BWTSCALE (SAMPLE,",
                   "UNSCALED); values from SAVEDATA RESULTS (8 significant digits)")))
jsonlite::write_json(content, file.path("tests", "equivalence", "fixtures",
                                        "level-weights-mplus.json"),
                     auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
