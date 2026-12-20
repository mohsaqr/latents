# Writes fixtures/level-weights-lca-mplus.json, the stored reference of
# test-level-weights-lca-mplus.R, from the SAVEDATA RESULTS files of
# equivalence/mplus-level-weights/ (make-kit-lca.R, run-kit.sh; files in
# returned/), and copies the kit's data to tests/equivalence/data/.
#
# Mplus 9.1.1, TYPE = TWOLEVEL MIXTURE, ESTIMATOR = MLR, CATEGORICAL = u1-u5,
# CLASSES = cb(2) cw(2) with BETWEEN = cb: one dataset (w4) under eleven
# weightings (WEIGHT and BWEIGHT with WTSCALE x BWTSCALE; WEIGHT alone;
# BWEIGHT alone).
#
#   values  case, parameter (threshold u$1, class_logit [cb#1],
#           profile_intercept [cw#1], profile_on_class cw#1 ON cb#1), profile
#           and group_class (Mplus's numbering), indicator, estimate,
#           standard_error, as written to RESULTS (8 significant digits)
#   fit     case, log_likelihood, scaling_correction
#   cases   case and the weighting
#
# Run from the package root: Rscript tests/equivalence/fixtures/make-level-weights-lca-mplus.R
kit <- file.path("equivalence", "mplus-level-weights")
stopifnot("run from the package root" = file.exists("DESCRIPTION"),
          "equivalence/mplus-level-weights/returned is restored" =
            dir.exists(file.path(kit, "returned")))
source(file.path(kit, "cases-lca.R"))
target <- file.path("tests", "equivalence", "data", "level-weights-w4.csv")
file.copy(file.path(kit, "kit", "w4.csv"), target, overwrite = TRUE)
results <- lapply(stats::setNames(nm = lca_cases$case), \(name) {
  read_lca_results(file.path(kit, "returned", paste0(name, "-results.dat")))
})
values <- do.call(rbind, lapply(names(results), \(name) {
  data.frame(case = name, results[[name]]$parameters)
}))
fit <- data.frame(case = names(results),
                  log_likelihood = vapply(results, `[[`, numeric(1), "log_likelihood"),
                  scaling_correction = vapply(results, `[[`, numeric(1), "scaling_correction"),
                  row.names = NULL)
content <- list(
  values = values, fit = fit, cases = data.frame(lca_cases, row.names = NULL),
  provenance = list(
    program = "Mplus", version = "9.1.1 (Mac)",
    generated_by = "tests/equivalence/fixtures/make-level-weights-lca-mplus.R",
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    data = list(list(path = target, sha256 = unname(tools::sha256sum(target)))),
    source = paste("equivalence/mplus-level-weights (w4), Mplus 9.1.1, TYPE = TWOLEVEL",
                   "MIXTURE, ESTIMATOR = MLR, CATEGORICAL items, CLASSES = cb cw with",
                   "BETWEEN = cb, WEIGHT, BWEIGHT, WTSCALE (CLUSTER, ECLUSTER, UNSCALED)",
                   "and BWTSCALE (SAMPLE, UNSCALED); values from SAVEDATA RESULTS",
                   "(8 significant digits)")))
jsonlite::write_json(content, file.path("tests", "equivalence", "fixtures",
                                        "level-weights-lca-mplus.json"),
                     auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
