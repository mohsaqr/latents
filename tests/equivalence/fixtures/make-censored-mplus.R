# Writes fixtures/censored-mplus.json, the stored reference of the Mplus
# comparisons in test-censored-regression.R, from the Mplus 9.1.1 Demo runs of
# case 15 of equivalence/mplus-fixtures (cases/15-censored-regression.R;
# outputs in its returned/), and copies the case's data to
# tests/equivalence/data/censored-regression.dat.
#
#   fit         model, log likelihood, free parameters, AIC, BIC, as printed
#   parameters  model, Mplus class, term (latents' coefficient term, or
#               "residual variance"), estimate and standard error as printed
#   proportions model, Mplus class, the model-estimated class proportion
#
# The trajectory model's intercept and slope are its MODEL CONSTRAINT NEW
# parameters I<k>, S<k>; its one residual variance is read from wave 1.
#
# Run from the package root: Rscript tests/equivalence/fixtures/make-censored-mplus.R

root <- file.path("equivalence", "mplus-fixtures")
stopifnot("run from the package root" = file.exists("DESCRIPTION"),
          "equivalence/mplus-fixtures is restored" = dir.exists(root))
source(file.path(root, "helpers.R"))
case <- new.env()
sys.source(file.path(root, "cases", "15-censored-regression.R"), envir = case)
models <- c("regression", "trajectory")
outputs <- stats::setNames(lapply(models, \(model)
  read_mplus(file.path(root, "returned", sprintf("censored-regression-%s.out", model)))), models)
readers <- list(regression = case$mplus_regression_rows, trajectory = case$mplus_trajectory_rows)

fit <- do.call(rbind, lapply(models, \(model) {
  s <- outputs[[model]]$summaries
  data.frame(model = model, log_likelihood = s$LL, n_parameters = s$Parameters,
             aic = s$AIC, bic = s$BIC)
}))
parameters <- do.call(rbind, lapply(models, \(model) {
  rows <- readers[[model]](outputs[[model]])
  data.frame(model = model, mplus_class = as.integer(rows$class), term = rows$term,
             estimate = rows$est, se = rows$se)
}))
proportions <- do.call(rbind, lapply(models, \(model) {
  rows <- mplus_model_proportions(outputs[[model]]$output)
  data.frame(model = model, mplus_class = as.integer(rows$class), proportion = rows$proportion)
}))
version <- unique(vapply(outputs, \(output) sub("^Mplus VERSION ([0-9.]+).*$", "\\1",
  grep("^Mplus VERSION", output$output, value = TRUE)[[1L]]), character(1)))
stopifnot("one Mplus version" = length(version) == 1L)

target <- file.path("tests", "equivalence", "data", "censored-regression.dat")
stopifnot(file.copy(file.path(root, "kit", "censored-regression.dat"), target, overwrite = TRUE))
content <- list(
  fit = fit, parameters = parameters, proportions = proportions,
  provenance = list(
    program = "Mplus", version = version,
    generated_by = "tests/equivalence/fixtures/make-censored-mplus.R",
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    data = list(list(path = target, sha256 = unname(tools::sha256sum(target)))),
    source = paste("equivalence/mplus-fixtures case 15 (censored-regression), Mplus 9.1.1 Demo,",
                   "ESTIMATOR = ML, INFORMATION = OBSERVED, STARTS = 200 50, PROCESSORS = 1:",
                   "returned/censored-regression-regression.out and -trajectory.out")))
jsonlite::write_json(content, file.path("tests", "equivalence", "fixtures", "censored-mplus.json"),
                     auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
