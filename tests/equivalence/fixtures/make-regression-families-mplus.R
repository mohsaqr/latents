# Writes fixtures/regression-families-mplus.json, the stored reference of the
# Mplus comparisons of the six models of equivalence/mplus-fixtures case 18
# (cases/18-regression-families-wide.R; outputs in its returned/), used by
# test-censored-regression.R (tobitheavy, tobitabove, cnormabove) and
# test-zero-inflated-regression.R (zinbcov, ziptraj, zinbtraj), and copies the
# case's data to tests/equivalence/data/regression-families-wide.dat.
#
#   fit         model, log likelihood, free parameters, AIC, BIC, as printed
#   parameters  model, Mplus class (NA: a parameter shared by the classes),
#               kind (coefficient, variance, dispersion, inflation), term
#               (latents' term; "sigma2" the residual variance, "alpha" the
#               NB2 dispersion), estimate and standard error as printed
#   proportions model, Mplus class, the model-estimated class proportion
#   logits      model, j, [c#j] (log P(j) / P(K) in Mplus's numbering) and its
#               error
#
# Run from the package root: Rscript tests/equivalence/fixtures/make-regression-families-mplus.R

root <- file.path("equivalence", "mplus-fixtures")
stopifnot("run from the package root" = file.exists("DESCRIPTION"),
          "equivalence/mplus-fixtures is restored" = dir.exists(root))
source(file.path(root, "helpers.R"))
case <- new.env()
sys.source(file.path(root, "cases", "18-regression-families-wide.R"), envir = case)
models <- names(case$models)
outputs <- stats::setNames(lapply(models, \(model)
  read_mplus(file.path(root, "returned", sprintf("regression-families-wide-%s.out", model)))), models)

fit <- do.call(rbind, lapply(models, \(model) {
  s <- outputs[[model]]$summaries
  data.frame(model = model, log_likelihood = s$LL, n_parameters = s$Parameters, aic = s$AIC, bic = s$BIC)
}))
parameters <- do.call(rbind, lapply(models, \(model) {
  rows <- case$mplus_rows(outputs[[model]], model)
  data.frame(model = model, mplus_class = rows$class, kind = rows$kind, term = rows$term,
             estimate = rows$est, se = rows$se)
}))
proportions <- do.call(rbind, lapply(models, \(model) {
  rows <- mplus_model_proportions(outputs[[model]]$output)
  data.frame(model = model, mplus_class = as.integer(rows$class), proportion = rows$proportion)
}))
logits <- do.call(rbind, lapply(models, \(model) {
  p <- outputs[[model]]$parameters$unstandardized
  p <- p[p$paramHeader == "Means" & grepl("^C#", p$param), ]
  data.frame(model = model, j = as.integer(sub("^C#", "", p$param)), estimate = p$est, se = p$se)
}))
version <- unique(vapply(outputs, \(output) sub("^Mplus VERSION ([0-9.]+).*$", "\\1",
  grep("^Mplus VERSION", output$output, value = TRUE)[[1L]]), character(1)))
stopifnot("one Mplus version" = length(version) == 1L,
          "every printed row was read" = !anyNA(parameters$estimate) && !anyNA(parameters$se))

target <- file.path("tests", "equivalence", "data", "regression-families-wide.dat")
stopifnot(file.copy(file.path(root, "kit", "regression-families-wide.dat"), target, overwrite = TRUE))
content <- list(
  fit = fit, parameters = parameters, proportions = proportions, logits = logits,
  provenance = list(
    program = "Mplus", version = version,
    generated_by = "tests/equivalence/fixtures/make-regression-families-mplus.R",
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    data = list(list(path = target, sha256 = unname(tools::sha256sum(target)))),
    source = paste("equivalence/mplus-fixtures case 18 (regression-families-wide), Mplus 9.1.1 (full),",
                   "ESTIMATOR = ML, INFORMATION = OBSERVED, STARTS = 200 50, PROCESSORS = 1,",
                   "LOGCRITERION = 1e-10, RLOGCRITERION = 1e-12, MCONVERGENCE = 1e-9:",
                   "returned/regression-families-wide-<model>.out")))
jsonlite::write_json(content, file.path("tests", "equivalence", "fixtures", "regression-families-mplus.json"),
                     auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
