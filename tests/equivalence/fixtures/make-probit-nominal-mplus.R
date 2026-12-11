# Writes fixtures/probit-nominal-mplus.json, the stored reference of the Mplus
# comparisons in test-probit-nominal-regression.R, from the Mplus 9.1.1 Demo
# runs of case 16 of equivalence/mplus-fixtures (cases/16-probit-nominal.R;
# outputs in its returned/), and copies the case's data to
# tests/equivalence/data/probit-nominal.dat.
#
#   fit         model, log likelihood (printed, and saved to eight
#               significant digits), free parameters, AIC, BIC
#   parameters  model, Mplus class ("common" for z's class-invariant slopes),
#               category (latents' nominal category, "" for probit), term
#               (latents' coefficient term), estimate and standard error as
#               printed and as saved (SAVEDATA RESULTS, eight significant
#               digits)
#   proportions model, Mplus class, the model-estimated class proportion
#
# The saved results list every estimate, then every standard error, then
# the fit summary (free parameters, log likelihood, ...): the estimate block
# ends where the summary's (parameters, log likelihood) pair starts, and a
# printed parameter is the saved one whose estimate and standard error both
# round to the printed ones (a pair saved twice, as a constrained
# parameter and its NEW one, is the same pair).
#
# Run from the package root: Rscript tests/equivalence/fixtures/make-probit-nominal-mplus.R

root <- file.path("equivalence", "mplus-fixtures")
stopifnot("run from the package root" = file.exists("DESCRIPTION"),
          "equivalence/mplus-fixtures with case 16 is present" =
            file.exists(file.path(root, "cases", "16-probit-nominal.R")))
source(file.path(root, "helpers.R"))
case <- new.env()
sys.source(file.path(root, "cases", "16-probit-nominal.R"), envir = case)
models <- c("ordprobit", "binprobit", "nominal", "nominaltraj")
outputs <- stats::setNames(lapply(models, \(model)
  read_mplus(file.path(root, "returned", sprintf("probit-nominal-%s.out", model)))), models)

saved_results <- function(model, summary) {
  values <- scan(file.path(root, "returned", sprintf("probit-nominal-%s-results.dat", model)),
                 quiet = TRUE)
  start <- which(abs(values - summary$Parameters) < 1e-9 &
                   abs(c(values[-1L], NA) - summary$LL) < 5e-4)
  stopifnot("one fit summary in the saved results" = length(start) == 1L,
            "as many standard errors as estimates" = (start - 1L) %% 2L == 0L)
  m <- (start - 1L) / 2L
  list(estimate = values[seq_len(m)], se = values[m + seq_len(m)],
       log_likelihood = values[[start + 1L]])
}

saved_match <- function(saved, estimate, se) {
  at <- which(abs(saved$estimate - estimate) <= 5e-4 + 1e-9 & abs(saved$se - se) <= 5e-4 + 1e-9)
  stopifnot("a saved value for each printed one" = length(at) >= 1L,
            "candidates are one pair" = length(unique(saved$estimate[at])) == 1L &&
              length(unique(saved$se[at])) == 1L)
  c(saved$estimate[[at[[1L]]]], saved$se[[at[[1L]]]])
}

saved <- stats::setNames(lapply(models, \(model) saved_results(model, outputs[[model]]$summaries)), models)
fit <- do.call(rbind, lapply(models, \(model) {
  s <- outputs[[model]]$summaries
  data.frame(model = model, log_likelihood = s$LL, log_likelihood_saved = saved[[model]]$log_likelihood,
             n_parameters = s$Parameters, aic = s$AIC, bic = s$BIC)
}))
parameters <- do.call(rbind, lapply(models, \(model) {
  rows <- case$mplus_rows(outputs[[model]], model)
  precise <- t(vapply(seq_len(nrow(rows)), \(i) saved_match(saved[[model]], rows$est[[i]], rows$se[[i]]),
                      numeric(2)))
  data.frame(model = model, mplus_class = rows$class, category = rows$category, term = rows$term,
             estimate = rows$est, se = rows$se,
             estimate_saved = precise[, 1L], se_saved = precise[, 2L])
}))
proportions <- do.call(rbind, lapply(models, \(model) {
  rows <- mplus_model_proportions(outputs[[model]]$output)
  data.frame(model = model, mplus_class = as.integer(rows$class), proportion = rows$proportion)
}))
version <- unique(vapply(outputs, \(output) sub("^Mplus VERSION ([0-9.]+).*$", "\\1",
  grep("^Mplus VERSION", output$output, value = TRUE)[[1L]]), character(1)))
stopifnot("one Mplus version" = length(version) == 1L)

target <- file.path("tests", "equivalence", "data", "probit-nominal.dat")
stopifnot(file.copy(file.path(root, "kit", "probit-nominal.dat"), target, overwrite = TRUE))
content <- list(
  fit = fit, parameters = parameters, proportions = proportions,
  provenance = list(
    program = "Mplus", version = version,
    generated_by = "tests/equivalence/fixtures/make-probit-nominal-mplus.R",
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    data = list(list(path = target, sha256 = unname(tools::sha256sum(target)))),
    source = paste("equivalence/mplus-fixtures case 16 (probit-nominal), Mplus 9.1.1 Demo,",
                   "ESTIMATOR = ML, INFORMATION = OBSERVED, STARTS = 200 50, PROCESSORS = 1,",
                   "LINK = PROBIT for ordprobit and binprobit:",
                   "returned/probit-nominal-<model>.out and -results.dat")))
jsonlite::write_json(content, file.path("tests", "equivalence", "fixtures", "probit-nominal-mplus.json"),
                     auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
