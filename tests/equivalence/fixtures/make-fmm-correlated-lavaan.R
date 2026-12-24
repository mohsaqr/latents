# Writes the lavaan reference of test-fmm-correlated.R: a confirmatory factor
# model with two factors named by their indicators (y1-y3 and y4-y6), factor
# variances one, one profile, with the factors correlated and uncorrelated.
#
#   fixtures/fmm-correlated-lavaan.json
#              log likelihood, parameter count, estimates, and
#              observed-information and sandwich standard errors.
#
# The data are data/fmm-correlated.csv: 1000 rows drawn from two profiles with
# means (0, ..., 0) and (2.5, 1, 2, -1, 1.5, 0.5), loadings 1, 0.8, 0.7 and 1,
# 0.9, 0.6, a factor correlation of 0.5 in both and residual standard
# deviations of 0.6 (set.seed(21), MASS::mvrnorm()).
#
# Run from the package root:
#   Rscript tests/equivalence/fixtures/make-fmm-correlated-lavaan.R
stopifnot("run from the package root" = file.exists("DESCRIPTION"))
data_path <- file.path("tests", "equivalence", "data", "fmm-correlated.csv")
y <- utils::read.csv(data_path)

lavaan_fit <- function(correlated) {
  model <- paste("f1 =~ y1 + y2 + y3\n f2 =~ y4 + y5 + y6",
                 if (correlated) "f1 ~~ f2" else "f1 ~~ 0*f2", sep = "\n ")
  fit <- function(tolerance, ...) {
    lavaan::cfa(model, y, std.lv = TRUE, meanstructure = TRUE, information = "observed",
                control = list(rel.tol = tolerance, iter.max = 5000), ...)
  }
  converged <- function(tolerance) {
    lavaan::lavInspect(suppressWarnings(fit(tolerance)), "converged")
  }
  # The tightest criterion at which lavaan's optimizer reports convergence.
  tolerance <- Find(converged, 10^-(14:10))
  stopifnot("lavaan converges" = !is.null(tolerance))
  observed <- fit(tolerance)
  robust <- fit(tolerance, se = "robust.huber.white")
  estimates <- lavaan::parameterEstimates(observed, ci = FALSE)
  estimates$robust <- lavaan::parameterEstimates(robust, ci = FALSE)$se
  free <- estimates$se > 0
  measures <- lavaan::fitMeasures(observed, c("logl", "npar"))
  list(log_likelihood = measures[["logl"]], n_parameters = as.integer(measures[["npar"]]),
       optimizer_tolerance = tolerance,
       estimates = estimates[free, c("lhs", "op", "rhs", "est", "se", "robust")])
}

models <- list(correlated = lavaan_fit(TRUE), uncorrelated = lavaan_fit(FALSE))
jsonlite::write_json(
  list(models = models, provenance = list(
    program = "lavaan", version = as.character(utils::packageVersion("lavaan")),
    generated_by = "tests/equivalence/fixtures/make-fmm-correlated-lavaan.R",
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"), r = R.version.string,
    data = list(path = data_path, sha256 = unname(tools::sha256sum(data_path))))),
  file.path("tests", "equivalence", "fixtures", "fmm-correlated-lavaan.json"),
  digits = NA, auto_unbox = TRUE, pretty = TRUE)
str(models, give.attr = FALSE, max.level = 2)
