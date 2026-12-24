# Writes the lavaan reference of test-two-level-factor-mixture-rotation.R: one
# profile, two factors of the persons rotated and one factor of the clusters,
# no variance among clusters beside that factor. This is the model of
# fmm(cluster = , n_profiles = 1, n_factors = 2, rotation = ).
#
#   fixtures/two-level-factor-mixture-rotation-lavaan.json
#              log likelihood, parameter count, and for geomin (epsilon
#              0.001), oblimin (gamma 0) and varimax, the rotated loadings of
#              the persons' level, the factor correlation and their standard
#              errors (observed information, the delta method through the
#              rotation). The rows of the loadings are not standardized
#              before a rotation.
#
# The data are data/two-level-factor-mixture/features-factors_single.dat, 800
# persons in 80 clusters, drawn by tlf_simulate() of
# helper-two-level-factor-mixture-features.R.
#
# Run from the package root:
#   Rscript tests/equivalence/fixtures/make-two-level-factor-mixture-rotation-lavaan.R
stopifnot("run from the package root" = file.exists("DESCRIPTION"))
data_path <- file.path("tests", "equivalence", "data", "two-level-factor-mixture",
                       "features-factors_single.dat")
y <- utils::read.table(data_path, header = TRUE)
vars <- paste0("y", 1:6)

model <- paste(
  "level: 1",
  sprintf("  efa(\"person\")*f1 + efa(\"person\")*f2 =~ %s", paste(vars, collapse = " + ")),
  "level: 2",
  sprintf("  fb =~ %s", paste(vars, collapse = " + ")),
  paste(sprintf("  %s ~~ 0*%s", vars, vars), collapse = "\n"), sep = "\n")

rotated <- function(rotation, orthogonal, arguments = list()) {
  fit <- lavaan::sem(
    model, data = y, cluster = "cluster", information = "observed", rotation = rotation,
    rotation.args = c(list(orthogonal = orthogonal, rstarts = 30, row.weights = "none",
                           std.ov = FALSE, tol = 1e-10, max.iter = 20000), arguments))
  stopifnot("lavaan converges" = lavaan::lavInspect(fit, "converged"))
  estimates <- lavaan::parameterEstimates(fit, ci = FALSE)
  persons <- estimates[estimates$level == 1, ]
  loadings <- persons[persons$op == "=~", ]
  correlation <- persons[persons$op == "~~" & persons$lhs == "f1" & persons$rhs == "f2", ]
  measures <- lavaan::fitMeasures(fit, c("logl", "npar"))
  list(log_likelihood = measures[["logl"]], n_parameters = as.integer(measures[["npar"]]),
       loadings = data.frame(factor = sub("f", "factor_", loadings$lhs),
                             indicator = loadings$rhs, loading = loadings$est,
                             se = loadings$se),
       correlation = correlation$est, correlation_se = correlation$se)
}

jsonlite::write_json(
  list(provenance = list(
    program = "lavaan", version = as.character(utils::packageVersion("lavaan")),
    generated_by = "tests/equivalence/fixtures/make-two-level-factor-mixture-rotation-lavaan.R",
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"), r = R.version.string,
    data = list(path = data_path, sha256 = unname(tools::sha256sum(data_path)))),
    model = model,
    rotations = list(
      geomin = rotated("geomin", FALSE, list(geomin.epsilon = 0.001)),
      oblimin = rotated("oblimin", FALSE, list(oblimin.gamma = 0)),
      varimax = rotated("varimax", TRUE))),
  file.path("tests", "equivalence", "fixtures", "two-level-factor-mixture-rotation-lavaan.json"),
  auto_unbox = TRUE, digits = NA, pretty = TRUE)
