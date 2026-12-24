# Rotation of the exploratory models of Clark et al. (2013), of factor
# mixtures with covariates and of fits under a sampling design
# (R/factor-rotation-models.R). The engine and the mixture of factor
# analysers are in test-fmm-rotation.R; comparisons with other programs are
# in tests/equivalence/test-fmm-rotation-mixture.R.

models_vars <- paste0("y", seq_len(6))

# Two profiles that differ in their factor means and factor covariances, with
# two covariates of the factors and strata.
models_data <- function(n = 500, seed = 41) {
  set.seed(seed)
  profile <- sample(1:2, n, replace = TRUE, prob = c(0.55, 0.45))
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  roots <- list(chol(matrix(c(1, 0.4, 0.4, 1), 2)), chol(matrix(c(1.5, -0.3, -0.3, 0.7), 2)))
  means <- rbind(c(0, 0), c(2.5, -2))
  scores <- t(vapply(seq_len(n), function(row) {
    drop(means[profile[row], ] + c(0.4 * x1[row], -0.3 * x2[row]) +
           rnorm(2) %*% roots[[profile[row]]])
  }, numeric(2)))
  # The first two indicators measure one factor each: they are the
  # reference indicators of a model of Clark et al.
  loadings <- rbind(c(0.9, 0), c(0, 0.8), c(0.8, 0.2), c(0.7, 0), c(0.2, 0.9), c(0, 0.7))
  frame <- as.data.frame(scores %*% t(loadings) + matrix(rnorm(n * 6, sd = 0.6), n, 6))
  names(frame) <- models_vars
  cbind(frame, x1 = x1, x2 = x2, stratum = rep(1:4, length.out = n),
        w = runif(n, 0.5, 2))
}

clark_settings <- list(
  "FMM2E-2" = list(intercepts = "equal", factor_variances = "equal"),
  "FMM2-2" = list(intercepts = "equal", factor_variances = "varying"),
  "FMM3-2" = list(intercepts = "varying", factor_variances = "varying"),
  "FMM4-2" = list(intercepts = "varying", factor_variances = "varying", loadings = "varying"))

models_fit <- function(code, rotation = "none", ..., data = models_data()) {
  do.call(fmm, utils::modifyList(
    c(list(data, models_vars, 2, n_factors = 2, rotation = rotation, n_starts = 4, seed = 1,
           tol = 1e-11, max_iter = 5000), clark_settings[[code]]), list(...)))
}

test_that("a rotated model of Clark et al. is the model it was estimated as", {
  for (code in names(clark_settings)) {  # each model has its own fit and messages
    plain <- models_fit(code)
    rotated <- models_fit(code, "geomin")
    expect_identical(rotated$covariance_structure, code)
    expect_identical(rotated$log_likelihood, plain$log_likelihood)
    expect_identical(coef(rotated), coef(plain))
    expect_identical(rotated$means, plain$means)
    expect_identical(rotated$covariances, plain$covariances)
    expect_identical(rotated$bic, plain$bic)
    # The rotated loadings, factor covariances and factor means imply the
    # fit's covariances and means.
    model <- .rotation_model(rotated)
    parts <- model$parts(model$theta)
    summary <- .rotation_model_summary(rotated)
    implied <- vapply(seq_len(2), function(profile) {
      found <- summary[[profile]]
      found$loadings %*% found$covariance %*% t(found$loadings) + diag(parts[[profile]]$unique)
    }, matrix(0, 6, 6))
    expect_equal(unname(implied), unname(plain$covariances), tolerance = 1e-9, info = code)
    common <- vapply(seq_len(2), function(profile) {
      drop(summary[[profile]]$loadings %*% summary[[profile]]$means -
             parts[[profile]]$lambda %*% parts[[profile]]$alpha)
    }, numeric(6))
    expect_equal(common, matrix(0, 6, 2), tolerance = 1e-9, info = code)
  }
})

test_that("the tables of a rotated model of Clark et al. are those of its rotated factors", {
  fit <- models_fit("FMM2-2", "geomin")
  summary <- .rotation_model_summary(fit)
  loadings <- get_results(fit, "loadings")
  expect_named(loadings, c("profile", "indicator", "factor", "loading", "standard_error",
                           "boundary"))
  expect_false(any(loadings$boundary))
  expect_equal(loadings$loading, c(as.vector(summary[[1]]$loadings),
                                   as.vector(summary[[2]]$loadings)), tolerance = 1e-12)
  # Loadings equal across profiles are one matrix.
  expect_identical(loadings$loading[loadings$profile == 1L],
                   loadings$loading[loadings$profile == 2L])
  expect_true(all(is.finite(loadings$standard_error)))
  covariances <- get_results(fit, "factor_covariances")
  first <- covariances[covariances$profile == 1L, ]
  # The reference profile's rotated factors have variance one, which is not
  # an estimate; the other profile's variances are estimates.
  expect_equal(first$covariance[first$factor == first$with], c(1, 1), tolerance = 1e-12)
  expect_true(all(is.na(first$standard_error[first$factor == first$with])))
  second <- covariances[covariances$profile == 2L, ]
  expect_true(all(is.finite(second$standard_error)))
  expect_equal(second$covariance, summary[[2]]$covariance[c(1, 2, 4)], tolerance = 1e-12)
  means <- get_results(fit, "factor_means")
  expect_equal(means$mean, c(0, 0, summary[[2]]$means), tolerance = 1e-12)
  expect_true(all(is.na(means$standard_error[means$profile == 1L])))
  expect_true(all(is.finite(means$standard_error[means$profile == 2L])))
  correlations <- get_results(fit, "factor_correlations")
  expect_equal(correlations$correlation,
               c(summary[[1]]$correlations[2, 1], summary[[2]]$correlations[2, 1]),
               tolerance = 1e-12)
  expect_true(all(is.finite(correlations$standard_error)))
  rotation <- get_results(fit, "rotation")
  expect_identical(rotation$profile, 1:2)
  expect_true(all(rotation$converged) && all(rotation$identified))
  # The standardized table has the rotated loadings, factor means and factor
  # covariances; its intercepts and unique variances are the unrotated fit's.
  standardized <- get_results(fit, "standardized")
  plain <- get_results(models_fit("FMM2-2"), "standardized")
  same <- c("intercept", "unique_variance")
  expect_equal(standardized[standardized$parameter %in% same, ],
               plain[plain$parameter %in% same, ], ignore_attr = TRUE, tolerance = 1e-12)
  rows <- standardized[standardized$parameter == "loading" &
                         standardized$standardization == "stdyx", ]
  expect_equal(rows$unstandardized, loadings$loading, tolerance = 1e-12)
  expect_true(all(abs(rows$estimate) < 1))
  expect_setequal(unique(standardized$parameter),
                  c("intercept", "loading", "unique_variance", "factor_mean",
                    "factor_covariance"))
  # The factor scores are those of the rotated factors.
  scores <- get_results(fit, "class_factor_scores")
  unrotated <- get_results(models_fit("FMM2-2"), "class_factor_scores")
  wide <- function(table, profile) {
    rows <- table[table$profile == profile, ]
    matrix(rows$score[order(rows$factor, rows$row)], ncol = 2)
  }
  expect_equal(wide(scores, 2L), wide(unrotated, 2L) %*% t(summary[[2]]$transform),
               tolerance = 1e-8)
})

test_that("FMM-4 is rotated as the mixture of factor analysers with the same loadings", {
  # Two well-separated profiles with their own loadings, so that both forms
  # of the model reach the same maximum.
  set.seed(43)
  n <- 600
  profile <- rep(1:2, each = n / 2)
  scores <- matrix(rnorm(n * 2), n, 2) %*% chol(matrix(c(1, 0.3, 0.3, 1), 2))
  patterns <- list(
    rbind(c(0.9, 0), c(0, 0.8), c(0.8, 0.2), c(0.7, 0), c(0.2, 0.9), c(0, 0.7)),
    rbind(c(0.6, 0.3), c(0, 1), c(0.9, 0), c(0.5, 0), c(0, 0.6), c(0.3, 0.8)))
  common <- t(vapply(seq_len(n), function(row) {
    drop(patterns[[profile[row]]] %*% scores[row, ])
  }, numeric(6)))
  data <- as.data.frame(common + 3 * (profile - 1) + matrix(rnorm(n * 6, sd = 0.6), n, 6))
  names(data) <- models_vars
  # Residual variances of each profile, as the analysers have them (FMM-4R).
  clark <- models_fit("FMM4-2", "geomin", data = data, variance_model = "varying")
  expect_identical(clark$covariance_structure, "FMM4R-2")
  analysers <- fmm(data, models_vars, 2, n_factors = 2, loadings = "varying",
                   variance_model = "varying", rotation = "geomin", n_starts = 4, seed = 1,
                   tol = 1e-11, max_iter = 5000)
  expect_equal(clark$log_likelihood, analysers$log_likelihood, tolerance = 1e-9)
  ours <- get_results(clark, "loadings")
  theirs <- get_results(analysers, "loadings")
  expect_equal(ours$loading, theirs$loading, tolerance = 1e-5)
  # The numeric delta method of this file against the analytic one.
  expect_equal(ours$standard_error, theirs$standard_error, tolerance = 1e-4)
  expect_equal(get_results(clark, "factor_correlations")[c("correlation", "standard_error")],
               get_results(analysers, "factor_correlations")[c("correlation", "standard_error")],
               tolerance = 1e-4)
})

test_that("the rotation moves with the model's coordinates as its minimum does", {
  fit <- models_fit("FMM3-2", "oblimin")
  model <- .rotation_model(fit)
  rotation <- fit$rotation
  tangent <- .rotation_model_tangent(model, rotation)
  mapped <- .rotation_model_values(model, rotation)
  spec <- .latents_rotation_spec(list(method = "oblimin", tol = 1e-10), models_vars, 2L, 1L)
  # The values with the rotation found anew at a moved point: its sign and
  # order are those of the fit, as the starts are the same.
  anew <- function(point) {
    moved <- model
    moved$theta <- stats::setNames(point[seq_along(model$theta)], names(model$theta))
    .rotation_model_values(moved, .rotation_model_solve(moved, spec))$values(point)
  }
  loading <- which(grepl("loading", names(model$theta), fixed = TRUE))[c(1, 5)]
  variance <- which(grepl("factor_variance.profile_1", names(model$theta), fixed = TRUE))[1]
  step <- 1e-4
  for (index in c(loading, variance)) {  # a few coordinates: each needs two searches
    shift <- replace(numeric(length(mapped$point)), index, step)
    exact <- (anew(mapped$point + shift) - anew(mapped$point - shift)) / (2 * step)
    linear <- (mapped$values(mapped$point + shift, tangent) -
                 mapped$values(mapped$point - shift, tangent)) / (2 * step)
    expect_equal(linear, exact, tolerance = 1e-4)
  }
})

test_that("the reference profile of loadings equal across profiles can be chosen", {
  first <- models_fit("FMM3-2", "geomin")
  second <- models_fit("FMM3-2", list(method = "geomin", reference = 2))
  expect_identical(first$rotation$reference, 1L)
  expect_identical(second$rotation$reference, 2L)
  variances <- function(fit, profile) {
    table <- get_results(fit, "factor_covariances")
    table[table$profile == profile & table$factor == table$with, ]
  }
  expect_equal(variances(second, 2L)$covariance, c(1, 1), tolerance = 1e-12)
  expect_true(all(is.na(variances(second, 2L)$standard_error)))
  expect_true(all(is.finite(variances(second, 1L)$standard_error)))
  expect_false(isTRUE(all.equal(variances(second, 1L)$covariance, c(1, 1))))
  expect_identical(second$log_likelihood, first$log_likelihood)
  # Renumbering the profiles renumbers the reference.
  expect_identical(.latents_rotation_permute(second, c(2L, 1L))$rotation$reference, 1L)
  expect_identical(.latents_rotation_permute(first, c(2L, 1L))$rotation$reference, 2L)
  # A reference belongs to equal loadings with varying factor variances.
  refused <- function(code, reference, ...) {
    expect_error(models_fit(code, list(method = "geomin", reference = reference), ...),
                 class = "latents_bad_argument")
  }
  refused("FMM2E-2", 1)
  refused("FMM4-2", 1)
  refused("FMM3-2", 3)
  refused("FMM3-2", 0)
  refused("FMM3-2", 1.5)
  expect_error(fmm(models_data(), models_vars, 1, n_factors = 2,
                   rotation = list(method = "geomin", reference = 1), n_starts = 2, seed = 1),
               class = "latents_bad_argument")
})

structural_fit <- function(rotation = "none", ...) {
  fmm(models_data(), models_vars, 1, n_factors = 2,
      factor_regressions = c("factor_1 ~ x1 + x2", "factor_2 ~ x1 + x2"),
      direct_effects = "y3 ~ x1", rotation = rotation, seed = 1, ...)
}

test_that("a rotated factor mixture with covariates is the model it was estimated as", {
  plain <- structural_fit()
  rotated <- structural_fit("geomin")
  expect_s3_class(rotated, "latents_fmm_structural")
  expect_identical(rotated$log_likelihood, plain$log_likelihood)
  expect_identical(coef(rotated), coef(plain))
  expect_identical(vcov(rotated), vcov(plain))
  matrix_of <- function(table, value, rows, columns) {
    matrix(table[[value]][order(match(table[[columns]], unique(table[[columns]])))],
           nrow = length(unique(table[[rows]])))
  }
  loadings <- function(fit) matrix_of(get_results(fit, "loadings"), "loading", "indicator",
                                      "factor")
  regressions <- function(fit) matrix_of(get_results(fit, "factor_regressions"), "estimate",
                                         "factor", "predictor")
  # The effect of the covariates on the indicators through the factors.
  expect_equal(loadings(rotated) %*% regressions(rotated),
               loadings(plain) %*% regressions(plain), tolerance = 1e-9)
  # The common covariance given the covariates.
  summary <- .rotation_model_summary(rotated)[[1]]
  expect_equal(summary$loadings %*% summary$covariance %*% t(summary$loadings),
               tcrossprod(loadings(plain)), tolerance = 1e-9, ignore_attr = TRUE)
  expect_equal(loadings(rotated), summary$loadings, tolerance = 1e-12, ignore_attr = TRUE)
  expect_equal(diag(summary$covariance), c(1, 1), tolerance = 1e-12)
  expect_true(all(is.finite(get_results(rotated, "loadings")$standard_error)))
  expect_true(all(is.finite(get_results(rotated, "factor_regressions")$standard_error)))
  # What a rotation does not change.
  for (table in c("direct_effects", "intercepts", "unique_variances", "coefficients",
                  "profile_probabilities")) {
    expect_identical(get_results(rotated, table), get_results(plain, table), info = table)
  }
  indicators <- function(fit) {
    table <- get_results(fit, "r_squared")
    table[table$kind == "indicator", ]
  }
  expect_equal(indicators(rotated), indicators(plain), tolerance = 1e-12)
  standardized <- get_results(rotated, "standardized")
  unrotated <- get_results(plain, "standardized")
  same <- c("intercept", "unique_variance", "direct_effect")
  expect_equal(standardized[standardized$parameter %in% same, ],
               unrotated[unrotated$parameter %in% same, ], ignore_attr = TRUE,
               tolerance = 1e-12)
  # The share of a rotated factor's variance that the covariates explain is
  # one minus its standardized residual variance.
  factors <- get_results(rotated, "r_squared")
  factors <- factors[factors$kind == "factor", ]
  residual <- standardized[standardized$parameter == "factor_covariance" &
                             standardized$standardization == "stdyx" &
                             standardized$outcome == standardized$term, ]
  expect_equal(factors$r_squared, 1 - residual$estimate, tolerance = 1e-10)
  expect_true(all(factors$r_squared > 0 & factors$r_squared < 1))
  # The tables a rotation adds, and the scores of the rotated factors.
  correlation <- get_results(rotated, "factor_correlations")
  expect_equal(correlation$correlation, summary$covariance[2, 1], tolerance = 1e-12)
  expect_identical(get_results(rotated, "rotation")$rotation, "geomin")
  expect_error(get_results(plain, "rotation"), class = "latents_bad_argument")
  scores <- function(fit) {
    table <- get_results(fit, "factor_scores")
    matrix(table$score[order(table$factor, table$row)], ncol = 2)
  }
  centred <- function(values) sweep(values, 2L, colMeans(values))
  expect_equal(stats::cov(scores(rotated)),
               summary$transform %*% stats::cov(scores(plain)) %*% t(summary$transform),
               tolerance = 1e-8)
  expect_output(print(rotated), "geomin rotation, oblique")
})

test_that("a rotated factor mixture with a covariate of the profiles keeps its fit", {
  data <- models_data()
  fit <- function(rotation) {
    fmm(data, models_vars, 2, n_factors = 2, loadings = "varying", variance_model = "varying",
        profile_covariates = "x1", rotation = rotation, n_starts = 4, seed = 1)
  }
  plain <- fit("none")
  rotated <- fit(list(method = "oblimin"))
  expect_identical(rotated$log_likelihood, plain$log_likelihood)
  expect_identical(coef(rotated), coef(plain))
  table <- get_results(rotated, "loadings")
  expect_identical(nrow(table), 24L)
  expect_true(all(is.finite(table$standard_error)))
  expect_identical(get_results(rotated, "rotation")$profile, 1:2)
  # Each profile's factors have variance one.
  covariances <- get_results(rotated, "factor_covariances")
  expect_equal(covariances$covariance[covariances$factor == covariances$with], rep(1, 4),
               tolerance = 1e-12)
})

test_that("a rotation the model does not have is refused by class", {
  data <- models_data()
  refused <- function(...) {
    expect_error(fmm(data, models_vars, n_factors = 2, rotation = "geomin", n_starts = 2,
                     seed = 1, ...), class = "latents_bad_argument")
  }
  # Factors without variance (FMM-1), one covariate for one factor only, a
  # confirmatory model, a second level.
  refused(n_profiles = 3, intercepts = "equal", factor_variances = "zero")
  refused(n_profiles = 1, factor_regressions = "factor_1 ~ x1")
  refused(n_profiles = 1, factor_regressions = c("factor_1 ~ x1 + x2", "factor_2 ~ x1"))
  refused(n_profiles = 2, profile_covariates = "x1", cluster = "stratum")
  expect_error(fmm(data, models_vars, 1, n_factors = 1, factor_regressions = "factor_1 ~ x1",
                   rotation = "geomin", seed = 1), class = "latents_bad_argument")
  expect_error(fmm(data, models_vars, 1, n_factors = list(a = models_vars[1:3],
                                                         b = models_vars[4:6]),
                   factor_regressions = c("a ~ x1", "b ~ x1"), rotation = "geomin", seed = 1),
               class = "latents_bad_argument")
  # Categorical indicators.
  data$item <- as.integer(data$y1 > 0)
  expect_error(fmm(data, c(models_vars[-1], "item"), 2, categorical = "item",
                   rotation = "geomin", n_starts = 2, seed = 1),
               class = "latents_bad_argument")
  # The refusals name what they refuse.
  expect_error(fmm(data, models_vars, 1, n_factors = 2, factor_regressions = "factor_1 ~ x1",
                   rotation = "geomin", seed = 1), "predicts every rotated factor")
})

test_that("under a sampling design the rotated loadings have the design's errors", {
  data <- models_data()
  fit <- function(...) {
    fmm(data, models_vars, 1, n_factors = 2, rotation = "geomin", n_starts = 3, seed = 1,
        tol = 1e-12, ...)
  }
  plain <- fit()
  stratified <- fit(strata = "stratum")
  expect_identical(stratified$log_likelihood, plain$log_likelihood)
  ours <- get_results(stratified, "loadings")
  expect_identical(ours$loading, get_results(plain, "loadings")$loading)
  expect_true(all(is.finite(ours$standard_error)))
  # The design's sandwich, not the observed information.
  expect_false(isTRUE(all.equal(ours$standard_error,
                                get_results(plain, "loadings")$standard_error,
                                tolerance = 1e-6)))
  # One stratum is the robust covariance of the fit without a design.
  data$one <- 1L
  single <- fit(strata = "one")
  expect_equal(get_results(single, "loadings")$standard_error,
               get_results(plain, "loadings", vcov_type = "robust")$standard_error,
               tolerance = 1e-8)
  expect_equal(get_results(single, "factor_correlations")$standard_error,
               get_results(plain, "factor_correlations", vcov_type = "robust")$standard_error,
               tolerance = 1e-8)
  # The standardized table: the rotated rows have the design's errors, and
  # the rows this table cannot give them to say so.
  expect_message(standardized <- get_results(stratified, "standardized"),
                 class = "latents_no_standard_errors")
  rotated_rows <- standardized$parameter %in% c("loading", "factor_covariance")
  expect_true(all(is.na(standardized$standard_error[!rotated_rows])))
  expect_true(all(is.finite(standardized$standard_error[standardized$parameter == "loading"])))
  # A factor mixture with covariates under a design.
  structural <- structural_fit("geomin", strata = "stratum")
  expect_s3_class(structural, "latents_fmm_structural")
  table <- get_results(structural, "loadings")
  expect_true(all(is.finite(table$standard_error)))
  expect_false(isTRUE(all.equal(table$standard_error,
                                get_results(structural_fit("geomin"), "loadings")$standard_error,
                                tolerance = 1e-6)))
})

test_that("the standardized table of a fit under a design withholds errors that are not the design's", {
  data <- models_data()
  fit <- fmm(data, models_vars, 1, n_factors = 2, n_starts = 3, seed = 1, strata = "stratum")
  expect_message(table <- get_results(fit, "standardized"),
                 class = "latents_no_standard_errors")
  expect_true(all(is.na(table$standard_error)))
  expect_true(all(is.finite(table$estimate)))
})

test_that("under replicate weights the rotated loadings have replicate errors", {
  data <- models_data(n = 240)
  groups <- 8L
  group <- (seq_len(nrow(data)) - 1L) %% groups + 1L
  columns <- sprintf("rw%d", seq_len(groups))
  data[columns] <- lapply(seq_len(groups), function(g) {
    ifelse(group == g, 0, data$w * groups / (groups - 1L))
  })
  fit <- function(...) {
    fmm(data, models_vars, 1, n_factors = 2, rotation = "geomin", weights = "w",
        n_starts = 3, seed = 1, tol = 1e-12, ...)
  }
  replicated <- fit(replicate_weights = columns, replicate_scale = (groups - 1L) / groups)
  weighted <- fit()
  ours <- get_results(replicated, "loadings")
  expect_identical(ours$loading, get_results(weighted, "loadings")$loading)
  expect_true(all(is.finite(ours$standard_error)))
  # The delta method with the replicate covariance of the model's coordinates.
  jacobian <- .latents_rotation_errors(replicated, NULL, jacobian = TRUE)[[1L]]$loadings
  covariance <- .latents_factor_covariance(replicated, NULL)
  expect_identical(attr(.latents_inference(replicated), "vcov_type"), "replicate")
  coordinates <- colnames(jacobian)
  # The replicate covariance by hand, from the replicates' coordinates.
  point <- .multilpa_coefficients(replicated, "unconstrained")[coordinates]
  deviations <- sweep(replicated$design$replicates_unconstrained[, coordinates], 2L, point)
  by_hand <- (groups - 1L) / groups * crossprod(deviations)
  expect_equal(unname(covariance[coordinates, coordinates]), unname(by_hand), tolerance = 1e-10)
  expect_equal(ours$standard_error,
               unname(sqrt(rowSums((jacobian %*% by_hand) * jacobian))), tolerance = 1e-8)
  expect_false(isTRUE(all.equal(ours$standard_error,
                                get_results(weighted, "loadings")$standard_error,
                                tolerance = 1e-6)))
  expect_equal(get_results(replicated, "rotation"), get_results(weighted, "rotation"))
})

test_that("the errors of rotated loadings do not depend on the units of a covariate or an indicator", {
  # Codex review of 2026-12-24, finding 20: an error was taken for zero when
  # it was small beside the largest error of the table, whatever the units.
  data <- models_data()
  errors <- function(data, ...) {
    table <- get_results(fmm(data, models_vars, 1, n_factors = 2, rotation = "geomin",
                             n_starts = 2, seed = 1, ...), "loadings")
    split(table$standard_error, table$indicator)
  }
  regressions <- c("factor_1 ~ x1 + x2", "factor_2 ~ x1 + x2")
  with_covariates <- errors(data, factor_regressions = regressions)
  small <- data
  small$x1 <- small$x1 * 1e-9
  expect_true(all(is.finite(unlist(with_covariates))))
  expect_equal(errors(small, factor_regressions = regressions), with_covariates,
               tolerance = 1e-5)
  plain <- errors(data)
  large <- data
  large$y3 <- large$y3 * 1e9
  rescaled <- errors(large)
  expect_equal(rescaled$y3 / 1e9, plain$y3, tolerance = 1e-5)
  expect_equal(rescaled[names(rescaled) != "y3"], plain[names(plain) != "y3"],
               tolerance = 1e-5)
  # A value nothing moves still has no error.
  expect_identical(.rotation_held(c(0.04, 0, 3e-11, 2), c(1, 1, 1, 1)),
                   c(FALSE, TRUE, TRUE, FALSE))
  expect_identical(.rotation_held(c(0.04, 0, 4e7), c(1, 1, 1e9)), c(FALSE, TRUE, FALSE))
})

test_that("the rotation of a model of Clark et al. leaves the caller's random stream alone", {
  data <- models_data()
  set.seed(99)
  expected <- runif(3)
  set.seed(99)
  fit <- models_fit("FMM3-2", list(method = "geomin", seed = 5), data = data)
  expect_identical(runif(3), expected)
  again <- models_fit("FMM3-2", list(method = "geomin", seed = 5), data = data)
  expect_identical(get_results(again, "loadings"), get_results(fit, "loadings"))
})
