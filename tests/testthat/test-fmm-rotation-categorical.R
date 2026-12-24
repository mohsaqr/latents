# Rotation of the exploratory factor mixtures of binary, ordinal and count
# indicators with several factors (R/factor-rotation-categorical.R). The
# rotation engine is tested in test-fmm-rotation.R and the layer the
# categorical models share with the models of Clark et al. in
# test-fmm-rotation-models.R; the comparison with Mplus is in
# tests/equivalence/test-fmm-rotation-categorical.R.

rotcat_vars <- paste0("u", 1:6)

# One profile: six binary items in two factors correlated 0.4, the second and
# fifth items loading on both.
rotcat_one <- function(n = 1200, seed = 31) {
  old <- if (exists(".Random.seed", globalenv())) get(".Random.seed", globalenv())
  on.exit(if (!is.null(old)) assign(".Random.seed", old, globalenv()), add = TRUE)
  set.seed(seed)
  first <- rnorm(n)
  f <- cbind(first, 0.4 * first + sqrt(1 - 0.16) * rnorm(n))
  loadings <- rbind(c(1.5, 0), c(1.3, 0.4), c(1.2, 0), c(0, 1.4), c(0.4, 1.2), c(0, 1.5))
  cuts <- c(-0.5, 0.2, 0.6, -0.3, 0.1, 0.7)
  linear <- f %*% t(loadings) - rep(cuts, each = n)
  frame <- as.data.frame(matrix(rbinom(length(linear), 1, plogis(linear)), n))
  names(frame) <- rotcat_vars
  frame
}

# Two profiles with the same loadings, thresholds and factor correlation that
# differ in the means of their factors. The first two items measure one
# factor each: they are the reference indicators of a form with a covariance
# matrix in each profile.
rotcat_two <- function(n = 2000, seed = 32) {
  old <- if (exists(".Random.seed", globalenv())) get(".Random.seed", globalenv())
  on.exit(if (!is.null(old)) assign(".Random.seed", old, globalenv()), add = TRUE)
  set.seed(seed)
  profile <- rbinom(n, 1, 0.45) + 1L
  roots <- rep(list(chol(matrix(c(1, 0.3, 0.3, 1), 2))), 2L)
  means <- rbind(c(0, 0), c(2.2, -2))
  f <- t(vapply(seq_len(n), function(row) {
    drop(means[profile[row], ] + rnorm(2) %*% roots[[profile[row]]])
  }, numeric(2)))
  loadings <- rbind(c(1.5, 0), c(0, 1.4), c(1.2, 0.3), c(1.3, 0), c(0.3, 1.2), c(0, 1.5))
  cuts <- c(-0.4, 0.3, 0.5, -0.2, 0.1, 0.6)
  linear <- f %*% t(loadings) - rep(cuts, each = n)
  frame <- as.data.frame(matrix(rbinom(length(linear), 1, plogis(linear)), n))
  names(frame) <- rotcat_vars
  frame
}

rotcat_fit <- function(data, n_profiles, rotation = "none", ...) {
  quietly(fmm(data, rotcat_vars, n_profiles = n_profiles, n_factors = 2,
              categorical = rotcat_vars, rotation = rotation, n_starts = 2, n_screen = 4,
              seed = 5, ...))
}
once <- function(make) {
  found <- NULL
  function() {
    if (is.null(found)) found <<- make()
    found
  }
}
# Fitted once each for the tests that read them: one profile without and with
# a rotation, and two profiles with factor means (unrotated; its rotations
# are found on it). The model with a factor covariance matrix in each profile
# is a start evaluated as it is (`max_iter = 0`): six binary items say too
# little about two covariance matrices for a regular maximum, and what is
# tested there is the rotation, at a generic point of the model.
rotcat_plain <- once(function() rotcat_fit(rotcat_one(), 1))
rotcat_geomin <- once(function() rotcat_fit(rotcat_one(), 1, "geomin"))
rotcat_means <- once(function() rotcat_fit(rotcat_two(), 2, intercepts = "equal"))
rotcat_varying <- once(function() {
  rotcat_fit(rotcat_two(), 2, intercepts = "equal", factor_variances = "varying",
             max_iter = 0)
})

test_that("the search of the model with factor means ends at its interior maximum", {
  # Two starts kept of four. With half of the starts of shared thresholds
  # taken from a latent class solution the search ended 8.29 below, at
  # -6870.84, with a second profile of 2% and factor means running off.
  fit <- rotcat_means()
  expect_equal(fit$log_likelihood, -6862.55374401, tolerance = 1e-6)
  expect_false(isTRUE(fit$boundary))
  expect_gt(min(fit$profile_probabilities), 0.4)
})

# A fit rotated after the fact, as fmm() rotates it.
rotcat_rotate <- function(fit, rotation, k = fit$n_profiles) {
  spec <- .rotation_categorical_spec(
    rotation, rotcat_vars, .latents_fmm_factors(2, rotcat_vars),
    list(loadings = fit$loadings_model, intercepts = fit$intercepts,
         factor_variances = fit$factor_variances), k, 5L)
  quietly(.rotation_categorical_fit(fit, spec))
}

# The log likelihood of binary items from the model's definition: a product
# Gauss-Hermite rule at each profile's factor distribution, for loadings,
# factor means and factor covariances in any form.
rotcat_definition <- function(data, shares, thresholds, forms, points = 61L) {
  rule <- .agh_hermite(points)
  nodes <- as.matrix(expand.grid(rule$nodes, rule$nodes))
  weights <- as.vector(outer(rule$weights, rule$weights))
  pattern <- do.call(paste, data)
  counts <- as.vector(table(pattern)[unique(pattern)])
  values <- as.matrix(data[!duplicated(pattern), ])
  per_profile <- vapply(seq_along(forms), function(profile) {
    form <- forms[[profile]]
    f <- sweep(nodes %*% chol(form$covariance), 2L, form$means, "+")
    linear <- f %*% t(form$loadings) - rep(thresholds[profile, ], each = nrow(f))
    log_one <- plogis(linear, log.p = TRUE)
    log_zero <- plogis(-linear, log.p = TRUE)
    shares[profile] * drop(exp(values %*% t(log_one) + (1 - values) %*% t(log_zero)) %*%
                             weights)
  }, numeric(nrow(values)))
  sum(counts * log(rowSums(per_profile)))
}
# A fit's thresholds, profiles by items.
rotcat_thresholds <- function(fit) {
  table <- get_results(fit, "thresholds")
  matrix(table$threshold, fit$n_profiles, length(rotcat_vars),
         dimnames = list(NULL, rotcat_vars))[, rotcat_vars, drop = FALSE]
}
rotcat_forms <- function(fit, rotated) {
  model <- .rotation_model(fit)
  parts <- model$parts(model$theta)
  summary <- if (rotated) .rotation_model_summary(fit)
  lapply(seq_len(fit$n_profiles), function(profile) {
    if (rotated) {
      list(loadings = summary[[profile]]$loadings, means = summary[[profile]]$means,
           covariance = summary[[profile]]$covariance)
    } else {
      list(loadings = parts[[profile]]$lambda, means = parts[[profile]]$alpha,
           covariance = parts[[profile]]$psi)
    }
  })
}

test_that("a rotated fit is the fit it was estimated as", {
  plain <- rotcat_plain()
  rotated <- rotcat_geomin()
  expect_s3_class(rotated, "latents_fmm_categorical")
  expect_identical(rotated$log_likelihood, plain$log_likelihood)
  expect_identical(coef(rotated), coef(plain))
  expect_identical(vcov(rotated), vcov(plain))
  expect_identical(rotated$bic, plain$bic)
  expect_identical(rotated$posteriors, plain$posteriors)
  for (table in c("thresholds", "responses", "profile_probabilities", "coefficients")) {
    expect_identical(get_results(rotated, table), get_results(plain, table), info = table)
  }
  # The estimated form has a loading of zero; the rotated form has none.
  expect_identical(nrow(get_results(plain, "loadings")), 11L)
  expect_identical(nrow(get_results(rotated, "loadings")), 12L)
})

test_that("the rotated loadings, means and covariances give the same likelihood and probabilities", {
  cases <- list(
    one = list(fit = rotcat_geomin(), data = rotcat_one()),
    means = list(fit = rotcat_rotate(rotcat_means(), "geomin"), data = rotcat_two()),
    varying = list(fit = rotcat_rotate(rotcat_varying(), "geomin"), data = rotcat_two()),
    reference = list(fit = rotcat_rotate(rotcat_varying(),
                                         list(method = "oblimin", reference = 2L)),
                     data = rotcat_two()),
    orthogonal = list(fit = rotcat_rotate(rotcat_varying(), "varimax"),
                      data = rotcat_two()))
  for (name in names(cases)) {  # each case reads its own fit
    fit <- cases[[name]]$fit
    estimated <- rotcat_forms(fit, rotated = FALSE)
    rotated <- rotcat_forms(fit, rotated = TRUE)
    # Each indicator's linear predictor has the same mean and variance, and
    # the predictors the same covariances, in every profile: the response
    # probabilities of every pattern are the same.
    for (profile in seq_len(fit$n_profiles)) {
      was <- estimated[[profile]]
      now <- rotated[[profile]]
      expect_equal(drop(now$loadings %*% now$means), drop(was$loadings %*% was$means),
                   tolerance = 1e-9, info = name)
      expect_equal(now$loadings %*% now$covariance %*% t(now$loadings),
                   was$loadings %*% was$covariance %*% t(was$loadings),
                   tolerance = 1e-9, info = name)
    }
    # The log likelihood from the model's definition, at both forms and, for
    # an estimated fit, at the fit's own integral.
    thresholds <- rotcat_thresholds(fit)
    shares <- unname(fit$profile_probabilities)
    at_estimated <- rotcat_definition(cases[[name]]$data, shares, thresholds, estimated)
    at_rotated <- rotcat_definition(cases[[name]]$data, shares, thresholds, rotated)
    expect_equal(at_rotated, at_estimated, tolerance = 1e-9, info = name)
    if (fit$max_iter > 0L) {
      expect_equal(at_rotated, fit$log_likelihood, tolerance = 1e-7, info = name)
    }
  }
})

test_that("the rotated factors have variance one where the rotation says so", {
  fit <- rotcat_varying()
  first <- .rotation_model_summary(rotcat_rotate(fit, "geomin"))
  second <- .rotation_model_summary(rotcat_rotate(fit, list(method = "geomin",
                                                             reference = 2L)))
  expect_equal(diag(first[[1L]]$covariance), c(1, 1), tolerance = 1e-12)
  expect_equal(diag(second[[2L]]$covariance), c(1, 1), tolerance = 1e-12)
  expect_gt(max(abs(diag(first[[2L]]$covariance) - 1)), 1e-3)
  # One rotation for loadings equal across profiles.
  expect_equal(first[[1L]]$loadings, first[[2L]]$loadings)
  # An orthogonal rotation: the reference profile's factors do not correlate,
  # and the other profile's do.
  varimax <- get_results(rotcat_rotate(fit, "varimax"), "factor_correlations")
  expect_identical(varimax$correlation[varimax$profile == 1L], 0)
  expect_gt(abs(varimax$correlation[varimax$profile == 2L]), 1e-3)
  # The first profile's factor means stay zero; the second's are estimates.
  # With one covariance matrix for the profiles, both have unit variances.
  estimated <- rotcat_rotate(rotcat_means(), "geomin")
  means <- get_results(estimated, "factor_means")
  expect_identical(means$mean[means$profile == 1L], c(0, 0))
  expect_true(all(is.na(means$standard_error[means$profile == 1L])))
  expect_true(all(means$standard_error[means$profile == 2L] > 0))
  covariances <- get_results(estimated, "factor_covariances")
  expect_equal(covariances$covariance[covariances$factor == covariances$with], rep(1, 4L),
               tolerance = 1e-12)
  expect_equal(covariances$covariance[covariances$profile == 1L],
               covariances$covariance[covariances$profile == 2L], tolerance = 1e-12)
})

# Every rotated value with the rotation searched for again at a moved point:
# a numerical derivative that does not use the implicit function.
rotcat_anew <- function(fit, method) {
  model <- .rotation_model(fit)
  spec <- .latents_rotation_spec(
    list(method = method, tol = 1e-10, n_starts = 4L, reference = fit$rotation$reference),
    rotcat_vars, 2L, 5L)
  if (model$covariances_shared || !model$loadings_shared) spec$reference <- NULL
  function(point) {
    moved <- model
    moved$theta <- stats::setNames(point, names(model$theta))
    .rotation_model_values(moved, .rotation_model_solve(moved, spec))$values(point)
  }
}
rotcat_reported <- c("loadings", "factor_covariances", "factor_correlations", "factor_means",
                     "loadings.stdyx")

test_that("the standard errors are those of the rotation found anew at moved coordinates", {
  cases <- list(one = list(fit = rotcat_geomin(), method = "geomin"),
                means = list(fit = rotcat_rotate(rotcat_means(), "oblimin"),
                             method = "oblimin"))
  for (name in names(cases)) {  # each case has its own model and searches
    fit <- cases[[name]]$fit
    mapped <- .rotation_model_values(.rotation_model(fit), fit$rotation)
    anew <- rotcat_anew(fit, cases[[name]]$method)
    covariance <- vcov(fit)
    step <- 1e-3 * sqrt(diag(covariance))
    jacobian <- vapply(seq_along(mapped$point), function(index) {
      shift <- replace(numeric(length(mapped$point)), index, step[index])
      (anew(mapped$point + shift) - anew(mapped$point - shift)) / (2 * step[index])
    }, numeric(nrow(mapped$layout)))
    numerical <- sqrt(pmax(rowSums((jacobian %*% covariance) * jacobian), 0))
    table <- .rotation_model_table(fit, NULL, "observed")
    kept <- table$table %in% rotcat_reported & !is.na(table$standard_error)
    expect_gt(sum(kept), 12L)
    expect_equal(table$standard_error[kept], numerical[kept], tolerance = 1e-4, info = name)
    # A value without an error does not move.
    held <- table$table %in% rotcat_reported & is.na(table$standard_error)
    expect_lt(max(numerical[held]), 1e-6)
  }
})

test_that("with a covariance matrix in each profile the rotation moves as its minimum does", {
  for (reference in 1:2) {  # each reference profile has its own rotation
    fit <- rotcat_rotate(rotcat_varying(), list(method = "oblimin", reference = reference))
    model <- .rotation_model(fit)
    mapped <- .rotation_model_values(model, fit$rotation)
    tangent <- .rotation_model_tangent(model, fit$rotation)
    anew <- rotcat_anew(fit, "oblimin")
    kept <- mapped$layout$table %in% rotcat_reported
    step <- 1e-4
    for (index in seq_along(mapped$point)) {  # every coordinate: two searches each
      shift <- replace(numeric(length(mapped$point)), index, step)
      exact <- (anew(mapped$point + shift) - anew(mapped$point - shift)) / (2 * step)
      linear <- (mapped$values(mapped$point + shift, tangent) -
                   mapped$values(mapped$point - shift, tangent)) / (2 * step)
      expect_equal(linear[kept], exact[kept], tolerance = 1e-5,
                   info = names(model$theta)[index])
    }
  }
})

test_that("the tables of a rotated fit are those of its rotated factors", {
  fit <- rotcat_geomin()
  loadings <- get_results(fit, "loadings")
  expect_true(all(c("profile", "indicator", "factor", "loading", "standard_error",
                    "conf_low", "conf_high") %in% names(loadings)))
  expect_true(all(loadings$standard_error > 0))
  expect_equal(loadings$conf_high - loadings$conf_low,
               2 * qnorm(0.975) * loadings$standard_error, tolerance = 1e-10)
  correlations <- get_results(fit, "factor_correlations")
  expect_true(all(c("profile", "factor", "with", "correlation", "standard_error") %in%
                    names(correlations)))
  expect_identical(nrow(correlations), 1L)
  covariances <- get_results(fit, "factor_covariances")
  expect_equal(covariances$covariance, c(1, correlations$correlation, 1), tolerance = 1e-12)
  expect_identical(is.na(covariances$standard_error), c(TRUE, FALSE, TRUE))
  search <- get_results(fit, "rotation")
  expect_identical(search$rotation, "geomin")
  expect_true(search$converged && search$identified)
  # The robust covariance gives other errors, and the same estimates.
  robust <- get_results(fit, "loadings", vcov_type = "robust")
  expect_identical(robust$loading, loadings$loading)
  expect_false(isTRUE(all.equal(robust$standard_error, loadings$standard_error)))
  # A standardized loading is the rotated loading over the standard deviation
  # of the item's latent response, whose residual is logistic.
  standardized <- get_results(fit, "standardized")
  rows <- standardized[standardized$parameter == "loading", ]
  matrix_of <- function(values) matrix(values, 6L, 2L)
  rotated <- matrix_of(loadings$loading)
  phi <- matrix(c(1, correlations$correlation, correlations$correlation, 1), 2L)
  deviation <- sqrt(rowSums((rotated %*% phi) * rotated) + pi^2 / 3)
  expect_equal(matrix_of(rows$estimate), rotated / deviation, tolerance = 1e-10)
  expect_identical(rows$unstandardized, loadings$loading)
  expect_true(all(abs(rows$estimate) < 1))
  expect_identical(.rotation_categorical_residual(c("binary", "ordinal", "count")),
                   c(pi^2 / 3, pi^2 / 3, 0))
  # Every table is in the list, the summary prints them and the plot draws.
  expect_true(all(c("factor_correlations", "standardized", "rotation") %in%
                    names(get_results(fit, "all"))))
  expect_false("rotation" %in% names(get_results(rotcat_plain(), "all")))
  expect_output(print(fit), "geomin rotation, oblique")
  expect_output(print(summary(fit)), "geomin rotation, oblique")
  skip_if_not_installed("ggplot2")
  expect_s3_class(plot(fit), "ggplot")
})

test_that("the factor scores of a rotated fit are those of its rotated factors", {
  plain <- rotcat_plain()
  rotated <- rotcat_geomin()
  # With no transformation the scores are the fit's own.
  same <- .rotation_categorical_scores(plain, list(diag(2)))
  expect_equal(same, plain$factor_scores, tolerance = 1e-8)
  # One profile: the posterior mean of W eta is W times that of eta.
  transform <- .latents_rotated(rotated)[[1L]]$transform
  was <- matrix(plain$factor_scores$estimate, ncol = 2L)
  now <- matrix(rotated$factor_scores$estimate, ncol = 2L)
  expect_equal(now, was %*% t(transform), tolerance = 1e-8)
  expect_false(isTRUE(all.equal(now, was, tolerance = 1e-3)))
  scores <- get_results(rotated, "factor_scores")
  expect_identical(scores$estimate, rotated$factor_scores$estimate)
  # Two profiles with a covariance matrix each: the rotated scores are a
  # transformation of the factors, so the profiles' posteriors do not move.
  means <- rotcat_varying()
  turned <- rotcat_rotate(means, "geomin")
  expect_identical(turned$posteriors, means$posteriors)
  expect_true(all(is.finite(turned$factor_scores$estimate)))
  expect_true(all(turned$factor_scores$standard_deviation > 0))
})

test_that("loadings of each profile are rotated on their own", {
  # A start evaluated as it is (`max_iter = 0`): the structure, not a fit.
  fit <- quietly(fmm(rotcat_two(500), rotcat_vars, n_profiles = 2, n_factors = 2,
                     categorical = rotcat_vars, loadings = "varying", rotation = "geomin",
                     n_starts = 1, n_screen = 1, seed = 3, max_iter = 0))
  search <- get_results(fit, "rotation")
  expect_identical(search$profile, 1:2)
  expect_false(isTRUE(all.equal(search$criterion[1L], search$criterion[2L])))
  estimated <- rotcat_forms(fit, rotated = FALSE)
  rotated <- rotcat_forms(fit, rotated = TRUE)
  for (profile in 1:2) {  # each profile has its own rotation
    expect_equal(rotated[[profile]]$covariance[c(1L, 4L)], c(1, 1), tolerance = 1e-12)
    expect_equal(rotated[[profile]]$loadings %*% rotated[[profile]]$covariance %*%
                   t(rotated[[profile]]$loadings),
                 tcrossprod(estimated[[profile]]$loadings), tolerance = 1e-9)
  }
  # A fit that was not estimated has no errors to give.
  expect_true(all(is.na(get_results(fit, "loadings")$standard_error)))
  expect_error(fmm(rotcat_two(500), rotcat_vars, n_profiles = 2, n_factors = 2,
                   categorical = rotcat_vars, loadings = "varying",
                   rotation = list(method = "geomin", reference = 2L), max_iter = 0),
               class = "latents_bad_argument")
})

test_that("ordinal and count indicators are rotated", {
  data <- rotcat_one(600)
  data$u3 <- data$u3 + rotcat_one(600, seed = 33)$u3
  data$u6 <- with(rotcat_one(600, seed = 34), u4 + u5 + u6)
  fit <- quietly(fmm(data, rotcat_vars, n_profiles = 1, n_factors = 2,
                     categorical = rotcat_vars[c(1, 2, 4, 5)], ordinal = "u3", count = "u6",
                     rotation = "oblimin", n_starts = 1, n_screen = 1, seed = 3,
                     max_iter = 0))
  model <- .rotation_model(fit)
  expect_identical(model$parts(model$theta)[[1L]]$unique,
                   c(rep(pi^2 / 3, 5L), 0))
  expect_identical(nrow(get_results(fit, "loadings")), 12L)
  expect_identical(get_results(fit, "rotation")$rotation, "oblimin")
})

test_that("a rotation the model does not have is refused by class", {
  data <- rotcat_one(300)
  data$group <- rep(1:30, each = 10)
  refused <- function(..., message = NULL) {
    expect_error(fmm(data, rotcat_vars, categorical = rotcat_vars, rotation = "geomin",
                     seed = 1, max_iter = 0, ...),
                 message, class = "latents_bad_argument")
  }
  # One factor, a confirmatory model, factors without variance, a second
  # level, blocks of repeated items.
  refused(n_profiles = 1, n_factors = 1, message = "one factor has no rotation")
  refused(n_profiles = 1, n_factors = list(a = rotcat_vars[1:3], b = rotcat_vars[4:6]),
          message = "confirmatory")
  refused(n_profiles = 2, n_factors = 2, factor_variances = "zero")
  refused(n_profiles = 2, n_factors = 2, cluster = "group")
  expect_error(fmm(data, list(rotcat_vars[1:3], rotcat_vars[4:6]), n_profiles = 1,
                   categorical = rotcat_vars, rotation = "geomin", max_iter = 0),
               class = "latents_bad_argument")
  # A reference profile belongs to equal loadings with varying covariances.
  expect_error(fmm(data, rotcat_vars, 2, n_factors = 2, categorical = rotcat_vars,
                   rotation = list(method = "geomin", reference = 2L), max_iter = 0),
               "rotation\\$reference", class = "latents_bad_argument")
  expect_error(fmm(data, rotcat_vars, 2, n_factors = 2, categorical = rotcat_vars,
                   intercepts = "equal", factor_variances = "varying",
                   rotation = list(method = "geomin", reference = 3L), max_iter = 0),
               "one of the 2 profiles", class = "latents_bad_argument")
  # A request that is not one is refused whatever the indicators.
  expect_error(fmm(data, rotcat_vars, 1, n_factors = 2, categorical = rotcat_vars,
                   rotation = "quartimax", max_iter = 0), class = "latents_bad_argument")
  expect_error(fmm(data, rotcat_vars, 1, n_factors = 2, categorical = rotcat_vars,
                   rotation = list(method = "varimax", orthogonal = FALSE), max_iter = 0),
               class = "latents_bad_argument")
})

test_that("the rotation leaves the caller's random stream alone", {
  fit <- rotcat_plain()
  set.seed(99)
  expected <- runif(3)
  set.seed(99)
  rotcat_rotate(fit, "geomin")
  expect_identical(runif(3), expected)
})

test_that("beside an estimate at its edge the rotated values have errors given that estimate", {
  # Everybody in the second profile gives u6: its threshold there has no
  # finite value.
  data <- withr::with_seed(35, {
    n <- 1500L
    second <- rbinom(n, 1, 0.5) == 1
    first <- rnorm(n)
    f <- cbind(first, 0.3 * first + sqrt(1 - 0.09) * rnorm(n))
    loadings <- rbind(c(1.6, 0), c(1.4, 0.3), c(1.5, 0), c(0, 1.6), c(0.3, 1.5), c(0, 1.4))
    # In both directions, so that no factor takes up the profiles' difference.
    cuts <- outer(ifelse(second, -1.5, 1.5), c(1, -1, 1, 1, -1, 1))
    linear <- f %*% t(loadings) - cuts
    values <- matrix(as.integer(linear > rlogis(length(linear))), n)
    values[second, 6L] <- 1L
    stats::setNames(as.data.frame(values), rotcat_vars)
  })
  fit <- rotcat_fit(data, 2, "geomin")
  expect_true(fit$converged)
  thresholds <- get_results(fit, "thresholds")
  held <- thresholds[thresholds$boundary, ]
  expect_identical(held$indicator, "u6")
  expect_true(is.na(held$standard_error))
  loadings <- get_results(fit, "loadings")
  expect_true(all(is.finite(loadings$standard_error)))
  expect_false(any(loadings$boundary))
  # The rotation searched for again at moved coordinates; the held one stays.
  mapped <- .rotation_model_values(.rotation_model(fit), fit$rotation)
  anew <- rotcat_anew(fit, "geomin")
  covariance <- vcov(fit)
  free <- which(!is.na(diag(covariance)))
  expect_length(free, length(mapped$point) - 1L)
  covariance <- covariance[free, free]
  step <- 1e-3 * sqrt(diag(covariance))
  jacobian <- vapply(seq_along(free), function(index) {
    shift <- replace(numeric(length(mapped$point)), free[index], step[index])
    (anew(mapped$point + shift) - anew(mapped$point - shift)) / (2 * step[index])
  }, numeric(nrow(mapped$layout)))
  numerical <- sqrt(pmax(rowSums((jacobian %*% covariance) * jacobian), 0))
  expect_equal(loadings$standard_error, numerical[mapped$layout$table == "loadings"],
               tolerance = 1e-4)
})
