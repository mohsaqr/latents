# fmm(): the finish of a start from where EM stops (R/factor-mixture-finish.R).
# A quasi-Newton search in the structure's chart for each start run to the
# end, Newton steps for the reported one. Checked here: the scores vanish at
# the reported estimates, the log likelihood never falls, the bounds are
# kept, and `finish = FALSE` is the EM fit. Comparisons with Mplus and Latent
# GOLD are in tests/equivalence/test-fmm-search-sweep.R.

skip_on_cran()

finish_data <- function(n = 400L, seed = 21L) {
  set.seed(seed)
  profile <- sample.int(2L, n, replace = TRUE, prob = c(0.4, 0.6))
  score <- stats::rnorm(n) * c(1, 0.7)[profile] + c(0, 1.5)[profile]
  loadings <- c(1, 0.8, 0.7, 0.9, 0.6, 0.75)
  values <- outer(score, loadings) + matrix(stats::rnorm(n * 6L, sd = 0.6), n, 6L)
  stats::setNames(as.data.frame(values), paste0("y", seq_len(6L)))
}
finish_vars <- paste0("y", seq_len(6L))

# The scores of the log likelihood in the fit's free coordinates, each
# multiplied by its coordinate's scale, per observed value.
finish_scores <- function(fit, data) {
  prepared <- .multilpa_inference_matrix(fit, data)
  centred <- fit
  centred$means <- sweep(fit$means, 2L, prepared$centers, "-")
  full <- .multilpa_coefficients(centred, "unconstrained")
  free <- .multilpa_free_index(fit, "unconstrained")
  scores <- .multilpa_score(full, prepared$x, fit, prepared$codes)[free]
  abs(scores) * .multilpa_coordinate_scale(fit)[free] / sum(!is.na(prepared$x))
}

finish_models <- list(
  "MFA-CCU" = list(),
  "MFA-UUU" = list(loadings = "varying", variance_model = "varying"),
  "FMM-1" = list(intercepts = "equal", factor_variances = "zero"),
  "FMM-2" = list(intercepts = "equal", factor_variances = "varying"),
  "FMM-3" = list(factor_variances = "varying"),
  "FMM-4" = list(loadings = "varying", factor_variances = "varying"),
  "MFA isotropic" = list(variance_model = "isotropic"))

test_that("the scores vanish at the estimates fmm() reports, in every structure", {
  data <- finish_data()
  for (model in names(finish_models)) {
    fit <- do.call(fmm, c(list(data, finish_vars, n_profiles = 2, n_starts = 4, seed = 1),
                          finish_models[[model]]))
    if (isTRUE(fit$boundary)) next
    expect_true(fit$converged, info = model)
    expect_lt(max(finish_scores(fit, data)), 1e-8, label = paste(model, "largest scaled score"))
  }
})

test_that("the finish never lowers the log likelihood and `finish = FALSE` is the EM fit", {
  data <- finish_data()
  for (model in names(finish_models)) {
    arguments <- c(list(data, finish_vars, n_profiles = 2, n_starts = 4, seed = 1,
                        search = "kmeans", boundary = "allow"),
                   finish_models[[model]])
    # With `boundary = "allow"` a start may end on a bound, which warns.
    finished <- quietly(do.call(fmm, arguments))
    em <- quietly(do.call(fmm, c(arguments, list(finish = FALSE))))
    expect_false(em$factor_finish, info = model)
    expect_null(finished$factor_finish, info = model)
    # The same starts, each finished from its own EM point.
    expect_true(all(finished$starts$log_likelihood >= em$starts$log_likelihood - 1e-9),
                info = model)
    expect_gte(as.numeric(logLik(finished)), as.numeric(logLik(em)) - 1e-9)
    # EM stops within a small distance of its maximum on these data.
    expect_lt(as.numeric(logLik(finished)) - as.numeric(logLik(em)), 0.05)
    expect_identical(.latents_fmm_refit_arguments(em)$finish, FALSE)
    expect_identical(.latents_fmm_refit_arguments(finished)$finish, TRUE)
  }
})

test_that("two searches end at one maximum to the precision of the sum", {
  data <- finish_data()
  first <- fmm(data, finish_vars, intercepts = "equal", factor_variances = "varying",
               n_starts = 6, seed = 1)
  second <- fmm(data, finish_vars, intercepts = "equal", factor_variances = "varying",
                n_starts = 6, seed = 77)
  expect_equal(as.numeric(logLik(first)), as.numeric(logLik(second)), tolerance = 1e-10)
  # The reported log likelihood is the last of the trace and the one at the
  # reported estimates.
  expect_equal(utils::tail(first$log_likelihood_history, 1L), first$log_likelihood,
               tolerance = 1e-12)
  expect_equal(rowSums(first$subject_posteriors), rep(1, nrow(data)),
               tolerance = 1e-12, ignore_attr = TRUE)
})

test_that("`finish` is refused unless TRUE or FALSE", {
  data <- finish_data()
  expect_error(fmm(data, finish_vars, finish = "newton"), class = "latents_bad_argument")
  expect_error(fmm(data, finish_vars, finish = NA), class = "latents_bad_argument")
  expect_error(fmm(data, finish_vars, finish = c(TRUE, FALSE)), class = "latents_bad_argument")
})

test_that("the chart's parts are the factor model of its covariances", {
  check <- function(structure, k = 2L, d = 5L) {
    chart <- .multilpa_chart(structure, k, d)
    set.seed(3)
    phi <- stats::rnorm(chart$width, sd = 0.3)
    mapped <- .multilpa_chart_map(phi, chart, NULL)
    parts <- mapped$parts
    for (profile in seq_len(k)) {
      loadings <- parts$loadings[[profile]]
      common <- if (is.null(parts$factor_covariances)) tcrossprod(loadings) else
        loadings %*% parts$factor_covariances[[profile]] %*% t(loadings)
      expect_equal(common + diag(parts$uniquenesses[[profile]], d), mapped$sigma[[profile]],
                   tolerance = 1e-12, info = structure)
    }
  }
  for (structure in c("CCU-1", "UUU-1", "CUU-2", "CCUU-1", "FMM1-1", "FMM2-1", "FMM3-1",
                      "FMM4-1", "FMM4R-1", "FMM3-2")) check(structure)
})

test_that("a point below a variance bound is outside the parameter space", {
  moved <- function(uniqueness, variance) {
    list(parameters = list(loadings = array(c(1, 0.8, 0.7), c(3L, 1L, 1L)),
                           factor_covariances = array(variance, c(1L, 1L, 1L))),
         uniquenesses = list(rep(uniqueness, 3L)))
  }
  expect_false(.latents_fmm_outside(moved(0.5, 0.5), 1e-4))
  expect_true(.latents_fmm_outside(moved(1e-6, 0.5), 1e-4))
  expect_true(.latents_fmm_outside(moved(0.5, 1e-6), 1e-4))
})

test_that("a start evaluated only, or one the finish does not apply to, is left alone", {
  data <- finish_data()
  context <- list(factor_finish = TRUE, structure = "CCU-1", max_iter = 0L,
                  x = as.matrix(data))
  parameters <- list(loadings = array(0, c(6L, 1L, 2L)), covariances = array(0, c(6L, 6L, 2L)))
  expect_false(.latents_fmm_finishes(context, parameters))
  context$max_iter <- 10L
  expect_true(.latents_fmm_finishes(context, parameters))
  expect_false(.latents_fmm_finishes(utils::modifyList(context, list(factor_finish = FALSE)),
                                     parameters))
  expect_false(.latents_fmm_finishes(utils::modifyList(context, list(structure = "VVV")),
                                     parameters))
  failed <- list(error = "no")
  expect_identical(.latents_fmm_finish(failed, context), failed)
  evaluated <- fmm(data, finish_vars, n_starts = 2, seed = 1, max_iter = 0)
  expect_identical(evaluated$iterations, 0L)
  expect_length(evaluated$log_likelihood_history, 1L)
})

test_that("a fit on a bound stays on it, flagged", {
  # Two factors of one-factor data: a unique variance runs to its bound.
  data <- finish_data(n = 150L, seed = 5L)
  fit <- quietly(fmm(data, finish_vars, n_profiles = 2, n_factors = 2,
                     loadings = "varying", variance_model = "varying",
                     n_starts = 6, seed = 3, boundary = "allow",
                     select_start = "likelihood"))
  unique_variances <- get_results(fit, "unique_variances")
  expect_true(all(unique_variances$unique_variance >= fit$min_variance * (1 - 1e-8)))
  if (isTRUE(fit$boundary)) {
    expect_true(any(fit$starts$boundary, na.rm = TRUE))
  }
})

test_that("where the chart does not exist the EM point is kept, not the start failed", {
  # y1 and y2 both measure the first factor: the factor covariance of a
  # start is singular, and the chart of the search has no point there.
  set.seed(11)
  n <- 300L
  profile <- sample.int(2L, n, replace = TRUE)
  first <- stats::rnorm(n, c(0, 2)[profile])
  second <- stats::rnorm(n)
  frame <- as.data.frame(cbind(
    vapply(1:2, \(j) first + stats::rnorm(n, 0, 0.6), numeric(n)),
    vapply(1:4, \(j) 0.8 * second + stats::rnorm(n, 0, 0.6), numeric(n))))
  names(frame) <- paste0("y", 1:6)
  arguments <- list(frame, names(frame), n_factors = 2, intercepts = "equal",
                    factor_variances = "varying", n_starts = 1, seed = 1)
  expected <- c(.multilpa_expected_warnings, "latents_collinear_references")
  fit <- quietly(do.call(fmm, arguments), expected)
  em <- quietly(do.call(fmm, c(arguments, list(finish = FALSE))), expected)
  expect_true(is.finite(fit$log_likelihood))
  expect_gte(fit$log_likelihood, em$log_likelihood - 1e-8)
  # The unit: a search that stops with an error returns the EM attempt.
  attempt <- list(parameters = list(loadings = 1, covariances = 1),
                  expectation = list(log_likelihood = -1))
  context <- list(factor_finish = TRUE, structure = "CCU-1", max_iter = 10L,
                  x = matrix(0, 2L, 2L), min_variance = 1e-6)
  local_mocked_bindings(.latents_fmm_finish_search = function(attempt, context) {
    stop("the leading minor of order 2 is not positive")
  })
  kept <- .latents_fmm_finish(attempt, context)
  expect_identical(kept$finish$status, "unavailable")
  expect_true(nzchar(kept$finish$message))
  expect_identical(kept$parameters, attempt$parameters)
})

test_that("among starts finished at one maximum the start EM alone reported is kept", {
  attempt <- function(log_likelihood, gain, em_converged = TRUE) {
    list(expectation = list(log_likelihood = log_likelihood), converged = TRUE,
         finish = list(status = "maximum", gain = gain, em_converged = em_converged))
  }
  selection <- function(attempts, best) {
    list(attempts = attempts, valid = rep(TRUE, length(attempts)),
         scores = vapply(attempts, \(a) a$expectation$log_likelihood, numeric(1)),
         converged = rep(TRUE, length(attempts)), best_start = best)
  }
  context <- list(select_start = "converged", tie = 1e-5, interior = NULL)
  # Both finished at -100; where EM stopped the second was 9.9e-5 higher.
  tied <- selection(list(attempt(-100, 1e-4), attempt(-100 + 1e-10, 1e-6)), 1L)
  expect_identical(.latents_fmm_released_start(tied, context)$best_start, 2L)
  # A start that finished lower than the best is not preferred, whatever EM said.
  lower <- selection(list(attempt(-100, 1e-4), attempt(-100.001, 0)), 1L)
  expect_identical(.latents_fmm_released_start(lower, context)$best_start, 1L)
  # A start on a bound is not eligible.
  bounded <- context
  bounded$interior <- \(a) a$finish$gain > 1e-5
  expect_identical(.latents_fmm_released_start(tied, bounded)$best_start, 1L)
  # Starts the finish did not touch leave the selection as it is.
  untouched <- selection(list(list(expectation = list(log_likelihood = -1), converged = TRUE),
                              list(expectation = list(log_likelihood = -2), converged = TRUE)), 1L)
  expect_identical(.latents_fmm_released_start(untouched, context), untouched)
})

test_that("a second pool adds its best starts to the finalists of the first", {
  screened <- lapply(c(5, 9, 1, 7, 8, 2, 6, 3), \(value) {
    list(expectation = list(log_likelihood = value))
  })
  # One pool: the best three of the eight.
  one <- .latents_rank_screened(screened, 3L, list(n_pool = 8L, protect = integer()))
  expect_identical(one$finalists, c(2L, 5L, 4L))
  # The last four are a second pool: the best three of the first four, then
  # the best two of the second.
  two <- .latents_rank_screened(screened, 3L, list(n_pool = 8L, protect = integer(),
                                                   second = list(after = 4L, n_starts = 2L)))
  expect_identical(two$finalists, c(2L, 4L, 1L, 5L, 7L))
  # A protected start goes to the end whatever its screened likelihood.
  kept <- .latents_rank_screened(screened, 3L, list(n_pool = 8L, protect = 3L,
                                                    second = list(after = 4L, n_starts = 1L)))
  expect_identical(kept$finalists, c(3L, 2L, 4L, 5L))
  # Two profiles, or no screening: no second pool.
  screen <- list(n_pool = 150L, iterations = 20L, protect = 1L)
  expect_identical(.latents_fmm_second_pool(screen, 2L), screen)
  expect_null(.latents_fmm_second_pool(NULL, 4L))
  wider <- .latents_fmm_second_pool(screen, 3L)
  expect_identical(wider$n_pool, 500L)
  expect_identical(wider$second, list(after = 150L, n_starts = 20L))
})

test_that("fmm() screens the second pool with three profiles by default, and only then", {
  set.seed(8)
  n <- 240L
  profile <- sample.int(3L, n, replace = TRUE)
  factor <- stats::rnorm(n, c(-2, 0, 2.5)[profile], c(0.6, 1, 0.5)[profile])
  frame <- as.data.frame(vapply(1:4, \(j) c(1, 0.8, 0.7, 0.9)[j] * factor +
                                  stats::rnorm(n, 0, 0.5), numeric(n)))
  names(frame) <- paste0("y", 1:4)
  arguments <- list(frame, names(frame), n_profiles = 3, intercepts = "equal",
                    factor_variances = "varying", seed = 2)
  default <- quietly(do.call(fmm, arguments))
  starts <- get_results(default, "starts")
  expect_identical(nrow(starts), 500L)
  expect_identical(sum(starts$stage == "final"), 50L)
  expect_identical(sum(starts$stage[1:150] == "final"), 30L)
  # The search of latents 1.8.13, asked for: its finalists are the first
  # pool's, and the default search ends no lower.
  released <- quietly(do.call(fmm, c(arguments, list(n_starts = 30, n_screen = 150))))
  old <- get_results(released, "starts")
  expect_identical(nrow(old), 150L)
  expect_identical(which(old$stage == "final"), which(starts$stage[1:150] == "final"))
  expect_equal(old$screened_log_likelihood, starts$screened_log_likelihood[1:150],
               tolerance = 1e-12)
  expect_gte(default$log_likelihood, released$log_likelihood - 1e-8)
  # Two profiles: one pool.
  two <- quietly(fmm(frame, names(frame), n_profiles = 2, intercepts = "equal",
                     factor_variances = "varying", seed = 2))
  expect_identical(nrow(get_results(two, "starts")), 150L)
  # A search that is given is run as given.
  given <- quietly(do.call(fmm, c(arguments, list(n_starts = 4))))
  expect_identical(nrow(get_results(given, "starts")), 20L)
})

# ---- a finished start with a variance all but on its bound -----------------

bound_parameters <- function(unique, phi = NULL) {
  loadings <- array(c(1, 0.8, 0.7, 0.9, 1, 0.5, 0.6, 0.4), c(4L, 1L, 2L))
  factors <- if (is.null(phi)) NULL else array(phi, c(1L, 1L, 2L))
  covariances <- array(vapply(1:2, \(k) {
    scale <- if (is.null(phi)) 1 else phi[k]
    tcrossprod(loadings[, , k]) * scale + diag(unique[k, ])
  }, matrix(0, 4L, 4L)), c(4L, 4L, 2L))
  c(list(means = matrix(0, 2L, 4L),
         variances = t(vapply(1:2, \(k) diag(covariances[, , k]), numeric(4))),
         covariances = covariances, loadings = loadings,
         profile_probabilities = matrix(c(0.5, 0.5), 1L), group_probabilities = 1),
    if (!is.null(factors)) list(factor_covariances = factors))
}

test_that("the small variances of a start are found, shared ones together", {
  bound <- 1e-6
  unique <- rbind(c(0.3, 2e-5, 0.4, 5e-3), c(0.2, 0.3, 0.4, 5e-3))
  near <- .latents_fmm_near_bound(bound_parameters(unique), bound)
  # One variance of profile 1, and one both profiles share.
  expect_length(near, 2L)
  expect_identical(which(near[[1L]]$unique, arr.ind = TRUE, useNames = FALSE),
                   cbind(1L, 2L))
  expect_identical(which(near[[2L]]$unique[, 4L]), 1:2)
  expect_false(any(near[[1L]]$common, near[[2L]]$common))
  # No variance within ten thousand bounds, or already on the bound: none.
  expect_length(.latents_fmm_near_bound(bound_parameters(pmax(unique, 0.011)), bound), 0L)
  on_it <- pmax(unique, 0.011)
  on_it[1L, 2L] <- bound
  expect_length(.latents_fmm_near_bound(bound_parameters(on_it), bound), 0L)
  # A factor variance near zero is a small eigenvalue of the common covariance.
  factors <- .latents_fmm_near_bound(bound_parameters(pmax(unique, 0.011), phi = c(4e-6, 0.7)),
                                     bound)
  expect_length(factors, 1L)
  expect_identical(factors[[1L]]$common, matrix(c(TRUE, FALSE), 2L, 1L))
  expect_false(any(factors[[1L]]$unique))
  # Factor variances the structure fixes at zero are no bound.
  zero <- bound_parameters(pmax(unique, 0.011), phi = c(0, 0))
  zero$factor_variances_zero <- TRUE
  expect_length(.latents_fmm_near_bound(zero, bound), 0L)
})

test_that("a chosen variance is put on the bound, and nothing else moves", {
  bound <- 1e-6
  unique <- rbind(c(0.3, 2e-5, 0.4, 0.5), c(0.2, 0.3, 0.4, 0.5))
  parameters <- bound_parameters(unique)
  mask <- .latents_fmm_near_bound(parameters, bound)[[1L]]
  lowered <- .latents_fmm_on_bound(parameters, bound, mask$unique, mask$common)
  after <- .latents_factor_uniquenesses(lowered$covariances, lowered$loadings)
  expected <- unique
  expected[1L, 2L] <- bound
  expect_equal(after, expected, tolerance = 1e-12)
  expect_true(.multilpa_covariance_boundary(lowered, bound))
  expect_identical(lowered$loadings, parameters$loadings)
  expect_identical(lowered$means, parameters$means)
  expect_equal(lowered$variances[1L, ], diag(lowered$covariances[, , 1L]), tolerance = 1e-14)
  expect_equal(lowered$covariances[, , 2L], parameters$covariances[, , 2L], tolerance = 1e-14)
})

test_that("a factor variance near zero is put on the bound of the common covariance", {
  bound <- 1e-6
  unique <- matrix(c(0.3, 0.2, 0.4, 0.5), 2L, 4L, byrow = TRUE)
  parameters <- bound_parameters(unique, phi = c(4e-6, 0.7))
  mask <- .latents_fmm_near_bound(parameters, bound)[[1L]]
  lowered <- .latents_fmm_on_bound(parameters, bound, mask$unique, mask$common)
  common <- vapply(1:2, \(k) {
    .latents_factor_common(matrix(lowered$factor_covariances[, , k], 1L),
                           matrix(lowered$loadings[, , k], 4L))$values
  }, numeric(1))
  expect_equal(common[1L], bound, tolerance = 1e-10)
  expect_equal(lowered$factor_covariances[, , 2L], 0.7, tolerance = 1e-14)
  expect_true(.multilpa_covariance_boundary(lowered, bound))
  # The unique variances are the ones it had.
  expect_equal(.latents_factor_uniquenesses(lowered$covariances, lowered$loadings,
                                            lowered$factor_covariances), unique,
               tolerance = 1e-12)
})

test_that("a start is settled on the bound only where the bound loses no likelihood", {
  bound <- 1e-6
  # Two small variances: the second indicator's (profile 1) and the fourth's
  # (profile 2).
  unique <- rbind(c(0.3, 2e-5, 0.4, 0.5), c(0.2, 0.3, 0.4, 3e-5))
  attempt <- list(parameters = bound_parameters(unique), expectation = list(log_likelihood = -100),
                  converged = TRUE, iterations = 10L, history = c(-101, -100),
                  finish = list(status = "maximum", gain = 0.5, em_converged = TRUE))
  context <- list(min_variance = bound, max_iter = 100L)
  # The likelihood of a point, by which of the two variances are on the bound.
  by_bound <- function(first, second, both) {
    function(parameters) {
      now <- .latents_factor_uniquenesses(parameters$covariances, parameters$loadings)
      on <- c(now[1L, 2L] <= bound * (1 + 1e-8), now[2L, 4L] <= bound * (1 + 1e-8))
      list(log_likelihood = if (all(on)) both else if (on[1L]) first else if (on[2L]) second else
        -100)
    }
  }
  continued_at <- function(value) {
    function(attempt, context) {
      attempt$expectation$log_likelihood <- value
      attempt$converged <- TRUE
      attempt
    }
  }
  settle <- function(expectation) {
    .latents_fmm_settle(attempt, context, before = -100.5, expectation = expectation)
  }
  on_bound <- function(settled) {
    now <- .latents_factor_uniquenesses(settled$parameters$covariances, settled$parameters$loadings)
    c(now[1L, 2L], now[2L, 4L]) <= bound * (1 + 1e-8)
  }
  # Only the first loses nothing on its bound: it alone is put there, and EM
  # from that point ends higher. The start is that boundary solution.
  local_mocked_bindings(.latents_fmm_continue = continued_at(-99.99))
  settled <- settle(by_bound(first = -99.999, second = -100.3, both = -100.2))
  expect_identical(settled$finish$status, "bound")
  expect_identical(on_bound(settled), c(TRUE, FALSE))
  expect_equal(settled$finish$gain, 0.51, tolerance = 1e-12)
  expect_true(settled$finish$em_converged)
  expect_true(settled$converged)
  expect_identical(settled$history, c(-101, -100, -99.99))
  # Both lose nothing: both are put on the bound.
  expect_identical(on_bound(settle(by_bound(-99.999, -99.998, -99.997))), c(TRUE, TRUE))
  # Both lose likelihood: each small variance is a maximum of its own.
  expect_identical(settle(by_bound(-100.1, -100.3, -100.4)), attempt)
  # EM leaves the bound again and converges inside, higher: the start is that
  # maximum, and it is not on a bound.
  inside <- bound_parameters(pmax(unique, 0.02))
  left <- function(converged, value = -99) {
    function(attempt, context) {
      attempt$parameters <- inside
      attempt$expectation$log_likelihood <- value
      attempt$converged <- converged
      attempt$finish <- list(status = "bound", gain = 0, em_converged = TRUE)
      attempt
    }
  }
  local_mocked_bindings(.latents_fmm_continue = left(TRUE))
  maximum <- settle(by_bound(first = -99.999, second = -100.3, both = -100.2))
  expect_identical(maximum$finish$status, "maximum")
  expect_true(maximum$converged)
  expect_identical(maximum$expectation$log_likelihood, -99)
  expect_identical(maximum$parameters, inside)
  expect_false(.multilpa_covariance_boundary(maximum$parameters, bound))
  expect_equal(maximum$finish$gain, 1.5, tolerance = 1e-12)
  expect_identical(maximum$history, c(-101, -100, -99))
  # EM leaves the bound again and has not converged: where it stopped is no
  # estimate, and the start is the point on the bound, not converged.
  local_mocked_bindings(.latents_fmm_continue = left(FALSE))
  on_point <- settle(by_bound(first = -99.999, second = -100.3, both = -100.2))
  expect_identical(on_point$finish$status, "bound")
  expect_false(on_point$converged)
  expect_identical(on_point$expectation$log_likelihood, -99.999)
  expect_true(.multilpa_covariance_boundary(on_point$parameters, bound))
  # EM leaves the bound again and converges inside below the search's point:
  # the point on the bound stands.
  local_mocked_bindings(.latents_fmm_continue = left(TRUE, value = -100.01))
  lower <- settle(by_bound(first = -99.999, second = -100.3, both = -100.2))
  expect_identical(lower$finish$status, "bound")
  expect_identical(lower$expectation$log_likelihood, -99.999)
  # No small variance: nothing is evaluated.
  local_mocked_bindings(.latents_fmm_continue = function(attempt, context) stop("not called"))
  far <- attempt
  far$parameters <- bound_parameters(pmax(unique, 0.02))
  expect_identical(.latents_fmm_settle(far, context, -100.5,
                                       function(parameters) stop("not called")), far)
})

test_that("a start on a bound is set aside however it came there", {
  bound <- 1e-6
  unique <- rbind(c(0.3, bound, 0.4, 0.5), c(0.2, 0.3, 0.4, 0.5))
  context <- list(min_variance = bound, parameter_constraints = NULL, extra = NULL)
  on_bound <- list(parameters = bound_parameters(unique))
  expect_false(.multilpa_start_interior(on_bound, context))
  expect_false(.multilpa_start_interior(c(on_bound, list(finish = list(status = "boundary"))),
                                        context))
  # The finish put it there: set aside all the same, as the last digits can
  # decide whether EM or the finish reached the bound.
  expect_false(.multilpa_start_interior(c(on_bound, list(finish = list(status = "bound"))),
                                        context))
  inside <- list(parameters = bound_parameters(pmax(unique, 0.01)),
                 finish = list(status = "maximum"))
  expect_true(.multilpa_start_interior(inside, context))
})
