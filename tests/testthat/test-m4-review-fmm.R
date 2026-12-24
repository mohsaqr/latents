# Review of fmm(categorical =, ordinal =, count =) (2026-12-12): every test
# here failed on the code it reviews (branch m4-categorical-fmm, dfef9c10).

# One factor behind `k` binary answers.
review_binary <- function(n = 200, k = 5, seed = 3, loading = 1) {
  old <- if (exists(".Random.seed", globalenv())) get(".Random.seed", globalenv())
  on.exit(if (!is.null(old)) assign(".Random.seed", old, globalenv()), add = TRUE)
  set.seed(seed)
  eta <- rnorm(n)
  frame <- as.data.frame(vapply(seq_len(k), function(item) {
    rbinom(n, 1, plogis(loading * eta - 0.2 * item + 0.5))
  }, numeric(n)))
  names(frame) <- paste0("u", seq_len(k))
  frame
}

# An integral over the factor doubled until its error estimate is below
# `accuracy`, as `.fmc_settle()` doubles it.
review_settled <- function(theta, spec, design, accuracy, max_nodes = 5121L) {
  rule <- .quadrature_rule(41L)
  at <- .fmc_at(theta, spec, design, rule, scores = FALSE)
  error <- .fmc_quadrature_error(at, theta, spec, design, rule)
  # Each doubling starts from the last placement; bounded by `max_nodes`.
  while (error > accuracy && length(rule$nodes) < max_nodes) {
    rule <- .quadrature_double(rule)
    at <- .fmc_at(theta, spec, design, rule, start = at$grid$location, scores = FALSE)
    error <- .fmc_quadrature_error(at, theta, spec, design, rule)
  }
  list(at = at, error = as.numeric(error), n_nodes = length(rule$nodes))
}

test_that("a cumulative item with an unobserved interior category keeps its thresholds in order", {
  set.seed(1)
  n <- 300
  eta <- rnorm(n)
  data <- data.frame(
    o = factor(ifelse(eta + rlogis(n) > 0, "high", "low"), levels = c("low", "mid", "high"),
               ordered = TRUE),
    a = rbinom(n, 1, plogis(eta)), b = rbinom(n, 1, plogis(eta - 0.5)),
    c = rbinom(n, 1, plogis(eta + 0.5)), d = rbinom(n, 1, plogis(1.2 * eta)))
  conditions <- list()
  fit <- withCallingHandlers(
    fmm(data, names(data), n_profiles = 1, ordinal = "o", categorical = c("a", "b", "c", "d"),
        ordinal_model = "cumulative", n_starts = 1, n_screen = 2, seed = 1),
    warning = function(condition) {
      conditions[[length(conditions) + 1L]] <<- condition
      invokeRestart("muffleWarning")
    })
  expect_true(any(vapply(conditions, inherits, logical(1), "latents_boundary")))
  cuts <- subset(get_results(fit, "thresholds"), indicator == "o")
  expect_gte(diff(cuts$threshold), 0)
  expect_lt(max(abs(cuts$threshold)), 5)
  probabilities <- get_results(fit, "ordinal")
  expect_equal(sum(probabilities$probability), 1, tolerance = 1e-8)
  expect_lt(subset(probabilities, category == "mid")$probability, 1e-6)
  expect_true(fit$boundary)
  expect_true(fit$threshold_boundary)
  # The threshold above the empty category is held on the one below it and
  # has its standard error; the other parameters have their conditional errors.
  coefficients <- get_results(fit, "coefficients")
  expect_identical(coefficients$parameter[coefficients$boundary],
                   "threshold.profile_1.o.2")
  expect_true(all(is.finite(coefficients$standard_error)))
  expect_equal(cuts$standard_error[2L], cuts$standard_error[1L], tolerance = 1e-12)
})

test_that("the working scale of ordered thresholds is a chart of the same likelihood", {
  set.seed(4)
  values <- cbind(sample(1:4, 120, TRUE), sample(1:3, 120, TRUE), rbinom(120, 1, 0.5) + 1)
  design <- .fmc_design(values)
  spec <- .fmc_spec(c("a", "b", "c"), c("ordinal", "ordinal", "binary"), c(4, 3, 2), 2,
                    loadings = "varying", ordinal_model = "cumulative")
  working <- .fmc_working(spec)
  natural <- stats::setNames(rnorm(spec$n, sd = 0.3), spec$names)
  natural[as.vector(t(spec$threshold_index[[1]]))] <- c(-1, 0.1, 0.9, -0.5, 0, 1.2)
  natural[as.vector(t(spec$threshold_index[[2]]))] <- c(-0.3, 0.4, -1, 1)
  theta <- .fmc_to_working(natural, spec)
  expect_equal(.fmc_natural(theta, working), natural, tolerance = 1e-12)
  rule <- .quadrature_rule(21)
  grid <- .fmc_place(theta, working, design, rule)
  total <- function(point) {
    sum(design$weights * .fmc_evaluate(point, working, design, grid, FALSE)$log_likelihood)
  }
  expect_equal(total(theta),
               sum(design$weights * .fmc_evaluate(natural, spec, design, grid,
                                                  FALSE)$log_likelihood), tolerance = 1e-12)
  score <- colSums(design$weights * .fmc_evaluate(theta, working, design, grid)$scores)
  numeric_score <- vapply(seq_along(theta), function(j) {
    step <- 1e-5
    up <- theta
    down <- theta
    up[j] <- up[j] + step
    down[j] <- down[j] - step
    (total(up) - total(down)) / (2 * step)
  }, numeric(1))
  expect_equal(unname(score), numeric_score, tolerance = 1e-6)
  # The item step's gradient and Hessian on the working scale, by differences.
  posterior <- .fmc_evaluate(theta, working, design, grid, FALSE)$posterior
  positions <- sort(unique(stats::na.omit(c(as.vector(working$threshold_index[[1]]),
                                            working$loading_index[, 1]))))
  objective <- function(values, order) {
    .fmc_item_objective(values, positions, theta, 1L, working, design, grid, posterior, order)
  }
  at <- objective(unname(theta[positions]), 2L)
  shifted <- function(j, step) {
    values <- unname(theta[positions])
    values[j] <- values[j] + step
    values
  }
  numeric_gradient <- vapply(seq_along(positions), function(j) {
    (objective(shifted(j, 1e-5), 0L)$value - objective(shifted(j, -1e-5), 0L)$value) / 2e-5
  }, numeric(1))
  numeric_hessian <- vapply(seq_along(positions), function(j) {
    (objective(shifted(j, 1e-5), 2L)$gradient - objective(shifted(j, -1e-5), 2L)$gradient) / 2e-5
  }, numeric(length(positions)))
  expect_equal(at$gradient, numeric_gradient, tolerance = 1e-6)
  expect_equal(unname(at$hessian), numeric_hessian, tolerance = 1e-5)
})

test_that("the Newton steps keep a factor variance at or above min_variance", {
  # Every pattern once: no spread of the factor is supported, and the
  # maximum is at the bound whatever it is.
  data <- expand.grid(a = 0:1, b = 0:1, c = 0:1)
  fit_at <- function(...) {
    quietly(fmm(data, c("a", "b", "c"), n_profiles = 1, loadings = "rasch",
                categorical = c("a", "b", "c"), n_starts = 1, seed = 1, ...))
  }
  high <- fit_at(min_variance = 2)
  expect_equal(get_results(high, "factor_covariances")$covariance, 2, tolerance = 1e-12)
  expect_true(high$variance_boundary)
  default <- fit_at()
  expect_equal(get_results(default, "factor_covariances")$covariance, 1e-4, tolerance = 1e-12)
  expect_true(default$boundary)
  expect_true(is.na(get_results(default, "factor_covariances")$standard_error))
  errors <- sqrt(diag(vcov(default)))
  expect_identical(unname(is.na(errors)), startsWith(names(errors), "log_factor_variance"))
  expect_warning(fmm(data, c("a", "b", "c"), n_profiles = 1, loadings = "rasch",
                     categorical = c("a", "b", "c"), n_starts = 1, seed = 1),
                 class = "latents_boundary")
})

test_that("the rule's error is not certified by one doubling that happens to agree", {
  # 41 and 81 nodes agree to 2e-16 here, 1.6e-4 from the integral.
  spec <- .fmc_spec("u", "binary", 2L, 1L, loadings = "equal")
  theta <- stats::setNames(c(14.02055864279863, 30), spec$names)
  design <- .fmc_design(matrix(2, 1, 1, dimnames = list(NULL, "u")))
  response <- function(f) stats::dnorm(f) * stats::plogis(30 * f - 14.02055864279863)
  exact <- stats::integrate(response, -Inf, Inf, rel.tol = 1e-13, subdivisions = 2000L)$value
  exact_mean <- stats::integrate(function(f) f * response(f), -Inf, Inf, rel.tol = 1e-13,
                                 subdivisions = 2000L)$value / exact
  rule <- .quadrature_rule(41L)
  coarse <- .fmc_at(theta, spec, design, rule, scores = FALSE)
  error <- .fmc_quadrature_error(coarse, theta, spec, design, rule)
  true_error <- abs(coarse$log_likelihood - log(exact))
  expect_gt(true_error, 1e-4)
  expect_gte(as.numeric(error), true_error)
  expect_gte(attr(error, "refinement"), 0.5 * true_error)
  settled <- review_settled(theta, spec, design, accuracy = 1e-9)
  expect_lte(settled$error, 1e-9)
  expect_equal(settled$at$log_likelihood, log(exact), tolerance = 1e-9)
  mean <- sum(settled$at$evaluation$posterior[[1]] * settled$at$grid$f[[1]])
  expect_equal(mean, exact_mean, tolerance = 1e-8)
})

test_that("response patterns are told apart by value, whatever the columns are called", {
  named <- cbind(sep = c(1, 2, 1, 2), collapse = c(1, 1, 2, 2), recycle0 = c(1, 1, 1, 2))
  design <- .fmc_design(named[c(1, 2, 3, 4, 1, 3), ])
  expect_identical(design$n_patterns, 4L)
  expect_identical(design$pattern_of_row, c(1L, 2L, 3L, 4L, 1L, 3L))
  expect_identical(design$weights, c(2, 1, 2, 1))
  large <- .fmc_design(matrix(c(1e15, 1e15 + 1, 1e15 + 2, 1e15 + 1), 4, 1))
  expect_identical(large$n_patterns, 3L)
  expect_identical(as.vector(large$values), c(1e15, 1e15 + 1, 1e15 + 2))
  expect_identical(large$weights, c(1, 2, 1))
  missing <- .fmc_design(cbind(c(1, NA, 1, NA), c(NA, 1, NA, 2)))
  expect_identical(missing$pattern_of_row, c(1L, 2L, 1L, 3L))
})

test_that("a model whose table's Jacobian is rank deficient is refused", {
  data <- review_binary(300, 3)
  items <- names(data)
  expect_error(fmm(data, items, n_profiles = 2, loadings = "rasch", intercepts = "equal",
                   categorical = items, n_starts = 1, seed = 1),
               class = "latents_not_identified")
  expect_error(fmm(data, items, n_profiles = 2, loadings = "rasch", intercepts = "equal",
                   factor_variances = "varying", categorical = items, n_starts = 1, seed = 1),
               class = "latents_not_identified")
  binary <- function(k, n_profiles, ...) {
    .fmc_spec(paste0("u", seq_len(k)), rep("binary", k), rep(2L, k), n_profiles, ...)
  }
  rank <- function(spec) .fmc_jacobian_rank(spec)
  # Three Rasch items, two profiles, equal thresholds: the table depends on
  # the factor through the total score's four probabilities (three free) and
  # on two free item contrasts.
  expect_identical(rank(binary(3, 2, loadings = "rasch", intercepts = "equal")), 5L)
  identified <- list(
    binary(3, 1, loadings = "rasch"), binary(4, 1),
    binary(5, 2), binary(5, 2, loadings = "varying"),
    binary(8, 2, loadings = "varying", factor_variances = "varying"),
    binary(8, 2, loadings = "rasch", factor_variances = "varying"),
    binary(8, 2, intercepts = "equal", factor_variances = "varying"),
    .fmc_spec(paste0("o", 1:3), rep("ordinal", 3), rep(4L, 3), 2L, ordinal_model = "cumulative"),
    .fmc_spec(paste0("o", 1:3), rep("ordinal", 3), rep(4L, 3), 2L, ordinal_model = "adjacent"))
  expect_identical(vapply(identified, rank, integer(1)),
                   vapply(identified, function(spec) spec$n, integer(1)))
  # Not judged: a count's table is not finite; a table of more than 4096 cells.
  expect_identical(rank(.fmc_spec(c("a", "b"), c("count", "binary"), c(NA, 2), 1)), NA_integer_)
  expect_identical(rank(binary(13, 2)), NA_integer_)
})

test_that("EM never returns a lower likelihood than it had, and returns the one of its parameters", {
  set.seed(6)
  n <- 60
  eta <- rnorm(n)
  data <- vapply(1:4, function(item) rbinom(n, 1, plogis(1.5 * eta - 0.3 * item + 0.6)),
                 numeric(n))
  spec <- .fmc_spec(paste0("u", 1:4), rep("binary", 4), rep(2L, 4), 2L, loadings = "varying")
  design <- .fmc_design(data + 1)
  # Loadings between 90 and 130: the next placement of the nodes undid the
  # M-step's gain (-153.55 to -154.99 at the fifth iteration).
  theta <- stats::setNames(c(0.3, rnorm(8), runif(8, 90, 130)), spec$names)
  rule <- .quadrature_rule(41L)
  em <- .fmc_em(theta, spec, design, rule, 6L, 0.05, 1e-4)
  expect_true(all(diff(em$history) >= 0))
  expect_identical(em$log_likelihood, utils::tail(em$history, 1))
  expect_length(em$history, em$iterations + 1L)
  # The returned likelihood is that of the returned parameters, at the cap
  # too (it was the one before the last M-step).
  calm <- stats::setNames(c(0.3, rep(c(-0.5, 0.5), 4), rep(1, 8)), spec$names)
  capped <- .fmc_em(calm, spec, design, rule, 2L, 1e-12, 1e-4)
  expect_identical(capped$iterations, 2L)
  again <- .fmc_at(capped$theta, spec, design, rule, start = capped$location, scores = FALSE)
  expect_equal(capped$log_likelihood, again$log_likelihood, tolerance = 1e-7)
  # No iteration: the start, evaluated.
  still <- .fmc_em(calm, spec, design, rule, 0L, 0.05, 1e-4)
  expect_identical(still$theta, calm)
  expect_true(is.finite(still$log_likelihood))
  expect_identical(still$iterations, 0L)
})

test_that("a screened start is ranked by the likelihood of the parameters it holds", {
  data <- review_binary(150, 4)
  fit <- quietly(fmm(data, names(data), n_profiles = 1, categorical = names(data),
                     n_starts = 1, n_screen = 3, screen_iter = 1, seed = 2, max_iter = 1))
  spec <- .fmc_working(fit$spec)
  context <- list(spec = spec, design = fit$design, rule = .quadrature_rule(41L),
                  em_tolerance = 0.05, min_factor_variance = 1e-4)
  set.seed(8)
  screened <- .fmc_run_start(.fmc_start(spec, fit$design), context, 1L, finish = FALSE)
  held <- .fmc_at(screened$theta, spec, fit$design, context$rule, start = screened$location,
                  scores = FALSE)
  expect_equal(screened$log_likelihood, held$log_likelihood, tolerance = 1e-7)
})

test_that("a count's density is finite arithmetic at any mean and any count", {
  far <- .fmc_density("count", "adjacent", NA_real_, matrix(800, 1, 1), 0, order = 2L)
  expect_identical(unname(unlist(far)), rep(0, 7))
  seen <- .fmc_density("count", "adjacent", 3, matrix(c(800, 0), 1, 2), 0, order = 2L)
  expect_identical(seen$log_density[1, 1], -Inf)
  expect_true(all(is.finite(unlist(seen[c("first", "second")]))))
  expect_equal(.fmc_density("count", "adjacent", 1e15, matrix(log(1e15), 1, 1), 0)$log_density[1, 1],
               stats::dpois(1e15, 1e15, log = TRUE), tolerance = 1e-12)
  expect_equal(.fmc_density("count", "adjacent", c(0, 4), matrix(-800, 2, 1), 0)$log_density[, 1],
               c(0, 4 * -800 - lgamma(5)))
  # exp(110 f) overflows at the outer nodes of a finite integral.
  spec <- .fmc_spec("c1", "count", NA_integer_, 1L, loadings = "equal")
  theta <- stats::setNames(c(0, 110), spec$names)
  design <- .fmc_design(matrix(0, 1, 1, dimnames = list(NULL, "c1")))
  exact <- stats::integrate(function(f) stats::dnorm(f) * stats::dpois(0, exp(110 * f)),
                            -Inf, Inf, rel.tol = 1e-12, subdivisions = 5000L)$value
  rule <- .quadrature_rule(41L)
  coarse <- .fmc_at(theta, spec, design, rule, scores = TRUE)
  expect_true(all(is.finite(coarse$score)))
  expect_gte(as.numeric(.fmc_quadrature_error(coarse, theta, spec, design, rule)),
             abs(coarse$log_likelihood - log(exact)))
  settled <- review_settled(theta, spec, design, accuracy = 1e-8)
  expect_lte(settled$error, 1e-8)
  expect_equal(exp(settled$at$log_likelihood), exact, tolerance = 1e-7)
})

test_that("the cumulative logit keeps its precision at close and at wide cut points", {
  close <- function(gap) {
    .fmc_density("ordinal", "cumulative", 2, matrix(0, 1, 1), c(0, gap), order = 2L)
  }
  invisible(lapply(c(1e-4, 1e-8, 1e-10), function(gap) {
    density <- close(gap)
    # P = F(0) - F(-gap); its derivatives in closed form at these cut points.
    low <- stats::plogis(-gap)
    spread <- 0.25 + stats::dlogis(-gap)
    ratio <- 1 / expm1(gap)
    curve <- exp(-gap) / expm1(-gap)^2
    expect_equal(density$log_density[1, 1], log(-expm1(-gap)) + log(0.5) +
                   stats::plogis(-gap, lower.tail = FALSE, log.p = TRUE), tolerance = 1e-13)
    expect_equal(unlist(density$first), c(0.5 - low, -0.5 - ratio, low + ratio),
                 tolerance = 1e-12)
    expect_equal(density$second[[1]][[1]][1, 1], -spread, tolerance = 1e-12)
    expect_equal(density$second[[1]][[2]][1, 1], 0.25, tolerance = 1e-12)
    expect_equal(density$second[[2]][[2]][1, 1], -0.25 - curve, tolerance = 1e-12)
    expect_equal(density$second[[2]][[3]][1, 1], curve, tolerance = 1e-12)
  }))
  # Against differences of the log density, at a gap the differences resolve.
  point <- c(0.3, -0.2, 0.4)
  value <- function(point) {
    .fmc_density("ordinal", "cumulative", 2, matrix(point[1], 1, 1), point[2:3])$log_density[1, 1]
  }
  analytic <- .fmc_density("ordinal", "cumulative", 2, matrix(point[1], 1, 1), point[2:3], 2L)
  numeric_first <- vapply(1:3, function(j) {
    step <- replace(numeric(3), j, 1e-6)
    (value(point + step) - value(point - step)) / 2e-6
  }, numeric(1))
  expect_equal(unlist(analytic$first), numeric_first, tolerance = 1e-8)
  wide <- .fmc_density("ordinal", "cumulative", 2, matrix(0, 1, 1), c(-400, 400), order = 2L)
  expect_true(all(is.finite(unlist(wide))))
  expect_equal(wide$log_density[1, 1], -2 * exp(-400), tolerance = 1e-12)
})

test_that("the Newton steps stop at the user's tol, and an unconverged fit has no Wald inference", {
  data <- review_binary()
  items <- names(data)
  # tol = 0.01 is a score of 10 here (1000 observed values): the search's
  # Newton steps have nothing to do where EM stops.
  loose <- quietly(fmm(data, items, n_profiles = 1, categorical = items, n_starts = 1,
                       n_screen = 1, seed = 1, tol = 1e-2))
  expect_identical(sum(loose$starts$newton_steps, na.rm = TRUE), 0L)
  expect_identical(loose$newton_steps, 0L)
  expect_true(loose$converged)
  tight <- quietly(fmm(data, items, n_profiles = 1, categorical = items, n_starts = 1,
                       n_screen = 1, seed = 1))
  expect_gt(sum(tight$starts$newton_steps, na.rm = TRUE), 0L)
  expect_lt(tight$max_score, loose$max_score)
  # A tolerance no score can meet: not converged, whatever the information.
  conditions <- list()
  never <- withCallingHandlers(
    fmm(data, items, n_profiles = 1, categorical = items, n_starts = 1, n_screen = 1,
        seed = 1, tol = 1e-300),
    warning = function(condition) {
      conditions[[length(conditions) + 1L]] <<- condition
      invokeRestart("muffleWarning")
    })
  expect_true(any(vapply(conditions, inherits, logical(1), "latents_unconverged")))
  expect_false(never$converged)
  expect_false(is.null(never$information))
  expect_error(vcov(never), class = "latents_no_converge")
  expect_true(all(is.na(get_results(never, "coefficients")$standard_error)))
  expect_true(all(is.na(get_results(never, "responses")$standard_error)))
})

test_that("max_iter = 0 evaluates the start and moves nothing", {
  data <- review_binary()
  items <- names(data)
  fit <- quietly(fmm(data, items, n_profiles = 2, categorical = items, n_starts = 2,
                     n_screen = 4, seed = 1, max_iter = 0))
  starts <- get_results(fit, "starts")
  expect_true(all(is.finite(starts$screen_log_likelihood)))
  expect_false(any(starts$converged))
  expect_identical(sum(starts$newton_steps, na.rm = TRUE), 0L)
  expect_identical(sum(starts$iterations, na.rm = TRUE), 0L)
  expect_identical(fit$newton_steps, 0L)
  expect_false(fit$converged)
  chosen <- subset(starts, selected)
  expect_equal(chosen$screen_log_likelihood, max(starts$screen_log_likelihood))
  expect_equal(fit$log_likelihood, chosen$screen_log_likelihood, tolerance = 1e-6)
  expect_error(vcov(fit), class = "latents_boundary_fit")
})

test_that("an indicator named twice in vars is refused", {
  data <- review_binary()
  expect_error(fmm(data, c("u1", "u1", "u2", "u3"), n_profiles = 1,
                   categorical = c("u1", "u2", "u3"), n_starts = 1, seed = 1),
               class = "latents_bad_argument")
  expect_error(fmm(data, c("u1", "u1", "u2"), n_profiles = 1), class = "latents_bad_argument")
})

test_that("the failure paths raise the package's conditions", {
  data <- review_binary()
  items <- names(data)
  expect_error(fmm(data, items, n_profiles = 1, categorical = items, n_starts = "x"),
               class = "latents_bad_argument")
  expect_error(fmm(data, items, n_profiles = 1, categorical = items, n_starts = 1,
                   tol = 1e-3, tol = 1e-9), class = "latents_bad_argument")
  local_mocked_bindings(.fmc_run_start = function(...) {
    stop(errorCondition("no density at any node", class = "latents_vanished_density"))
  })
  expect_error(fmm(data, items, n_profiles = 1, categorical = items, n_starts = 1, seed = 1),
               class = "latents_failed_starts")
})

test_that("a fit beyond the memory limit is refused with its size", {
  refusal <- tryCatch(.fmc_check_memory(1e7, 41L, 4L), error = function(condition) condition)
  expect_s3_class(refusal, "latents_memory_required")
  expect_equal(refusal$required, 8 * 1e7 * 161 * 18)
  expect_gt(refusal$required, refusal$limit)
  expect_equal(.fmc_check_memory(1e5, 41L, 4L), 8 * 1e5 * 161 * 18)
  data <- review_binary(60, 4)
  old <- options(latents.fmm_memory_limit = 1e4)
  on.exit(options(old), add = TRUE)
  expect_error(fmm(data, names(data), n_profiles = 1, categorical = names(data), seed = 1),
               class = "latents_memory_required")
})

test_that("the scores of many patterns do not depend on how they are blocked", {
  # The refinement is summed over blocks of patterns: one block and many
  # give the same error.
  data <- review_binary(400, 6)
  spec <- .fmc_spec(names(data), rep("binary", 6), rep(2L, 6), 2L, loadings = "varying")
  design <- .fmc_design(as.matrix(data) + 1)
  set.seed(5)
  theta <- stats::setNames(c(0.2, rnorm(12, sd = 0.5), runif(12, 0.5, 2.5)), spec$names)
  rule <- .quadrature_rule(21L)
  at <- .fmc_at(theta, spec, design, rule, scores = FALSE)
  whole <- .fmc_quadrature_error(at, theta, spec, design, rule)
  local_mocked_bindings(.fmc_block_cells = 2000L)
  blocked <- .fmc_quadrature_error(at, theta, spec, design, rule)
  expect_gt(as.numeric(whole), 0)
  expect_equal(attr(blocked, "refinement"), attr(whole, "refinement"), tolerance = 1e-10)
  expect_equal(attr(blocked, "spacing"), attr(whole, "spacing"), tolerance = 1e-12)
})

test_that("the loading plot gives every one of seven profiles a point", {
  skip_if_not_installed("ggplot2")
  set.seed(4)
  data <- data.frame(c1 = rpois(200, 2), c2 = rpois(200, 3), c3 = rpois(200, 1))
  fit <- quietly(fmm(data, names(data), n_profiles = 7, loadings = "varying",
                     count = names(data), n_starts = 1, n_screen = 1, seed = 1, max_iter = 0))
  points <- ggplot2::layer_data(plot(fit), 3L)
  expect_identical(nrow(points), 21L)
  expect_false(anyNA(points$shape))
  expect_identical(nrow(unique(points[c("colour", "shape")])), 7L)
  expect_true(all(points$colour %in% .gg_class_palette))
})
