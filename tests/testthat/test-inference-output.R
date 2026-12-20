# Identification, unit log likelihoods, influence, and the jackknife and
# expected-information standard errors of plain lpa() and lca() fits
# (ledger INF-12, OUT-04, EST-11; designs and tolerances in
# equivalence/inference-output/README.md).

io_binary_data <- function(seed, n, shares, probabilities) {
  set.seed(seed)
  class <- sample(length(shares), n, replace = TRUE, prob = shares)
  data <- as.data.frame(lapply(seq_len(ncol(probabilities)), function(item) {
    factor(stats::rbinom(n, 1L, probabilities[class, item]), levels = c(0, 1))
  }))
  names(data) <- paste0("y", seq_len(ncol(probabilities)))
  data
}

io_profile_data <- function(seed, n_each, shift) {
  set.seed(seed)
  data.frame(a = c(stats::rnorm(n_each), stats::rnorm(n_each, shift)),
             b = c(stats::rnorm(n_each), stats::rnorm(n_each, shift)))
}

io_d1 <- function() {
  data <- io_binary_data(101, 300, c(0.6, 0.4),
                         rbind(c(0.9, 0.8, 0.85, 0.7), c(0.2, 0.3, 0.15, 0.25)))
  list(data = data, fit = lca(data, names(data), n_classes = 2, n_starts = 3, seed = 1,
                              tol = 1e-12))
}

io_d3 <- function() {
  data <- io_profile_data(103, 60, 3)
  list(data = data, fit = lpa(data, c("a", "b"), n_profiles = 2, n_starts = 3, seed = 1,
                              tol = 1e-12))
}

# The mixture density of every row, coded here from the fitted tables.
io_hand_lca <- function(shares, responses, data) {
  codes <- vapply(data, as.integer, integer(nrow(data)))
  per_class <- vapply(seq_along(shares), function(class) {
    cells <- vapply(seq_along(responses), function(item) {
      responses[[item]][class, codes[, item]]
    }, numeric(nrow(codes)))
    shares[[class]] * apply(cells, 1L, prod)
  }, numeric(nrow(codes)))
  log(rowSums(per_class))
}

io_hand_lpa <- function(shares, means, variances, data) {
  per_class <- vapply(seq_along(shares), function(class) {
    shares[[class]] * stats::dnorm(data$a, means[class, 1L], sqrt(variances[class, 1L])) *
      stats::dnorm(data$b, means[class, 2L], sqrt(variances[class, 2L]))
  }, numeric(nrow(data)))
  log(rowSums(per_class))
}

test_that("Goodman's 3-class, 4-binary-item model is flagged and identified models are not", {
  d2 <- io_binary_data(102, 400, c(0.4, 0.3, 0.3),
                       rbind(c(0.9, 0.8, 0.85, 0.7), c(0.2, 0.3, 0.15, 0.25),
                             c(0.8, 0.2, 0.7, 0.3)))
  # The estimate of an unidentified model may sit on a boundary, which the
  # check reports and the fit warns about.
  unidentified <- lca(d2, names(d2), n_classes = 3, n_starts = 3, seed = 1)
  flagged <- get_results(unidentified, "identification", n_points = 4, seed = 7)
  random <- subset(flagged, point != "estimate")
  expect_identical(nrow(flagged), 5L)
  expect_true(all(flagged$n_parameters == 14L))
  expect_true(all(random$rank == 13L))
  expect_true(all(random$deficiency == 1L))
  expect_false(any(flagged$identified))
  expect_true(all(subset(flagged, point == "estimate")$rank <= 13L))
  expect_true(all(nzchar(random$null_parameters)))
  expect_true(all(random$singular_1 < 1e-8 * random$singular_max))
  expect_true(all(random$singular_2 > 1e-6 * random$singular_max))

  d1 <- io_d1()
  identified <- get_results(d1$fit, "identification", n_points = 4, seed = 7)
  expect_true(all(identified$identified))
  expect_true(all(identified$rank == 9L & identified$n_parameters == 9L))
  expect_true(all(identified$null_parameters == ""))
  # Same seed, same random points.
  expect_identical(identified, get_results(d1$fit, "identification", n_points = 4, seed = 7))

  d3 <- io_d3()
  profile <- get_results(d3$fit, "identification", n_points = 4, seed = 7)
  expect_true(all(profile$identified))
  expect_true(all(profile$rank == profile$n_parameters))
})

test_that("the pattern probabilities and their scores match a hand computation", {
  d1 <- io_d1()
  fit <- d1$fit
  model <- .io_model(fit)
  cells <- .io_pattern_scores(model, model$theta)
  patterns <- as.data.frame(lapply(as.data.frame(unclass(.io_patterns(model))),
                                   function(code) factor(code - 1L, levels = c(0, 1))))
  # The hand values carry the category labels as names; the values are compared.
  hand <- unname(exp(io_hand_lca(as.numeric(fit$profile_probabilities),
                                 fit$response_probabilities, patterns)))
  expect_equal(cells$probability, hand, tolerance = 1e-10)
  expect_equal(sum(cells$probability), 1, tolerance = 1e-12)
  # Scores of a probability table sum to zero under the table itself.
  expect_equal(max(abs(colSums(cells$scores * cells$probability))), 0, tolerance = 1e-10)
  step <- 1e-5
  numeric_scores <- vapply(seq_along(model$theta), function(coordinate) {
    up <- down <- model$theta
    up[coordinate] <- up[coordinate] + step
    down[coordinate] <- down[coordinate] - step
    (log(.io_pattern_scores(model, up)$probability) -
       log(.io_pattern_scores(model, down)$probability)) / (2 * step)
  }, numeric(nrow(cells$scores)))
  expect_lt(max(abs(unname(cells$scores) - numeric_scores)), 1e-6)
})

test_that("unit log likelihoods are the hand mixture density and sum to logLik()", {
  d1 <- io_d1()
  units <- get_results(d1$fit, "unit_log_likelihood")
  expect_identical(names(units), c("unit", "log_likelihood"))
  expect_identical(units$unit, seq_len(300L))
  expect_equal(sum(units$log_likelihood), as.numeric(logLik(d1$fit)), tolerance = 1e-8)
  expect_lt(max(abs(units$log_likelihood - io_hand_lca(
    as.numeric(d1$fit$profile_probabilities), d1$fit$response_probabilities, d1$data))), 1e-8)
  # Units with the same responses contribute the same.
  spread <- tapply(units$log_likelihood, interaction(d1$data, drop = TRUE),
                   function(values) diff(range(values)))
  expect_lt(max(spread), 1e-12)

  d3 <- io_d3()
  profile_units <- get_results(d3$fit, "unit_log_likelihood")
  expect_equal(sum(profile_units$log_likelihood), as.numeric(logLik(d3$fit)),
               tolerance = 1e-8)
  expect_lt(max(abs(profile_units$log_likelihood - io_hand_lpa(
    as.numeric(d3$fit$profile_probabilities), d3$fit$means, d3$fit$variances, d3$data))),
    1e-8)
})

test_that("one-step influence is close to exact leave-one-out influence", {
  close <- function(fit) {
    one_step <- get_results(fit, "influence")
    exact <- get_results(fit, "influence", method = "exact")
    expect_identical(one_step$method[[1L]], "one_step")
    expect_identical(exact$method[[1L]], "exact")
    expect_true(all(exact$likelihood_displacement > -1e-9))
    expect_true(all(one_step$cooks_distance >= 0))
    expect_true(all(abs(one_step$cooks_distance - exact$cooks_distance) <=
                      0.02 + 0.25 * exact$cooks_distance))
    expect_true(all(abs(one_step$likelihood_displacement - exact$likelihood_displacement) <=
                      0.02 + 0.25 * exact$likelihood_displacement))
    expect_gte(stats::cor(one_step$cooks_distance, exact$cooks_distance,
                          method = "spearman"), 0.95)
    expect_equal(sum(one_step$log_likelihood), as.numeric(logLik(fit)), tolerance = 1e-8)
    exact
  }
  d1 <- io_d1()
  exact_lca <- close(d1$fit)
  # The same responses, the same influence.
  spread <- tapply(exact_lca$cooks_distance, interaction(d1$data, drop = TRUE),
                   function(values) diff(range(values)))
  expect_lt(max(spread), 1e-8)
  d3 <- io_d3()
  exact_lpa <- close(d3$fit)

  # Exact displacement against refits by lpa() on the data without the unit.
  fit <- d3$fit
  hand_likelihood <- function(model) {
    sum(io_hand_lpa(as.numeric(model$profile_probabilities), model$means, model$variances,
                    d3$data))
  }
  units <- c(1L, 60L, 117L)
  hand <- vapply(units, function(unit) {
    deleted <- lpa(d3$data[-unit, ], c("a", "b"), n_profiles = 2,
                   start = starting_values(fit), n_starts = 1, tol = 1e-13,
                   max_iter = 5000)
    2 * (hand_likelihood(fit) - hand_likelihood(deleted))
  }, numeric(1))
  expect_lt(max(abs(hand - exact_lpa$likelihood_displacement[units])), 1e-5)
})

test_that("jackknife standard errors match a hand delete-one loop", {
  data <- io_profile_data(104, 20, 4)
  fit <- lpa(data, c("a", "b"), n_profiles = 2, n_starts = 3, seed = 1, tol = 1e-13)
  jackknife <- parameter_inference(fit, method = "jackknife")
  wald <- parameter_inference(fit)
  expect_identical(names(jackknife), names(wald))
  expect_identical(jackknife$estimate, wald$estimate)
  expect_identical(attr(jackknife, "method"), "jackknife")
  free <- .multilpa_free_index(fit, "natural")
  deleted <- t(vapply(seq_len(nrow(data)), function(unit) {
    refit <- lpa(data[-unit, ], c("a", "b"), n_profiles = 2,
                 start = starting_values(fit), n_starts = 1, tol = 1e-13, max_iter = 5000)
    unname(.multilpa_coefficients(refit, "natural")[free])
  }, numeric(length(free))))
  n <- nrow(data)
  hand <- sqrt((n - 1) / n * colSums(sweep(deleted, 2L, colMeans(deleted), "-")^2))
  expect_lt(max(abs(jackknife$standard_error - hand)), 1e-6)
  # A row the Wald table reports without sampling variation (a quantity that
  # is constant in a single-level fit) has none under the jackknife either;
  # every other row has a positive error.
  expect_identical(jackknife$standard_error > 1e-12, wald$standard_error > 1e-12)
  expect_gte(sum(jackknife$standard_error > 1e-12), 10L)
})

test_that("expected-information errors of a latent class fit match a hand computation", {
  d1 <- io_d1()
  fit <- d1$fit
  expected <- parameter_inference(fit, vcov_type = "expected")
  observed <- parameter_inference(fit)
  expect_identical(attr(expected, "vcov_type"), "expected")
  expect_identical(expected$estimate, observed$estimate)
  # By hand on the natural scale: share of class 1 and P(y = 1 | class) of
  # every item, the pattern probabilities differentiated numerically.
  patterns <- as.matrix(expand.grid(rep(list(0:1), 4L)))
  cell <- function(eta) {
    shares <- c(eta[[1L]], 1 - eta[[1L]])
    one <- matrix(eta[-1L], 2L, 4L)
    vapply(seq_len(nrow(patterns)), function(row) {
      sum(shares * apply(one, 1L, function(p) prod(ifelse(patterns[row, ] == 1, p, 1 - p))))
    }, numeric(1))
  }
  eta <- c(fit$profile_probabilities[[1L]],
           vapply(fit$response_probabilities, function(block) block[, 2L], numeric(2)))
  step <- 1e-6
  jacobian <- vapply(seq_along(eta), function(coordinate) {
    up <- down <- eta
    up[coordinate] <- up[coordinate] + step
    down[coordinate] <- down[coordinate] - step
    (cell(up) - cell(down)) / (2 * step)
  }, numeric(nrow(patterns)))
  information <- 300 * crossprod(jacobian / sqrt(cell(eta)))
  hand <- sqrt(diag(solve(information)))
  # Each free quantity appears twice in the table: a probability and its
  # complement share a standard error. A row the Wald table reports without
  # sampling variation (constant in a single-level fit) is left out of both.
  estimated <- observed$standard_error > 1e-12
  expect_identical(expected$standard_error > 1e-12, estimated)
  expect_identical(sum(estimated), 18L)
  expect_lt(max(abs(sort(expected$standard_error[estimated]) - sort(rep(hand, each = 2L)))),
            1e-5)
  ratio <- expected$standard_error[estimated] / observed$standard_error[estimated]
  expect_true(all(ratio > 0.5 & ratio < 2))
})

test_that("the new outputs are off by default and refused for other fits", {
  d1 <- io_d1()
  tables <- names(get_results(d1$fit, "all"))
  expect_false(any(c("identification", "unit_log_likelihood", "influence") %in% tables))
  expect_identical(parameter_inference(d1$fit),
                   parameter_inference(d1$fit, vcov_type = "observed", method = "wald"))

  two_level <- multilpa(course_engagement, c("browse", "lectures"), id = "student",
                        n_profiles = 2, n_group_classes = 2, n_starts = 2, seed = 1)
  expect_error(get_results(two_level, "identification"), class = "latents_bad_argument")
  expect_error(get_results(two_level, "unit_log_likelihood"), class = "latents_bad_argument")
  expect_error(get_results(two_level, "influence"), class = "latents_bad_argument")
  expect_error(parameter_inference(two_level, method = "jackknife"),
               class = "latents_bad_argument")
  expect_error(parameter_inference(two_level, vcov_type = "expected"),
               class = "latents_bad_argument")

  d3 <- io_d3()
  expect_error(parameter_inference(d3$fit, vcov_type = "expected"),
               class = "latents_unsupported_inference")
  expect_error(get_results(d3$fit, "influence", method = "refit"),
               class = "latents_bad_argument")
  expect_error(get_results(d3$fit, "identification", n_points = -1),
               class = "latents_bad_argument")
  expect_error(get_results(d3$fit, "identification", tol = 2),
               class = "latents_bad_argument")
  expect_error(get_results(d3$fit, "unit_log_likelihood", method = "exact"),
               class = "latents_bad_argument")
})

test_that("a deleted unit the chord iteration does not settle for is solved by Newton steps", {
  skip_on_cran()
  # Three equal-variance profiles of iris: deleting one flower between two
  # profiles moves the estimate further than the held information allows.
  data <- stats::setNames(datasets::iris[1:4], c("sl", "sw", "pl", "pw"))
  fit <- lpa(data, names(data), n_profiles = 3, model = "EEI", n_starts = 20, seed = 1, tol = 1e-12)
  model <- .io_settled(fit, NULL, "test")
  chord <- lapply(seq_len(model$n), function(unit) {
    tryCatch(.io_solve_scores(
      function(theta) colSums(model$scores(theta)[-unit, , drop = FALSE]), model$theta, model$inverse),
      error = function(condition) list(converged = FALSE))
  })
  unsettled <- which(!vapply(chord, `[[`, logical(1), "converged"))
  expect_gte(length(unsettled), 1L)
  deleted <- .io_leave_one_out(model)
  expect_true(all(attr(deleted, "converged")))
  free <- .multilpa_free_index(fit, "natural")
  units <- c(unsettled[[1L]], 1L)
  invisible(lapply(units, function(unit) {
    refit <- lpa(data[-unit, ], names(data), n_profiles = 3, model = "EEI",
                 start = starting_values(fit), n_starts = 1, tol = 1e-13, max_iter = 20000)
    expect_lt(max(abs(model$natural(deleted[unit, ]) -
                        unname(.multilpa_coefficients(refit, "natural")[free]))), 1e-5)
  }))
  # No warning: every leave-one-out estimate settled.
  expect_no_warning(parameter_inference(fit, method = "jackknife"))
})

test_that("the Newton solver agrees with the chord iteration where both settle", {
  d3 <- io_d3()
  model <- .io_settled(d3$fit, NULL, "test")
  unit <- 5L
  gradient <- function(theta) colSums(model$scores(theta)[-unit, , drop = FALSE])
  chord <- .io_solve_scores(gradient, model$theta, model$inverse)
  newton <- .io_solve_newton(gradient,
                             function(theta) sum(model$unit_log_likelihood(theta)[-unit]),
                             model$theta)
  expect_true(chord$converged)
  expect_true(newton$converged)
  expect_lt(max(abs(chord$theta - newton$theta)), 1e-7)
  # The deleted estimate is a maximum of the deleted likelihood: zero score.
  expect_lt(max(abs(gradient(newton$theta))), 1e-6)
})

test_that("a Newton run without a usable step is returned unsettled and reported", {
  run <- .io_solve_newton(function(theta) c(NaN, NaN), function(theta) -sum(theta^2), c(1, 1))
  expect_false(run$converged)
  expect_identical(run$iterations, 0L)
  estimates <- structure(matrix(0, 2L, 1L), converged = c(TRUE, FALSE))
  expect_warning(.io_warn_unsettled(estimates, "test"), class = "latents_unconverged")
})
