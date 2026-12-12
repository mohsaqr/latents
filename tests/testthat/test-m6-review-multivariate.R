# Regression tests of the review of mixture regression with several outcomes
# (mixture_regression(list(...)), 2026-12-12): one or more per finding.

skip_on_cran()

review_pair <- function(n = 200, seed = 1) {
  withr::with_seed(seed, {
    x <- stats::rnorm(n)
    shared <- stats::rnorm(n)
    data.frame(x = x, a = 1 + x + shared + stats::rnorm(n, sd = 0.45),
               b = -1 + 0.5 * x + shared + stats::rnorm(n, sd = 0.45))
  })
}

review_panel <- function(persons = 120, occasions = 4, seed = 2) {
  withr::with_seed(seed, {
    do.call(rbind, lapply(seq_len(persons), function(i) {
      effect <- stats::rnorm(2)
      time <- seq_len(occasions) - 1
      data.frame(id = i, tt = time,
                 a = 1 + 0.5 * time + effect[1] + stats::rnorm(occasions, sd = 0.5),
                 b = 2 - 0.3 * time + effect[2] + stats::rnorm(occasions, sd = 0.5))
    }))
  })
}

review_growth <- function(persons = 100, seed = 9) {
  withr::with_seed(seed, {
    do.call(rbind, lapply(seq_len(persons), function(i) {
      time <- 0:3
      data.frame(id = i, tt = time,
                 g = 1 + 0.5 * time + log(2 + time) + stats::rnorm(1, sd = 0.8) +
                   stats::rnorm(4, sd = 0.5),
                 y = stats::rpois(4, exp(0.5 + 0.1 * time)) *
                   stats::rbinom(4, 1, stats::plogis(1 - 0.8 * time)),
                 cn = pmax(0, -1 + 0.4 * time + stats::rnorm(4)),
                 nom = factor(sample(c("a", "b", "c"), 4, TRUE), levels = c("a", "b", "c")))
    }))
  })
}

review_estimate <- function(fit, name) coef(fit)[[name]]

# 1 ---------------------------------------------------------------------------

test_that("the fit does not depend on the units of a Gaussian outcome (finding 1)", {
  data <- review_pair()
  correlation <- function(fit) {
    subset(as.data.frame(get_results(fit, "residual")), parameter == "correlation")$estimate
  }
  one <- function(scale) {
    mixture_regression(list(a ~ x, b ~ x), transform(data, b = b * scale), n_classes = 1,
                       residual_covariance = "equal")
  }
  reference <- one(1)
  invisible(lapply(c(1e9, 1e-9), function(scale) {
    rescaled <- one(scale)
    expect_true(rescaled$converged)
    expect_equal(as.numeric(logLik(rescaled)) + nrow(data) * log(scale),
                 as.numeric(logLik(reference)), tolerance = 1e-9)
    expect_equal(correlation(rescaled), correlation(reference), tolerance = 1e-6)
    expect_equal(review_estimate(rescaled, "b.coefficient.class_1.x") / scale,
                 review_estimate(reference, "b.coefficient.class_1.x"), tolerance = 1e-6)
    expect_true(all(is.finite(diag(vcov(rescaled)))))
  }))
  # Two classes: the posteriors are those of the outcome in its first units.
  mixed <- withr::with_seed(3, {
    class <- sample(1:2, 240, TRUE)
    noise <- stats::rnorm(240)
    data.frame(a = c(-2, 2)[class] + noise + stats::rnorm(240, sd = 0.5),
               b = c(1, -1)[class] + noise + stats::rnorm(240, sd = 0.5))
  })
  two <- function(scale) {
    mixture_regression(list(a ~ 1, b ~ 1), transform(mixed, b = b * scale), n_classes = 2,
                       residual_covariance = "equal", n_starts = 2, seed = 1,
                       vcov_type = "none")
  }
  first <- two(1)
  far <- two(1e9)
  near <- two(1e-9)
  expect_equal(as.numeric(logLik(far)) + 240 * log(1e9), as.numeric(logLik(first)),
               tolerance = 1e-8)
  expect_equal(as.numeric(logLik(near)) + 240 * log(1e-9), as.numeric(logLik(first)),
               tolerance = 1e-8)
  expect_equal(far$expectation$tau, first$expectation$tau, tolerance = 1e-6)
  expect_equal(near$expectation$tau, first$expectation$tau, tolerance = 1e-6)
})

test_that("a covariance matrix that cannot be factored is a point without a density", {
  data <- review_pair(60)
  fit <- mixture_regression(list(a ~ x, b ~ x), data, n_classes = 1,
                            residual_covariance = "equal", vcov_type = "none")
  broken <- fit$params
  broken$block$sigma[[1L]] <- matrix(c(1, 2, 2, 1), 2L)
  expect_identical(.mvr_expectation(fit$spec, broken)$log_likelihood, -Inf)
})

# 2 ---------------------------------------------------------------------------

test_that("covariance parameters the design does not identify are refused (finding 2)", {
  data <- review_pair()
  apart <- data
  apart$a[1:100] <- NA
  apart$b[101:200] <- NA
  expect_error(suppressWarnings(
    mixture_regression(list(a ~ 1, b ~ 1), apart, n_classes = 1,
                       residual_covariance = "equal", missing = "omit"),
    classes = "latents_rows_dropped"), class = "latents_not_identified")
  once <- data.frame(id = seq_len(nrow(data)), a = data$a, b = data$b)
  expect_error(mixture_regression(list(a ~ 1, b ~ 1), once, n_classes = 1, id = "id",
                                  class_level = "group", random = ~ 1),
               class = "latents_not_identified")
  panel <- review_panel()
  disjoint <- panel
  disjoint$a[disjoint$id <= 60] <- NA
  disjoint$b[disjoint$id > 60] <- NA
  expect_error(suppressWarnings(
    mixture_regression(list(a ~ tt, b ~ tt), disjoint, n_classes = 1, id = "id",
                       class_level = "group", random = ~ 1,
                       random_cross_covariance = TRUE, missing = "omit"),
    classes = "latents_rows_dropped"), class = "latents_not_identified")
  # Two occasions cannot carry a random intercept, a random slope, their
  # covariance and a residual variance (four parameters, three moments).
  expect_error(mixture_regression(list(a ~ tt, b ~ tt), subset(panel, tt < 2),
                                  n_classes = 1, id = "id", class_level = "group",
                                  random = list(a = ~ tt)),
               class = "latents_not_identified")
  # The identified model of the same data is fitted, with every standard error.
  fit <- mixture_regression(list(a ~ tt, b ~ tt), panel, n_classes = 1, id = "id",
                            class_level = "group", random = ~ 1,
                            random_cross_covariance = TRUE)
  expect_true(fit$identified)
  expect_true(all(is.finite(as.data.frame(get_results(fit, "random"))$std_error)))
})

# 3 ---------------------------------------------------------------------------

test_that("more parameters than the joint table has cells is refused (finding 3)", {
  cells <- data.frame(u = rep(c(1, 1, 0, 0), c(70, 20, 20, 70)),
                      v = rep(c(1, 0, 1, 0), c(70, 20, 20, 70)))
  expect_error(mixture_regression(list(u ~ 1, v ~ 1), cells, n_classes = 2,
                                  family = "binomial", n_starts = 2, seed = 1),
               class = "latents_not_identified")
  # One class has two parameters for the three free cells.
  expect_no_error(mixture_regression(list(u ~ 1, v ~ 1), cells, n_classes = 1,
                                     family = "binomial"))
})

test_that("a model not identified at the estimate has no standard errors (finding 3)", {
  # The same table with a person per row: the table rule does not apply to
  # groups, the estimate shows it.
  cells <- data.frame(id = 1:180, u = rep(c(1, 1, 0, 0), c(70, 20, 20, 70)),
                      v = rep(c(1, 0, 1, 0), c(70, 20, 20, 70)))
  expect_warning(
    fit <- mixture_regression(list(u ~ 1, v ~ 1), cells, n_classes = 2, family = "binomial",
                              id = "id", class_level = "group", n_starts = 2, seed = 1),
    class = "latents_unidentified")
  expect_false(fit$identified)
  expect_false(as.data.frame(get_results(fit, "fit"))$identified)
  expect_true(all(is.na(as.data.frame(fit)$std_error)))
  expect_true(all(is.na(vcov(fit))))
})

test_that("a separated binary outcome is a boundary estimate (finding 3)", {
  data <- withr::with_seed(4, data.frame(
    g = c(stats::rnorm(100, -5, 0.5), stats::rnorm(100, 5, 0.5)),
    u = c(stats::rbinom(100, 1, 0.5), rep(1, 100))))
  expect_warning(
    fit <- mixture_regression(list(g ~ 1, u ~ 1), data, n_classes = 2,
                              family = c("gaussian", "binomial"), n_starts = 2, seed = 1),
    class = "latents_separation")
  expect_true(fit$boundary)
  expect_true(fit$separation)
  table <- as.data.frame(fit)
  always <- which.max(abs(subset(table, outcome == "u")$estimate))
  expect_true(is.na(subset(table, outcome == "u")$std_error[[always]]))
  expect_true(is.na(subset(table, outcome == "u")$p_value[[always]]))
  # The other coordinates keep their inference.
  expect_true(all(is.finite(subset(table, outcome == "g")$std_error)))
  expect_true(is.finite(subset(table, outcome == "u")$std_error[[3L - always]]))
})

# 4 ---------------------------------------------------------------------------

test_that("robust standard errors sum the scores within `id` (finding 4)", {
  persons <- withr::with_seed(6, {
    x <- stats::rnorm(20)
    data.frame(id = 1:20, x = x, a = 1 + x + stats::rnorm(20), b = stats::rnorm(20))
  })
  data <- persons[rep(1:20, each = 10), ]
  fit <- mixture_regression(list(a ~ x, b ~ x), data, n_classes = 1, id = "id",
                            vcov_type = "robust")
  # The cluster-robust covariance of least squares, written out: the bread
  # (X'X)^-1, the meat the outer products of the persons' summed scores, and
  # G / (G - 1).
  design <- cbind(1, data$x)
  residual <- stats::residuals(stats::lm(a ~ x, data))
  bread <- solve(crossprod(design))
  sums <- rowsum(design * residual, data$id)
  by_hand <- sqrt(diag(bread %*% crossprod(sums) %*% bread) * 20 / 19)
  table <- subset(as.data.frame(fit), outcome == "a")
  expect_equal(table$std_error, unname(by_hand), tolerance = 1e-6)
  expect_identical(fit$inference$clustered_on, "id")
  # Ten copies of a person are not ten persons.
  unclustered <- mixture_regression(list(a ~ x, b ~ x), data, n_classes = 1,
                                    vcov_type = "robust")
  expect_gt(table$std_error[[1L]], 2.5 * subset(as.data.frame(unclustered),
                                                outcome == "a")$std_error[[1L]])
  expect_error(mixture_regression(list(a ~ x, b ~ x), transform(data, id = 1),
                                  n_classes = 1, id = "id", vcov_type = "robust"),
               class = "latents_too_few_groups")
})

# 5 ---------------------------------------------------------------------------

test_that("degenerate starts do not take the finalists' places (finding 5)", {
  data <- withr::with_seed(3, data.frame(
    a = c(stats::rnorm(20, -1), stats::rnorm(20, 1.3), 7, 8),
    b = c(stats::rnorm(20, -1), stats::rnorm(20, 1.3), 7, 8)))
  fit_with <- function(n_starts) {
    mixture_regression(list(a ~ 1, b ~ 1), data, n_classes = 2, search = "random",
                       seed = 11, max_iter = 100, min_variance = 0.06,
                       n_starts = n_starts, vcov_type = "none")
  }
  alone <- fit_with(0)
  expect_warning(crowded <- fit_with(3), class = "latents_degenerate_start")
  expect_equal(as.numeric(logLik(crowded)), as.numeric(logLik(alone)), tolerance = 1e-8)
  starts <- as.data.frame(get_results(crowded, "starts"))
  expect_identical(sum(starts$degenerate), 3L)
  expect_false(starts$degenerate[starts$selected])
})

test_that("a collapsed residual covariance matrix is a degenerate start (finding 5)", {
  y <- withr::with_seed(7, c(stats::rnorm(60, -2), stats::rnorm(60, 2)))
  expect_error(suppressWarnings(
    mixture_regression(list(a ~ 1, b ~ 1), data.frame(a = y, b = y), n_classes = 2,
                       residual_covariance = "equal", n_starts = 2, seed = 1),
    classes = "latents_degenerate_start"), class = "latents_no_valid_start")
})

# 6 ---------------------------------------------------------------------------

test_that("a saddle is not reported as a converged maximum (finding 6)", {
  exact <- data.frame(a = rep(c(-2, 2), each = 20))
  exact$b <- exact$a
  # Its ascent ends in two classes without variance: reported, not converged.
  expect_warning(
    fit <- suppressWarnings(
      mixture_regression(list(a ~ 1, b ~ 1), exact, n_classes = 2, search = "random",
                         n_starts = 0, seed = 2, vcov_type = "none"),
      classes = "latents_unidentified"),
    class = "latents_unconverged")
  expect_false(fit$converged)
  expect_true(fit$saddle)
})

test_that("the search leaves a saddle along its direction of ascent (finding 6)", {
  data <- withr::with_seed(5, {
    centre <- rep(c(-2, 2), each = 40)
    data.frame(a = centre + stats::rnorm(80, sd = 0.6), b = centre + stats::rnorm(80, sd = 0.6))
  })
  fit <- mixture_regression(list(a ~ 1, b ~ 1), data, n_classes = 2, n_starts = 2, seed = 1,
                            vcov_type = "none")
  # Both classes on the one-class estimates: a stationary point that is no
  # maximum.
  saddle <- fit$params
  saddle$outcomes <- lapply(stats::setNames(nm = c("a", "b")), function(name) {
    own <- fit$params$outcomes[[name]]
    own$beta[] <- mean(data[[name]])
    own$sigma2[] <- mean((data[[name]] - mean(data[[name]]))^2)
    own
  })
  saddle$gamma[] <- 0
  at_saddle <- .mvr_expectation(fit$spec, saddle)$log_likelihood
  expect_lt(max(abs(colSums(.mvr_unit_scores(
    fit$spec, saddle, .mvr_expectation(fit$spec, saddle, TRUE))))), 1e-8)
  expect_true(.mvr_curvature(fit$spec, saddle)$suspect)
  settled <- .mvr_settle(fit$spec, saddle, TRUE, 1000L, 1e-8)
  expect_true(settled$converged)
  expect_gte(settled$escapes, 1L)
  expect_false(settled$curvature$suspect)
  expect_equal(.mvr_expectation(fit$spec, settled$params)$log_likelihood,
               as.numeric(logLik(fit)), tolerance = 1e-6)
  expect_gt(as.numeric(logLik(fit)), at_saddle + 10)
})

test_that("Newton steps stay within the bounds of the quasi-Newton finish (finding 6)", {
  data <- withr::with_seed(8, data.frame(g = stats::rnorm(150), y = stats::rpois(150, 3) + 1))
  fit <- mixture_regression(list(g ~ 1, y ~ 1), data, n_classes = 1,
                            family = c("gaussian", "zero_inflated_poisson"),
                            vcov_type = "none")
  inside <- fit$params
  inside$outcomes$y$inflation[] <- stats::plogis(-14.9)
  stepped <- .mvr_pack(fit$spec, .mvr_newton(fit$spec, inside)$params)
  expect_gte(stepped[["y.logit_inflation.class_1"]], .latents_min_inflation_logit)
  bounds <- .mvr_bounds(fit$spec, inside)
  expect_true(all(stepped >= bounds$lower & stepped <= bounds$upper))
})

# 7 ---------------------------------------------------------------------------

test_that("per-outcome arguments are matched by name, all or none (finding 7)", {
  panel <- review_panel(60)
  fit_with <- function(...) {
    mixture_regression(list(a = a ~ tt, b = b ~ tt), panel, n_classes = 1, id = "id",
                       class_level = "group", vcov_type = "none", ...)
  }
  expect_error(fit_with(random = list(b = ~ 1, ~ tt)), class = "latents_bad_argument")
  expect_error(fit_with(common = list(b = ~ tt, ~ tt)), class = "latents_bad_argument")
  expect_error(fit_with(common = list(a = ~ tt, a = ~ tt)), class = "latents_bad_argument")
  expect_error(fit_with(random = list(c = ~ 1)), class = "latents_bad_argument")
  expect_error(fit_with(family = c(typo = "gaussian")), class = "latents_bad_argument")
  expect_error(fit_with(family = c(a = "gaussian", a = "gaussian")),
               class = "latents_bad_argument")
  expect_error(fit_with(variance = c(a = "equal", "varying")), class = "latents_bad_argument")
  # A name puts the value on its outcome, whatever the order.
  named <- fit_with(random = list(b = ~ 1))
  expect_null(named$spec$outcomes$a$random)
  expect_identical(deparse1(named$spec$outcomes$b$random), "~1")
  reordered <- fit_with(random = list(b = ~ 1, a = NULL))
  expect_identical(coef(reordered), coef(named))
  counted <- mixture_regression(list(a = a ~ tt, n = round(exp(b / 2)) ~ tt), panel,
                                n_classes = 1, family = c(n = "poisson"), vcov_type = "none")
  expect_identical(vapply(counted$spec$outcomes, `[[`, character(1), "family"),
                   c(a = "gaussian", n = "poisson"))
})

# 8 ---------------------------------------------------------------------------

test_that("an outcome may be called membership or block (finding 8)", {
  data <- withr::with_seed(1, {
    class <- sample(1:2, 200, TRUE)
    shared <- stats::rnorm(200)
    data.frame(x = stats::rnorm(200), a = c(-3, 3)[class] + shared + stats::rnorm(200),
               b = shared + stats::rnorm(200))
  })
  plain <- mixture_regression(list(a ~ x, b ~ x), data, n_classes = 2,
                              residual_covariance = "equal", n_starts = 2, seed = 1)
  renamed <- transform(data, membership = a, block = b)
  fit <- mixture_regression(list(membership ~ x, block ~ x), renamed, n_classes = 2,
                            residual_covariance = "equal", n_starts = 2, seed = 1)
  expect_equal(as.numeric(logLik(fit)), as.numeric(logLik(plain)), tolerance = 1e-10)
  expect_equal(unname(coef(fit)), unname(coef(plain)), tolerance = 1e-8)
  expect_identical(anyDuplicated(names(coef(fit))), 0L)
  expect_identical(nrow(as.data.frame(get_results(fit, "membership"))), 1L)
  expect_identical(unique(as.data.frame(fit)$outcome), c("membership", "block"))
  expect_equal(as.data.frame(get_results(fit, "residual"))$estimate,
               as.data.frame(get_results(plain, "residual"))$estimate, tolerance = 1e-8)
})

# 9 ---------------------------------------------------------------------------

test_that("trajectories are the outcomes' means, whatever the family (finding 9)", {
  data <- review_growth()
  trajectory <- function(fit, name) {
    subset(as.data.frame(get_results(fit, "trajectories")), outcome == name)
  }
  time <- 0:3
  offset_fit <- mixture_regression(list(g ~ tt + offset(log(2 + tt)), y ~ tt), data,
                                   n_classes = 1, family = c("gaussian", "poisson"),
                                   id = "id", class_level = "group")
  expected <- review_estimate(offset_fit, "g.coefficient.class_1.(Intercept)") +
    review_estimate(offset_fit, "g.coefficient.class_1.tt") * time + log(2 + time)
  expect_equal(trajectory(offset_fit, "g")$response, expected, tolerance = 1e-10)
  expect_equal(trajectory(offset_fit, "g")$linear_predictor, expected, tolerance = 1e-10)

  inflated <- mixture_regression(list(g ~ tt, y ~ tt), data, n_classes = 1,
                                 family = c("gaussian", "zero_inflated_poisson"), id = "id",
                                 class_level = "group", inflation_covariates = list(y = ~ tt))
  count <- exp(review_estimate(inflated, "y.coefficient.class_1.(Intercept)") +
                 review_estimate(inflated, "y.coefficient.class_1.tt") * time)
  zero <- stats::plogis(review_estimate(inflated, "y.logit_inflation.class_1") +
                          review_estimate(inflated, "y.logit_inflation.common.tt") * time)
  expect_equal(trajectory(inflated, "y")$response, (1 - zero) * count, tolerance = 1e-10)
  expect_equal(trajectory(inflated, "y")$count_mean, count, tolerance = 1e-10)
  # The model's mean follows the data's: a falling mean, which the inflation
  # intercept alone made a rising one.
  expect_lt(max(abs(trajectory(inflated, "y")$response -
                      tapply(data$y, data$tt, mean))), 0.25)

  censored <- mixture_regression(list(g ~ tt, cn ~ tt), data, n_classes = 1,
                                 family = c("gaussian", "censored_normal"), id = "id",
                                 class_level = "group")
  latent <- review_estimate(censored, "cn.coefficient.class_1.(Intercept)") +
    review_estimate(censored, "cn.coefficient.class_1.tt") * time
  sigma <- exp(review_estimate(censored, "cn.log_sigma.class_1"))
  # E max(0, y*) for y* ~ N(latent, sigma^2).
  observed <- latent * stats::pnorm(latent / sigma) + sigma * stats::dnorm(latent / sigma)
  expect_equal(trajectory(censored, "cn")$response, observed, tolerance = 1e-8)
  expect_equal(trajectory(censored, "cn")$linear_predictor, latent, tolerance = 1e-10)

  nominal <- mixture_regression(list(g ~ tt, nom ~ tt), data, n_classes = 1,
                                family = c("gaussian", "nominal"), id = "id",
                                class_level = "group")
  rows <- trajectory(nominal, "nom")
  expect_identical(nrow(rows), 12L)
  expect_setequal(rows$category, c("a", "b", "c"))
  expect_equal(as.vector(tapply(rows$response, rows$tt, sum)), rep(1, 4), tolerance = 1e-12)
  logit_b <- review_estimate(nominal, "nom.coefficient.class_1.b:(Intercept)") +
    review_estimate(nominal, "nom.coefficient.class_1.b:tt") * time
  expect_equal(subset(rows, category == "b")$linear_predictor, logit_b, tolerance = 1e-10)
  skip_if_not_installed("ggplot2")
  built <- ggplot2::ggplot_build(plot_trajectories(nominal))
  expect_identical(nlevels(built$data[[1L]]$PANEL), 4L)
})

# 10 --------------------------------------------------------------------------

test_that("a sparse outcome is accepted and an uninformative unit left out (finding 10)", {
  sparse <- withr::with_seed(10, data.frame(g = stats::rnorm(100), y = NA_real_))
  sparse$y[[1L]] <- 3
  expect_warning(
    fit <- mixture_regression(list(g ~ 1, y ~ 1), sparse, n_classes = 1,
                              family = c("gaussian", "poisson"), missing = "omit"),
    class = "latents_rows_dropped")
  expect_equal(review_estimate(fit, "y.coefficient.class_1.(Intercept)"), log(3),
               tolerance = 1e-8)
  expect_identical(nobs(fit), 100L)
  # Too few rows for the outcome's own parameters are refused.
  sparse$x <- sparse$g
  expect_error(suppressWarnings(
    mixture_regression(list(g ~ 1, y ~ x), sparse, n_classes = 1,
                       family = c("gaussian", "poisson"), missing = "omit"),
    classes = "latents_rows_dropped"), class = "latents_bad_data")

  trials <- withr::with_seed(10, data.frame(g = stats::rnorm(100),
                                            s = stats::rbinom(100, 5, 0.4)))
  trials$f <- 5 - trials$s
  empty <- trials
  empty$g[[1L]] <- NA
  empty$s[[1L]] <- 0
  empty$f[[1L]] <- 0
  fit_with <- function(data) {
    mixture_regression(list(g ~ 1, cbind(s, f) ~ 1), data, n_classes = 1,
                       family = c("gaussian", "binomial"), missing = "omit")
  }
  expect_warning(expect_warning(without <- fit_with(empty), "zero trials",
                                class = "latents_rows_dropped"),
                 class = "latents_rows_dropped")
  reference <- fit_with(trials[-1L, ])
  expect_identical(nobs(without), 99L)
  expect_identical(nrow(as.data.frame(get_results(without, "assignments"))), 99L)
  expect_equal(as.numeric(logLik(without)), as.numeric(logLik(reference)), tolerance = 1e-10)
  expect_equal(as.data.frame(get_results(without, "fit"))$bic,
               as.data.frame(get_results(reference, "fit"))$bic, tolerance = 1e-10)
})

# 11 --------------------------------------------------------------------------

test_that("a zero-inflated class is judged by the joint posteriors (finding 11)", {
  data <- withr::with_seed(11, do.call(rbind, lapply(1:60, function(i) {
    quiet <- i <= 30
    data.frame(id = i, g = stats::rnorm(4, if (quiet) -3 else 3, 0.2),
               y = if (quiet) rep(0, 4) else stats::rpois(4, 20))
  })))
  # One positive count in the quiet class. Its person is in that class with
  # posterior one (the Gaussian outcome says so); the count outcome alone,
  # with equal class probabilities, gives the row 0.9998.
  data$y[[1L]] <- 2
  fit <- mixture_regression(list(g ~ 1, y ~ 1), data, n_classes = 2,
                            family = c("gaussian", "zero_inflated_poisson"), id = "id",
                            class_level = "group", n_starts = 2, seed = 1)
  count <- fit$spec$outcomes$y
  quiet_class <- which.min(fit$params$outcomes$y$beta[1L, ])
  joint <- colSums(fit$expectation$tau[count$unit_index, ] * (count$y > 0))
  expect_identical(joint[[quiet_class]], 1)
  alone <- colSums(.mixture_expectation(count, fit$params$outcomes$y)$tau * (count$y > 0))
  expect_lt(alone[[quiet_class]], 1)
  expect_false(fit$inference$held[[sprintf("y.coefficient.class_%d.(Intercept)",
                                           quiet_class)]])
  expect_true(is.finite(subset(as.data.frame(fit), outcome == "y")$std_error[[quiet_class]]))
  held <- .mvr_boundary(fit$spec, fit$params, coef(fit))
  names(held) <- names(coef(fit))
  expect_false(held[[sprintf("y.coefficient.class_%d.(Intercept)", quiet_class)]])
  # A class with less than one positive count under the joint posteriors is
  # held, whatever the count outcome alone would say.
  shifted <- fit$expectation$tau
  shifted[] <- 0
  shifted[, 3L - quiet_class] <- 1
  held <- .mvr_boundary(fit$spec, fit$params, coef(fit), shifted)
  names(held) <- names(coef(fit))
  expect_true(held[[sprintf("y.coefficient.class_%d.(Intercept)", quiet_class)]])
  expect_true(held[[sprintf("y.logit_inflation.class_%d", quiet_class)]])
})

test_that("a quantity without a variance is not thereby a boundary estimate (finding 11)", {
  panel <- review_panel(60)
  fit <- mixture_regression(list(a ~ tt, b ~ tt), panel, n_classes = 1, id = "id",
                            class_level = "group", random = ~ 1)
  expect_false(any(as.data.frame(get_results(fit, "residual"))$boundary))
  # The same fit with no covariance of the estimates (a singular information
  # matrix): no standard errors, and still no boundary.
  blank <- fit
  blank$inference$vcov[] <- NA_real_
  residual <- as.data.frame(get_results(blank, "residual"))
  expect_true(all(is.na(residual$std_error)))
  expect_false(any(residual$boundary))
  expect_false(any(as.data.frame(get_results(blank, "random"))$boundary))
  skip_if_not_installed("ggplot2")
  drawn <- plot_coefficients(blank)
  expect_s3_class(drawn, "ggplot")
  expect_identical(nrow(ggplot2::ggplot_build(drawn)$data[[3L]]), 4L)
  # With some intervals, the estimates without one are left out.
  partial <- fit
  first <- names(coef(fit))[[1L]]
  partial$inference$vcov[first, ] <- NA_real_
  partial$inference$vcov[, first] <- NA_real_
  expect_identical(nrow(ggplot2::ggplot_build(plot_coefficients(partial))$data[[3L]]), 3L)
})

# 12 --------------------------------------------------------------------------

test_that("options the joint model does not take are refused (finding 12)", {
  data <- review_pair(80)
  fit_with <- function(...) {
    mixture_regression(list(a ~ x, b ~ x), data, n_classes = 1, vcov_type = "none", ...)
  }
  expect_error(fit_with(acceleration = "bogus"), class = "latents_bad_argument")
  expect_error(fit_with(acceleration = "squarem"), class = "latents_bad_argument")
  expect_no_error(fit_with(acceleration = "none"))
  expect_error(fit_with(invariance = "full"), class = "latents_bad_argument")
  expect_error(fit_with(censoring = c("below", "above")), class = "latents_bad_argument")
  expect_error(fit_with(censoring = "above"), class = "latents_bad_argument")
  expect_error(fit_with(link = c(a = "probit")), class = "latents_bad_argument")
  expect_error(fit_with(thresholds = "equal"), class = "latents_bad_argument")
  expect_error(fit_with(inflation_covariates = ~ x), class = "latents_bad_argument")
  panel <- review_panel(60)
  expect_error(
    mixture_regression(list(a ~ tt, b ~ tt), panel, n_classes = 1, id = "id",
                       class_level = "group", random = list(a = ~ 1),
                       random_cross_covariance = TRUE),
    class = "latents_bad_argument")
})

test_that("`random` given once applies to the Gaussian outcomes (finding 12)", {
  data <- review_growth(60)
  fit <- mixture_regression(list(g ~ tt, y ~ tt), data, n_classes = 1,
                            family = c("gaussian", "poisson"), id = "id",
                            class_level = "group", random = ~ 1, vcov_type = "none")
  expect_identical(deparse1(fit$spec$outcomes$g$random), "~1")
  expect_null(fit$spec$outcomes$y$random)
  expect_error(
    mixture_regression(list(y ~ tt, round(exp(g / 3)) ~ tt), data, n_classes = 1,
                       family = "poisson", id = "id", class_level = "group", random = ~ 1),
    class = "latents_bad_argument")
})

# Lower ------------------------------------------------------------------------

test_that("classes of one size are numbered by their estimates, whatever the start", {
  data <- data.frame(a = rep(c(-2, 2), each = 20) + rep(c(-0.1, 0.1), 20))
  data$b <- rep(c(5, -5), each = 20) + rep(c(0.1, -0.1), 20)
  first <- vapply(1:6, function(seed) {
    fit <- mixture_regression(list(a ~ 1, b ~ 1), data, n_classes = 2, n_starts = 2,
                              seed = seed, search = "random", vcov_type = "none")
    review_estimate(fit, "a.coefficient.class_1.(Intercept)")
  }, numeric(1))
  expect_equal(first, rep(-2, 6), tolerance = 1e-8)
})

test_that("an outcome with one residual SD for the classes has one row in the table", {
  panel <- withr::with_seed(2, {
    rows <- review_panel()
    rows$a <- rows$a + ifelse(rows$id <= 50, 3, 0)
    rows
  })
  fit <- mixture_regression(list(a ~ tt, b ~ tt), panel, n_classes = 2, id = "id",
                            class_level = "group", random = ~ 1,
                            variance = c(a = "equal", b = "varying"), n_starts = 2, seed = 1)
  residual <- as.data.frame(get_results(fit, "residual"))
  expect_identical(residual$outcome, c("a", "b", "b"))
  expect_identical(residual$class, c("all", "class_1", "class_2"))
  expect_equal(residual$estimate,
               unname(exp(coef(fit)[c("log_sigma.a.all", "log_sigma.b.class_1",
                                      "log_sigma.b.class_2")])), tolerance = 1e-10)
})

test_that("units share a covariance factor only when their designs are identical", {
  data <- data.frame(id = rep(1:3, each = 2),
                     tt = c(100, 100 + 1e-12, 100 + 2e-13, 100 + 1e-12 + 2e-13, 100, 101),
                     a = c(0.1, -0.2, 0.3, 0.2, -0.4, 0.5),
                     b = c(0.3, 0.1, -0.2, 0.4, 0.2, -0.1))
  specs <- lapply(c("a", "b"), function(name) {
    spec <- .mixture_spec(stats::as.formula(paste(name, "~ 1")), data, 1L, "gaussian", "id",
                          "group", 1L, NULL, ~ 1, ~ 1, "varying", 1e-6, "error",
                          random = if (identical(name, "a")) ~ 0 + tt)
    spec$unit_index <- spec$group_index
    spec$name <- name
    spec
  })
  block <- .mtraj_block(specs, 3L, 1L, "none", "varying", FALSE, FALSE)
  expect_identical(length(block$patterns), 3L)
})

test_that("a seeded fit restores the random seed under the Box-Muller generator", {
  data <- review_pair(60)
  withr::local_preserve_seed()
  kinds <- RNGkind()
  withr::defer(do.call(RNGkind, as.list(kinds)))
  RNGkind(normal.kind = "Box-Muller")
  set.seed(183)
  invisible(stats::rnorm(1))
  before <- .Random.seed
  fit <- mixture_regression(list(a ~ x, b ~ x), data, n_classes = 2, n_starts = 1, seed = 3,
                            vcov_type = "none")
  # The seed is the caller's again and the generator is the one it chose; the
  # normal held in reserve is not kept (documented with the seed helper).
  expect_identical(.Random.seed, before)
  expect_identical(RNGkind()[[2L]], "Box-Muller")
})

# predict() ---------------------------------------------------------------------

test_that("predict() gives posteriors, classes and the outcomes' means, also for new data", {
  panel <- withr::with_seed(2, {
    rows <- review_panel(80)
    rows$a <- rows$a + ifelse(rows$id <= 35, 3, 0)
    rows$n <- stats::rpois(nrow(rows), ifelse(rows$id <= 35, 4, 1))
    rows
  })
  fit <- mixture_regression(list(a ~ tt, b ~ tt, n ~ tt), panel, n_classes = 2,
                            family = c("gaussian", "gaussian", "poisson"), id = "id",
                            class_level = "group", random = list(a = ~ 1, b = ~ 1),
                            random_cross_covariance = TRUE, n_starts = 2, seed = 1,
                            vcov_type = "none")
  posterior <- predict(fit, type = "posterior")
  expect_identical(posterior, as.data.frame(get_results(fit, "assignments")))
  expect_identical(predict(fit, type = "class")$class, posterior$class)
  # New data that are the fitted data give the fitted posteriors.
  again <- predict(fit, newdata = panel, type = "posterior")
  expect_equal(again, posterior, tolerance = 1e-10)
  # A new person's posterior is the model's, written out for the count alone.
  one <- data.frame(id = 999, tt = 0:1, n = c(6, 5))
  eta <- function(class) {
    review_estimate(fit, sprintf("n.coefficient.class_%d.(Intercept)", class)) +
      review_estimate(fit, sprintf("n.coefficient.class_%d.tt", class)) * one$tt
  }
  joint <- c(0, review_estimate(fit, "membership.class_2.(Intercept)")) +
    c(sum(stats::dpois(one$n, exp(eta(1)), log = TRUE)),
      sum(stats::dpois(one$n, exp(eta(2)), log = TRUE)))
  by_hand <- exp(joint - max(joint)) / sum(exp(joint - max(joint)))
  new <- predict(fit, newdata = one, type = "posterior")
  expect_equal(c(new$probability_class_1, new$probability_class_2), by_hand,
               tolerance = 1e-10)
  expect_identical(new$id, 999)
  # The response: the prior-weighted class means of every outcome.
  response <- predict(fit, type = "response")
  expect_identical(nrow(response), 3L * nrow(panel))
  prior <- stats::plogis(review_estimate(fit, "membership.class_2.(Intercept)"))
  counts <- subset(response, outcome == "n")
  expected <- (1 - prior) * exp(review_estimate(fit, "n.coefficient.class_1.(Intercept)") +
                                  review_estimate(fit, "n.coefficient.class_1.tt") * panel$tt) +
    prior * exp(review_estimate(fit, "n.coefficient.class_2.(Intercept)") +
                  review_estimate(fit, "n.coefficient.class_2.tt") * panel$tt)
  expect_equal(counts$fitted, expected, tolerance = 1e-10)
  by_class <- predict(fit, newdata = data.frame(id = 1, tt = 0:3), type = "class_response")
  expect_identical(nrow(by_class), 3L * 2L * 4L)
  expect_equal(subset(by_class, outcome == "a" & class == "class_1")$fitted,
               review_estimate(fit, "a.coefficient.class_1.(Intercept)") +
                 review_estimate(fit, "a.coefficient.class_1.tt") * 0:3, tolerance = 1e-10)
  expect_error(predict(fit, newdata = data.frame(tt = 0:3)), class = "latents_bad_data")
  expect_error(predict(fit, type = "nonsense"), class = "latents_bad_argument")
})

test_that("the plot method keeps its view out of the interface it documents", {
  root <- testthat::test_path("..", "..")
  skip_if_not(file.exists(file.path(root, "DESCRIPTION")), "the Rd files are not at hand")
  usage <- tools::Rd_db(dir = root)
  topic <- usage[["multivariate-outcomes.Rd"]]
  skip_if(is.null(topic), "the Rd files are not at hand")
  text <- paste(utils::capture.output(print(topic)), collapse = "\n")
  expect_false(grepl("what =", text, fixed = TRUE))
  expect_true(grepl("plot_trajectories", text, fixed = TRUE))
  expect_true(grepl("plot_coefficients", text, fixed = TRUE))
})
