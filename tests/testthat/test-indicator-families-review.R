# Regression tests for the review of the censored, zero-inflated and
# cumulative ordinal indicator families (2026-12-11). Each test failed on the
# code before its fix.

skip_on_cran()

review_transitions <- function(seed = 11, n = 200) {
  set.seed(seed)
  state <- cbind(rbinom(n, 1, 0.5) + 1, 0)
  state[, 2L] <- ifelse(runif(n) < 0.8, state[, 1L], 3L - state[, 1L])
  data.frame(id = rep(seq_len(n), each = 2), time = rep(1:2, n),
             profile = as.vector(t(state)))
}

# The classes of the warnings an expression raises (muffled), messages muffled.
warning_classes <- function(expr) {
  raised <- character()
  withCallingHandlers(expr, warning = function(w) {
    raised <<- c(raised, class(w))
    invokeRestart("muffleWarning")
  }, message = function(m) invokeRestart("muffleMessage"))
  raised
}

tobit_log_likelihood <- function(y, mean, variance, lower) {
  sum(ifelse(y <= lower, pnorm((lower - mean) / sqrt(variance), log.p = TRUE),
             dnorm(y, mean, sqrt(variance), log = TRUE)))
}

test_that("the censored update is equivariant under a shift of the data", {
  # Finding 1: in raw coordinates a far-off origin left the Newton step
  # stuck at its start (variance 12.67 against the optimum's 14.18).
  solve_at <- function(shift) {
    y <- c(0, 1, 2, 3, 7, 9) + shift
    solved <- .latents_censored_maximize(y, c(lower = shift, upper = Inf),
                                         matrix(1, 6, 1), mean(y), var(y),
                                         floor = 1e-8 * var(y))
    c(mean = solved$means - shift, variance = solved$variances)
  }
  near <- solve_at(0)
  far <- solve_at(1e8)
  expect_equal(far, near, tolerance = 1e-6)
  expect_equal(near[["variance"]], 14.184223, tolerance = 1e-6)
  y <- c(0, 1, 2, 3, 7, 9)
  optimum <- optim(c(3, 1), function(p) tobit_log_likelihood(y, p[1], exp(p[2]), 0),
                   control = list(fnscale = -1, reltol = 1e-14))
  expect_equal(tobit_log_likelihood(y, far[["mean"]], far[["variance"]], 0),
               optimum$value, tolerance = 1e-8)
  scaled <- solve_at(0)
  rescaled <- {
    y <- c(0, 1, 2, 3, 7, 9) * 1e-6
    solved <- .latents_censored_maximize(y, c(lower = 0, upper = Inf), matrix(1, 6, 1),
                                         mean(y), var(y), floor = 1e-8 * var(y))
    c(mean = solved$means * 1e6, variance = solved$variances * 1e12)
  }
  expect_equal(rescaled, scaled, tolerance = 1e-6)
})

test_that("the transition finish keeps cumulative thresholds ordered", {
  # Finding 2: with an empty middle category the raw search reversed the
  # thresholds (39.9, -29.1), where the category probabilities summed to 2.
  long <- review_transitions()
  long$x <- rnorm(nrow(long), c(0, 1.5)[long$profile])
  long$o <- factor(ifelse(runif(nrow(long)) < c(0.3, 0.7)[long$profile], "high", "low"),
                   levels = c("low", "middle", "high"))
  fit <- quietly(lta(long, c("x", "o"), "id", 2, "time", ordinal = "o",
                     ordinal_model = "cumulative", n_starts = 2, seed = 1),
                 c(.multilpa_expected_warnings, "latents_unused_category"))
  thresholds <- fit$measurement[[1L]]$ordinal_intercepts$o
  expect_true(all(diff(thresholds) >= 0))
  probabilities <- exp(.latents_cumulative_log_probabilities(
    thresholds, fit$measurement[[1L]]$ordinal_locations[, "o"]))
  expect_equal(rowSums(probabilities), c(1, 1), tolerance = 1e-12)
  # Without the empty category the model is the same binary logit model.
  dropped <- quietly(lta(transform(long, o = droplevels(o)), c("x", "o"), "id", 2,
                         "time", ordinal = "o", ordinal_model = "cumulative",
                         n_starts = 2, seed = 1))
  expect_equal(as.numeric(logLik(fit)), as.numeric(logLik(dropped)), tolerance = 1e-6)
})

test_that("the ordered-threshold chart round-trips and carries the gradient", {
  groups <- list(c(2L, 3L, 4L))
  chart <- .lta_ordered_chart(groups)
  theta <- c(0.3, -1, 0.5, 2.25, 7)
  point <- chart$to_search(theta)
  expect_equal(chart$to_pack(point), theta, tolerance = 1e-14)
  objective <- function(v) sum(sin(chart$to_pack(v)) * seq_along(v))
  packed_gradient <- cos(theta) * seq_along(theta)
  numeric_gradient <- vapply(seq_along(point), function(i) {
    step <- replace(numeric(length(point)), i, 1e-6)
    (objective(point + step) - objective(point - step)) / 2e-6
  }, numeric(1))
  expect_equal(chart$gradient(packed_gradient, point), numeric_gradient, tolerance = 1e-7)
})

test_that("a zero-inflation probability at its floor leaves it in one update", {
  # Finding 3: from the floor the EM share of structural zeros crept up by
  # 9% a step, gaining 1.3e-8 -- below the 5e-8 stopping threshold -- while
  # the block's maximum lay 0.095 higher.
  y <- c(0, 0, 0, 1, 2)
  weight <- matrix(1, 5, 1)
  extra <- list(count_model = "zero_inflated_poisson")
  objective <- function(at) {
    sum(weight * .latents_count_log_density(y, extra, at$means, NULL, at$inflation))
  }
  start <- list(means = 0.6, inflation = plogis(.latents_min_inflation_logit))
  one <- .latents_zero_inflated_maximize(y, weight, extra, 0.6, NULL, start$inflation)
  expect_gt(objective(one) - objective(start), 1e-2)
  # Iterated, the update reaches the block's maximum.
  many <- .latents_zero_inflated_maximize(y, weight, extra, 0.6, NULL, start$inflation,
                                          max_inner = 2000L)
  optimum <- optim(c(0, 0), function(p) {
    -objective(list(means = exp(p[1]), inflation = plogis(p[2])))
  }, control = list(reltol = 1e-14))
  expect_equal(objective(many), -optimum$value, tolerance = 1e-8)
  expect_equal(c(many$means, many$inflation), c(exp(optimum$par[1]), plogis(optimum$par[2])),
               tolerance = 1e-4)
  # With the count part held, the update is the exact maximum in pi.
  held <- function(p) objective(list(means = 0.6, inflation = p))
  exact <- optimize(held, c(0, 1), maximum = TRUE, tol = 1e-12)$maximum
  f0 <- dpois(0, 0.6)
  expect_equal(1 - 2 / (5 * (1 - f0)), exact, tolerance = 1e-6)
})

test_that("a zero-inflation probability whose maximum is at zero stays on its floor", {
  y <- c(0, 1, 2, 3, 4, 2, 1)
  weight <- matrix(1, 7, 1)
  one <- .latents_zero_inflated_maximize(y, weight, list(count_model = "zero_inflated_poisson"),
                                         13 / 7, NULL, 0.2)
  expect_equal(one$inflation, plogis(.latents_min_inflation_logit))
})

test_that("occasion-specific censored measurement takes an occasion with one observed value", {
  # Finding 8: the occasion's M-step recomputed the variance floor from its
  # own rows, var() of one value is NA, and every start failed.
  long <- review_transitions()
  long$x <- rnorm(nrow(long), c(0, 1.5)[long$profile])
  long$y <- pmax(rnorm(nrow(long), c(0, 1.5)[long$profile]), 0)
  long$y[long$time == 2][-1] <- NA
  fit <- quietly(lta(long, c("x", "y"), "id", 2, "time", censored = "y",
                     measurement = "occasion", missing = "fiml", n_starts = 2, seed = 1))
  expect_s3_class(fit, "multilpa_lta")
  expect_identical(nrow(get_results(fit, "censored")), 4L)
  extra <- .latents_extra_rows(fit$extra_data, which(long$time == 2))
  expect_equal(.latents_censored_floor(extra), .latents_censored_floor(fit$extra_data))
})

test_that("the transition finish keeps EM's inflation cap and censored variance floor", {
  # Finding 4: L-BFGS-B took the inflation logit of a profile of zeros to
  # 29.3 (cap 15), and the censored variance of a profile of one repeated
  # value below its floor, where the density overflowed and every start
  # failed.
  long <- review_transitions()
  long$x <- rnorm(nrow(long), c(0, 3)[long$profile])
  long$k <- ifelse(long$profile == 1, 0, rpois(nrow(long), 3))
  long$y <- ifelse(long$profile == 1, pmax(rnorm(nrow(long)), 0), 2.5)
  inflated <- quietly(lta(long, c("x", "k"), "id", 2, "time", count = "k",
                          count_model = "zero_inflated_poisson", n_starts = 2, seed = 1))
  logits <- qlogis(inflated$measurement[[1L]]$count_inflation)
  expect_true(all(logits <= -.latents_min_inflation_logit + 1e-8))
  expect_error(parameter_inference(inflated), class = "latents_boundary_fit")
  censored <- quietly(lta(long, c("x", "y"), "id", 2, "time", censored = "y",
                          n_starts = 2, seed = 1),
                      c(.multilpa_expected_warnings, "latents_boundary"))
  floor <- .latents_censored_floor(censored$extra_data)
  expect_true(all(censored$measurement[[1L]]$censored_variances >= floor * (1 - 1e-8)))
  expect_true(censored$boundary)
  expect_error(parameter_inference(censored), class = "latents_boundary_fit")
})

test_that("a profile fit flags a censored variance at its floor", {
  set.seed(3)
  n <- 300
  profile <- rbinom(n, 1, 0.5) + 1
  rows <- data.frame(x = rnorm(n, c(0, 3)[profile]),
                     y = ifelse(profile == 1, pmax(rnorm(n), 0), 2.5))
  raised <- warning_classes(fit <- lpa(rows, c("x", "y"), 2, censored = "y", seed = 1,
                                        n_starts = 2))
  expect_true("latents_boundary" %in% raised)
  expect_true(fit$boundary)
  expect_error(parameter_inference(fit), class = "latents_boundary_fit")
  expect_true(.latents_inflation_at_cap(c(0.2, stats::plogis(15))))
  expect_false(.latents_inflation_at_cap(c(0.2, 0.999)))
})

test_that("an unobserved ordinal category refuses Wald inference under either model", {
  # Finding 5: the cumulative transition model with an empty middle level
  # gave finite standard errors although preparation warned they would be
  # refused; profile fits failed on a singular information instead of the
  # boundary refusal.
  long <- review_transitions()
  long$x <- rnorm(nrow(long), c(0, 1.5)[long$profile])
  long$o <- factor(ifelse(runif(nrow(long)) < c(0.3, 0.7)[long$profile], "high", "low"),
                   levels = c("low", "middle", "high"))
  expected <- c(.multilpa_expected_warnings, "latents_unused_category")
  transition <- quietly(lta(long, c("x", "o"), "id", 2, "time", ordinal = "o",
                            ordinal_model = "cumulative", n_starts = 2, seed = 1),
                        expected)
  expect_identical(transition$extra_data$ordinal_unobserved, "o")
  expect_error(parameter_inference(transition), class = "latents_boundary_fit")
  rows <- subset(long, time == 1)
  invisible(lapply(c("adjacent", "cumulative"), function(model) {
    fit <- quietly(lpa(rows, c("x", "o"), 2, ordinal = "o", ordinal_model = model,
                       n_starts = 2, seed = 1), expected)
    expect_error(parameter_inference(fit), class = "latents_boundary_fit")
  }))
  # Observed categories leave the field unset.
  kept <- quietly(lpa(transform(rows, o = droplevels(o)), c("x", "o"), 2, ordinal = "o",
                      ordinal_model = "cumulative", n_starts = 2, seed = 1))
  expect_null(kept$extra_data$ordinal_unobserved)
})

test_that("a profile whose censored values all sit at a bound is a boundary fit", {
  # Finding 6: the profile's mean ran off to -125 and the fit was not
  # flagged; inference failed on a singular information.
  set.seed(6)
  n <- 300
  profile <- rbinom(n, 1, 0.5) + 1
  rows <- data.frame(x = rnorm(n, c(0, 4)[profile]),
                     y = ifelse(profile == 1, pmax(rnorm(n, 1), 0), 0))
  raised <- warning_classes(fit <- lpa(rows, c("x", "y"), 2, censored = "y", seed = 1,
                                        n_starts = 2))
  expect_true("latents_boundary" %in% raised)
  expect_true(fit$boundary)
  expect_error(parameter_inference(fit), class = "latents_boundary_fit")
  # A fit with profile covariates applies the same rule.
  rows$z <- rnorm(n)
  raised <- warning_classes(covariate <- lpa(rows, c("x", "y"), 2, censored = "y",
                                              profile_covariates = "z", seed = 1,
                                              n_starts = 2))
  expect_true("latents_boundary" %in% raised)
  expect_true(covariate$boundary)
  # The rule itself: per profile, the posterior weight inside the bounds.
  extra <- list(censored = matrix(c(0, 0, 0, 1, 2, 3), dimnames = list(NULL, "y")),
                censored_bounds = matrix(c(0, Inf), 2, dimnames = list(c("lower", "upper"), "y")))
  split <- cbind(c(1, 1, 1, 0, 0, 0), c(0, 0, 0, 1, 1, 1))
  expect_true(.latents_censored_unsupported(extra, split))
  expect_false(.latents_censored_unsupported(extra, matrix(0.5, 6, 2)))
  extra$censored_bounds["upper", "y"] <- 3
  expect_true(.latents_censored_unsupported(extra, cbind(c(0, 0, 0, 0.4, 0.4, 1), 1)))
})

test_that("a categorical and censored latent class model is not called unidentified", {
  # Finding 7: the table count ignored the censored indicator and warned of
  # -6 degrees of freedom.
  set.seed(7)
  n <- 400
  profile <- rbinom(n, 1, 0.5) + 1
  rows <- data.frame(u = factor(rbinom(n, 1, c(0.2, 0.8)[profile])),
                     y = pmax(rnorm(n, c(0, 1.5)[profile]), 0))
  raised <- warning_classes(lca(rows, c("u", "y"), 2, censored = "y", seed = 1,
                                n_starts = 2))
  expect_false("latents_unidentified" %in% raised)
  # A table of discrete indicators alone is still judged.
  raised <- warning_classes(lca(rows, "u", 2, seed = 1, n_starts = 2))
  expect_true("latents_unidentified" %in% raised)
})

test_that("row alignment checks the censored indicators", {
  # Finding 9: two rows differing only in the censored reading could be
  # swapped and the posteriors attached to the wrong rows.
  set.seed(9)
  n <- 200
  profile <- rbinom(n, 1, 0.5) + 1
  rows <- data.frame(x = round(rnorm(n, c(0, 2)[profile]), 1),
                     y = pmax(rnorm(n, c(0, 2)[profile]), 0))
  rows$x[2] <- rows$x[1]
  fit <- quietly(lpa(rows, c("x", "y"), 2, censored = "y", seed = 1, n_starts = 2))
  swapped <- rows[c(2, 1, seq(3, n)), ]
  expect_error(get_results(fit, "assignments", data = swapped),
               class = "latents_bad_inference_data")
  expect_identical(nrow(get_results(fit, "assignments", data = rows)), as.integer(n))
})

test_that("transition bootstrap matching reads cumulative items and censored variances", {
  # Finding 10: the signature read cumulative thresholds with the
  # adjacent-category formula (0.98, 0.01, 0.01 for the probabilities 0.50,
  # 0.32, 0.18) and left the censored variances out.
  long <- review_transitions()
  long$x <- rnorm(nrow(long), c(0, 1.5)[long$profile])
  long$o <- cut(rnorm(nrow(long), c(-0.5, 0.8)[long$profile]), c(-Inf, -0.5, 0.5, Inf),
                labels = c("a", "b", "c"))
  long$y <- pmax(rnorm(nrow(long), 0.5, c(0.5, 2)[long$profile]), 0)
  fit <- quietly(lta(long, c("x", "o", "y"), "id", 2, "time", ordinal = "o",
                     ordinal_model = "cumulative", censored = "y", n_starts = 2, seed = 1))
  signature <- unname(.lta_profile_signature(fit, fit))
  block <- fit$measurement[[1L]]
  probabilities <- exp(.latents_cumulative_log_probabilities(
    block$ordinal_intercepts$o, block$ordinal_locations[, "o"]))
  expect_equal(signature[, 3:5], unname(probabilities), tolerance = 1e-12)
  spread <- sqrt(mean(block$censored_variances[, "y"]))
  expect_equal(signature[, 7], unname(log(block$censored_variances[, "y"] / spread^2)),
               tolerance = 1e-12)
})

test_that("lta() takes profiles that only censored indicators tell apart", {
  # Finding 11: the distinct-row count left the censored columns out and
  # refused two profiles of a censored-only model.
  long <- review_transitions()
  long$y <- pmax(rnorm(nrow(long), c(0, 2)[long$profile]), 0)
  fit <- quietly(lta(long, "y", "id", 2, "time", censored = "y", n_starts = 2, seed = 1))
  expect_s3_class(fit, "multilpa_lta")
  expect_identical(nrow(get_results(fit, "censored")), 2L)
})

test_that("refits to simulated samples keep the fit's censoring points", {
  # Finding 12: a replicate with no draw at the censoring point recomputed
  # the bound as its smallest draw (0.097) and treated that draw as censored.
  set.seed(12)
  n <- 60
  rows <- data.frame(x = rnorm(n), y = pmax(rnorm(n, 2.3), 0))
  rows$y[1] <- 0
  fit <- quietly(lpa(rows, c("x", "y"), 1, censored = "y", seed = 1))
  set.seed(3)
  draws <- lapply(seq_len(20), function(i) .multilpa_simulate(fit))
  uncensored <- Filter(function(draw) !any(draw$y == 0), draws)
  expect_gt(length(uncensored), 0L)
  simulated <- uncensored[[1L]]
  refit <- quietly(do.call(.latents_refit_estimator(fit), c(
    list(data = simulated), .multilpa_refit_arguments(fit),
    list(n_starts = 1L, seed = 1L))))
  expect_identical(refit$extra_data$censored_bounds, fit$extra_data$censored_bounds)
  expect_identical(attributes(refit$extra_data$censoring), list(names = "y"))
  # A value beyond the fitted points is refused.
  expect_error(lpa(transform(simulated[c("x", "y")], y = y - 1), c("x", "y"), 1,
                   censored = "y",
                   censoring = .latents_refit_censoring(fit)),
               class = "latents_bad_data")
  # The transition refit takes them too.
  long <- review_transitions()
  long$y <- pmax(rnorm(nrow(long), c(1.5, 3)[long$profile]), 0)
  transition <- quietly(lta(long, "y", "id", 2, "time", censored = "y", n_starts = 1,
                            seed = 1))
  shifted <- transform(long, y = ifelse(y == 0, 0.5, y + 0.5))
  again <- quietly(.lta_refit(transition, shifted, n_starts = 1L, seed = 1L))
  expect_identical(again$extra_data$censored_bounds, transition$extra_data$censored_bounds)
})

test_that("an unused count model leaves ordinal and censored carriers fittable", {
  # Finding 13: the warned-unused count model was still set on the prepared
  # indicators, and every start failed in the M-step.
  set.seed(13)
  rows <- data.frame(y = pmax(rnorm(100), 0), x = rnorm(100),
                     o = factor(sample(c("a", "b", "c"), 100, TRUE)))
  fits <- list(
    list(vars = "y", censored = "y", count_model = "zero_inflated_poisson"),
    list(vars = c("x", "o"), ordinal = "o", count_model = "zero_inflated_poisson"),
    list(vars = c("x", "o"), ordinal = "o", count_model = "negative_binomial"))
  invisible(lapply(fits, function(arguments) {
    raised <- warning_classes(fit <- do.call(lpa, c(list(data = rows, n_profiles = 1,
                                                         seed = 1), arguments)))
    expect_true("latents_unused_argument" %in% raised)
    expect_s3_class(fit, "multilpa")
    expect_null(fit$extra_data$count_model)
  }))
  long <- review_transitions()
  long$o <- factor(ifelse(runif(nrow(long)) < c(0.3, 0.7)[long$profile], "b", "a"))
  long$x <- rnorm(nrow(long), c(0, 1.5)[long$profile])
  raised <- warning_classes(transition <- lta(long, c("x", "o"), "id", 2, "time",
                                              ordinal = "o", n_starts = 1, seed = 1,
                                              count_model = "zero_inflated_poisson"))
  expect_s3_class(transition, "multilpa_lta")
})

test_that("a profile whose zero-inflated counts are all zero is a boundary fit", {
  # Profile 2's counts are all zero, so its structural-zero probability and
  # count mean are identified only through its probability of a zero: EM
  # stopped on that ridge (mean 0.005, probability 0.167), the fit was not
  # flagged, and inference returned a standard error of 10 on the
  # probability with a latents_unconverged warning.
  set.seed(23)
  n <- 300
  profile <- rep(1:2, c(150, 150))
  rows <- data.frame(x = rnorm(n, c(0, 3)[profile]),
                     k = ifelse(profile == 1, 0L, ifelse(runif(n) < 0.2, 0L, rpois(n, 3))))
  invisible(lapply(c("zero_inflated_poisson", "zero_inflated_negative_binomial"), function(model) {
    raised <- warning_classes(fit <- lpa(rows, c("x", "k"), 2, count = "k",
                                          count_model = model, n_starts = 3, seed = 23))
    expect_true("latents_boundary" %in% raised)
    expect_true(fit$boundary)
    expect_error(parameter_inference(fit), class = "latents_boundary_fit")
  }))
  # A fit with profile covariates applies the same rule.
  rows$z <- rnorm(n)
  raised <- warning_classes(covariate <- lpa(rows, c("x", "k"), 2, count = "k",
                                              count_model = "zero_inflated_poisson",
                                              profile_covariates = "z", n_starts = 3, seed = 23))
  expect_true("latents_boundary" %in% raised)
  expect_true(covariate$boundary)
  # With positive counts in both profiles the fit is not flagged.
  rows$k[profile == 1][1:20] <- 2L
  raised <- warning_classes(identified <- lpa(rows, c("x", "k"), 2, count = "k",
                                               count_model = "zero_inflated_poisson",
                                               n_starts = 3, seed = 23))
  expect_false(identified$boundary)
  # A transition fit applies it per occasion block.
  set.seed(23)
  panel <- review_transitions(seed = 23)
  panel$x <- rnorm(nrow(panel), c(0, 5)[panel$profile])
  panel$k <- ifelse(panel$profile == 1, 0L,
                    ifelse(runif(nrow(panel)) < 0.2, 0L, rpois(nrow(panel), 3)))
  raised <- warning_classes(transitions <- lta(panel, c("x", "k"), id = "id", n_profiles = 2,
                                                time = "time", count = "k",
                                                count_model = "zero_inflated_poisson",
                                                n_starts = 3, seed = 1))
  expect_true("latents_boundary" %in% raised)
  expect_true(transitions$boundary)
  expect_error(parameter_inference(transitions), class = "latents_boundary_fit")
  # The rule itself: per profile and indicator, the posterior weight on the
  # positive counts, and only under a zero-inflated count model.
  extra <- list(count = matrix(c(0, 0, 0, 1, 2, NA), dimnames = list(NULL, "k")),
                count_model = "zero_inflated_poisson")
  split <- cbind(c(1, 1, 1, 0, 0, 0), c(0, 0, 0, 1, 1, 1))
  expect_true(.latents_inflation_unsupported(extra, split))
  expect_false(.latents_inflation_unsupported(extra, matrix(0.5, 6, 2)))
  expect_true(.latents_inflation_unsupported(extra, cbind(c(0, 0, 0, 0.4, 0.4, 1), 1)))
  extra$count_model <- "poisson"
  expect_false(.latents_inflation_unsupported(extra, split))
})
