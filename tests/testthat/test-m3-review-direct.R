# Regression tests for the M3 review of direct effects, the bootstraps and
# their alignment (findings D1-D9, C3, C7 and E1b). Each test failed on the
# code before its fix.

skip_on_cran()

review_classes <- function(seed, n) {
  set.seed(seed)
  sample(1:2, n, TRUE)
}

# D1 ----------------------------------------------------------------------

test_that("D1: the location M-step stops on a scale-free criterion", {
  tiny <- data.frame(z = c(rep(0, 10), rep(1e-12, 10)), u = c(rep(1L, 10), rep(3L, 10)))
  fit <- quietly(lca(tiny, "u", 1, count = "u", direct_effects = "u ~ z", n_starts = 1L,
                     seed = 1L))
  maximum <- sum(stats::dpois(tiny$u, rep(c(1, 3), each = 10), log = TRUE))
  expect_true(fit$converged)
  expect_equal(fit$log_likelihood, maximum, tolerance = 1e-8)
  # Scale equivariance: the same data with z in other units give the same
  # likelihood, for counts and for both ordinal models.
  set.seed(30)
  z <- stats::rnorm(200)
  frame <- data.frame(z = z, o = as.integer(cut(0.8 * z + stats::rlogis(200),
                                                c(-Inf, -1, 0, 1, Inf))),
                      u = stats::rpois(200, exp(0.3 + 0.5 * z)))
  scaled <- transform(frame, z = z * 1e-9)
  invisible(lapply(list(list(indicator = "u", args = list(count = "u")),
                        list(indicator = "o", args = list(ordinal = "o")),
                        list(indicator = "o", args = list(ordinal = "o",
                                                          ordinal_model = "cumulative"))),
                   function(case) {
    fit_on <- function(data) {
      quietly(do.call(lca, c(list(data, case$indicator, 1, n_starts = 1L, seed = 1L,
                                  direct_effects = sprintf("%s ~ z", case$indicator)),
                             case$args)))
    }
    expect_equal(fit_on(scaled)$log_likelihood, fit_on(frame)$log_likelihood,
                 tolerance = 1e-8)
  }))
})

test_that("D1: an unfinished inner Newton solve is reported, not called converged", {
  objective <- function(theta) -sum((theta - c(1, 2))^2)
  derivatives <- function(theta) list(gradient = -2 * (theta - c(1, 2)), hessian = diag(-2, 2))
  # One Newton step reaches a quadratic's maximum; a budget of zero does not.
  expect_true(.latents_location_ascend(c(0, 0), objective, derivatives, 10)$converged)
  expect_false(.latents_location_ascend(c(0, 0), objective, derivatives, 10,
                                        max_newton = 0L)$converged)
  # A direction no step along which ascends is not a converged solve.
  stuck <- .latents_location_ascend(c(0, 0), function(theta) {
    if (all(theta == 0)) 0 else -Inf
  }, derivatives, 10)
  expect_false(stuck$converged)
})

# D2 ----------------------------------------------------------------------

test_that("D2: relabelling classes moves class-varying effects with them", {
  classes <- review_classes(3, 400)
  set.seed(31)
  a <- stats::rnorm(400)
  frame <- data.frame(a = a,
                      u = c(0, 3)[classes] + c(1.5, -0.5)[classes] * a + stats::rnorm(400, sd = 0.5),
                      w = c(0, 3)[classes] + stats::rnorm(400, sd = 0.5),
                      k = stats::rpois(400, exp(c(0.2, 1.2)[classes] + c(0.6, -0.3)[classes] * a)),
                      b = stats::rbinom(400, 1, stats::plogis(c(-1, 1)[classes] +
                                                                c(1, -1)[classes] * a)))
  fit <- quietly(lpa(frame, c("u", "w", "k", "b"), 2, count = "k", categorical = "b",
                     n_starts = 2L, seed = 1L,
                     direct_effects = list("u ~ a" = "varying", "k ~ a" = "varying",
                                           "b ~ a" = "varying")))
  swapped <- .multilpa_permute_profiles(fit, 2:1)
  expect_equal(unname(swapped$direct_effects), unname(fit$direct_effects[2:1]))
  expect_equal(unname(swapped$location_effects), unname(fit$location_effects[2:1]))
  expect_equal(unname(swapped$categorical_effects), unname(fit$categorical_effects[2:1]))
  # The relabelled fit is the same model: same row densities.
  expect_equal(predict(swapped, type = "density")$log_density,
               predict(fit, type = "density")$log_density, tolerance = 1e-10)
  aligned <- .multilpa_align_labels(swapped, fit)
  expect_equal(aligned$direct_effects, fit$direct_effects)
  expect_equal(aligned$location_effects, fit$location_effects)
  expect_equal(aligned$categorical_effects, fit$categorical_effects)
})

test_that("D2: classes told apart by their slopes alone are matched on them", {
  set.seed(33)
  classes <- sample(1:2, 600, TRUE, prob = c(0.3, 0.7))
  a <- stats::rnorm(600)
  frame <- data.frame(a = a, u = c(2, -2)[classes] * a + stats::rnorm(600, sd = 0.3),
                      w = stats::rnorm(600))
  fit <- quietly(lpa(frame, c("u", "w"), 2, n_starts = 3L, seed = 1L,
                     direct_effects = list("u ~ a" = "varying")))
  signature <- .multilpa_profile_signature(fit)
  # A replicate whose classes are swapped and whose shares happen to point the
  # other way: the slopes, four standard deviations apart, decide.
  swapped <- .multilpa_permute_profiles(fit, 2:1)
  swapped$profile_probabilities[] <- fit$profile_probabilities
  expect_identical(.multilpa_match_order(signature, .multilpa_profile_signature(swapped, fit)),
                   2:1)
})

# D3 ----------------------------------------------------------------------

test_that("D3: bootstrap intervals stay with their own direct-effect terms", {
  classes <- review_classes(3, 400)
  set.seed(34)
  frame <- data.frame(a = stats::rnorm(400), b = stats::rnorm(400), c = stats::rnorm(400))
  frame$u <- c(0, 3)[classes] + frame$a + 0.2 * frame$c + stats::rnorm(400, sd = 0.5)
  frame$v <- c(0, 3)[classes] - 2 * frame$b + stats::rnorm(400, sd = 0.5)
  frame$w <- c(0, 3)[classes] + stats::rnorm(400, sd = 0.5)
  fit <- quietly(lpa(frame, c("u", "v", "w"), 2, n_starts = 2L, seed = 1L,
                     direct_effects = c("u ~ a", "v ~ b", "u ~ c")))
  expect_identical(.multilpa_refit_arguments(fit)$direct_effects,
                   c("u ~ a", "v ~ b", "u ~ c"))
  booted <- quietly(parameter_inference(fit, method = "bootstrap", iter = 4L, n_starts = 1L,
                                        seed = 2L))
  effects <- subset(as.data.frame(booted), parameter == "direct_effect")
  # Each term's interval sits around its own estimate; with the refit's
  # `u ~ c` read as `v ~ b`, v's interval was 0.15 to 0.18 around -1.99.
  expect_true(all(abs(effects$conf_low - effects$estimate) < 0.3 &
                    abs(effects$conf_high - effects$estimate) < 0.3))
})

# D4 ----------------------------------------------------------------------

test_that("D4: collinear direct-effect covariates are refused as not identified", {
  classes <- review_classes(3, 300)
  set.seed(35)
  z <- stats::rnorm(300)
  frame <- data.frame(z = z, z2 = 1 + z,
                      a = stats::rbinom(300, 1, c(0.2, 0.8)[classes]),
                      b = stats::rbinom(300, 1, c(0.2, 0.8)[classes]),
                      u = stats::rpois(300, exp(c(0, 1)[classes] + 0.3 * z)),
                      y = c(0, 3)[classes] + z + stats::rnorm(300),
                      y2 = c(0, 3)[classes] + stats::rnorm(300))
  expect_error(lca(frame, c("a", "b", "u"), 2, count = "u", n_starts = 1L, seed = 1L,
                   direct_effects = list("u ~ z + z2" = "varying")),
               class = "latents_not_identified")
  expect_error(lca(frame, c("a", "b", "u"), 2, count = "u", n_starts = 1L, seed = 1L,
                   direct_effects = "u ~ z + z2"), class = "latents_not_identified")
  expect_error(lpa(frame, c("y", "y2"), 2, n_starts = 1L, seed = 1L,
                   direct_effects = list("y ~ z + z2" = "varying")),
               class = "latents_not_identified")
  expect_error(lpa(frame, c("y", "y2"), 2, n_starts = 1L, seed = 1L,
                   direct_effects = "y ~ z + z2"), class = "latents_not_identified")
  expect_error(lca(frame, c("a", "b", "u"), 2, count = "u", n_starts = 1L, seed = 1L,
                   direct_effects = "a ~ z + z2"), class = "latents_not_identified")
  # Two covariates that are not collinear are fitted.
  frame$x <- stats::rnorm(300)
  expect_s3_class(quietly(lca(frame, c("a", "b", "u"), 2, count = "u", n_starts = 1L,
                              seed = 1L, direct_effects = "u ~ z + x")), "multilpa")
})

# D5 and D6 ---------------------------------------------------------------

review_items <- function(seed = 4, n = 400) {
  classes <- review_classes(seed, n)
  z <- stats::rnorm(n)
  data.frame(z = z, x = stats::rnorm(n),
             a = stats::rbinom(n, 1, c(0.2, 0.8)[classes]),
             b = stats::rbinom(n, 1, c(0.2, 0.8)[classes]),
             e = stats::rbinom(n, 1, c(0.3, 0.7)[classes]),
             u = stats::rpois(n, exp(c(0, 1)[classes] + 0.3 * z)))
}

test_that("D5: bootstrap_lrt() refuses models with different direct effects", {
  frame <- review_items()
  fit_with <- function(k, effects, ...) {
    quietly(lca(frame, c("a", "b", "e", "u"), k, count = "u", n_starts = 2L, seed = 1L,
                direct_effects = effects, ...))
  }
  null <- fit_with(1, "u ~ z")
  expect_error(bootstrap_lrt(null, fit_with(2, character()), iter = 2L, n_starts = 1L,
                             seed = 1L), class = "latents_incomparable_models")
  expect_error(bootstrap_lrt(fit_with(2, "u ~ z"), fit_with(3, list("u ~ z" = "varying")),
                             iter = 2L, n_starts = 1L, seed = 1L),
               class = "latents_incomparable_models")
})

test_that("D6: a membership-covariate fit with count effects reproduces its likelihood", {
  frame <- review_items()
  fit <- quietly(lca(frame, c("a", "b", "e", "u"), 2, count = "u", n_starts = 2L, seed = 1L,
                     direct_effects = "u ~ z", profile_covariates = "x"))
  stored <- .multilpa_cov_stored_data(fit)
  expect_null(.multilpa_cov_check_likelihood(fit, stored))
  # Other data still fail the check.
  expect_error(.multilpa_cov_check_likelihood(fit, transform(stored, z = z + 1)),
               class = "latents_bad_inference_data")
})

# E1b ---------------------------------------------------------------------

test_that("E1b: bootstrap_lrt() refuses fits with strata or fpc", {
  set.seed(36)
  frame <- data.frame(y1 = c(stats::rnorm(150), stats::rnorm(150, 3)),
                      y2 = c(stats::rnorm(150), stats::rnorm(150, 3)), s = rep(1:3, 100))
  one <- quietly(lpa(frame, c("y1", "y2"), 1, n_starts = 1L, seed = 1L, strata = "s"))
  two <- quietly(lpa(frame, c("y1", "y2"), 2, n_starts = 2L, seed = 1L, strata = "s"))
  expect_error(bootstrap_lrt(one, two, iter = 2L, n_starts = 1L, seed = 1L),
               class = "latents_bad_argument")
})

# D7 and D8 ---------------------------------------------------------------

test_that("D7: a zero-weight row with an extreme covariate does not break the fit", {
  classes <- review_classes(4, 300)
  set.seed(37)
  z <- stats::rnorm(300)
  frame <- data.frame(z = z, a = stats::rbinom(300, 1, c(0.2, 0.8)[classes]),
                      b = stats::rbinom(300, 1, c(0.2, 0.8)[classes]),
                      u = stats::rpois(300, exp(c(0, 1)[classes] + 0.3 * z)),
                      o = as.integer(cut(c(0, 1.5)[classes] + stats::rlogis(300),
                                         c(-Inf, 0, 1, Inf))),
                      w = 1)
  frame$w[1] <- 0
  frame$z[1] <- 1e4
  invisible(lapply(list(list(vars = c("a", "b", "u"), effect = "u ~ z", args = list(count = "u")),
                        list(vars = c("a", "b", "o"), effect = "o ~ z",
                             args = list(ordinal = "o", ordinal_model = "cumulative"))),
                   function(case) {
    fit_on <- function(data) {
      quietly(do.call(lca, c(list(data, case$vars, 2, n_starts = 2L, seed = 1L,
                                  direct_effects = case$effect, weights = "w"), case$args)))
    }
    with_row <- fit_on(frame)
    without <- fit_on(frame[-1, ])
    expect_true(with_row$converged)
    expect_equal(with_row$log_likelihood, without$log_likelihood, tolerance = 1e-6)
    expect_equal(unname(with_row$location_effects), unname(without$location_effects),
                 tolerance = 1e-5)
  }))
})

test_that("D8: cumulative probabilities far in a tail keep their finite log", {
  log_probability <- .latents_cumulative_log_probabilities(c(-1, 1), 101, "probit")
  expect_true(all(is.finite(log_probability)))
  expected <- c(stats::pnorm(-102, log.p = TRUE),
                log(diff(c(stats::pnorm(-102), stats::pnorm(-100)))), 0)
  expected[[2L]] <- stats::pnorm(-100, log.p = TRUE) +
    log1p(-exp(stats::pnorm(-102, log.p = TRUE) - stats::pnorm(-100, log.p = TRUE)))
  expect_equal(as.vector(log_probability), expected, tolerance = 1e-12)
  logit <- .latents_cumulative_log_probabilities(c(-1, 1), 800, "logit")
  expect_true(all(is.finite(logit)))
  # Out of order, a category has probability zero.
  expect_identical(.latents_cumulative_log_probabilities(c(1, -1), 0)[1L, 2L], -Inf)
  set.seed(38)
  z <- stats::rnorm(300)
  frame <- data.frame(z = z, o = as.integer(cut(0.7 * z + stats::rnorm(300),
                                                c(-Inf, -0.5, 0.5, Inf))))
  fit <- quietly(lca(frame, "o", 1, ordinal = "o", ordinal_model = "cumulative",
                     link = "probit", n_starts = 1L, seed = 1L, direct_effects = "o ~ z"))
  slope <- unname(fit$location_effects)
  first <- unname(fit$ordinal_intercepts[[1L]][[1L]])
  newdata <- data.frame(z = (first + 100) / slope, o = 1L)
  expect_equal(predict(fit, newdata = newdata, type = "density")$log_density,
               stats::pnorm(-100, log.p = TRUE), tolerance = 1e-8)
})

# D9 ----------------------------------------------------------------------

test_that("D9: count pairs are judged given the covariates of their direct effects", {
  set.seed(6)
  z <- rep(0:1, each = 1000)
  frame <- data.frame(z = z, u = stats::rpois(2000, c(1, 9)[z + 1]),
                      v = stats::rpois(2000, c(1, 9)[z + 1]))
  fit <- quietly(lca(frame, c("u", "v"), 1, count = c("u", "v"), n_starts = 1L, seed = 1L,
                     direct_effects = c("u ~ z", "v ~ z")))
  residuals <- .multilpa_bivariate_residuals(fit, by = "overall")
  expect_lt(abs(residuals$residual), 0.1)
  # Without the effects the covariate's association is the residual.
  plain <- quietly(lca(frame, c("u", "v"), 1, count = c("u", "v"), n_starts = 1L, seed = 1L))
  expect_gt(.multilpa_bivariate_residuals(plain, by = "overall")$residual, 0.5)
})

# C3 ----------------------------------------------------------------------

review_panel <- function(seed = 7, n = 300) {
  set.seed(seed)
  moves <- matrix(c(0.8, 0.2, 0.3, 0.7), 2, byrow = TRUE)
  first <- sample.int(2, n, TRUE, c(0.5, 0.5))
  states <- Reduce(function(previous, occasion) {
    vapply(previous, function(from) sample.int(2, 1, prob = moves[from, ]), integer(1))
  }, 2:3, first, accumulate = TRUE)
  state <- as.vector(t(do.call(cbind, states)))
  data.frame(id = rep(seq_len(n), each = 3), time = rep(1:3, n),
             y1 = stats::rnorm(3 * n, c(-1, 1)[state], 0.9),
             y2 = stats::rnorm(3 * n, c(-1, 1)[state], 0.9))
}

test_that("C3: transition alignment keeps a fixed probability with its class", {
  frame <- review_panel()
  rules <- data.frame(parameter = "transition", from = 1, to = 1, value = 0.8, equal = NA)
  fit <- quietly(lta(frame, c("y1", "y2"), "id", 2L, "time", n_starts = 3L, seed = 1L,
                     constraints = rules))
  # A refit under the same constraint whose free class has the other means.
  refit <- .lta_permute_transitions(fit, 2:1, 1L)
  refit$transition_probabilities[, , 1] <- rbind(c(0.8, 0.2), c(0.4, 0.6))
  aligned <- .lta_align_estimates(refit, fit)
  expect_identical(unname(aligned[["transition_probability[1,1,1]"]]), 0.8)
  # The fixed cells have no bootstrap row, as they have no Wald row.
  frame_rows <- .lta_bootstrap_frame(fit)
  expect_false(any(c("transition_probability[1,1,1]", "transition_probability[1,1,2]") %in%
                     frame_rows$name))
  booted <- quietly(parameter_inference(fit, method = "bootstrap", data = frame, iter = 3L,
                                        n_starts = 1L, seed = 3L))
  wald <- parameter_inference(fit)
  expect_identical(nrow(as.data.frame(booted)), nrow(as.data.frame(wald)))
})

# C7 ----------------------------------------------------------------------

test_that("C7: a relabelling that only renames equality sets is a relabelling", {
  classes <- review_classes(11, 400)
  set.seed(39)
  frame <- data.frame(a = stats::rnorm(400, c(0, 3)[classes]),
                      b = stats::rnorm(400, c(0, 3)[classes]),
                      c = stats::rnorm(400, c(1, -2)[classes]))
  rules <- data.frame(class = c(1, 1, 2, 2), parameter = "mean",
                      indicator = c("a", "b", "a", "b"), value = NA,
                      equal = c("s1", "s1", "s2", "s2"))
  fit <- quietly(lpa(frame, c("a", "b", "c"), 2L, constraints = rules, n_starts = 3L,
                     seed = 1L))
  expect_true(.latents_restrictions_preserved_parameters(fit$parameter_constraints, 2:1))
  swapped <- .multilpa_permute_profiles(fit, 2:1)
  aligned <- align_labels(swapped, reference = fit)
  expect_equal(aligned$means, fit$means)
  # A relabelling that moves a fixed value is still refused.
  pinned <- data.frame(class = 1, parameter = "mean", indicator = "a", value = 0, equal = NA)
  pinned_fit <- quietly(lpa(frame, c("a", "b", "c"), 2L, constraints = pinned, n_starts = 3L,
                            seed = 1L))
  expect_false(.latents_restrictions_preserved_parameters(pinned_fit$parameter_constraints,
                                                          2:1))
})
