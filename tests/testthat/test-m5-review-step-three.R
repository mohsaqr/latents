# Review of the step-three work (m5): the ML class regressions' starts,
# maximum and boundaries, the alignment of membership covariates, direct
# effects and `dif`, the marginal effects' offsets, weights, predictor types
# and derivative, term-level support of the sandwich, and classed refusals
# of invalid samples. Each test fails on the code before the review.

skip_on_cran()

review_data <- function(seed = 31, n = 500) {
  set.seed(seed)
  truth <- 1L + as.integer(stats::runif(n) < 0.45)
  x <- stats::rnorm(n)
  data.frame(a = stats::rnorm(n, c(-1.3, 1.3)[truth]),
             b = stats::rnorm(n, c(-1.3, 1.3)[truth]),
             x = x, g = stats::rbinom(n, 1L, 0.5),
             y = c(0, 2)[truth] + c(0.5, -0.5)[truth] * x + stats::rnorm(n),
             visits = stats::rpois(n, exp(c(0.2, 1)[truth] + 0.3 * x)))
}
review_frame <- review_data()
review_fit <- quietly(lpa(review_frame, c("a", "b"), n_profiles = 2, model = "VVI",
                          n_starts = 3, seed = 1))

# Classified units with given modal classes and a posterior of `certainty`
# for the modal class, every unit its own cluster unless `clusters` is given.
review_pieces <- function(modal, certainty = 0.8, clusters = seq_along(modal)) {
  posteriors <- cbind(ifelse(modal == 1L, certainty, 1 - certainty),
                      ifelse(modal == 1L, 1 - certainty, certainty))
  list(posteriors = posteriors, modal = modal, units = seq_along(modal),
       group_index = clusters, n_classes = 2L, kept = seq_along(modal), weights = NULL)
}
review_design <- function(x) cbind(`(Intercept)` = 1, x = x)
review_intercept <- function(n) matrix(1, n, 1L, dimnames = list(NULL, "(Intercept)"))
review_table <- function(fitted, family, method, vcov_type = "independent") {
  as.data.frame(.step3_regression_table(fitted, family, method, "individuals", 2L, 0.95,
                                        "none", "BH", vcov_type, "varying"))
}

test_that("the ML regression with one shared variance is fitted (finding 1)", {
  table <- as.data.frame(three_step(review_fit, review_frame, "y", covariates = "x",
                                    method = "ml", variance = "equal"))
  variances <- table$estimate[table$term == "residual_variance"]
  expect_length(variances, 2L)
  expect_equal(variances[[1L]], variances[[2L]], tolerance = 1e-12)
  expect_true(all(is.finite(table$standard_error)))
  # Sharing a variance costs likelihood, and little here, where the classes
  # were simulated with one variance.
  pieces <- .multilpa_level_assignments(review_fit, "individuals")
  design <- review_design(review_frame$x)
  shared <- .step3_regression_fit(pieces, review_frame$y, design, "gaussian", "ml", "equal",
                                  "independent")
  varying <- .step3_regression_fit(pieces, review_frame$y, design, "gaussian", "ml",
                                   "varying", "independent")
  expect_lte(shared$log_likelihood, varying$log_likelihood + 1e-8)
  expect_gt(shared$log_likelihood, varying$log_likelihood - 5)
  set.seed(7)
  spread <- transform(review_frame,
                      visits = stats::rnbinom(nrow(review_frame), size = 2, mu = visits + 1))
  counted <- as.data.frame(three_step(review_fit, spread, "visits", covariates = "x",
                                      family = "negative_binomial", method = "ml",
                                      variance = "equal"))
  dispersions <- counted$estimate[counted$term == "dispersion"]
  expect_equal(dispersions[[1L]], dispersions[[2L]], tolerance = 1e-12)
})

test_that("a start that does not exist is left out of the ML search (finding 2)", {
  # Modal means 0 and 10 with posteriors of 0.8: the BCH weights give both
  # classes a negative residual variance, so that start does not exist.
  set.seed(2)
  pieces <- review_pieces(rep(1:2, each = 100L))
  y <- stats::rnorm(200L, c(0, 10)[pieces$modal])
  balanced <- rep(c(0, 1), 100L)
  expect_error(.step3_regression_fit(pieces, y, review_design(balanced), "gaussian", "bch",
                                     "varying", "independent"),
               class = "latents_inseparable_classes")
  fitted <- .step3_regression_fit(pieces, y, review_design(balanced), "gaussian", "ml",
                                  "varying", "independent")
  table <- review_table(fitted, "gaussian", "ml")
  expect_equal(table$estimate[table$term == "(Intercept)"], c(0, 10), tolerance = 0.2)
  expect_true(all(is.finite(table$standard_error)))
  # A modal class whose units share one value of the covariate has no modal
  # regression: a classed refusal of that method, and no obstacle to the ML
  # model, which is searched from the other starts.
  set.seed(5)
  n <- 600L
  truth <- 1L + as.integer(stats::runif(n) < 0.5)
  x <- rep(c(0, 1), n / 2L)
  agrees <- stats::runif(n) < 0.9
  pieces <- review_pieces(ifelse(x == 0, 2L, ifelse(agrees, truth, 3L - truth)), 0.9)
  y <- c(0, 4)[truth] + 0.5 * x + stats::rnorm(n)
  expect_error(.step3_regression_fit(pieces, y, review_design(x), "gaussian", "modal",
                                     "varying", "independent"),
               class = "latents_singular_information")
  fitted <- .step3_regression_fit(pieces, y, review_design(x), "gaussian", "ml", "varying",
                                  "independent")
  expect_true(all(is.finite(fitted$estimates)) && fitted$converged)
})

test_that("a saddle of the ML regression is refused, not given Wald errors (finding 3)", {
  # Every unit twice, once in each modal class: the proportional and the
  # modal start give both classes one regression, a stationary point by
  # symmetry and a saddle of a bimodal outcome's likelihood.
  set.seed(1)
  half <- 150L
  y <- rep(c(stats::rnorm(half / 2L, -3), stats::rnorm(half / 2L, 3)), each = 2L)
  x <- rep(stats::rnorm(half), each = 2L)
  pieces <- review_pieces(rep(1:2, half), 0.6)
  expect_error(.step3_regression_fit(pieces, y, review_design(x), "gaussian", "ml",
                                     "varying", "independent"),
               class = "latents_singular_information")
  expect_false(.step3_positive_definite(matrix(c(1, 0, 0, -1), 2L)))
  expect_false(.step3_positive_definite(matrix(c(1, 2, 2, 1), 2L)))
  expect_true(.step3_positive_definite(matrix(c(2, 1, 1, 2) * 1e8, 2L)))
})

test_that("a normal class without residual variance is a boundary (finding 3)", {
  set.seed(2)
  n <- 600L
  truth <- rep(1:2, each = n / 2L)
  modal <- ifelse(stats::runif(n) < 0.1, 3L - truth, truth)
  pieces <- review_pieces(modal, 0.9)
  spike <- ifelse(truth == 1L, 0, stats::rnorm(n, 5))
  expect_error(.step3_regression_fit(pieces, spike, review_design(stats::rnorm(n)),
                                     "gaussian", "ml", "varying", "independent"),
               class = "latents_boundary_fit")
  # The density stops moving at the floor instead of running to infinity.
  family <- .step3_family("gaussian")
  eta <- matrix(0, 3L, 1L)
  expect_identical(family$log_density(c(0, 1, 2), eta, family$phi_floor - 5),
                   family$log_density(c(0, 1, 2), eta, family$phi_floor))
  expect_true(all(family$score(c(0, 1, 2), eta, family$phi_floor - 5)$phi == 0))
})

test_that("membership covariates are part of the row alignment (finding 4)", {
  lanza_fit <- quietly(lpa(review_frame, c("a", "b"), n_profiles = 2, model = "VVI",
                           n_starts = 3, seed = 1, profile_covariates = "y"))
  expect_s3_class(three_step(lanza_fit, review_frame, "y", method = "lanza"), "data.frame")
  changed <- transform(review_frame, y = rev(y) + 100)
  expect_error(three_step(lanza_fit, changed, "y", method = "lanza"),
               class = "latents_bad_inference_data")
  group_fit <- quietly(lpa(review_frame, c("a", "b"), n_profiles = 2, model = "VVI",
                           n_starts = 3, seed = 1, profile_covariates = "g"))
  expect_s3_class(r3step(group_fit, review_frame, c("x", "g"), dif = "g"), "data.frame")
  expect_error(r3step(group_fit, transform(review_frame, g = rev(g)), c("x", "g"), dif = "g"),
               class = "latents_bad_inference_data")
  stored <- .multilpa_membership_covariate_frame(group_fit)
  expect_identical(names(stored), "g")
  expect_equal(stored$g, as.numeric(review_frame$g))
  expect_identical(ncol(.multilpa_membership_covariate_frame(review_fit)), 0L)
})

test_that("pooled errors on a fit with direct effects are flagged or refused (finding 5)", {
  set.seed(8)
  n <- 800L
  g <- stats::rbinom(n, 1L, 0.5)
  truth <- 1L + as.integer(stats::runif(n) < 0.5)
  frame <- data.frame(a = stats::rnorm(n, c(-1, 1)[truth] + 1.5 * g),
                      b = stats::rnorm(n, c(-1, 1)[truth]), g = g, z = stats::rnorm(n),
                      y = stats::rnorm(n, c(0, 1)[truth]),
                      visits = stats::rpois(n, c(1, 3)[truth]))
  direct_fit <- quietly(lpa(frame, c("a", "b"), n_profiles = 2, model = "VVI", n_starts = 3,
                            seed = 1, direct_effects = "a ~ g"))
  # The released class means stay, with a warning; the regressions, the
  # count models and the inverse propensity weights are refused.
  expect_warning(means <- three_step(direct_fit, frame, "y"), class = "latents_pooled_errors")
  expect_true(all(is.finite(means$estimate)))
  expect_no_warning(three_step(review_fit, review_frame, "y"))
  # The proportional method uses no classification errors.
  expect_no_warning(three_step(direct_fit, frame, "y", method = "proportional"))
  expect_s3_class(three_step(direct_fit, frame, "y", covariates = "z", method = "modal"),
                  "data.frame")
  expect_error(three_step(direct_fit, frame, "visits", family = "poisson", method = "ml"),
               class = "latents_unsupported_three_step")
  expect_error(three_step(direct_fit, frame, "y", covariates = "z"),
               class = "latents_unsupported_three_step")
  expect_error(three_step(direct_fit, frame, "y", confounders = "z"),
               class = "latents_unsupported_three_step")
  # The membership regression has the route that conditions on them.
  expect_s3_class(r3step(direct_fit, frame, c("z", "g"), dif = "g"), "data.frame")
  expect_identical(.step3_direct_covariates(direct_fit), "g")
  expect_identical(.step3_direct_covariates(review_fit), character())
})

test_that("`dif` must name covariates that step one used (finding 8)", {
  set.seed(4)
  n <- 3000L
  g <- stats::rbinom(n, 1L, 0.5)
  truth <- 1L + as.integer(stats::runif(n) < stats::plogis(-1.4 + 2.773 * g))
  frame <- data.frame(a = stats::rnorm(n, c(-1, 1)[truth]),
                      b = stats::rnorm(n, c(-1, 1)[truth]), g = g)
  fit <- quietly(lpa(frame, c("a", "b"), n_profiles = 2, model = "VVI", n_starts = 3,
                     seed = 1))
  expect_error(r3step(fit, frame, "g", dif = "g"), class = "latents_bad_argument")
  # The pooled correction recovers the simulated log odds ratio of 2.773.
  pooled <- as.data.frame(r3step(fit, frame, "g"))
  expect_equal(abs(pooled$estimate[pooled$term == "g"]), 2.773, tolerance = 0.1)
})

test_that("a marginal effect moves the offset with its predictor (finding 6)", {
  set.seed(3)
  n <- 400L
  frame <- data.frame(x = stats::runif(n, 0.5, 3),
                      f = factor(sample(c("a", "b"), n, TRUE)))
  frame$y <- stats::rpois(n, frame$x * exp(0.2 + 0.3 * frame$x))
  fit <- quietly(mixture_regression(y ~ x + offset(log(x)), frame, n_classes = 1,
                                    family = "poisson", n_starts = 1, seed = 1))
  coefficients <- stats::coef(stats::glm(y ~ x + offset(log(x)), stats::poisson(), frame))
  # d/dx of x exp(b0 + b1 x) is (1 / x + b1) times the mean.
  mean_at <- frame$x * exp(coefficients[[1L]] + coefficients[[2L]] * frame$x)
  by_hand <- mean((1 / frame$x + coefficients[[2L]]) * mean_at)
  expect_equal(get_marginal_effects(fit)$estimate, by_hand, tolerance = 1e-5)
  # An offset that depends on a factor: the estimated values are the
  # observed means of a saturated model.
  exposure <- c(a = 2, b = 4)
  frame$counts <- stats::rpois(n, exposure[as.character(frame$f)] * exp(0.5))
  by_factor <- quietly(mixture_regression(
    counts ~ f + offset(log(c(a = 2, b = 4)[as.character(f)])), frame, n_classes = 1,
    family = "poisson", n_starts = 1, seed = 1))
  observed <- unname(tapply(frame$counts, frame$f, mean))
  observed <- as.vector(observed)
  expect_equal(get_marginal_means(by_factor)$estimate, observed, tolerance = 1e-6)
  expect_equal(get_marginal_effects(by_factor)$estimate, diff(observed), tolerance = 1e-6)
})

test_that("marginal effects average with the sampling weights (finding 9)", {
  set.seed(3)
  n <- 400L
  frame <- data.frame(x = stats::runif(n, 0.5, 3), w = rep(c(1, 0), c(300L, 100L)))
  frame$y <- 1 + 2 * frame$x^2 + stats::rnorm(n)
  weighted <- quietly(mixture_regression(y ~ I(x^2), frame, n_classes = 1, weights = "w",
                                         n_starts = 1, seed = 1))
  carrying <- quietly(mixture_regression(y ~ I(x^2), frame[frame$w > 0, ], n_classes = 1,
                                         n_starts = 1, seed = 1))
  expect_equal(get_marginal_effects(weighted)$estimate,
               get_marginal_effects(carrying)$estimate, tolerance = 1e-6)
})

test_that("the fitted formula decides how a predictor is treated (finding 12)", {
  set.seed(3)
  n <- 400L
  frame <- data.frame(b = as.numeric(stats::rbinom(n, 1L, 0.5)),
                      t = sample(c(1, 2), n, TRUE))
  frame$y <- stats::rpois(n, exp(0.3 + log(4) * frame$b + 0.2 * frame$t))
  change <- function(formula) {
    fit <- quietly(mixture_regression(formula, frame, n_classes = 1, family = "poisson",
                                      n_starts = 1, seed = 1))
    list(effects = get_marginal_effects(fit), means = get_marginal_means(fit),
         glm = stats::glm(formula, stats::poisson(), frame))
  }
  numeric <- change(y ~ b + t)
  # A 0/1 predictor: the average change from 0 to 1; a 1/2 predictor: the
  # derivative, the coefficient times the mean.
  at <- function(value) replace(frame, "b", list(rep(value, n)))
  from_zero_to_one <- mean(stats::predict(numeric$glm, at(1), type = "response") -
                             stats::predict(numeric$glm, at(0), type = "response"))
  binary <- numeric$effects[numeric$effects$predictor == "b", ]
  expect_identical(binary$level, "1")
  expect_equal(binary$estimate, from_zero_to_one, tolerance = 1e-6)
  slope <- numeric$effects[numeric$effects$predictor == "t", ]
  expect_true(is.na(slope$level))
  expect_equal(slope$estimate,
               stats::coef(numeric$glm)[["t"]] * mean(stats::fitted(numeric$glm)),
               tolerance = 1e-5)
  expect_identical(nrow(numeric$means), 0L)
  # factor(b) in the formula: the same change, and its estimated values.
  wrapped <- change(y ~ factor(b) + t)
  discrete <- wrapped$effects[wrapped$effects$predictor == "b", ]
  expect_identical(discrete$level, "1")
  expect_equal(discrete$estimate, from_zero_to_one, tolerance = 1e-6)
  expect_identical(wrapped$means$level, c("0", "1"))
  expect_equal(diff(wrapped$means$estimate), from_zero_to_one, tolerance = 1e-6)
  skip_if_not_installed("marginaleffects")
  reference <- as.data.frame(marginaleffects::avg_slopes(numeric$glm))
  expect_equal(binary$estimate, reference$estimate[reference$term == "b"], tolerance = 1e-6)
  expect_equal(slope$estimate, reference$estimate[reference$term == "t"], tolerance = 1e-5)
  expect_equal(binary$standard_error, reference$std.error[reference$term == "b"],
               tolerance = 1e-3)
})

test_that("a derivative is taken inside the domain of its terms (finding 13)", {
  set.seed(3)
  n <- 400L
  frame <- data.frame(x = c(1e-6, stats::runif(n - 1L, 0.01, 5)),
                      f = factor(sample(c("a", "b"), n, TRUE)))
  frame$y <- 1 + log(frame$x) + stats::rnorm(n)
  fit <- quietly(mixture_regression(y ~ log(x) + f, frame, n_classes = 1, n_starts = 1,
                                    seed = 1))
  expect_no_warning(effects <- get_marginal_effects(fit))
  slope <- stats::coef(stats::lm(y ~ log(x) + f, frame))[["log(x)"]]
  expect_equal(effects$estimate[effects$predictor == "x"], slope * mean(1 / frame$x),
               tolerance = 1e-6)
  expect_identical(get_marginal_means(fit)$level, c("a", "b"))
  # A value on the edge of the domain is differentiated from inside it.
  edge <- transform(frame, x = replace(x, 1L, 0))
  edge$y <- 1 + sqrt(edge$x) + stats::rnorm(n)
  rooted <- quietly(mixture_regression(y ~ sqrt(x), edge, n_classes = 1, n_starts = 1,
                                       seed = 1))
  expect_true(is.finite(get_marginal_effects(rooted)$estimate))
})

test_that("a term carried by one cluster has no sandwich error (finding 14)", {
  set.seed(2)
  n <- 600L
  truth <- rep(1:2, each = n / 2L)
  modal <- ifelse(stats::runif(n) < 0.1, 3L - truth, truth)
  clusters <- rep(seq_len(30L), length.out = n)
  pieces <- review_pieces(modal, 0.9, clusters)
  x <- ifelse(clusters == 1L, stats::rnorm(n), 0)
  y <- c(0, 3)[truth] + 0.5 * x + stats::rnorm(n)
  for (method in c("bch", "ml")) {
    expect_warning(
      fitted <- .step3_regression_fit(pieces, y, review_design(x), "gaussian", method,
                                      "varying", "cluster"),
      class = "latents_small_classes")
    table <- review_table(fitted, "gaussian", method, "cluster")
    slopes <- table$term == "x"
    expect_true(all(is.na(table$standard_error[slopes])), info = method)
    expect_true(all(is.na(table$p_value[slopes])), info = method)
    expect_true(all(is.finite(table$standard_error[!slopes])), info = method)
  }
  # Every observation its own unit: the scores do not vanish.
  expect_no_warning(
    independent <- .step3_regression_fit(pieces, y, review_design(x), "gaussian", "bch",
                                         "varying", "independent"))
  expect_true(all(is.finite(independent$factor)))
})

test_that("count outcomes on a boundary are flagged or refused (finding 10)", {
  set.seed(5)
  # A class of zero counts: its log mean is at minus infinity.
  certain <- review_pieces(rep(1:2, each = 100L), 0.999)
  zeros <- ifelse(certain$modal == 1L, 0, stats::rpois(200L, 5))
  expect_error(.step3_regression_fit(certain, zeros, review_intercept(200L), "poisson", "ml",
                                     "varying", "independent"),
               class = "latents_boundary_fit")
  # Counts with less spread than a Poisson: the dispersion goes to zero.
  under <- stats::rbinom(200L, 10L, c(0.2, 0.6)[certain$modal])
  expect_error(.step3_regression_fit(certain, under, review_intercept(200L),
                                     "negative_binomial", "ml", "varying", "independent"),
               class = "latents_boundary_fit")
  as_poisson <- .step3_regression_fit(certain, under, review_intercept(200L), "poisson", "ml",
                                      "varying", "independent")
  expect_equal(exp(as_poisson$estimates), c(2, 6), tolerance = 0.15)
  # BCH weights that give a count a negative mean.
  pieces <- review_pieces(rep(1:2, each = 100L))
  counts <- stats::rpois(200L, c(0.2, 8)[pieces$modal])
  expect_warning(
    means <- .multilpa_three_step_estimate(pieces, counts, NULL, "individuals", "bch", 0.95,
                                           "none", "BH", "independent", "varying", NULL,
                                           "poisson"),
    class = "latents_bch_out_of_range")
  expect_lt(means$estimate[[1L]], 0)
  expect_true(is.na(means$standard_error[[1L]]) && is.na(means$conf_low[[1L]]))
  expect_true(is.finite(means$standard_error[[2L]]))
})

test_that("inverse propensity weighted means need no residual variance (finding 11)", {
  set.seed(2)
  pieces <- review_pieces(rep(1:2, each = 100L))
  y <- stats::rnorm(200L, c(0, 10)[pieces$modal])
  confounder <- rep(c(0, 1), 100L)
  propensity <- .step3_ipw_weights(pieces, cbind(1, confounder), "class")
  fitted <- .step3_regression_fit(pieces, y, review_intercept(200L), "gaussian", "bch",
                                  "varying", "independent", unit_weights = propensity)
  weights <- .multilpa_step_weights(pieces, "bch") * propensity
  expect_equal(fitted$estimates, unname(as.vector(crossprod(weights, y)) / colSums(weights)),
               tolerance = 1e-10)
  expect_identical(fitted$n_phi, 0L)
  # The sandwich of a weighted mean, by hand.
  influence <- sweep(weights * outer(y, fitted$estimates, "-"), 2L, colSums(weights), "/")
  expect_equal(sqrt(colSums(fitted$factor^2)),
               unname(sqrt(colSums(influence^2) * 200 / 199)), tolerance = 1e-6)
})

test_that("invalid samples are refused by class (finding 15)", {
  infinite <- transform(review_frame, visits = replace(visits, 1L, Inf))
  expect_error(three_step(review_fit, infinite, "visits", family = "poisson", method = "ml"),
               class = "latents_bad_argument")
  expect_error(three_step(review_fit, infinite, "visits", family = "poisson"),
               class = "latents_bad_argument")
  single <- transform(review_frame, y = replace(y, -1L, NA))
  expect_error(three_step(review_fit, single, "y", missing = "exclude", method = "ml"),
               class = "latents_bad_outcome")
  expect_error(three_step(review_fit, single, "y", missing = "exclude", covariates = "x"),
               class = "latents_bad_outcome")
  expect_error(three_step(review_fit, single, "y", missing = "exclude"),
               class = "latents_bad_outcome")
  constant <- transform(review_frame, x = rep(c(0, 1), c(480L, 20L)),
                        y = replace(y, 481:500, NA))
  for (method in c("bch", "ml")) {
    expect_error(three_step(review_fit, constant, "y", missing = "exclude",
                            covariates = "x", method = method),
                 class = "latents_bad_covariate")
  }
})

test_that("a fixed marginal effect has no error or test (finding 16)", {
  set.seed(3)
  n <- 400L
  frame <- data.frame(x = stats::rnorm(n), f = factor(sample(c("a", "b"), n, TRUE)))
  frame$y <- ifelse(stats::runif(n) < 0.5, 1, 8 - frame$x) + stats::rnorm(n, sd = 0.3)
  # The outcome in thousands as well: the rounding error of the fixed effect
  # grows with the outcome.
  cases <- expand.grid(value = c(0, 0.5), scale = c(1, 1000))
  for (i in seq_len(nrow(cases))) {
    value <- cases$value[i] * cases$scale[i]
    scaled <- transform(frame, y = y * cases$scale[i])
    fit <- quietly(mixture_regression(
      y ~ x + f, scaled, n_classes = 2, n_starts = 4, seed = 1,
      constraints = data.frame(class = 1, term = "x", value = value)))
    effects <- get_marginal_effects(fit)
    fixed <- effects[effects$class == 1L & effects$predictor == "x", ]
    expect_equal(fixed$estimate, value, tolerance = 1e-8)
    expect_true(all(is.na(unlist(fixed[c("standard_error", "statistic", "p_value",
                                         "conf_low", "conf_high")]))))
    expect_true(all(is.finite(effects$statistic[!(effects$class == 1L &
                                                    effects$predictor == "x")])))
  }
})

test_that("marginal tables carry the fit's class labels (finding 17)", {
  set.seed(3)
  n <- 400L
  frame <- data.frame(x = stats::rnorm(n), f = factor(sample(c("a", "b"), n, TRUE)))
  frame$y <- ifelse(stats::runif(n) < 0.5, 1 + 2 * frame$x, 8 - frame$x) +
    stats::rnorm(n, sd = 0.3)
  fit <- quietly(mixture_regression(y ~ x + f, frame, n_classes = 2, n_starts = 4, seed = 1))
  plain <- get_marginal_effects(fit)
  labelled <- label_profiles(fit, c("low", "high"))
  coefficients <- as.data.frame(get_results(labelled, "coefficients"))
  effects <- get_marginal_effects(labelled)
  expect_identical(unique(effects$class), unique(coefficients$class))
  expect_identical(unique(get_marginal_means(labelled)$class), unique(coefficients$class))
  expect_equal(effects$estimate, plain$estimate, tolerance = 1e-12)
  expect_identical(attr(effects, "vcov_type"), attr(plain, "vcov_type"))
})

test_that("the Bray weights are Latent GOLD's, not a counterfactual mean (finding 7)", {
  # The population of the documented example: a confounder z, 0 or 1 with
  # equal frequency; class-1 propensities 0.1 and 0.5; four in five units
  # classified correctly; the outcome equal to z in both classes, so every
  # counterfactual class mean is 0.5.
  cells <- expand.grid(z = 0:1, class = 1:2, assigned = 1:2)
  first <- c(0.1, 0.5)[cells$z + 1L]
  mass <- 0.5 * ifelse(cells$class == 1L, first, 1 - first) *
    ifelse(cells$assigned == cells$class, 0.8, 0.2)
  population <- stats::aggregate(mass, cells[c("z", "assigned")], sum)
  sizes <- as.vector(tapply(mass, cells$class, sum))
  errors <- matrix(c(0.8, 0.2, 0.2, 0.8), 2L)
  joint <- errors * sizes
  posterior <- t(joint) / colSums(joint)
  bch <- solve(errors)[population$assigned, ]
  propensity <- cbind(c(0.1, 0.5)[population$z + 1L], 1 - c(0.1, 0.5)[population$z + 1L])
  means <- function(weights) {
    colSums(population$x * bch * weights * population$z) /
      colSums(population$x * bch * weights)
  }
  expect_equal(means(1 / propensity), c(0.5, 0.5), tolerance = 1e-12)
  bray <- 1 / rowSums(posterior[population$assigned, ] * propensity)
  expect_equal(means(matrix(bray, 4L, 2L)), c(0.6336, 0.5051), tolerance = 1e-4)
})
