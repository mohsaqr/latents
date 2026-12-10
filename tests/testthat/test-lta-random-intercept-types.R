# Random-intercept latent transition analysis with ordinal, count and
# continuous indicators beside binary ones. The likelihood is checked against
# its definition, a sum over state paths integrated by stats::integrate();
# the comparisons with other programs are in equivalence/ri-lta/types/.

# More than 0.9 s under CRAN's settings: skipped there to keep the check within
# its time limit; it runs in CI and locally.
skip_on_cran()

rt_items <- c("b1", "o1", "c1", "y1")
# The linear predictor of each indicator in each profile; the ordinal
# indicator's last profile is its reference, at zero.
rt_truth <- list(
  intercepts = rbind(c(-1.0, 0.9, 0.2, -1.0), c(1.0, 0, 1.1, 1.0)),
  loadings = c(0.8, 0.6, 0.5, 0.7),
  category = c(0, 0.4, -0.3, -1.2),
  variance = c(0.6, 1.2),
  initial = c(0.55, 0.45), transition = rbind(c(0.75, 0.25), c(0.3, 0.7)))

# The probabilities of an ordinal indicator's categories by the model's
# definition: adjacent-category logits with slope `linear`.
rt_category_probability <- function(linear, category) {
  weight <- exp(category + (seq_along(category) - 1) * linear)
  weight / sum(weight)
}

# Panel data from the model, long format.
rt_simulate <- function(n, n_occasions, truth, seed) {
  .latents_local_seed(seed)
  eta <- stats::rnorm(n)
  first <- 1L + (stats::runif(n) > truth$initial[1L])
  states <- Reduce(function(previous, occasion) {
    1L + (stats::runif(n) > truth$transition[previous, 1L])
  }, seq_len(n_occasions - 1L), accumulate = TRUE, init = first)
  long <- do.call(rbind, lapply(seq_len(n_occasions), function(occasion) {
    state <- states[[occasion]]
    linear <- truth$intercepts[state, , drop = FALSE] + outer(eta, truth$loadings)
    ordinal <- vapply(linear[, 2L], function(value) {
      sample.int(length(truth$category), 1L,
                 prob = rt_category_probability(value, truth$category))
    }, integer(1))
    data.frame(id = seq_len(n), time = occasion,
               b1 = stats::rbinom(n, 1L, stats::plogis(linear[, 1L])),
               o1 = ordinal, c1 = stats::rpois(n, exp(linear[, 3L])),
               y1 = stats::rnorm(n, linear[, 4L], sqrt(truth$variance[state])))
  }))
  long[order(long$id, long$time), ]
}

rt_design <- function(data, missing = "error", variance_model = "varying") {
  measurement <- .multilpa_prepare_indicators(data, rt_items, "b1", missing, 1e-10,
                                              other = c("o1", "c1"))
  extra <- .latents_prepare_extra(data, "o1", "c1", missing)
  spec <- .lta_ri_spec(rt_items, c("binary", "ordinal", "count", "continuous"),
                       c(2L, extra$ordinal_categories, NA, NA), variance_model)
  values <- cbind(measurement$codes[, "b1"], extra$ordinal[, "o1"],
                  extra$count[, "c1"], measurement$x[, "y1"]) * 1
  groups <- .multilpa_prepare_groups(data$id)
  .lta_ri_design(values, .multilpa_sequence_layout(groups$index, data$time,
                                                   groups$n, "observed"), spec)
}

# The packed parameters of the true values, written out in the documented
# order: intercepts by profile and item without the ordinal reference,
# loadings, initial logit, transition logits against staying, category
# intercepts, log variances by profile (or one, when they are equal).
rt_theta <- function(truth, variance_model = "varying") {
  spec <- .lta_ri_spec(rt_items, c("binary", "ordinal", "count", "continuous"),
                       c(2L, 4L, NA, NA), variance_model)
  stats::setNames(
    c(truth$intercepts[1L, ], truth$intercepts[2L, -2L], truth$loadings,
      log(truth$initial[1L] / truth$initial[2L]),
      log(truth$transition[1L, 2L] / truth$transition[1L, 1L]),
      log(truth$transition[2L, 1L] / truth$transition[2L, 2L]),
      truth$category[-1L],
      log(if (variance_model == "equal") truth$variance[1L] else truth$variance)),
    .lta_ri_names(2L, spec))
}

# One person's likelihood as a function of the intercept, times its density,
# by the model's definition. Uses nothing of the package.
rt_person_integrand <- function(person, truth) {
  responses <- as.matrix(person[order(person$time), rt_items])
  n_occasions <- nrow(responses)
  paths <- as.matrix(expand.grid(rep(list(seq_len(2L)), n_occasions)))
  prior <- apply(paths, 1L, function(path) {
    truth$initial[path[1L]] *
      prod(truth$transition[cbind(path[-n_occasions], path[-1L])])
  })
  one <- function(response, linear, profile) {
    prod(c(stats::dbinom(response[1L], 1L, stats::plogis(linear[1L])),
           if (!is.na(response[2L])) {
             rt_category_probability(linear[2L], truth$category)[response[2L]]
           } else NA,
           stats::dpois(response[3L], exp(linear[3L])),
           stats::dnorm(response[4L], linear[4L], sqrt(truth$variance[profile]))),
         na.rm = TRUE)
  }
  function(eta) {
    vapply(eta, function(value) {
      emission <- vapply(seq_len(n_occasions), function(occasion) {
        vapply(seq_len(2L), function(profile) {
          one(responses[occasion, ],
              truth$intercepts[profile, ] + truth$loadings * value, profile)
        }, numeric(1))
      }, numeric(2L))
      sum(prior * apply(paths, 1L, function(path) {
        prod(emission[cbind(path, seq_len(n_occasions))])
      })) * stats::dnorm(value)
    }, numeric(1))
  }
}

rt_brute_force <- function(data, truth) {
  sum(vapply(split(data, data$id), function(person) {
    log(stats::integrate(rt_person_integrand(person, truth), -10, 10,
                         rel.tol = 1e-11, subdivisions = 2000L)$value)
  }, numeric(1)))
}

# Each pattern's numeric score on a frozen grid.
rt_numeric_scores <- function(theta, design, grid) {
  on_grid <- function(point) {
    .lta_ri_evaluate(point, design, grid, 2L, moments = FALSE)$log_likelihood
  }
  vapply(seq_along(theta), function(index) {
    step <- replace(numeric(length(theta)), index, 1e-5)
    (on_grid(theta + step) - on_grid(theta - step)) / 2e-5
  }, numeric(design$n_units))
}

rt_data <- rt_simulate(200L, 3L, rt_truth, seed = 33)
rt_fit <- lta(rt_data, vars = rt_items, id = "id", time = "time", n_profiles = 2,
              categorical = "b1", ordinal = "o1", count = "c1",
              random_intercept = TRUE, n_starts = 2, seed = 5)

test_that("the likelihood of mixed indicators equals its definition", {
  small <- subset(rt_data, id <= 10)
  at <- .lta_ri_at(rt_theta(rt_truth), rt_design(small), .quadrature_rule(121L), 2L)
  expect_equal(at$log_likelihood, rt_brute_force(small, rt_truth), tolerance = 1e-9)
})

test_that("missing values of every kind and short sequences keep it exact", {
  small <- subset(rt_data, id <= 10)
  small$b1[c(2L, 9L)] <- NA
  small$o1[c(4L, 9L, 17L)] <- NA
  small$c1[c(5L, 9L)] <- NA
  small$y1[c(1L, 9L, 22L)] <- NA
  small <- subset(small, !(id %in% c(3L, 7L) & time == 3L))
  design <- rt_design(small, missing = "fiml")
  at <- .lta_ri_at(rt_theta(rt_truth), design, .quadrature_rule(121L), 2L)
  expect_equal(at$log_likelihood, rt_brute_force(small, rt_truth), tolerance = 1e-9)
  theta <- rt_theta(rt_truth) + 0.07
  moved <- .lta_ri_at(theta, design, .quadrature_rule(61L), 2L)
  expect_equal(unname(moved$evaluation$unit_scores),
               unname(rt_numeric_scores(theta, design, moved$grid)), tolerance = 1e-6)
})

test_that("each pattern's score is the derivative of its log likelihood", {
  design <- rt_design(subset(rt_data, id <= 60))
  theta <- rt_theta(rt_truth) + 0.1
  at <- .lta_ri_at(theta, design, .quadrature_rule(61L), 2L)
  numeric_scores <- rt_numeric_scores(theta, design, at$grid)
  expect_equal(unname(at$evaluation$unit_scores), unname(numeric_scores),
               tolerance = 1e-6)
  expect_equal(unname(at$score), colSums(design$weights * numeric_scores),
               tolerance = 1e-6)
})

test_that("equal variances are the varying model with one variance", {
  data <- subset(rt_data, id <= 60)
  same <- utils::modifyList(rt_truth, list(variance = c(0.9, 0.9)))
  equal_design <- rt_design(data, variance_model = "equal")
  theta <- rt_theta(same, "equal")
  expect_length(theta, length(rt_theta(same)) - 1L)
  equal <- .lta_ri_at(theta, equal_design, .quadrature_rule(61L), 2L)
  varying <- .lta_ri_at(rt_theta(same), rt_design(data), .quadrature_rule(61L), 2L)
  expect_equal(equal$log_likelihood, varying$log_likelihood, tolerance = 1e-10)
  # The score of the one variance is the sum of the profiles' scores.
  n_parameters <- length(theta)
  expect_equal(unname(equal$score[n_parameters]),
               sum(varying$score[n_parameters + 0:1]), tolerance = 1e-8)
  moved <- .lta_ri_at(theta + 0.05, equal_design, .quadrature_rule(61L), 2L)
  expect_equal(unname(moved$evaluation$unit_scores),
               unname(rt_numeric_scores(theta + 0.05, equal_design, moved$grid)),
               tolerance = 1e-6)
})

test_that("with every loading at zero the likelihood is that of lta()", {
  plain <- lta(rt_data, vars = rt_items, id = "id", time = "time", n_profiles = 2,
               categorical = "b1", ordinal = "o1", count = "c1", n_starts = 2,
               seed = 5)
  design <- rt_design(rt_data)
  estimates <- .lta_ri_baseline(plain, design$spec, 2L)
  theta <- .lta_ri_pack(
    2L, design$spec, estimates$intercepts, rep(0, 4L),
    log(estimates$initial[1L] / estimates$initial[2L]),
    c(log(estimates$transition[1L, 2L] / estimates$transition[1L, 1L]),
      log(estimates$transition[2L, 1L] / estimates$transition[2L, 2L])),
    estimates$category, estimates$variance)
  at <- .lta_ri_at(theta, design, .quadrature_rule(31L), 2L)
  expect_equal(at$log_likelihood, plain$log_likelihood, tolerance = 1e-9)
  expect_identical(length(theta), as.integer(plain$n_parameters) + 4L)
})

test_that("the likelihood is invariant to scale, to labels and to the coding", {
  data <- subset(rt_data, id <= 60)
  theta <- rt_theta(rt_truth)
  rule <- .quadrature_rule(121L)
  at <- .lta_ri_at(theta, rt_design(data), rule, 2L)
  # The continuous indicator in other units: its mean, loading and standard
  # deviation scale with it, and each observed value costs the log of the scale.
  scaled <- within(data, y1 <- 10 * y1)
  scaled_theta <- theta
  linear <- c("intercept.profile_1.y1", "intercept.profile_2.y1", "loading.y1")
  scaled_theta[linear] <- 10 * theta[linear]
  log_variances <- grep("^log_variance", names(theta))
  scaled_theta[log_variances] <- theta[log_variances] + 2 * log(10)
  expect_equal(.lta_ri_at(scaled_theta, rt_design(scaled), rule, 2L)$log_likelihood,
               at$log_likelihood - nrow(data) * log(10), tolerance = 1e-9)
  # The profiles in the other order: the ordinal indicator's reference
  # changes, and its category intercepts take up the old reference's distance.
  swapped <- utils::modifyList(rt_truth, list(
    intercepts = rbind(rt_truth$intercepts[2L, ], rt_truth$intercepts[1L, ]) -
      rbind(c(0, 0.9, 0, 0), c(0, 0.9, 0, 0)),
    category = rt_truth$category + (0:3) * 0.9,
    variance = rev(rt_truth$variance), initial = rev(rt_truth$initial),
    transition = rt_truth$transition[2:1, 2:1]))
  expect_equal(.lta_ri_at(rt_theta(swapped), rt_design(data), rule, 2L)$log_likelihood,
               at$log_likelihood, tolerance = 1e-9)
  # Every loading with the other sign.
  turned <- theta
  loadings <- grep("^loading", names(theta))
  turned[loadings] <- -theta[loadings]
  expect_equal(.lta_ri_at(turned, rt_design(data), rule, 2L)$log_likelihood,
               at$log_likelihood, tolerance = 1e-9)
})

test_that("an ordinal indicator with two categories is a binary one", {
  data <- subset(rt_data, id <= 60)
  groups <- .multilpa_prepare_groups(data$id)
  layout <- .multilpa_sequence_layout(groups$index, data$time, groups$n, "observed")
  values <- cbind(data$b1 + 1, data$c1)
  design_of <- function(family) {
    .lta_ri_design(values, layout, .lta_ri_spec(c("b1", "c1"), c(family, "count"),
                                                c(2L, NA)))
  }
  chain <- c(0.2, -1.1, -0.8)
  # Binary: intercepts -1 and 1. Ordinal: the last profile is the reference,
  # so its logit is the category intercept and the first profile's is added.
  binary <- c(-1, 0.2, 1, 1.1, 0.8, 0.5, chain)
  ordinal <- c(-2, 0.2, 1.1, 0.8, 0.5, chain, 1)
  rule <- .quadrature_rule(61L)
  expect_equal(.lta_ri_at(ordinal, design_of("ordinal"), rule, 2L)$log_likelihood,
               .lta_ri_at(binary, design_of("binary"), rule, 2L)$log_likelihood,
               tolerance = 1e-10)
})

test_that("patterns taken a run at a time give the same evaluation", {
  design <- rt_design(subset(rt_data, id <= 60))
  theta <- rt_theta(rt_truth) + 0.1
  whole <- .lta_ri_at(theta, design, .quadrature_rule(61L), 2L)
  expect_length(.lta_ri_chunks(design$n_units, 61L), 1L)
  local_mocked_bindings(.lta_ri_max_pairs = function() 700)
  expect_identical(lengths(.lta_ri_chunks(60L, 61L)), c(rep(11L, 5L), 5L))
  parted <- .lta_ri_at(theta, design, .quadrature_rule(61L), 2L)
  expect_equal(parted$log_likelihood, whole$log_likelihood, tolerance = 1e-13)
  expect_equal(parted$location, whole$location, tolerance = 1e-13)
  expect_equal(parted$evaluation, whole$evaluation, tolerance = 1e-13)
})

test_that("the packed parameters unpack to what was packed", {
  spec <- .lta_ri_spec(c("o1", "y1", "b1", "y2", "o2"),
                       c("ordinal", "continuous", "binary", "continuous", "ordinal"),
                       c(3L, NA, 2L, NA, 4L))
  blocks <- .lta_ri_blocks(3L, spec)
  theta <- seq_len(blocks$n) / 10
  parameters <- .lta_ri_unpack(theta, 3L, spec)
  expect_identical(length(.lta_ri_names(3L, spec)), blocks$n)
  expect_false(anyDuplicated(.lta_ri_names(3L, spec)) > 0L)
  # 15 cells less the two ordinal references, 5 loadings, 2 + 6 chain logits,
  # 2 + 3 category intercepts, 3 x 2 variances.
  expect_identical(blocks$n, 13L + 5L + 8L + 5L + 6L)
  expect_identical(parameters$intercepts[3L, c(1L, 5L)], c(0, 0))
  expect_identical(lengths(parameters$category), c(3L, 0L, 0L, 0L, 4L))
  expect_true(all(is.na(parameters$variance[, c(1L, 3L, 5L)])))
  repacked <- .lta_ri_pack(
    3L, spec, parameters$intercepts, parameters$loadings, theta[blocks$initial],
    theta[blocks$transition], parameters$category, parameters$variance)
  expect_equal(unname(repacked), theta, tolerance = 1e-12)
  equal <- .lta_ri_blocks(3L, utils::modifyList(spec, list(variance_model = "equal")))
  expect_identical(equal$n, blocks$n - 4L)
})

test_that("scores hold with several indicators of a kind, three profiles and gaps", {
  .latents_local_seed(8)
  n <- 30L
  n_occasions <- 3L
  n_rows <- n * n_occasions
  values <- cbind(sample.int(3L, n_rows, TRUE), stats::rnorm(n_rows),
                  sample.int(2L, n_rows, TRUE), stats::rnorm(n_rows, 1, 2),
                  sample.int(4L, n_rows, TRUE), stats::rpois(n_rows, 2)) * 1
  values[sample.int(length(values), 60L)] <- NA
  groups <- .multilpa_prepare_groups(rep(seq_len(n), each = n_occasions))
  layout <- .multilpa_sequence_layout(groups$index, rep(seq_len(n_occasions), n),
                                      groups$n, "observed")
  gap <- function(variance_model) {
    spec <- .lta_ri_spec(
      c("o1", "y1", "b1", "y2", "o2", "c1"),
      c("ordinal", "continuous", "binary", "continuous", "ordinal", "count"),
      c(3L, NA, 2L, NA, 4L, NA), variance_model)
    design <- .lta_ri_design(values, layout, spec)
    theta <- stats::rnorm(.lta_ri_blocks(3L, spec)$n, sd = 0.4)
    at <- .lta_ri_at(theta, design, .quadrature_rule(61L), 3L)
    on_grid <- function(point) {
      .lta_ri_evaluate(point, design, at$grid, 3L, moments = FALSE)$log_likelihood
    }
    numeric_scores <- vapply(seq_along(theta), function(index) {
      step <- replace(numeric(length(theta)), index, 1e-5)
      (on_grid(theta + step) - on_grid(theta - step)) / 2e-5
    }, numeric(design$n_units))
    max(abs(at$evaluation$unit_scores - numeric_scores))
  }
  expect_lt(gap("varying"), 1e-6)
  expect_lt(gap("equal"), 1e-6)
})

test_that("the fit is a maximum above lta() with a table per kind of indicator", {
  expect_true(rt_fit$converged)
  expect_lt(rt_fit$max_score, 1e-4)
  expect_gt(rt_fit$log_likelihood, rt_fit$baseline$log_likelihood)
  expect_identical(rt_fit$n_parameters, as.integer(rt_fit$baseline$n_parameters) + 4L)
  expect_identical(
    names(get_results(rt_fit, "all")),
    c("transitions", "initial", "responses", "ordinal", "count_means", "profiles",
      "loadings", "coefficients", "random_intercepts", "assignments", "posteriors",
      "entropy", "information_criteria", "fit", "starts", "data"))
  expect_identical(get_results(rt_fit, "loadings")$indicator, rt_items)
  expect_identical(unique(get_results(rt_fit, "responses")$indicator), "b1")
  expect_identical(unique(get_results(rt_fit, "ordinal")$indicator), "o1")
  expect_identical(unique(get_results(rt_fit, "count_means")$indicator), "c1")
  expect_identical(unique(get_results(rt_fit, "profiles")$indicator), "y1")
  expect_identical(nrow(get_results(rt_fit, "coefficients")), 19L)
  expect_true(all(get_results(rt_fit, "coefficients")$standard_error > 0))
})

test_that("the measurement tables are the model's quantities with delta-method errors", {
  estimate <- coef(rt_fit)
  covariance <- vcov(rt_fit)
  ordinal <- get_results(rt_fit, "ordinal")
  expect_identical(nrow(ordinal), 8L)
  expect_equal(as.vector(tapply(ordinal$probability, ordinal$profile, sum)), c(1, 1),
               tolerance = 1e-8)
  # The first profile's category probabilities, averaged over the intercept.
  category <- c(0, estimate[c("category.o1.2", "category.o1.3", "category.o1.4")])
  averaged <- vapply(seq_len(4L), function(position) {
    stats::integrate(function(eta) {
      vapply(eta, function(value) {
        rt_category_probability(estimate[["location.profile_1.o1"]] +
                                  estimate[["loading.o1"]] * value,
                                category)[position] * stats::dnorm(value)
      }, numeric(1))
    }, -10, 10, rel.tol = 1e-10)$value
  }, numeric(1))
  expect_equal(subset(ordinal, profile == 1)$probability, averaged, tolerance = 1e-7)
  # A count's mean over the intercept is exp(b + lambda^2 / 2), with gradient
  # (mean, lambda mean) in the intercept and the loading.
  counts <- get_results(rt_fit, "count_means")
  cells <- c("intercept.profile_1.c1", "loading.c1")
  expected <- exp(estimate[["intercept.profile_1.c1"]] + estimate[["loading.c1"]]^2 / 2)
  gradient <- expected * c(1, estimate[["loading.c1"]])
  expect_equal(counts$mean[1L], expected, tolerance = 1e-10)
  expect_equal(counts$standard_error[1L],
               sqrt(drop(gradient %*% covariance[cells, cells] %*% gradient)),
               tolerance = 1e-5)
  expect_true(all(counts$conf_low > 0 & counts$conf_low < counts$mean))
  # A continuous indicator: the profile's mean and its residual variance.
  profiles <- get_results(rt_fit, "profiles")
  expect_equal(profiles$mean, unname(estimate[c("intercept.profile_1.y1",
                                                "intercept.profile_2.y1")]),
               tolerance = 1e-12)
  # A variance is the bound plus the exponential of its parameter.
  bound <- rt_fit$spec$min_variance
  expect_equal(bound, 1e-6 * stats::var(rt_data$y1), tolerance = 1e-10)
  above <- unname(exp(estimate[c("log_variance.profile_1.y1",
                                 "log_variance.profile_2.y1")]))
  expect_equal(profiles$variance, bound + above, tolerance = 1e-12)
  expect_equal(profiles$standard_error[1L],
               sqrt(covariance["intercept.profile_1.y1", "intercept.profile_1.y1"]),
               tolerance = 1e-5)
  expect_equal(profiles$variance_standard_error[2L],
               above[2L] * sqrt(covariance["log_variance.profile_2.y1",
                                           "log_variance.profile_2.y1"]),
               tolerance = 1e-5)
})

test_that("the order of the indicators does not move estimates between them", {
  skip_on_cran()
  turned <- lta(rt_data, vars = rev(rt_items), id = "id", time = "time",
                n_profiles = 2, categorical = "b1", ordinal = "o1", count = "c1",
                random_intercept = TRUE, n_starts = 2, seed = 5)
  expect_equal(turned$log_likelihood, rt_fit$log_likelihood, tolerance = 1e-7)
  expect_identical(get_results(turned, "loadings")$indicator, rev(rt_items))
  expect_equal(rev(get_results(turned, "loadings")$estimate),
               get_results(rt_fit, "loadings")$estimate, tolerance = 1e-4)
  expect_equal(get_results(turned, "count_means")$mean,
               get_results(rt_fit, "count_means")$mean, tolerance = 1e-4)
})

test_that("a model of continuous indicators alone has equal or varying variances", {
  skip_on_cran()
  wide <- within(rt_data, y2 <- y1 + c1 / 4 - o1 / 3)
  fit_with <- function(variance_model) {
    lta(wide, vars = c("y1", "y2"), id = "id", time = "time", n_profiles = 2,
        variance_model = variance_model, random_intercept = TRUE, n_starts = 2,
        seed = 5)
  }
  varying <- fit_with("varying")
  equal <- fit_with("equal")
  expect_identical(varying$n_parameters, 13L)
  expect_identical(equal$n_parameters, 11L)
  expect_gte(varying$log_likelihood, equal$log_likelihood - 1e-6)
  expect_gt(equal$log_likelihood, equal$baseline$log_likelihood)
  variances <- get_results(equal, "profiles")
  expect_equal(subset(variances, profile == 1)$variance,
               subset(variances, profile == 2)$variance, tolerance = 1e-12)
  expect_false("responses" %in% names(get_results(equal, "all")))
})

test_that("a variance is its bound plus the exponential of its parameter", {
  data <- subset(rt_data, id <= 60)
  bounded <- rt_design(data)
  bounded$spec$min_variance <- 0.3
  theta <- rt_theta(rt_truth) + 0.1
  log_variances <- grep("^log_variance", names(theta))
  expect_equal(.lta_ri_unpack(theta, 2L, bounded$spec)$variance[, 4L],
               0.3 + exp(unname(theta[log_variances])), tolerance = 1e-12)
  at <- .lta_ri_at(theta, bounded, .quadrature_rule(61L), 2L)
  expect_equal(unname(at$evaluation$unit_scores),
               unname(rt_numeric_scores(theta, bounded, at$grid)), tolerance = 1e-6)
  # The same variances written without a bound give the same likelihood.
  free <- theta
  free[log_variances] <- log(0.3 + exp(theta[log_variances]))
  expect_equal(.lta_ri_at(free, rt_design(data), .quadrature_rule(61L), 2L)$log_likelihood,
               at$log_likelihood, tolerance = 1e-10)
  # A profile on one value: the likelihood stays finite at the bound.
  spike <- theta
  spike[log_variances] <- -700
  expect_true(is.finite(.lta_ri_at(spike, bounded, .quadrature_rule(61L),
                                   2L)$log_likelihood))
})

test_that("a profile on a tied value ends at the bound and is reported", {
  skip_on_cran()
  # A score with a ceiling that a fifth of the responses reach.
  tied <- within(rt_data, y1 <- pmin(round(2 * y1), 2))
  expect_gt(mean(tied$y1 == 2), 0.15)
  fit_with <- function(...) {
    lta(tied, vars = c("c1", "y1"), id = "id", time = "time", n_profiles = 2,
        count = "c1", random_intercept = TRUE, n_starts = 6, seed = 1, ...)
  }
  # A fit on the bound can also be reported as not converged: every warning
  # is collected and the one that names the bound is asserted.
  raised <- character()
  floored <- withCallingHandlers(
    fit_with(min_variance = 1e-4),
    warning = function(condition) {
      raised <<- c(raised, class(condition)[1L])
      invokeRestart("muffleWarning")
    })
  expect_true("latents_boundary" %in% raised)
  expect_true(floored$variance_boundary)
  expect_true(floored$boundary)
  expect_equal(min(get_results(floored, "profiles")$variance), 1e-4, tolerance = 1e-3)
  expect_true(all(is.na(get_results(floored, "profiles")$standard_error)))
  equal <- fit_with(variance_model = "equal")
  expect_false(equal$variance_boundary)
  expect_lt(equal$log_likelihood, floored$log_likelihood)
})

test_that("what the random intercept does not take is refused by class", {
  fit_with <- function(..., data = rt_data, categorical = "b1") {
    lta(data, vars = rt_items, id = "id", time = "time", n_profiles = 2,
        categorical = categorical, ordinal = "o1", count = "c1",
        random_intercept = TRUE, n_starts = 1, ...)
  }
  expect_error(fit_with(covariance_model = "full"), class = "latents_bad_argument")
  expect_error(fit_with(model = "EEI"), class = "latents_bad_argument")
  expect_error(fit_with(count_model = "negative_binomial"),
               class = "latents_bad_argument")
  # A nominal indicator with more than two categories has no single logit.
  expect_error(lta(rt_data, vars = c("b1", "o1"), id = "id", time = "time",
                   n_profiles = 2, categorical = c("b1", "o1"),
                   random_intercept = TRUE, n_starts = 1),
               class = "latents_bad_data")
  expect_error(get_results(rt_fit, "nonsense"), class = "latents_bad_argument")
  binary <- lta(rt_data, vars = c("b1", "c1"), id = "id", time = "time",
                n_profiles = 2, categorical = "b1", count = "c1",
                random_intercept = TRUE, n_starts = 1, max_iter = 0)
  expect_error(get_results(binary, "profiles"), class = "latents_bad_argument")
})
