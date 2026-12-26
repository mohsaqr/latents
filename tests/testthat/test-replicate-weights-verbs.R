# Replicate weights of mixture_regression(), lta() and fmm()
# (`replicate_weights`, `replicate_scale`), the replicate covariance in
# vcov(), confint(), summary() and the result tables, and the sampling design
# of the enumeration verbs. The covariance is
# sum_r scale_r (theta_r - theta)(theta_r - theta)', each refit's classes
# matched to the fit's. Mplus 9.1.1 refuses replicate weights with
# TYPE = MIXTURE, so the outside reference is the survey package: the
# comparisons are in tests/equivalence/test-replicate-weights-verbs.R.

# Delete-a-group jackknife weights: the units of group g have weight zero in
# replicate g, the others their weight times G / (G - 1); the scale is
# (G - 1) / G.
jackknife_groups <- 8L
jackknife_columns <- sprintf("rw%02d", seq_len(jackknife_groups))
jackknife_scale <- (jackknife_groups - 1L) / jackknife_groups
with_jackknife <- function(data, weight, unit) {
  group <- (match(unit, unique(unit)) - 1L) %% jackknife_groups + 1L
  columns <- vapply(seq_len(jackknife_groups), \(g) {
    ifelse(group == g, 0, data[[weight]] * jackknife_groups / (jackknife_groups - 1L))
  }, numeric(nrow(data)))
  colnames(columns) <- jackknife_columns
  cbind(data, columns)
}

replicate_regression_data <- function(seed = 3L) {
  withr::with_seed(seed, {
    n <- 96L
    class <- sample(1:2, n, replace = TRUE)
    x <- stats::rnorm(n)
    data <- data.frame(x = x, w = stats::runif(n, 0.5, 2), inside = stats::runif(n) < 0.7,
                       stratum = rep(c("a", "b", "c"), each = 32L),
                       y = c(-1, 2)[class] + c(0.8, -0.4)[class] * x + stats::rnorm(n, sd = 0.5),
                       y1 = c(0, 3)[class] + stats::rnorm(n),
                       y2 = c(0, 3)[class] + stats::rnorm(n))
    with_jackknife(data, "w", seq_len(n))
  })
}

test_that("a one-class regression has the jackknife covariance of its weighted regressions, in every table", {
  data <- replicate_regression_data()
  fit <- mixture_regression(y ~ x, data, n_classes = 1, weights = "w", tol = 1e-12,
                            replicate_weights = jackknife_columns,
                            replicate_scale = jackknife_scale)
  # By hand: weighted least squares under each set of weights.
  weighted <- \(w) unname(stats::lm.wfit(cbind(1, data$x), data$y, w)$coefficients)
  full <- weighted(data$w)
  deviations <- vapply(jackknife_columns, \(column) weighted(data[[column]]) - full, numeric(2))
  by_hand <- jackknife_scale * tcrossprod(deviations)
  covariance <- vcov(fit)
  expect_equal(unname(covariance[1:2, 1:2]), by_hand, tolerance = 1e-8)
  expect_identical(fit$inference$vcov_type, "replicate")
  errors <- sqrt(diag(covariance))
  expect_equal(as.data.frame(get_results(fit, "coefficients"))$std_error, unname(errors[1:2]),
               tolerance = 1e-12)
  expect_equal(as.data.frame(summary(fit))$std_error, unname(errors[1:2]), tolerance = 1e-12)
  intervals <- confint(fit)
  expect_equal(unname(intervals[, 2L] - intervals[, 1L]),
               unname(2 * stats::qnorm(0.975) * errors), tolerance = 1e-10)
  expect_output(print(fit), "8 sets of replicate weights; replicate standard errors")
  # The design-based covariance is the replicates'; no other is formed.
  expect_identical(vcov(fit, type = "robust"), covariance)
  expect_error(vcov(fit, type = "observed"), class = "latents_bad_argument")
  expect_error(get_results(fit, "coefficients", vcov_type = "opg"),
               class = "latents_bad_argument")
  # The scale multiplies the covariance.
  doubled <- mixture_regression(y ~ x, data, n_classes = 1, weights = "w", tol = 1e-12,
                                replicate_weights = jackknife_columns,
                                replicate_scale = 2 * jackknife_scale)
  expect_equal(vcov(doubled), 2 * covariance, tolerance = 1e-12)
})

test_that("a two-class regression keeps its estimates and matches every replicate's classes", {
  data <- replicate_regression_data()
  plain <- mixture_regression(y ~ x, data, n_classes = 2, weights = "w", n_starts = 3, seed = 1)
  fit <- mixture_regression(y ~ x, data, n_classes = 2, weights = "w", n_starts = 3, seed = 1,
                            replicate_weights = jackknife_columns,
                            replicate_scale = jackknife_scale)
  expect_identical(coef(fit), coef(plain))
  replicates <- fit$design$replicates
  expect_identical(dimnames(replicates), list(jackknife_columns, names(coef(plain))))
  # Every replicate is a small move from the fit: none has its classes swapped.
  expect_lt(max(abs(sweep(replicates, 2L, coef(plain)))), 1)
  expect_equal(vcov(fit), jackknife_scale * crossprod(sweep(replicates, 2L, coef(plain))),
               tolerance = 1e-12)
  # The jackknife is close to the sandwich it linearizes to.
  expect_equal(sqrt(diag(vcov(fit))), sqrt(diag(vcov(plain))), tolerance = 0.35)
  # A refit with its classes in the other order is put back in the fit's.
  swapped <- plain
  swapped$params <- .mixture_permute(plain$spec, plain$params, 2:1)
  swapped$expectation$tau <- plain$expectation$tau[, 2:1]
  expect_false(isTRUE(all.equal(coef(swapped), coef(plain))))
  expect_equal(c(.mixture_replicate_estimates(swapped, plain)), coef(plain), tolerance = 1e-12)
  expect_identical(attr(.mixture_replicate_estimates(swapped, plain), "agreement"), 1)
  # A subpopulation is fitted from its rows under the replicate weights.
  domain <- mixture_regression(y ~ x, data, n_classes = 1, weights = "w",
                               subpopulation = "inside", replicate_weights = jackknife_columns,
                               replicate_scale = jackknife_scale)
  alone <- mixture_regression(y ~ x, subset(data, inside), n_classes = 1, weights = "w",
                              replicate_weights = jackknife_columns,
                              replicate_scale = jackknife_scale)
  expect_equal(vcov(domain), vcov(alone), tolerance = 1e-10)
  expect_identical(sum(domain$design$sizes), nrow(data))
})

test_that("a growth mixture reports its replicate covariance and refuses the bootstrap", {
  data <- withr::with_seed(4L, {
    persons <- 48L
    class <- sample(1:2, persons, replace = TRUE)
    data <- data.frame(id = rep(seq_len(persons), each = 4L), t = rep(0:3, persons))
    data$y <- c(0, 3)[class[data$id]] + c(0.5, -0.5)[class[data$id]] * data$t +
      stats::rnorm(persons, sd = 0.5)[data$id] + stats::rnorm(nrow(data), sd = 0.5)
    data$w <- stats::runif(persons, 0.5, 2)[data$id]
    with_jackknife(data, "w", data$id)
  })
  growth <- function(...) mixture_regression(y ~ t, data, n_classes = 2, id = "id",
                                             class_level = "group", random = ~1,
                                             weights = "w", n_starts = 2, seed = 1, ...)
  plain <- growth()
  fit <- growth(replicate_weights = jackknife_columns, replicate_scale = jackknife_scale)
  expect_s3_class(fit, "latents_growth_mixture")
  expect_identical(coef(fit), coef(plain))
  expect_identical(fit$inference$vcov_type, "replicate")
  expect_equal(vcov(fit), jackknife_scale *
                 crossprod(sweep(fit$design$replicates, 2L, coef(plain))), tolerance = 1e-12)
  table <- parameter_inference(fit)
  expect_identical(attr(table, "vcov_type"), "replicate")
  coefficients <- subset(as.data.frame(table), block == "coefficient")
  expect_equal(coefficients$standard_error,
               unname(sqrt(diag(vcov(fit)))[grep("^coefficient", names(coef(fit)))]),
               tolerance = 1e-8)
  expect_error(parameter_inference(fit, method = "bootstrap", iter = 2),
               class = "latents_bad_argument")
  expect_error(parameter_inference(fit, vcov_type = "observed"),
               class = "latents_bad_argument")
})

replicate_transition_data <- function(seed = 5L, n_profiles = 2L) {
  withr::with_seed(seed, {
    persons <- 120L
    first <- sample(seq_len(n_profiles), persons, replace = TRUE)
    second <- ifelse(stats::runif(persons) < 0.75, first,
                     sample(seq_len(n_profiles), persons, replace = TRUE))
    state <- c(first, second)
    data <- data.frame(id = rep(seq_len(persons), 2L), time = rep(1:2, each = persons),
                       weight = rep(stats::runif(persons, 0.5, 2), 2L),
                       stratum = rep(rep(c("a", "b", "c"), each = 40L), 2L),
                       inside = rep(stats::runif(persons) < 0.7, 2L))
    data$y1 <- c(0, 3, 6)[state] + stats::rnorm(2L * persons)
    data$y2 <- c(0, 3, 0)[state] + stats::rnorm(2L * persons)
    data$u <- as.integer(stats::runif(2L * persons) < c(0.2, 0.8, 0.5)[state])
    with_jackknife(data, "weight", data$id)
  })
}

test_that("a transition fit reports its replicate covariance in vcov() and its tables", {
  data <- replicate_transition_data()
  transition <- function(...) lta(data, c("y1", "u"), id = "id", n_profiles = 2,
                                  time = "time", categorical = "u", n_starts = 2, seed = 1,
                                  weights = "weight", ...)
  plain <- transition()
  fit <- transition(replicate_weights = jackknife_columns, replicate_scale = jackknife_scale)
  expect_identical(coef(fit), coef(plain))
  covariance <- vcov(fit)
  expect_identical(rownames(covariance), names(coef(fit)))
  expect_equal(covariance, jackknife_scale *
                 crossprod(sweep(fit$design$replicates, 2L, coef(plain))), tolerance = 1e-12)
  expect_equal(sqrt(diag(covariance)), sqrt(diag(vcov(plain))), tolerance = 0.5)
  table <- parameter_inference(fit)
  expect_identical(attr(table, "vcov_type"), "replicate")
  logits <- grep("^(transition|initial)\\.", names(coef(fit)), value = TRUE)
  expect_equal(sort(as.data.frame(table)$standard_error),
               sort(unname(sqrt(diag(covariance))[logits])), tolerance = 1e-12)
  expect_equal(sort(as.data.frame(get_results(fit, "transition_coefficients"))$standard_error),
               sort(unname(sqrt(diag(covariance))[grep("^transition", logits, value = TRUE)])),
               tolerance = 1e-12)
  expect_output(print(fit), "8 sets of replicate weights")
  expect_error(vcov(fit, type = "observed"), class = "latents_unsupported_weights")
  expect_error(parameter_inference(fit, method = "bootstrap", iter = 2),
               class = "latents_bad_argument")
  # A subpopulation: fitted from its persons, every person in the design.
  domain <- transition(subpopulation = "inside", replicate_weights = jackknife_columns,
                       replicate_scale = jackknife_scale)
  expect_identical(sum(domain$design$sizes), 120L)
  expect_lt(domain$n_groups, 120L)
  expect_true(all(is.finite(diag(vcov(domain)))))
})

test_that("reordering a transition fit's profiles leaves its likelihood", {
  data <- replicate_transition_data(n_profiles = 3L)
  fit <- lta(data, c("y1", "y2"), id = "id", n_profiles = 3, time = "time", n_starts = 3,
             seed = 1, weights = "weight")
  theta <- stats::setNames(.lta_theta(fit), .lta_names(fit))
  likelihood <- function(values) {
    .lta_expectation(fit$x, fit$codes, fit$layout, fit$designs,
                     .lta_unpack(unname(values[names(theta)]), fit), fit$occasion_of_row,
                     unname(fit$sampling_weights), fit$extra_data,
                     isTRUE(fit$perfect))$log_likelihood
  }
  moved <- .lta_reorder_coefficients(theta, c(2L, 3L, 1L))
  expect_setequal(names(moved), names(theta))
  expect_false(isTRUE(all.equal(moved[names(theta)], theta)))
  expect_equal(likelihood(moved), likelihood(theta), tolerance = 1e-10)
  # The inverse order puts every coefficient back.
  expect_equal(.lta_reorder_coefficients(moved, c(3L, 1L, 2L))[names(theta)], theta,
               tolerance = 1e-12)
  expect_identical(.lta_reorder_coefficients(theta, 1:3), theta)
  expect_error(.lta_reorder_coefficients(c(theta, ordinal_location.all.profile_1.o = 0),
                                         c(2L, 3L, 1L)))
})

replicate_factor_data <- function(seed = 9L) {
  withr::with_seed(seed, {
    n <- 120L
    score <- stats::rnorm(n)
    profile <- sample(1:2, n, replace = TRUE)
    data <- as.data.frame(vapply(1:4, \(j) c(0, 3)[profile] + 0.7 * score +
                                   stats::rnorm(n, sd = 0.6), numeric(n)))
    names(data) <- paste0("v", 1:4)
    data$u1 <- as.integer(score + stats::rlogis(n) > 0)
    data$u2 <- as.integer(score + stats::rlogis(n) > 0)
    data$u3 <- as.integer(score + stats::rlogis(n) > 0)
    data$w <- stats::runif(n, 0.5, 2)
    data$stratum <- rep(c("a", "b", "c"), each = 40L)
    data$inside <- stats::runif(n) < 0.7
    with_jackknife(data, "w", seq_len(n))
  })
}

test_that("the estimates under replicate weights move with the profiles of align_labels()", {
  # Codex review of 2026-12-24, finding 1: the profiles were reordered and the
  # replicates' columns were not, so the replicate covariance subtracted one
  # profile's estimates from another's.
  data <- withr::with_seed(11, {
    n <- 240L
    profile <- rep(1:3, each = n / 3L)
    score <- stats::rnorm(n)
    data <- as.data.frame(vapply(1:5, \(j) c(0, 3, 6)[profile] * (j < 3) +
                                   c(0.9, 0.5, 0.2)[profile] * score +
                                   stats::rnorm(n, sd = 0.6), numeric(n)))
    names(data) <- paste0("v", 1:5)
    data$w <- stats::runif(n, 0.5, 2)
    with_jackknife(data, "w", seq_len(n))
  })
  fit <- quietly(fmm(data, paste0("v", 1:5), 3, loadings = "varying", n_starts = 3, seed = 1,
                     weights = "w", replicate_weights = jackknife_columns,
                     replicate_scale = jackknife_scale))
  order <- c(3L, 1L, 2L)
  aligned <- align_labels(fit, .multilpa_permute_profiles(fit, order))
  expect_equal(unname(aligned$means), unname(fit$means[order, ]))
  errors <- function(x, name) {
    table <- as.data.frame(get_results(x, name))
    split(table$standard_error, table$profile)
  }
  before <- errors(fit, "loadings")
  expect_true(all(is.finite(unlist(before))))
  # New profile j is old profile order[j], with its standard errors.
  expect_equal(unname(errors(aligned, "loadings")), unname(before[order]), tolerance = 1e-10)
  moved <- sub("profile_9", "profile_2", sub("profile_2", "profile_3", sub(
    "profile_3", "profile_1", sub("profile_1", "profile_9", names(coef(fit))))))
  expect_setequal(moved, names(coef(aligned)))
  expect_equal(unname(vcov(aligned)[moved, moved]), unname(vcov(fit)), tolerance = 1e-10)
  # The estimation scale: a logit against the last profile is against the new
  # last profile, as the replicates' own probabilities give it.
  design <- aligned$design
  share <- function(j) design$replicates[, sprintf("profile.probability.profile_%d.group_class_1", j)]
  for (j in 1:2) {
    expect_equal(design$replicates_unconstrained[, sprintf("profile.logit.profile_%d.group_class_1", j)],
                 log(share(j) / share(3)), tolerance = 1e-10)
  }
  expect_identical(colnames(design$replicates), names(coef(aligned)))
})

test_that("a factor mixture of continuous indicators takes replicate weights", {
  data <- replicate_factor_data()
  vars <- paste0("v", 1:4)
  plain <- fmm(data, vars, 2, n_starts = 2, seed = 1, weights = "w")
  fit <- fmm(data, vars, 2, n_starts = 2, seed = 1, weights = "w",
             replicate_weights = jackknife_columns, replicate_scale = jackknife_scale)
  expect_identical(coef(fit), coef(plain))
  table <- parameter_inference(fit)
  expect_identical(attr(table, "vcov_type"), "replicate")
  expect_identical(vcov(fit), attr(table, "covariance"))
  expect_equal(unname(sqrt(diag(vcov(fit)))), table$standard_error, tolerance = 1e-12)
  expect_output(print(fit), "8 sets of replicate weights")
  expect_equal(vcov(fit), jackknife_scale *
                 crossprod(sweep(fit$design$replicates, 2L, coef(plain))), tolerance = 1e-12)
  # The engines without sampling weights have no replicate weights.
  items <- c("u1", "u2", "u3")
  expect_error(fmm(data, items, 1, categorical = items, weights = "w",
                   replicate_weights = jackknife_columns, replicate_scale = jackknife_scale),
               class = "latents_bad_argument")
})

test_that("a profile model's replicate covariance is on both scales and in confint()", {
  data <- replicate_regression_data()
  fit <- lpa(data, c("y1", "y2"), 2, model = "VVI", weights = "w", n_starts = 2, seed = 1,
             replicate_weights = jackknife_columns, replicate_scale = jackknife_scale)
  natural <- vcov(fit)
  estimation <- vcov(fit, scale = "unconstrained")
  expect_identical(natural, attr(parameter_inference(fit), "covariance"))
  expect_identical(dim(estimation), c(9L, 9L))
  expect_true(all(rownames(estimation) %in% names(coef(fit, scale = "unconstrained"))))
  expect_equal(estimation, t(estimation), tolerance = 1e-14)
  # Means are the same coordinates on both scales.
  means <- grep("mean", rownames(estimation), value = TRUE)
  expect_equal(estimation[means, means], natural[means, means], tolerance = 1e-12)
  # A log variance moves by the variance's relative move, to first order.
  variance <- sub("log_variance", "variance", grep("log_variance", rownames(estimation),
                                                   value = TRUE), fixed = TRUE)
  expect_equal(unname(sqrt(diag(estimation))[sub("variance", "log_variance", variance,
                                                 fixed = TRUE)]),
               unname(sqrt(diag(natural))[variance] / coef(fit)[variance]), tolerance = 0.3)
  table <- parameter_inference(fit)
  intervals <- confint(fit)
  expect_equal(unname(intervals[, 1L]), table$conf_low, tolerance = 1e-12)
  expect_equal(unname(intervals[, 2L]), table$conf_high, tolerance = 1e-12)
})

test_that("replicate weights are refused without what they need, by class", {
  data <- replicate_regression_data()
  regression <- \(...) mixture_regression(y ~ x, data, n_classes = 1, ...)
  expect_error(regression(weights = "w", replicate_weights = jackknife_columns),
               class = "latents_bad_argument")
  expect_error(regression(replicate_weights = jackknife_columns, replicate_scale = 1),
               class = "latents_bad_argument")
  expect_error(regression(weights = "w", replicate_scale = 1), class = "latents_bad_argument")
  expect_error(regression(weights = "w", replicate_weights = jackknife_columns,
                          replicate_scale = 1, strata = "stratum"),
               class = "latents_bad_argument")
  expect_error(regression(weights = "w", replicate_weights = jackknife_columns,
                          replicate_scale = 1, vcov_type = "none"),
               class = "latents_bad_argument")
  expect_error(regression(weights = "w", replicate_weights = jackknife_columns,
                          replicate_scale = 1, vcov_type = "observed"),
               class = "latents_bad_argument")
  # A replicate that cannot be fitted stops the fit: no variance from fewer.
  broken <- data
  broken$rw03[[1L]] <- NA_real_
  expect_error(mixture_regression(y ~ x, broken, n_classes = 1, weights = "w",
                                  replicate_weights = jackknife_columns,
                                  replicate_scale = jackknife_scale),
               class = "latents_replicate_failed")
  transitions <- replicate_transition_data()
  transition <- \(...) lta(transitions, c("y1", "y2"), id = "id", n_profiles = 2,
                           time = "time", n_starts = 2, seed = 1, weights = "weight",
                           replicate_weights = jackknife_columns,
                           replicate_scale = jackknife_scale, ...)
  expect_error(transition(cluster = "stratum"), class = "latents_bad_argument")
  expect_error(transition(strata = "stratum"), class = "latents_bad_argument")
  expect_error(transition(covariance_model = "full"), class = "latents_bad_argument")
  transitions$o <- transitions$u + 1L
  expect_error(lta(transitions, c("y1", "o"), id = "id", n_profiles = 2, time = "time",
                   ordinal = "o", n_starts = 2, seed = 1, weights = "weight",
                   replicate_weights = jackknife_columns, replicate_scale = jackknife_scale),
               class = "latents_bad_argument")
  expect_error(lta(transitions, c("y1", "y2"), id = "id", n_profiles = 2, time = "time",
                   replicate_weights = jackknife_columns, replicate_scale = jackknife_scale),
               class = "latents_bad_argument")
})

test_that("a fit without replicate weights is what it was", {
  data <- replicate_regression_data()
  weighted <- mixture_regression(y ~ x, data, n_classes = 2, weights = "w", n_starts = 3,
                                 seed = 1)
  expect_identical(weighted$inference$vcov_type, "robust")
  expect_null(weighted$design)
  expect_false(.latents_has_replicates(weighted))
  stratified <- mixture_regression(y ~ x, data, n_classes = 2, weights = "w", n_starts = 3,
                                   seed = 1, strata = "stratum")
  expect_identical(stratified$inference$vcov_type, "robust")
  expect_null(stratified$design$replicates)
  # `slope_on_intercept` (1.8.11) is appended after them.
  expect_identical(utils::tail(names(formals(mixture_regression)), 6L),
                   c("strata", "fpc", "subpopulation", "replicate_weights",
                     "replicate_scale", "slope_on_intercept"))
  expect_identical(utils::tail(names(formals(lta)), 5L),
                   c("subpopulation", "estimator", "...", "replicate_weights",
                     "replicate_scale"))
  # `group_covariates` and `distribution` are appended after them.
  expect_identical(utils::tail(names(formals(fmm)), 7L),
                   c("strata", "fpc", "subpopulation", "replicate_weights",
                     "replicate_scale", "group_covariates", "distribution"))
})

test_that("the enumeration verbs of transition, factor and regression mixtures take a design", {
  transitions <- replicate_transition_data()
  grid <- enumerate_classes(transitions, c("y1", "y2"), id = "id", time = "time",
                            n_profiles = 2:3, n_group_classes = 1, strata = "stratum",
                            subpopulation = "inside", n_starts = 2, seed = 1)
  candidate <- get_candidate(grid, "profiles2_groups1")
  direct <- lta(transitions, c("y1", "y2"), id = "id", time = "time", n_profiles = 2,
                strata = "stratum", subpopulation = "inside", n_starts = 2, seed = 1)
  expect_identical(candidate$design$sizes, c(a = 40L, b = 40L, c = 40L))
  expect_identical(candidate$design$subpopulation, "inside")
  expect_equal(coef(candidate), coef(direct), tolerance = 1e-8)
  expect_equal(parameter_inference(candidate)$standard_error,
               parameter_inference(direct)$standard_error, tolerance = 1e-6)
  expect_error(enumerate_classes(transitions, c("y1", "y2"), id = "id", time = "time",
                                 n_profiles = 2, n_group_classes = 1:2, strata = "stratum",
                                 n_starts = 2, seed = 1), class = "latents_bad_argument")
  expect_error(enumerate_classes(transitions, c("y1", "y2"), id = "id", time = "time",
                                 n_profiles = 2, n_group_classes = 1, strata = "nowhere",
                                 n_starts = 2, seed = 1), class = "latents_bad_argument")
  expect_error(enumerate_classes(transitions, c("y1", "y2"), id = "id", time = "time",
                                 n_profiles = 2, n_group_classes = 1, weights = "weight",
                                 replicate_weights = jackknife_columns,
                                 replicate_scale = jackknife_scale, n_starts = 2, seed = 1),
               class = "latents_bad_argument")
  factors <- replicate_factor_data()
  vars <- paste0("v", 1:4)
  models <- enumerate_fmm(factors, vars, n_profiles = 1:2, strata = "stratum",
                          subpopulation = "inside", n_starts = 2, seed = 1)
  alone <- enumerate_fmm(subset(factors, inside), vars, n_profiles = 1:2, strata = "stratum",
                         n_starts = 2, seed = 1)
  chosen <- get_candidate(models, "profiles2")
  expect_identical(sum(chosen$design$sizes), nrow(factors))
  expect_identical(chosen$design$subpopulation, "inside")
  expect_equal(coef(chosen), coef(get_candidate(alone, "profiles2")), tolerance = 1e-10)
  expect_true(all(is.finite(parameter_inference(chosen)$standard_error)))
  regressions <- replicate_regression_data()
  cells <- enumerate_regressions(y ~ x, regressions, n_classes = 1:2, strata = "stratum",
                                 subpopulation = "inside", n_starts = 3, seed = 1)
  cell <- cells$fits[[2L]]
  fitted <- mixture_regression(y ~ x, regressions, n_classes = 2, strata = "stratum",
                               subpopulation = "inside", n_starts = 3, seed = 1)
  expect_identical(sum(cell$design$sizes), nrow(regressions))
  expect_equal(coef(cell), coef(fitted), tolerance = 1e-10)
  expect_equal(vcov(cell), vcov(fitted), tolerance = 1e-8)
  expect_error(enumerate_regressions(y ~ x, regressions, n_classes = 1:2, weights = "w",
                                     replicate_weights = jackknife_columns,
                                     replicate_scale = jackknife_scale),
               class = "latents_bad_argument")
  expect_error(enumerate_classes(regressions, c("y1", "y2"), id = NULL, n_profiles = 1:2,
                                 weights = "w", replicate_weights = jackknife_columns,
                                 replicate_scale = jackknife_scale),
               class = "latents_bad_argument")
})

# The replicates start from the full-sample estimates (one start, continued
# to convergence): a replicate under the full-sample weights is then the fit
# itself, which places the start in the right coordinates in every engine.
same_weights <- function(data, weight) {
  data$same <- data[[weight]]
  data
}

test_that("every replicate starts from the full-sample estimates, in every verb", {
  columns <- c(jackknife_columns, "same")
  returns_the_fit <- function(fit, tolerance = 1e-5) {
    design <- fit$design
    expect_identical(design$replicate_start,
                     stats::setNames(rep("estimates", length(columns)), columns))
    expect_identical(design$replicates_far, character())
    expect_identical(names(design$replicate_agreement), columns)
    expect_gt(min(design$replicate_agreement), 0.85)
    expect_equal(design$replicate_agreement[["same"]], 1, tolerance = 1e-3)
    expect_equal(design$replicates["same", ], coef(fit)[colnames(design$replicates)],
                 tolerance = tolerance)
  }
  regression <- same_weights(replicate_regression_data(), "w")
  returns_the_fit(mixture_regression(y ~ x, regression, n_classes = 2, weights = "w",
                                     n_starts = 3, seed = 1, replicate_weights = columns,
                                     replicate_scale = jackknife_scale))
  returns_the_fit(lpa(regression, c("y1", "y2"), 2, model = "VVI", weights = "w", n_starts = 2,
                      seed = 1, replicate_weights = columns, replicate_scale = jackknife_scale))
  factors <- same_weights(replicate_factor_data(), "w")
  returns_the_fit(fmm(factors, paste0("v", 1:4), 2, n_starts = 2, seed = 1, weights = "w",
                      replicate_weights = columns, replicate_scale = jackknife_scale))
  items <- withr::with_seed(31L, {
    n <- 200L
    class <- sample(1:2, n, replace = TRUE)
    data <- as.data.frame(vapply(c(0.15, 0.2, 0.25, 0.1), \(low) {
      as.integer(stats::runif(n) < c(low, 1 - low)[class])
    }, integer(n)))
    names(data) <- paste0("b", 1:4)
    data$w <- stats::runif(n, 0.5, 2)
    same_weights(with_jackknife(data, "w", seq_len(n)), "w")
  })
  returns_the_fit(lca(items, paste0("b", 1:4), 2, n_starts = 2, seed = 1, weights = "w",
                      replicate_weights = columns, replicate_scale = jackknife_scale),
                  tolerance = 1e-3)
  transitions <- same_weights(replicate_transition_data(), "weight")
  returns_the_fit(lta(transitions, c("y1", "u"), id = "id", n_profiles = 2, time = "time",
                      categorical = "u", n_starts = 2, seed = 1, weights = "weight",
                      replicate_weights = columns, replicate_scale = jackknife_scale))
  # Nothing is left for a later fit to start from.
  expect_null(.latents_replicate_state$fit)
  expect_null(.latents_replicate_warm("multilpa"))
})

test_that("a replicate's start is offered to the fit's own engine only, and once", {
  data <- replicate_regression_data()
  fit <- lpa(data, c("y1", "y2"), 2, weights = "w", n_starts = 2, seed = 1)
  taken <- .latents_replicate_refit(fit, \(column) {
    expect_null(.latents_replicate_warm("latents_mixture_regression"))
    expect_identical(.latents_replicate_warm("multilpa"), fit)
    .latents_replicate_taken()
    expect_null(.latents_replicate_warm("multilpa"))
    list(converged = TRUE, column = column)
  }, "rw01")
  expect_identical(taken, list(fit = list(converged = TRUE, column = "rw01"), warm = TRUE))
  expect_identical(.latents_replicate_refit(fit, identity, "rw01"),
                   list(fit = "rw01", warm = FALSE))
  expect_error(.latents_replicate_refit(fit, \(column) stop("no fit"), "rw01"), "no fit")
  # A start from the estimates that does not converge is followed by the
  # fit's own starts, which find no offer.
  calls <- 0L
  again <- .latents_replicate_refit(fit, \(column) {
    calls <<- calls + 1L
    offered <- !is.null(.latents_replicate_warm("multilpa"))
    if (offered) .latents_replicate_taken()
    list(converged = !offered, offered = offered)
  }, "rw01")
  expect_identical(calls, 2L)
  expect_identical(again, list(fit = list(converged = TRUE, offered = FALSE), warm = FALSE))
  expect_null(.latents_replicate_state$fit)
  # Another model's fit is not a start: other indicators, another size.
  other <- .latents_replicate_refit(fit, \(column) {
    lpa(data, c("y1", "y2"), 3, weights = column, n_starts = 2, seed = 1)
  }, "rw01")
  expect_false(other$warm)
  expect_identical(nrow(other$fit$means), 3L)
})

test_that("replicates far from the full-sample fit are counted in a classed warning", {
  expect_identical(.latents_replicate_far(c(1, 0.84, NA, 0.86, 0.85, 0.5)),
                   c(FALSE, TRUE, FALSE, FALSE, FALSE, TRUE))
  expect_identical(.latents_replicate_far(numeric()), logical())
  data <- replicate_regression_data()
  fit <- lpa(data, c("y1", "y2"), 2, weights = "w", n_starts = 2, seed = 1,
             replicate_weights = jackknife_columns, replicate_scale = jackknife_scale)
  expect_identical(fit$design$replicates_far, character())
  # Replicates 3 and 6 classify the units otherwise than the fit.
  estimates <- function(agreement) function(replicate, fit) {
    row <- match(replicate$column %||% NA_character_, jackknife_columns)
    structure(c(a = 1, b = -2) + if (is.na(row)) 0 else row / 100,
              agreement = if (is.na(row)) 1 else agreement[[row]])
  }
  refit <- \(column) list(converged = TRUE, column = column)
  apart <- c(1, 0.99, 0.6, 0.97, 1, 0.71, 0.9, 1)
  expect_warning(design <- .latents_replicate_design(fit, jackknife_columns, jackknife_scale,
                                                     refit, estimates(apart)),
                 class = "latents_replicate_far")
  expect_identical(design$replicates_far, jackknife_columns[c(3L, 6L)])
  expect_identical(unname(design$replicate_agreement), apart)
  # The mock refit takes no start: the design says so.
  expect_identical(unname(design$replicate_start), rep("starts", 8L))
  expect_warning(.latents_replicate_design(fit, jackknife_columns, jackknife_scale, refit,
                                           estimates(apart)), "2 of 8 replicates")
  # The far replicates are kept in the covariance, as the warning says.
  expect_identical(nrow(design$replicates), 8L)
  expect_no_warning(quiet <- .latents_replicate_design(
    fit, jackknife_columns, jackknife_scale, refit, estimates(rep(0.9, 8L))))
  expect_identical(quiet$replicates_far, character())
  # Estimates that report no agreement are not judged.
  expect_no_warning(unjudged <- .latents_replicate_design(
    fit, jackknife_columns, jackknife_scale, refit, \(replicate, fit) c(a = 1, b = -2)))
  expect_true(all(is.na(unjudged$replicate_agreement)))
})
