# Fixed and equal means, variances and class proportions:
# lpa(constraints = ) with a `parameter` column (R/parameter-constraints.R).
# The comparisons with Mplus, Latent GOLD, mclust, MoEClust and Rmixmod are in
# tests/equivalence/test-constraints-parameters.R; here, the contracts.

skip_on_cran()

profile_data <- function(n = 400L, seed = 11L) {
  set.seed(seed)
  class <- sample(1:2, n, TRUE, prob = c(0.4, 0.6))
  data.frame(a = stats::rnorm(n, c(0, 2)[class], c(1, 1.5)[class]),
             b = stats::rnorm(n, c(0, 2)[class], 1),
             c = stats::rnorm(n, c(1, 3)[class], 1))
}

profile_rules <- data.frame(
  class = c(1, 1, 2, 1, 2, 1, 2),
  parameter = c("mean", "mean", "mean", "variance", "variance", "proportion", "proportion"),
  indicator = c("a", "c", "b", "b", "b", NA, NA),
  value = c(0, NA, NA, 1, 1, NA, NA),
  equal = c(NA, "m", "m", NA, NA, "p", "p"))

fit_profiles <- function(data = profile_data(), constraints = profile_rules, seed = 1L, ...) {
  quietly(lpa(data, c("a", "b", "c"), 2L, constraints = constraints, n_starts = 4L,
              seed = seed, tol = 1e-12, ...))
}

test_that("fixed and equal means, variances and proportions hold exactly", {
  fit <- fit_profiles()
  expect_identical(fit$means["profile_1", "a"], 0)
  expect_identical(fit$means["profile_1", "c"], fit$means["profile_2", "b"])
  expect_identical(unname(fit$variances[, "b"]), c(1, 1))
  expect_identical(unname(fit$profile_probabilities[1L, ]), c(0.5, 0.5))
  # VVI with 2 classes and 3 indicators: 6 means + 6 variances + 1 logit = 13,
  # less a fixed mean, an equality, two fixed variances and the proportion.
  expect_identical(as.integer(fit$n_parameters), 8L)
  table <- get_results(fit, "constraints")
  expect_s3_class(table, "data.frame")
  expect_identical(nrow(table), 7L)
  expect_identical(table$parameter, profile_rules$parameter)
  expect_identical(table$constraint, ifelse(is.na(profile_rules$value), "equal", "fixed"))
  expect_equal(table$estimate[table$parameter == "mean" & table$profile == 1 &
                                table$indicator == "a"], 0)
  expect_output(print(fit), "Constrained parameters: 3 fixed, 4 held equal in 2 sets")
})

test_that("the constrained M-step is the exact conditional maximum", {
  # An equality set of means is the precision-weighted pooled mean; under
  # unequal variances the weights differ from the counts.
  set.seed(3)
  x <- cbind(stats::rnorm(50), stats::rnorm(50, 2))
  posteriors <- cbind(stats::runif(50), 0)
  posteriors[, 2L] <- 1 - posteriors[, 1L]
  table <- data.frame(parameter = "mean", class = c(1L, 2L), indicator = c("a", "b"),
                      value = NA_real_, equal = "s")
  compiled <- latents:::.latents_compile_parameter_constraints(
    table, 2L, c("a", "b"), "varying", 1e-6)
  compiled$centers <- c(0.5, -1)
  variances <- matrix(c(1, 2, 4, 0.5), 2L, 2L)
  solved <- latents:::.latents_constrained_gaussian(x, posteriors, variances, compiled, 1e-6)
  objective <- function(theta) {
    sum(posteriors[, 1L] * (x[, 1L] + 0.5 - theta)^2) / variances[1L, 1L] +
      sum(posteriors[, 2L] * (x[, 2L] - 1 - theta)^2) / variances[2L, 2L]
  }
  best <- stats::optimize(objective, c(-10, 10), tol = 1e-12)$minimum
  expect_equal(solved$means[1L, 1L] + 0.5, best, tolerance = 1e-8)
  expect_equal(solved$means[2L, 2L] - 1, best, tolerance = 1e-8)
  # The free cells keep the unconstrained weighted means.
  expect_equal(solved$means[1L, 2L], sum(posteriors[, 1L] * x[, 2L]) / sum(posteriors[, 1L]))
  # An equality set of variances is the pooled sum of squares over the pooled count.
  table <- data.frame(parameter = "variance", class = c(1L, 2L), indicator = c("a", "a"),
                      value = NA_real_, equal = "v")
  compiled <- latents:::.latents_compile_parameter_constraints(
    table, 2L, c("a", "b"), "varying", 1e-6)
  solved <- latents:::.latents_constrained_gaussian(x, posteriors, variances, compiled, 1e-6)
  means <- crossprod(posteriors, x) / colSums(posteriors)
  pooled <- (sum(posteriors[, 1L] * (x[, 1L] - means[1L, 1L])^2) +
               sum(posteriors[, 2L] * (x[, 1L] - means[2L, 1L])^2)) / nrow(x)
  expect_equal(solved$variances[, 1L], c(pooled, pooled), tolerance = 1e-12)
})

test_that("the likelihood is never above the free model's and EM climbs to it", {
  data <- profile_data()
  fit <- fit_profiles(data)
  free <- quietly(lpa(data, c("a", "b", "c"), 2L, n_starts = 4L, seed = 1L, tol = 1e-12))
  expect_lte(fit$log_likelihood, free$log_likelihood + 1e-8)
  history <- get_results(fit, "starts")
  expect_true(all(history$converged))
  # Every start reaches the same constrained maximum: the constraints pin the
  # classes, so the starts cannot disagree by a relabelling.
  fits <- lapply(1:3, function(seed) fit_profiles(data, seed = seed))
  likelihoods <- vapply(fits, `[[`, numeric(1), "log_likelihood")
  expect_lte(max(likelihoods) - min(likelihoods), 1e-6)
})

test_that("standard errors: a fixed parameter has none, an equal pair shares one", {
  fit <- fit_profiles()
  inference <- parameter_inference(fit)
  expect_setequal(attr(inference, "fixed_by_constraints"), c(
    "measurement.mean.profile_1.a", "measurement.variance.profile_1.b",
    "measurement.variance.profile_2.b", "profile.probability.profile_1.group_class_1",
    "profile.probability.profile_2.group_class_1"))
  error <- function(outcome, term) {
    inference$standard_error[inference$parameter == "mean" & inference$outcome == outcome &
                               inference$term == term]
  }
  expect_equal(error("profile_1", "c"), error("profile_2", "b"), tolerance = 1e-12)
  expect_length(error("profile_1", "a"), 0L)
  profiles <- get_results(fit, "profiles")
  expect_true(is.na(profiles$mean_standard_error[profiles$profile == 1 & profiles$indicator == "a"]))
  expect_identical(nrow(attr(inference, "covariance_unconstrained")),
                   as.integer(fit$n_parameters))
  robust <- parameter_inference(fit, vcov_type = "robust")
  expect_identical(nrow(robust), nrow(inference))
})

test_that("a likelihood-ratio test compares the constrained and the free model", {
  data <- profile_data()
  constrained <- fit_profiles(data)
  free <- quietly(lpa(data, c("a", "b", "c"), 2L, n_starts = 4L, seed = 1L, tol = 1e-12))
  table <- compare_models(constrained, free, test = "lrt")
  expect_identical(table$lr_df[[2L]], 5L)
  expect_error(compare_models(free, constrained, test = "lrt"), class = "latents_bad_nesting")
  fewer <- fit_profiles(data, profile_rules[1:3, ])
  expect_silent(compare_models(constrained, fewer, test = "lrt"))
  expect_error(compare_models(fewer, constrained, test = "lrt"), class = "latents_bad_nesting")
})

test_that("relabelling, refits and the bootstrap keep the constraints with their classes", {
  data <- profile_data()
  fit <- fit_profiles(data)
  swapped <- latents:::.multilpa_permute_profiles(fit, c(2L, 1L))
  constraints <- get_results(swapped, "constraints")
  expect_identical(constraints$profile[constraints$parameter == "mean" &
                                         constraints$indicator == "a"], 2L)
  expect_identical(swapped$means["profile_2", "a"], 0)
  expect_false(latents:::.latents_parameter_constraints_preserved(
    fit$parameter_constraints, c(2L, 1L)))
  aligned <- align_labels(swapped, reference = fit)
  expect_identical(aligned$means["profile_2", "a"], 0)
  # Classes the constraints treat alike may be swapped.
  alike <- data.frame(class = 1:2, parameter = "variance", indicator = "b", value = 1)
  expect_true(latents:::.latents_parameter_constraints_preserved(
    fit_profiles(data, alike)$parameter_constraints, c(2L, 1L)))
  arguments <- latents:::.multilpa_refit_arguments(fit)
  expect_identical(arguments$constraints$parameter, profile_rules$parameter)
  boot <- quietly(parameter_inference(fit, method = "bootstrap", iter = 3L, n_starts = 1L,
                                      seed = 1L))
  expect_false(any(boot$parameter == "mean" & boot$outcome == "profile_1" & boot$term == "a"))
  expect_false(any(boot$parameter == "probability" & boot$level == "profile"))
})

test_that("equal variances constrain the shared variance; missing values are integrated out", {
  data <- profile_data()
  data$a[seq(1, 400, by = 9)] <- NA
  rules <- data.frame(class = c(1, 2, 1, 1), parameter = c("variance", "variance", "mean", "mean"),
                      indicator = c("a", "c", "a", "b"), value = NA,
                      equal = c("v", "v", "q", "q"))
  fit <- fit_profiles(data, rules, model = "EEI", missing = "fiml")
  expect_identical(fit$variances[, "a"], fit$variances[, "c"])
  expect_identical(fit$means["profile_1", "a"], fit$means["profile_1", "b"])
  # EEI: 6 means + 3 variances + 1 logit = 10, less two equalities.
  expect_identical(as.integer(fit$n_parameters), 8L)
  inference <- parameter_inference(fit)
  shared <- inference$standard_error[inference$parameter == "variance"]
  expect_equal(shared[[1L]], shared[[3L]], tolerance = 1e-12)
})

test_that("response probabilities are constrained beside continuous indicators", {
  set.seed(5)
  n <- 400L
  class <- sample(1:2, n, TRUE)
  data <- data.frame(y = stats::rnorm(n, c(0, 2)[class]),
                     u = as.integer(stats::runif(n) < c(0.2, 0.8)[class]))
  rules <- data.frame(class = 1, parameter = "probability", indicator = "u", category = "1",
                      value = 0.2)
  fit <- quietly(lpa(data, c("y", "u"), 2L, categorical = "u", constraints = rules,
                     n_starts = 4L, seed = 1L, tol = 1e-12))
  expect_identical(fit$response_probabilities$u["profile_1", "1"], 0.2)
  expect_identical(as.integer(fit$n_parameters), 6L)
  responses <- get_results(fit, "responses")
  expect_true(all(is.na(responses$probability_standard_error[responses$profile == 1])))
})

test_that("a constraint table the model cannot meet is refused by class", {
  data <- profile_data()
  refused <- function(rules, ...) {
    expect_error(lpa(data, c("a", "b", "c"), 2L, constraints = rules, n_starts = 1L,
                     seed = 1L, ...), class = "latents_bad_constraints")
  }
  rule <- function(...) {
    as.data.frame(utils::modifyList(list(class = 1, parameter = "mean", indicator = "a",
                                         value = 0), list(...)))
  }
  refused(rule(parameter = "slope"))                         # not a kind
  refused(rule(indicator = "z"))                             # not an indicator
  refused(rule(class = 3))                                   # no such class
  refused(cbind(rule(), category = "1"))                     # a category on a mean
  refused(rule(parameter = "proportion", value = 0.4))       # a proportion with an indicator
  refused(rule(parameter = "variance", value = 0))           # below min_variance
  refused(rule(parameter = "proportion", indicator = NA, value = 1))  # outside (0, 1)
  refused(data.frame(class = 1:2, parameter = "proportion", value = c(0.3, 0.3)))  # sum
  refused(data.frame(class = c(1, 1), parameter = "mean", indicator = "a",
                     value = c(0, 1)))                       # the same mean twice
  refused(data.frame(class = 1:2, parameter = c("mean", "variance"), indicator = "a",
                     equal = "s"))                           # a set of two kinds
  refused(data.frame(class = 1:2, parameter = "variance", indicator = "a",
                     equal = "s"), model = "EEI")           # one shared variance: no restriction
  refused(data.frame(class = c(1, 2, 2), parameter = "mean", indicator = c("a", "a", "b"),
                     value = c(0, NA, NA), equal = c("s", "s", NA)))  # neither value nor set
  # Under EEI the classes share a's variance: fixed at 1 and at 2 contradict.
  refused(data.frame(class = 1:2, parameter = "variance", indicator = "a",
                     value = c(1, 2)), model = "EEI")
  # A set whose members are fixed at different values: under EEI, a's and
  # b's shared variances are equal, and the rows for the other class fix
  # them at 1 and 2.
  refused(data.frame(class = c(1, 2, 2, 1), parameter = "variance",
                     indicator = c("a", "b", "a", "b"), value = c(NA, NA, 1, 2),
                     equal = c("s", "s", NA, NA)), model = "EEI")
})

test_that("constraints on means and variances are refused where they do not apply", {
  data <- profile_data()
  data$x <- stats::rnorm(nrow(data))
  data$g <- rep(c("p", "q"), length.out = nrow(data))
  rules <- data.frame(class = 1, parameter = "mean", indicator = "a", value = 0)
  refused <- function(...) {
    expect_error(lpa(data, c("a", "b", "c"), 2L, constraints = rules, n_starts = 1L,
                     seed = 1L, ...), class = "latents_bad_argument")
  }
  refused(model = "EEE")
  refused(model = "VEI")
  refused(centering = "grand")
  refused(known_class = "g")
  # Membership covariates make the proportions functions of the covariates.
  equal_sizes <- data.frame(class = 1:2, parameter = "proportion", equal = "p")
  expect_error(lpa(data, c("a", "b", "c"), 2L, constraints = equal_sizes,
                   profile_covariates = "x", n_starts = 1L, seed = 1L),
               class = "latents_bad_argument")
})

covariate_data <- function(n = 600L, seed = 7L) {
  set.seed(seed)
  x <- stats::rnorm(n)
  class <- 1L + (stats::runif(n) < stats::plogis(-0.3 + 1.2 * x))
  data.frame(x = x,
             a = stats::rnorm(n, c(0, 2)[class]), b = stats::rnorm(n, c(0.5, 2.5)[class]),
             c = stats::rnorm(n, 1, c(1, 1.4)[class]),
             u1 = as.integer(stats::runif(n) < c(0.2, 0.7)[class]),
             u2 = as.integer(stats::runif(n) < c(0.3, 0.8)[class]),
             u3 = as.integer(stats::runif(n) < 0.5))
}

test_that("constraints combine with membership covariates (LCA-11)", {
  data <- covariate_data()
  rules <- data.frame(class = c(1, 2, 1), parameter = c("mean", "mean", "variance"),
                      indicator = c("c", "c", "a"), value = c(NA, NA, 1),
                      equal = c("m", "m", NA))
  fit <- quietly(lpa(data, c("a", "b", "c"), 2L, profile_covariates = "x",
                     constraints = rules, n_starts = 4L, seed = 1L, tol = 1e-12))
  expect_s3_class(fit, "multilpa_covariates")
  expect_identical(fit$means[1L, 3L], fit$means[2L, 3L])
  expect_identical(fit$variances[1L, 1L], 1)
  # 6 means + 6 variances + 2 coefficients, less an equality and a fixed variance.
  expect_identical(as.integer(fit$n_parameters), 12L)
  expect_output(print(fit), "Constrained parameters: 1 fixed, 2 held equal in 1 set")
  expect_identical(get_results(fit, "constraints")$parameter, rules$parameter)
  # The likelihood written from its definition: maximised where latents is,
  # and its Hessian gives latents' errors.
  y <- as.matrix(data[c("a", "b", "c")])
  loglik <- function(theta) {
    means <- rbind(c(theta[[1L]], theta[[2L]], theta[[5L]]), c(theta[[3L]], theta[[4L]], theta[[5L]]))
    variances <- rbind(c(1, exp(theta[6:7])), exp(theta[8:10]))
    first <- stats::plogis(theta[[11L]] + theta[[12L]] * data$x)
    density <- vapply(1:2, function(k) {
      exp(rowSums(stats::dnorm(y, rep(means[k, ], each = nrow(y)),
                               rep(sqrt(variances[k, ]), each = nrow(y)), log = TRUE)))
    }, numeric(nrow(y)))
    sum(log(first * density[, 1L] + (1 - first) * density[, 2L]))
  }
  at_fit <- c(fit$means[1L, 1:2], fit$means[2L, 1:2], fit$means[1L, 3L],
              log(fit$variances[1L, 2:3]), log(fit$variances[2L, ]),
              fit$profile_coefficients[, 1L])
  expect_equal(loglik(at_fit), fit$log_likelihood, tolerance = 1e-10)
  optimum <- stats::nlminb(at_fit, function(theta) -loglik(theta),
                           control = list(rel.tol = 1e-14, eval.max = 5000, iter.max = 5000))
  expect_lt(-optimum$objective - fit$log_likelihood, 1e-6)
  errors <- sqrt(diag(solve(stats::optimHess(at_fit, function(theta) -loglik(theta)))))
  inference <- parameter_inference(fit)
  error_of <- function(parameter, outcome, term) {
    inference$standard_error[inference$parameter == parameter & inference$outcome == outcome &
                               inference$term == term]
  }
  expect_equal(c(error_of("mean", "profile_1", "a"), error_of("mean", "profile_2", "c"),
                 error_of("coefficient", "profile_1", "x")),
               unname(errors[c(1L, 5L, 12L)]), tolerance = 1e-4)
  expect_equal(error_of("mean", "profile_1", "c"), error_of("mean", "profile_2", "c"))
  expect_equal(error_of("variance", "profile_1", "b"),
               fit$variances[1L, 2L] * unname(errors[[6L]]), tolerance = 1e-4)
  expect_true(is.na(error_of("variance", "profile_1", "a")))
  expect_identical(attr(inference, "fixed_by_constraints"), "measurement.variance.profile_1.a")
  # The constraints are tested against the free covariate model.
  free <- quietly(lpa(data, c("a", "b", "c"), 2L, profile_covariates = "x",
                      n_starts = 4L, seed = 1L, tol = 1e-12))
  expect_identical(compare_models(fit, free, test = "lrt")$lr_df[[2L]], 2L)
})

test_that("response probabilities are constrained with membership covariates", {
  data <- covariate_data()
  rules <- data.frame(class = c(1, 2, 1), indicator = c("u3", "u3", "u1"), category = "1",
                      value = c(NA, NA, 0.2), equal = c("e", "e", NA))
  fit <- quietly(lca(data, c("u1", "u2", "u3"), 2L, profile_covariates = "x",
                     constraints = rules, n_starts = 4L, seed = 1L, tol = 1e-12))
  probabilities <- fit$response_probabilities
  expect_identical(unname(probabilities$u1[1L, "1"]), 0.2)
  expect_identical(probabilities$u3[1L, "1"], probabilities$u3[2L, "1"])
  expect_identical(as.integer(fit$n_parameters), 6L)
  u <- as.matrix(data[c("u1", "u2", "u3")])
  loglik <- function(theta) {
    p <- rbind(c(0.2, stats::plogis(theta[[2L]]), stats::plogis(theta[[4L]])),
               c(stats::plogis(theta[[1L]]), stats::plogis(theta[[3L]]), stats::plogis(theta[[4L]])))
    first <- stats::plogis(theta[[5L]] + theta[[6L]] * data$x)
    density <- vapply(1:2, function(k) {
      exp(rowSums(stats::dbinom(u, 1L, rep(p[k, ], each = nrow(u)), log = TRUE)))
    }, numeric(nrow(u)))
    sum(log(first * density[, 1L] + (1 - first) * density[, 2L]))
  }
  shown <- c(probabilities$u1[2L, "1"], probabilities$u2[1L, "1"],
             probabilities$u2[2L, "1"], probabilities$u3[1L, "1"])
  at_fit <- c(stats::qlogis(shown), fit$profile_coefficients[, 1L])
  expect_equal(loglik(at_fit), fit$log_likelihood, tolerance = 1e-10)
  errors <- sqrt(diag(solve(stats::optimHess(at_fit, function(theta) -loglik(theta)))))
  inference <- parameter_inference(fit)
  response <- inference$standard_error[inference$parameter == "response" &
                                         grepl(":1$", inference$term)]
  expect_equal(response, unname(c(NA, errors[[1L]] * shown[[1L]] * (1 - shown[[1L]]),
                                  errors[2:3] * shown[2:3] * (1 - shown[2:3]),
                                  rep(errors[[4L]] * shown[[4L]] * (1 - shown[[4L]]), 2L))),
               tolerance = 1e-4)
  expect_equal(inference$standard_error[inference$parameter == "coefficient"],
               unname(errors[5:6]), tolerance = 1e-4)
})

test_that("a fit without constraints carries no constraint fields", {
  fit <- quietly(lpa(profile_data(), c("a", "b", "c"), 2L, n_starts = 2L, seed = 1L))
  expect_null(fit$parameter_constraints)
  expect_null(fit$constraints)
  expect_false("constraints" %in% names(latents:::.multilpa_catalogue(fit)))
})
