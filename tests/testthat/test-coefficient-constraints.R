# Fixed and equal regression coefficients in mixture_regression()
# (R/coefficient-constraints.R; ledger rows CON-01 and OTH-06). The
# comparisons with Mplus, Latent GOLD, pscl and flexmix are in
# tests/equivalence/test-constraints-coefficients.R.

coefficient_data <- function(seed = 11L, n = 500L) {
  withr::with_seed(seed, {
    class <- sample(1:3, n, TRUE, prob = c(0.35, 0.35, 0.3))
    x1 <- stats::rnorm(n)
    x2 <- stats::rnorm(n)
    b <- rbind(c(0, 0, 1), c(3, 1, 1), c(-3, -1, 0.5))
    y <- b[class, 1] + b[class, 2] * x1 + b[class, 3] * x2 +
      stats::rnorm(n, sd = c(0.8, 1, 1.2)[class])
    data.frame(y = y, x1 = x1, x2 = x2)
  })
}

zero_class_data <- function(seed = 7L, n = 400L) {
  withr::with_seed(seed, {
    x <- stats::rnorm(n)
    zero <- stats::runif(n) < stats::plogis(-0.5 + 1.2 * x)
    count <- stats::rpois(n, exp(1 + 0.4 * x))
    data.frame(u = ifelse(zero, 0L, count), x = x)
  })
}

coefficient_rules <- data.frame(class = c(1, 1, 2), term = c("x1", "x2", "x2"),
                                value = c(0, NA, NA), equal = c(NA, "b", "b"))

test_that("fixed coefficients hold exactly and equal ones share one value and one error", {
  fit <- mixture_regression(y ~ x1 + x2, coefficient_data(), 3L,
                            constraints = coefficient_rules, n_starts = 10L, seed = 1L,
                            tol = 1e-10)
  coefficients <- as.data.frame(get_results(fit, "coefficients"))
  value <- function(class, term) {
    coefficients$estimate[coefficients$class == class & coefficients$term == term]
  }
  error <- function(class, term) {
    coefficients$std_error[coefficients$class == class & coefficients$term == term]
  }
  expect_identical(value("class_1", "x1"), 0)
  expect_identical(value("class_1", "x2"), value("class_2", "x2"))
  expect_true(is.na(error("class_1", "x1")))
  expect_equal(error("class_1", "x2"), error("class_2", "x2"))
  expect_false(anyNA(coefficients$std_error[coefficients$term != "x1" |
                                               coefficients$class != "class_1"]))
  # Unconstrained: 3 x 3 coefficients, 3 variances, 2 class logits = 14.
  expect_identical(fit$n_parameters, 12L)
  expect_true(all(is.na(confint(fit)["coefficient.class_1.x1", ])))
  expect_identical(fit$params$beta["x1", "class_1"], 0)
  table <- as.data.frame(get_results(fit, "constraints"))
  expect_identical(names(table), c("class", "term", "constraint", "set", "value", "estimate"))
  expect_identical(table$constraint, c("fixed", "equal", "equal"))
  expect_output(print(fit), "Constrained coefficients: 1 fixed, 2 held equal in 1 set")
})

test_that("an equality set over every class is the shared coefficient of `common`", {
  data <- coefficient_data()
  equal <- mixture_regression(y ~ x1 + x2, data, 3L,
                              constraints = data.frame(class = 1:3, term = "x2", equal = "s"),
                              n_starts = 10L, seed = 1L, tol = 1e-10)
  shared <- mixture_regression(y ~ x1 + x2, data, 3L, common = ~x2, n_starts = 10L,
                               seed = 1L, tol = 1e-10)
  expect_equal(equal$log_likelihood, shared$log_likelihood, tolerance = 1e-8)
  expect_identical(equal$n_parameters, shared$n_parameters)
  ours <- as.data.frame(get_results(equal, "coefficients"))
  theirs <- as.data.frame(get_results(shared, "coefficients"))
  expect_equal(ours$estimate[ours$term == "x2"], rep(theirs$estimate[theirs$term == "x2"], 3),
               tolerance = 1e-6)
  expect_equal(ours$std_error[ours$term == "x2"], rep(theirs$std_error[theirs$term == "x2"], 3),
               tolerance = 1e-5)
  expect_equal(ours$std_error[ours$term == "x1"], theirs$std_error[theirs$term == "x1"],
               tolerance = 1e-5)
})

test_that("one class with a fixed slope is a glm with that slope as an offset", {
  data <- coefficient_data()
  rule <- data.frame(class = 1, term = "x2", value = 0.7)
  fit <- mixture_regression(y ~ x1 + x2, data, 1L, constraints = rule, n_starts = 0L,
                            tol = 1e-12)
  reference <- stats::glm(y ~ x1 + offset(0.7 * x2), data = data)
  ours <- as.data.frame(get_results(fit, "coefficients"))
  expect_equal(ours$estimate[1:2], unname(stats::coef(reference)), tolerance = 1e-8)
  expect_equal(fit$log_likelihood, as.numeric(stats::logLik(reference)), tolerance = 1e-8)
  # glm's errors use the residual degrees of freedom; the maximum likelihood
  # variance divides by n.
  n <- nrow(data)
  expect_equal(ours$std_error[1:2],
               unname(sqrt(diag(stats::vcov(reference))) * sqrt((n - 2) / n)),
               tolerance = 1e-6)
  counts <- zero_class_data()
  poisson <- mixture_regression(u ~ x, counts, 1L, family = "poisson",
                                constraints = data.frame(class = 1, term = "x", value = 0.25),
                                n_starts = 0L, tol = 1e-12)
  glm_poisson <- stats::glm(u ~ offset(0.25 * x), family = stats::poisson, data = counts)
  expect_equal(poisson$params$beta[1L, 1L], unname(stats::coef(glm_poisson)), tolerance = 1e-8)
  expect_equal(as.data.frame(get_results(poisson, "coefficients"))$std_error[[1L]],
               unname(sqrt(stats::vcov(glm_poisson)[1L, 1L])), tolerance = 1e-6)
  expect_identical(poisson$n_parameters, 1L)
})

test_that("a zero class is the maximum of the zero-inflated likelihood's definition", {
  counts <- zero_class_data()
  rules <- data.frame(parameter = "coefficient", class = 1, term = c("(Intercept)", "x"),
                      value = c(-15, 0))
  fit <- mixture_regression(u ~ x, counts, 2L, family = "poisson", membership = ~x,
                            constraints = rules, n_starts = 10L, seed = 1L, tol = 1e-12)
  expect_identical(fit$n_parameters, 4L)
  expect_identical(unname(fit$params$beta[, "class_1"]), c(-15, 0))
  expect_false(any(fit$history[-1L] < fit$history[-length(fit$history)] - 1e-8))
  loglik <- function(theta) {
    share <- stats::plogis(theta[[3L]] + theta[[4L]] * counts$x)
    sum(log((1 - share) * stats::dpois(counts$u, exp(-15)) +
              share * stats::dpois(counts$u, exp(theta[[1L]] + theta[[2L]] * counts$x))))
  }
  at_fit <- c(fit$params$beta[, "class_2"], fit$params$gamma[, 2L])
  optimum <- stats::nlminb(at_fit + 0.05, function(theta) -loglik(theta),
                           control = list(rel.tol = 1e-14, iter.max = 1000L))
  expect_equal(fit$log_likelihood, -optimum$objective, tolerance = 1e-8)
  expect_equal(unname(at_fit), unname(optimum$par), tolerance = 1e-4)
  errors <- sqrt(diag(solve(stats::optimHess(at_fit, function(theta) -loglik(theta)))))
  ours <- c(as.data.frame(get_results(fit, "coefficients"))$std_error[3:4],
            as.data.frame(get_results(fit, "membership"))$std_error)
  expect_equal(ours, unname(errors), tolerance = 1e-5)
  # The fixed class is extreme by design: no separation warning, and the
  # classes keep the caller's numbers.
  expect_no_warning(mixture_regression(u ~ x, counts, 2L, family = "poisson",
                                       membership = ~x, constraints = rules,
                                       n_starts = 4L, seed = 2L))
})

test_that("constraints combine with weights and robust errors", {
  data <- coefficient_data()
  data$w <- rep(c(1, 2), length.out = nrow(data))
  fit <- mixture_regression(y ~ x1 + x2, data, 3L, constraints = coefficient_rules,
                            weights = "w", n_starts = 6L, seed = 1L)
  robust <- as.data.frame(get_results(fit, "coefficients", vcov_type = "robust"))
  expect_true(is.na(robust$std_error[robust$class == "class_1" & robust$term == "x1"]))
  expect_equal(robust$std_error[robust$class == "class_1" & robust$term == "x2"],
               robust$std_error[robust$class == "class_2" & robust$term == "x2"])
  expect_true(all(robust$std_error[!is.na(robust$std_error)] > 0))
})

test_that("inapplicable constraints are refused by class", {
  data <- coefficient_data()
  fit_with <- function(rules, ...) {
    mixture_regression(y ~ x1 + x2, data, 2L, constraints = rules, n_starts = 1L, ...)
  }
  bad <- "latents_bad_constraints"
  expect_error(fit_with(data.frame(class = 1, term = "x9", value = 0)), class = bad)
  expect_error(fit_with(data.frame(class = 3, term = "x1", value = 0)), class = bad)
  expect_error(fit_with(data.frame(class = 1, term = "x1", value = 0, row = 1)), class = bad)
  expect_error(fit_with(data.frame(parameter = "mean", class = 1, term = "x1", value = 0)),
               class = bad)
  expect_error(fit_with(data.frame(class = c(1, 1), term = "x1", value = c(0, 1))), class = bad)
  expect_error(fit_with(data.frame(class = 1, term = "x1", equal = "a")), class = bad)
  expect_error(fit_with(data.frame(class = 1:2, term = "x1", value = c(0, NA),
                                   equal = c("a", "a"))), class = bad)
  expect_error(fit_with(data.frame(class = c(1, 2, 1), term = c("x1", "x1", "x2"),
                                   value = c(0, 1, NA), equal = c("a", "a", NA))), class = bad)
  expect_error(fit_with(data.frame(class = 1, term = "x2", value = 0), common = ~x2),
               class = bad)
  expect_error(fit_with(data.frame(class = 1, term = "x1", value = Inf)), class = bad)
  expect_error(fit_with(data.frame()), class = bad)
  data$grade <- cut(data$y, 3, labels = FALSE)
  expect_error(mixture_regression(grade ~ x1, data, 2L, family = "ordinal",
                                  constraints = data.frame(class = 1, term = "x1", value = 0)),
               class = "latents_bad_argument")
  data$g <- rep(c("a", "b"), length.out = nrow(data))
  expect_error(fit_with(data.frame(class = 1, term = "x1", value = 0), known_class = "g"),
               class = "latents_bad_argument")
})

test_that("a common coefficient is fixed with class NA, and classes keep their numbers", {
  data <- coefficient_data()
  fit <- mixture_regression(y ~ x1 + x2, data, 3L, common = ~x2,
                            constraints = data.frame(class = c(NA, 3), term = c("x2", "x1"),
                                                     value = c(0.9, -1)),
                            n_starts = 8L, seed = 3L)
  expect_identical(unname(fit$params$common), 0.9)
  expect_identical(fit$params$beta["x1", "class_3"], -1)
  coefficients <- as.data.frame(get_results(fit, "coefficients"))
  expect_true(is.na(coefficients$std_error[coefficients$class == "common"]))
  expect_identical(fit$n_parameters, 10L)
})
