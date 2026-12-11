# Fixed and equal initial and transition probabilities in lta(constraints =)
# (R/transition-constraints.R). The comparisons with Mplus and Latent GOLD
# are in tests/equivalence/test-constraints-transitions.R.

# Two profiles, three occasions, two Gaussian indicators: P(2 -> 1) = 0.1 and
# the initial share of profile 1 equal to P(1 -> 1) hold in the generating
# model.
transition_panel <- function(seed = 20261218, n = 300L, n_profiles = 2L) {
  withr::with_seed(seed, {
    initial <- if (n_profiles == 2L) c(0.7, 0.3) else c(0.4, 0.3, 0.3)
    moves <- if (n_profiles == 2L) matrix(c(0.7, 0.3, 0.1, 0.9), 2L, byrow = TRUE) else
      matrix(c(0.80, 0.05, 0.15, 0.08, 0.80, 0.12, 0.08, 0.12, 0.80), 3L, byrow = TRUE)
    means <- if (n_profiles == 2L) rbind(c(-1, -1), c(1, 1)) else
      rbind(c(-1.5, 0), c(1.5, 1.5), c(0, -1.5))
    first <- sample.int(n_profiles, n, replace = TRUE, prob = initial)
    states <- Reduce(function(previous, occasion) {
      vapply(previous, function(from) sample.int(n_profiles, 1L, prob = moves[from, ]),
             integer(1))
    }, 2:3, first, accumulate = TRUE)
    state <- as.vector(t(do.call(cbind, states)))
    data.frame(id = rep(seq_len(n), each = 3L), time = rep(1:3, n),
               y1 = stats::rnorm(3L * n, means[state, 1L], 0.9),
               y2 = stats::rnorm(3L * n, means[state, 2L], 0.9))
  })
}

two_rules <- data.frame(parameter = c("transition", "initial", "transition"),
                        from = c(2, NA, 1), to = c(1, 1, 1),
                        value = c(0.1, NA, NA), equal = c(NA, "p", "p"))

fit_two <- function(data = transition_panel(), constraints = two_rules, ...) {
  lta(data, c("y1", "y2"), "id", 2L, "time", n_starts = 5L, seed = 1L, tol = 1e-12,
      constraints = constraints, ...)
}

test_that("fixed and equal initial and transition probabilities hold exactly", {
  fit <- fit_two()
  expect_equal(fit$transition_probabilities[2, 1, 1], 0.1, tolerance = 1e-14)
  expect_equal(fit$initial_probabilities[1, 1], fit$transition_probabilities[1, 1, 1],
               tolerance = 1e-14)
  expect_equal(rowSums(fit$transition_probabilities[, , 1]), c(profile_1 = 1, profile_2 = 1),
               tolerance = 1e-14)
  # Means 4, variances 4, and of the initial and transition probabilities
  # (1 + 2 unrestricted) one is left: the shared probability.
  expect_identical(fit$n_parameters, 9L)
  table <- get_results(fit, "constraints")
  expect_named(table, c("parameter", "from", "to", "constraint", "set", "value", "estimate"))
  expect_identical(table$constraint, c("fixed", "equal", "equal"))
  expect_equal(table$estimate[[2L]], table$estimate[[3L]], tolerance = 1e-14)
  expect_output(print(fit), "Constrained probabilities: 1 fixed, 2 held equal in 1 set")
  expect_false(isTRUE(fit$boundary))
})

test_that("the constrained fit is the maximum and Hessian of its definition", {
  data <- transition_panel()
  fit <- fit_two(data)
  y <- lapply(1:3, function(occasion) {
    as.matrix(data[data$time == occasion, c("y1", "y2")])
  })
  # theta: means (profile 1, profile 2; y1, y2), log standard deviations in
  # the same order, and the logit of the shared probability p = P(1 -> 1) =
  # P(start in 1). P(2 -> 1) = 0.1.
  loglik <- function(theta, total = TRUE) {
    means <- matrix(theta[1:4], 2L, byrow = TRUE)
    sds <- matrix(exp(theta[5:8]), 2L, byrow = TRUE)
    p <- stats::plogis(theta[[9L]])
    moves <- matrix(c(p, 1 - p, 0.1, 0.9), 2L, byrow = TRUE)
    density <- function(block) {
      vapply(1:2, function(k) {
        stats::dnorm(block[, 1L], means[k, 1L], sds[k, 1L]) *
          stats::dnorm(block[, 2L], means[k, 2L], sds[k, 2L])
      }, numeric(nrow(block)))
    }
    # The forward recursion over the three occasions.
    alpha <- Reduce(function(previous, block) (previous %*% moves) * density(block),
                    y[-1L], sweep(density(y[[1L]]), 2L, c(p, 1 - p), "*"))
    each <- log(rowSums(alpha))
    if (total) sum(each) else each
  }
  at_fit <- c(as.vector(t(fit$means)), log(as.vector(t(sqrt(fit$variances)))),
              stats::qlogis(fit$initial_probabilities[1, 1]))
  optimum <- stats::nlminb(at_fit + 0.05, function(theta) -loglik(theta),
                           control = list(rel.tol = 1e-14, iter.max = 1000L))
  optimum <- stats::nlminb(optimum$par, function(theta) -loglik(theta),
                           control = list(rel.tol = 1e-15, iter.max = 1000L))
  expect_equal(fit$log_likelihood, -optimum$objective, tolerance = 1e-9)
  expect_equal(unname(at_fit), optimum$par, tolerance = 1e-5)
  # The shared probability's error, by the delta method from its logit's.
  covariance <- solve(stats::optimHess(at_fit, function(theta) -loglik(theta)))
  p <- fit$initial_probabilities[1, 1]
  inference <- parameter_inference(fit)
  shared <- inference$estimate == p & inference$parameter == "initial_probability" &
    inference$outcome == "profile_1"
  expect_equal(inference$standard_error[shared], p * (1 - p) * sqrt(covariance[9, 9]),
               tolerance = 1e-5)
  means <- inference$parameter == "mean"
  expect_equal(inference$standard_error[means], sqrt(diag(covariance))[1:4],
               tolerance = 1e-5)
  # The fixed probability and its row's complement leave the table.
  expect_setequal(attr(inference, "fixed_by_constraints"), c(
    "profile.transition_probability.profile_1.group_class_1:profile_2",
    "profile.transition_probability.profile_2.group_class_1:profile_2"))
  expect_false(any(grepl("group_class_1:profile_2", rownames(vcov(fit)))))
  scores <- vapply(seq_along(at_fit), function(j) {
    step <- replace(numeric(length(at_fit)), j, 1e-5)
    (loglik(at_fit + step, total = FALSE) - loglik(at_fit - step, total = FALSE)) / 2e-5
  }, numeric(300L))
  sandwich <- covariance %*% crossprod(scores) %*% covariance
  robust <- parameter_inference(fit, vcov_type = "robust")
  expect_equal(robust$standard_error[robust$parameter == "mean"] * sqrt(299 / 300),
               sqrt(diag(sandwich))[1:4], tolerance = 1e-4)
})

test_that("a probability fixed at its unrestricted estimate leaves the maximum", {
  data <- transition_panel(n_profiles = 3L)
  free <- lta(data, c("y1", "y2"), "id", 3L, "time", n_starts = 5L, seed = 1L, tol = 1e-12)
  rule <- data.frame(parameter = "transition", from = 2, to = 3,
                     value = free$transition_probabilities[2, 3, 1])
  fixed <- lta(data, c("y1", "y2"), "id", 3L, "time", n_starts = 5L, seed = 1L,
               tol = 1e-12, constraints = rule)
  expect_equal(fixed$log_likelihood, free$log_likelihood, tolerance = 1e-8)
  expect_identical(fixed$n_parameters, free$n_parameters - 1L)
  expect_equal(fixed$means, free$means, tolerance = 1e-4)
})

test_that("SQUAREM keeps the constraints and reaches plain EM's maximum", {
  data <- transition_panel()
  accelerated <- fit_two(data)
  plain <- fit_two(data, acceleration = "none")
  expect_equal(accelerated$log_likelihood, plain$log_likelihood, tolerance = 1e-8)
  expect_equal(plain$transition_probabilities[2, 1, 1], 0.1, tolerance = 1e-14)
})

test_that("initial probabilities alone may be constrained, `from` all missing", {
  fit <- fit_two(constraints = data.frame(parameter = "initial", from = NA, to = 2,
                                          value = 0.25))
  expect_equal(fit$initial_probabilities[1, 2], 0.25, tolerance = 1e-14)
  expect_identical(fit$n_parameters, 10L)
  without_from <- fit_two(constraints = data.frame(parameter = "initial", to = 2,
                                                   value = 0.25))
  expect_equal(without_from$log_likelihood, fit$log_likelihood, tolerance = 1e-10)
})

test_that("a constrained fit refits with its constraints", {
  fit <- fit_two()
  arguments <- .lta_arguments(fit)
  expect_identical(arguments$constraints, fit$transition_constraints$table)
  expect_true(.lta_constraints_nested(arguments$constraints, NULL))
  expect_false(.lta_constraints_nested(NULL, arguments$constraints))
})

test_that("malformed or inapplicable constraints are refused by class", {
  data <- transition_panel(n = 60L)
  refuse <- function(constraints, class = "latents_bad_constraints", ...) {
    expect_error(lta(data, c("y1", "y2"), "id", 2L, "time", n_starts = 1L, seed = 1L,
                     constraints = constraints, ...), class = class)
  }
  refuse(data.frame())
  refuse(data.frame(parameter = "mean", from = 1, to = 1, value = 0.5))
  refuse(data.frame(parameter = "transition", from = 1, to = 3, value = 0.5))
  refuse(data.frame(parameter = "transition", from = NA, to = 1, value = 0.5))
  refuse(data.frame(parameter = "initial", from = 1, to = 1, value = 0.5))
  refuse(data.frame(parameter = "transition", from = 1, to = 1, value = 1))
  refuse(data.frame(parameter = "transition", from = 1, to = 1, value = 0.5, equal = "a"))
  refuse(data.frame(parameter = "transition", from = 1, to = 1, equal = "a"))
  refuse(data.frame(parameter = "transition", from = c(1, 1), to = c(1, 1),
                    value = c(0.5, 0.4)))
  refuse(data.frame(parameter = "transition", from = 1, to = 1, value = 0.5, occasion = 2))
  # Two probabilities of one row fixed so that the row cannot sum to one.
  refuse(data.frame(parameter = "transition", from = c(1, 1), to = c(1, 2),
                    value = c(0.6, 0.6)))
  refuse(two_rules, "latents_bad_argument", n_group_classes = 2L)
  refuse(two_rules, "latents_bad_argument", transitions = "occasion")
  refuse(two_rules, "latents_bad_argument", mover_stayer = TRUE)
})
