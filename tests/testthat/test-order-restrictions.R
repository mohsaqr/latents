# Order restrictions on regression effects: mixture_regression(restrict = ).
# Design and tolerances: equivalence/links-order-restrictions/README.md.

restrict_d1 <- function() {
  set.seed(1301)
  n <- 400
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  first <- rbinom(n, 1, 0.6) == 1
  y <- ifelse(first, 1 + 1.5 * x1 - 0.3 * x2, -1 + 0.2 * x1 + 0.8 * x2) + rnorm(n, 0, 0.5)
  data.frame(y = y, x1 = x1, x2 = x2)
}

restrict_d4 <- function() {
  set.seed(1304)
  n <- 600
  dose <- factor(sample(c("d0", "d1", "d2", "d3"), n, replace = TRUE))
  first <- rbinom(n, 1, 0.5) == 1
  effect <- ifelse(first, c(0, 1, 0.6, 2)[as.integer(dose)],
                   c(0, 0.5, 1, 1.5)[as.integer(dose)])
  y <- ifelse(first, 3, -3) + effect + rnorm(n, 0, 0.5)
  data.frame(y = y, dose = dose)
}

# A two-class Gaussian mixture of regressions written by hand: no package code.
# theta: class 1 coefficients, class 2 coefficients, two log sds, one logit.
restrict_hand_gaussian <- function(theta, y, design) {
  p <- ncol(design)
  eta1 <- drop(design %*% theta[seq_len(p)])
  eta2 <- drop(design %*% theta[p + seq_len(p)])
  sd <- exp(theta[2L * p + 1:2])
  share2 <- stats::plogis(theta[2L * p + 3L])
  sum(log((1 - share2) * stats::dnorm(y, eta1, sd[1L]) +
            share2 * stats::dnorm(y, eta2, sd[2L])))
}

restrict_hand_optim <- function(start, y, design, lower, upper) {
  # Restarted from where it stopped, so L-BFGS-B's early stops do not decide.
  Reduce(function(state, round) {
    stats::optim(state$par, function(theta) -restrict_hand_gaussian(theta, y, design),
                 method = "L-BFGS-B", lower = lower, upper = upper,
                 control = list(factr = 10, pgtol = 0, maxit = 5000L))
  }, seq_len(4L), list(par = start))
}

# The package's estimates in its packed order: coefficients by class, log
# standard deviations, the logit of the second class.
restrict_packed <- function(fit) unname(.mixture_pack(fit$spec, fit$params))

test_that("a restriction the unrestricted estimate satisfies changes nothing", {
  data <- restrict_d1()
  free <- mixture_regression(y ~ x1 + x2, data, n_classes = 2, seed = 1)
  kept <- mixture_regression(y ~ x1 + x2, data, n_classes = 2, seed = 1,
                             restrict = list(x1 = "positive"))
  expect_identical(kept$params, free$params)
  expect_identical(kept$log_likelihood, free$log_likelihood)
  expect_identical(as.data.frame(kept), as.data.frame(free))
  expect_identical(kept$n_parameters, free$n_parameters)
  bounds <- get_results(kept, "restrictions")
  expect_identical(nrow(bounds), 2L)
  expect_false(any(bounds$active))
  # The slope of the log likelihood at the EM's stopping point: about zero.
  expect_lt(max(abs(bounds$multiplier)), 0.05)
})

test_that("the default fit is the one without the argument", {
  data <- restrict_d1()
  free <- mixture_regression(y ~ x1 + x2, data, n_classes = 2, seed = 1)
  null <- mixture_regression(y ~ x1 + x2, data, n_classes = 2, seed = 1, restrict = NULL)
  expect_identical(null$params, free$params)
  expect_identical(as.data.frame(null), as.data.frame(free))
  expect_false("restrictions" %in% names(get_results(free, "all")))
})

test_that("a violated sign restriction ends on the bound, at the constrained maximum", {
  data <- restrict_d1()
  free <- mixture_regression(y ~ x1 + x2, data, n_classes = 2, seed = 1)
  fit <- mixture_regression(y ~ x1 + x2, data, n_classes = 2, seed = 1,
                            restrict = list(x2 = "positive"))
  expect_lt(fit$log_likelihood, free$log_likelihood)
  slopes <- fit$params$beta["x2", ]
  expect_true(all(slopes >= 0))
  expect_identical(sum(slopes == 0), 1L)

  design <- cbind(1, data$x1, data$x2)
  packed <- restrict_packed(fit)
  # The package's log likelihood is the hand-written one at its estimates.
  expect_equal(restrict_hand_gaussian(packed, data$y, design), fit$log_likelihood,
               tolerance = 1e-8)
  lower <- rep(-Inf, 9L)
  lower[c(3L, 6L)] <- 0
  truth <- c(1, 1.5, 0, -1, 0.2, 0.8, log(0.5), log(0.5), stats::qlogis(0.4))
  direct <- list(restrict_hand_optim(packed, data$y, design, lower, Inf),
                 restrict_hand_optim(truth, data$y, design, lower, Inf))
  best <- max(-direct[[1L]]$value, -direct[[2L]]$value)
  expect_lt(abs(fit$log_likelihood - best), 1e-6)
  expect_lt(max(abs(direct[[1L]]$par - packed)), 1e-3)

  # KKT: the score vanishes on the free coordinates and points out of the
  # feasible set on the active bound.
  score <- vapply(seq_along(packed), function(index) {
    step <- replace(numeric(9L), index, 1e-5)
    (restrict_hand_gaussian(packed + step, data$y, design) -
       restrict_hand_gaussian(packed - step, data$y, design)) / 2e-5
  }, numeric(1))
  on_bound <- packed == 0
  expect_identical(sum(on_bound), 1L)
  expect_lt(max(abs(score[!on_bound])), 1e-3)
  expect_lt(score[on_bound], 0)

  bounds <- get_results(fit, "restrictions")
  expect_identical(sum(bounds$active), 1L)
  expect_equal(subset(bounds, active)$multiplier, -score[on_bound], tolerance = 1e-4)
  expect_true(all(subset(bounds, !active)$estimate > 0))

  # The coefficient on the bound has no standard error; every other has one.
  table <- as.data.frame(fit)
  on_bound_rows <- table$term == "x2" & table$estimate == 0
  expect_identical(sum(on_bound_rows), 1L)
  expect_true(is.na(table$std_error[on_bound_rows]))
  expect_true(all(is.finite(table$std_error[!on_bound_rows])))
  expect_output(print(fit), "Order restrictions: 2 bounds, 1 active")
})

test_that("free standard errors are those of the model with the bound coefficient fixed", {
  data <- restrict_d1()
  fit <- mixture_regression(y ~ x1 + x2, data, n_classes = 2, seed = 1,
                            restrict = list(x2 = "positive"))
  bound_class <- as.integer(sub("class_", "", subset(get_results(fit, "restrictions"),
                                                     active)$class))
  fixed <- mixture_regression(
    y ~ x1 + x2, data, n_classes = 2, seed = 1, tol = 1e-13,
    constraints = data.frame(class = bound_class, term = "x2", value = 0))
  # The same maximum by the package's fixed-coefficient EM (an independent
  # route: EM with a fixed coefficient against L-BFGS-B with a bound).
  expect_lt(abs(fit$log_likelihood - fixed$log_likelihood), 1e-6)
  ours <- as.data.frame(fit)
  theirs <- as.data.frame(fixed)
  expect_lt(max(abs(ours$estimate - theirs$estimate)), 1e-3)
  expect_equal(ours$std_error, theirs$std_error, tolerance = 1e-3)
})

test_that("one class: a bounded Gaussian regression is least squares without the term", {
  set.seed(1302)
  n <- 200
  data <- data.frame(x1 = rnorm(n), x2 = rnorm(n))
  data$y <- 1 - 0.5 * data$x1 + 0.7 * data$x2 + rnorm(n)
  fit <- mixture_regression(y ~ x1 + x2, data, n_classes = 1, seed = 1,
                            restrict = list(x1 = "positive"))
  reference <- stats::lm(y ~ x2, data)
  expect_identical(unname(fit$params$beta["x1", 1L]), 0)
  expect_lt(max(abs(fit$params$beta[c("(Intercept)", "x2"), 1L] - stats::coef(reference))),
            1e-6)
  sigma2 <- mean(stats::residuals(reference)^2)
  expect_lt(abs(fit$params$sigma2[[1L]] - sigma2), 1e-6)
  expect_lt(abs(fit$log_likelihood -
                  sum(stats::dnorm(data$y, stats::fitted(reference), sqrt(sigma2), log = TRUE))),
            1e-6)
  # The other sign is satisfied: ordinary least squares.
  other <- mixture_regression(y ~ x1 + x2, data, n_classes = 1, seed = 1,
                              restrict = list(x1 = "negative"))
  expect_equal(unname(other$params$beta[, 1L]), unname(stats::coef(stats::lm(y ~ x1 + x2, data))),
               tolerance = 1e-6)
})

test_that("one class: a bounded Poisson regression is the glm without the term", {
  set.seed(1303)
  n <- 300
  data <- data.frame(x1 = rnorm(n), x2 = rnorm(n))
  data$y <- rpois(n, exp(0.3 + 0.4 * data$x1 - 0.3 * data$x2))
  fit <- mixture_regression(y ~ x1 + x2, data, n_classes = 1, family = "poisson",
                            seed = 1, restrict = list(x2 = "positive"))
  reference <- stats::glm(y ~ x1, family = stats::poisson(), data = data,
                          control = stats::glm.control(epsilon = 1e-12))
  expect_identical(unname(fit$params$beta["x2", 1L]), 0)
  expect_lt(max(abs(fit$params$beta[c("(Intercept)", "x1"), 1L] - stats::coef(reference))),
            1e-6)
  expect_lt(abs(fit$log_likelihood - as.numeric(stats::logLik(reference))), 1e-6)
  table <- as.data.frame(fit)
  expect_equal(subset(table, term != "x2")$std_error,
               unname(sqrt(diag(stats::vcov(reference)))), tolerance = 1e-4)
})

test_that("a monotone factor effect pools the levels that violate the order", {
  data <- restrict_d4()
  free <- mixture_regression(y ~ dose, data, n_classes = 2, seed = 1)
  fit <- mixture_regression(y ~ dose, data, n_classes = 2, seed = 1,
                            restrict = list(dose = "increasing"))
  expect_lt(fit$log_likelihood, free$log_likelihood)
  effects <- rbind(0, fit$params$beta[c("dosed1", "dosed2", "dosed3"), ])
  expect_true(all(apply(effects, 2L, diff) >= 0))
  bounds <- get_results(fit, "restrictions")
  expect_identical(nrow(bounds), 6L)
  expect_identical(subset(bounds, active)$contrast, "d1 -> d2")
  expect_true(all(bounds$multiplier > -1e-3))

  # Direct optim in the increment coding: columns 1(dose >= level).
  level <- as.integer(data$dose)
  design <- cbind(1, level >= 2, level >= 3, level >= 4)
  steps <- function(beta) c(beta[1L], diff(c(0, beta[-1L])))
  packed <- c(steps(fit$params$beta[, 1L]), steps(fit$params$beta[, 2L]),
              restrict_packed(fit)[9:11])
  expect_equal(restrict_hand_gaussian(packed, data$y, design), fit$log_likelihood,
               tolerance = 1e-8)
  lower <- rep(-Inf, 11L)
  lower[c(2:4, 6:8)] <- 0
  direct <- restrict_hand_optim(packed, data$y, design, lower, Inf)
  expect_lt(abs(fit$log_likelihood + direct$value), 1e-6)
  expect_lt(max(abs(direct$par - packed)), 1e-3)

  # The pooled levels are one level: the fit with d1 and d2 merged in the
  # class that violated the order has the same likelihood when the other
  # class's bounds are inactive. Tied coefficients share a standard error.
  table <- as.data.frame(fit)
  tied_class <- subset(bounds, active)$class
  tied <- subset(table, class == tied_class & term %in% c("dosed1", "dosed2"))
  expect_equal(tied$estimate[1L], tied$estimate[2L], tolerance = 1e-10)
  expect_equal(tied$std_error[1L], tied$std_error[2L], tolerance = 1e-8)
  expect_true(all(is.finite(table$std_error)))

  # Invariant: reversing the level order turns "increasing" into "decreasing".
  reversed <- data
  reversed$dose <- factor(reversed$dose, levels = rev(levels(data$dose)))
  mirror <- mixture_regression(y ~ dose, reversed, n_classes = 2, seed = 1,
                               restrict = list(dose = "decreasing"))
  expect_lt(abs(mirror$log_likelihood - fit$log_likelihood), 1e-6)
})

test_that("a violated restriction in a binomial mixture matches a direct optim", {
  set.seed(1305)
  n <- 400
  x1 <- rnorm(n)
  first <- rbinom(n, 1, 0.5) == 1
  successes <- rbinom(n, 10, stats::plogis(ifelse(first, 1 + 0.5 * x1, -1 - 1 * x1)))
  data <- data.frame(successes = successes, failures = 10 - successes, x1 = x1)
  free <- mixture_regression(cbind(successes, failures) ~ x1, data, n_classes = 2,
                             family = "binomial", seed = 1)
  fit <- mixture_regression(cbind(successes, failures) ~ x1, data, n_classes = 2,
                            family = "binomial", seed = 1,
                            restrict = list(x1 = "negative"))
  expect_lt(fit$log_likelihood, free$log_likelihood)
  expect_true(all(fit$params$beta["x1", ] <= 0))
  expect_identical(sum(fit$params$beta["x1", ] == 0), 1L)
  hand <- function(theta) {
    share2 <- stats::plogis(theta[5L])
    sum(log((1 - share2) * stats::dbinom(successes, 10, stats::plogis(theta[1L] + theta[2L] * x1)) +
              share2 * stats::dbinom(successes, 10, stats::plogis(theta[3L] + theta[4L] * x1))))
  }
  packed <- restrict_packed(fit)
  expect_equal(hand(packed), fit$log_likelihood, tolerance = 1e-8)
  upper <- c(Inf, 0, Inf, 0, Inf)
  direct <- Reduce(function(state, round) {
    stats::optim(state$par, function(theta) -hand(theta), method = "L-BFGS-B", upper = upper,
                 control = list(factr = 10, pgtol = 0, maxit = 5000L))
  }, seq_len(4L), list(par = packed))
  # dbinom carries the binomial coefficient; so does the package's likelihood.
  expect_lt(abs(fit$log_likelihood + direct$value), 1e-6)
  expect_lt(max(abs(direct$par - packed)), 1e-3)
})

test_that("restrict refuses what it cannot restrict, by class", {
  data <- restrict_d1()
  data$g <- factor(rep(c("a", "b"), 200))
  bad <- function(...) {
    expect_error(mixture_regression(y ~ x1 + x2, data, n_classes = 2, seed = 1, ...),
                 class = "latents_bad_argument")
  }
  bad(restrict = list(x3 = "positive"))
  bad(restrict = list(x1 = "upward"))
  bad(restrict = list("positive"))
  bad(restrict = list(x1 = "positive", x1 = "negative"))
  bad(restrict = list(x1 = "increasing"))
  bad(restrict = list("(Intercept)" = "positive"))
  bad(restrict = list(g = "increasing"))
  bad(restrict = list(x1 = "positive"), family = "negative_binomial")
  bad(restrict = list(x1 = "positive"),
      constraints = data.frame(class = 1, term = "x2", value = 0))
  bad(restrict = list(x1 = "positive"), known_class = "g")
  expect_error(mixture_regression(y ~ x1 + g:x2, data, n_classes = 2, seed = 1,
                                  restrict = list(g = "increasing")),
               class = "latents_bad_argument")
})

test_that("the restricted search starts with every class on the data", {
  # The outcome rises and then falls in x, so the two unrestricted classes
  # have slopes of opposite sign. Setting the negative slope to zero under
  # the intercept fitted with it leaves that class far from every
  # observation, where the likelihood is flat: the search must not stop there.
  set.seed(1310)
  n <- 150
  x <- runif(n, 0.5, 1.3)
  y <- 4 - 8 * abs(x - 0.9) + rnorm(n, 0, 0.3)
  data <- data.frame(y = y, x = x)
  fit <- mixture_regression(y ~ x, data, n_classes = 2, seed = 1,
                            restrict = list(x = "positive"))
  expect_true(fit$converged)
  expect_true(all(fit$params$beta["x", ] >= 0))
  # Invariant: the restricted maximum is not below the best of a direct
  # multistart of the likelihood written by hand, under the same bounds.
  design <- cbind(1, x)
  lower <- c(-Inf, 0, -Inf, 0, log(0.01), log(0.01), -Inf)
  set.seed(2)
  starts <- lapply(seq_len(40L), function(index) {
    c(rnorm(1, 2, 2), abs(rnorm(1, 0, 4)), rnorm(1, 2, 2), abs(rnorm(1, 0, 4)),
      log(runif(2, 0.2, 1.5)), rnorm(1))
  })
  direct <- vapply(starts, function(start) {
    -stats::optim(start, function(theta) {
      value <- -restrict_hand_gaussian(theta, y, design)
      if (is.finite(value)) value else 1e10
    }, method = "L-BFGS-B", lower = lower, control = list(maxit = 2000L))$value
  }, numeric(1))
  expect_equal(restrict_hand_gaussian(restrict_packed(fit), y, design), fit$log_likelihood,
               tolerance = 1e-8)
  expect_gte(fit$log_likelihood, max(direct) - 1e-5)
  # Every class keeps observations.
  expect_true(all(colSums(fit$expectation$tau) > 5))
  # The caller's random numbers are untouched by the restricted search.
  set.seed(77)
  before <- .Random.seed
  again <- mixture_regression(y ~ x, data, n_classes = 2, seed = 1,
                              restrict = list(x = "positive"))
  expect_identical(.Random.seed, before)
  expect_identical(again$log_likelihood, fit$log_likelihood)
})
