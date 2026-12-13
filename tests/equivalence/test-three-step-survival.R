# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# Step three for a time to an event, three_step(event = ) (STEP-10).
# References:
#
#   survival::survreg()  with classes separated so far that nobody is
#                        misclassified, every method is the survival
#                        regression of each class
#   independent          the weighted Weibull score reduced to one equation in
#                        the shape and solved by stats::uniroot() (BCH and
#                        proportional weights), and the step-three likelihood
#                        written out and maximized by stats::optim() (ML)
#
# No program was found that fits this model: Latent GOLD's Step3 has no
# right-censored dependent variable, and lcmm::externVar() corrects by a
# joint likelihood, another estimator. The recovery of the truth against the
# one-step joint model is in the kit equivalence/three-step-survival.

step_data <- function(separation, n = 600) {
  withr::with_seed(20261213, {
    truth <- 1L + stats::rbinom(n, 1L, 0.45)
    time <- stats::rweibull(n, shape = c(2, 1.3)[truth], scale = exp(c(2, 0.8)[truth]))
    censoring <- stats::runif(n, 2, 12)
    data.frame(y1 = stats::rnorm(n, c(-1, 1)[truth] * separation / 2),
               y2 = stats::rnorm(n, c(-1, 1)[truth] * separation / 2),
               y3 = stats::rnorm(n, c(-1, 1)[truth] * separation / 2),
               years = pmin(time, censoring), died = as.numeric(time <= censoring),
               truth = truth)
  })
}
step_fit <- function(data) {
  suppressMessages(lpa(data, c("y1", "y2", "y3"), n_profiles = 2, n_starts = 3, seed = 1))
}
part <- function(table, name, column = "estimate") {
  table <- as.data.frame(table)
  table[[column]][table$parameter == name]
}
methods <- c("bch", "ml", "proportional", "modal")

test_that("with separated classes every method is survival::survreg() per class", {
  skip_without_reference("survival")
  data <- step_data(separation = 12)
  fit <- step_fit(data)
  # The fitted classes in the order of the simulated ones.
  first <- as.data.frame(three_step(fit, data, "truth", method = "modal"))$estimate
  order_classes <- order(first)
  invisible(lapply(c("weibull", "lognormal", "loglogistic", "exponential"), function(family) {
    references <- lapply(1:2, function(class) {
      survival::survreg(survival::Surv(years, died) ~ 1, data[data$truth == class, ],
                        dist = family)
    })
    invisible(lapply(methods, function(method) {
      table <- three_step(fit, data, "years", event = "died", family = family,
                          method = method)
      expect_reference(part(table, "location")[order_classes],
                       unname(vapply(references, stats::coef, numeric(1))),
                       reference = "survival", covers = "three_step()", tolerance = 1e-5,
                       key = paste("class", 1:2),
                       quantity = sprintf("locations of log time, %s, %s, separated classes",
                                          family, method))
      if (!identical(family, "exponential")) {
        expect_reference(part(table, "scale")[order_classes],
                         vapply(references, `[[`, numeric(1), "scale"),
                         reference = "survival", covers = "three_step()", tolerance = 1e-5,
                         key = paste("class", 1:2),
                         quantity = sprintf("scales of log time, %s, %s, separated classes",
                                            family, method))
      }
    }))
    # The observed information of the ML model is that of survreg().
    observed <- three_step(fit, data, "years", event = "died", family = family,
                           method = "ml", vcov_type = "observed")
    expect_reference(part(observed, "location", "standard_error")[order_classes],
                     unname(vapply(references, function(model) {
                       sqrt(stats::vcov(model)[1L, 1L])
                     }, numeric(1))), reference = "survival", covers = "three_step()",
                     tolerance = 1e-4, measure = "relative", key = paste("class", 1:2),
                     quantity = sprintf("standard errors of the locations, %s, ml, separated classes",
                                        family))
  }))
})

test_that("the weighted Weibull estimates solve the profiled score equation", {
  data <- step_data(separation = 2)
  fit <- step_fit(data)
  posteriors <- fit$subject_posteriors
  modal <- max.col(posteriors, ties.method = "first")
  # The classification errors P(assigned | true) and their inverse, written out.
  errors <- vapply(1:2, function(assigned) {
    colSums(posteriors * (modal == assigned)) / colSums(posteriors)
  }, numeric(2))
  weights <- list(bch = solve(errors)[modal, ], proportional = posteriors)
  expect_lt(min(weights$bch), 0)
  # A weighted Weibull likelihood with shape p = 1 / scale: the location has
  # the closed form log(sum w T^p / sum w d) / p, and p solves one equation.
  solve_class <- function(w) {
    time <- data$years
    died <- data$died
    equation <- function(p) {
      sum(w * died) / p + sum(w * died * log(time)) -
        sum(w * died) * sum(w * time^p * log(time)) / sum(w * time^p)
    }
    p <- stats::uniroot(equation, c(0.05, 20), tol = 1e-12)$root
    c(location = log(sum(w * time^p) / sum(w * died)) / p, scale = 1 / p)
  }
  # The sandwich of the weighted estimating equation, written out: the unit's
  # weighted score in (location, log scale), the derivative of its sum by
  # numDeriv, and the factor n / (n - 1) of the package's sandwiches.
  sandwich_errors <- function(w, estimate) {
    scores <- function(theta) {
      z <- (log(data$years) - theta[[1L]]) / exp(theta[[2L]])
      w * cbind((exp(z) - data$died) / exp(theta[[2L]]),
                z * (exp(z) - data$died) - data$died)
    }
    at <- c(estimate[["location"]], log(estimate[["scale"]]))
    bread <- solve(numDeriv::jacobian(function(theta) colSums(scores(theta)), at))
    n <- nrow(data)
    sqrt(diag(bread %*% crossprod(scores(at)) %*% t(bread)) * n / (n - 1))
  }
  invisible(lapply(names(weights), function(method) {
    expected <- vapply(1:2, function(class) solve_class(weights[[method]][, class]),
                       numeric(2))
    table <- three_step(fit, data, "years", event = "died", method = method)
    if (requireNamespace("numDeriv", quietly = TRUE)) {
      errors <- vapply(1:2, function(class) {
        sandwich_errors(weights[[method]][, class], expected[, class])
      }, numeric(2))
      independent <- three_step(fit, data, "years", event = "died", method = method,
                                vcov_type = "independent")
      # Agreement shown: 4.6e-9 relative; the tolerance is twenty times that.
      expect_reference(
        c(part(independent, "location", "standard_error"),
          part(independent, "scale", "standard_error") / part(independent, "scale")),
        c(errors[1L, ], errors[2L, ]),
        reference = "independent: sandwich of the weighted Weibull score written out, numDeriv::jacobian()",
        covers = "three_step()", tolerance = 1e-7, measure = "relative",
        key = c("location 1", "location 2", "log scale 1", "log scale 2"),
        quantity = sprintf("sandwich standard errors, weibull, %s, overlapping classes",
                           method))
    }
    reference <- "independent: the weighted Weibull score profiled to one equation, stats::uniroot()"
    expect_reference(part(table, "location"), unname(expected["location", ]),
                     reference = reference, covers = "three_step()", tolerance = 1e-6,
                     key = paste("class", 1:2),
                     quantity = sprintf("locations of log time, weibull, %s, overlapping classes",
                                        method))
    expect_reference(part(table, "scale"), unname(expected["scale", ]),
                     reference = reference, covers = "three_step()", tolerance = 1e-6,
                     key = paste("class", 1:2),
                     quantity = sprintf("scales of log time, weibull, %s, overlapping classes",
                                        method))
    expect_reference(part(table, "median"),
                     unname(exp(expected["location", ]) * log(2)^expected["scale", ]),
                     reference = reference, covers = "three_step()", tolerance = 1e-5,
                     key = paste("class", 1:2),
                     quantity = sprintf("median times, weibull, %s, overlapping classes", method))
  }))
  # ML: the likelihood with the class sizes and classification errors fixed.
  sizes <- colMeans(posteriors)
  negative <- function(theta) {
    mixture <- vapply(1:2, function(class) {
      z <- (log(data$years) - theta[[class]]) / exp(theta[[2L + class]])
      sizes[[class]] * errors[class, modal] *
        exp(data$died * (z - theta[[2L + class]] - log(data$years)) - exp(z))
    }, numeric(nrow(data)))
    -sum(log(rowSums(mixture)))
  }
  table <- three_step(fit, data, "years", event = "died", method = "ml",
                      vcov_type = "observed")
  ours <- c(part(table, "location"), log(part(table, "scale")))
  independent <- stats::optim(ours + c(0.3, -0.3, 0.2, -0.2), negative, method = "BFGS",
                              control = list(reltol = 1e-15, maxit = 2000))
  reference <- "independent: the step-three likelihood written out, stats::optim() and numDeriv::hessian()"
  expect_reference(attr(table, "log_likelihood"), -independent$value, reference = reference,
                   covers = "three_step()", tolerance = 1e-6,
                   quantity = "step-three log likelihood, weibull, ml")
  expect_reference(ours, independent$par, reference = reference, covers = "three_step()",
                   tolerance = 1e-4,
                   key = c("location 1", "location 2", "log scale 1", "log scale 2"),
                   quantity = "step-three estimates, weibull, ml")
  skip_without_reference("numDeriv")
  expected <- sqrt(diag(solve(numDeriv::hessian(negative, ours))))
  expect_reference(c(part(table, "location", "standard_error"),
                     part(table, "scale", "standard_error") / part(table, "scale")),
                   expected, reference = reference, covers = "three_step()",
                   tolerance = 1e-3, measure = "relative",
                   key = c("location 1", "location 2", "log scale 1", "log scale 2"),
                   quantity = "step-three standard errors (observed information), weibull, ml")
})
