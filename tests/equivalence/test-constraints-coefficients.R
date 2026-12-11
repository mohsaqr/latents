# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# Fixed and equal regression coefficients in mixture_regression()
# (R/coefficient-constraints.R; ledger rows CON-01 and OTH-06). References:
#   Mplus 9.1.1 Demo   the three models of the kit equivalence/constraints-coefficients:
#                      ex725 (User's Guide example 7.25, the zero class: class 1's
#                      intercept @-15 and slopes @0, `c ON x1 x3`), gauss3 (a
#                      slope @0, a slope equal in two of three classes), pois2
#                      (an intercept @1.8, a slope equal in both classes, `c ON
#                      x1`), under MLR and under ML with the observed
#                      information, fixtures/constraints-coefficients-mplus.json.
#   Latent GOLD 6.1    the same three with its fixed and equality restrictions,
#                      fixtures/constraints-coefficients-latentgold.json.
#   pscl               zeroinfl(): example 7.25's two-class model with the zero
#                      class's log rate fixed at -40 is the zero-inflated
#                      Poisson regression.
#   flexmix            FLXMRglmfix(fixed = ~ x2): a slope equal in every class.
#   stats::nlminb()    pois2's likelihood written from its definition, with
#                      stats::optimHess() for its errors and the sandwich.
# Tolerances: half a unit of the reference's last printed place (Mplus three
# decimals, Latent GOLD four) plus 1e-6 of the value; counts exactly. Mplus's
# MLR errors against latents' robust errors times sqrt((n - 1) / n) (Mplus's
# sandwich has no CR1 factor); ML and Latent GOLD errors against the observed
# information. Mplus's class logits are class k against the last class, Latent
# GOLD's class k against the first (latents' reference); a residual variance's
# error is the delta method from its log standard deviation's. A coefficient
# the reference holds fixed must have no error in latents.

mplus <- reference_fixture("fixtures/constraints-coefficients-mplus.json")
latentgold <- reference_fixture("fixtures/constraints-coefficients-latentgold.json")
covers <- c("mixture_regression()", "get_results.latents_mixture_regression()",
            "vcov.latents_mixture_regression()")

read_case <- function(name) {
  utils::read.csv(reference_data(sprintf("data/constraints-%s.csv", name)))
}

fits <- list(
  ex725 = mixture_regression(
    u1 ~ x1 + x3, read_case("ex725"), 2L, family = "poisson", membership = ~ x1 + x3,
    constraints = data.frame(parameter = "coefficient", class = 1,
                             term = c("(Intercept)", "x1", "x3"), value = c(-15, 0, 0)),
    n_starts = 20L, seed = 1L, tol = 1e-12),
  gauss3 = mixture_regression(
    y ~ x1 + x2, read_case("gauss3"), 3L,
    constraints = data.frame(class = c(1, 1, 2), term = c("x1", "x2", "x2"),
                             value = c(0, NA, NA), equal = c(NA, "b", "b")),
    n_starts = 40L, seed = 1L, tol = 1e-12),
  pois2 = mixture_regression(
    u ~ x1 + x2, read_case("pois2"), 2L, family = "poisson", membership = ~x1,
    constraints = data.frame(class = c(2, 1, 2), term = c("(Intercept)", "x2", "x2"),
                             value = c(1.8, NA, NA), equal = c(NA, "b", "b")),
    n_starts = 20L, seed = 1L, tol = 1e-12))

# latents' value and error of each reference row. Every class is pinned by the
# constraints, so classes are compared by number.
latents_rows <- function(fit, rows, vcov_type, scale, against) {
  coefficients <- as.data.frame(get_results(fit, "coefficients", vcov_type = vcov_type))
  covariance <- vcov(fit, type = vcov_type)
  theta <- coef(fit)
  k <- fit$spec$n_classes
  contrast_error <- function(weights) {
    names_used <- names(weights)
    sqrt(drop(weights %*% covariance[names_used, names_used] %*% weights))
  }
  values <- t(vapply(seq_len(nrow(rows)), function(i) {
    row <- rows[i, ]
    switch(row$kind,
      coefficient = {
        # A term the reference shares (class NA) is class 1's in an equality set.
        class <- sprintf("class_%d", if (is.na(row$class)) 1L else row$class)
        at <- coefficients$class == class & coefficients$term == row$term
        c(coefficients$estimate[at], scale * coefficients$std_error[at])
      },
      residual_variance = {
        name <- sprintf("log_sigma.class_%d", row$class)
        variance <- exp(2 * theta[[name]])
        c(variance, scale * 2 * variance * sqrt(covariance[name, name]))
      },
      class_logit = {
        member <- function(class) sprintf("membership.class_%d.%s", class, row$term)
        # Mplus: class k against the last; Latent GOLD: against the first.
        weights <- if (identical(against, "last")) {
          stats::setNames(c(if (row$class > 1L) 1, -1),
                          c(if (row$class > 1L) member(row$class), member(k)))
        } else stats::setNames(1, member(row$class))
        c(sum(weights * theta[names(weights)]), scale * contrast_error(weights))
      },
      proportion = {
        classes <- as.data.frame(get_results(fit, "classes"))
        c(classes$share[[row$class]], classes$prior_std_error[[row$class]] %||% NA_real_)
      },
      stop("no latents value for kind ", row$kind))
  }, numeric(2)))
  data.frame(key = sprintf("class %s %s %s", rows$class, rows$kind,
                           ifelse(is.na(rows$term), "", rows$term)),
             estimate = values[, 1L], se = values[, 2L], stringsAsFactors = FALSE)
}

compare_case <- function(fixture, program, case, estimator, digits, against) {
  fit <- fits[[case]]
  expected_fit <- fixture$fit[fixture$fit$case == case & fixture$fit$estimator == estimator, ]
  rows <- fixture$parameters[fixture$parameters$case == case &
                               fixture$parameters$estimator == estimator, ]
  # Latent GOLD prints the reference class's logits as 0 with no error.
  rows <- rows[!(rows$kind == "class_logit" & is.na(rows$se) & rows$estimate == 0), ]
  label <- sprintf("%s %s (%s)", program, case, estimator)
  expect_reference(as.integer(fit$n_parameters), as.integer(expected_fit$n_parameters),
                   reference = fixture, covers = covers,
                   quantity = sprintf("number of free parameters, %s", label), tolerance = 0)
  expect_reference(fit$log_likelihood, expected_fit$log_likelihood, reference = fixture,
                   covers = covers, quantity = sprintf("log likelihood, %s", label),
                   tolerance = 0.5 * 10^-digits + 1e-6 * abs(expected_fit$log_likelihood))
  n <- fit$spec$n
  robust <- identical(estimator, "MLR")
  ours <- latents_rows(fit, rows, if (robust) "robust" else "observed",
                       if (robust) sqrt((n - 1) / n) else 1, against)
  tolerance <- 0.5 * 10^-digits + 1e-6 * max(abs(rows$estimate))
  expect_reference(ours[c("key", "estimate")],
                   data.frame(key = ours$key, estimate = rows$estimate),
                   reference = fixture, covers = covers,
                   quantity = sprintf("estimates, %s", label), tolerance = tolerance, key = "key")
  # Latent GOLD prints no error for a class size estimated with covariates'
  # logits; a proportion's error is compared where both have one.
  free <- !is.na(rows$se) & !is.na(ours$se)
  expect_reference(ours[free, c("key", "se")],
                   data.frame(key = ours$key[free], se = rows$se[free]),
                   reference = fixture, covers = covers,
                   quantity = sprintf("standard errors, %s", label),
                   tolerance = 0.5 * 10^-digits + 1e-6, key = "key")
  held <- is.na(rows$se) & rows$kind == "coefficient"
  if (any(held)) {
    expect_reference(as.numeric(is.na(ours$se[held])), rep(1, sum(held)),
                     reference = fixture, covers = covers,
                     quantity = sprintf("coefficients held fixed carry no standard error, %s", label),
                     tolerance = 0)
  }
}

test_that("fixed and equal coefficients are Mplus 9.1.1's (ML)", {
  invisible(lapply(names(fits), function(case) {
    compare_case(mplus, "Mplus", case, "ML", digits = 3L, against = "last")
  }))
})

test_that("fixed and equal coefficients are Mplus 9.1.1's (MLR)", {
  invisible(lapply(names(fits), function(case) {
    compare_case(mplus, "Mplus", case, "MLR", digits = 3L, against = "last")
  }))
})

test_that("fixed and equal coefficients are Latent GOLD 6.1's", {
  invisible(lapply(names(fits), function(case) {
    compare_case(latentgold, "Latent GOLD", case, "ML", digits = 4L, against = "first")
  }))
})

test_that("the zero class of example 7.25 is pscl's zero-inflated Poisson regression", {
  skip_without_reference("pscl")
  data <- read_case("ex725")
  # At a log rate of -40 the zero class's Poisson mass at zero is 1 to double
  # precision, so the two-class model is the zero-inflated one exactly.
  fit <- mixture_regression(
    u1 ~ x1 + x3, data, 2L, family = "poisson", membership = ~ x1 + x3,
    constraints = data.frame(class = 1, term = c("(Intercept)", "x1", "x3"),
                             value = c(-40, 0, 0)),
    n_starts = 20L, seed = 1L, tol = 1e-12)
  reference <- pscl::zeroinfl(u1 ~ x1 + x3 | x1 + x3, data = data, dist = "poisson",
                              control = pscl::zeroinfl.control(reltol = 1e-14, maxit = 10000L))
  zeroinfl_covers <- c("mixture_regression()", "get_results.latents_mixture_regression()")
  expect_reference(fit$log_likelihood, as.numeric(stats::logLik(reference)),
                   reference = "pscl", covers = zeroinfl_covers, tolerance = 1e-6,
                   quantity = "example 7.25 log likelihood, against zeroinfl()")
  coefficients <- as.data.frame(get_results(fit, "coefficients"))
  membership <- as.data.frame(get_results(fit, "membership"))
  ours <- c(coefficients$estimate[coefficients$class == "class_2"], -membership$estimate)
  ours_se <- c(coefficients$std_error[coefficients$class == "class_2"], membership$std_error)
  # zeroinfl's zero part is the log odds of the zero class, class 1: latents'
  # membership coefficients of class 2 against class 1 with the sign reversed.
  expect_reference(ours, unname(stats::coef(reference)), reference = "pscl",
                   covers = zeroinfl_covers, tolerance = 1e-5,
                   quantity = "example 7.25 count and zero coefficients, against zeroinfl()")
  expect_reference(ours_se, unname(sqrt(diag(stats::vcov(reference)))), reference = "pscl",
                   covers = zeroinfl_covers, tolerance = 1e-5,
                   quantity = "example 7.25 standard errors, against zeroinfl()")
})

test_that("a slope equal in every class is flexmix's fixed coefficient", {
  skip_without_reference("flexmix")
  data <- read_case("pois2")
  fit <- mixture_regression(u ~ x1 + x2, data, 2L, family = "poisson", membership = ~x1,
                            constraints = data.frame(class = 1:2, term = "x2", equal = "b"),
                            n_starts = 20L, seed = 1L, tol = 1e-12)
  # flexmix's EM from latents' posteriors, to its own maximum.
  reference <- flexmix::flexmix(u ~ x1, data = data, k = 2L,
                                cluster = as.matrix(fit$expectation$tau),
                                model = flexmix::FLXMRglmfix(family = "poisson", fixed = ~x2),
                                concomitant = flexmix::FLXPmultinom(~x1),
                                control = list(tolerance = 1e-14, iter.max = 100000L))
  flexmix_covers <- "mixture_regression()"
  # The slot: flexmix's logLik() method is found only with flexmix attached.
  expect_reference(fit$log_likelihood, reference@logLik,
                   reference = "flexmix", covers = flexmix_covers, tolerance = 1e-6,
                   quantity = "pois2 with an equal slope, log likelihood against flexmix")
  parameters <- flexmix::parameters(reference)
  expected <- c(parameters["coef.(Intercept)", ], parameters["coef.x1", ],
                parameters["coef.x2", 1L],
                flexmix::parameters(reference, which = "concomitant")[, 2L])
  ours <- c(fit$params$beta["(Intercept)", ], fit$params$beta["x1", ],
            fit$params$beta["x2", 1L], fit$params$gamma[, 2L])
  expect_reference(unname(ours), unname(expected), reference = "flexmix",
                   covers = flexmix_covers, tolerance = 1e-5,
                   quantity = "pois2 with an equal slope, estimates against flexmix")
  expect_reference(as.integer(fit$n_parameters), 7L, reference = "flexmix",
                   covers = flexmix_covers, tolerance = 0,
                   quantity = "pois2 with an equal slope, parameter count (flexmix's df)")
})

test_that("pois2 is the maximum, Hessian and sandwich of its definition", {
  fit <- fits[["pois2"]]
  data <- read_case("pois2")
  # Free: class 1's intercept and x1 slope, class 2's x1 slope, the shared x2
  # slope, and class 2's membership intercept and x1 slope.
  loglik <- function(theta, total = TRUE) {
    share <- stats::plogis(theta[[5L]] + theta[[6L]] * data$x1)
    rate_1 <- exp(theta[[1L]] + theta[[2L]] * data$x1 + theta[[4L]] * data$x2)
    rate_2 <- exp(1.8 + theta[[3L]] * data$x1 + theta[[4L]] * data$x2)
    each <- log((1 - share) * stats::dpois(data$u, rate_1) +
                  share * stats::dpois(data$u, rate_2))
    if (total) sum(each) else each
  }
  beta <- fit$params$beta
  at_fit <- c(beta["(Intercept)", 1L], beta["x1", 1L], beta["x1", 2L], beta["x2", 1L],
              fit$params$gamma[, 2L])
  # From a perturbed start, then restarted where it stopped: one nlminb run
  # stops 8e-9 short of the maximum the restart reaches.
  optimum <- stats::nlminb(at_fit + 0.05, function(theta) -loglik(theta),
                           control = list(rel.tol = 1e-14, iter.max = 1000L))
  optimum <- stats::nlminb(optimum$par, function(theta) -loglik(theta),
                           control = list(rel.tol = 1e-15, iter.max = 1000L))
  definition_covers <- c("mixture_regression()", "get_results.latents_mixture_regression()")
  expect_reference(fit$log_likelihood, -optimum$objective, reference = "stats",
                   covers = definition_covers, tolerance = 1e-8,
                   quantity = "pois2 log likelihood, against a general optimizer of its definition")
  expect_reference(unname(at_fit), unname(optimum$par), reference = "stats",
                   covers = definition_covers, tolerance = 1e-4,
                   quantity = "pois2 estimates, against a general optimizer of its definition")
  covariance <- solve(stats::optimHess(at_fit, function(theta) -loglik(theta)))
  ours_errors <- function(vcov_type) {
    coefficients <- as.data.frame(get_results(fit, "coefficients", vcov_type = vcov_type))
    membership <- as.data.frame(get_results(fit, "membership", vcov_type = vcov_type))
    error <- function(class, term) {
      coefficients$std_error[coefficients$class == class & coefficients$term == term]
    }
    c(error("class_1", "(Intercept)"), error("class_1", "x1"), error("class_2", "x1"),
      error("class_1", "x2"), membership$std_error)
  }
  expect_reference(ours_errors("observed"), unname(sqrt(diag(covariance))),
                   reference = "stats", covers = definition_covers, tolerance = 1e-5,
                   quantity = "pois2 standard errors, against the Hessian of its definition")
  scores <- vapply(seq_along(at_fit), function(j) {
    step <- replace(numeric(length(at_fit)), j, 1e-5)
    (loglik(at_fit + step, total = FALSE) - loglik(at_fit - step, total = FALSE)) / 2e-5
  }, numeric(nrow(data)))
  sandwich <- covariance %*% crossprod(scores) %*% covariance
  n <- nrow(data)
  expect_reference(sqrt((n - 1) / n) * ours_errors("robust"), unname(sqrt(diag(sandwich))),
                   reference = "stats", covers = definition_covers, tolerance = 1e-5,
                   quantity = "pois2 robust standard errors, against the sandwich of its definition")
})
