# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# Order restrictions on regression effects: mixture_regression(restrict = )
# (R/order-restrictions.R; ledger row REG-13). References:
#   Latent GOLD 6.1   its monotonicity restrictions (`label = +;`, `label = -;`:
#                     a non-negative coefficient of a numeric predictor, a
#                     non-decreasing effect across the categories of a nominal
#                     one) on nine models of the kit
#                     equivalence/order-restrictions: d1 (two Gaussian classes,
#                     a sign that binds in one class), d1s (a sign the estimate
#                     satisfies), d1free (no restriction), d3 (one Poisson
#                     class), d4 (two Gaussian classes, a factor's effect
#                     non-decreasing), d5 (two binomial classes), d6 (two
#                     Poisson classes, a factor and a sign), r1
#                     (datasets::warpbreaks, breaks non-increasing in the
#                     tension) and r2 (lattice::ethanol, nitrogen oxides
#                     non-decreasing in the equivalence ratio),
#                     fixtures/order-restrictions-latentgold.json.
#   Mplus 9.1.1       MODEL CONSTRAINT on d1, d3, d4, d6, r1 and r2: inequalities
#                     for the signs, squares of NEW parameters for the steps of
#                     a factor, fixtures/order-restrictions-mplus.json.
#   stats, mclust     a bound that binds in every class removes the term: d3 is
#                     glm() without it, r2 the two-component normal mixture of
#                     the outcome (a stationary point of mclust's EM).
# Tolerances, fixed before the comparison: half a unit of the reference's last
# printed place (Latent GOLD four decimals, Mplus three) plus 1e-6 of the
# value; counts exactly. Standard errors against the observed information. A
# coefficient the reference prints without an error (on its bound) must have
# none in latents. The classes of the two programs are matched by the
# coefficients. Latent GOLD's class logits are class k against the first,
# Mplus's class 1 against the last; a residual variance's error is the delta
# method from its log standard deviation's.
#
# Latent GOLD lowers its parameter count by the constraints that bind; Mplus
# and latents count the model's parameters whatever binds. The count is
# compared with Mplus's, and with Latent GOLD's after adding its activated
# constraints.

latentgold <- reference_fixture("fixtures/order-restrictions-latentgold.json")
mplus <- reference_fixture("fixtures/order-restrictions-mplus.json")
covers <- c("mixture_regression()", "get_results.latents_mixture_regression()",
            "vcov.latents_mixture_regression()")

read_case <- function(name) {
  utils::read.csv(reference_data(sprintf("data/order-restrictions-%s.csv", name)))
}
restricted <- function(...) {
  mixture_regression(..., n_starts = 50L, seed = 1L, tol = 1e-12, max_iter = 5000L)
}
as_factor <- function(data, name) {
  data[[name]] <- factor(data[[name]])
  data
}

fits <- list(
  d1 = restricted(y ~ x1 + x2, read_case("d1"), n_classes = 2L, restrict = list(x2 = "positive")),
  d1s = restricted(y ~ x1 + x2, read_case("d1"), n_classes = 2L, restrict = list(x1 = "positive")),
  d1free = restricted(y ~ x1 + x2, read_case("d1"), n_classes = 2L),
  d3 = restricted(u ~ x1 + x2, read_case("d3"), n_classes = 1L, family = "poisson",
                  restrict = list(x2 = "positive")),
  d4 = restricted(y ~ dose, as_factor(read_case("d4"), "dose"), n_classes = 2L,
                  restrict = list(dose = "increasing")),
  d5 = restricted(cbind(successes, trials - successes) ~ x1, read_case("d5"), n_classes = 2L,
                  family = "binomial", restrict = list(x1 = "negative")),
  d6 = restricted(u ~ level + x, as_factor(read_case("d6"), "level"), n_classes = 2L,
                  family = "poisson", restrict = list(level = "decreasing", x = "positive")),
  r1 = restricted(breaks ~ tension, as_factor(read_case("r1"), "tension"), n_classes = 2L,
                  family = "poisson", restrict = list(tension = "decreasing")),
  r2 = restricted(NOx ~ E, read_case("r2"), n_classes = 2L, restrict = list(E = "positive")))

# The latents class of each of the reference's classes: the order under which
# the coefficients are closest.
class_order <- function(fit, rows) {
  k <- fit$spec$n_classes
  if (k == 1L) return(1L)
  stopifnot("the cases have at most two classes" = k == 2L)
  coefficients <- as.data.frame(get_results(fit, "coefficients", vcov_type = "observed"))
  reference <- rows[rows$kind == "coefficient", ]
  distance <- vapply(list(1:2, 2:1), function(order) {
    at <- match(paste(sprintf("class_%d", order[reference$class]), reference$term),
                paste(coefficients$class, coefficients$term))
    sum((coefficients$estimate[at] - reference$estimate)^2)
  }, numeric(1))
  list(1:2, 2:1)[[which.min(distance)]]
}

# latents' value and error of each reference row.
latents_rows <- function(fit, rows, against) {
  coefficients <- as.data.frame(get_results(fit, "coefficients", vcov_type = "observed"))
  covariance <- vcov(fit, type = "observed")
  theta <- coef(fit)
  order <- class_order(fit, rows)
  values <- t(vapply(seq_len(nrow(rows)), function(i) {
    row <- rows[i, ]
    switch(row$kind,
      coefficient = {
        at <- coefficients$class == sprintf("class_%d", order[[row$class]]) & coefficients$term == row$term
        stopifnot("one coefficient per reference row" = sum(at) == 1L)
        c(coefficients$estimate[at], coefficients$std_error[at])
      },
      residual_variance = {
        name <- sprintf("log_sigma.class_%d", order[[row$class]])
        variance <- exp(2 * theta[[name]])
        c(variance, 2 * variance * sqrt(covariance[name, name]))
      },
      class_logit = {
        # Two classes: the logit of latents' class 2 against its class 1.
        name <- "membership.class_2.(Intercept)"
        numerator <- order[[row$class]]
        denominator <- if (identical(against, "first")) order[[1L]] else order[[2L]]
        stopifnot("a class logit compares two classes" = numerator != denominator)
        c(if (numerator == 2L) theta[[name]] else -theta[[name]], sqrt(covariance[name, name]))
      },
      stop("no latents value for kind ", row$kind))
  }, numeric(2)))
  data.frame(key = sprintf("class %s %s %s", rows$class, rows$kind, ifelse(is.na(rows$term), "", rows$term)),
             estimate = values[, 1L], se = values[, 2L], stringsAsFactors = FALSE)
}

compare_case <- function(fixture, program, case, digits, against) {
  fit <- fits[[case]]
  expected_fit <- fixture$fit[fixture$fit$case == case, ]
  rows <- fixture$parameters[fixture$parameters$case == case, ]
  label <- sprintf("%s %s", program, case)
  if (identical(label, "Mplus d3")) {
    expect_known_difference(
      fit$log_likelihood, expected_fit$log_likelihood, reference = fixture, covers = covers,
      quantity = sprintf("log likelihood, %s", label),
      tolerance = 0.5 * 10^-digits + 1e-6 * abs(expected_fit$log_likelihood),
      reason = paste("Mplus's inequality b1 > 0 is strict: it stops with the bounded slope just above zero,",
                     "below its third printed decimal, where the log likelihood (falling by 120 per unit of",
                     "the slope, the bound's multiplier) is 0.007 lower than on the bound. Its other",
                     "estimates are those on the bound to its three decimals."),
      agrees_with = "Latent GOLD 6.1 (-474.4775) and stats::glm() without the bounded term")
  } else {
    expect_reference(fit$log_likelihood, expected_fit$log_likelihood, reference = fixture,
                     covers = covers, quantity = sprintf("log likelihood, %s", label),
                     tolerance = 0.5 * 10^-digits + 1e-6 * abs(expected_fit$log_likelihood))
  }
  ours <- latents_rows(fit, rows, against)
  expect_reference(ours[c("key", "estimate")], data.frame(key = ours$key, estimate = rows$estimate),
                   reference = fixture, covers = covers, key = "key",
                   quantity = sprintf("estimates, %s", label),
                   tolerance = 0.5 * 10^-digits + 1e-6 * max(abs(rows$estimate)))
  free <- !is.na(rows$se)
  expect_reference(ours[free, c("key", "se")], data.frame(key = ours$key[free], se = rows$se[free]),
                   reference = fixture, covers = covers, key = "key",
                   quantity = sprintf("standard errors, %s", label), tolerance = 0.5 * 10^-digits + 1e-6)
  held <- is.na(rows$se) & rows$kind == "coefficient"
  if (any(held)) {
    expect_reference(as.numeric(is.na(ours$se[held])), rep(1, sum(held)), reference = fixture, covers = covers,
                     quantity = sprintf("a coefficient on its bound carries no standard error, %s", label),
                     tolerance = 0)
  }
}

test_that("restricted regressions are Latent GOLD 6.1's", {
  invisible(lapply(names(fits), function(case) {
    compare_case(latentgold, "Latent GOLD", case, digits = 4L, against = "first")
    fit <- fits[[case]]
    expected <- latentgold$fit[latentgold$fit$case == case, ]
    bounds <- if (is.null(fit$spec$restrictions)) logical() else as.data.frame(get_results(fit, "restrictions"))$active
    expect_reference(sum(bounds), expected$activated, reference = latentgold, covers = covers,
                     quantity = sprintf("bounds that bind (Latent GOLD's activated constraints), %s", case),
                     tolerance = 0)
    expect_reference(as.integer(fit$n_parameters), as.integer(expected$n_parameters + expected$activated),
                     reference = latentgold, covers = covers, tolerance = 0,
                     quantity = sprintf("free parameters of the model (Latent GOLD's count plus its activated constraints), %s", case))
    if (expected$activated > 0) {
      expect_known_difference(
        as.integer(fit$n_parameters), as.integer(expected$n_parameters), reference = latentgold, covers = covers,
        quantity = sprintf("number of parameters as printed, %s", case), tolerance = 0,
        reason = paste("Latent GOLD lowers its parameter count by the constraints that bind at the estimate;",
                       "latents, as Mplus, counts the parameters of the model whatever binds."),
        agrees_with = "Mplus 9.1.1, Number of Free Parameters")
    }
  }))
})

test_that("restricted regressions are Mplus 9.1.1's", {
  invisible(lapply(mplus$fit$case, function(case) {
    compare_case(mplus, "Mplus", case, digits = 3L, against = "last")
    expect_reference(as.integer(fits[[case]]$n_parameters),
                     as.integer(mplus$fit$n_parameters[mplus$fit$case == case]), reference = mplus, covers = covers,
                     quantity = sprintf("number of free parameters, Mplus %s", case), tolerance = 0)
  }))
})

test_that("a restriction the estimate satisfies is the fit without it, as in Latent GOLD", {
  free <- latentgold$fit[latentgold$fit$case == "d1free", ]
  satisfied <- latentgold$fit[latentgold$fit$case == "d1s", ]
  expect_identical(satisfied$log_likelihood, free$log_likelihood)
  expect_identical(fits$d1s$log_likelihood, fits$d1free$log_likelihood)
  expect_identical(coef(fits$d1s), coef(fits$d1free))
})

test_that("a bound that binds in every class removes the term", {
  # d3: one Poisson class with its slope on x2 on the bound is glm() without x2.
  reference <- stats::glm(u ~ x1, stats::poisson(), read_case("d3"),
                          control = stats::glm.control(epsilon = 1e-14, maxit = 100L))
  expect_reference(fits$d3$log_likelihood, as.numeric(stats::logLik(reference)), reference = "stats",
                   covers = covers, quantity = "log likelihood, d3 against glm() without the bounded term",
                   tolerance = 1e-8)
  ours <- as.data.frame(get_results(fits$d3, "coefficients", vcov_type = "observed"))
  ours <- ours[ours$term != "x2", ]
  expect_reference(stats::setNames(ours$estimate, ours$term), stats::coef(reference), reference = "stats",
                   covers = covers, quantity = "coefficients, d3 against glm() without the bounded term",
                   tolerance = 1e-6)
  expect_reference(stats::setNames(ours$std_error, ours$term), sqrt(diag(stats::vcov(reference))),
                   reference = "stats", covers = covers, tolerance = 1e-6,
                   quantity = "standard errors, d3 against glm() without the bounded term")
  # r2: both slopes on the bound leave a two-component normal mixture of NOx.
  # mclust's EM for that mixture, started at latents' estimates, must stay
  # there: the estimates are a stationary point of its likelihood.
  skip_without_reference("mclust")
  theta <- coef(fits$r2)
  share <- stats::plogis(theta[["membership.class_2.(Intercept)"]])
  start <- list(pro = c(1 - share, share),
                mean = unname(theta[c("coefficient.class_1.(Intercept)", "coefficient.class_2.(Intercept)")]),
                variance = list(modelName = "V", d = 1L, G = 2L,
                                sigmasq = unname(exp(2 * theta[c("log_sigma.class_1", "log_sigma.class_2")]))))
  mixture <- mclust::emV(read_case("r2")$NOx, parameters = start,
                        control = mclust::emControl(tol = 1e-12, itmax = 10000L))
  mixture_log_likelihood <- sum(mclust::dens(read_case("r2")$NOx, modelName = "V",
                                             parameters = mixture$parameters, logarithm = TRUE))
  expect_reference(fits$r2$log_likelihood, mixture_log_likelihood, reference = "mclust", covers = covers,
                   quantity = "log likelihood, r2 against the normal mixture of the outcome", tolerance = 1e-6)
  expect_reference(start$mean, unname(mixture$parameters$mean), reference = "mclust", covers = covers,
                   quantity = "class intercepts, r2 against the component means of mclust's EM from them",
                   tolerance = 1e-5)
  expect_reference(start$variance$sigmasq, unname(mixture$parameters$variance$sigmasq), reference = "mclust",
                   covers = covers, tolerance = 1e-5,
                   quantity = "residual variances, r2 against the component variances of mclust's EM from them")
})
