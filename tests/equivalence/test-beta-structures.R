# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# A beta outcome in the structures of mixture_regression(): `known_class`,
# `restrict`, and as one outcome of several (ledger row GRO-21). Data
# (data/beta-regression-<name>.csv, written by the kit
# equivalence/beta-regression, make-kit-2.R):
#   k1  simulated: y ~ time, 240 persons with 5 occasions, two classes, a
#       known class g of the persons
#   o1  simulated: y ~ x1 + x2, 500 rows, two classes, the slope of x2
#       negative in one
#   m1  simulated: 600 rows, two classes, three outcomes on x: p a
#       proportion, y Gaussian, c a count
# References:
#   Latent GOLD 6.1   k1: `Cluster <- 1 + g` (invariance = "measurement");
#                     k2: the coefficients crossed with g ("variances");
#                     o1: `(b) x2 | Cluster; b = +;`; m1: `dependent p beta,
#                     y continuous, c poisson`.
#                     fixtures/beta-structures-latentgold.json.
#   the definition    known classes: invariance = "full" is the plain fit and
#                     "none" the separate fits of the known classes, each
#                     plus the multinomial term of the known classes. o1 and
#                     m1: the mixture's log likelihood written from the
#                     definition with dbeta(), dnorm() and dpois() and
#                     maximised by stats::nlminb() (o1 with the bound), from
#                     the values that drew the data.
# Tolerances (the kit's README.md, fixed before the comparisons were run):
# Latent GOLD half a unit of its fourth printed decimal plus 1e-6 of the
# value, parameter counts exactly. The known-class identities 1e-8. nlminb()
# 1e-6 on the log likelihood, 1e-4 (scaled) on estimates and standard errors.

structure_data <- function(name) {
  utils::read.csv(reference_data(sprintf("data/beta-regression-%s.csv", name)))
}
known_fit <- function(data, ...) {
  mixture_regression(y ~ time, data, 2L, family = "beta", id = "id", class_level = "group",
                     seed = 1L, n_starts = 10L, tol = 1e-13, max_iter = 5000L, ...)
}
structure_fits <- local({
  made <- list()
  function(name) {
    if (is.null(made[[name]])) {
      made[[name]] <<- switch(name,
        k1 = known_fit(structure_data("k1"), known_class = "g", invariance = "measurement"),
        k2 = known_fit(structure_data("k1"), known_class = "g", invariance = "variances"),
        o1 = mixture_regression(y ~ x1 + x2, structure_data("o1"), 2L, family = "beta",
                                seed = 1L, n_starts = 20L, tol = 1e-13,
                                restrict = list(x2 = "positive")),
        m1 = mixture_regression(list(p = p ~ x, y = y ~ x, c = c ~ x), structure_data("m1"),
                                2L, family = c("beta", "gaussian", "poisson"), seed = 1L,
                                n_starts = 20L, tol = 1e-13))
    }
    made[[name]]
  }
})
known_covers <- c("mixture_regression()", "coef.latents_known_mixture()")
known_likelihood <- c("mixture_regression()", "logLik.latents_known_mixture()")
known_errors <- c("mixture_regression()", "vcov.latents_known_mixture()")
plain_covers <- c("mixture_regression()", "coef.latents_mixture_regression()")
plain_likelihood <- c("mixture_regression()", "logLik.latents_mixture_regression()")
plain_errors <- c("mixture_regression()", "vcov.latents_mixture_regression()")
several_covers <- c("mixture_regression()", "coef.latents_multivariate_regression()")
several_likelihood <- c("mixture_regression()", "logLik.latents_multivariate_regression()")
several_errors <- c("mixture_regression()", "vcov.latents_multivariate_regression()")

# The multinomial log likelihood of the known classes of the persons, which a
# known-class fit of latents counts (one parameter here) and Latent GOLD's
# model of the classes given g does not.
known_term <- function(data) {
  counts <- table(data$g[!duplicated(data$id)])
  sum(counts * log(counts / sum(counts)))
}

# ---- Known classes: the identities -------------------------------------------

test_that("known classes of a beta outcome are the plain fit and the separate fits", {
  data <- structure_data("k1")
  reference <- "independent: the fits without known classes, plus the multinomial term of the known classes"
  plain <- known_fit(data)
  full <- known_fit(data, known_class = "g", invariance = "full")
  expect_reference(full$log_likelihood, plain$log_likelihood + known_term(data),
                   reference = reference, covers = known_likelihood, tolerance = 1e-8,
                   quantity = "k1, invariance = \"full\": log likelihood")
  separate <- vapply(sort(unique(data$g)), function(level) {
    known_fit(data[data$g == level, ])$log_likelihood
  }, numeric(1))
  none <- known_fit(data, known_class = "g", invariance = "none")
  expect_reference(none$log_likelihood, sum(separate) + known_term(data),
                   reference = reference, covers = known_likelihood, tolerance = 1e-8,
                   quantity = "k1, invariance = \"none\": log likelihood")
})

# ---- Latent GOLD 6.1 ---------------------------------------------------------

latentgold_structures <- reference_fixture("fixtures/beta-structures-latentgold.json")
structure_half <- function(values) 0.5e-4 + 1e-6 * max(abs(values))

# A function of latents' estimates and its standard error by the delta
# method, differenced over the coordinates.
structure_delta <- function(fit, f) {
  theta <- coef(fit)
  covariance <- vcov(fit)[names(theta), names(theta)]
  gradient <- vapply(names(theta), function(name) {
    up <- replace(theta, name, theta[[name]] + 1e-6)
    down <- replace(theta, name, theta[[name]] - 1e-6)
    (f(up) - f(down)) / 2e-6
  }, numeric(1))
  c(estimate = f(theta), se = sqrt(drop(crossprod(gradient, covariance %*% gradient))))
}

# latents' value for each row Latent GOLD printed in one case. `outcome` is
# the beta dependent, whose intercepts order the classes of both programs;
# `prefix` is the outcome's prefix in latents' names (several outcomes);
# `known` says the coefficients are by known class (k2), where Latent GOLD's
# terms g2 and g2t are the second known class's differences from the first.
latentgold_rows <- function(case, fit, outcome, prefix = function(lhs) "", known = FALSE,
                            gaussian = character()) {
  rows <- latentgold_structures$parameters
  rows <- rows[rows$case == case, ]
  theta <- coef(fit)
  coefficient <- function(theta, lhs, class, term, group = 1L) {
    theta[[sprintf("%scoefficient.class_%d.%s%s", prefix(lhs), class,
                   if (known) sprintf(".known_%d:", group) else "", term)]]
  }
  ours_intercepts <- vapply(1:2, \(class) coefficient(theta, outcome, class, "(Intercept)"),
                            numeric(1))
  theirs <- rows[rows$lhs == outcome & rows$term == "1", ]
  theirs_intercepts <- theirs$estimate[order(theirs$class)]
  # Latent GOLD's class c is latents' class ours_of[c].
  ours_of <- order(ours_intercepts)[rank(theirs_intercepts)]
  logit <- function(theta, class, suffix) {
    name <- sprintf("membership.class_%d.%s", class, suffix)
    if (class == 1L) 0 else theta[[name]]
  }
  value_of <- function(row) {
    class <- if (row$class > 0L) ours_of[[row$class]] else NA_integer_
    if (grepl("^Cluster\\(2\\)$", row$lhs)) {
      suffix <- if (identical(row$term, "1")) "(Intercept)" else ".known_2"
      return(\(theta) logit(theta, ours_of[[2L]], suffix) - logit(theta, ours_of[[1L]], suffix))
    }
    if (identical(row$section, "variances")) {
      if (row$lhs %in% gaussian) {
        return(\(theta) exp(2 * theta[[sprintf("%slog_sigma.class_%d", prefix(row$lhs), class)]]))
      }
      return(\(theta) exp(-theta[[sprintf("%slog_precision.class_%d", prefix(row$lhs), class)]]))
    }
    switch(row$term,
           "1" = \(theta) coefficient(theta, row$lhs, class, "(Intercept)"),
           g2 = \(theta) coefficient(theta, row$lhs, class, "(Intercept)", 2L) -
             coefficient(theta, row$lhs, class, "(Intercept)", 1L),
           g2t = \(theta) coefficient(theta, row$lhs, class, "time", 2L) -
             coefficient(theta, row$lhs, class, "time", 1L),
           \(theta) coefficient(theta, row$lhs, class, row$term))
  }
  # The reference categories of the class model are printed as zeros.
  rows <- rows[!(grepl("^Cluster", rows$lhs) & is.na(rows$se)), ]
  values <- t(vapply(seq_len(nrow(rows)), \(at) structure_delta(fit, value_of(rows[at, ])),
                     numeric(2)))
  data.frame(key = sprintf("%s %s <- %s class %d", rows$section, rows$lhs, rows$term, rows$class),
             estimate = values[, 1L], se = values[, 2L], theirs = rows$estimate,
             theirs_se = rows$se)
}
expect_latentgold <- function(case, fit, covers, likelihood, errors, counted, term = 0, ...) {
  printed <- latentgold_structures$fit[latentgold_structures$fit$case == case, ]
  expect_reference(as.integer(fit$n_parameters), as.integer(printed$n_parameters) + counted,
                   reference = latentgold_structures, covers = likelihood, tolerance = 0,
                   quantity = sprintf("%s: number of parameters", case))
  expect_reference(fit$log_likelihood, printed$log_likelihood + term,
                   reference = latentgold_structures, covers = likelihood,
                   tolerance = structure_half(printed$log_likelihood),
                   quantity = sprintf("%s: log likelihood", case))
  beside <- latentgold_rows(case, fit, ...)
  expect_reference(beside[c("key", "estimate")],
                   data.frame(key = beside$key, estimate = beside$theirs),
                   reference = latentgold_structures, covers = covers, key = "key",
                   tolerance = structure_half(beside$theirs),
                   quantity = sprintf("%s: class logits, coefficients and dispersions", case))
  printed_errors <- beside[!is.na(beside$theirs_se), ]
  expect_reference(printed_errors[c("key", "se")],
                   data.frame(key = printed_errors$key, se = printed_errors$theirs_se),
                   reference = latentgold_structures, covers = errors, key = "key",
                   tolerance = structure_half(printed_errors$theirs_se),
                   quantity = sprintf("%s: standard errors", case))
}

test_that("known classes of a beta outcome are Latent GOLD 6.1's class model on g", {
  data <- structure_data("k1")
  # Latent GOLD's log likelihood is of y given g; latents' counts g too, with
  # its one free share.
  expect_latentgold("k1", structure_fits("k1"), known_covers, known_likelihood, known_errors,
                    counted = 1L, term = known_term(data), outcome = "y")
  expect_latentgold("k2", structure_fits("k2"), known_covers, known_likelihood, known_errors,
                    counted = 1L, term = known_term(data), outcome = "y", known = TRUE)
})

test_that("a sign restriction of a beta regression is Latent GOLD 6.1's", {
  fit <- structure_fits("o1")
  restrictions <- as.data.frame(get_results(fit, "restrictions"))
  expect_identical(sum(restrictions$active), 1L)
  # Latent GOLD does not count the coefficient its restriction holds at zero.
  expect_latentgold("o1", fit, plain_covers, plain_likelihood, plain_errors,
                    counted = sum(restrictions$active), outcome = "y")
})

test_that("a beta outcome beside a Gaussian and a Poisson is Latent GOLD 6.1's", {
  expect_latentgold("m1", structure_fits("m1"), several_covers, several_likelihood,
                    several_errors, counted = 0L, outcome = "p",
                    prefix = \(lhs) paste0(lhs, "."), gaussian = "y")
})

# ---- The definition ----------------------------------------------------------

structure_reference <- "independent: stats::nlminb() on the model's definition (dbeta, dnorm, dpois)"
log_mixture <- function(first, second, logit) {
  top <- pmax(first, second + logit)
  sum(top + log(exp(first - top) + exp(second + logit - top)) - log1p(exp(logit)))
}
beta_density <- function(y, eta, log_precision) {
  mean <- stats::plogis(eta)
  stats::dbeta(y, mean * exp(log_precision), (1 - mean) * exp(log_precision), log = TRUE)
}
nlminb_control <- list(rel.tol = 1e-14, x.tol = 1e-12, iter.max = 5000L, eval.max = 10000L)

test_that("a restricted beta regression mixture is the bounded maximum of the definition", {
  data <- structure_data("o1")
  fit <- structure_fits("o1")
  # theta: class logit; then by class the intercept, the slopes of x1 and x2
  # and the log precision.
  objective <- function(theta) {
    by_class <- function(at) {
      beta_density(data$y, theta[[at]] + theta[[at + 1L]] * data$x1 + theta[[at + 2L]] * data$x2,
                   theta[[at + 3L]])
    }
    -log_mixture(by_class(2L), by_class(6L), theta[[1L]])
  }
  # From the values that drew o1, the restricted slope from its bound.
  lower <- replace(rep(-Inf, 9L), c(4L, 8L), 0)
  optimum <- stats::nlminb(c(qlogis(0.45), -0.8, 0.6, 0.5, log(25), 0.7, -0.4, 0, log(12)),
                           objective, lower = lower, control = nlminb_control)
  theta <- coef(fit)
  names_ours <- c("membership.class_2.(Intercept)",
                  grep("class_1", names(theta), value = TRUE),
                  grep("^(coefficient|log_precision)\\.class_2", names(theta), value = TRUE))
  # The classes of the definition, drawn first with the lower intercept, in
  # latents' order.
  swap <- theta[["coefficient.class_1.(Intercept)"]] > theta[["coefficient.class_2.(Intercept)"]]
  theirs <- if (swap) c(-optimum$par[[1L]], optimum$par[6:9], optimum$par[2:5]) else optimum$par
  expect_reference(fit$log_likelihood, -optimum$objective, reference = structure_reference,
                   covers = plain_likelihood, tolerance = 1e-6,
                   quantity = "o1: log likelihood under the sign restriction")
  expect_reference(unname(theta[names_ours]), theirs, reference = structure_reference,
                   covers = plain_covers, tolerance = 1e-4, measure = "scaled",
                   quantity = "o1: class logit, coefficients and log precisions")
  # The errors of the free coordinates, the held one fixed on its bound.
  held <- which(optimum$par == 0)
  expect_identical(length(held), 1L)
  free_objective <- function(free) objective(replace(optimum$par, -held, free))
  free_errors <- sqrt(diag(solve(stats::optimHess(optimum$par[-held], free_objective))))
  errors <- replace(rep(0, 9L), -held, free_errors)
  errors <- if (swap) c(errors[[1L]], errors[6:9], errors[2:5]) else errors
  expect_reference(unname(sqrt(diag(vcov(fit)))[names_ours]), errors,
                   reference = structure_reference, covers = plain_errors, tolerance = 1e-4,
                   measure = "scaled",
                   quantity = "o1: standard errors, zero for the coefficient held on its bound")
})

test_that("a beta, a Gaussian and a Poisson outcome are the maximum of the definition", {
  data <- structure_data("m1")
  fit <- structure_fits("m1")
  # theta: class logit; then by class the beta intercept, slope and log
  # precision, the Gaussian intercept, slope and log sigma, the Poisson
  # intercept and slope.
  objective <- function(theta) {
    by_class <- function(at) {
      beta_density(data$p, theta[[at]] + theta[[at + 1L]] * data$x, theta[[at + 2L]]) +
        stats::dnorm(data$y, theta[[at + 3L]] + theta[[at + 4L]] * data$x,
                     exp(theta[[at + 5L]]), log = TRUE) +
        stats::dpois(data$c, exp(theta[[at + 6L]] + theta[[at + 7L]] * data$x), log = TRUE)
    }
    -log_mixture(by_class(2L), by_class(10L), theta[[1L]])
  }
  # From the values that drew m1.
  optimum <- stats::nlminb(c(qlogis(0.4), -0.9, 0.5, log(20), 0, 0.4, log(0.7), 0.2, 0.3,
                             0.8, -0.3, log(10), 1.5, -0.2, 0, 1.1, 0.1),
                           objective, control = nlminb_control)
  errors <- sqrt(diag(solve(stats::optimHess(optimum$par, objective))))
  theta <- coef(fit)
  of_class <- function(class) {
    sprintf(c("p.coefficient.class_%d.(Intercept)", "p.coefficient.class_%d.x",
              "p.log_precision.class_%d", "y.coefficient.class_%d.(Intercept)",
              "y.coefficient.class_%d.x", "y.log_sigma.class_%d",
              "c.coefficient.class_%d.(Intercept)", "c.coefficient.class_%d.x"), class)
  }
  # The definition's first class has the lower beta intercept.
  swap <- theta[["p.coefficient.class_1.(Intercept)"]] > theta[["p.coefficient.class_2.(Intercept)"]]
  order <- if (swap) 2:1 else 1:2
  names_ours <- c("membership.class_2.(Intercept)", of_class(order[[1L]]), of_class(order[[2L]]))
  sign <- c(if (swap) -1 else 1, rep(1, 16L))
  expect_reference(as.integer(fit$n_parameters), length(optimum$par),
                   reference = structure_reference, covers = several_likelihood, tolerance = 0,
                   quantity = "m1: number of parameters")
  expect_reference(fit$log_likelihood, -optimum$objective, reference = structure_reference,
                   covers = several_likelihood, tolerance = 1e-6,
                   quantity = "m1: log likelihood")
  expect_reference(unname(theta[names_ours]) * sign, optimum$par,
                   reference = structure_reference, covers = several_covers, tolerance = 1e-4,
                   measure = "scaled",
                   quantity = "m1: class logit, coefficients, log precisions and log sigmas")
  expect_reference(unname(sqrt(diag(vcov(fit)))[names_ours]), errors,
                   reference = structure_reference, covers = several_errors, tolerance = 1e-4,
                   measure = "scaled", quantity = "m1: standard errors")
})
