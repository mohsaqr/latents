# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# Random effects of a beta outcome, mixture_regression(family = "beta",
# random = ), beside Latent GOLD 6.1's continuous factors with a beta
# dependent (ledger row GRO-21; the other references of these fits are in
# test-beta-growth.R). Data and cases (kit equivalence/beta-regression,
# make-kit-2.R; fixtures/beta-structures-latentgold.json):
#   g1   y ~ time, 200 persons with 6 occasions, one class, a random intercept
#   g2e  300 persons with 6 occasions, two classes, a random intercept with
#        one variance
#   g2   the same, the variance by class
# Latent GOLD integrates over a continuous factor by Gauss-Hermite quadrature
# on fixed nodes (here its maximum, 50), latents by adaptive quadrature, the
# nodes placed at each person's posterior mode. With six proportions a
# person, the posterior of the random intercept is narrow beside the fixed
# nodes' spacing, and the fixed rule's sum is not the integral to the
# precision Latent GOLD prints. Two things are therefore shown:
#   1. Latent GOLD's listing is the maximum of the model's definition summed
#      on the 50 fixed Gauss-Hermite nodes (base R: dbeta(), the nodes from
#      the Hermite recurrence, stats::nlminb() from the listing's values),
#      to half a unit of its fourth printed decimal.
#   2. latents' fit, which test-beta-growth.R shows to be the maximum of the
#      definition's integral (a fine grid; GLMMadaptive), is beside Latent
#      GOLD's listing within the tolerance declared before the run (5e-4
#      plus 1e-6 of the value) where it is, and a declared known difference,
#      of the size of the fixed rule's error, where it is not.

growth_covers <- c("mixture_regression()", "coef.latents_growth_integrated()")
growth_likelihood <- c("mixture_regression()", "logLik.latents_growth_integrated()")
growth_errors <- c("mixture_regression()", "vcov.latents_growth_integrated()")
growth_data <- function(name) {
  utils::read.csv(reference_data(sprintf("data/beta-regression-%s.csv", name)))
}
growth_fit <- function(data, classes = 1L, ...) {
  mixture_regression(y ~ time, data, classes, family = "beta", id = "id",
                     class_level = "group", random = ~ 1, seed = 1L, n_starts = 8L,
                     tol = 1e-10, ...)
}
growth_fits <- local({
  made <- list()
  function(name) {
    if (is.null(made[[name]])) {
      made[[name]] <<- switch(name,
        g1 = growth_fit(growth_data("g1")),
        g2 = growth_fit(growth_data("g2"), 2L),
        g2e = growth_fit(growth_data("g2"), 2L, random_covariance = "equal"))
    }
    made[[name]]
  }
})
latentgold_cases <- c("g1", "g2e", "g2")

latentgold_growth <- reference_fixture("fixtures/beta-structures-latentgold.json")

# latents' value, with its delta-method error, for each row Latent GOLD
# printed in one case. A random intercept is Latent GOLD's continuous factor
# F0: with loading one, its standard deviation is the factor's `(chol)` and
# its variance the factor's; with the factor's variance fixed at one (g2) it
# is the loading of the class, whose sign Latent GOLD leaves free. With a
# random slope (g3) the factors F0 and F1 have the covariance matrix of the
# two random effects.
growth_latentgold_rows <- function(case, fit) {
  rows <- latentgold_growth$parameters
  rows <- rows[rows$case == case & !is.na(rows$se), ]
  theta <- coef(fit)
  n_classes <- fit$spec$n_classes
  pick <- function(theta, pattern, class) {
    found <- grep(pattern, names(theta), value = TRUE)
    theta[[if (length(found) == 1L) found else found[[class]]]]
  }
  intercept <- function(theta, class) {
    theta[[sprintf("coefficient.class_%d.(Intercept)", class)]]
  }
  ours_of <- if (n_classes == 1L) 1L else {
    theirs <- rows[rows$lhs == "y" & rows$term == "1", ]
    order(vapply(seq_len(n_classes), \(class) intercept(theta, class), numeric(1)))[
      rank(theirs$estimate[order(theirs$class)])]
  }
  # The Cholesky factor of the class's random-effect covariance.
  factor_of <- function(theta, class) {
    diagonal <- grep("^random\\.log_cholesky\\.", names(theta), value = TRUE)
    below <- grep("^random\\.cholesky\\.", names(theta), value = TRUE)
    if (length(below) == 0L) {
      return(matrix(exp(theta[[if (length(diagonal) == 1L) diagonal else diagonal[[class]]]])))
    }
    matrix(c(exp(theta[[diagonal[[1L]]]]), theta[[below[[1L]]]], 0,
             exp(theta[[diagonal[[2L]]]])), 2L)
  }
  factors <- c(F0 = 1L, F1 = 2L)
  value_of <- function(row) {
    class <- if (row$class > 0L) ours_of[[row$class]] else 1L
    if (identical(row$lhs, "Cluster(2)")) {
      logit <- \(theta, class) if (class == 1L) 0 else
        theta[[sprintf("membership.class_%d.(Intercept)", class)]]
      return(\(theta) logit(theta, ours_of[[2L]]) - logit(theta, ours_of[[1L]]))
    }
    if (identical(row$section, "regression")) {
      if (identical(row$term, "F0")) {
        return(\(theta) sign(row$estimate) * factor_of(theta, class)[1L, 1L])
      }
      term <- if (identical(row$term, "1")) "(Intercept)" else row$term
      return(\(theta) theta[[sprintf("coefficient.class_%d.%s", class, term)]])
    }
    if (identical(row$lhs, "y")) {
      return(\(theta) exp(-pick(theta, "^log_precision\\.", class)))
    }
    at <- c(factors[[row$lhs]], if (row$with %in% names(factors)) factors[[row$with]] else
      factors[[row$lhs]])
    if (identical(row$section, "variances")) {
      return(\(theta) factor_of(theta, class)[max(at), min(at)])
    }
    \(theta) tcrossprod(factor_of(theta, class))[at[[1L]], at[[2L]]]
  }
  covariance <- vcov(fit)[names(theta), names(theta)]
  values <- t(vapply(seq_len(nrow(rows)), function(at) {
    f <- value_of(rows[at, ])
    gradient <- vapply(names(theta), function(name) {
      (f(replace(theta, name, theta[[name]] + 1e-6)) -
         f(replace(theta, name, theta[[name]] - 1e-6))) / 2e-6
    }, numeric(1))
    c(f(theta), sqrt(drop(crossprod(gradient, covariance %*% gradient))))
  }, numeric(2)))
  data.frame(key = sprintf("%s %s <- %s %s class %d", rows$section, rows$lhs, rows$term,
                           rows$with, rows$class),
             estimate = values[, 1L], se = values[, 2L], theirs = rows$estimate,
             theirs_se = rows$se)
}

# ---- Latent GOLD's listing is the maximum on its fixed nodes ------------------

# The nodes and weights of the Gauss-Hermite rule for a standard normal
# variable: the nodes are the eigenvalues of the Jacobi matrix of the Hermite
# recurrence, each weight the reciprocal of the sum of the squared
# orthonormal Hermite polynomials below the rule's degree at its node.
gauss_hermite <- function(n) {
  jacobi <- matrix(0, n, n)
  above <- cbind(seq_len(n - 1L), seq_len(n - 1L) + 1L)
  jacobi[above] <- sqrt(seq_len(n - 1L))
  jacobi[above[, 2:1]] <- sqrt(seq_len(n - 1L))
  nodes <- sort(eigen(jacobi, symmetric = TRUE, only.values = TRUE)$values)
  # h_0 = 1, h_1 = x, h_(k+1) = (x h_k - sqrt(k) h_(k-1)) / sqrt(k + 1).
  squares <- Reduce(function(state, k) {
    following <- (nodes * state$current - sqrt(k) * state$before) / sqrt(k + 1)
    list(before = state$current, current = following, total = state$total + following^2)
  }, seq_len(n - 2L), list(before = rep(1, n), current = nodes, total = 1 + nodes^2))
  list(u = matrix(nodes, ncol = 1L), log_weight = -log(squares$total))
}
# The log likelihood of the model's definition summed on a rule's nodes, in
# Latent GOLD's coordinates: the logit of its second class (two classes), the
# intercepts, the slopes, the dispersions 1 / precision, and the standard
# deviation of the random intercept (one, or one per class).
fixed_rule_log_likelihood <- function(theta, data, n_classes, rule) {
  classes <- seq_len(n_classes)
  logit <- if (n_classes == 1L) 0 else c(0, theta[[1L]])
  rest <- if (n_classes == 1L) theta else theta[-1L]
  intercept <- rest[classes]
  slope <- rest[n_classes + classes]
  precision <- 1 / rest[2L * n_classes + classes]
  spread <- rep_len(abs(rest[-seq_len(3L * n_classes)]), n_classes)
  log_share <- logit - log(sum(exp(logit)))
  log_sum <- function(values) {
    top <- max(values)
    top + log(sum(exp(values - top)))
  }
  sum(vapply(split(data, data$id), function(rows) {
    log_sum(vapply(classes, function(k) {
      eta <- outer(intercept[[k]] + slope[[k]] * rows$time, spread[[k]] * rule$u[, 1L], `+`)
      mean <- stats::plogis(eta)
      density <- stats::dbeta(rows$y, mean * precision[[k]], (1 - mean) * precision[[k]],
                              log = TRUE)
      log_share[[k]] + log_sum(colSums(matrix(density, nrow(rows))) + rule$log_weight)
    }, numeric(1)))
  }, numeric(1)))
}
# Latent GOLD's printed estimates of a case in those coordinates.
latentgold_theta <- function(case) {
  rows <- latentgold_growth$parameters
  rows <- rows[rows$case == case & !is.na(rows$se), ]
  of <- function(keep) rows$estimate[keep][order(rows$class[keep])]
  loadings <- of(rows$section == "regression" & rows$term == "F0")
  c(of(rows$lhs == "Cluster(2)"),
    of(rows$section == "regression" & rows$lhs == "y" & rows$term == "1"),
    of(rows$section == "regression" & rows$lhs == "y" & rows$term == "time"),
    of(rows$section == "variances" & rows$lhs == "y"),
    if (length(loadings)) loadings else of(rows$section == "variances" & rows$lhs == "F0"))
}

test_that("Latent GOLD's listing is the maximum of the definition on 50 fixed nodes", {
  rule <- gauss_hermite(50L)
  expect_equal(sum(exp(rule$log_weight)), 1, tolerance = 1e-12)
  expect_equal(sum(exp(rule$log_weight) * rule$u[, 1L]^2), 1, tolerance = 1e-12)
  invisible(lapply(latentgold_cases, function(case) {
    data <- growth_data(if (identical(case, "g2e")) "g2" else case)
    n_classes <- if (identical(case, "g1")) 1L else 2L
    printed <- latentgold_growth$fit[latentgold_growth$fit$case == case, ]
    theirs <- latentgold_theta(case)
    # The dispersions are positive: their coordinates have a lower bound.
    dispersions <- (n_classes == 2L) + 2L * n_classes + seq_len(n_classes)
    optimum <- stats::nlminb(
      theirs, \(theta) -fixed_rule_log_likelihood(theta, data, n_classes, rule),
      lower = replace(rep(-Inf, length(theirs)), dispersions, 1e-6),
      control = list(rel.tol = 1e-13, x.tol = 1e-10, iter.max = 2000L, eval.max = 4000L))
    # Half a unit of the fourth printed decimal, plus 1e-6 of the value.
    expect_lt(abs(-optimum$objective - printed$log_likelihood),
              0.5e-4 + 1e-6 * abs(printed$log_likelihood), label = paste(case, "log likelihood"))
    expect_lt(max(abs(optimum$par - theirs)), 0.5e-4 + 1e-6 * max(abs(theirs)),
              label = paste(case, "estimates"))
    expect_identical(length(theirs), as.integer(printed$n_parameters))
  }))
})

# ---- latents beside Latent GOLD ----------------------------------------------

test_that("random effects of a beta outcome are beside Latent GOLD 6.1's continuous factors", {
  expect_true(all(latentgold_cases %in% latentgold_growth$fit$case))
  within <- function(values) 5e-4 + 1e-6 * max(abs(values))
  reason <- paste(
    "Latent GOLD sums the random intercept's integral on 50 fixed Gauss-Hermite nodes;",
    "latents places its nodes at each person's posterior mode. Latent GOLD's listing is",
    "the maximum of the definition on the fixed nodes (shown in this file, to half a unit",
    "of its fourth decimal), latents' the maximum of the integral (test-beta-growth.R: the",
    "definition on a fine grid, GLMMadaptive).")
  agrees_with <- "the definition summed on 50 fixed Gauss-Hermite nodes (this file)"
  # Where the two listings are within the tolerance declared before the run
  # the comparison is a reference; where the fixed rule's error shows beyond
  # it, a known difference. Which is which was read from the first run.
  beyond <- list(g1 = c("log likelihood", "estimates"), g2e = "log likelihood",
                 g2 = c("log likelihood", "estimates", "standard errors"))
  tolerance_of <- function(expected) {
    within(if (is.data.frame(expected)) expected[[setdiff(names(expected), "key")]] else expected)
  }
  compare <- function(case, what, actual, expected, covers, quantity, key = NULL) {
    if (what %in% beyond[[case]]) {
      return(expect_known_difference(actual, expected, reference = latentgold_growth,
                                     covers = covers, key = key, quantity = quantity,
                                     tolerance = tolerance_of(expected),
                                     reason = reason, agrees_with = agrees_with))
    }
    expect_reference(actual, expected, reference = latentgold_growth, covers = covers,
                     key = key, quantity = quantity,
                     tolerance = tolerance_of(expected))
  }
  invisible(lapply(latentgold_cases, function(case) {
    fit <- growth_fits(case)
    printed <- latentgold_growth$fit[latentgold_growth$fit$case == case, ]
    expect_reference(as.integer(attr(logLik(fit), "df")), as.integer(printed$n_parameters),
                     reference = latentgold_growth, covers = growth_likelihood, tolerance = 0,
                     quantity = sprintf("%s: number of parameters", case))
    compare(case, "log likelihood", fit$log_likelihood, printed$log_likelihood,
            growth_likelihood, sprintf("%s: log likelihood", case))
    beside <- growth_latentgold_rows(case, fit)
    compare(case, "estimates", beside[c("key", "estimate")],
            data.frame(key = beside$key, estimate = beside$theirs), growth_covers,
            sprintf("%s: class logit, coefficients, dispersions and random-effect spread", case),
            key = "key")
    compare(case, "standard errors", beside[c("key", "se")],
            data.frame(key = beside$key, se = beside$theirs_se), growth_errors,
            sprintf("%s: standard errors", case), key = "key")
  }))
})
