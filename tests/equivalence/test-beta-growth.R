# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# Random effects of a beta outcome: mixture_regression(family = "beta",
# random = ), a growth mixture model of proportions whose random effects are
# integrated by adaptive Gauss-Hermite quadrature (R/growth-integrated.R;
# ledger row GRO-21). Data (data/beta-regression-<name>.csv, written by the
# kit equivalence/beta-regression, make-kit-2.R):
#   g1  simulated: y ~ time, 200 persons with 6 occasions, a random intercept
#   g2  simulated: 300 persons with 6 occasions, two classes, a random
#       intercept with its variance by class (g2e: one shared variance)
#   g3  simulated: 250 persons with 6 occasions, a random intercept and a
#       random slope, correlated
# References:
#   the definition    each person's density integrated over the random effects
#                     on a fixed grid (the trapezoid rule on [-8, 8] in steps
#                     of 0.02 for one effect; on [-7, 7]^2 in steps of 0.05
#                     for two), in base R with dbeta(): g1, g2, g2e, g3 at
#                     latents' estimates, and g1 maximised over its four
#                     parameters by nlminb().
#   GLMMadaptive      mixed_model(family = beta.fam(), nAGQ = 15) on g1 and
#                     g3 (one class): adaptive Gauss-Hermite quadrature.
#   glmmTMB           glmmTMB(family = beta_family()) on g1 and g3 (one
#                     class): a Laplace approximation, so its log likelihood
#                     is another function's and is a declared known
#                     difference; its estimates are compared.
#   Latent GOLD 6.1   in test-beta-growth-latentgold.R.
#   recovery          g2's design, 30 seeds.
# Tolerances (the kit's README.md, fixed before the comparisons were run):
# the definition 1e-5 on the log likelihood with one random effect and 1e-4
# with two, nlminb()'s estimates 1e-3 (scaled). GLMMadaptive 1e-3 on the log
# likelihood and 1e-3 (scaled) on the estimates. glmmTMB's estimates 1e-2
# (scaled); its log likelihood is declared a known difference, recorded
# where it is more than 0.1 from latents'. Recovery: four Monte Carlo
# standard errors.

growth_covers <- c("mixture_regression()", "coef.latents_growth_integrated()")
growth_likelihood <- c("mixture_regression()", "logLik.latents_growth_integrated()")
growth_errors <- c("mixture_regression()", "vcov.latents_growth_integrated()")
growth_data <- function(name) {
  utils::read.csv(reference_data(sprintf("data/beta-regression-%s.csv", name)))
}
growth_fit <- function(data, classes = 1L, random = ~ 1, ...) {
  mixture_regression(y ~ time, data, classes, family = "beta", id = "id",
                     class_level = "group", random = random, seed = 1L, n_starts = 8L,
                     tol = 1e-10, ...)
}
# The fits are used by several blocks.
growth_fits <- local({
  made <- list()
  function(name) {
    if (is.null(made[[name]])) {
      made[[name]] <<- switch(name,
        g1 = growth_fit(growth_data("g1")),
        g2 = growth_fit(growth_data("g2"), 2L),
        g2e = growth_fit(growth_data("g2"), 2L, random_covariance = "equal"),
        g3 = growth_fit(growth_data("g3"), random = ~ time))
    }
    made[[name]]
  }
})
# The estimates of a fit by class: intercept, slope, precision, the Cholesky
# factor of the random-effect covariance, and the class shares.
growth_parts <- function(fit) {
  theta <- coef(fit)
  classes <- seq_len(fit$spec$n_classes)
  pick <- function(pattern) unname(theta[grepl(pattern, names(theta))])
  factors <- lapply(fit$params$random_factor, unname)
  logits <- c(0, pick("^membership\\."))
  list(intercept = pick("^coefficient\\.class_[0-9]+\\.\\(Intercept\\)$"),
       slope = pick("^coefficient\\.class_[0-9]+\\.time$"),
       precision = exp(pick("^log_precision\\.")),
       factor = if (length(factors) == 1L) rep(factors, length(classes)) else factors,
       share = exp(logits) / sum(exp(logits)))
}

# ---- The definition ----------------------------------------------------------

# log of sum_k share_k * integral over u of prod_j dbeta(y_ij; mu, phi_k) N(u; 0, I),
# with logit(mu) = a_k + b_k time + (L_k u)' (1, time), on a fixed grid of u.
definition_grid <- function(n_random) {
  if (n_random == 1L) {
    u <- seq(-8, 8, by = 0.02)
    return(list(u = matrix(u, ncol = 1L), log_weight = log(0.02) + stats::dnorm(u, log = TRUE)))
  }
  axis <- seq(-7, 7, by = 0.05)
  u <- as.matrix(expand.grid(axis, axis))
  list(u = unname(u), log_weight = 2 * log(0.05) + stats::dnorm(u[, 1L], log = TRUE) +
         stats::dnorm(u[, 2L], log = TRUE))
}
definition_growth <- function(data, parts) {
  n_random <- nrow(parts$factor[[1L]])
  grid <- definition_grid(n_random)
  log_sum <- function(values) {
    top <- max(values)
    top + log(sum(exp(values - top)))
  }
  sum(vapply(split(data, data$id), function(rows) {
    design <- cbind(1, rows$time)[, seq_len(n_random), drop = FALSE]
    log_sum(vapply(seq_along(parts$share), function(k) {
      effects <- grid$u %*% t(parts$factor[[k]])
      eta <- parts$intercept[[k]] + parts$slope[[k]] * rows$time + design %*% t(effects)
      mean <- stats::plogis(eta)
      density <- stats::dbeta(rows$y, mean * parts$precision[[k]],
                              (1 - mean) * parts$precision[[k]], log = TRUE)
      log(parts$share[[k]]) + log_sum(colSums(matrix(density, nrow(rows))) + grid$log_weight)
    }, numeric(1)))
  }, numeric(1)))
}
definition_name <- "independent: the definition integrated on a fixed grid (dbeta, trapezoid rule)"

test_that("the adaptive log likelihood is the integral of the definition", {
  invisible(lapply(c("g1", "g2", "g2e", "g3"), function(name) {
    fit <- growth_fits(name)
    data <- growth_data(if (identical(name, "g2e")) "g2" else name)
    expect_reference(fit$log_likelihood, definition_growth(data, growth_parts(fit)),
                     reference = definition_name, covers = growth_likelihood,
                     tolerance = if (identical(name, "g3")) 1e-4 else 1e-5,
                     quantity = sprintf("%s: log likelihood at latents' estimates", name))
  }))
})

test_that("a random-intercept beta regression is the maximum of the definition", {
  data <- growth_data("g1")
  fit <- growth_fits("g1")
  objective <- function(theta) {
    -definition_growth(data, list(intercept = theta[[1L]], slope = theta[[2L]],
                                  precision = exp(theta[[3L]]),
                                  factor = list(matrix(exp(theta[[4L]]))), share = 1))
  }
  # From the values that drew g1: -0.5, 0.3, a precision of 15, a standard
  # deviation of 0.7.
  optimum <- stats::nlminb(c(-0.5, 0.3, log(15), log(0.7)), objective,
                           control = list(rel.tol = 1e-12, x.tol = 1e-10))
  expect_reference(fit$log_likelihood, -optimum$objective, reference = definition_name,
                   covers = growth_likelihood, tolerance = 1e-5,
                   quantity = "g1: log likelihood, the definition maximised by nlminb()")
  expect_reference(unname(coef(fit)), optimum$par, reference = definition_name,
                   covers = growth_covers, tolerance = 1e-3, measure = "scaled",
                   quantity = "g1: coefficients, log precision and log standard deviation")
  errors <- sqrt(diag(solve(stats::optimHess(optimum$par, objective))))
  expect_reference(unname(sqrt(diag(vcov(fit)))), errors, reference = definition_name,
                   covers = growth_errors, tolerance = 1e-2, measure = "scaled",
                   quantity = "g1: standard errors, optimHess() of the definition",
                   note = "optimHess() differences a function integrated on a grid: two digits.")
})

# ---- GLMMadaptive and glmmTMB ------------------------------------------------

# latents' one-class estimates on the scale of both packages: coefficients,
# precision, random-effect standard deviations and their correlation.
one_class <- function(fit) {
  parts <- growth_parts(fit)
  covariance <- tcrossprod(parts$factor[[1L]])
  spread <- sqrt(diag(covariance))
  c(intercept = parts$intercept, slope = parts$slope, precision = parts$precision,
    sd = spread, if (length(spread) == 2L) c(correlation = covariance[2L, 1L] / prod(spread)))
}

test_that("one class is GLMMadaptive's beta mixed model", {
  skip_without_reference("GLMMadaptive")
  invisible(lapply(c("g1", "g3"), function(name) {
    data <- growth_data(name)
    fit <- growth_fits(name)
    slope <- identical(name, "g3")
    reference <- GLMMadaptive::mixed_model(
      y ~ time, random = if (slope) ~ time | id else ~ 1 | id, data = data,
      family = GLMMadaptive::beta.fam(), nAGQ = if (slope) 11L else 15L)
    covariance <- reference$D
    spread <- sqrt(diag(covariance))
    theirs <- c(GLMMadaptive::fixef(reference), exp(reference$phis), spread,
                if (slope) covariance[2L, 1L] / prod(spread))
    expect_reference(fit$log_likelihood, as.numeric(stats::logLik(reference)),
                     reference = "GLMMadaptive", covers = growth_likelihood, tolerance = 1e-3,
                     quantity = sprintf("%s, one class: log likelihood", name))
    expect_reference(unname(one_class(fit)), unname(theirs), reference = "GLMMadaptive",
                     covers = growth_covers, tolerance = 1e-3, measure = "scaled",
                     quantity = sprintf(
                       "%s, one class: coefficients, precision and random-effect spread", name))
  }))
})

test_that("one class has glmmTMB's estimates, whose likelihood is Laplace's", {
  skip_without_reference("glmmTMB")
  invisible(lapply(c("g1", "g3"), function(name) {
    data <- growth_data(name)
    fit <- growth_fits(name)
    slope <- identical(name, "g3")
    reference <- glmmTMB::glmmTMB(if (slope) y ~ time + (time | id) else y ~ time + (1 | id),
                                  data = data, family = glmmTMB::beta_family())
    covariance <- glmmTMB::VarCorr(reference)$cond$id
    spread <- unname(attr(covariance, "stddev"))
    theirs <- c(unname(glmmTMB::fixef(reference)$cond), glmmTMB::sigma(reference), spread,
                if (slope) attr(covariance, "correlation")[2L, 1L])
    expect_reference(unname(one_class(fit)), theirs, reference = "glmmTMB",
                     covers = growth_covers, tolerance = 1e-2, measure = "scaled",
                     quantity = sprintf(
                       "%s, one class: coefficients, precision and random-effect spread", name))
    expect_known_difference(
      fit$log_likelihood, as.numeric(stats::logLik(reference)), reference = "glmmTMB",
      covers = growth_likelihood, tolerance = 0.1,
      quantity = sprintf("%s, one class: log likelihood", name),
      reason = paste("glmmTMB's log likelihood is the Laplace approximation of the integral",
                     "over the random effects; latents' is the integral itself, by adaptive",
                     "quadrature, which the definition integrated on a fixed grid confirms."),
      agrees_with = "the definition integrated on a fixed grid (this file)")
  }))
})

# ---- Recovery ----------------------------------------------------------------

test_that("two classes with random intercepts recover the values that generated the data", {
  truth <- c(intercept1 = -1, intercept2 = 0.8, slope1 = 0.4, slope2 = -0.3,
             precision1 = 20, precision2 = 10, sd1 = 0.5, sd2 = 0.8)
  seeds <- 900L + seq_len(30L)
  estimates <- t(vapply(seeds, function(seed) {
    set.seed(seed)
    persons <- 300L
    id <- rep(seq_len(persons), each = 6L)
    time <- rep(0:5, persons)
    class <- stats::rbinom(persons, 1L, 0.4) + 1L
    intercept <- stats::rnorm(persons, 0, c(0.5, 0.8)[class])
    row_class <- class[id]
    mean <- stats::plogis(c(-1, 0.8)[row_class] + c(0.4, -0.3)[row_class] * time +
                            intercept[id])
    precision <- c(20, 10)[row_class]
    data <- data.frame(id = id, time = time,
                       y = stats::rbeta(length(mean), mean * precision, (1 - mean) * precision))
    parts <- growth_parts(mixture_regression(
      y ~ time, data, 2L, family = "beta", id = "id", class_level = "group", random = ~ 1,
      seed = 1L, n_starts = 4L, vcov_type = "none"))
    order <- order(parts$intercept)
    c(parts$intercept[order], parts$slope[order], parts$precision[order],
      vapply(parts$factor[order], function(factor) factor[1L, 1L], numeric(1)))
  }, numeric(length(truth))))
  monte_carlo_error <- apply(estimates, 2L, stats::sd) / sqrt(length(seeds))
  invisible(lapply(seq_along(truth), function(at) {
    expect_reference(mean(estimates[, at]), truth[[at]],
                     reference = "independent: recovery of the parameters of a beta growth mixture drawn in base R",
                     covers = growth_covers, tolerance = 4 * monte_carlo_error[[at]],
                     quantity = sprintf("300 persons, 6 occasions, mean of the estimates over 30 seeds: %s",
                                        names(truth)[[at]]),
                     note = paste("Four Monte Carlo standard errors of the mean of the",
                                  "estimates; fixed before the run."))
  }))
})
