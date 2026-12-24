# The Gauss-Hermite results that are frozen (test-gauss-hermite-frozen.R):
# the product rule, an adaptive integral and four growth mixtures whose random
# effects are integrated by adaptive Gauss-Hermite quadrature, at the default
# and at stated numbers of points, in one to three dimensions. The stored
# values (fixtures/gauss-hermite-frozen.rds) were computed by this function
# from the package at 47992a42 (version 1.8.5), before the Monte Carlo rule
# became a value of `integration_points`:
#   R CMD INSTALL . && Rscript -e 'library(latents);
#     source("tests/testthat/helper-gauss-hermite-frozen.R");
#     saveRDS(gauss_hermite_frozen_values(), "tests/testthat/fixtures/gauss-hermite-frozen.rds")'

gauss_hermite_frozen_data <- function(family, n, seed) {
  set.seed(seed)
  times <- 0:3
  class <- sample(1:2, n, TRUE)
  x <- stats::rnorm(n)
  intercept <- stats::rnorm(n, 0, 0.8)
  slope <- stats::rnorm(n, 0, 0.3)
  out <- data.frame(id = rep(seq_len(n), each = length(times)), time = rep(times, n),
                    x = rep(x, each = length(times)))
  eta <- c(-1, 1)[class][out$id] + c(0.6, -0.4)[class][out$id] * out$time + 0.3 * out$x +
    intercept[out$id] + slope[out$id] * out$time
  out$y <- switch(family,
    binomial = stats::rbinom(nrow(out), 1L, stats::plogis(eta)),
    poisson = stats::rpois(nrow(out), exp(eta)),
    ordinal = findInterval(eta + stats::rlogis(nrow(out)), c(-1, 0.5, 2)))
  out
}

gauss_hermite_frozen_values <- function() {
  fit <- function(family, n, seed, n_classes, random, ...) {
    found <- mixture_regression(
      y ~ time + x, data = gauss_hermite_frozen_data(family, n, seed),
      n_classes = n_classes, family = family, id = "id", class_level = "group",
      common = ~ x, random = random, n_starts = 2, seed = 1, vcov_type = "none", ...)
    list(log_likelihood = found$log_likelihood,
         # membership_separation is a flag (added after the values were
         # stored), not an estimate.
         estimates = unlist(found$params[setdiff(names(found$params),
                                                 "membership_separation")],
                            use.names = FALSE),
         quadrature_change = found$quadrature_change,
         posterior = found$evaluation$posterior,
         integration_points = found$spec$integration_points,
         rule = found$spec$rule)
  }
  logistic <- function(u) {
    e <- 0.5 + 2 * u[[1]] - u[[2]]
    matrix(3 * e - 4 * log1p(exp(e)), nrow(e))
  }
  logistic_derivatives <- function(u) {
    e <- 0.5 + 2 * u[, 1] - u[, 2]
    p <- stats::plogis(e)
    a <- c(2, -1)
    list(value = 3 * e - 4 * log1p(exp(e)),
         gradient = outer(3 - 4 * p, a),
         information = (4 * p * (1 - p)) %o% as.vector(tcrossprod(a)) +
           matrix(as.vector(diag(2)) * 0, length(e), 4L, byrow = TRUE))
  }
  list(
    platform = list(platform = R.version$platform, r = R.version.string,
                    blas = tryCatch(extSoftVersion()[["BLAS"]], error = function(e) "")),
    rules = list(one = latents:::.agh_rule(15L, 1L), two = latents:::.agh_rule(11L, 2L),
                 three = latents:::.agh_rule(7L, 3L),
                 pruned = latents:::.agh_rule(15L, 2L, prune = 1e-12)),
    integral = latents:::.agh_integrate(logistic, logistic_derivatives, 2L,
                                        latents:::.agh_rule(9L, 2L))$log_likelihood,
    binomial_intercept = fit("binomial", 150L, 3L, 2L, "intercept"),
    poisson_slope = fit("poisson", 120L, 4L, 2L, ~ time),
    ordinal_intercept_7 = fit("ordinal", 150L, 5L, 2L, "intercept", integration_points = 7),
    binomial_quadratic_5 = fit("binomial", 120L, 6L, 1L, ~ time + I(time^2),
                               integration_points = 5))
}
