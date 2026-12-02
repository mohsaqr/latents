# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# mixture_regression(random =, variance = "occasion" | "occasion_by_class"):
# a residual variance per occasion (a distinct value of the time column),
# shared by the classes or not. With one class the model is a linear mixed
# model with heteroscedastic residuals, nlme::lme(weights = varIdent(form =
# ~ 1 | occasion), method = "ML"), here on unbalanced data (persons missing
# occasions). With two classes the log likelihood is written out densely
# below: each person's marginal covariance Z G Z' + diag(sigma^2 at their
# occasions). The Mplus comparisons are in equivalence/test-mplus-ug-growth.R.

occasion_reference_data <- function(n = 150L, seed = 11L, drop = 0.15) {
  old <- if (exists(".Random.seed", globalenv())) get(".Random.seed", globalenv())
  on.exit(if (is.null(old)) rm(".Random.seed", envir = globalenv()) else
    assign(".Random.seed", old, globalenv()), add = TRUE)
  set.seed(seed)
  times <- c(0, 1, 2, 4)
  class <- sample(1:2, n, TRUE, prob = c(0.55, 0.45))
  out <- data.frame(id = rep(seq_len(n), each = length(times)),
                    time = rep(times, n), x = rep(stats::rnorm(n), each = length(times)))
  intercept <- stats::rnorm(n, 0, 0.9)
  slope <- stats::rnorm(n, 0, 0.3)
  sds <- c(0.4, 0.7, 1.0, 0.6)
  out$y <- c(1, 4)[class[out$id]] + c(0.6, -0.2)[class[out$id]] * out$time +
    0.4 * out$x + intercept[out$id] + slope[out$id] * out$time +
    stats::rnorm(nrow(out), 0, sds[match(out$time, times)])
  out[stats::runif(nrow(out)) > drop, ]
}

occasion_data <- occasion_reference_data()

test_that("one class: log likelihood, fixed effects and variances equal nlme::lme(varIdent)", {
  skip_without_reference("nlme")
  fit <- mixture_regression(y ~ time + x, occasion_data, n_classes = 1, id = "id",
                            class_level = "group", random = ~ 1 + time,
                            variance = "occasion")
  data <- transform(occasion_data, occasion = factor(time))
  reference <- nlme::lme(y ~ time + x, random = ~ 1 + time | id, data = data,
                         weights = nlme::varIdent(form = ~ 1 | occasion), method = "ML",
                         control = nlme::lmeControl(msMaxIter = 500, tolerance = 1e-10,
                                                    msTol = 1e-12, niterEM = 100))
  expect_reference(as.numeric(logLik(fit)), as.numeric(stats::logLik(reference)),
                   reference = "nlme",
                   covers = c("mixture_regression()", "logLik.latents_growth_mixture()"),
                   quantity = "log likelihood, one class, variance by occasion",
                   tolerance = 1e-8, measure = "relative")
  expect_reference(fit$n_parameters, attr(stats::logLik(reference), "df"), reference = "nlme",
                   covers = c("mixture_regression()", "logLik.latents_growth_mixture()"),
                   quantity = "free parameters, one class, variance by occasion", tolerance = 0)
  # Both optimisers stop on their own criteria: 1e-5 relative for the fixed
  # effects, and 1e-4 for the variance components, whose likelihood is flat
  # to second order (as in test-accessors-growth.R; the variance of the last
  # occasion, standard error 0.34, differed by 1.3e-5 at 1e-5).
  coefficients <- get_results(fit, "coefficients")
  expect_reference(stats::setNames(coefficients$estimate, coefficients$term),
                   nlme::fixef(reference), reference = "nlme",
                   covers = c("mixture_regression()", "get_results.latents_growth_mixture()"),
                   quantity = "fixed effects, one class, variance by occasion",
                   tolerance = 1e-5, measure = "relative")
  ratios <- stats::coef(reference$modelStruct$varStruct, unconstrained = FALSE, allCoef = TRUE)
  expect_reference(subset(get_results(fit, "residual_variances"), select = c(time, estimate)),
                   data.frame(time = c(0, 1, 2, 4),
                              estimate = unname((reference$sigma * ratios[c("0", "1", "2", "4")])^2)),
                   reference = "nlme",
                   covers = c("mixture_regression()", "get_results.latents_growth_mixture()"),
                   quantity = "residual variance by occasion, one class",
                   tolerance = 1e-4, measure = "relative", key = "time")
  covariance <- as.matrix(nlme::getVarCov(reference))
  expect_reference(subset(get_results(fit, "random"), parameter == "variance",
                          select = c(term, estimate)),
                   data.frame(term = c("(Intercept)", "time"), estimate = diag(covariance)),
                   reference = "nlme",
                   covers = c("mixture_regression()", "get_results.latents_growth_mixture()"),
                   quantity = "random-effect variances, one class, variance by occasion",
                   tolerance = 1e-4, measure = "relative", key = "term")
})

# The two-class log likelihood written out from the definition: for each
# person, log sum_k pi_k N(y; X beta_k, Z G Z' + diag(sigma^2_{t, k})).
occasion_dense_log_likelihood <- function(fit, data) {
  params <- fit$params
  levels <- sort(unique(data$time))
  persons <- split(data, data$id)
  sum(vapply(persons, function(rows) {
    logits <- drop(c(1, rows$x[1L]) %*% params$gamma)
    log_prior <- logits - max(logits) - log(sum(exp(logits - max(logits))))
    x <- cbind(1, rows$time)
    z <- cbind(1, rows$time)
    densities <- vapply(seq_len(fit$spec$n_classes), function(k) {
      residual <- params$occasion_variance[match(rows$time, levels), k]
      v <- z %*% params$random_covariance[[1L]] %*% t(z) + diag(residual, nrow(rows))
      mu <- x %*% params$beta[, k] + rows$x * params$common[["x"]]
      upper <- chol(v)
      r <- backsolve(upper, rows$y - mu, transpose = TRUE)
      -0.5 * (nrow(rows) * log(2 * pi) + 2 * sum(log(diag(upper))) + sum(r^2))
    }, numeric(1))
    top <- max(densities + log_prior)
    top + log(sum(exp(densities + log_prior - top)))
  }, numeric(1)))
}

test_that("two classes: the log likelihood equals the dense marginal likelihood", {
  fits <- lapply(c("occasion", "occasion_by_class"), function(variance) {
    mixture_regression(y ~ time + x, occasion_data, n_classes = 2, id = "id",
                       class_level = "group", common = ~ x, membership = ~ x,
                       random = ~ 1 + time, random_covariance = "equal",
                       variance = variance, n_starts = 3, seed = 1, vcov_type = "none")
  })
  invisible(lapply(fits, function(fit) {
    expect_reference(fit$log_likelihood, occasion_dense_log_likelihood(fit, occasion_data),
                     reference = "independent: dense marginal likelihood with occasion variances",
                     covers = c("mixture_regression()", "logLik.latents_growth_mixture()"),
                     quantity = sprintf("log likelihood, two classes, variance = %s",
                                        fit$spec$variance),
                     tolerance = 1e-10, measure = "relative")
  }))
})
