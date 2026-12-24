testthat::local_edition(3)

# Growth mixtures of a transformed outcome, mixture_regression(random =,
# link = "beta" | "splines"), against lcmm::lcmm(link = "beta" | "splines"),
# and lcmm's "thresholds" link against family = "ordinal", link = "probit".
#
#   lcmm::lcmm()  the latent process mixed model (Proust-Lima, Philipps &
#                 Liquet 2017), maximized by its Marquardt algorithm
#
# lcmm fixes the first class's intercept at 0 and the residual standard
# deviation at 1 and gives the transformation a location and a scale; latents
# gives every class an intercept and the model a residual variance, and the
# transformation runs from 0 to 1. The maxima of the two likelihoods are the
# same; latents' estimates are carried to lcmm's metric with d = 1 / sigma
# (the scale) and c = -d * (class 1's intercept): intercepts c + d * b0,
# slopes d * b, random-effect covariance d^2 * G. Kit: equivalence/growth-link.

fit_covers <- c("mixture_regression()", "logLik.latents_growth_mixture()")
estimate_covers <- c("mixture_regression()", "coef.latents_growth_mixture()")
error_covers <- c("mixture_regression()", "vcov.latents_growth_mixture()")
table_covers <- c("mixture_regression()", "get_results.latents_growth_mixture()")

link_fit <- function(formula, data, n_classes, random, link, id = "id", ...) {
  mixture_regression(formula, data, n_classes = n_classes, id = id,
                     class_level = "group", random = random, variance = "equal",
                     random_covariance = "equal", n_starts = 4, seed = 1, tol = 1e-10,
                     link = link, ...)
}

# lcmm reads its own call by name (gridsearch, predictlink): it is called as
# `lcmm()`.
lcmm_fit <- function(...) {
  lcmm <- lcmm::lcmm
  tight <- list(convB = 1e-8, convL = 1e-8, convG = 1e-8, maxiter = 500, verbose = FALSE)
  do.call(lcmm, c(list(...), tight))
}
# lcmm's search over random starts (lcmm::gridsearch), which reads the model
# as an unevaluated call to `lcmm()` and its one-class fit as `minit`.
lcmm_search <- function(one, ..., seed = 2) {
  lcmm <- lcmm::lcmm
  tight <- list(convB = 1e-8, convL = 1e-8, convG = 1e-8, maxiter = 500, verbose = FALSE)
  model <- as.call(c(list(quote(lcmm)), list(...), tight))
  withr::with_seed(seed, eval(bquote(lcmm::gridsearch(.(model), rep = 20, maxiter = 30,
                                                      minit = one))))
}
lcmm_errors <- function(model) {
  # lcmm stores the upper triangle of the covariance of its estimates.
  n <- length(model$best)
  covariance <- matrix(0, n, n)
  covariance[upper.tri(covariance, diag = TRUE)] <- model$V
  sqrt(diag(covariance))
}

# latents' estimates in lcmm's order and metric, for the model `y ~ time`
# with class-specific intercepts and slopes and one random-effect covariance:
# membership logits against lcmm's last class, the intercepts of classes 2..K,
# the slopes, then the covariance by rows of its lower triangle (lcmm's
# `best`) or its Cholesky factor (what lcmm's standard errors are of).
# `classes` gives, for each of lcmm's classes, latents' class.
to_lcmm <- function(theta, fit, classes, cholesky = FALSE) {
  params <- latents:::.growth_unpack(fit$spec, theta, fit$params)
  k <- length(classes)
  scale <- 1 / sqrt(params$sigma2[[1L]])
  covariance <- params$random_covariance[[1L]] * scale^2
  random <- if (cholesky) t(chol(covariance)) else covariance
  c(if (k > 1L) params$gamma[1L, classes[-k]] - params$gamma[1L, classes[[k]]],
    if (k > 1L) (params$beta[1L, classes[-1L]] - params$beta[1L, classes[[1L]]]) * scale,
    as.vector(t(params$beta[-1L, classes, drop = FALSE])) * scale,
    t(random)[upper.tri(random, diag = TRUE)])
}

# latents' estimates as lcmm's whole vector (`B`, `best`), its classes in
# latents' order: to_lcmm(), then the transformation. lcmm's is
# (h(y) - c) / d with h latents' (from 0 to 1), c class 1's intercept and
# d = sigma: for the splines a location -c / d and the square roots of the
# weights over d (lcmm squares them); for the beta link the logit of the mean
# a / (a + b) of the beta distribution, minus the log of a + b (the logit of
# its variance over mean * (1 - mean)), c and d.
lcmm_start <- function(fit) {
  theta <- coef(fit)
  params <- latents:::.growth_unpack(fit$spec, theta, fit$params)
  location <- params$beta[1L, 1L]
  scale <- sqrt(params$sigma2[[1L]])
  eta <- unname(fit$link$eta)
  link <- if (identical(fit$link$type, "beta")) {
    shapes <- exp(eta)
    c(stats::qlogis(shapes[[1L]] / sum(shapes)), -log(sum(shapes)), location, scale)
  } else {
    c(-location / scale, sqrt(latents:::.glink_weights(eta) / scale))
  }
  unname(c(to_lcmm(theta, fit, seq_len(fit$spec$n_classes)), link))
}

# lcmm's classes in latents' numbering, by the posterior probabilities.
match_classes <- function(fit, model) {
  k <- fit$spec$n_classes
  if (k == 1L) return(1L)
  ours <- fit$expectation$posterior
  theirs <- as.matrix(model$pprob[match(fit$spec$group_levels, model$pprob[[1L]]),
                                  -(1:2), drop = FALSE])
  apply(stats::cor(theirs, ours), 1L, which.max)
}

# A transformation is identified up to its location and scale (lcmm's has
# both free, latents' spline runs from 0 to 1 over the outcomes and its beta
# over the widened range): both are compared running from 0 at the smallest
# outcome to 1 at the largest.
unit_range <- function(value) {
  (value - value[[1L]]) / (value[[length(value)]] - value[[1L]])
}
lcmm_transformation <- function(model, outcome) {
  predicted <- lcmm::predictlink(model, ndraws = 0, Yvalues = outcome)$pred
  unit_range(predicted[[2L]])
}

compare_lcmm <- function(fit, model, label, n_estimates = NULL) {
  classes <- match_classes(fit, model)
  expect_identical(sort(unname(classes)), seq_len(fit$spec$n_classes))
  expect_reference(as.numeric(logLik(fit)), model$loglik, reference = "lcmm",
                   covers = fit_covers, tolerance = 1e-4,
                   quantity = sprintf("maximized log likelihood, %s", label))
  expect_reference(attr(logLik(fit), "df"), length(model$best), reference = "lcmm",
                   covers = fit_covers, tolerance = 0,
                   quantity = sprintf("number of free parameters, %s", label))
  theta <- coef(fit)
  ours <- to_lcmm(theta, fit, classes)
  n <- length(ours)
  key <- names(model$best)[seq_len(n)]
  expect_reference(ours, unname(model$best[seq_len(n)]), reference = "lcmm",
                   covers = estimate_covers, tolerance = 2e-3, measure = "scaled", key = key,
                   quantity = sprintf("estimates in lcmm's parametrization, %s", label))
  jacobian <- numDeriv::jacobian(to_lcmm, theta, fit = fit, classes = classes,
                                 cholesky = TRUE)
  errors <- sqrt(diag(jacobian %*% vcov(fit) %*% t(jacobian)))
  expect_reference(errors, lcmm_errors(model)[seq_len(n)], reference = "lcmm",
                   covers = error_covers, tolerance = 2e-2, measure = "relative", key = key,
                   quantity = sprintf("standard errors in lcmm's parametrization, %s",
                                      label))
  table <- as.data.frame(get_results(fit, "link"))
  expect_reference(unit_range(table$estimate), lcmm_transformation(model, table$outcome),
                   reference = "lcmm", covers = table_covers, tolerance = 2e-3,
                   key = sprintf("outcome %s", format(table$outcome)),
                   quantity = sprintf("estimated transformation of the outcome, %s", label))
  if (fit$spec$n_classes > 1L) {
    theirs <- as.matrix(model$pprob[match(fit$spec$group_levels, model$pprob[[1L]]),
                                    -(1:2), drop = FALSE])
    expect_reference(as.vector(fit$expectation$posterior[, classes]), as.vector(theirs),
                     reference = "lcmm", covers = "mixture_regression()", tolerance = 2e-3,
                     quantity = sprintf("posterior class probabilities, %s", label))
  }
}

# A curvilinear score with a ceiling: two classes of linear latent
# trajectories with a random intercept and slope behind a concave
# transformation, rounded to whole scores from 0 to 30.
ceiling_data <- function(n = 250L, seed = 20261220L) {
  withr::with_seed(seed, {
    times <- 0:4
    class <- sample(1:2, n, TRUE, prob = c(0.6, 0.4))
    out <- data.frame(id = rep(seq_len(n), each = length(times)), time = rep(times, n))
    out$class <- class[out$id]
    latent <- c(2.4, 0.6)[out$class] + c(-0.1, 0.45)[out$class] * out$time +
      stats::rnorm(n, 0, 0.6)[out$id] + stats::rnorm(n, 0, 0.12)[out$id] * out$time +
      stats::rnorm(nrow(out), 0, 0.45)
    out$y <- round(30 * stats::pbeta(stats::plogis(latent - 1.2), 2.2, 0.7))
    out[stats::runif(nrow(out)) > 0.1, ]
  })
}

test_that("one class with a spline or a beta transformation is lcmm's (data_lcmm)", {
  skip_without_reference("lcmm")
  skip_without_reference("numDeriv")
  data <- lcmm::data_lcmm
  invisible(lapply(c("5-equi-splines", "4-quant-splines", "beta"), function(link) {
    fit <- link_fit(Ydep2 ~ Time, data, 1, ~ Time, link, id = "ID")
    model <- lcmm_fit(Ydep2 ~ Time, random = ~ Time, subject = "ID", data = data,
                      link = link)
    compare_lcmm(fit, model, sprintf("lcmm::data_lcmm Ydep2, one class, %s", link))
  }))
})

test_that("two classes with a spline transformation are lcmm's (data_lcmm)", {
  skip_without_reference("lcmm")
  skip_without_reference("numDeriv")
  data <- lcmm::data_lcmm
  fit <- link_fit(Ydep2 ~ Time, data, 2, ~ Time, "5-equi-splines", id = "ID")
  one <- lcmm_fit(Ydep2 ~ Time, random = ~ Time, subject = "ID", data = data,
                  link = "5-equi-splines")
  model <- lcmm_fit(Ydep2 ~ Time, mixture = ~ Time, random = ~ Time, subject = "ID",
                    ng = 2, data = data, link = "5-equi-splines", B = one)
  compare_lcmm(fit, model, "lcmm::data_lcmm Ydep2, two classes, 5-equi-splines")
})

test_that("the MMSE of the paquid cohort with a transformation is lcmm's", {
  skip_without_reference("lcmm")
  skip_without_reference("numDeriv")
  data <- lcmm::paquid
  data <- data[!is.na(data$MMSE), ]
  data$time <- (data$age - 65) / 10
  invisible(lapply(c("5-quant-splines", "beta"), function(link) {
    fit <- link_fit(MMSE ~ time, data, 1, ~ time, link, id = "ID")
    model <- lcmm_fit(MMSE ~ time, random = ~ time, subject = "ID", data = data,
                      link = link)
    compare_lcmm(fit, model, sprintf("lcmm::paquid MMSE, one class, %s", link))
  }))
})

test_that("two classes of a score with a ceiling are lcmm's (simulated)", {
  skip_without_reference("lcmm")
  skip_without_reference("numDeriv")
  data <- ceiling_data()
  invisible(lapply(c("5-equi-splines", "beta"), function(link) {
    fit <- link_fit(y ~ time, data, 2, ~ time, link)
    label <- sprintf("simulated score with a ceiling, two classes, %s", link)
    # The likelihood has two maxima here (-3089.44 and -3104.30 for the
    # splines, -3087.63 and -3104.40 for the beta link). latents ends at the
    # higher. lcmm ends at the lower from its one-class estimates, and its
    # grid search (lcmm::gridsearch, 20 random starts of 30 iterations) at the
    # higher on macOS and, on GitHub's Ubuntu, at the lower with seed 2 (for
    # the beta link at the higher with seeds 1 and 3): a search is not a
    # reference. The two are compared at one maximum: lcmm's likelihood at
    # latents' estimates, without an iteration (1.6e-5 and 4.0e-5 below
    # latents'), and lcmm's own maximization started there, which stays (one
    # iteration, its estimates within 4e-7 of the start; its estimates, their
    # errors and the posterior probabilities are then compared).
    start <- lcmm_start(fit)
    arguments <- list(y ~ time, mixture = ~ time, random = ~ time, subject = "id", ng = 2,
                      data = data, link = link, B = start)
    lcmm <- lcmm::lcmm
    at_ours <- do.call(lcmm, c(arguments, list(maxiter = 0, verbose = FALSE)))
    expect_reference(as.numeric(logLik(fit)), at_ours$loglik, reference = "lcmm",
                     covers = fit_covers, tolerance = 1e-4,
                     quantity = sprintf("log likelihood at latents' estimates, %s", label))
    model <- do.call(lcmm_fit, arguments)
    expect_equal(model$conv, 1)
    compare_lcmm(fit, model, label)
    # No start of lcmm's own search ends above it.
    one <- lcmm_fit(y ~ time, random = ~ time, subject = "id", data = data, link = link)
    searched <- lcmm_search(one, y ~ time, mixture = ~ time, random = ~ time,
                            subject = "id", ng = 2, data = data, link = link)
    expect_lte(searched$loglik, as.numeric(logLik(fit)) + 1e-4)
  }))
})

test_that("lcmm's thresholds link is the ordinal probit growth mixture (one class)", {
  skip_without_reference("lcmm")
  data <- ceiling_data(n = 200L, seed = 5L)
  data$level <- cut(data$y, c(-Inf, 12, 20, 26, Inf), labels = FALSE)
  model_one <- lcmm_fit(level ~ time, random = ~ 1, subject = "id", data = data,
                        link = "thresholds")
  fit_one <- mixture_regression(level ~ time, data, n_classes = 1, family = "ordinal",
                                link = "probit", id = "id", class_level = "group",
                                random = ~ 1, thresholds = "equal", n_starts = 2, seed = 1,
                                integration_points = 30L)
  expect_reference(as.numeric(logLik(fit_one)), model_one$loglik, reference = "lcmm",
                   covers = c("mixture_regression()", "logLik.latents_growth_integrated()"),
                   tolerance = 1e-3,
                   quantity = "maximized log likelihood, ordinal growth, one class (lcmm thresholds link)")
  expect_reference(attr(logLik(fit_one), "df"), length(model_one$best), reference = "lcmm",
                   covers = c("mixture_regression()", "logLik.latents_growth_integrated()"),
                   tolerance = 0,
                   quantity = "number of free parameters, ordinal growth, one class (lcmm thresholds link)")
  # Two classes: lcmm's reported log likelihood is 0.0069 above latents'
  # (-577.7708 against -577.7777), and 0.0070 above the likelihood of lcmm's
  # own estimates integrated by the trapezoid rule (-577.7778; ci run
  # 20261220-232421). The declared comparison of that case is not yet in this
  # file: equivalence/growth-link/thresholds-two-class-unverified.R.
})
