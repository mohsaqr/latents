# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# With one class a mixture model is an ordinary model, which an established
# package fits:
#
#   nnet::multinom()                 the direct effect of a covariate on a nominal item
#   mirt::mirt(itemtype = "2PL")     a factor mixture of binary items with one profile
#   MASS::polr()                     an ordinal regression whose thresholds are shared
#   MASS::fitdistr()                 gamma, lognormal and Weibull indicators
#   marginaleffects::avg_slopes()    average marginal effects of a Poisson regression
#                                    with a 0/1 predictor entered as a number
#
# These comparisons stood in tests/testthat/ (test-direct-effects-categorical.R,
# test-fmm-categorical.R, test-ordinal-shared-thresholds.R, test-positive-indicators.R,
# test-m5-review-step-three.R) with the tolerances they have here. A tolerance
# looser than 1e-8 is the one the comparison had: each reference stops at its own
# criterion, and mirt integrates over the factor with its own quadrature.

test_that("with one class a nominal item's direct effects are nnet::multinom()'s", {
  skip_without_reference("nnet")
  data <- withr::with_seed(11, {
    n <- 800
    class <- sample(1:2, n, TRUE)
    z <- round(stats::rnorm(n), 4)
    w <- round(stats::runif(n, -1, 1), 4)
    share <- c(0.2, 0.8)
    frame <- data.frame(z = z, w = w,
                        a = stats::rbinom(n, 1, share[class]),
                        b = stats::rbinom(n, 1, share[class]),
                        c = stats::rbinom(n, 1, 1 - share[class]))
    frame$u <- stats::rbinom(n, 1, stats::plogis(c(-1, 1)[class] + 0.7 * z))
    second <- c(-0.5, 0.7)[class] + 0.8 * z
    third <- c(0.5, -0.4)[class] - 0.6 * z
    odds <- cbind(1, exp(second), exp(third))
    probability <- odds / rowSums(odds)
    frame$nom <- factor(c("x", "y", "zz")[vapply(seq_len(n), function(i) {
      sample.int(3L, 1L, prob = probability[i, ])
    }, integer(1))], levels = c("x", "y", "zz"))
    frame
  })
  fit <- quietly(lca(data, c("a", "nom"), 1, tol = 1e-12, direct_effects = "nom ~ z"))
  reference <- nnet::multinom(nom ~ z, data = data, trace = FALSE, reltol = 1e-14,
                              maxit = 1000L)
  table <- get_results(fit, "direct_effects")
  expect_identical(table$category, c("y", "zz"))
  covers <- c("lca()", "get_results()")
  expect_reference(stats::setNames(table$estimate, table$category), stats::coef(reference)[, "z"],
                   reference = "nnet", covers = covers, tolerance = 1e-5, measure = "relative",
                   quantity = "direct effect of z on each category of a nominal item, one class")
  expect_reference(stats::setNames(table$standard_error, table$category),
                   summary(reference)$standard.errors[, "z"], reference = "nnet", covers = covers,
                   tolerance = 1e-4, measure = "relative",
                   quantity = "standard error of the direct effect of z on each category, one class")
})

test_that("one profile of binary items with a factor is mirt's two-parameter logistic model", {
  skip_without_reference("mirt")
  data <- withr::with_seed(11, {
    n <- 300
    profile <- rbinom(n, 1, 0.45) + 1L
    f <- rnorm(n, 0, c(1, 1.4)[profile])
    thresholds <- rbind(c(-1.5, -1, -1.2, 1.5, 1, 1.2), c(1.5, 1, 1.2, -1.5, -1, -1.2))
    loadings <- rbind(c(1, 1.2, 0.8, 1.4, 1, 0.9), c(1, 0.7, 1.3, 0.8, 1.1, 1.2))
    values <- vapply(1:6, function(item) {
      rbinom(n, 1, plogis(loadings[profile, item] * f - thresholds[profile, item]))
    }, numeric(n))
    frame <- as.data.frame(values)
    names(frame) <- paste0("u", 1:6)
    frame
  })
  fit <- quietly(fmm(data, names(data), n_profiles = 1, categorical = names(data),
                     n_starts = 1, n_screen = 2, seed = 1))
  reference <- mirt::mirt(data, 1, itemtype = "2PL", verbose = FALSE, quadpts = 121,
                          TOL = 1e-10, technical = list(NCYCLES = 5000))
  expect_reference(fit$log_likelihood, mirt::extract.mirt(reference, "logLik"), reference = "mirt",
                   covers = "fmm()", tolerance = 1e-6, measure = "relative",
                   quantity = "log likelihood, one profile, six binary items")
  expect_identical(fit$n_parameters, 12L)
})

test_that("one class with shared thresholds is MASS::polr()'s ordinal regression", {
  skip_without_reference("MASS")
  data <- latents:::.mixture_with_seed(21, {
    persons <- 120
    waves <- 4
    class <- 1L + (stats::runif(persons) < 0.45)
    rows <- data.frame(person = rep(seq_len(persons), each = waves),
                       wave = rep(seq_len(waves) - 1, persons))
    rows$x <- rep(stats::rnorm(persons), each = waves)
    level <- c(0, 1.2)[class]
    slope <- c(-0.3, 0.7)[class]
    latent <- level[rows$person] + slope[rows$person] * rows$wave + 0.4 * rows$x +
      stats::rlogis(nrow(rows))
    rows$y <- rowSums(latent > matrix(c(-0.8, 0.6, 1.8), nrow(rows), 3L, byrow = TRUE)) + 1
    rows
  })
  shared <- mixture_regression(y ~ wave + x, data, n_classes = 1, family = "ordinal",
                               thresholds = "equal", n_starts = 0, seed = 1)
  reference <- MASS::polr(factor(y) ~ wave + x, data, Hess = TRUE)
  covers <- c("mixture_regression()", "get_results()")
  expect_reference(shared$log_likelihood, as.numeric(stats::logLik(reference)), reference = "MASS",
                   covers = "mixture_regression()", tolerance = 1e-7, measure = "relative",
                   quantity = "log likelihood, one class, shared thresholds")
  table <- get_results(shared, "coefficients")
  # An absolute difference: the second threshold is 0.011 in these data, next
  # to two of order one, and a number near zero has no stable relative
  # difference. The tolerance is the one the comparison had, which testthat
  # applied to the three thresholds together.
  expect_reference(subset(table, startsWith(term, "threshold:"))$estimate, reference$zeta,
                   reference = "MASS", covers = covers, tolerance = 1e-5,
                   quantity = "thresholds, one class, shared thresholds")
  slopes <- subset(table, term %in% c("wave", "x"))
  expect_reference(stats::setNames(slopes$estimate, slopes$term), stats::coef(reference),
                   reference = "MASS", covers = covers, tolerance = 1e-5, measure = "relative",
                   quantity = "coefficients, one class, shared thresholds")
  expect_reference(stats::setNames(slopes$std_error, slopes$term),
                   sqrt(diag(stats::vcov(reference)))[c("wave", "x")], reference = "MASS",
                   covers = covers, tolerance = 1e-3, measure = "relative",
                   quantity = "standard errors of the coefficients, one class, shared thresholds")
})

test_that("one-profile gamma, lognormal and Weibull indicators are MASS::fitdistr()'s fits", {
  skip_without_reference("MASS")
  data <- withr::with_seed(1410, {
    n <- 400L
    data.frame(gamma = rgamma(n, shape = 2.5, scale = 1.8),
               lognormal = rlnorm(n, meanlog = 0.4, sdlog = 0.6),
               weibull = rweibull(n, shape = 1.7, scale = 2.2),
               beta = rbeta(n, 0.3 * 8, 0.7 * 8))
  })
  fit_positive <- function(name) {
    lpa(data, name, 1, positive = name, positive_model = name, n_starts = 5, tol = 1e-10, seed = 1)
  }
  gamma_fit <- fit_positive("gamma")
  gamma <- MASS::fitdistr(data$gamma, "gamma", lower = c(1e-8, 1e-8))$estimate
  lognormal_fit <- fit_positive("lognormal")
  lognormal <- MASS::fitdistr(data$lognormal, "lognormal")$estimate
  weibull_fit <- fit_positive("weibull")
  weibull <- MASS::fitdistr(data$weibull, "weibull", lower = c(1e-8, 1e-8))$estimate
  # latents holds a shape and a scale for each family; fitdistr's gamma has a
  # rate (1 / scale) and its lognormal a mean and a deviation of the logarithm.
  ours <- c("gamma: shape" = gamma_fit$positive_shape[[1L]],
            "gamma: scale" = gamma_fit$positive_scale[[1L]],
            "lognormal: deviation of the logarithm" = lognormal_fit$positive_shape[[1L]],
            "lognormal: mean of the logarithm" = log(lognormal_fit$positive_scale[[1L]]),
            "weibull: shape" = weibull_fit$positive_shape[[1L]],
            "weibull: scale" = weibull_fit$positive_scale[[1L]])
  theirs <- c("gamma: shape" = gamma[["shape"]], "gamma: scale" = 1 / gamma[["rate"]],
              "lognormal: deviation of the logarithm" = lognormal[["sdlog"]],
              "lognormal: mean of the logarithm" = lognormal[["meanlog"]],
              "weibull: shape" = weibull[["shape"]], "weibull: scale" = weibull[["scale"]])
  expect_reference(ours, theirs, reference = "MASS", covers = "lpa()", tolerance = 1e-3,
                   measure = "relative",
                   quantity = "parameters of a one-profile positive indicator")
})

test_that("average marginal effects with a 0/1 predictor entered as a number are marginaleffects'", {
  skip_without_reference("marginaleffects")
  frame <- withr::with_seed(3, {
    n <- 400L
    rows <- data.frame(b = as.numeric(stats::rbinom(n, 1L, 0.5)), t = sample(c(1, 2), n, TRUE))
    rows$y <- stats::rpois(n, exp(0.3 + log(4) * rows$b + 0.2 * rows$t))
    rows
  })
  fit <- quietly(mixture_regression(y ~ b + t, frame, n_classes = 1, family = "poisson",
                                    n_starts = 1, seed = 1))
  effects <- get_marginal_effects(fit)
  reference <- as.data.frame(marginaleffects::avg_slopes(stats::glm(y ~ b + t, stats::poisson(), frame)))
  covers <- c("get_marginal_effects()", "get_marginal_effects.latents_mixture_regression()")
  binary <- effects[effects$predictor == "b", ]
  slope <- effects[effects$predictor == "t", ]
  # The 0/1 predictor: the average change from 0 to 1, as avg_slopes() treats it.
  expect_reference(binary$estimate, reference$estimate[reference$term == "b"],
                   reference = "marginaleffects", covers = covers, tolerance = 1e-6,
                   measure = "relative",
                   quantity = "average change from 0 to 1 of a 0/1 predictor entered as a number, one-class Poisson regression")
  # The 1/2 predictor: the derivative, by a central difference in latents.
  expect_reference(slope$estimate, reference$estimate[reference$term == "t"],
                   reference = "marginaleffects", covers = covers, tolerance = 1e-5,
                   measure = "relative",
                   quantity = "average slope of a predictor with values 1 and 2, one-class Poisson regression")
  expect_reference(binary$standard_error, reference$std.error[reference$term == "b"],
                   reference = "marginaleffects", covers = covers, tolerance = 1e-3,
                   measure = "relative",
                   quantity = "standard error of the average change from 0 to 1, one-class Poisson regression")
})
