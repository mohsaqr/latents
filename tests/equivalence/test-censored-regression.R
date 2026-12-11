# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# Censored-normal (Tobit) regression mixtures, mixture_regression(family =
# "censored_normal"). References: one class is AER::tobit() (survival::survreg
# with a Gaussian distribution) censored below, above and on both sides, and
# with weights; two classes have a likelihood written with pnorm() and
# dnorm() alone; and Mplus 9.1.1 (Demo) fitted a two-class Tobit mixture
# regression and a two-class censored-normal trajectory model (PROC TRAJ's
# CNORM) on the data of equivalence/mplus-fixtures case 15, stored in
# fixtures/censored-mplus.json by fixtures/make-censored-mplus.R.

tobit_rows <- function(seed = 5, n = 800) {
  withr::with_seed(seed, {
    x <- stats::rnorm(n)
    latent <- 1 + 0.8 * x + stats::rnorm(n, sd = 1.2)
    data.frame(x = x, y = pmin(pmax(latent, -0.4), 2.4), w = stats::runif(n, 0.5, 2))
  })
}

test_that("one censored-normal class is AER::tobit, censored below, above and on both sides", {
  skip_without_reference("AER")
  data <- tobit_rows()
  covers <- c("mixture_regression()", "logLik.latents_mixture_regression()",
              "coef.latents_mixture_regression()", "vcov.latents_mixture_regression()")
  invisible(lapply(c("below", "above", "both"), function(side) {
    fit <- mixture_regression(y ~ x, data, n_classes = 1, family = "censored_normal",
                              censoring = side, tol = 1e-13)
    reference <- AER::tobit(y ~ x, data = data,
                            left = if (side == "above") -Inf else min(data$y),
                            right = if (side == "below") Inf else max(data$y))
    # Both maximise the same likelihood (latents' EM at tol = 1e-13,
    # survreg's Newton to its own 1e-9): 1e-10 relative, fixed before the
    # first run.
    expect_reference(as.numeric(logLik(fit)), as.numeric(stats::logLik(reference)),
                     reference = "AER", covers = covers,
                     quantity = sprintf("log likelihood, one class, censored %s", side),
                     tolerance = 1e-10, measure = "relative")
    # Coefficients and log(sigma), survreg's Log(scale): 1e-6 absolute on a
    # likelihood flat to 1e-10.
    estimates <- coef(fit)
    expect_reference(unname(estimates[c("coefficient.class_1.(Intercept)", "coefficient.class_1.x",
                                        "log_sigma.class_1")]),
                     c(unname(stats::coef(reference)), log(reference$scale)),
                     reference = "AER", covers = covers,
                     quantity = sprintf("coefficients and log sigma, one class, censored %s", side),
                     tolerance = 1e-6, key = c("(Intercept)", "x", "log sigma"))
    # Both are the inverse observed information, on the same coordinates.
    expect_reference(unname(sqrt(diag(vcov(fit)))), unname(sqrt(diag(stats::vcov(reference)))),
                     reference = "AER", covers = covers,
                     quantity = sprintf("standard errors, one class, censored %s", side),
                     tolerance = 1e-5, measure = "relative",
                     key = c("(Intercept)", "x", "log sigma"))
  }))
})

# A second Tobit reference on another data set: censReg::censReg() (maxLik's
# Newton-Raphson on the Tobit likelihood, Henningsen), with 44 % of the
# outcomes at the floor and 21 % at the ceiling.
heavy_tobit_rows <- function(seed = 31, n = 600) {
  withr::with_seed(seed, {
    x <- stats::rnorm(n)
    z <- stats::rnorm(n)
    latent <- 0.3 + 1.1 * x - 0.5 * z + stats::rnorm(n, sd = 1.5)
    data.frame(x = x, z = z, y = pmin(pmax(latent, 0), 2))
  })
}

test_that("one censored-normal class is censReg::censReg, censored below, above and on both sides", {
  skip_without_reference("censReg")
  data <- heavy_tobit_rows()
  covers <- c("mixture_regression()", "logLik.latents_mixture_regression()",
              "coef.latents_mixture_regression()", "vcov.latents_mixture_regression()")
  invisible(lapply(c("below", "above", "both"), function(side) {
    fit <- mixture_regression(y ~ x + z, data, n_classes = 1, family = "censored_normal",
                              censoring = side, tol = 1e-13)
    reference <- censReg::censReg(y ~ x + z, data = data,
                                  left = if (side == "above") -Inf else min(data$y),
                                  right = if (side == "below") Inf else max(data$y),
                                  method = "NR", iterlim = 1000, tol = 1e-14, reltol = 1e-15, gradtol = 1e-10)
    # Both maximise the same likelihood (latents' EM at tol = 1e-13,
    # censReg's Newton-Raphson to a gradient of 1e-10): 1e-10 relative,
    # fixed before the first run.
    expect_reference(as.numeric(logLik(fit)), as.numeric(stats::logLik(reference)),
                     reference = "censReg", covers = covers,
                     quantity = sprintf("log likelihood, one class, censored %s (second data set)", side),
                     tolerance = 1e-10, measure = "relative")
    # censReg's coefficients end with logSigma, latents' log_sigma.
    estimates <- coef(fit)
    terms <- c("(Intercept)", "x", "z", "log sigma")
    expect_reference(unname(estimates[c("coefficient.class_1.(Intercept)", "coefficient.class_1.x",
                                        "coefficient.class_1.z", "log_sigma.class_1")]),
                     unname(stats::coef(reference)), reference = "censReg", covers = covers,
                     quantity = sprintf("coefficients and log sigma, one class, censored %s (second data set)", side),
                     tolerance = 1e-6, key = terms)
    # Both are the inverse observed information (censReg's analytic
    # Hessian under Newton-Raphson), on the same coordinates.
    expect_reference(unname(sqrt(diag(vcov(fit)))), unname(sqrt(diag(stats::vcov(reference)))),
                     reference = "censReg", covers = covers,
                     quantity = sprintf("standard errors, one class, censored %s (second data set)", side),
                     tolerance = 1e-5, measure = "relative", key = terms)
  }))
})

test_that("one weighted censored-normal class is AER::tobit with case weights", {
  skip_without_reference("AER")
  data <- tobit_rows()
  fit <- mixture_regression(y ~ x, data, n_classes = 1, family = "censored_normal",
                            censoring = "both", weights = "w", tol = 1e-13, vcov_type = "none")
  reference <- AER::tobit(y ~ x, data = data, left = min(data$y), right = max(data$y),
                          weights = w)
  expect_reference(c(unname(coef(fit)[c("coefficient.class_1.(Intercept)", "coefficient.class_1.x")]),
                     sqrt(fit$params$sigma2[[1L]])),
                   c(unname(stats::coef(reference)), reference$scale),
                   reference = "AER", covers = c("mixture_regression()", "coef.latents_mixture_regression()"),
                   quantity = "coefficients and sigma, one weighted class, censored on both sides",
                   tolerance = 1e-6, key = c("(Intercept)", "x", "sigma"))
})

test_that("two censored-normal classes have the pnorm()/dnorm() likelihood", {
  data <- tobit_rows()
  fit <- mixture_regression(y ~ x, data, n_classes = 2, family = "censored_normal",
                            censoring = "both", n_starts = 3, seed = 1, vcov_type = "none")
  estimates <- coef(fit)
  share <- stats::plogis(estimates[["membership.class_2.(Intercept)"]])
  lower <- min(data$y)
  upper <- max(data$y)
  density <- vapply(1:2, function(k) {
    mean <- estimates[[sprintf("coefficient.class_%d.(Intercept)", k)]] +
      estimates[[sprintf("coefficient.class_%d.x", k)]] * data$x
    sigma <- exp(estimates[[sprintf("log_sigma.class_%d", k)]])
    c(1 - share, share)[[k]] * ifelse(data$y <= lower, stats::pnorm((lower - mean) / sigma),
                                      ifelse(data$y >= upper, stats::pnorm((mean - upper) / sigma),
                                             stats::dnorm(data$y, mean, sigma)))
  }, numeric(nrow(data)))
  # The same sum of logs computed twice; only the order of the additions differs.
  expect_reference(as.numeric(logLik(fit)), sum(log(rowSums(density))),
                   reference = "independent: censored-normal mixture likelihood from stats::pnorm() and dnorm()",
                   covers = c("mixture_regression()", "logLik.latents_mixture_regression()"),
                   quantity = "log likelihood, two classes, censored on both sides", tolerance = 1e-10,
                   measure = "relative")
})

mplus_censored <- reference_fixture("fixtures/censored-mplus.json")

# The latents fit of each Mplus model, as case 15 states it.
censored_mplus_fit <- function(model) {
  path <- reference_data("data/censored-regression.dat")
  data <- stats::setNames(utils::read.table(path, na.strings = "."),
                          c("y", "x", "z", paste0("w", 1:4)))
  if (identical(model, "regression")) {
    return(mixture_regression(y ~ x + z, data[c("y", "x", "z")], n_classes = 2,
                              family = "censored_normal", censoring = "below",
                              n_starts = 20, seed = 1, tol = 1e-12, max_iter = 5000))
  }
  wide <- data[!is.na(data$w1), paste0("w", 1:4)]
  long <- data.frame(id = rep(seq_len(nrow(wide)), each = 4L), wave = rep(0:3, nrow(wide)),
                     score = as.vector(t(as.matrix(wide))))
  mixture_regression(score ~ wave, long, n_classes = 2, family = "censored_normal",
                     censoring = "below", id = "id", class_level = "group", variance = "equal",
                     n_starts = 20, seed = 1, tol = 1e-12, max_iter = 5000)
}

# latents' value for each stored Mplus row; latents' class for Mplus's class
# 1 is the one whose intercept is nearer Mplus's.
censored_mplus_rows <- function(model) {
  fit <- censored_mplus_fit(model)
  rows <- mplus_censored$parameters[mplus_censored$parameters$model == model, , drop = FALSE]
  coefficients <- as.data.frame(get_results(fit, "coefficients"))
  classes <- as.data.frame(get_results(fit, "classes"))
  intercepts <- coefficients$estimate[coefficients$term == "(Intercept)"]
  first <- rows$estimate[rows$term == "(Intercept)" & rows$mplus_class == 1L]
  pairing <- if (abs(intercepts[[1L]] - first) <= abs(intercepts[[2L]] - first)) 1:2 else 2:1
  values <- t(vapply(seq_len(nrow(rows)), function(i) {
    class <- sprintf("class_%d", pairing[[rows$mplus_class[[i]]]])
    if (identical(rows$term[[i]], "residual variance")) {
      # The variance and its error from latents' standard deviation (2 sigma
      # times its delta-method error).
      sigma <- classes[classes$class == class, ]
      return(c(sigma$sigma^2, 2 * sigma$sigma * sigma$sigma_std_error))
    }
    match <- coefficients[coefficients$class == class & coefficients$term == rows$term[[i]], ]
    c(match$estimate, match$std_error)
  }, numeric(2)))
  key <- sprintf("%s: class %d %s", model, rows$mplus_class, rows$term)
  proportions <- mplus_censored$proportions[mplus_censored$proportions$model == model, , drop = FALSE]
  statistics <- as.data.frame(get_results(fit, "fit"))
  list(fit = data.frame(model = model, log_likelihood = statistics$log_likelihood,
                        n_parameters = statistics$n_parameters, aic = statistics$aic, bic = statistics$bic),
       actual = data.frame(key = key, estimate = values[, 1L], se = values[, 2L]),
       expected = data.frame(key = key, estimate = rows$estimate, se = rows$se),
       proportions = data.frame(key = sprintf("%s: class %d", model, proportions$mplus_class),
                                actual = classes$prior[pairing[proportions$mplus_class]],
                                expected = proportions$proportion))
}

test_that("a Tobit mixture regression and CNORM trajectories are Mplus 9.1.1's", {
  compared <- lapply(c("regression", "trajectory"), censored_mplus_rows)
  bind <- function(part) do.call(rbind, lapply(compared, `[[`, part))
  fit <- bind("fit")
  covers <- c("mixture_regression()", "logLik.latents_mixture_regression()")
  expect_reference(fit[c("model", "n_parameters")], mplus_censored$fit[c("model", "n_parameters")],
                   reference = mplus_censored, covers = covers,
                   quantity = "number of free parameters, censored mixtures", tolerance = 0, key = "model")
  # Printed to three decimals: half a unit of the last digit.
  expect_reference(fit[c("model", "log_likelihood")], mplus_censored$fit[c("model", "log_likelihood")],
                   reference = mplus_censored, covers = covers,
                   quantity = "log likelihood, censored mixtures", tolerance = 0.0005, key = "model")
  expect_reference(fit[c("model", "bic")], mplus_censored$fit[c("model", "bic")],
                   reference = mplus_censored, covers = "mixture_regression()",
                   quantity = "BIC, censored mixtures", tolerance = 0.0005, key = "model")
  expect_reference(bind("actual")[c("key", "estimate")], bind("expected")[c("key", "estimate")],
                   reference = mplus_censored,
                   covers = c("mixture_regression()", "get_results.latents_mixture_regression()"),
                   quantity = "every class's coefficients and residual variance, censored mixtures",
                   tolerance = 0.0005, key = "key")
  expect_reference(bind("actual")[c("key", "se")], bind("expected")[c("key", "se")],
                   reference = mplus_censored,
                   covers = c("mixture_regression()", "vcov.latents_mixture_regression()"),
                   quantity = "observed-information standard errors, censored mixtures",
                   tolerance = 0.0005, key = "key")
  shares <- bind("proportions")
  expect_reference(shares[c("key", "actual")], stats::setNames(shares[c("key", "expected")], c("key", "actual")),
                   reference = mplus_censored, covers = "mixture_regression()",
                   quantity = "model-estimated class proportions, censored mixtures",
                   tolerance = 0.000005, key = "key")
})

mplus_families <- reference_fixture("fixtures/regression-families-mplus.json")

# Mplus 9.1.1 (full) on three more data sets of equivalence/mplus-fixtures
# case 18: a Tobit mixture regression with 41.5 % of 1000 outcomes at the
# floor, a three-class Tobit mixture regression with a ceiling (19 % of 900 at
# it) and one residual variance, and two-class CNORM trajectories with a
# ceiling (350 persons, five waves). Rows built by helper-regression-families.R.
test_that("heavy floor censoring, a three-class ceiling and CNORM trajectories with a ceiling are Mplus 9.1.1's", {
  compared <- regression_families_rows(c("tobitheavy", "tobitabove", "cnormabove"), mplus_families)
  side <- regression_families_side
  covers <- c("mixture_regression()", "logLik.latents_mixture_regression()")
  counts <- compared$fit[compared$fit$quantity == "parameters", ]
  expect_reference(side(counts, "actual"), side(counts, "expected"), reference = mplus_families,
                   covers = covers, quantity = "number of free parameters, case 18 censored models",
                   tolerance = 0, key = "key")
  # Printed to three decimals: half a unit of the last digit, the
  # convention of the Mplus kits, fixed before the case was run.
  likelihoods <- compared$fit[compared$fit$quantity != "parameters", ]
  expect_reference(side(likelihoods, "actual"), side(likelihoods, "expected"), reference = mplus_families,
                   covers = covers, quantity = "log likelihood and BIC, case 18 censored models",
                   tolerance = 0.0005, key = "key")
  expect_reference(side(compared$estimates, "actual"), side(compared$estimates, "expected"),
                   reference = mplus_families,
                   covers = c("mixture_regression()", "get_results.latents_mixture_regression()"),
                   quantity = "every class's coefficients and residual variance, case 18 censored models",
                   tolerance = 0.0005, key = "key")
  expect_reference(side(compared$errors, "actual"), side(compared$errors, "expected"),
                   reference = mplus_families,
                   covers = c("mixture_regression()", "vcov.latents_mixture_regression()"),
                   quantity = "observed-information standard errors, case 18 censored models",
                   tolerance = 0.0005, key = "key")
  # Proportions printed to five decimals.
  expect_reference(side(compared$proportions, "actual"), side(compared$proportions, "expected"),
                   reference = mplus_families, covers = "mixture_regression()",
                   quantity = "model-estimated class proportions, case 18 censored models",
                   tolerance = 0.000005, key = "key")
  expect_reference(side(compared$logits, "actual"), side(compared$logits, "expected"),
                   reference = mplus_families, covers = c("mixture_regression()", "coef.latents_mixture_regression()"),
                   quantity = "class logits [c#j], case 18 censored models", tolerance = 0.0005, key = "key")
  expect_reference(side(compared$logits, "actual_se"), side(compared$logits, "expected_se"),
                   reference = mplus_families, covers = c("mixture_regression()", "vcov.latents_mixture_regression()"),
                   quantity = "class logit standard errors (delta method), case 18 censored models",
                   tolerance = 0.0005, key = "key")
})
