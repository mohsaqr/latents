# The screen for direct effects of covariates on indicators (differential
# item functioning): score_tests() on a fit with membership covariates.
# Designs, references and tolerances: equivalence/dif-workflow/README.md,
# written before the comparisons were run.

dif_profile_data <- function(seed = 20261214, n = 600, effect = 0.5) {
  withr::with_seed(seed, {
    z <- stats::rnorm(n)
    g <- stats::rbinom(n, 1, 0.5)
    class <- stats::rbinom(n, 1, stats::plogis(-0.2 + 0.8 * z))
    data.frame(y1 = stats::rnorm(n, 2 * class),
               y2 = stats::rnorm(n, 2 * class) + effect * g,
               y3 = stats::rnorm(n, 2 * class),
               y4 = stats::rnorm(n, 2 * class), z = z, g = g)
  })
}

dif_class_data <- function(seed = 20261215, n = 800, effect = 0.9) {
  withr::with_seed(seed, {
    z <- stats::rnorm(n)
    g <- stats::rbinom(n, 1, 0.5)
    class <- stats::rbinom(n, 1, stats::plogis(-0.2 + 0.8 * z))
    items <- lapply(seq_len(5), function(j) {
      stats::rbinom(n, 1, stats::plogis(-1 + 2 * class + effect * g * (j == 2)))
    })
    names(items) <- paste0("u", seq_len(5))
    data.frame(items, z = z, g = g)
  })
}

dif_profile_vars <- paste0("y", seq_len(4))
dif_class_vars <- paste0("u", seq_len(5))

dif_profile_fit <- function(data, ...) {
  quietly(lpa(data, dif_profile_vars, n_profiles = 2, model = "EEI",
              profile_covariates = c("z", "g"), n_starts = 3, seed = 1, tol = 1e-12,
              max_iter = 5000, ...))
}

dif_class_fit <- function(data, ...) {
  quietly(lca(data, dif_class_vars, n_classes = 2, profile_covariates = c("z", "g"),
              n_starts = 3, seed = 1, tol = 1e-12, max_iter = 5000, ...))
}

# The likelihood-ratio statistic of every cell, from a refit with that cell's
# direct effect freed.
dif_likelihood_ratios <- function(screen, null, refit) {
  vapply(seq_len(nrow(screen)), function(row) {
    freed <- refit(direct_effects = sprintf("%s ~ %s", screen$indicator[[row]],
                                            screen$covariate[[row]]))
    2 * (freed$log_likelihood - null$log_likelihood)
  }, numeric(1))
}

# The profile model written out with one direct effect `indicator ~ covariate`
# (the last coordinate): class 1 against class 2 by a logistic regression on
# z and g, normal indicators with one variance each.
dif_profile_log_likelihood <- function(par, data, indicator, covariate) {
  y <- as.matrix(data[dif_profile_vars])
  y[, indicator] <- y[, indicator] - par[[16L]] * data[[covariate]]
  share <- stats::plogis(drop(cbind(1, data$z, data$g) %*% par[1:3]))
  deviation <- matrix(exp(par[12:15] / 2), nrow(y), 4L, byrow = TRUE)
  density <- function(means) {
    exp(rowSums(stats::dnorm(y, matrix(means, nrow(y), 4L, byrow = TRUE), deviation,
                             log = TRUE)))
  }
  sum(log(share * density(par[4:7]) + (1 - share) * density(par[8:11])))
}

# lpa() does not combine direct effects on continuous indicators with
# `profile_covariates`, so the refit with one effect freed is the maximum of
# the written-out likelihood, from the fitted estimates.
dif_profile_refit <- function(fit, data, indicator, covariate) {
  at <- c(fit$profile_coefficients[, 1L], fit$means[1L, ], fit$means[2L, ],
          log(fit$variances[1L, ]), 0)
  freed <- stats::optim(at, dif_profile_log_likelihood, data = data, indicator = indicator,
                        covariate = covariate, method = "BFGS",
                        control = list(fnscale = -1, maxit = 5000, reltol = 1e-14))
  stopifnot("the written-out refit converged" = freed$convergence == 0L)
  list(ratio = 2 * (freed$value - dif_profile_log_likelihood(at, data, indicator, covariate)),
       estimate = freed$par[[16L]])
}

test_that("the screen has one row per covariate and indicator, adjusted by BH", {
  data <- dif_profile_data()
  fit <- dif_profile_fit(data)
  screen <- score_tests(fit)
  expect_s3_class(screen, "latents_table")
  expect_named(screen, c("covariate", "indicator", "df", "statistic", "p_value",
                         "p_adjusted", "epc", "flagged"))
  expect_identical(screen$covariate, rep(c("z", "g"), each = 4L))
  expect_identical(screen$indicator, rep(dif_profile_vars, times = 2L))
  expect_true(all(screen$df == 1L))
  expect_identical(screen$p_value,
                   stats::pchisq(screen$statistic, df = screen$df, lower.tail = FALSE))
  expect_identical(screen$p_adjusted, stats::p.adjust(screen$p_value, method = "BH"))
  expect_identical(screen$flagged, screen$p_adjusted < 0.05)
  holm <- score_tests(fit, adjust = "holm", alpha = 0.01)
  expect_identical(holm$p_adjusted, stats::p.adjust(screen$p_value, method = "holm"))
  expect_identical(holm$flagged, holm$p_adjusted < 0.01)
  expect_identical(holm$statistic, screen$statistic)
  # The one true effect is flagged.
  expect_true(subset(screen, covariate == "g" & indicator == "y2")$flagged)
})

test_that("one cell's gradient, statistic and EPC equal a hand computation", {
  data <- dif_profile_data()
  fit <- dif_profile_fit(data)
  screen <- score_tests(fit)
  cell <- subset(screen, covariate == "g" & indicator == "y2")
  y <- as.matrix(data[dif_profile_vars])
  design <- cbind(1, data$z, data$g)
  # The model written out: class 1 against class 2 by a logistic regression,
  # normal indicators with one variance each, and the effect b of g on y2.
  class_densities <- function(par) {
    share <- stats::plogis(drop(design %*% par[1:3]))
    shifted <- y
    shifted[, 2L] <- shifted[, 2L] - par[[16L]] * data$g
    deviation <- exp(par[12:15] / 2)
    density <- function(means) {
      Reduce(`*`, lapply(seq_len(4), function(j) {
        stats::dnorm(shifted[, j], means[[j]], deviation[[j]])
      }))
    }
    cbind(share * density(par[4:7]), (1 - share) * density(par[8:11]))
  }
  log_likelihood <- function(par) sum(log(rowSums(class_densities(par))))
  at <- c(fit$profile_coefficients[, 1L], fit$means[1L, ], fit$means[2L, ],
          log(fit$variances[1L, ]), 0)
  expect_equal(log_likelihood(at), fit$log_likelihood, tolerance = 1e-10)
  # Closed form of the score of b at b = 0.
  weighted <- class_densities(at)
  posterior <- weighted / rowSums(weighted)
  gradient <- sum(data$g * (posterior[, 1L] * (y[, 2L] - fit$means[1L, 2L]) +
                              posterior[, 2L] * (y[, 2L] - fit$means[2L, 2L])) /
                    fit$variances[1L, 2L])
  model <- .latents_dif_model(fit)
  target <- Filter(function(set) set$covariate == "g" && set$indicator == "y2",
                   model$cells)[[1L]]
  p <- length(model$theta)
  internal <- .latents_complex_gradient(function(v) {
    model$log_likelihood(v[seq_len(p)], list(cell = target, value = v[p + 1L]))
  }, c(model$theta, 0))
  expect_equal(internal[[p + 1L]] / target$unit, gradient, tolerance = 1e-6)
  # The fit is a stationary point of the free parameters.
  expect_lt(max(abs(internal[seq_len(p)])), 1e-3)
  # Statistic and EPC from the inverse of the full information.
  information <- -stats::optimHess(at, log_likelihood)
  variance <- solve(information)[16L, 16L]
  expect_equal(cell$statistic, gradient^2 * variance, tolerance = 1e-3)
  expect_equal(cell$epc, gradient * variance, tolerance = 1e-3)
})

test_that("profiles: the score statistic is close to the likelihood-ratio test", {
  data <- dif_profile_data()
  fit <- dif_profile_fit(data)
  screen <- score_tests(fit)
  refits <- Map(function(indicator, covariate) dif_profile_refit(fit, data, indicator, covariate),
                screen$indicator, screen$covariate)
  ratios <- vapply(refits, function(refit) refit$ratio, numeric(1))
  true_cell <- screen$covariate == "g" & screen$indicator == "y2"
  expect_lt(abs(screen$statistic[true_cell] / ratios[true_cell] - 1), 0.15)
  null_gap <- abs(screen$statistic - ratios)[!true_cell]
  expect_true(all(null_gap <= pmax(0.5, 0.15 * ratios[!true_cell])))
  # The EPC against the estimate of the refit.
  estimate <- refits[[which(true_cell)]]$estimate
  expect_lt(abs(screen$epc[true_cell] / estimate - 1), 0.20)
  message(sprintf(paste(
    "DIF screen, profiles: score %.3f, LR %.3f, EPC %.4f, refit estimate %.4f;",
    "largest null-cell |score - LR| %.4f"), screen$statistic[true_cell],
    ratios[true_cell], screen$epc[true_cell], estimate, max(null_gap)))
})

test_that("classes: the score statistic is close to the likelihood-ratio test", {
  data <- dif_class_data()
  fit <- dif_class_fit(data)
  screen <- score_tests(fit)
  expect_identical(nrow(screen), 10L)
  expect_true(all(screen$df == 1L))
  ratios <- dif_likelihood_ratios(screen, fit, function(...) dif_class_fit(data, ...))
  true_cell <- screen$covariate == "g" & screen$indicator == "u2"
  expect_lt(abs(screen$statistic[true_cell] / ratios[true_cell] - 1), 0.15)
  null_gap <- abs(screen$statistic - ratios)[!true_cell]
  expect_true(all(null_gap <= pmax(0.5, 0.15 * ratios[!true_cell])))
  freed <- dif_class_fit(data, direct_effects = "u2 ~ g")
  estimate <- get_results(freed, "direct_effects")$estimate
  expect_lt(abs(screen$epc[true_cell] / estimate - 1), 0.20)
  message(sprintf(paste(
    "DIF screen, classes: score %.3f, LR %.3f, EPC %.4f, refit estimate %.4f;",
    "largest null-cell |score - LR| %.4f"), screen$statistic[true_cell],
    ratios[true_cell], screen$epc[true_cell], estimate, max(null_gap)))
})

test_that("the statistic does not depend on the covariate's unit, and the EPC scales", {
  data <- dif_profile_data(n = 300)
  scaled <- transform(data, z = 10 * z)
  first <- score_tests(dif_profile_fit(data))
  second <- score_tests(dif_profile_fit(scaled))
  expect_equal(second$statistic, first$statistic, tolerance = 1e-5)
  on_z <- first$covariate == "z"
  expect_equal(second$epc[on_z], first$epc[on_z] / 10, tolerance = 1e-5)
  expect_equal(second$epc[!on_z], first$epc[!on_z], tolerance = 1e-5)
})

test_that("a nominal item's direct effect has one degree of freedom per category", {
  data <- withr::with_seed(3, {
    n <- 500
    z <- stats::rnorm(n)
    class <- stats::rbinom(n, 1, stats::plogis(0.6 * z))
    binary <- lapply(seq_len(3), function(j) stats::rbinom(n, 1, stats::plogis(-1 + 2 * class)))
    names(binary) <- paste0("u", seq_len(3))
    data.frame(binary, nom = 1L + stats::rbinom(n, 2, stats::plogis(-0.5 + class)), z = z)
  })
  fit <- quietly(lca(data, c("u1", "u2", "u3", "nom"), n_classes = 2,
                     profile_covariates = "z", n_starts = 3, seed = 1, tol = 1e-10))
  screen <- score_tests(fit)
  expect_identical(screen$df, c(1L, 1L, 1L, 2L))
  expect_true(all(is.finite(screen$statistic) & screen$statistic >= 0))
  expect_true(is.na(screen$epc[[4L]]))
  expect_true(all(is.finite(screen$epc[seq_len(3)])))
})

test_that("refit = TRUE refits with the flagged effects and compares", {
  data <- dif_class_data()
  fit <- dif_class_fit(data)
  screen <- score_tests(fit)
  comparison <- quietly(score_tests(fit, refit = TRUE))
  expect_s3_class(comparison, "latents_table")
  expect_named(comparison, c("quantity", "screened", "refitted", "change"))
  terms <- with(subset(screen, flagged), sprintf("%s ~ %s", indicator, covariate))
  expect_true("u2 ~ g" %in% terms)
  expect_identical(attr(comparison, "direct_effects"), terms)
  coefficients <- fit$profile_coefficients
  expect_identical(rownames(coefficients), c("(Intercept)", "z", "g"))
  expect_identical(comparison$quantity,
                   c("log_likelihood", "n_parameters", "bic",
                     sprintf("%s -> %s", rownames(coefficients), colnames(coefficients))))
  freed <- dif_class_fit(data, direct_effects = terms)
  expect_equal(comparison$screened[1:3], c(fit$log_likelihood, fit$n_parameters, fit$bic))
  expect_equal(comparison$refitted[1:3],
               c(freed$log_likelihood, freed$n_parameters, freed$bic), tolerance = 1e-8)
  expect_equal(comparison$change, comparison$refitted - comparison$screened)
  # One logit per freed effect of a binary item.
  expect_equal(comparison$change[[2L]], length(terms))
  expect_equal(comparison$screened[4:6], unname(coefficients[, 1L]))
  expect_error(score_tests(fit, alpha = 1e-300, refit = TRUE),
               class = "latents_no_flagged_effects")
})

test_that("a refit the engine does not fit is refused with its message", {
  # Direct effects on continuous indicators are not combined with
  # `profile_covariates`.
  data <- dif_profile_data()
  fit <- dif_profile_fit(data)
  expect_error(score_tests(fit, refit = TRUE), class = "latents_refit_failed")
})

test_that("the classes of a refit are matched by their posteriors", {
  first <- cbind(c(0.9, 0.8, 0.1, 0.2), c(0.1, 0.2, 0.9, 0.8))
  expect_identical(.latents_dif_match_classes(first, first), c(1L, 2L))
  expect_identical(.latents_dif_match_classes(first, first[, c(2L, 1L)]), c(2L, 1L))
})

test_that("fits outside the screen and bad arguments are refused by class", {
  data <- dif_profile_data(n = 300)
  fit <- dif_profile_fit(data)
  expect_error(score_tests(fit, alpha = 0), class = "latents_bad_argument")
  expect_error(score_tests(fit, alpha = c(0.05, 0.1)), class = "latents_bad_argument")
  expect_error(score_tests(fit, refit = NA), class = "latents_bad_argument")
  expect_error(score_tests(fit, adjust = "none-such"), class = "latents_bad_argument")
  freed <- dif_class_fit(dif_class_data(), direct_effects = "u2 ~ g")
  expect_error(score_tests(freed), class = "latents_unsupported_fit_statistic")
  full <- quietly(lpa(data, dif_profile_vars, n_profiles = 2, model = "VVV",
                      profile_covariates = c("z", "g"), n_starts = 2, seed = 1))
  expect_error(score_tests(full), class = "latents_unsupported_fit_statistic")
})

test_that("a fit without covariates keeps its local-dependence tests", {
  data <- dif_profile_data(n = 300)
  fit <- quietly(lpa(data, dif_profile_vars, n_profiles = 2, model = "EEI",
                     n_starts = 2, seed = 1))
  tests <- score_tests(fit)
  expect_named(tests, c("class", "indicator_1", "indicator_2", "parameter", "df",
                        "statistic", "p_value", "p_adjusted", "epc", "epc_z"))
  expect_identical(score_tests(fit, alpha = 0.2), tests)
  expect_error(score_tests(fit, refit = TRUE), class = "latents_bad_argument")
  expect_identical(formals(score_tests)$adjust, "BH")
})

test_that("without direct effects few cells are flagged (reported, ten seeds each)", {
  skip_on_cran()
  flag_rate <- function(make, fit_with) {
    screens <- lapply(seq_len(10), function(seed) {
      fit <- fit_with(make(seed = seed, n = 300, effect = 0))
      # A fit the screen refuses (a parameter on its bound, a singular
      # information) is counted and reported, not screened.
      tryCatch(score_tests(fit), latents_unsupported_fit_statistic = function(e) NULL,
               latents_singular_information = function(e) NULL)
    })
    screened <- Filter(Negate(is.null), screens)
    flags <- unlist(lapply(screened, function(screen) screen$flagged))
    unadjusted <- unlist(lapply(screened, function(screen) screen$p_value < 0.05))
    list(refused = length(screens) - length(screened), cells = length(flags),
         flagged = sum(flags), unadjusted = sum(unadjusted))
  }
  profiles <- flag_rate(dif_profile_data, dif_profile_fit)
  classes <- flag_rate(dif_class_data, dif_class_fit)
  message(sprintf(paste(
    "DIF screen under no effect, %s: %d of %d cells flagged (BH 0.05), %d with",
    "unadjusted p < 0.05, %d of 10 fits outside the screen"),
    c("profiles", "classes"), c(profiles$flagged, classes$flagged),
    c(profiles$cells, classes$cells), c(profiles$unadjusted, classes$unadjusted),
    c(profiles$refused, classes$refused)))
  expect_gt(profiles$cells, 0L)
  expect_lt(profiles$flagged / profiles$cells, 0.5)
  if (classes$cells > 0L) expect_lt(classes$flagged / classes$cells, 0.5)
})
