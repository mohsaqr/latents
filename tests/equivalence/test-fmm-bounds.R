# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# Factor mixtures with a parameter at the edge of its range: the parameter is
# held and the standard errors of the others are conditional on it.
#
# Independent code. The likelihood is written from the model's definition (a
# normal mixture with dense covariances; a Gauss-Hermite sum over the factor
# for binary items and counts; helper-factor-mixture-reference.R for the
# two-level model) as a function of the parameters that are not held, the
# held ones fixed at the fit's values. Its Hessian by numDeriv (Richardson
# extrapolation) at the fit's estimates gives the conditional standard
# errors, and its gradient says whether the estimates are a maximum.
#
# lavaan. One profile with a unique variance at zero, bounds = "pos.var".
#
# Mplus 9.1.1 (fixtures/fmm-bounds-mplus.json, written by
# fixtures/make-fmm-bounds-mplus.R from the kit equivalence/fmm-bounds/mplus):
# the count zero throughout a class and the binary item a class always gives,
# where Mplus fixes the intercept or threshold at +-15 itself, and the unique
# variance fixed at the bound (Mplus does not bound a variance).

fb_read <- function(name) {
  utils::read.csv(reference_data(file.path("data", sprintf("fmm-bounds-%s.csv", name))))
}
fb_heywood <- fb_read("heywood")
fb_threshold <- fb_read("threshold")
fb_count <- fb_read("count-zero")
# The first data set of test-fmm-heywood.R: the fourth indicator is nearly the
# second factor itself.
fb_two <- withr::with_seed(1, {
  scores <- MASS::mvrnorm(400, c(0, 0), matrix(c(1, 0.5, 0.5, 1), 2))
  loadings <- cbind(c(0.9, 0.8, 0.7, 0, 0, 0), c(0, 0, 0, 0.98, 0.6, 0.5))
  values <- scores %*% t(loadings) +
    matrix(stats::rnorm(2400), 400) %*% diag(c(0.6, 0.6, 0.6, 0.1, 0.8, 0.8))
  stats::setNames(as.data.frame(values), paste0("y", 1:6))
})
fb_fit <- function(...) {
  quietly(fmm(..., seed = 1),
          c(.multilpa_expected_warnings, "latents_all_starts_boundary", "latents_boundary"))
}

# Conditional errors and the largest derivative, by numDeriv, of a log
# likelihood of the free parameters.
fb_numeric <- function(log_likelihood, at) {
  information <- -numDeriv::hessian(log_likelihood, at)
  list(value = log_likelihood(at), errors = sqrt(diag(solve(information))),
       gradient = max(abs(numDeriv::grad(log_likelihood, at))))
}
fb_mixture <- function(terms, logits) {
  prior <- c(0, logits)
  sum(fmr_log_sum_exp(sweep(terms, 2L, prior - fmr_log_sum_exp(prior), "+")))
}

# ---- continuous indicators --------------------------------------------------

test_that("a unique variance at zero: errors of an independent likelihood (two profiles)", {
  skip_if_not_installed("numDeriv")
  vars <- names(fb_heywood)
  fit <- fb_fit(fb_heywood, vars, n_profiles = 2, n_starts = 8, min_variance = 1e-6,
                boundary = "allow")
  y <- as.matrix(fb_heywood)
  loadings <- subset(as.data.frame(get_results(fit, "loadings")), profile == 1)
  unique_variances <- subset(as.data.frame(get_results(fit, "unique_variances")), profile == 1)
  intercepts <- as.data.frame(get_results(fit, "profiles"))
  probabilities <- as.data.frame(get_results(fit, "profile_probabilities"))
  expect_identical(unique_variances$indicator[unique_variances$boundary], "y1")
  means <- matrix(intercepts$mean[order(intercepts$profile, match(intercepts$indicator, vars))],
                  5L)
  free <- which(!unique_variances$boundary)
  likelihood <- function(theta) {
    theta <- unname(theta)
    variances <- replace(unique_variances$unique_variance, free, exp(theta[5L + seq_along(free)]))
    covariance <- tcrossprod(theta[1:5]) + diag(variances)
    mean <- matrix(theta[10:19], 5L)
    fb_mixture(vapply(1:2, function(k) fmr_log_normal(y, mean[, k], covariance),
                      numeric(nrow(y))), theta[[20L]])
  }
  share <- probabilities$probability[order(probabilities$profile)]
  at <- c(loadings$loading, log(unique_variances$unique_variance[free]), means,
          log(share[[2L]] / share[[1L]]))
  # Column 10 to 19 are the means: 5 loadings and 4 free variances before.
  reference <- fb_numeric(likelihood, at)
  covers <- c("fmm()", "get_results.multilpa()")
  expect_reference(as.numeric(logLik(fit)), reference$value,
                   reference = "independent: dense normal mixture", covers = covers,
                   quantity = "log likelihood with a unique variance at its bound",
                   tolerance = 1e-8)
  expect_lt(reference$gradient, 1e-3)
  expect_reference(loadings$standard_error, reference$errors[1:5],
                   reference = "independent: Hessian of a dense normal mixture (numDeriv)",
                   covers = covers, tolerance = 1e-6, key = loadings$indicator,
                   quantity = "conditional standard errors of the loadings")
  expect_reference(unique_variances$standard_error[free],
                   reference$errors[6:9] * unique_variances$unique_variance[free],
                   reference = "independent: Hessian of a dense normal mixture (numDeriv)",
                   covers = covers, tolerance = 1e-6, key = unique_variances$indicator[free],
                   quantity = "conditional standard errors of the other unique variances")
})

test_that("a singular matrix of factor correlations: errors of factors in a plane", {
  # Three factors whose sample asks for correlations no three variables have.
  # At the bound they lie in a plane: r_ij = cos(a_i - a_j), an ordinary model
  # of two angles.
  skip_if_not_installed("numDeriv")
  vars <- paste0("y", 1:9)
  strength <- c(0.9, 0.8, 0.7, 0.8, 0.9, 0.7, 0.7, 0.8, 0.9)
  wanted <- matrix(c(1, 0.6, -0.4, 0.6, 1, 0.6, -0.4, 0.6, 1), 3L)
  of <- rep(1:3, each = 3L)
  sigma <- tcrossprod(strength) * wanted[of, of]
  diag(sigma) <- strength^2 + 0.5
  data <- withr::with_seed(6, stats::setNames(as.data.frame(
    MASS::mvrnorm(400L, numeric(9L), sigma, empirical = TRUE)), vars))
  fit <- fb_fit(data, vars, n_profiles = 1, n_factors = split(vars, c("a", "b", "c")[of]),
                n_starts = 4, min_variance = 1e-6, boundary = "allow")
  expect_true(fit$boundary)
  expect_true(fit$converged)
  loadings <- as.data.frame(get_results(fit, "loadings"))
  loadings <- loadings[loadings$factor == c("a", "b", "c")[of][match(loadings$indicator, vars)], ]
  loadings <- loadings[match(vars, loadings$indicator), ]
  unique_variances <- as.data.frame(get_results(fit, "unique_variances"))
  table <- as.data.frame(get_results(fit, "factor_covariances"))
  table <- table[table$factor != table$with, ]
  y <- as.matrix(data)
  correlations <- function(angles) {
    turn <- c(0, angles)
    c(cos(turn[1L] - turn[2L]), cos(turn[1L] - turn[3L]), cos(turn[2L] - turn[3L]))
  }
  likelihood <- function(theta) {
    phi <- diag(3L)
    phi[lower.tri(phi)] <- correlations(theta[19:20])
    phi[upper.tri(phi)] <- t(phi)[upper.tri(phi)]
    covariance <- tcrossprod(theta[1:9]) * phi[of, of] + diag(exp(theta[10:18]))
    sum(fmr_log_normal(y, colMeans(y), covariance))
  }
  between <- function(first, second) {
    table$covariance[paste(table$factor, table$with) %in%
                       c(paste(first, second), paste(second, first))]
  }
  first <- acos(between("a", "b"))
  second <- first + acos(between("b", "c"))
  at <- c(loadings$loading, log(unique_variances$unique_variance), first, second)
  # Exactly singular, where the fit keeps the bound of 1e-6: to the maximum.
  best <- stats::optim(at, function(theta) -likelihood(theta), method = "BFGS",
                       control = list(reltol = 1e-15, maxit = 500L))
  reference <- fb_numeric(likelihood, best$par)
  angles <- numDeriv::jacobian(correlations, best$par[19:20])
  covariance <- solve(-numDeriv::hessian(likelihood, best$par))[19:20, 19:20]
  errors <- sqrt(diag(angles %*% covariance %*% t(angles)))
  covers <- c("fmm()", "get_results.multilpa()")
  expect_reference(as.numeric(logLik(fit)), reference$value,
                   reference = "independent: factors in a plane", covers = covers,
                   quantity = "log likelihood with a singular matrix of factor correlations",
                   tolerance = 1e-3)
  expect_reference(c(loadings$standard_error,
                     unique_variances$standard_error / unique_variances$unique_variance),
                   reference$errors[1:18],
                   reference = "independent: factors in a plane (numDeriv)", covers = covers,
                   quantity = "conditional standard errors, singular factor correlations",
                   tolerance = 1e-4, key = c(vars, paste("log unique", vars)))
  expect_reference(vapply(list(c("a", "b"), c("a", "c"), c("b", "c")), function(pair) {
    table$standard_error[paste(table$factor, table$with) %in%
                           c(paste(pair[1L], pair[2L]), paste(pair[2L], pair[1L]))]
  }, numeric(1)), errors, reference = "independent: factors in a plane (numDeriv)",
  covers = covers, quantity = "standard errors of singular factor correlations",
  tolerance = 1e-4, key = c("a b", "a c", "b c"))
})

test_that("a unique variance at zero: lavaan's bounded fit, one profile", {
  skip_without_reference("lavaan")
  vars <- names(fb_two)
  factors <- list(f1 = vars[1:3], f2 = vars[4:6])
  fit <- fb_fit(fb_two, vars, n_profiles = 1, n_factors = factors, n_starts = 6,
                factor_variances = "varying", min_variance = 1e-8)
  model <- "f1 =~ y1 + y2 + y3\nf2 =~ y4 + y5 + y6"
  theirs <- suppressWarnings(lavaan::cfa(model, fb_two, meanstructure = TRUE,
                                         likelihood = "normal", information = "observed",
                                         bounds = "pos.var"))
  estimates <- lavaan::parameterEstimates(theirs)
  at_bound <- subset(estimates, op == "~~" & lhs == rhs & lhs %in% vars & est < 1e-6)$lhs
  # lavaan inverts the information of every parameter, the bounded one
  # included; the conditional errors are those of the model that fixes it.
  fixed <- lavaan::cfa(paste(c(model, sprintf("%s ~~ 1e-8*%s", at_bound, at_bound)),
                             collapse = "\n"), fb_two, meanstructure = TRUE,
                       likelihood = "normal", information = "observed")
  estimates <- lavaan::parameterEstimates(fixed)
  unique_variances <- as.data.frame(get_results(fit, "unique_variances"))
  covers <- c("fmm()", "get_results.multilpa()")
  expect_identical(unique_variances$indicator[unique_variances$boundary], at_bound)
  expect_reference(as.numeric(logLik(fit)), as.numeric(lavaan::fitMeasures(theirs, "logl")), reference = "lavaan",
                   covers = covers, quantity = "log likelihood, a unique variance at zero",
                   tolerance = 1e-4)
  loadings <- subset(as.data.frame(get_results(fit, "loadings")), loading != 0)
  measured <- subset(estimates, op == "=~")
  order <- match(loadings$indicator, measured$rhs)
  expect_reference(loadings$loading, measured$est[order], reference = "lavaan", covers = covers,
                   quantity = "loadings, a unique variance at zero", tolerance = 1e-4,
                   key = loadings$indicator)
  free <- measured$se[order] > 0
  expect_reference(loadings$standard_error[free], measured$se[order][free],
                   reference = "lavaan", covers = covers, tolerance = 1e-4,
                   key = loadings$indicator[free],
                   quantity = "standard errors of the loadings, a unique variance held at zero")
  variances <- subset(estimates, op == "~~" & lhs == rhs & lhs %in% vars)
  order <- match(unique_variances$indicator, variances$lhs)
  inside <- !unique_variances$boundary
  expect_reference(unique_variances$standard_error[inside], variances$se[order][inside],
                   reference = "lavaan", covers = covers, tolerance = 1e-4,
                   key = unique_variances$indicator[inside],
                   quantity = "standard errors of the other unique variances")
})

# ---- binary items and counts ------------------------------------------------

# Log likelihood of one factor behind binary items (logit = loading * f -
# threshold) or counts (log mean = intercept + loading * f), 2 profiles.
fb_items <- function(data, count) {
  rule <- fmr_gauss_hermite(61L)
  y <- as.matrix(data)
  constant <- if (count) -sum(lgamma(y + 1)) else 0
  function(loadings, places, logit) {
    terms <- vapply(1:2, function(k) {
      linear <- outer(rule$nodes, loadings)
      linear <- if (count) sweep(linear, 2L, places[, k], "+") else
        sweep(linear, 2L, places[, k], "-")
      at_nodes <- if (count) {
        sweep(y %*% t(linear), 2L, rowSums(exp(linear)), "-")
      } else y %*% t(stats::plogis(linear, log.p = TRUE)) +
        (1 - y) %*% t(stats::plogis(-linear, log.p = TRUE))
      fmr_log_sum_exp(sweep(at_nodes, 2L, log(rule$weights), "+"))
    }, numeric(nrow(y)))
    fb_mixture(terms, logit) + constant
  }
}
fb_discrete <- list(
  threshold = list(data = fb_threshold, count = FALSE,
                   fit = fb_fit(fb_threshold, names(fb_threshold), n_profiles = 2,
                                categorical = names(fb_threshold), n_starts = 6)),
  count = list(data = fb_count, count = TRUE,
               fit = fb_fit(fb_count, names(fb_count), n_profiles = 2,
                            count = names(fb_count), n_starts = 6)))
fb_covers <- c("fmm()", "get_results.latents_fmm_categorical()")

test_that("a threshold or a count's intercept without a maximum: an independent likelihood", {
  skip_if_not_installed("numDeriv")
  invisible(lapply(names(fb_discrete), function(name) {
    case <- fb_discrete[[name]]
    rows <- as.data.frame(get_results(case$fit, "coefficients"))
    vars <- names(case$data)
    d <- length(vars)
    logit <- startsWith(rows$parameter, "logit")
    loading <- startsWith(rows$parameter, "loading")
    place <- !logit & !loading
    expect_identical(sum(rows$boundary), 1L)
    expect_true(all(rows$boundary <= place))
    # The places are ordered by item within a profile or the reverse: read
    # from the names.
    cell <- function(parameter) {
      c(which(vapply(vars, function(item) grepl(sprintf("\\b%s\\b", item), parameter), TRUE)),
        as.integer(sub(".*profile_([12]).*", "\\1", parameter)))
    }
    cells <- t(vapply(rows$parameter[place], cell, integer(2)))
    items <- vapply(rows$parameter[loading], function(parameter) {
      which(vapply(vars, function(item) grepl(sprintf("\\b%s\\b", item), parameter), TRUE))
    }, integer(1))
    likelihood <- fb_items(case$data, case$count)
    free <- which(!rows$boundary)
    total <- function(theta) {
      all <- replace(rows$estimate, free, theta)
      places <- matrix(0, d, 2L)
      places[cells] <- all[place]
      likelihood(replace(numeric(d), items, all[loading]), places, all[logit])
    }
    reference <- fb_numeric(total, rows$estimate[free])
    expect_reference(as.numeric(logLik(case$fit)), reference$value,
                     reference = "independent: Gauss-Hermite sum over the factor",
                     covers = fb_covers, tolerance = 1e-6,
                     quantity = sprintf("log likelihood, %s at its edge", name))
    expect_lt(reference$gradient, 1e-3)
    expect_reference(rows$standard_error[free], reference$errors,
                     reference = "independent: Hessian of a Gauss-Hermite sum (numDeriv)",
                     covers = fb_covers, tolerance = 1e-5, key = rows$parameter[free],
                     quantity = sprintf("conditional standard errors, %s at its edge", name))
  }))
})

# ---- the structural and the two-level model ---------------------------------

test_that("structural: errors of an independent likelihood with a unique variance held", {
  skip_if_not_installed("numDeriv")
  vars <- names(fb_heywood)
  data <- fb_heywood
  data$x <- withr::with_seed(5, 0.4 * data$y1 + stats::rnorm(nrow(data)))
  fit <- fb_fit(data, vars, n_profiles = 2, factor_regressions = "factor_1 ~ x", n_starts = 6,
                min_variance = 1e-6, boundary = "allow")
  y <- as.matrix(data[vars])
  estimates <- coef(fit)
  value <- function(theta, prefix, places) {
    vapply(places, function(place) {
      theta[[grep(sprintf("^%s\\[.*%s", prefix, place), names(estimates))]]
    }, numeric(1))
  }
  likelihood <- function(theta) {
    loadings <- value(theta, "loading", vars)
    covariance <- tcrossprod(loadings) + diag(exp(value(theta, "log_uniqueness", vars)))
    slope <- value(theta, "factor_regression", "factor_1,x")
    residual <- y - tcrossprod(data$x, slope * loadings)
    terms <- vapply(1:2, function(k) {
      fmr_log_normal(residual, value(theta, "intercept", sprintf("profile_%d,%s", k, vars)),
                     covariance)
    }, numeric(nrow(y)))
    fb_mixture(terms[, 2:1], theta[[grep("^logit", names(estimates))]])
  }
  # The table has the variance itself, coef() its logarithm, and the two
  # their own order.
  natural <- unname(ifelse(startsWith(names(estimates), "log_"), exp(estimates), estimates))
  rows <- as.data.frame(get_results(fit, "coefficients"))
  rows <- rows[match(signif(natural, 8), signif(rows$estimate, 8)), ]
  errors <- unname(sqrt(diag(vcov(fit))))
  free <- which(!is.na(errors))
  expect_identical(rows$boundary, is.na(errors))
  expect_identical(sum(rows$boundary), 1L)
  reference <- fb_numeric(function(theta) likelihood(replace(unname(estimates), free, theta)),
                          unname(estimates)[free])
  covers <- c("fmm()", "vcov.latents_fmm_structural()")
  expect_reference(as.numeric(logLik(fit)), reference$value,
                   reference = "independent: dense normal mixture", covers = covers,
                   tolerance = 1e-8,
                   quantity = "log likelihood, structural, a unique variance at its bound")
  expect_lt(reference$gradient, 1e-3)
  expect_reference(errors[free], reference$errors,
                   reference = "independent: Hessian of a dense normal mixture (numDeriv)",
                   covers = covers, tolerance = 1e-6, key = names(estimates)[free],
                   quantity = "conditional standard errors, structural")
})

test_that("two-level: errors of an independent likelihood with no variance between clusters", {
  skip_if_not_installed("numDeriv")
  data <- withr::with_seed(21, {
    cluster <- rep(1:30, each = 8L)
    f <- stats::rnorm(240L)
    frame <- vapply(c(0.6, 0.5, 0.7), function(loading) {
      own <- loading * f + stats::rnorm(240L, sd = 0.5)
      # Less variance between the clusters than chance gives.
      own - 0.8 * (stats::ave(own, cluster) - mean(own))
    }, numeric(240L))
    stats::setNames(data.frame(cluster, frame), c("cluster", "y1", "y2", "y3"))
  })
  vars <- c("y1", "y2", "y3")
  fit <- fb_fit(data, vars, n_profiles = 1, cluster = "cluster", n_starts = 2)
  estimates <- coef(fit)
  errors <- sqrt(diag(vcov(fit)))
  free <- which(!is.na(errors))
  expect_true("factor_sd.between" %in% names(estimates)[-free])
  total <- function(theta) {
    fmr_two_level_factor_log_likelihood(
      as.matrix(data[vars]), data$cluster,
      fmr_two_level_parameters(replace(estimates, free, theta), vars, 1L, 1L), c(20L, 2L))
  }
  reference <- fb_numeric(total, unname(estimates)[free])
  covers <- c("fmm()", "vcov.latents_fmm_two_level()")
  expect_reference(as.numeric(logLik(fit)), reference$value,
                   reference = "independent: Gauss-Hermite sum over the cluster factor",
                   covers = covers, tolerance = 1e-8,
                   quantity = "log likelihood, two-level, no variance between the clusters")
  expect_lt(reference$gradient, 1e-2)
  expect_reference(unname(errors)[free], reference$errors,
                   reference = "independent: Hessian of a Gauss-Hermite sum (numDeriv)",
                   covers = covers, tolerance = 1e-5, key = names(estimates)[free],
                   quantity = "conditional standard errors, two-level")
})

# ---- Mplus ------------------------------------------------------------------

fb_fixture <- reference_fixture(file.path("fixtures", "fmm-bounds-mplus.json"))
fb_mplus <- jsonlite::fromJSON(file.path("fixtures", "fmm-bounds-mplus.json"))$cases

# The fit's numbers under the fixture's names, for either pairing of the
# classes; the factor's sign is Mplus's.
fb_expect_mplus <- function(rows_of, log_likelihood, case, label, covers, class) {
  invisible(lapply(c("ml", "mlr"), function(estimator) {
    theirs <- case[[estimator]]
    estimates <- unlist(theirs$estimates)
    errors <- unlist(theirs$standard_errors)
    rows <- rows_of(if (estimator == "ml") "observed" else "robust", class)
    rows <- rows[match(names(estimates), rows$name), ]
    loading <- startsWith(rows$name, "loading")
    flip <- sign(sum(rows$estimate[loading] * estimates[loading]))
    rows$estimate[loading] <- flip * rows$estimate[loading]
    held <- rows$boundary
    if (estimator == "ml") {
      expect_reference(log_likelihood, theirs$log_likelihood, reference = "Mplus",
                       covers = covers, tolerance = 2e-4,
                       quantity = sprintf("log likelihood, %s", label))
      # What Mplus fixed is what the fit holds.
      expect_identical(unname(errors == 0), held)
      expect_reference(rows$estimate[!held], unname(estimates)[!held], reference = "Mplus",
                       covers = covers, tolerance = 2e-3, key = rows$name[!held],
                       quantity = sprintf("estimates, %s", label))
    }
    expect_reference(rows$standard_error[!held], unname(errors)[!held], reference = "Mplus",
                     covers = covers, tolerance = 2e-3, key = rows$name[!held],
                     quantity = sprintf("%s standard errors, %s", toupper(estimator), label))
    expect_true(all(is.na(rows$standard_error[held])))
  }))
}

test_that("Mplus: a threshold it fixes, a count's intercept it fixes", {
  invisible(lapply(names(fb_discrete), function(name) {
    case <- fb_mplus[[c(threshold = "threshold", count = "count-zero")[[name]]]]
    fit <- fb_discrete[[name]]$fit
    vars <- names(fb_discrete[[name]]$data)
    rows_of <- function(type, first) {
      rows <- as.data.frame(get_results(fit, "coefficients", vcov_type = type))
      # Mplus's class 1 is profile `first`; its last class is the reference.
      profile <- ifelse(rows$profile == first, 1L, 2L)
      logit <- rows$block == "logit"
      rows$name <- ifelse(logit, "logit.1", ifelse(
        rows$block == "loading", paste0("loading.", rows$indicator),
        sprintf("place.%d.%s", profile, rows$indicator)))
      rows$estimate[logit & first == 1L] <- -rows$estimate[logit & first == 1L]
      rows
    }
    # The classes are paired by the thresholds.
    estimates <- unlist(case$ml$estimates)
    apart <- vapply(1:2, function(first) {
      rows <- rows_of("observed", first)
      rows <- rows[startsWith(rows$name, "place") & !rows$boundary, ]
      sum(abs(rows$estimate - estimates[rows$name]))
    }, numeric(1))
    fb_expect_mplus(rows_of, as.numeric(logLik(fit)), case, sprintf("%s at its edge", name),
                    fb_covers, which.min(apart))
  }))
})

test_that("Mplus: the unique variance fixed at the bound the fit holds it at", {
  vars <- names(fb_heywood)
  fit <- fb_fit(fb_heywood, vars, n_profiles = 2, n_starts = 8, min_variance = 1e-6,
                boundary = "allow")
  case <- fb_mplus[["heywood-fixed"]]
  estimates <- unlist(case$ml$estimates)
  means <- as.data.frame(get_results(fit, "profiles"))
  first <- which.min(vapply(1:2, function(profile) {
    own <- means[means$profile == profile, ]
    sum(abs(own$mean - estimates[paste0("place.1.", own$indicator)]))
  }, numeric(1)))
  # The logit's error is not in a table of the fit: loadings, means and
  # unique variances are compared.
  rows_of <- function(type, first) {
    of <- function(table) as.data.frame(get_results(fit, table, vcov_type = type))
    loadings <- of("loadings")
    variances <- of("unique_variances")
    means <- as.data.frame(parameter_inference(fit, vcov_type = type))
    means <- means[means$parameter == "mean", ]
    keep <- loadings$profile == 1L
    free <- variances$profile == 1L & !variances$boundary
    rbind(
      data.frame(name = paste0("loading.", loadings$indicator), estimate = loadings$loading,
                 standard_error = loadings$standard_error)[keep, ],
      data.frame(name = paste0("unique.", variances$indicator),
                 estimate = variances$unique_variance,
                 standard_error = variances$standard_error)[free, ],
      data.frame(name = sprintf("place.%d.%s",
                                ifelse(means$outcome == paste0("profile_", first), 1L, 2L),
                                means$term),
                 estimate = means$estimate, standard_error = means$standard_error)) |>
      cbind(boundary = FALSE)
  }
  case[c("ml", "mlr")] <- lapply(case[c("ml", "mlr")], function(run) {
    run$estimates$logit.1 <- run$standard_errors$logit.1 <- NULL
    run
  })
  # The tables carry n / (n - 1) in the robust variance, Mplus does not.
  robust <- rows_of
  rows_of <- function(type, first) {
    rows <- robust(type, first)
    if (type == "robust") {
      n <- nrow(fb_heywood)
      rows$standard_error <- rows$standard_error * sqrt((n - 1) / n)
    }
    rows
  }
  fb_expect_mplus(rows_of, as.numeric(logLik(fit)), case, "a unique variance held at 1e-6",
                  c("fmm()", "get_results.multilpa()"), first)
})

test_that("a middle answer nobody in a profile gives: both thresholds have one error", {
  skip_if_not_installed("numDeriv")
  data <- fb_read("middle")
  vars <- names(data)
  fit <- fb_fit(data, vars, n_profiles = 2, ordinal = "o", categorical = vars[-1L],
                ordinal_model = "cumulative", n_starts = 6)
  thresholds <- as.data.frame(get_results(fit, "thresholds"))
  met <- thresholds$profile[thresholds$boundary]
  expect_identical(thresholds$indicator[thresholds$boundary], "o")
  expect_identical(thresholds$cut[thresholds$boundary], 2L)
  # The profile that never gives the answer is Mplus's class 1.
  place <- \(rows) sprintf("place.%d.%s%s", ifelse(rows$profile == met, 1L, 2L), rows$indicator,
                          ifelse(rows$indicator == "o", paste0(".", rows$cut), ""))
  measured <- function(type) {
    thresholds <- as.data.frame(get_results(fit, "thresholds", vcov_type = type))
    loadings <- as.data.frame(get_results(fit, "loadings", vcov_type = type))
    loadings <- loadings[loadings$profile == 1L, ]
    data.frame(name = c(paste0("loading.", loadings$indicator), place(thresholds)),
               estimate = c(loadings$loading, thresholds$threshold),
               error = c(loadings$standard_error, thresholds$standard_error))
  }
  rows <- measured("observed")
  # The likelihood in which that profile's middle and upper answers are one
  # category, with one threshold.
  rule <- fmr_gauss_hermite(61L)
  y <- as.matrix(data)
  merged <- c(paste0("loading.", vars), "place.1.o.1", paste0("place.1.", vars[-1L]),
              "place.2.o.1", "place.2.o.2", paste0("place.2.", vars[-1L]))
  total <- function(theta) {
    names(theta) <- c(merged, "logit")
    linear <- outer(rule$nodes, theta[paste0("loading.", vars)])
    terms <- vapply(1:2, function(k) {
      above <- \(place) stats::plogis(linear[, 1L] - theta[[place]])
      ordinal <- if (k == 1L) {
        cbind(1 - above("place.1.o.1"), 0, above("place.1.o.1"))
      } else cbind(1 - above("place.2.o.1"), above("place.2.o.1") - above("place.2.o.2"),
                   above("place.2.o.2"))
      binary <- sweep(linear[, -1L], 2L, theta[paste0("place.", k, ".", vars[-1L])])
      at_nodes <- t(log(ordinal))[y[, 1L], ] +
        y[, -1L] %*% t(stats::plogis(binary, log.p = TRUE)) +
        (1 - y[, -1L]) %*% t(stats::plogis(-binary, log.p = TRUE))
      # A class that cannot give the answer has no share of the person.
      at_nodes[!is.finite(at_nodes)] <- -1e6
      fmr_log_sum_exp(sweep(at_nodes, 2L, log(rule$weights), "+"))
    }, numeric(nrow(y)))
    fb_mixture(terms, theta[["logit"]])
  }
  share <- as.data.frame(get_results(fit, "profile_probabilities"))$probability
  start <- c(rows$estimate[match(merged, rows$name)], log(share[-met] / share[met]))
  settled <- stats::optim(start, total, method = "BFGS",
                          control = list(fnscale = -1, reltol = 1e-15, maxit = 500))
  reference <- fb_numeric(total, settled$par)
  expect_reference(as.numeric(logLik(fit)), reference$value,
                   reference = "independent: Gauss-Hermite sum over the factor",
                   covers = fb_covers, tolerance = 1e-3,
                   quantity = "log likelihood, two answers merged in a profile")
  theirs <- stats::setNames(reference$errors, c(merged, "logit"))
  theirs <- c(theirs, place.1.o.2 = theirs[["place.1.o.1"]])
  expect_reference(rows$error, unname(theirs[rows$name]),
                   reference = "independent: Hessian of a Gauss-Hermite sum (numDeriv)",
                   covers = fb_covers, tolerance = 1e-4, key = rows$name,
                   quantity = "standard errors, two answers merged in a profile")
  case <- fb_mplus[["middle"]]
  expect_reference(as.numeric(logLik(fit)), case$ml$log_likelihood, reference = "Mplus",
                   covers = fb_covers, tolerance = 1e-3,
                   quantity = "log likelihood, a middle answer nobody gives")
  invisible(lapply(c(ml = "observed", mlr = "robust"), function(type) {
    theirs <- case[[if (type == "observed") "ml" else "mlr"]]
    rows <- measured(type)
    expect_reference(rows$estimate, unname(unlist(theirs$estimates)[rows$name]),
                     reference = "Mplus", covers = fb_covers, tolerance = 2e-3, key = rows$name,
                     quantity = sprintf("estimates, a middle answer nobody gives (%s)", type))
    expect_reference(rows$error, unname(unlist(theirs$standard_errors)[rows$name]),
                     reference = "Mplus", covers = fb_covers, tolerance = 2e-3, key = rows$name,
                     quantity = sprintf("%s standard errors, a middle answer nobody gives", type))
  }))
})
