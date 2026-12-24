# Parameters of a factor mixture at the edge of their range
# (R/factor-mixture-bounds.R): one rule in the four engines. The parameter is
# named, held and has no standard error; the others have theirs conditional on
# it; `converged` says whether the maximum was reached. The errors against
# Mplus, lavaan and independent likelihoods: tests/equivalence/test-fmm-bounds.R.

# The fit and every condition it raised.
bounds_caught <- function(expr) {
  conditions <- list()
  value <- withCallingHandlers(expr, warning = function(condition) {
    conditions[[length(conditions) + 1L]] <<- condition
    invokeRestart("muffleWarning")
  })
  list(fit = value, conditions = conditions)
}
bounds_of_class <- function(found, class) {
  Filter(function(condition) inherits(condition, class), found$conditions)
}
# What holds of every fit with a parameter at the edge.
bounds_expect_rule <- function(found, table = "coefficients", error = "standard_error") {
  fit <- found$fit
  raised <- bounds_of_class(found, "latents_boundary")
  expect_length(raised, 1L)
  expect_s3_class(raised[[1L]]$parameters, "data.frame")
  expect_true(fit$converged)
  expect_true(fit$boundary)
  expect_true(.latents_boundary_active(fit))
  expect_output(print(fit), "edge of (its|their) range")
  rows <- get_results(fit, table)
  expect_true(any(rows$boundary))
  expect_true(all(is.na(rows[[error]][rows$boundary])))
  expect_true(all(is.finite(rows[[error]][!rows$boundary]) & rows[[error]][!rows$boundary] > 0))
  covariance <- vcov(fit)
  held <- is.na(diag(covariance))
  expect_true(any(held))
  # Not positive definite only as far as the proportions sum to one.
  values <- eigen(covariance[!held, !held], symmetric = TRUE, only.values = TRUE)$values
  expect_gt(min(values), -1e-10 * max(values))
  # Errors are not made of the tables of a fit elsewhere.
  invisible(raised[[1L]]$parameters)
}

# One factor of five indicators in two profiles; the first two share more than
# the factor gives them, so the first one's own variance has its maximum below
# zero.
bounds_continuous <- withr::with_seed(11, {
  n <- 400L
  z <- stats::rbinom(n, 1L, 0.5)
  f <- stats::rnorm(n)
  own <- 0.6 * stats::rnorm(n)
  data.frame(y1 = f + 3 * z + 0.5 * own, y2 = 0.8 * f - 2 * z + own,
             y3 = 0.7 * f + 2.5 * z + 0.7 * stats::rnorm(n), y4 = 0.6 * f + 0.8 * stats::rnorm(n),
             y5 = 0.5 * f + z + 0.9 * stats::rnorm(n), x = 0.4 * f + stats::rnorm(n))
})
bounds_vars <- paste0("y", 1:5)

test_that("the phrases name each parameter by indicator, factor and profile", {
  rows <- rbind(
    .latents_bound_rows("unique variance", 2L, "y1", estimate = 1e-6),
    .latents_bound_rows("loading", 0L, "y1", "factor_1", 0.5, edge = FALSE),
    .latents_bound_rows("factor variance", NA, factor = "within", estimate = 1e-4))
  expect_identical(.latents_bound_phrases(rows), c(
    "the unique variance of `y1` in profile 2 (1e-06)",
    "the loading of `y1` on factor_1 in every profile (0.5)",
    "the factor variance of within (1e-04)"))
  sentence <- .latents_bound_sentence(rows)
  expect_match(sentence, "nor has 1 other parameter that depends on them", fixed = TRUE)
  expect_match(sentence, "conditional", fixed = TRUE)
  expect_match(.latents_bound_sentence(rows, FALSE), "other parameters have no standard errors")
  many <- .latents_bound_rows("probability", 1:9, estimate = rep(0, 9))
  expect_match(.latents_bound_sentence(many), "3 more", fixed = TRUE)
  expect_identical(nrow(.latents_bound_rows()), 0L)
  expect_silent(.latents_bound_warning(.latents_bound_rows()))
  expect_silent(.latents_bound_print(.latents_bound_rows()))
})

test_that("a negative variance has no standard error, not one of zero", {
  expect_identical(.latents_errors_of(c(a = 4, b = -1, c = NA, d = -1e-16)),
                   c(a = 2, b = NA, c = NA, d = 0))
})

test_that("a start that ended higher without converging is said, by class", {
  expect_warning(
    above <- .latents_passed_over(c(-10, -8, NA, -7), c(TRUE, FALSE, FALSE, FALSE),
                                  c(TRUE, TRUE, TRUE, FALSE), -10, 1e-3),
    class = "latents_no_converge")
  expect_identical(above, -8)
  expect_silent(none <- .latents_passed_over(c(-10, -10.0001, -12), c(TRUE, FALSE, FALSE),
                                             rep(TRUE, 3), -10, 1e-3))
  expect_identical(none, NA_real_)
})

test_that("the thresholds beside empty categories are found", {
  # An end category: its own threshold; two of them: both.
  expect_identical(.fmc_dead_cuts(c(0, 0.4, 0.6), TRUE)$held, 1L)
  expect_identical(.fmc_dead_cuts(c(0.4, 0.6, 0), TRUE)$held, 2L)
  expect_identical(.fmc_dead_cuts(c(0.4, 0.6, 0, 0), TRUE)$held, 2:3)
  # One inside: the upper of the two that meet, tied to the lower; in the
  # adjacent model both are at an infinity.
  expect_identical(.fmc_dead_cuts(c(0.4, 0, 0.6), TRUE),
                   list(held = 2L, named = integer(), tied = 2L))
  expect_identical(.fmc_dead_cuts(c(0.4, 0, 0.6), FALSE),
                   list(held = 1L, named = 1:2, tied = integer()))
  expect_identical(.fmc_dead_cuts(c(0.4, 0.2, 0.4), TRUE),
                   list(held = integer(), named = integer(), tied = integer()))
})

test_that("continuous: a unique variance at zero is held, the others keep their errors", {
  found <- bounds_caught(fmm(bounds_continuous, bounds_vars, n_profiles = 2, n_starts = 6,
                             seed = 1, boundary = "allow"))
  rows <- bounds_expect_rule(found, "unique_variances")
  expect_identical(unique(rows$indicator[rows$edge]), "y1")
  loadings <- get_results(found$fit, "loadings")
  expect_true(all(is.finite(loadings$standard_error)))
  expect_false(any(loadings$boundary))
  robust <- get_results(found$fit, "unique_variances", vcov_type = "robust")
  expect_identical(is.na(robust$standard_error), robust$boundary)
  compared <- compare_models(two = found$fit, one = bounds_caught(
    fmm(bounds_continuous, bounds_vars, n_profiles = 1, n_starts = 1, seed = 1))$fit)
  expect_true(compared$boundary[[1L]])
})

test_that("two factors that are one: the correlation is taken to one and held", {
  # EM alone stops with the correlation at 0.9999 and scores far from zero.
  # The indicators of different factors share more than those of one factor.
  data <- withr::with_seed(13, {
    f <- stats::rnorm(300L)
    own <- 0.7 * matrix(stats::rnorm(1500L), 300L)
    own[, 4:5] <- own[, 4:5] + 0.5 * own[, 1:2]
    stats::setNames(as.data.frame(tcrossprod(f, c(1.2, 1, 1.1, 1, 0.8)) + own), bounds_vars)
  })
  fit_with <- function(...) {
    bounds_caught(fmm(data, bounds_vars, n_profiles = 1, seed = 1, n_starts = 4,
                      factor_variances = "varying", boundary = "allow", ...))
  }
  found <- fit_with(n_factors = list(first = bounds_vars[1:3], second = bounds_vars[4:5]))
  rows <- bounds_expect_rule(found, "factor_covariances")
  expect_identical(rows$parameter, "correlation")
  expect_length(bounds_of_class(found, "latents_unconverged"), 0L)
  one <- fit_with(n_factors = list(only = bounds_vars))$fit
  # The same model, one factor, but for the `min_variance` the bound leaves.
  expect_equal(found$fit$log_likelihood, one$log_likelihood, tolerance = 1e-7)
  loadings <- get_results(found$fit, "loadings")
  single <- get_results(one, "loadings")
  own <- loadings$factor == "first" & loadings$indicator %in% bounds_vars[2:3]
  expect_equal(loadings$standard_error[own], single$standard_error[2:3], tolerance = 1e-4)
})

test_that("correlated factors of a list that are one: the correlation is held", {
  # A sample whose covariances ask for a correlation of 1.1.
  strength <- c(0.9, 0.8, 0.7, 0.8, 0.7)
  apart <- outer(1:5 > 3, 1:5 > 3, `!=`)
  sigma <- tcrossprod(strength) * ifelse(apart, 1.1, 1) + diag(0.5, 5L)
  data <- withr::with_seed(4, stats::setNames(as.data.frame(
    MASS::mvrnorm(300L, numeric(5L), sigma, empirical = TRUE)), bounds_vars))
  fit_with <- function(factors) {
    bounds_caught(fmm(data, bounds_vars, n_profiles = 1, n_factors = factors, seed = 1,
                      n_starts = 3, boundary = "allow"))
  }
  found <- fit_with(list(first = bounds_vars[1:3], second = bounds_vars[4:5]))
  raised <- bounds_of_class(found, "latents_boundary")
  expect_length(raised, 1L)
  expect_identical(raised[[1L]]$parameters$parameter, "correlation")
  expect_true(found$fit$converged)
  expect_true(found$fit$boundary)
  one <- fit_with(list(only = bounds_vars))$fit
  # Short of it by what the bound leaves the second factor (`min_variance`).
  expect_equal(found$fit$log_likelihood, one$log_likelihood, tolerance = 1e-7)
  # The unit variances are no estimates, and at no edge.
  table <- get_results(found$fit, "factor_covariances")
  expect_identical(table$boundary, table$factor != table$with)
  expect_true(all(is.na(table$standard_error)))
  # The same model: one factor.
  loadings <- get_results(found$fit, "loadings")
  own <- (loadings$factor == "first") == (loadings$indicator %in% bounds_vars[1:3])
  expect_equal(loadings$loading[own], get_results(one, "loadings")$loading, tolerance = 1e-4)
  expect_equal(loadings$standard_error[own], get_results(one, "loadings")$standard_error,
               tolerance = 1e-4)
})

test_that("the constraints of the unique variances hold where a bound acts", {
  data <- bounds_continuous
  high <- data$y3 > 1.2
  data[high, bounds_vars] <- data[high, bounds_vars] * 1.3
  # The bound a little above the smallest variance of the fit without it.
  variances <- function(model) {
    fit_at <- function(...) {
      bounds_caught(fmm(data, bounds_vars, n_profiles = 2, variance_model = model,
                        n_starts = 4, seed = 1, boundary = "allow", ...))$fit
    }
    of <- function(fit) {
      table <- get_results(fit, "unique_variances")
      vapply(1:2, function(k) table$unique_variance[table$profile == k], numeric(5L))
    }
    bound <- 1.1 * min(of(fit_at(min_variance = 1e-6)))
    if (bound < 0.05) bound <- 0.05
    fit <- fit_at(min_variance = bound)
    expect_true(fit$boundary, info = model)
    expect_true(fit$converged, info = model)
    expect_equal(min(of(fit)), bound, tolerance = 1e-6, info = model)
    of(fit)
  }
  volume <- variances("equal_volume")
  expect_equal(sum(log(volume[, 1L])), sum(log(volume[, 2L])), tolerance = 1e-8)
  ratio <- variances("proportional")
  expect_equal(diff(range(log(ratio[, 1L] / ratio[, 2L]))), 0, tolerance = 1e-8)
})

test_that("structural: a unique variance at zero is held and the fit has converged", {
  found <- bounds_caught(fmm(bounds_continuous, bounds_vars, n_profiles = 2,
                             factor_regressions = "factor_1 ~ x", n_starts = 6, seed = 1,
                             boundary = "allow"))
  rows <- bounds_expect_rule(found)
  expect_identical(unique(rows$indicator[rows$edge]), "y1")
  regressions <- get_results(found$fit, "factor_regressions")
  expect_true(all(is.finite(regressions$standard_error)))
})

bounds_counts <- withr::with_seed(3, {
  n <- 600L
  z <- stats::rbinom(n, 1L, 0.4) + 1
  f <- stats::rnorm(n)
  data.frame(c1 = stats::rpois(n, ifelse(z == 1, 0, exp(1 + 0.4 * f))),
             c2 = stats::rpois(n, exp(c(0.2, 1.6)[z] + 0.4 * f)),
             c3 = stats::rpois(n, exp(c(1.5, 0.3)[z] + 0.4 * f)),
             c4 = stats::rpois(n, exp(c(0.3, 1.2)[z] + 0.4 * f)))
})

test_that("categorical: a count of zero throughout a profile", {
  found <- bounds_caught(fmm(bounds_counts, names(bounds_counts), n_profiles = 2,
                             count = names(bounds_counts), n_starts = 3, seed = 1))
  rows <- bounds_expect_rule(found)
  expect_identical(rows$parameter, "count mean")
  expect_identical(rows$indicator, "c1")
  expect_lte(rows$estimate, 1e-6)
  means <- get_results(found$fit, "count_means")
  expect_identical(sum(means$boundary), 1L)
  expect_identical(is.na(means$standard_error), means$boundary)
})

test_that("categorical: an answer a whole profile gives", {
  data <- withr::with_seed(5, {
    n <- 800L
    z <- stats::rbinom(n, 1L, 0.5)
    f <- stats::rnorm(n)
    frame <- as.data.frame(vapply(1:5, function(item) {
      as.integer(0.9 * f + 1.5 * z * (-1)^item > stats::rlogis(n))
    }, integer(n)))
    names(frame) <- paste0("u", 1:5)
    frame$u1[z == 1] <- 1L
    frame
  })
  found <- bounds_caught(fmm(data, names(data), n_profiles = 2, categorical = names(data),
                             n_starts = 3, seed = 1))
  rows <- bounds_expect_rule(found)
  expect_identical(rows$parameter[rows$edge], "threshold")
  expect_identical(rows$indicator[rows$edge], "u1")
  responses <- get_results(found$fit, "responses")
  # Both answers: one has probability one, the other zero.
  expect_identical(sum(responses$boundary), 2L)
  expect_identical(is.na(responses$standard_error), responses$boundary)
  robust <- get_results(found$fit, "coefficients", vcov_type = "robust")
  expect_identical(is.na(robust$standard_error), robust$boundary)
})

bounds_clustered <- withr::with_seed(21, {
  cluster <- rep(1:40, each = 10L)
  z <- stats::rbinom(400L, 1L, 0.5)
  f <- stats::rnorm(400L)
  # No variance between the clusters beyond that of their members.
  frame <- data.frame(cluster, y1 = 2 * z + 0.6 * f + stats::rnorm(400L, sd = 0.5),
                      y2 = 1.5 * z + 0.5 * f + stats::rnorm(400L, sd = 0.5),
                      y3 = 1.8 * z + 0.7 * f + stats::rnorm(400L, sd = 0.5))
  # The clusters' means of a normal variable are held to be equal.
  frame[paste0("y", 1:3)] <- lapply(frame[paste0("y", 1:3)], function(y) {
    y - 0.8 * (stats::ave(y, cluster) - mean(y))
  })
  frame
})

test_that("two-level: a factor without variance between the clusters", {
  found <- bounds_caught(fmm(bounds_clustered, paste0("y", 1:3), n_profiles = 2,
                             intercepts = "equal", cluster = "cluster", n_starts = 4, seed = 1))
  rows <- bounds_expect_rule(found, "factor_variances", "std_error")
  expect_true("between" %in% rows$factor[rows$edge])
  expect_lt(found$fit$max_score, 1e-3)
  expect_true(all(c("converged", "boundary") %in%
                    names(compare_models(a = found$fit, b = found$fit))))
})

test_that("two-level: converged is the score's verdict, and withholds the errors", {
  found <- bounds_caught(fmm(bounds_clustered, paste0("y", 1:3), n_profiles = 2,
                             intercepts = "equal", cluster = "cluster", n_starts = 4, seed = 1))
  short <- found$fit
  short$converged <- FALSE
  expect_error(vcov(short), class = "latents_no_converge")
  expect_true(all(is.na(get_results(short, "coefficients")$std_error)))
})

test_that("two-level: a threshold is followed to its bound only where the likelihood allows", {
  spec <- .ftl_spec(c("a", "b"), "binary", 1L, 2L, "varying", "equal")
  bounds <- .ftl_bounds(spec, 1e-4)
  theta <- stats::setNames(replace(numeric(spec$n), 2:3, c(-9, 9)), spec$names)
  # Flat in the second coordinate, a maximum inside in the third.
  value <- function(at) -(at[[3L]] - 9)^2 - exp(at[[2L]])
  moved <- .ftl_follow(spec, theta, bounds, value)
  expect_identical(moved[[2L]], -15)
  expect_identical(moved[[3L]], 9)
})

# A stored fit of two profiles with their numbers exchanged. Starts that end at
# the same maximum differ in the last digits, so another start, with the
# profiles in the other order, can be the reported one on another machine.
bounds_exchanged <- function(stored) {
  other <- c(profile_1 = "profile_2", profile_2 = "profile_1")
  renamed <- function(x) {
    at <- regmatches(x, regexpr("profile_[12]", x))
    regmatches(x, regexpr("profile_[12]", x)) <- unname(other[at])
    x
  }
  # The logit against the other profile has the other sign, and its name.
  moved <- function(names) ifelse(startsWith(names, "logit"), names, renamed(names))
  names <- names(stored$coef)
  sign <- ifelse(startsWith(names, "logit"), -1, 1)
  at <- match(names, moved(names))
  stored$coef <- stats::setNames((stored$coef * sign)[at], names)
  covariance <- (stored$vcov * outer(sign, sign))[at, at]
  dimnames(covariance) <- dimnames(stored$vcov)
  stored$vcov <- covariance
  stored$tables <- lapply(stored$tables, function(table) {
    if (!any(c("profile", "outcome") %in% names(table)) || nrow(table) == 0L) return(table)
    logit <- startsWith(table[["parameter"]] %||% rep("", nrow(table)), "logit")
    new <- table
    if (!is.null(table$profile)) new$profile[!logit] <- 3L - table$profile[!logit]
    words <- names(table)[vapply(table, is.character, TRUE)]
    new[words] <- lapply(table[words], \(x) ifelse(logit, x, renamed(x)))
    if (any(logit)) {
      new[logit, c("estimate", "statistic")] <- -table[logit, c("estimate", "statistic")]
      new[logit, c("conf_low", "conf_high")] <- -table[logit, c("conf_high", "conf_low")]
    }
    keys <- intersect(c("group_class", "level", "outcome", "term", "profile", "indicator",
                        "factor", "with", "category", "cut", "parameter"), names(table))
    key <- function(x) do.call(paste, c(x[keys], sep = "|"))
    new <- new[match(key(table), key(new)), ]
    attr(new, "row.names") <- attr(table, "row.names")
    new
  })
  # With equal intercepts the factor is scaled in the first profile, so these
  # tables are another form of the coefficients, which are compared.
  if (identical(stored$arguments$intercepts, "equal")) {
    stored$tables[c("loadings", "factor_covariances", "intercepts")] <- NULL
  }
  stored
}

test_that("away from a bound nothing is held, named or changed", {
  fits <- readRDS(test_path("fixtures", "fmm-away-from-bounds.rds"))
  # Exchanged twice, a stored fit is itself.
  same <- fits$counts
  expect_equal(bounds_exchanged(bounds_exchanged(same)), same)
  invisible(lapply(names(fits), function(name) {
    stored <- fits[[name]]
    fit <- do.call(fmm, stored$arguments)
    shares <- get_results(fit, "profile_probabilities")$probability
    kept <- stored$tables$profile_probabilities$probability
    if (length(kept) == 2L && abs(shares[1L] - kept[2L]) < abs(shares[1L] - kept[1L])) {
      # The profiles of a two-level fit are numbered by size.
      expect_false(name == "two_level")
      stored <- bounds_exchanged(stored)
    }
    expect_false(fit$boundary, info = name)
    expect_identical(nrow(.latents_fmm_bounds(fit)), 0L, info = name)
    expect_equal(fit$log_likelihood, stored$log_likelihood, tolerance = 1e-9, info = name)
    expect_equal(coef(fit), stored$coef, tolerance = 1e-5, info = name)
    expect_equal(vcov(fit), stored$vcov, tolerance = 1e-5, info = name)
    invisible(lapply(names(stored$tables), function(table) {
      now <- as.data.frame(get_results(fit, table))
      expect_equal(now[names(stored$tables[[table]])], stored$tables[[table]],
                   tolerance = 1e-5, info = paste(name, table))
      if ("boundary" %in% names(now)) expect_false(any(now$boundary), info = name)
    }))
  }))
})

test_that("an estimate goes to its bound only where that costs no likelihood", {
  # Flat towards +infinity in the first coordinate, a maximum at 8 in the second.
  value <- function(theta) stats::plogis(theta[[1L]], log.p = TRUE) - (theta[[2L]] - 8)^2 / 1e4
  to <- function(coordinate) function(theta) replace(theta, coordinate, 15)
  expect_identical(.latents_follow_bound(c(9, 8), list(to(1L), to(2L)), value), c(15, 8))
  # Two coordinates that only count together move together.
  sum_only <- function(theta) -(theta[[1L]] + theta[[2L]])^2
  apart <- function(theta) c(15, -15)
  expect_identical(.latents_follow_bound(c(9, -9), list(to(1L), apart), sum_only), c(15, -15))
  expect_identical(.latents_follow_bound(c(9, 8), list(), value), c(9, 8))
  # A likelihood that cannot be computed at the bound leaves the estimate.
  expect_identical(.latents_follow_bound(c(9, 8), list(to(1L)), function(theta) {
    if (theta[[1L]] == 15) NaN else 0
  }), c(9, 8))
})

test_that("two factors of binary items that are one: one factor's errors", {
  items <- paste0("u", 1:6)
  data <- withr::with_seed(8, {
    f <- stats::rnorm(500L)
    # Pairs of items of different factors share more than the factor.
    pair <- matrix(stats::rnorm(1500L), 500L)[, c(1:3, 1:3)]
    stats::setNames(as.data.frame(
      1L * (1.2 * f + 0.9 * pair + matrix(stats::rlogis(3000L), 500L) > 0.2)), items)
  })
  fit_with <- function(factors, ...) {
    bounds_caught(fmm(data, items, n_profiles = 1, n_factors = factors, categorical = items,
                      n_starts = 2, n_screen = 4, seed = 1, ...))
  }
  one <- fit_with(1)$fit
  single <- get_results(one, "loadings")
  apart <- list(f = items[1:3], g = items[4:6])
  found <- fit_with(apart)
  raised <- bounds_of_class(found, "latents_boundary")
  expect_length(raised, 1L)
  expect_identical(raised[[1L]]$parameters$parameter, "correlation")
  expect_true(found$fit$converged)
  # The correlation is held a hair below one (`min_variance`).
  expect_equal(found$fit$log_likelihood, one$log_likelihood, tolerance = 1e-6)
  rows <- get_results(found$fit, "coefficients")
  expect_identical(rows$block[rows$boundary], "factor_covariance")
  expect_identical(is.na(rows$standard_error), rows$boundary)
  own <- get_results(found$fit, "loadings")
  own <- own[match(items, own$indicator), ]
  expect_equal(own$loading, single$loading, tolerance = 1e-3)
  expect_equal(own$standard_error, single$standard_error, tolerance = 1e-3)
  covariances <- get_results(found$fit, "factor_covariances")
  expect_identical(covariances$boundary, covariances$factor != covariances$with)
  # Free variances and reference loadings: the same model again.
  free <- fit_with(apart, factor_variances = "varying")
  expect_length(bounds_of_class(free, "latents_boundary"), 1L)
  expect_true(free$fit$converged)
  expect_equal(free$fit$log_likelihood, one$log_likelihood, tolerance = 1e-6)
  rows <- get_results(free$fit, "coefficients")
  expect_identical(rows$block[rows$boundary], "factor_covariance")
  expect_identical(is.na(rows$standard_error), rows$boundary)
  # The variance of the first factor is the square of its first loading.
  first <- which(rows$block == "factor_variance" & rows$factor == "f")
  expect_equal(rows$standard_error[first], 2 * single$standard_error[1L] / single$loading[1L],
               tolerance = 1e-3)
})

test_that("a threshold that meets the one before it has that one's standard error", {
  # Profile 1 never gives the middle answer of `o`.
  data <- withr::with_seed(4, {
    n <- 800L
    first <- stats::rbinom(n, 1, 0.5) == 1
    f <- stats::rnorm(n)
    item <- function(shift) as.integer(f + ifelse(first, shift, -shift) + stats::rlogis(n) > 0)
    data.frame(o = ifelse(first, 1L + 2L * item(0.3), 1L + item(-0.4) + item(0.6)),
               u1 = item(1.8), u2 = item(1.7), u3 = item(-1.8), u4 = item(1.6))
  })
  found <- bounds_caught(fmm(data, names(data), n_profiles = 2, ordinal = "o",
                             categorical = names(data)[-1L], ordinal_model = "cumulative",
                             n_starts = 4, seed = 1))
  expect_true(found$fit$converged)
  rows <- get_results(found$fit, "thresholds")
  rows <- rows[rows$indicator == "o", ]
  met <- rows$profile[rows$boundary]
  expect_length(met, 1L)
  pair <- rows[rows$profile == met, ]
  expect_identical(pair$boundary, c(FALSE, TRUE))
  expect_true(all(is.finite(pair$standard_error)))
  expect_equal(pair$standard_error[2L], pair$standard_error[1L], tolerance = 1e-6)
  variances <- diag(vcov(found$fit))
  expect_false(anyNA(variances))
  # The middle and the upper answers merged in that profile: a binary item is
  # the same model there, so its threshold and error are the same.
  spec <- found$fit$spec
  index <- spec$threshold_index[[1L]][met, ]
  covariance <- vcov(found$fit)
  expect_equal(covariance[index[2L], ], covariance[index[1L], ], tolerance = 1e-6)
  expect_length(bounds_of_class(found, "latents_boundary"), 1L)
})
