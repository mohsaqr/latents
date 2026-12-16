# Separation effect sizes, get_results(fit, "separation") (BEY-02). Design,
# references and tolerances: equivalence/separation-effect-sizes/README.md,
# written before any comparison. The estimates are checked against the closed
# form computed here from the profile and covariance tables, the standard
# errors and intervals against a numDeriv delta method on a map from coef()
# written here, and the intervals roughly against a bootstrap.

skip_on_cran()

separation_data <- function(n = 400L, seed = 20261214L, three = FALSE) {
  set.seed(seed)
  class <- sample(c(1L, 2L, if (three) 3L), n, replace = TRUE,
                  prob = if (three) c(0.3, 0.4, 0.3) else c(0.4, 0.6))
  centre <- rbind(c(0, 0, 0), c(2, -1.5, 1), c(-2, 2, 0))
  spread <- rbind(c(1, 1, 1), c(1, 1.5, 1), c(1, 1, 1))
  data.frame(a = stats::rnorm(n, centre[class, 1L], spread[class, 1L]),
             b = stats::rnorm(n, centre[class, 2L], spread[class, 2L]),
             c = stats::rnorm(n, centre[class, 3L], spread[class, 3L]))
}

separation_structures <- list(
  EEI = list(variance_model = "equal", covariance_model = "diagonal"),
  VVI = list(variance_model = "varying", covariance_model = "diagonal"),
  EEE = list(variance_model = "equal", covariance_model = "full"),
  VVV = list(variance_model = "varying", covariance_model = "full"),
  VEI = list(volume = "varying", shape = "equal", orientation = "axis"))

separation_fit <- function(code, data = separation_data(), n_profiles = 2L,
                           vars = c("a", "b", "c")) {
  quietly(do.call(lpa, c(
    list(data = data, vars = vars, n_profiles = n_profiles, n_starts = 4L,
         seed = 1L, tol = 1e-12, max_iter = 20000L),
    separation_structures[[code]])))
}

# The closed form, from the tables a user reads: one pair's differences and
# distance from the means and the covariance matrices of the two profiles.
separation_closed_form <- function(mean_from, mean_to, sigma_from, sigma_to) {
  pooled <- (sigma_from + sigma_to) / 2
  difference <- mean_to - mean_from
  c(difference / sqrt(diag(pooled)),
    sqrt(drop(t(difference) %*% solve(pooled) %*% difference)))
}

separation_table_moments <- function(fit, profile, vars) {
  means <- get_results(fit, "profiles")
  covariances <- get_results(fit, "covariances")
  means <- means[means$profile == profile, ]
  covariances <- covariances[covariances$profile == profile, ]
  list(mean = means$mean[match(vars, means$indicator)],
       sigma = matrix(covariances$covariance[match(
         paste(rep(vars, times = length(vars)), rep(vars, each = length(vars))),
         paste(covariances$indicator, covariances$indicator_2))],
         length(vars), length(vars)))
}

separation_by_hand <- function(fit, vars = c("a", "b", "c")) {
  pairs <- utils::combn(fit$n_profiles, 2L)
  unlist(lapply(seq_len(ncol(pairs)), function(index) {
    from <- separation_table_moments(fit, pairs[1L, index], vars)
    to <- separation_table_moments(fit, pairs[2L, index], vars)
    separation_closed_form(from$mean, to$mean, from$sigma, to$sigma)
  }))
}

# The same quantities as a function of the named coef() vector, for numDeriv.
separation_from_coef <- function(estimates, n_profiles, vars) {
  lookup <- function(parameter, profile, term) {
    own <- sprintf("measurement.%s.profile_%d.%s", parameter, profile, term)
    shared <- sprintf("measurement.%s.shared.%s", parameter, term)
    if (own %in% names(estimates)) estimates[[own]] else
      if (shared %in% names(estimates)) estimates[[shared]] else NA_real_
  }
  full <- any(grepl("^measurement\\.covariance\\.", names(estimates)))
  moments <- function(profile) {
    sigma <- outer(seq_along(vars), seq_along(vars), Vectorize(function(i, j) {
      if (!full) return(if (i == j) lookup("variance", profile, vars[[i]]) else 0)
      first <- lookup("covariance", profile, paste(vars[[i]], vars[[j]], sep = ":"))
      if (is.na(first)) lookup("covariance", profile,
                               paste(vars[[j]], vars[[i]], sep = ":")) else first
    }))
    list(mean = vapply(vars, function(v) lookup("mean", profile, v), numeric(1)),
         sigma = sigma)
  }
  pairs <- utils::combn(n_profiles, 2L)
  unlist(lapply(seq_len(ncol(pairs)), function(index) {
    from <- moments(pairs[1L, index])
    to <- moments(pairs[2L, index])
    separation_closed_form(unname(from$mean), unname(to$mean), from$sigma, to$sigma)
  }))
}

separation_numeric_delta <- function(fit, vars = c("a", "b", "c"), level = 0.95) {
  estimates <- coef(fit)
  covariance <- vcov(fit)
  free <- rownames(covariance)
  map <- function(values) {
    moved <- estimates
    moved[free] <- values
    separation_from_coef(moved, fit$n_profiles, vars)
  }
  jacobian <- numDeriv::jacobian(map, estimates[free])
  estimate <- map(estimates[free])
  error <- sqrt(diag(jacobian %*% covariance %*% t(jacobian)))
  z <- stats::qnorm((1 + level) / 2)
  distance <- rep(c(rep(FALSE, length(vars)), TRUE), length.out = length(estimate))
  list(estimate = estimate, standard_error = error,
       conf_low = ifelse(distance, estimate * exp(-z * error / estimate),
                         estimate - z * error),
       conf_high = ifelse(distance, estimate * exp(z * error / estimate),
                          estimate + z * error))
}

test_that("the table has one row per pair and indicator and one per pair", {
  fit <- separation_fit("VVI")
  table <- get_results(fit, "separation")
  expect_s3_class(table, "data.frame")
  expect_named(table, c("from", "to", "indicator", "measure", "estimate",
                        "standard_error", "conf_low", "conf_high"))
  expect_identical(nrow(table), 4L)
  expect_identical(table$measure, c("smd", "smd", "smd", "mahalanobis"))
  expect_identical(table$indicator, c("a", "b", "c", NA))
  expect_true(all(table$from == 1 & table$to == 2))
  expect_true(all(is.finite(table$estimate)))
  expect_true(all(table$standard_error > 0))
  expect_true(all(table$conf_low < table$estimate & table$estimate < table$conf_high))
  expect_gt(table$conf_low[[4L]], 0)

  three <- separation_fit("EEI", separation_data(600L, three = TRUE), n_profiles = 3L)
  pairs <- get_results(three, "separation")
  expect_identical(nrow(pairs), 12L)
  expect_identical(unique(paste(pairs$from, pairs$to)), c("1 2", "1 3", "2 3"))
  expect_equal(pairs$estimate, unname(separation_by_hand(three)), tolerance = 1e-10)
})

test_that("the estimates are the closed form of the reported means and covariances", {
  invisible(lapply(names(separation_structures), function(code) {
    fit <- separation_fit(code)
    table <- get_results(fit, "separation")
    expect_lt(max(abs(table$estimate - separation_by_hand(fit))), 1e-10, label = code)
  }))
})

test_that("standard errors and intervals are the numerical delta method", {
  skip_if_not_installed("numDeriv")
  invisible(lapply(names(separation_structures), function(code) {
    fit <- separation_fit(code)
    table <- get_results(fit, "separation")
    reference <- separation_numeric_delta(fit)
    relative <- function(ours, theirs) max(abs(ours - theirs) / abs(theirs))
    expect_lt(max(abs(table$estimate - reference$estimate)), 1e-10, label = code)
    expect_lt(relative(table$standard_error, reference$standard_error), 1e-6, label = code)
    expect_lt(relative(table$conf_low, reference$conf_low), 1e-6, label = code)
    expect_lt(relative(table$conf_high, reference$conf_high), 1e-6, label = code)
  }))
  # Three profiles, where a pair shares no parameter with the third profile.
  fit <- separation_fit("VVV", separation_data(600L, three = TRUE), n_profiles = 3L)
  table <- get_results(fit, "separation")
  reference <- separation_numeric_delta(fit)
  expect_lt(max(abs(table$standard_error - reference$standard_error) /
                  reference$standard_error), 1e-6)
})

test_that("level and vcov_type reach the interval and the covariance", {
  skip_if_not_installed("numDeriv")
  fit <- separation_fit("VVI")
  default <- get_results(fit, "separation")
  wide <- get_results(fit, "separation", level = 0.99)
  expect_identical(wide$estimate, default$estimate)
  expect_identical(wide$standard_error, default$standard_error)
  expect_true(all(wide$conf_low < default$conf_low & wide$conf_high > default$conf_high))
  reference <- separation_numeric_delta(fit, level = 0.99)
  expect_lt(max(abs(wide$conf_low - reference$conf_low) / abs(reference$conf_low)), 1e-6)
  robust <- get_results(fit, "separation", vcov_type = "robust")
  expect_identical(robust$estimate, default$estimate)
  expect_false(isTRUE(all.equal(robust$standard_error, default$standard_error,
                                tolerance = 1e-8)))
})

test_that("the effect sizes do not move with an indicator's units", {
  data <- separation_data()
  rescaled <- transform(data, a = 10 * a + 3, b = 0.01 * b - 5)
  invisible(lapply(c("VVI", "VVV"), function(code) {
    one <- get_results(separation_fit(code, data), "separation")
    other <- get_results(separation_fit(code, rescaled), "separation")
    expect_equal(other$estimate, one$estimate, tolerance = 1e-6, info = code)
    expect_equal(other$standard_error, one$standard_error, tolerance = 1e-4, info = code)
  }))
})

test_that("the distance agrees with the differences where it must", {
  # Equal diagonal covariance: the squared distance is the sum of squares.
  table <- get_results(separation_fit("EEI"), "separation")
  expect_equal(table$estimate[[4L]], sqrt(sum(table$estimate[1:3]^2)), tolerance = 1e-12)
  # One indicator: the distance is the absolute difference, with its error.
  single <- quietly(lpa(separation_data(), vars = "a", n_profiles = 2L, n_starts = 4L,
                        seed = 1L, tol = 1e-12, max_iter = 20000L))
  one <- get_results(single, "separation")
  expect_identical(nrow(one), 2L)
  expect_equal(one$estimate[[2L]], abs(one$estimate[[1L]]), tolerance = 1e-12)
  expect_equal(one$standard_error[[2L]], one$standard_error[[1L]], tolerance = 1e-6)
})

test_that("a two-level fit has the same table for its profiles", {
  skip_if_not_installed("numDeriv")
  vars <- c("browse", "lectures", "forum_read")
  fit <- quietly(multilpa(course_engagement, vars = vars, id = "student",
                          n_profiles = 2L, n_group_classes = 2L, n_starts = 4L,
                          seed = 1L, tol = 1e-12, max_iter = 20000L))
  table <- get_results(fit, "separation")
  expect_identical(nrow(table), 4L)
  expect_lt(max(abs(table$estimate - separation_by_hand(fit, vars))), 1e-10)
  reference <- separation_numeric_delta(fit, vars)
  expect_lt(max(abs(table$standard_error - reference$standard_error) /
                  reference$standard_error), 1e-6)
  expect_lt(max(abs(table$conf_low - reference$conf_low) / abs(reference$conf_low)), 1e-6)
  expect_lt(max(abs(table$conf_high - reference$conf_high) / abs(reference$conf_high)), 1e-6)
})

test_that("the table is asked for: every other result is what it was", {
  fit <- separation_fit("VVI")
  catalogue <- latents:::.multilpa_catalogue(fit)
  expect_true("separation" %in% names(catalogue))
  expect_false("separation" %in% names(get_results(fit, "all")))
  without <- catalogue[setdiff(names(catalogue), "separation")]
  expect_identical(
    get_results(fit, "all"),
    latents:::.latents_relabel(latents:::.multilpa_all_tables(fit, without, list()), fit))
  expect_identical(as.data.frame(fit), as.data.frame(get_results(fit, "profiles")))
})

test_that("refusals are classed", {
  fit <- separation_fit("VVI")
  expect_error(get_results(fit, "separation", level = 1.2), class = "latents_bad_argument")
  expect_error(get_results(fit, "separation", level = c(0.9, 0.95)),
               class = "latents_bad_argument")
  expect_error(get_results(fit, "separation", scale = "raw"), class = "latents_bad_argument")
  set.seed(3)
  items <- data.frame(u1 = sample(c("no", "yes"), 200L, replace = TRUE),
                      u2 = sample(c("no", "yes"), 200L, replace = TRUE),
                      u3 = sample(c("no", "yes"), 200L, replace = TRUE))
  classes <- quietly(lca(items, vars = c("u1", "u2", "u3"), n_classes = 2L,
                         n_starts = 2L, seed = 1L))
  expect_error(get_results(classes, "separation"), class = "latents_no_continuous")
  single <- quietly(lpa(separation_data(), vars = c("a", "b"), n_profiles = 1L))
  expect_identical(nrow(get_results(single, "separation")), 0L)
})

test_that("a bootstrap interval roughly agrees with the delta interval", {
  skip_if_not_installed("numDeriv")
  # A large sample: the delta interval is symmetric and a standardised mean
  # difference is skewed in small ones (at n = 400 the bootstrap's lower end
  # was 1.48 against 1.88).
  data <- separation_data(1600L)
  fit <- separation_fit("VVI", data)
  table <- get_results(fit, "separation")
  # Each resample is refitted by the same call and its two profiles ordered
  # as the fit's are on the first indicator, then the closed form.
  ascending <- isTRUE(unname(fit$means[2L, 1L] - fit$means[1L, 1L]) > 0)
  set.seed(1)
  drawn <- vapply(seq_len(200L), function(index) {
    resample <- data[sample.int(nrow(data), replace = TRUE), ]
    # The fit's own call (four starts, the same tolerance), as the kit README
    # states.
    refit <- separation_fit("VVI", resample)
    value <- separation_by_hand(refit)
    same_order <- identical(
      isTRUE(unname(refit$means[2L, 1L] - refit$means[1L, 1L]) > 0), ascending)
    # A second matching, to report only: the assignment of the refit's two
    # profiles to the fit's with the smaller squared distance between the means
    # over all indicators.
    kept <- sum((unname(refit$means) - unname(fit$means))^2)
    swapped <- sum((unname(refit$means)[2:1, , drop = FALSE] - unname(fit$means))^2)
    c(if (same_order) value else c(-value[1:3], value[[4L]]),
      same_order, kept <= swapped, refit$means[1L, 1L], refit$means[2L, 1L])
  }, numeric(8))
  draws <- drawn[1:4, , drop = FALSE]
  # Diagnostics of the comparison (wave 2026-12-14): the draws of the
  # difference on `a`, the delta interval, and the matching of the profiles.
  shown <- function(values) paste(formatC(values, digits = 4L, format = "f"), collapse = " ")
  probabilities <- c(0, 0.025, 0.25, 0.5, 0.75, 0.975, 1)
  message("separation bootstrap, SMD on a: quantiles 0 2.5 25 50 75 97.5 100%: ",
          shown(stats::quantile(draws[1L, ], probabilities)))
  message("separation bootstrap, SMD on a: mean ", shown(mean(draws[1L, ])),
          " sd ", shown(stats::sd(draws[1L, ])))
  message("separation delta, SMD on a: estimate ", shown(table$estimate[[1L]]),
          " se ", shown(table$standard_error[[1L]]),
          " interval ", shown(c(table$conf_low[[1L]], table$conf_high[[1L]])))
  message("separation fit means of a (profile 1, 2): ", shown(fit$means[, 1L]),
          "; ascending ", ascending)
  message("separation matching by order of a: ", sum(drawn[5L, ] == 1), " refits kept, ",
          sum(drawn[5L, ] == 0), " swapped; by nearest means: ", sum(drawn[6L, ] == 1),
          " kept, ", sum(drawn[6L, ] == 0), " swapped; the two rules disagree in ",
          sum(drawn[5L, ] != drawn[6L, ]), " refits")
  message("separation refit means of a, profile 1: quantiles ",
          shown(stats::quantile(drawn[7L, ], probabilities)), "; profile 2: ",
          shown(stats::quantile(drawn[8L, ], probabilities)))
  invisible(lapply(seq_len(4L), function(row) message(
    "separation bootstrap row ", row, ": quantiles ",
    shown(stats::quantile(draws[row, ], probabilities)), "; delta ",
    shown(c(table$conf_low[[row]], table$estimate[[row]], table$conf_high[[row]])))))
  ratio <- apply(draws, 1L, stats::sd) / table$standard_error
  expect_true(all(ratio > 0.6 & ratio < 1.6), info = paste(round(ratio, 3), collapse = " "))
  percentile <- apply(draws, 1L, stats::quantile, probs = c(0.025, 0.975))
  low_gap <- abs(percentile[1L, ] - table$conf_low) / table$standard_error
  high_gap <- abs(percentile[2L, ] - table$conf_high) / table$standard_error
  expect_true(all(low_gap < 0.75), info = paste(round(low_gap, 3), collapse = " "))
  expect_true(all(high_gap < 0.75), info = paste(round(high_gap, 3), collapse = " "))
})
