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

# The rows of the differences and distances, which come first; the overlaps
# and the categorical effect sizes follow them.
separation_first <- function(table) {
  first <- table[table$measure %in% c("smd", "mahalanobis"), ]
  stopifnot(identical(rownames(first), as.character(seq_len(nrow(first)))))
  first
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
  whole <- get_results(fit, "separation")
  expect_s3_class(whole, "data.frame")
  expect_named(whole, c("from", "to", "indicator", "measure", "estimate",
                        "standard_error", "conf_low", "conf_high"))
  # The differences and the distance, then the overlaps.
  expect_identical(whole$measure, c("smd", "smd", "smd", "mahalanobis",
                                    "overlap", "overlap", "overlap", "bhattacharyya"))
  expect_identical(whole$indicator, c("a", "b", "c", NA, "a", "b", "c", NA))
  table <- separation_first(whole)
  expect_identical(nrow(table), 4L)
  expect_true(all(table$from == 1 & table$to == 2))
  expect_true(all(is.finite(table$estimate)))
  expect_true(all(table$standard_error > 0))
  expect_true(all(table$conf_low < table$estimate & table$estimate < table$conf_high))
  expect_gt(table$conf_low[[4L]], 0)

  three <- separation_fit("EEI", separation_data(600L, three = TRUE), n_profiles = 3L)
  pairs <- separation_first(get_results(three, "separation"))
  expect_identical(nrow(pairs), 12L)
  expect_identical(unique(paste(pairs$from, pairs$to)), c("1 2", "1 3", "2 3"))
  expect_equal(pairs$estimate, unname(separation_by_hand(three)), tolerance = 1e-10)
})

test_that("the estimates are the closed form of the reported means and covariances", {
  invisible(lapply(names(separation_structures), function(code) {
    fit <- separation_fit(code)
    table <- separation_first(get_results(fit, "separation"))
    expect_lt(max(abs(table$estimate - separation_by_hand(fit))), 1e-10, label = code)
  }))
})

test_that("standard errors and intervals are the numerical delta method", {
  skip_if_not_installed("numDeriv")
  invisible(lapply(names(separation_structures), function(code) {
    fit <- separation_fit(code)
    table <- separation_first(get_results(fit, "separation"))
    reference <- separation_numeric_delta(fit)
    relative <- function(ours, theirs) max(abs(ours - theirs) / abs(theirs))
    expect_lt(max(abs(table$estimate - reference$estimate)), 1e-10, label = code)
    expect_lt(relative(table$standard_error, reference$standard_error), 1e-6, label = code)
    expect_lt(relative(table$conf_low, reference$conf_low), 1e-6, label = code)
    expect_lt(relative(table$conf_high, reference$conf_high), 1e-6, label = code)
  }))
  # Three profiles, where a pair shares no parameter with the third profile.
  fit <- separation_fit("VVV", separation_data(600L, three = TRUE), n_profiles = 3L)
  table <- separation_first(get_results(fit, "separation"))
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
  expect_lt(max(abs(separation_first(wide)$conf_low - reference$conf_low) /
                  abs(reference$conf_low)), 1e-6)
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
  expect_identical(one$measure, c("smd", "mahalanobis", "overlap", "bhattacharyya"))
  expect_equal(one$estimate[[2L]], abs(one$estimate[[1L]]), tolerance = 1e-12)
  expect_equal(one$standard_error[[2L]], one$standard_error[[1L]], tolerance = 1e-6)
})

test_that("a two-level fit has the same table for its profiles", {
  skip_if_not_installed("numDeriv")
  vars <- c("browse", "lectures", "forum_read")
  fit <- quietly(multilpa(course_engagement, vars = vars, id = "student",
                          n_profiles = 2L, n_group_classes = 2L, n_starts = 4L,
                          seed = 1L, tol = 1e-12, max_iter = 20000L))
  table <- separation_first(get_results(fit, "separation"))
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
  # A class fit has effect sizes of its categorical indicators (tested
  # below); a fit none of whose indicators has one is refused.
  local({
    local_mocked_bindings(.separation_response_positions = function(...) list())
    expect_error(get_results(classes, "separation"), class = "latents_no_continuous")
  })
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
  table <- separation_first(get_results(fit, "separation"))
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

# ---- overlap and categorical effect sizes --------------------------------------
# The rows after the differences and distances: the overlapping coefficient
# of each continuous indicator, the Bhattacharyya coefficient over all of
# them, and per categorical indicator the log odds ratio, odds ratio and
# risk difference (two categories) or the total variation distance (more).

# The area under the smaller of two normal densities, by quadrature. The
# smaller density changes where the two cross: the crossings are found on a
# grid of the difference of the log densities and the pieces between them
# integrated one by one.
overlap_by_quadrature <- function(mean_1, variance_1, mean_2, variance_2) {
  smaller <- function(x) pmin(stats::dnorm(x, mean_1, sqrt(variance_1)),
                              stats::dnorm(x, mean_2, sqrt(variance_2)))
  difference <- function(x) stats::dnorm(x, mean_1, sqrt(variance_1), log = TRUE) -
    stats::dnorm(x, mean_2, sqrt(variance_2), log = TRUE)
  reach <- 12 * sqrt(max(variance_1, variance_2))
  grid <- seq(min(mean_1, mean_2) - reach, max(mean_1, mean_2) + reach, length.out = 4001L)
  turns <- which(diff(sign(difference(grid))) != 0)
  crossings <- vapply(turns, function(at) {
    stats::uniroot(difference, grid[at + 0:1], tol = 1e-14)$root
  }, numeric(1))
  cuts <- sort(unique(c(grid[[1L]], crossings, mean_1, mean_2, grid[[length(grid)]])))
  sum(vapply(seq_len(length(cuts) - 1L), function(piece) {
    stats::integrate(smaller, cuts[[piece]], cuts[[piece + 1L]], rel.tol = 1e-12,
                     abs.tol = 1e-15, subdivisions = 2000L)$value
  }, numeric(1)))
}

# One pair's overlaps and Bhattacharyya coefficient from the two profiles'
# means and covariance matrices.
overlap_closed_form <- function(mean_from, mean_to, sigma_from, sigma_to) {
  pooled <- (sigma_from + sigma_to) / 2
  difference <- mean_to - mean_from
  distance <- drop(t(difference) %*% solve(pooled) %*% difference) / 8 +
    log(det(pooled) / sqrt(det(sigma_from) * det(sigma_to))) / 2
  c(vapply(seq_along(mean_from), function(j) {
    overlap_by_quadrature(mean_from[[j]], sigma_from[j, j], mean_to[[j]], sigma_to[j, j])
  }, numeric(1)), exp(-distance))
}

overlap_by_hand <- function(fit, vars = c("a", "b", "c")) {
  pairs <- utils::combn(fit$n_profiles, 2L)
  unlist(lapply(seq_len(ncol(pairs)), function(index) {
    from <- separation_table_moments(fit, pairs[1L, index], vars)
    to <- separation_table_moments(fit, pairs[2L, index], vars)
    overlap_closed_form(from$mean, to$mean, from$sigma, to$sigma)
  }))
}

separation_added <- function(table) {
  table[!table$measure %in% c("smd", "mahalanobis"), ]
}

test_that("the overlap rows are the closed forms of the reported means and covariances", {
  invisible(lapply(names(separation_structures), function(code) {
    fit <- separation_fit(code)
    added <- separation_added(get_results(fit, "separation"))
    expect_identical(added$measure, c("overlap", "overlap", "overlap", "bhattacharyya"))
    expect_lt(max(abs(added$estimate - overlap_by_hand(fit))), 1e-9, label = code)
    expect_true(all(added$estimate > 0 & added$estimate < 1))
    expect_true(all(added$standard_error > 0))
    expect_true(all(added$conf_low > 0 & added$conf_low < added$estimate &
                      added$estimate < added$conf_high & added$conf_high < 1))
  }))
  three <- separation_fit("VVV", separation_data(600L, three = TRUE), n_profiles = 3L)
  added <- separation_added(get_results(three, "separation"))
  expect_identical(unique(paste(added$from, added$to)), c("1 2", "1 3", "2 3"))
  expect_lt(max(abs(added$estimate - overlap_by_hand(three))), 1e-9)
})

test_that("with a shared variance the overlap is that of the standardised difference", {
  # Equal variances: the two densities cross once, half way, and the overlap
  # is twice the normal tail beyond half the standardised difference; with a
  # shared diagonal covariance the Bhattacharyya coefficient is
  # exp(-D^2 / 8), D the Mahalanobis distance.
  table <- get_results(separation_fit("EEI"), "separation")
  smd <- table$estimate[table$measure == "smd"]
  expect_equal(table$estimate[table$measure == "overlap"], 2 * stats::pnorm(-abs(smd) / 2),
               tolerance = 1e-12)
  expect_equal(table$estimate[table$measure == "bhattacharyya"],
               exp(-table$estimate[table$measure == "mahalanobis"]^2 / 8), tolerance = 1e-12)
  # The same density twice overlaps wholly; two far apart not at all.
  expect_identical(.separation_normal_overlap(1, 2, 1, 2), 1)
  expect_equal(.separation_normal_overlap(0, 1, 0, 4), overlap_by_quadrature(0, 1, 0, 4),
               tolerance = 1e-10)
  # Thirty standard deviations apart: positive, and no more than the tail
  # of the wider density beyond the midpoint.
  far <- .separation_normal_overlap(0, 1, 30, 1.5)
  expect_gt(far, 0)
  expect_lt(far, 2 * stats::pnorm(-15 / sqrt(1.5)))
  expect_equal(.separation_normal_overlap(0, 1, 3, 1 + 1e-9), 2 * stats::pnorm(-1.5),
               tolerance = 1e-8)
})

# The overlaps as a function of the named coef() vector, for numDeriv.
overlap_from_coef <- function(estimates, n_profiles, vars) {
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
    overlap_closed_form(unname(from$mean), unname(to$mean), from$sigma, to$sigma)
  }))
}

# The delta method by numDeriv for a map from the free coefficients.
numeric_delta <- function(fit, map, level = 0.95) {
  estimates <- coef(fit)
  covariance <- vcov(fit)
  free <- rownames(covariance)
  moved_map <- function(values) {
    moved <- estimates
    moved[free] <- values
    map(moved)
  }
  jacobian <- numDeriv::jacobian(moved_map, estimates[free])
  list(estimate = moved_map(estimates[free]),
       standard_error = sqrt(diag(jacobian %*% covariance %*% t(jacobian))))
}

test_that("the errors of the overlap rows are the numerical delta method", {
  skip_if_not_installed("numDeriv")
  invisible(lapply(c("EEI", "VVI", "VVV"), function(code) {
    fit <- separation_fit(code)
    added <- separation_added(get_results(fit, "separation"))
    reference <- numeric_delta(fit, function(moved) overlap_from_coef(moved, 2L, c("a", "b", "c")))
    expect_lt(max(abs(added$standard_error - reference$standard_error) /
                    reference$standard_error), 1e-5, label = code)
    # The interval is formed on the logit scale.
    z <- stats::qnorm(0.975)
    spread <- z * added$standard_error / (added$estimate * (1 - added$estimate))
    expect_equal(added$conf_low, stats::plogis(stats::qlogis(added$estimate) - spread),
                 tolerance = 1e-12)
    expect_equal(added$conf_high, stats::plogis(stats::qlogis(added$estimate) + spread),
                 tolerance = 1e-12)
  }))
})

categorical_data <- function(n = 600L, seed = 20261222L) {
  set.seed(seed)
  class <- sample(1:2, n, replace = TRUE, prob = c(0.45, 0.55))
  draw <- function(first, second) {
    vapply(class, function(k) sample.int(length(first), 1L, prob = if (k == 1L) first else second),
           integer(1))
  }
  data.frame(u1 = c("no", "yes")[draw(c(0.8, 0.2), c(0.25, 0.75))],
             u2 = c("no", "yes")[draw(c(0.7, 0.3), c(0.2, 0.8))],
             u3 = c("low", "mid", "high")[draw(c(0.6, 0.3, 0.1), c(0.1, 0.3, 0.6))],
             u4 = c("no", "yes")[draw(c(0.75, 0.25), c(0.3, 0.7))],
             y = stats::rnorm(n, c(0, 1.5)[class], c(1, 1.3)[class]),
             stringsAsFactors = FALSE)
}

# The categorical effect sizes from the response probabilities the fit holds:
# per pair and indicator, the log odds ratio, odds ratio and risk difference
# of the second category (two categories) or the total variation distance.
categorical_by_hand <- function(blocks, n_profiles) {
  pairs <- utils::combn(n_profiles, 2L)
  unlist(lapply(seq_len(ncol(pairs)), function(index) {
    unlist(lapply(blocks, function(block) {
      from <- block[pairs[1L, index], ]
      to <- block[pairs[2L, index], ]
      if (length(from) > 2L) return(sum(abs(to - from)) / 2)
      odds <- function(p) p[[2L]] / (1 - p[[2L]])
      c(log(odds(to) / odds(from)), odds(to) / odds(from), to[[2L]] - from[[2L]])
    }))
  }), use.names = FALSE)
}

# The response probabilities as a list of profile-by-category matrices, read
# from a named coef() vector.
blocks_from_coef <- function(estimates, items, n_profiles) {
  lapply(items, function(item) {
    at <- grep(sprintf("^measurement\\.response\\.profile_[0-9]+\\.%s:", item), names(estimates))
    matrix(estimates[at], n_profiles, byrow = TRUE)
  })
}

test_that("a class fit has the effect sizes of its categorical indicators", {
  skip_if_not_installed("numDeriv")
  data <- categorical_data()
  items <- c("u1", "u2", "u3", "u4")
  fit <- quietly(lca(data, vars = items, n_classes = 2L, n_starts = 4L, seed = 1L, tol = 1e-12))
  table <- get_results(fit, "separation")
  expect_named(table, c("from", "to", "indicator", "measure", "estimate",
                        "standard_error", "conf_low", "conf_high"))
  binary <- c("log_odds_ratio", "odds_ratio", "risk_difference")
  expect_identical(table$measure, c(binary, binary, "total_variation", binary))
  expect_identical(table$indicator, rep(items, times = c(3L, 3L, 1L, 3L)))
  expect_equal(table$estimate, categorical_by_hand(fit$response_probabilities[items], 2L),
               tolerance = 1e-12)
  reference <- numeric_delta(fit, function(moved) {
    categorical_by_hand(blocks_from_coef(moved, items, 2L), 2L)
  })
  expect_lt(max(abs(table$estimate - reference$estimate)), 1e-10)
  expect_lt(max(abs(table$standard_error - reference$standard_error) /
                  reference$standard_error), 1e-6)
  # The odds ratio and its interval are those of the log odds ratio, taken
  # to the odds scale; the other intervals are symmetric or on the logit scale.
  log_ratio <- table[table$measure == "log_odds_ratio", ]
  ratio <- table[table$measure == "odds_ratio", ]
  expect_equal(ratio$estimate, exp(log_ratio$estimate), tolerance = 1e-12)
  expect_equal(ratio$conf_low, exp(log_ratio$conf_low), tolerance = 1e-6)
  expect_equal(ratio$conf_high, exp(log_ratio$conf_high), tolerance = 1e-6)
  expect_equal(ratio$standard_error, ratio$estimate * log_ratio$standard_error, tolerance = 1e-6)
  difference <- table[table$measure == "risk_difference", ]
  expect_equal((difference$conf_low + difference$conf_high) / 2, difference$estimate,
               tolerance = 1e-12)
  distance <- table[table$measure == "total_variation", ]
  expect_true(distance$estimate > 0 && distance$estimate < 1)
  expect_true(distance$conf_low > 0 && distance$conf_high < 1)
})

test_that("the categorical effect sizes turn with the order of the categories", {
  data <- categorical_data()
  items <- c("u1", "u2", "u3", "u4")
  # "no" before "yes"; with u1 written the other way round its second
  # category is the other one: the log odds ratio and the risk difference
  # change sign, the odds ratio is inverted, and no other row moves.
  turned <- transform(data, u1 = c(no = "b_no", yes = "a_yes")[u1])
  one <- get_results(quietly(lca(data, vars = items, n_classes = 2L, n_starts = 4L,
                                 seed = 1L, tol = 1e-12)), "separation")
  other <- get_results(quietly(lca(turned, vars = items, n_classes = 2L, n_starts = 4L,
                                   seed = 1L, tol = 1e-12)), "separation")
  # The two fits may number their classes differently.
  same_order <- sign(one$estimate[[4L]]) == sign(other$estimate[[4L]])
  flip <- if (same_order) 1 else -1
  expect_equal(other$estimate[[1L]], -flip * one$estimate[[1L]], tolerance = 1e-5)
  expect_equal(other$estimate[[2L]], exp(-flip * one$estimate[[1L]]), tolerance = 1e-5)
  expect_equal(other$estimate[[3L]], -flip * one$estimate[[3L]], tolerance = 1e-5)
  expect_equal(other$estimate[4:6], c(flip * one$estimate[[4L]], exp(flip * one$estimate[[4L]]),
                                      flip * one$estimate[[6L]]), tolerance = 1e-5)
  expect_equal(other$estimate[[7L]], one$estimate[[7L]], tolerance = 1e-5)
  expect_equal(other$standard_error[c(1L, 3L, 7L)], one$standard_error[c(1L, 3L, 7L)],
               tolerance = 1e-4)
})

test_that("a fit of both kinds of indicator has both kinds of row, the first rows unchanged", {
  data <- categorical_data()
  fit <- quietly(lpa(data, vars = c("y", "u1", "u3"), n_profiles = 2L, categorical = c("u1", "u3"),
                     model = "VVI", n_starts = 4L, seed = 1L, tol = 1e-12))
  table <- get_results(fit, "separation")
  expect_identical(table$measure, c("smd", "mahalanobis", "overlap", "bhattacharyya",
                                    "log_odds_ratio", "odds_ratio", "risk_difference",
                                    "total_variation"))
  expect_identical(table$indicator, c("y", NA, "y", NA, "u1", "u1", "u1", "u3"))
  # The differences and distances are what the transformation of the
  # continuous indicators alone gives.
  raw <- .multilpa_coefficients_raw(fit, "natural")
  positions <- .separation_positions(fit, names(raw))
  expect_identical(table$estimate[1:2],
                   .separation_values(unname(raw), positions, .separation_pairs(2L)))
  expect_equal(table$estimate[5:8],
               categorical_by_hand(fit$response_probabilities[c("u1", "u3")], 2L),
               tolerance = 1e-12)
  # One indicator: its overlap and the Bhattacharyya coefficient are two
  # measures of the same two densities, the second the larger.
  expect_gt(table$estimate[[4L]], table$estimate[[3L]])
})
