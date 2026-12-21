# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# The grid over within-profile distributions, enumerate_lpa(distribution = ),
# and the skew-t profile model it adds, lpa(distribution = "skew_t"):
# y = location + (skew |u| + e) / sqrt(w), u standard normal, e normal with the
# scale matrix, w gamma with shape and rate df / 2 (Azzalini and Capitanio
# 2003 in the parameters of Cabral, Lachos and Prates 2012; the skew-t of
# Mplus, Asparouhov and Muthen 2016). Ledger rows BEY-10 and LPA-05.
#   Mplus 9.1.1        in test-distribution-grid-mplus.R.
#   independent code   the skew-t mixture likelihood written in base R from
#                      the closed-form density, and from the definition by
#                      numerical integration.
#   mixsmsn            smsn.mmix(family = "Skew.t"), in
#                      test-packages-distribution-grid.R.
#   identity           every candidate of a grid is the direct lpa() fit.
#   recovery           the parameters of a skew-t mixture, and the number of
#                      classes of one skewed group, from data drawn in base R.
# Programs that do not fit these models: Latent GOLD 6.1 has no t, skew-normal
# or skew-t scale type.

# The skew-t fits whose likelihood is recomputed: full and diagonal scale
# matrices, one number of degrees of freedom for both profiles, one scale matrix.
fit_cases <- list(
  list(case = "st1-full", data = "st1", model = "VVV", df = "varying"),
  list(case = "st1-equal-df", data = "st1", model = "VVV", df = "equal"),
  list(case = "st1-equal-scale", data = "st1", model = "EEE", df = "varying"),
  list(case = "st2-diagonal", data = "st2", model = "VVI", df = "varying"))
grid_data <- distribution_grid_design
search <- distribution_grid_search
skew_t_fits <- local({
  cache <- new.env()
  function(case) {
    if (is.null(cache[[case$case]])) {
      data <- grid_data(case$data)
      cache[[case$case]] <- do.call(lpa, c(
        list(data = data, vars = names(data), n_profiles = 2, distribution = "skew_t"),
        structure_arguments[[case$model]], search, if (identical(case$df, "equal")) list(df = "equal")))
    }
    cache[[case$case]]
  }
})

test_that("the skew-t log likelihood and posteriors follow from the estimates", {
  covers <- c("lpa()", "as.data.frame.latents_lpa_distribution()",
              "get_results.latents_lpa_distribution()")
  reference <- "independent: skew-t mixture likelihood from the closed-form density, base R"
  invisible(lapply(fit_cases, \(case) {
    fit <- skew_t_fits(case)
    y <- as.matrix(grid_data(case$data))
    estimates <- st_estimates(fit)
    log_density <- vapply(estimates, \(profile) {
      hand_st_log(y, profile$location, profile$skew, profile$scale, profile$df)
    }, numeric(nrow(y)))
    hand <- hand_mixture(log_density, vapply(estimates, `[[`, numeric(1), "proportion"))
    # One likelihood evaluated twice at the same estimates: rounding only.
    expect_reference(as.numeric(logLik(fit)), hand$log_likelihood, reference = reference,
                     covers = c(covers, "logLik.latents_lpa_distribution()"), tolerance = 1e-10,
                     measure = "relative", quantity = sprintf("log likelihood at the estimates, %s", case$case))
    posteriors <- as.data.frame(fit, what = "posteriors")
    # 1e-10 absolute: posteriors near zero carry no relative precision.
    expect_reference(posteriors$posterior, as.vector(hand$posteriors), reference = reference,
                     covers = covers, tolerance = 1e-10, measure = "absolute",
                     key = sprintf("row %d, profile %d", posteriors$row, posteriors$profile),
                     quantity = sprintf("posterior profile probabilities, %s", case$case))
  }))
})

test_that("the skew-t log likelihood is that of the definition integrated numerically", {
  # Eighty rows, one skew-t profile: every row's density is a double integral.
  data <- grid_data("og1")[seq(1L, 500L, length.out = 80L), ]
  fit <- do.call(lpa, c(list(data = data, vars = names(data), n_profiles = 1, distribution = "skew_t",
                             covariance_model = "full"), search))
  expect_true(fit$converged)
  profile <- st_estimates(fit)[[1L]]
  density <- apply(as.matrix(data), 1L, hand_st_integral, location = profile$location,
                   skew = profile$skew, scale = profile$scale, df = profile$df)
  # 1e-7: every density is a numerical double integral (rel.tol = 1e-9).
  expect_reference(as.numeric(logLik(fit)), sum(log(density)),
                   reference = "independent: skew-t likelihood, y = location + (skew |u| + e) / sqrt(w) integrated with stats::integrate()",
                   covers = c("lpa()", "logLik.latents_lpa_distribution()"), tolerance = 1e-7,
                   measure = "relative", quantity = "log likelihood at the estimates, 80 rows of og1, one profile")
})

test_that("every candidate of a grid over distributions is the direct fit of its cell", {
  # og2: two skew-normal groups, where every cell of one and two profiles
  # ends in few iterations. Identity needs no long search: three starts and
  # the default criteria.
  set <- list(data = "og2", model = "VVI")
  data <- grid_data(set$data)
  search <- list(n_starts = 3, seed = 1)
  grid <- do.call(grid_checked, c(
    list(data = data, vars = names(data), n_profiles = 1:2, model = set$model,
         distribution = c("normal", "t", "skew_normal", "skew_t")), search))
  table <- get_candidates(grid)
  direct <- vapply(seq_len(nrow(table)), \(row) {
    cell <- table[row, ]
    fit_cell <- function() {
      if (identical(cell$distribution, "normal")) {
        do.call(lpa, c(list(data = data, vars = names(data), n_profiles = cell$n_profiles,
                            model = cell$model), search))
      } else {
        do.call(lpa, c(list(data = data, vars = names(data), n_profiles = cell$n_profiles,
                            distribution = cell$distribution), structure_arguments[[cell$model]], search))
      }
    }
    # The direct fit of a candidate the grid reports as unfinished gives the
    # warning the grid held back.
    fit <- if (isTRUE(cell$converged)) fit_cell() else {
      expect_warning(unfinished <- fit_cell(), class = "latents_no_converge")
      unfinished
    }
    candidate <- get_candidate(grid, cell$candidate)
    candidate$call <- fit$call <- NULL
    expect_identical(candidate, fit, info = cell$candidate)
    as.numeric(logLik(fit))
  }, numeric(1))
  # The same code run twice with the same seed: no difference at all (an
  # identity of the package with itself, so not a declared comparison).
  expect_identical(table$log_likelihood, direct)
})

# ---- recovery -----------------------------------------------------------------

# Standard errors from the definition: the inverse of the central-difference
# Hessian of `log_likelihood` at `theta`.
hand_errors <- function(log_likelihood, theta) {
  step <- 1e-4 * pmax(1, abs(theta))
  shifted <- function(i, j, a, b) {
    value <- theta
    value[[i]] <- value[[i]] + a * step[[i]]
    value[[j]] <- value[[j]] + b * step[[j]]
    log_likelihood(value)
  }
  cells <- which(upper.tri(diag(length(theta)), diag = TRUE), arr.ind = TRUE)
  second <- vapply(seq_len(nrow(cells)), \(cell) {
    i <- cells[cell, 1L]
    j <- cells[cell, 2L]
    (shifted(i, j, 1, 1) - shifted(i, j, 1, -1) - shifted(i, j, -1, 1) + shifted(i, j, -1, -1)) /
      (4 * step[[i]] * step[[j]])
  }, numeric(1))
  hessian <- matrix(0, length(theta), length(theta))
  hessian[cells] <- second
  hessian[cells[, 2:1, drop = FALSE]] <- second
  stats::setNames(sqrt(diag(solve(-hessian))), names(theta))
}
recovery_vars <- c("a", "b", "c")
# Two profiles, three indicators, diagonal scale matrices. `theta`: the first
# profile's proportion, then per profile the locations, the scales, the skews
# and the degrees of freedom.
recovery_names <- c("proportion 1", unlist(lapply(1:2, \(k) {
  c(sprintf("location %d %s", k, recovery_vars), sprintf("scale %d %s", k, recovery_vars),
    sprintf("skew %d %s", k, recovery_vars), sprintf("df %d", k))
})))
recovery_truth <- stats::setNames(
  c(0.55, c(0, 0, 0), c(0.5, 0.6, 0.4), c(2, 1.5, -1.5), 5,
    c(7, 6, -6), c(0.6, 0.5, 0.7), c(-1.5, 2, 1), 8), recovery_names)
recovery_log_likelihood <- function(y) {
  function(theta) {
    log_density <- vapply(1:2, \(k) {
      part <- theta[1L + (k - 1L) * 10L + 1:10]
      hand_st_log(y, part[1:3], part[7:9], diag(part[4:6]), part[[10L]])
    }, numeric(nrow(y)))
    hand_mixture(log_density, c(theta[[1L]], 1 - theta[[1L]]))$log_likelihood
  }
}
draw_recovery <- function(seed, n) {
  set.seed(seed)
  class <- 2L - (stats::runif(n) < recovery_truth[["proportion 1"]])
  value <- \(prefix) vapply(recovery_vars, \(name) {
    recovery_truth[sprintf("%s %d %s", prefix, class, name)]
  }, numeric(n))
  df <- recovery_truth[sprintf("df %d", class)]
  y <- value("location") + (value("skew") * abs(stats::rnorm(n)) +
                              matrix(stats::rnorm(3L * n), n) * sqrt(value("scale"))) /
    sqrt(stats::rgamma(n, df / 2, df / 2))
  stats::setNames(as.data.frame(y), recovery_vars)
}

test_that("a skew-t profile model recovers the parameters that generated the data", {
  n <- 3000L
  invisible(lapply(c(501L, 502L, 503L), \(seed) {
    data <- draw_recovery(seed, n)
    fit <- lpa(data, recovery_vars, 2, distribution = "skew_t", n_starts = 4, seed = 1, tol = 1e-10,
               max_iter = 20000)
    estimates <- st_estimates(fit)
    per_profile <- \(profile) c(profile$location, diag(profile$scale), profile$skew, profile$df)
    theta <- stats::setNames(c(estimates[[1L]]$proportion, per_profile(estimates[[1L]]),
                               per_profile(estimates[[2L]])), recovery_names)
    # The package reports no standard errors for these fits: they are taken
    # here from the Hessian of the independent likelihood at the estimates.
    errors <- hand_errors(recovery_log_likelihood(as.matrix(data)), theta)
    invisible(lapply(recovery_names, \(name) {
      expect_reference(theta[[name]], recovery_truth[[name]],
                       reference = "independent: recovery of the parameters of a skew-t mixture drawn in base R",
                       covers = c("lpa()", "as.data.frame.latents_lpa_distribution()"),
                       quantity = sprintf("skew-t profiles, n = %d, seed %d: %s", n, seed, name),
                       tolerance = 4 * errors[[name]], measure = "absolute",
                       note = paste("Four standard errors of the estimate, from the observed information of the",
                                    "independent likelihood (central differences); fixed before the run."))
    }))
  }))
})

# The number of classes each scope of a grid prefers by BIC (grid_preferred():
# an unfinished candidate that is already lower than the converged choice is
# the preferred one), and, from the candidates table, by how much the BIC of
# every candidate with more classes than `truth` exceeds that of the candidate
# with `truth` classes (unfinished candidates included: their BIC is above its
# final value by twice their shortfall in log likelihood).
grid_choices <- function(grid, seed, truth) {
  preferred <- grid_preferred(grid)
  table <- get_candidates(grid)
  margin <- vapply(preferred$among, \(scope) {
    within <- if (identical(scope, "all")) table else table[table$distribution == scope, ]
    min(within$bic[within$n_profiles > truth]) - min(within$bic[within$n_profiles == truth])
  }, numeric(1))
  data.frame(seed = seed, among = preferred$among, n_profiles = preferred$n_profiles,
             distribution = preferred$distribution, margin = unname(margin))
}

test_that("the grid finds one skewed group as one group, where normal profiles find more", {
  # One skew-t group of 500 (two indicators, skews 2 and 1.5, 5 degrees of
  # freedom), three seeds: the number of classes with the lowest BIC. (The
  # study with three classes, four distributions and more replications is
  # equivalence/over-extraction/simulate.R.)
  seeds <- 601:603
  chosen <- do.call(rbind, lapply(seeds, \(seed) {
    set.seed(seed)
    n <- 500L
    y <- (cbind(2, 1.5)[rep(1L, n), ] * abs(stats::rnorm(n)) +
            matrix(stats::rnorm(2L * n, sd = 0.6), n)) / sqrt(stats::rgamma(n, 2.5, 2.5))
    data <- data.frame(a = y[, 1L], b = y[, 2L])
    grid <- grid_checked(data, c("a", "b"), n_profiles = 1:2, model = "VVI",
                         distribution = c("normal", "skew_t"), n_starts = 3, seed = 1)
    grid_choices(grid, seed, truth = 1L)
  }))
  reference <- "independent: the one group that generated the data, drawn in base R"
  skewed <- chosen[chosen$among == "skew_t", ]
  expect_reference(skewed$n_profiles, rep(1L, length(seeds)), reference = reference,
                   covers = c("enumerate_lpa()", "get_best()"), tolerance = 0,
                   key = sprintf("seed %d", skewed$seed),
                   quantity = "number of skew-t classes with the lowest BIC, one skew-t group of 500")
  # A second skew-t class is not preferred whether or not its fit ended: its
  # BIC is higher by more than 10 (5 units of log likelihood), fixed before the run.
  expect_true(all(skewed$margin > 10))
  overall <- chosen[chosen$among == "all", ]
  expect_reference(overall$n_profiles, rep(1L, length(seeds)), reference = reference,
                   covers = c("enumerate_lpa()", "get_best()"), tolerance = 0,
                   key = sprintf("seed %d", overall$seed),
                   quantity = "number of classes with the lowest BIC over the whole grid, one skew-t group of 500")
  expect_identical(overall$distribution, rep("skew_t", length(seeds)))
  # The over-extraction the grid is there to show (Bauer and Curran 2003):
  # normal classes fitted to one skewed group are never one class.
  normal <- chosen[chosen$among == "normal", ]
  expect_true(all(normal$n_profiles > 1L))
})

test_that("the grid keeps the normal groups that are there, and the normal distribution", {
  # The control of the over-extraction check: two normal groups of 200 (two
  # indicators, means (0, 0) and (3, -3), unit variances), three seeds.
  # Allowing skewness and heavy tails must neither lose a group, nor add one,
  # nor be preferred.
  seeds <- 701:703
  chosen <- do.call(rbind, lapply(seeds, \(seed) {
    set.seed(seed)
    data <- data.frame(a = c(stats::rnorm(200L), stats::rnorm(200L, 3)),
                       b = c(stats::rnorm(200L), stats::rnorm(200L, -3)))
    grid <- grid_checked(data, c("a", "b"), n_profiles = 1:3, model = "VVI",
                         distribution = c("normal", "t", "skew_normal", "skew_t"), n_starts = 2,
                         seed = 1, max_iter = 500)
    grid_choices(grid, seed, truth = 2L)
  }))
  expect_reference(chosen$n_profiles, rep(2L, nrow(chosen)),
                   reference = "independent: the two normal groups that generated the data, drawn in base R",
                   covers = c("enumerate_lpa()", "get_best()"), tolerance = 0,
                   key = sprintf("seed %d, among %s", chosen$seed, chosen$among),
                   quantity = "number of classes with the lowest BIC, overall and within each distribution, two normal groups of 200")
  expect_identical(chosen$distribution[chosen$among == "all"], rep("normal", length(seeds)))
  # A third class is not preferred under any distribution whether or not its
  # fit ended: its BIC is higher by more than 10, fixed before the run.
  expect_true(all(chosen$margin > 10))
})
