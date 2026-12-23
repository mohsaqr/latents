# enumerate_lpa(distribution = ): the grid over numbers of profiles, covariance
# structures and within-profile distributions (BEY-10). The grid estimates
# nothing of its own: every candidate is the direct lpa() fit.

grid_design <- function(n = 240L, seed = 20261221L) {
  set.seed(seed)
  membership <- rep(1:2, each = n / 2L)
  w <- rgamma(n, 4, 4)
  values <- rbind(c(0, 0), c(6, -5))[membership, ] +
    (rbind(c(2, 1), c(-1.5, 2))[membership, ] * abs(rnorm(n)) +
       matrix(rnorm(n * 2L, sd = 0.7), n, 2L)) / sqrt(w)
  data.frame(a = values[, 1L], b = values[, 2L])
}
grid_vars <- c("a", "b")
grid_distributions <- c("normal", "t", "skew_normal", "skew_t")
# A model with more profiles than the data have may not converge in the
# iterations given; the grid says so in one warning (tested below), which the
# tests that fit such models set aside with quietly().
without_call <- function(fit) {
  fit$call <- NULL
  fit
}

test_that("every candidate of the grid is the direct fit of its cell", {
  data <- grid_design()
  grid <- enumerate_lpa(data, grid_vars, n_profiles = 1:2, model = c("VVI", "EEE"),
                        distribution = grid_distributions, n_starts = 2, seed = 3)
  expect_s3_class(grid, "latents_distribution_enumeration")
  table <- get_candidates(grid)
  expect_identical(nrow(table), 16L)
  expect_identical(table$candidate[c(1L, 16L)], c("profiles1_VVI_normal", "profiles2_EEE_skew_t"))
  expect_named(table, c("candidate", "n_profiles", "distribution", "model", "log_likelihood",
                        "n_parameters", "aic", "bic", "sabic", "entropy", "smallest_profile",
                        "min_df", "converged", "boundary", "n_best_replicated", "error"))
  structure_arguments <- list(
    VVI = list(variance_model = "varying", covariance_model = "diagonal"),
    EEE = list(variance_model = "equal", covariance_model = "full"))
  invisible(lapply(seq_len(nrow(table)), function(row) {
    cell <- table[row, ]
    direct <- if (identical(cell$distribution, "normal")) {
      lpa(data, grid_vars, cell$n_profiles, model = cell$model, n_starts = 2, seed = 3)
    } else {
      do.call(lpa, c(list(data = data, vars = grid_vars, n_profiles = cell$n_profiles,
                          distribution = cell$distribution, n_starts = 2, seed = 3),
                     structure_arguments[[cell$model]]))
    }
    candidate <- get_candidate(grid, cell$candidate)
    expect_identical(without_call(candidate), without_call(direct), info = cell$candidate)
    expect_identical(cell$log_likelihood, as.numeric(logLik(direct)), info = cell$candidate)
    expect_identical(cell$n_parameters, as.integer(direct$n_parameters), info = cell$candidate)
    # The candidate's call names the data and fits the same model again.
    expect_identical(deparse(candidate$call$data), "data")
    expect_identical(without_call(eval(candidate$call)), without_call(direct),
                     info = cell$candidate)
  }))
})

test_that("the grid's criteria are one formula for every distribution", {
  data <- grid_design()
  grid <- enumerate_lpa(data, grid_vars, n_profiles = 1:2, model = "VVI",
                        distribution = grid_distributions, n_starts = 2, seed = 3)
  table <- as.data.frame(grid)
  n <- nrow(data)
  expect_equal(table$aic, -2 * table$log_likelihood + 2 * table$n_parameters, tolerance = 1e-12)
  expect_equal(table$bic, -2 * table$log_likelihood + log(n) * table$n_parameters,
               tolerance = 1e-12)
  expect_equal(table$sabic, -2 * table$log_likelihood + log((n + 2) / 24) * table$n_parameters,
               tolerance = 1e-12)
  # The same numbers as each fit's own table.
  normal <- get_candidate(grid, "profiles2_VVI_normal")
  expect_equal(table$bic[table$candidate == "profiles2_VVI_normal"], normal$bic_individual,
               tolerance = 1e-12)
  skew_t <- as.data.frame(get_candidate(grid, "profiles2_VVI_skew_t"), what = "fit")
  at <- table$candidate == "profiles2_VVI_skew_t"
  expect_equal(table$bic[at], skew_t$bic, tolerance = 1e-12)
  expect_equal(table$entropy[at], skew_t$entropy, tolerance = 1e-12)
  expect_true(all(is.na(table$entropy[table$n_profiles == 1L])))
  expect_equal(table$smallest_profile[table$n_profiles == 1L], rep(1, 4L), tolerance = 1e-12)
  expect_true(all(is.na(table$min_df[table$distribution %in% c("normal", "skew_normal")])))
  expect_true(all(table$min_df[table$distribution %in% c("t", "skew_t")] >= 2))
  # Parameters: normal 4 and 9, t one df per profile more, skews 2 per profile more.
  expect_identical(table$n_parameters, c(4L, 9L, 5L, 11L, 6L, 13L, 7L, 15L))
  # A model that contains another has at least its log likelihood.
  wide <- stats::setNames(table$log_likelihood, table$candidate)
  # One profile fitted to these two groups has lighter tails than a normal
  # one: the degrees of freedom of the t model reach their bound of 200, and
  # the profile is reported at its normal limit.
  expect_gte(wide[["profiles1_VVI_skew_normal"]], wide[["profiles1_VVI_normal"]] - 1e-6)
  expect_gte(wide[["profiles1_VVI_skew_t"]], wide[["profiles1_VVI_t"]] - 1e-6)
  expect_equal(wide[["profiles1_VVI_t"]], wide[["profiles1_VVI_normal"]], tolerance = 1e-9)
  expect_identical(table$min_df[table$candidate == "profiles1_VVI_t"], Inf)
})

test_that("get_best() names the lowest converged candidate overall and within each distribution", {
  data <- grid_design()
  grid <- quietly(
    enumerate_lpa(data, grid_vars, n_profiles = 1:3, model = "VVI",
                          distribution = c("skew_t", "normal"), n_starts = 2, seed = 3),
    classes = c("latents_no_converge", "latents_boundary"))
  table <- get_candidates(grid)
  best <- get_best(grid)
  expect_named(best, c("criterion", "among", "candidate", "n_profiles", "distribution", "model",
                       "value", "unfinished_below"))
  expect_identical(best$among, rep(c("all", "skew_t", "normal"), each = 3L))
  expect_identical(best$criterion, rep(c("aic", "bic", "sabic"), 3L))
  invisible(lapply(seq_len(nrow(best)), function(row) {
    scope <- best$among[[row]]
    within <- table[table$converged & (scope == "all" | table$distribution == scope), ]
    expect_identical(best$value[[row]], min(within[[best$criterion[[row]]]]))
    expect_identical(best$candidate[[row]],
                     within$candidate[[which.min(within[[best$criterion[[row]]]])]])
    # `unfinished_below`: the lowest unfinished candidate under the chosen value.
    open <- table[!table$converged & (scope == "all" | table$distribution == scope), ]
    open <- open[open[[best$criterion[[row]]]] < best$value[[row]], ]
    expect_identical(best$unfinished_below[[row]],
                     if (nrow(open) == 0L) NA_character_ else {
                       open$candidate[[which.min(open[[best$criterion[[row]]]])]]
                     })
  }))
  expect_identical(as.data.frame(summary(grid)), as.data.frame(best))
  # Invariant: the order of `distribution` moves rows, not numbers.
  turned <- quietly(
    enumerate_lpa(data, grid_vars, n_profiles = 1:3, model = "VVI",
                            distribution = c("normal", "skew_t"), n_starts = 2, seed = 3),
    classes = c("latents_no_converge", "latents_boundary"))
  turned_table <- as.data.frame(turned)
  expect_identical(turned_table[match(table$candidate, turned_table$candidate), "log_likelihood"],
                   table$log_likelihood)
  expect_output(print(grid), "Lowest BIC")
  expect_output(print(grid), "profiles2_VVI_skew_t")
})

test_that("one skewed group is several normal profiles and one skewed profile", {
  # Quantiles of a skew-normal variable: no sampling, one group.
  skewed <- data.frame(score = 2 * abs(qnorm((seq_len(400L) + 400) / 801)) +
                         0.5 * qnorm(((seq_len(400L) * 7919L) %% 401L) / 401))
  grid <- quietly(
    enumerate_lpa(skewed, "score", n_profiles = 1:3, model = "VVI",
                          distribution = c("normal", "skew_normal", "skew_t"), n_starts = 5,
                          seed = 1),
    classes = c("latents_no_converge", "latents_boundary"))
  best <- get_best(grid)
  bic <- best[best$criterion == "bic", ]
  expect_gt(bic$n_profiles[bic$among == "normal"], 1L)
  expect_identical(bic$n_profiles[bic$among == "skew_normal"], 1L)
  expect_identical(bic$n_profiles[bic$among == "skew_t"], 1L)
  expect_identical(bic$n_profiles[bic$among == "all"], 1L)
  expect_true(bic$distribution[bic$among == "all"] %in% c("skew_normal", "skew_t"))
})

test_that("`distribution = \"normal\"` leaves the released grid as it was", {
  data <- grid_design()
  plain <- quietly(enumerate_lpa(data, grid_vars, n_profiles = 1:2, model = "VVI", n_starts = 2,
                                 seed = 3), classes = "latents_single_start")
  named <- quietly(enumerate_lpa(data, grid_vars, n_profiles = 1:2, model = "VVI", n_starts = 2,
                                 seed = 3, distribution = "normal"),
                   classes = "latents_single_start")
  expect_s3_class(plain, "multilpa_enumeration")
  expect_identical(as.data.frame(named), as.data.frame(plain))
  expect_identical(formals(enumerate_lpa)$distribution, "normal")
})

test_that("a structure given by its switches is one structure, and `model = NULL` is VVI", {
  data <- grid_design()
  switched <- enumerate_lpa(data, grid_vars, n_profiles = 2, covariance_model = "full",
                            distribution = c("normal", "t"), n_starts = 2, seed = 3)
  expect_identical(as.data.frame(switched)$model, c("VVV", "VVV"))
  coded <- enumerate_lpa(data, grid_vars, n_profiles = 2, model = "VVV",
                         distribution = c("normal", "t"), n_starts = 2, seed = 3)
  expect_identical(as.data.frame(switched)$log_likelihood, as.data.frame(coded)$log_likelihood)
  default <- enumerate_lpa(data, grid_vars, n_profiles = 1, model = NULL, distribution = "t",
                           n_starts = 1, seed = 3)
  expect_identical(as.data.frame(default)$model, "VVI")
  basic <- enumerate_lpa(data, grid_vars, n_profiles = 1, distribution = "skew_normal",
                         n_starts = 1, seed = 3)
  expect_identical(as.data.frame(basic)$model, c("EEI", "VVI", "EEE", "VVV"))
  fixed <- enumerate_lpa(data, grid_vars, n_profiles = 1, model = "VVI",
                         distribution = c("normal", "skew_normal", "t"), df = 7, n_starts = 1,
                         seed = 3)
  expect_identical(as.data.frame(fixed)$min_df, c(NA, NA, 7))
})

test_that("a grid over distributions refuses what it cannot fit, by class", {
  data <- grid_design()
  expect_error(enumerate_lpa(data, grid_vars, 1:2, distribution = "cauchy"),
               class = "latents_bad_argument")
  expect_error(enumerate_lpa(data, grid_vars, 1:2, distribution = character()),
               class = "latents_bad_argument")
  expect_error(enumerate_lpa(data, grid_vars, 1:2, model = "EII", distribution = "t"),
               class = "latents_unsupported_distribution")
  expect_error(enumerate_lpa(data, grid_vars, 1:2, model = "VVI", distribution = "t", cv = 5),
               class = "latents_unsupported_distribution")
  expect_error(enumerate_lpa(data, grid_vars, 1:2, model = "VVI", distribution = "t",
                             defaults = "mplus"),
               class = "latents_unsupported_distribution")
  expect_error(enumerate_lpa(data, grid_vars, 1:2, model = "VVI", distribution = "t",
                             covariance_model = "full"),
               class = "latents_bad_argument")
  expect_error(enumerate_lpa(data, grid_vars, 1:2, model = "VVI",
                             distribution = c("normal", "skew_normal"), df = 4),
               class = "latents_bad_argument")
  expect_error(enumerate_lpa(data, grid_vars, c(1, 2.5), model = "VVI", distribution = "t"),
               class = "latents_bad_argument")
  expect_error(enumerate_lpa(data, grid_vars, 1:2, model = "VVI", distribution = "t", id = "a"),
               class = "latents_bad_argument")
  holed <- data
  holed$a[[2L]] <- NA
  expect_error(enumerate_lpa(holed, grid_vars, 1, model = "VVI", distribution = "t"),
               class = "latents_unsupported_distribution")
})

test_that("a candidate is taken by name, and a failed one keeps its row", {
  data <- grid_design()
  grid <- quietly(
    enumerate_lpa(data, grid_vars, n_profiles = 1:2, model = c("VVI", "VVV"),
                          distribution = c("t", "skew_normal"), n_starts = 1, seed = 3),
    classes = c("latents_no_converge", "latents_boundary"))
  expect_s3_class(get_candidate(grid, "profiles2_VVV_t"), "latents_lpa_distribution")
  expect_error(get_candidate(grid, "profiles9_VVV_t"), class = "latents_unknown_candidate")
  expect_error(get_candidate(grid, 2), class = "latents_unknown_candidate")
  expect_error(get_candidate(grid, 2, model = "VVV"), class = "latents_unknown_candidate")
  expect_error(get_candidate(grid), class = "latents_unknown_candidate")
  expect_error(get_candidate(grid, 2, n_group_classes = 2), class = "latents_bad_argument")
  one <- enumerate_lpa(data, grid_vars, n_profiles = 1:2, model = "VVI", distribution = "t",
                       n_starts = 1, seed = 3)
  expect_identical(get_candidate(one, 2)$n_profiles, 2L)
  # Four profiles of six rows: one of them starts with a single row.
  small <- data[c(1:3, 121:123), ]
  failed <- quietly(
    enumerate_lpa(small, grid_vars, n_profiles = c(1, 4), model = "VVV",
                            distribution = "skew_normal", n_starts = 2, seed = 1),
    classes = c("latents_no_converge", "latents_boundary"))
  table <- as.data.frame(failed)
  expect_identical(nrow(table), 2L)
  expect_true(is.na(table$log_likelihood[[2L]]))
  expect_false(is.na(table$error[[2L]]))
  expect_true(is.na(table$error[[1L]]))
  expect_error(get_candidate(failed, "profiles4_VVV_skew_normal"),
               class = "latents_failed_candidate")
  expect_output(print(failed), "could not be fitted")
})

test_that("candidates out of iterations are named in one warning and left out of get_best()", {
  data <- grid_design()
  expect_warning(
    grid <- enumerate_lpa(data, grid_vars, n_profiles = 1:2, model = "VVI",
                          distribution = c("skew_normal", "skew_t"), n_starts = 1, seed = 3,
                          max_iter = 2),
    class = "latents_no_converge")
  table <- get_candidates(grid)
  expect_identical(table$converged, rep(FALSE, 4L))
  expect_false(anyNA(table$log_likelihood))
  best <- get_best(grid)
  expect_true(all(is.na(best$candidate)))
  # With no converged candidate, the lowest unfinished one of each scope is named.
  expect_identical(best$unfinished_below, vapply(seq_len(nrow(best)), function(row) {
    within <- table[best$among[[row]] == "all" | table$distribution == best$among[[row]], ]
    within$candidate[[which.min(within[[best$criterion[[row]]]])]]
  }, character(1)))
  expect_output(print(grid), "Not converged, and lower in BIC")
  expect_warning(
    enumerate_lpa(data, grid_vars, n_profiles = 1:2, model = "VVI",
                  distribution = c("skew_normal", "skew_t"), n_starts = 1, seed = 3, max_iter = 2),
    "4 of 4 candidates did not converge")
})

test_that("the grid's plot is BIC by profiles with a line per distribution", {
  skip_if_not_installed("ggplot2")
  data <- grid_design()
  grid <- enumerate_lpa(data, grid_vars, n_profiles = 1:2, model = "VVI",
                        distribution = c("normal", "skew_t"), n_starts = 1, seed = 3)
  drawn <- plot(grid)
  expect_s3_class(drawn, "ggplot")
  expect_identical(nrow(drawn$data), 4L)
  expect_identical(levels(drawn$data$distribution), c("normal", "skew_t"))
  expect_warning(plot(grid, what = "aic"), class = "latents_unused_argument")
  # The verbs of the other grids say what this grid is, by class.
  expect_error(plot_enumeration(grid), class = "latents_bad_argument")
})

test_that("an unfinished candidate below the chosen one is named, and none when all converged", {
  # Two separated skew-normal groups: every candidate converges in the default
  # iterations; with five iterations no skew-normal candidate does, and the
  # two-profile one is already far below the one-profile one in BIC.
  set.seed(4)
  half <- abs(rnorm(300))
  data <- data.frame(a = rep(c(0, 9), each = 150L) + 2 * half + rnorm(300, sd = 0.5),
                     b = rep(c(0, -9), each = 150L) + 1.5 * half + rnorm(300, sd = 0.5))
  finished <- enumerate_lpa(data, c("a", "b"), n_profiles = 1:2, model = "VVI",
                            distribution = c("normal", "skew_normal"), n_starts = 2, seed = 1)
  expect_true(all(get_candidates(finished)$converged))
  expect_true(all(is.na(get_best(finished)$unfinished_below)))
  expect_warning(
    cut <- enumerate_lpa(data, c("a", "b"), n_profiles = 1:2, model = "VVI",
                         distribution = c("normal", "skew_normal"), n_starts = 1, seed = 1,
                         max_iter = 5),
    "unfinished_below", class = "latents_no_converge")
  table <- get_candidates(cut)
  best <- get_best(cut)
  bic <- best[best$criterion == "bic", ]
  skewed <- table[table$distribution == "skew_normal", ]
  expect_identical(skewed$converged, c(FALSE, FALSE))
  expect_true(is.na(bic$candidate[bic$among == "skew_normal"]))
  expect_identical(bic$unfinished_below[bic$among == "skew_normal"],
                   skewed$candidate[[which.min(skewed$bic)]])
  expect_identical(bic$unfinished_below[bic$among == "skew_normal"], "profiles2_VVI_skew_normal")
  # Invariant: the column never names a converged candidate, nor one above the chosen value.
  named <- best[!is.na(best$unfinished_below), ]
  expect_false(any(table$converged[match(named$unfinished_below, table$candidate)]))
})
