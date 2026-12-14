# sensitivity(grid, resample = "bootstrap"): how often each information
# criterion picks each candidate over bootstrap resamples (BEY-01). The design,
# references and tolerances are in equivalence/class-stability/README.md.

grid_data <- function() {
  set.seed(11)
  data.frame(a = c(stats::rnorm(100L, -2), stats::rnorm(100L, 2)),
             b = c(stats::rnorm(100L, -1.5), stats::rnorm(100L, 1.5)))
}

grid_fit <- function(data = grid_data()) {
  enumerate_lpa(data, c("a", "b"), n_profiles = 1:3, model = "EEI",
                n_starts = 3L, seed = 1L)
}

grid_draws <- function(n = 200L, iter = 20L) {
  set.seed(20261214)
  lapply(seq_len(iter), function(i) sample.int(n, n, replace = TRUE))
}

# The table on given resamples; the refit seeds come from the stream.
grid_table <- function(grid, draws, seed = 5L) {
  set.seed(seed)
  as.data.frame(latents:::.sensitivity_bootstrap_grid(
    grid, NULL, length(draws), NULL, NULL, NULL, 1L, draws = draws))
}

test_that("the counts are those of lpa() refits picked by hand (T1)", {
  skip_on_cran()
  data <- grid_data()
  grid <- grid_fit(data)
  draws <- grid_draws()
  table <- grid_table(grid, draws)
  set.seed(5L)
  seeds <- matrix(sample.int(.Machine$integer.max, length(draws) * 3L),
                  nrow = length(draws), byrow = TRUE)
  criteria <- latents:::.multilpa_enumeration_criteria()
  # One resample: refit each K with the exported verb, read its criteria.
  picks <- vapply(seq_along(draws), function(i) {
    resampled <- data[unique(draws[[i]]), , drop = FALSE]
    values <- vapply(1:3, function(k) {
      fit <- lpa(resampled, c("a", "b"), n_profiles = k, model = "EEI",
                 n_starts = 3L, seed = seeds[i, k])
      # A refit that did not converge is not eligible, as in a grid.
      if (!isTRUE(fit$converged)) return(rep(NA_real_, length(criteria)))
      wide <- latents:::.multilpa_information_criteria(fit, format = "wide")
      values <- vapply(criteria, function(name) wide[[name]], numeric(1))
      # AIC and BIC from their formulas, not from the package's table.
      values[["aic"]] <- -2 * fit$log_likelihood + 2 * fit$n_parameters
      values[["bic_individual"]] <- -2 * fit$log_likelihood +
        fit$n_parameters * log(nrow(resampled))
      values
    }, numeric(length(criteria)))
    apply(values, 1L, which.min)
  }, integer(length(criteria)))
  by_hand <- as.integer(t(vapply(1:3, function(k) rowSums(picks == k),
                                 numeric(length(criteria)))))
  expect_identical(table$selected, by_hand)
  expect_identical(table$n_profiles, rep(1:3, times = length(criteria)))
  # T3: the simulated two-class structure is what BIC finds in the resamples.
  bic <- subset(table, criterion == "bic" & n_profiles == 2L)
  expect_true(all(bic$selection_rate >= 0.8))
})

test_that("BIC picks agree with mclust wherever both reach the same maxima (T2)", {
  skip_on_cran()
  skip_if_not_installed("mclust")
  data <- grid_data()
  grid <- grid_fit(data)
  draws <- grid_draws()
  set.seed(5L)
  seeds <- matrix(sample.int(.Machine$integer.max, length(draws) * 3L),
                  nrow = length(draws), byrow = TRUE)
  compared <- vapply(seq_along(draws), function(i) {
    resampled <- data[unique(draws[[i]]), , drop = FALSE]
    n <- nrow(resampled)
    reference <- mclust::mclustBIC(
      resampled, G = 1:3, modelNames = "EEI", verbose = FALSE,
      control = mclust::emControl(tol = c(1e-10, 1e-10)))
    reference_bic <- as.numeric(reference[, "EEI"])
    fits <- lapply(1:3, function(k) {
      lpa(resampled, c("a", "b"), n_profiles = k, model = "EEI",
          n_starts = 3L, seed = seeds[i, k])
    })
    ours <- vapply(fits, function(fit) fit$log_likelihood, numeric(1))
    parameters <- vapply(fits, function(fit) as.numeric(fit$n_parameters), numeric(1))
    # mclust's BIC is 2 logL - p log(n): the log likelihood it reached.
    theirs <- (reference_bic + parameters * log(n)) / 2
    same_maxima <- all(abs(ours - theirs) < 1e-4)
    our_bic <- -2 * ours + parameters * log(n)
    c(same = as.numeric(same_maxima),
      ours = which.min(our_bic), theirs = which.max(reference_bic),
      # K = 1 is closed form: the two likelihoods are one number.
      one_class = abs(ours[[1L]] - theirs[[1L]]))
  }, numeric(4))
  same <- compared["same", ] == 1
  expect_lt(max(compared["one_class", ]), 1e-6)
  expect_gte(sum(same), length(draws) / 2)
  expect_identical(compared["ours", same], compared["theirs", same])
  # Where every resample compares, the table's BIC counts are mclust's picks.
  skip_if(!all(same), "some resamples reached different maxima in mclust")
  bic <- subset(grid_table(grid, draws),
                criterion == "bic" & convention %in% c("individuals", NA))
  expect_identical(bic$selected, tabulate(compared["theirs", ], nbins = 3L))
})

test_that("counts sum to the resamples, shares to one, and set.seed() fixes the table", {
  skip_on_cran()
  grid <- grid_fit()
  set.seed(3)
  first <- sensitivity(grid, resample = "bootstrap", iter = 4L)
  set.seed(3)
  second <- sensitivity(grid, resample = "bootstrap", iter = 4L)
  expect_identical(first, second)
  expect_s3_class(first, "latents_table")
  table <- as.data.frame(first)
  expect_identical(class(table), "data.frame")
  expect_named(table, c("criterion", "convention", "candidate", "n_profiles", "model",
                        "selected", "selection_rate", "reference", "refit_rate",
                        "n_resamples", "n_dropped"))
  key <- paste(table$criterion, table$convention)
  expect_true(all(tapply(table$selected, key, sum) == table$n_resamples[[1L]]))
  expect_equal(unname(c(tapply(table$selection_rate, key, sum))),
               rep(1, length(unique(key))))
  expect_true(all(tapply(table$reference, key, sum) == 1L))
  expect_true(all(table$refit_rate >= 0 & table$refit_rate <= 1))
  expect_identical(table$n_resamples + table$n_dropped, rep(4L, nrow(table)))
  # The grid's own pick is the one its summary reports.
  own <- summary(grid)$best
  marked <- subset(table, reference)
  expect_identical(marked$n_profiles, own$n_profiles)
  expect_output(print(first), "bootstrap")
})

test_that("a candidate that never converges is never picked and is reported", {
  skip_on_cran()
  grid <- grid_fit()
  # One EM iteration: the mixtures cannot converge, the one-class model can.
  set.seed(2)
  result <- tryCatch(
    withCallingHandlers(
      sensitivity(grid, resample = "bootstrap", iter = 3L, max_iter = 1L),
      latents_sensitivity_dropped = function(condition) invokeRestart("muffleWarning")),
    latents_bootstrap_failed = function(condition) condition)
  # If no candidate converges in one iteration there is no table at all.
  skip_if(inherits(result, "latents_bootstrap_failed"),
          "no candidate converged in one iteration")
  table <- as.data.frame(result)
  expect_true(any(table$refit_rate < 1))
  expect_true(all(subset(table, refit_rate == 0)$selected == 0L))
})

test_that("the grid bootstrap refuses what it cannot resample, by class", {
  skip_on_cran()
  grid <- grid_fit()
  # A grid stays refused for seed sensitivity: the default path is unchanged.
  expect_error(sensitivity(grid), class = "latents_not_a_fit")
  expect_error(sensitivity(grid, resample = "bootstrap", iter = 1L),
               class = "latents_bad_argument")
  expect_error(sensitivity(grid, resample = "bootstrap", seeds = 1:3),
               class = "latents_bad_argument")
  one <- enumerate_lpa(grid_data(), c("a", "b"), n_profiles = 2L, model = "EEI",
                       n_starts = 2L, seed = 1L)
  expect_error(sensitivity(one, resample = "bootstrap", iter = 2L),
               class = "latents_unsupported_sensitivity")
  multilevel <- grid
  multilevel$table$n_group_classes[[2L]] <- 2L
  expect_error(sensitivity(multilevel, resample = "bootstrap", iter = 2L),
               class = "latents_unsupported_sensitivity")
  other <- structure(list(), class = "latents_transition_enumeration")
  expect_error(sensitivity(other, resample = "bootstrap", iter = 2L),
               class = "latents_unsupported_sensitivity")
})

test_that("a class grid is resampled too", {
  skip_on_cran()
  set.seed(4)
  membership <- rep(1:2, each = 100L)
  items <- as.data.frame(lapply(1:4, function(j) {
    stats::rbinom(200L, 1L, c(0.9, 0.15)[membership])
  }))
  names(items) <- paste0("u", 1:4)
  grid <- enumerate_lca(items, names(items), n_classes = 1:2, n_starts = 3L, seed = 1L)
  set.seed(8)
  table <- as.data.frame(sensitivity(grid, resample = "bootstrap", iter = 4L))
  bic <- subset(table, criterion == "bic" & n_profiles == 2L)
  expect_true(all(bic$selected + 0L <= bic$n_resamples))
  expect_true(all(tapply(table$selected, paste(table$criterion, table$convention),
                         sum) == table$n_resamples[[1L]]))
})

test_that("the seed table and the class-stability table are what they were", {
  skip_on_cran()
  fit <- get_candidate(grid_fit(), 2L)
  seeds <- sensitivity(fit, seeds = 1:2)
  expect_s3_class(seeds, "latents_sensitivity")
  expect_named(seeds, c("seed", "log_likelihood", "converged", "iterations",
                        "optimum", "best", "agreement"))
  set.seed(1)
  stability <- as.data.frame(sensitivity(fit, resample = "bootstrap", iter = 3L))
  expect_named(stability, c("profile", "mean_jaccard", "jaccard_low", "jaccard_high",
                            "dissolution_rate", "recovery_rate", "n_resamples",
                            "n_dropped"))
})
