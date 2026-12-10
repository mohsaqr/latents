# Bootstrap class stability, sensitivity(resample = "bootstrap") (Hennig 2007).
# The statistic is tested against hand counts and its invariances here; the
# comparison with fpc::clusterboot() and fpc::clujaccard() is in
# tests/equivalence/test-sensitivity-bootstrap.R.

two_profile_data <- function(seed = 7L, n = 120L) {
  set.seed(seed)
  data.frame(a = c(stats::rnorm(n / 2L, -2), stats::rnorm(n / 2L, 2)),
             b = c(stats::rnorm(n / 2L, -1.5), stats::rnorm(n / 2L, 1.5)))
}

two_profile_fit <- function() {
  lpa(two_profile_data(), c("a", "b"), n_profiles = 2L, n_starts = 2L, seed = 1L)
}

test_that("the Jaccard of each class is its best match, counted by hand", {
  jaccard <- latents:::.latents_class_jaccard
  reference <- c(1L, 1L, 2L, 2L, 3L)
  candidate <- c(2L, 2L, 1L, 1L, 1L)
  # Class 1 = candidate 2 exactly; class 2 shares 2 of 3 with candidate 1;
  # class 3 shares 1 of 3 with candidate 1.
  expect_identical(jaccard(reference, candidate, 3L, 2L), c(1, 2 / 3, 1 / 3))
  # A reference class absent from the resample scores 0, as 0/0 does in
  # fpc::clujaccard(zerobyzero = 0).
  expect_identical(jaccard(reference, candidate, 4L, 2L), c(1, 2 / 3, 1 / 3, 0))
  # An empty candidate class never wins and never divides by zero.
  expect_identical(jaccard(reference, candidate, 3L, 5L), c(1, 2 / 3, 1 / 3))
  expect_error(jaccard(reference, candidate[-1L], 3L, 2L), "same observations")
})

test_that("relabelling either partition permutes or keeps the Jaccards", {
  set.seed(3)
  reference <- sample.int(4L, 60L, replace = TRUE)
  candidate <- sample.int(3L, 60L, replace = TRUE)
  jaccard <- latents:::.latents_class_jaccard
  base <- jaccard(reference, candidate, 4L, 3L)
  # The refit's numbering is arbitrary: the maximum over its classes ignores it.
  expect_identical(jaccard(reference, c(3L, 1L, 2L)[candidate], 4L, 3L), base)
  # Renumbering the reference (new class k is old class order[k]) moves the rows.
  order <- c(4L, 2L, 1L, 3L)
  expect_identical(jaccard(match(reference, order), candidate, 4L, 3L), base[order])
})

test_that("a relabelled reference fit gives the same table, its rows permuted", {
  skip_on_cran()
  fit <- two_profile_fit()
  swapped <- latents:::.multilpa_permute_profiles(fit, c(2L, 1L))
  set.seed(42)
  original <- as.data.frame(sensitivity(fit, resample = "bootstrap", iter = 6L))
  set.seed(42)
  relabelled <- as.data.frame(sensitivity(swapped, resample = "bootstrap", iter = 6L))
  statistics <- setdiff(names(original), "profile")
  expected <- original[c(2L, 1L), statistics, drop = FALSE]
  row.names(expected) <- NULL
  expect_identical(relabelled[statistics], expected)
})

test_that("the table is tidy, reproducible under set.seed() and bounded", {
  skip_on_cran()
  fit <- two_profile_fit()
  set.seed(5)
  first <- sensitivity(fit, resample = "bootstrap", iter = 8L)
  set.seed(5)
  second <- sensitivity(fit, resample = "bootstrap", iter = 8L)
  expect_identical(first, second)
  table <- as.data.frame(first)
  expect_identical(class(table), "data.frame")
  expect_named(table, c("profile", "mean_jaccard", "jaccard_low", "jaccard_high",
                        "dissolution_rate", "recovery_rate", "n_resamples",
                        "n_dropped"))
  expect_identical(table$profile, 1:2)
  expect_identical(table$n_resamples, c(8L, 8L))
  expect_identical(table$n_dropped, c(0L, 0L))
  expect_true(all(table$jaccard_low <= table$mean_jaccard &
                    table$mean_jaccard <= table$jaccard_high))
  expect_true(all(table$jaccard_low >= 0 & table$jaccard_high <= 1))
  # Well-separated profiles are recovered in every resample (Hennig: > 0.75).
  expect_identical(table$recovery_rate, c(1, 1))
  expect_identical(table$dissolution_rate, c(0, 0))
  expect_output(print(first), "Profile stability over 8 bootstrap resamples")
})

test_that("the rates are the shares of resamples past Hennig's thresholds", {
  skip_on_cran()
  fit <- two_profile_fit()
  # Fixed per-resample Jaccards in place of the refits' make the summaries
  # checkable by hand: 0.5 is dissolved (<= 0.5), 0.75 is not recovered (> 0.75).
  values <- list(c(0.5, 1), c(0.75, 0.9), c(0.8, 0.2), c(1, 0.76))
  position <- 0L
  local_mocked_bindings(.latents_class_jaccard = function(...) {
    position <<- position + 1L
    values[[position]]
  })
  set.seed(1)
  table <- as.data.frame(sensitivity(fit, resample = "bootstrap", iter = 4L))
  expect_equal(table$mean_jaccard, c(mean(c(0.5, 0.75, 0.8, 1)), mean(c(1, 0.9, 0.2, 0.76))))
  expect_identical(table$dissolution_rate, c(0.25, 0.25))
  expect_identical(table$recovery_rate, c(0.5, 0.75))
  expect_equal(table$jaccard_low, c(stats::quantile(c(0.5, 0.75, 0.8, 1), 0.025, names = FALSE),
                                 stats::quantile(c(1, 0.9, 0.2, 0.76), 0.025, names = FALSE)))
})

test_that("the resamples are sample.int() draws, each unit once per resample", {
  skip_on_cran()
  fit <- two_profile_fit()
  seen <- list()
  resample_groups <- latents:::.multilpa_resample_groups
  local_mocked_bindings(.multilpa_resample_groups = function(data, rows_by_group, id, drawn) {
    seen[[length(seen) + 1L]] <<- drawn
    resample_groups(data, rows_by_group, id, drawn)
  })
  set.seed(9)
  quietly(sensitivity(fit, resample = "bootstrap", iter = 3L))
  set.seed(9)
  expected <- lapply(1:3, function(i) unique(sample(120L, 120L, replace = TRUE)))
  expect_identical(seen, expected)
})

test_that("a multilevel fit resamples its groups", {
  skip_on_cran()
  set.seed(4)
  data <- data.frame(school = rep(seq_len(16L), each = 8L),
                     a = c(stats::rnorm(64L, -2), stats::rnorm(64L, 2)),
                     b = c(stats::rnorm(64L, -1.5), stats::rnorm(64L, 1.5)))
  fit <- quietly(multilpa(data, c("a", "b"), "school", n_profiles = 2L,
                          n_group_classes = 1L, n_starts = 2L, seed = 1L))
  set.seed(2)
  table <- as.data.frame(sensitivity(fit, resample = "bootstrap", iter = 4L))
  expect_identical(nrow(table), 2L)
  expect_identical(table$n_resamples, c(4L, 4L))
})

test_that("serial and parallel bootstraps give the same table", {
  skip_on_cran()
  skip_on_os("windows")
  skip_if(!latents:::.latents_fork_safe(), "This BLAS cannot run safely in forked workers")
  fit <- two_profile_fit()
  set.seed(8)
  serial <- sensitivity(fit, resample = "bootstrap", iter = 4L)
  set.seed(8)
  parallel <- sensitivity(fit, resample = "bootstrap", iter = 4L, cores = 2L)
  expect_identical(parallel, serial)
})

test_that("the bootstrap refuses what it cannot resample, by class", {
  fit <- two_profile_fit()
  expect_error(sensitivity(fit, resample = "bootstrap", seeds = 1:3),
               class = "latents_bad_argument")
  expect_error(sensitivity(fit, resample = "bootstrap", tolerance = 1e-4),
               class = "latents_bad_argument")
  expect_error(sensitivity(fit, resample = "bootstrap", iter = 1L),
               class = "latents_bad_argument")
  expect_error(sensitivity(fit, resample = "bootstrap", iter = 2.5),
               class = "latents_bad_argument")
  expect_error(sensitivity(fit, seeds = 1:2, iter = 10L), class = "latents_bad_argument")
  expect_error(sensitivity(fit, resample = "jackknife"))
  data <- two_profile_data()
  data$w <- rep(c(1, 2), length.out = nrow(data))
  weighted <- quietly(lpa(data, c("a", "b"), n_profiles = 2L, weights = "w",
                          n_starts = 1L, seed = 1L))
  expect_error(sensitivity(weighted, resample = "bootstrap", iter = 2L),
               class = "latents_unsupported_sensitivity")
  transitions <- quietly(lta(engagement_small, vars = c("browse", "lectures"),
                             id = "student", time = "sequence", n_profiles = 2L,
                             n_starts = 1, max_iter = 50L, seed = 1L))
  expect_error(sensitivity(transitions, data = engagement_small, resample = "bootstrap",
                           iter = 2L), class = "latents_unsupported_sensitivity")
})

test_that("too few usable refits is an error, a few failures a warning", {
  fit <- two_profile_fit()
  local_mocked_bindings(.latents_refit_estimator = function(x) {
    function(...) stop("refit refused")
  })
  set.seed(1)
  expect_error(sensitivity(fit, resample = "bootstrap", iter = 3L),
               class = "latents_bootstrap_failed")
})

test_that("failed refits are counted, warned about and left out", {
  skip_on_cran()
  fit <- two_profile_fit()
  real <- latents:::.latents_refit_estimator(fit)
  calls <- 0L
  local_mocked_bindings(.latents_refit_estimator = function(x) {
    function(...) {
      calls <<- calls + 1L
      if (calls == 2L) stop("refit refused") else real(...)
    }
  })
  set.seed(1)
  expect_warning(table <- sensitivity(fit, resample = "bootstrap", iter = 4L),
                 class = "latents_sensitivity_dropped")
  expect_identical(as.data.frame(table)$n_resamples, c(3L, 3L))
  expect_identical(as.data.frame(table)$n_dropped, c(1L, 1L))
})

test_that("bootstrap refits use the reference fit's own search, not a reduced one", {
  skip_on_cran()
  data <- two_profile_data()
  fit <- lpa(data, c("a", "b"), n_profiles = 2L, n_starts = 7L, max_iter = 300L,
             tol = 1e-7, seed = 1L)
  real <- latents:::.latents_refit_estimator(fit)
  captured <- list()
  local_mocked_bindings(.latents_refit_estimator = function(x) {
    function(...) {
      captured[[length(captured) + 1L]] <<- list(...)
      real(...)
    }
  })
  set.seed(3)
  sensitivity(fit, resample = "bootstrap", iter = 2L)
  bootstrap <- captured
  captured <- list()
  sensitivity(fit, seeds = 1:2)
  seeds <- captured
  controls <- function(arguments) arguments[setdiff(names(arguments), c("data", "seed"))]
  # The bootstrap refits with exactly the arguments the seed sensitivity
  # replays the reference fit with (its own seed reproduces the fit), ...
  expect_identical(controls(bootstrap[[1L]]), controls(seeds[[1L]]))
  expect_identical(controls(bootstrap[[2L]]), controls(seeds[[1L]]))
  # ... which are the fit's stored search settings.
  expect_identical(bootstrap[[1L]]$n_starts, 7L)
  expect_identical(bootstrap[[1L]]$max_iter, fit$max_iter)
  expect_identical(bootstrap[[1L]]$tol, fit$tol)
  expect_identical(bootstrap[[1L]]$search, fit$search)
  stored <- latents:::.latents_refit_controls(fit, n_starts = 7L)
  expect_identical(bootstrap[[1L]]$n_screen, stored$n_screen)
  expect_identical(bootstrap[[1L]]$screen_iter, stored$screen_iter)
})

test_that("the seed table is what it was when resample is left out", {
  skip_on_cran()
  fit <- two_profile_fit()
  expect_identical(sensitivity(fit, seeds = 1:3, n_starts = 2L),
                   sensitivity(fit, seeds = 1:3, n_starts = 2L, resample = "seeds"))
})

# Fixes from the 2026-12-10 audit --------------------------------------------

test_that("two empty sets score 0 and a missing class label is refused", {
  jaccard <- latents:::.latents_class_jaccard
  # Reference class 3 and candidate class 3 are both empty: 0/0 counts as 0.
  expect_identical(jaccard(c(1L, 2L), c(1L, 2L), 3L, 3L), c(1, 1, 0))
  expect_error(jaccard(c(1L, NA), c(1L, 2L), 2L, 2L), "has a class")
})

test_that("a class is summarised over the resamples that contain it (Hennig's B*)", {
  skip_on_cran()
  fit <- two_profile_fit()
  members <- which(fit$subject_profiles == 1L)
  others <- which(fit$subject_profiles == 2L)
  # Resample 1 draws both classes; resamples 2 and 3 draw no member of class 1.
  draws <- list(c(members, others), others, others)
  set.seed(1)
  replicates <- quietly(latents:::.sensitivity_bootstrap_jaccard(
    fit, NULL, 3L, NULL, NULL, NULL, 1L, draws = draws))
  expect_identical(is.na(replicates$jaccard[, 1L]), c(FALSE, TRUE, TRUE))
  expect_false(anyNA(replicates$jaccard[, 2L]))
  local_mocked_bindings(.sensitivity_bootstrap_jaccard = function(...) replicates)
  table <- as.data.frame(sensitivity(fit, resample = "bootstrap", iter = 3L))
  expect_identical(table$n_resamples, c(1L, 3L))
  expect_identical(table$mean_jaccard[1L], replicates$jaccard[1L, 1L])
  expect_identical(table$jaccard_high[1L], replicates$jaccard[1L, 1L])
  expect_identical(table$mean_jaccard[2L], mean(replicates$jaccard[, 2L]))
  expect_identical(table$jaccard_high[2L],
                   stats::quantile(replicates$jaccard[, 2L], 0.975, names = FALSE))
})

test_that("a resample without every category is dropped, not refitted as another model", {
  skip_on_cran()
  set.seed(11)
  data <- data.frame(
    u1 = factor(c(sample(c("a", "b"), 60L, TRUE, c(0.9, 0.1)),
                  sample(c("a", "b"), 60L, TRUE, c(0.1, 0.9)))),
    u2 = factor(c(sample(c("a", "b"), 60L, TRUE, c(0.85, 0.15)),
                  sample(c("a", "b"), 60L, TRUE, c(0.15, 0.85)))),
    u3 = factor(c(sample(c("a", "b"), 60L, TRUE, c(0.9, 0.1)),
                  sample(c("a", "b"), 59L, TRUE, c(0.1, 0.9)), "c")))
  fit <- quietly(lca(data, c("u1", "u2", "u3"), n_classes = 2L, n_starts = 2L, seed = 1L))
  with_c <- seq_len(nrow(data))
  without_c <- with_c[-nrow(data)]
  set.seed(1)
  expect_warning(
    replicates <- latents:::.sensitivity_bootstrap_jaccard(
      fit, NULL, 3L, NULL, NULL, NULL, 1L, draws = list(with_c, without_c, with_c)),
    class = "latents_sensitivity_dropped")
  expect_identical(nrow(replicates$jaccard), 2L)
  expect_match(replicates$messages[2L], "every category")
})

test_that("noise and unconverged reference fits are refused by class", {
  skip_on_cran()
  data <- two_profile_data()
  noisy <- quietly(lpa(data, c("a", "b"), n_profiles = 2L, noise = TRUE,
                       n_starts = 1L, seed = 1L))
  expect_error(sensitivity(noisy, resample = "bootstrap", iter = 2L),
               class = "latents_unsupported_sensitivity")
  unconverged <- two_profile_fit()
  unconverged$converged <- FALSE
  expect_error(sensitivity(unconverged, resample = "bootstrap", iter = 2L),
               class = "latents_no_converge")
})

test_that("a lost worker is a dropped resample", {
  fit <- two_profile_fit()
  real <- latents:::.latents_map_candidates
  local_mocked_bindings(.latents_map_candidates = function(indices, fun, cores, on_lost = NULL, ...) {
    # Only the resample loop passes `on_lost`; the refits' own start loops do not.
    if (is.null(on_lost)) return(real(indices, fun, cores, ...))
    outcomes <- lapply(indices, fun)
    outcomes[[2L]] <- on_lost(2L, "the worker was lost")
    outcomes
  })
  set.seed(1)
  expect_warning(table <- sensitivity(fit, resample = "bootstrap", iter = 4L, cores = 2L),
                 class = "latents_sensitivity_dropped")
  expect_identical(as.data.frame(table)$n_dropped, c(1L, 1L))
})

test_that("cores reaches the worker pool", {
  fit <- two_profile_fit()
  seen <- NULL
  real <- latents:::.latents_map_candidates
  local_mocked_bindings(
    .latents_available_cores = function() 8L,
    .latents_map_candidates = function(indices, fun, cores, ...) {
      # The first call is the resample loop; the refits' start loops follow.
      if (is.null(seen)) seen <<- cores
      real(indices, fun, 1L, ...)
    })
  set.seed(1)
  sensitivity(fit, resample = "bootstrap", iter = 2L, cores = 2L)
  expect_identical(as.integer(seen), 2L)
})

test_that("a multilevel resample scores the rows of the drawn groups", {
  skip_on_cran()
  set.seed(4)
  data <- data.frame(school = rep(seq_len(16L), each = 8L),
                     a = c(stats::rnorm(64L, -2), stats::rnorm(64L, 2)),
                     b = c(stats::rnorm(64L, -1.5), stats::rnorm(64L, 1.5)))
  fit <- quietly(multilpa(data, c("a", "b"), "school", n_profiles = 2L,
                          n_group_classes = 1L, n_starts = 2L, seed = 1L))
  # Every group, in order: the refit sees the fitting data, so each class is
  # found again exactly.
  set.seed(2)
  replicates <- quietly(latents:::.sensitivity_bootstrap_jaccard(
    fit, NULL, 2L, NULL, NULL, NULL, 1L,
    draws = list(seq_len(16L), rev(seq_len(16L)))))
  expect_equal(replicates$jaccard[1L, ], c(1, 1))
  expect_equal(replicates$jaccard[2L, ], c(1, 1))
})

test_that("a factor mixture fit is refitted on resamples", {
  skip_on_cran()
  set.seed(5)
  factor_scores <- c(stats::rnorm(100L, -1.5), stats::rnorm(100L, 1.5))
  data <- as.data.frame(vapply(c(1, 0.8, 0.9, 0.7), function(loading) {
    loading * factor_scores + stats::rnorm(200L, sd = 0.6)
  }, numeric(200L)))
  names(data) <- paste0("y", 1:4)
  fit <- quietly(fmm(data, names(data), n_profiles = 2L, n_factors = 1L,
                     n_starts = 2L, seed = 1L))
  set.seed(6)
  table <- as.data.frame(quietly(sensitivity(fit, resample = "bootstrap", iter = 3L)))
  expect_identical(nrow(table), 2L)
  expect_true(all(table$mean_jaccard >= 0 & table$mean_jaccard <= 1))
})
