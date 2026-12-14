# monte_carlo() over several sample sizes: the shares each criterion gives
# each number of classes, the Wilson interval, the common replication
# streams, ICL, and the refusals. Designs: equivalence/power-classes/README.md.

sizes_population <- function(distance) {
  set.seed(8)
  # The carrier sample has the population's two classes (75 rows each), so
  # that neither class of the given values is empty in it.
  shift <- rep(c(0, distance), each = 75L)
  design <- data.frame(y1 = stats::rnorm(150) + shift, y2 = stats::rnorm(150) + shift)
  lpa(design, c("y1", "y2"), n_profiles = 2, model = "EEI", max_iter = 0,
      start = list(means = rbind(c(0, 0), c(distance, distance)),
                   variances = rbind(c(1, 1), c(1, 1)),
                   profile_probabilities = rbind(c(0.5, 0.5)),
                   group_probabilities = 1))
}

sizes_criteria <- c("aic", "bic", "sabic", "icl")

# Failed replications are part of a small-sample study: they are counted in
# `n_invalid`, and their warning is not what these tests are about.
sizes_study <- function(population, n, seed, reps = 20L, ...) {
  withCallingHandlers(
    monte_carlo(population, n = n, reps = reps, n_classes = 1:3,
                n_starts = 2, seed = seed, criteria = sizes_criteria, ...),
    latents_failed_replicates = function(condition) invokeRestart("muffleWarning"))
}

separated <- local({
  study <- NULL
  function() {
    if (is.null(study)) study <<- sizes_study(sizes_population(4), c(200, 400), seed = 11)
    study
  }
})

test_that("a well-separated design picks the true number of classes nearly always", {
  skip_on_cran()
  study <- separated()
  expect_s3_class(study, "latents_monte_carlo_sizes")
  power <- as.data.frame(study)
  expect_s3_class(power, "data.frame")
  expect_identical(names(power),
                   c("n", "criterion", "true_classes", "share_k1", "share_k2", "share_k3",
                     "under", "over", "correct", "conf_low", "conf_high", "n_correct",
                     "n_valid", "n_invalid"))
  # One row per sample size and criterion.
  expect_identical(power$n, rep(c(200L, 400L), each = 4L))
  expect_identical(power$criterion, rep(sizes_criteria, 2L))
  expect_identical(unique(power$true_classes), 2L)
  bic <- subset(power, criterion == "bic")
  expect_true(all(bic$correct >= 0.9))
  expect_identical(bic$correct, bic$share_k2)
  # The shares of a row are a distribution over the candidates.
  expect_equal(power$share_k1 + power$share_k2 + power$share_k3, rep(1, nrow(power)))
  expect_equal(power$under + power$correct + power$over, rep(1, nrow(power)))
  expect_identical(power$under, power$share_k1)
  expect_identical(power$over, power$share_k3)
  expect_true(all(power$conf_low <= power$correct & power$correct <= power$conf_high))
  expect_identical(power$n_valid + power$n_invalid, rep(20L, nrow(power)))
  expect_output(print(study), "Sample-size study: 20 replications at each of n = 200, 400")
  expect_output(print(study), "Population: 2 classes; candidates: 1, 2, 3")
  models <- summary(study)
  expect_identical(models$n, rep(c(200L, 400L), each = 3L))
})

test_that("a tiny sample of close classes does not pick the true number", {
  skip_on_cran()
  study <- sizes_study(sizes_population(1), c(20, 40), seed = 12)
  bic <- subset(as.data.frame(study), criterion == "bic" & n == 20)
  expect_gt(bic$n_valid, 0L)
  expect_lte(bic$correct, 0.5)
  expect_gt(bic$under, 0.5)
  # The interval says so too: it lies below the well-separated design's share.
  expect_lt(bic$conf_high, 0.9)
})

test_that("the interval is Wilson's, by hand and by prop.test()", {
  # 17 of 20 at 95%: z = 1.959964, p = 0.85.
  z <- stats::qnorm(0.975)
  centre <- (0.85 + z^2 / 40) / (1 + z^2 / 20)
  half <- z * sqrt(0.85 * 0.15 / 20 + z^2 / 1600) / (1 + z^2 / 20)
  interval <- .mc_wilson(17L, 20L, 0.95)
  expect_equal(c(interval$conf_low, interval$conf_high), c(centre - half, centre + half),
               tolerance = 1e-12)
  # The same numbers written out: 0.6396 and 0.9476.
  expect_equal(round(c(interval$conf_low, interval$conf_high), 4), c(0.6396, 0.9476))
  counts <- c(0L, 1L, 7L, 19L, 20L)
  intervals <- .mc_wilson(counts, rep(20L, 5L), 0.9)
  reference <- vapply(counts, function(count) {
    as.vector(stats::prop.test(count, 20L, conf.level = 0.9, correct = FALSE)$conf.int)
  }, numeric(2))
  expect_equal(intervals$conf_low, reference[1L, ], tolerance = 1e-8)
  expect_equal(intervals$conf_high, reference[2L, ], tolerance = 1e-8)
  # No and all successes end at 0 and 1; no trials give no interval.
  expect_identical(intervals$conf_low[1L], 0)
  expect_identical(intervals$conf_high[5L], 1)
  none <- .mc_wilson(0L, 0L, 0.95)
  expect_true(is.na(none$conf_low) && is.na(none$conf_high))
  skip_on_cran()
  # The study's intervals are that formula on its counts, at its `level`.
  best <- get_best(separated())
  expected <- .mc_wilson(best$chosen, best$n_valid, 0.95)
  expect_identical(best$conf_low, expected$conf_low)
  expect_identical(best$conf_high, expected$conf_high)
  power <- as.data.frame(separated())
  from_counts <- .mc_wilson(power$n_correct, power$n_valid, 0.95)
  expect_identical(power$conf_low, from_counts$conf_low)
  expect_identical(power$conf_high, from_counts$conf_high)
})

test_that("the shares are the criterion's choices counted over the replications", {
  skip_on_cran()
  study <- separated()
  candidates <- get_candidates(study)
  expect_true(all(c("n", "replication", "model", "n_classes", "icl") %in% names(candidates)))
  power <- as.data.frame(study)
  recount <- function(size, criterion) {
    rows <- candidates[candidates$n == size, , drop = FALSE]
    complete <- tapply(rows$valid, rows$replication, all)
    kept <- rows[rows$replication %in% names(complete)[complete], , drop = FALSE]
    choice <- vapply(split(kept, kept$replication), function(one) {
      one$n_classes[which.min(one[[criterion]])]
    }, integer(1))
    c(n_valid = length(choice), n_correct = sum(choice == 2L))
  }
  recounted <- t(mapply(recount, power$n, power$criterion))
  expect_identical(as.vector(recounted[, "n_valid"]), power$n_valid)
  expect_identical(as.vector(recounted[, "n_correct"]), power$n_correct)
  expect_equal(power$correct, power$n_correct / power$n_valid)
  # ICL is BIC plus twice the classification entropy: never below BIC, and
  # BIC itself for one class, which has no entropy.
  valid <- candidates[candidates$valid, , drop = FALSE]
  expect_true(all(valid$icl - valid$bic >= -1e-8))
  one_class <- valid[valid$n_classes == 1L, , drop = FALSE]
  expect_equal(one_class$icl, one_class$bic, tolerance = 1e-8)
  expect_true(any(valid$icl - valid$bic > 1e-6))
})

test_that("one seed reproduces a study, whatever the order of the sample sizes", {
  skip_on_cran()
  # The population is built first: building it draws from the caller's stream.
  population <- sizes_population(4)
  kind <- RNGkind()
  set.seed(42)
  expected <- stats::runif(1)
  set.seed(42)
  first <- sizes_study(population, c(150, 60), seed = 3, reps = 6L)
  expect_identical(RNGkind(), kind)
  expect_identical(stats::runif(1), expected)
  second <- sizes_study(population, c(150, 60), seed = 3, reps = 6L)
  reversed <- sizes_study(population, c(60, 150), seed = 3, reps = 6L)
  expect_identical(as.data.frame(second), as.data.frame(first))
  expect_identical(as.data.frame(reversed), as.data.frame(first))
  expect_identical(get_candidates(reversed), get_candidates(first))
  expect_identical(get_best(reversed), get_best(first))
  expect_identical(as.data.frame(first)$n, rep(c(60L, 150L), each = 4L))
  # A sample size's rows are the study at that size alone under the seed.
  alone <- sizes_study(population, 60, seed = 3, reps = 6L)
  expect_s3_class(alone, "latents_monte_carlo")
  together <- subset(get_candidates(first), n == 60, select = -n)
  row.names(together) <- NULL
  expect_identical(together, get_candidates(alone))
  # Another seed is another study.
  other <- sizes_study(population, c(150, 60), seed = 4, reps = 6L)
  expect_false(identical(get_candidates(other)$log_likelihood,
                         get_candidates(first)$log_likelihood))
})

test_that("the default criteria and tables of one study are as before", {
  skip_on_cran()
  population <- sizes_population(4)
  default <- monte_carlo(population, n = 100, reps = 3, n_classes = 1:2, n_starts = 2,
                         seed = 5)
  expect_s3_class(default, "latents_monte_carlo")
  expect_identical(unique(get_best(default)$criterion), c("aic", "bic", "sabic"))
  expect_false("icl" %in% names(get_candidates(default)))
  with_icl <- monte_carlo(population, n = 100, reps = 3, n_classes = 1:2, n_starts = 2,
                          seed = 5, criteria = c("aic", "bic", "sabic", "icl"))
  expect_identical(unique(get_best(with_icl)$criterion), c("aic", "bic", "sabic", "icl"))
  plain <- function(table) {
    row.names(table) <- NULL
    table
  }
  expect_identical(plain(subset(get_best(with_icl), criterion != "icl")), get_best(default))
  expect_identical(plain(subset(get_candidates(with_icl), select = -icl)),
                   get_candidates(default))
  expect_identical(as.data.frame(with_icl), as.data.frame(default))
})

test_that("several sample sizes refuse what they cannot answer", {
  population <- sizes_population(4)
  expect_error(monte_carlo(population, n = c(100, 200), reps = 2),
               class = "latents_bad_argument")
  expect_error(monte_carlo(population, n = c(100, 200), reps = 2, n_classes = 2),
               class = "latents_bad_argument")
  expect_error(monte_carlo(population, n = c(100, 200), reps = 2, n_classes = c(1, 3)),
               class = "latents_bad_argument")
  expect_error(monte_carlo(population, n = c(100, 100), reps = 2, n_classes = 1:2),
               class = "latents_bad_argument")
  expect_error(monte_carlo(population, n = c(100, 0), reps = 2, n_classes = 1:2),
               class = "latents_bad_argument")
  expect_error(monte_carlo(population, n = 100, reps = 2, criteria = "blrt"),
               class = "latents_bad_argument")
  expect_error(monte_carlo(population, n = 100, reps = 2, criteria = c("bic", "bic")),
               class = "latents_bad_argument")
})

test_that("failed replications of a sample size are reported with the size", {
  skip_on_cran()
  population <- sizes_population(4)
  expect_warning(
    study <- monte_carlo(population, n = c(60, 80), reps = 2, n_classes = 1:2,
                         starts = "random", n_starts = 1, max_iter = 1, seed = 6),
    regexp = "n = 60", class = "latents_failed_replicates")
  power <- as.data.frame(study)
  expect_true(all(power$n_invalid > 0L))
})
