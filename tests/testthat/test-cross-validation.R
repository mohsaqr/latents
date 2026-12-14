# Cross-validated enumeration (`cv =`): the held-out log likelihood against a
# hand computation from the training fits' estimates, leave-one-out, fold
# reproducibility, the true number of profiles, defaults unchanged, refusals.

cv_profiles <- latents:::.mixture_with_seed(101, {
  centers <- rbind(c(0, 0), c(6, 0), c(0, 6))
  data.frame(a = rnorm(150) + rep(centers[, 1], each = 50),
             b = rnorm(150) + rep(centers[, 2], each = 50))
})
cv_columns <- c("cv_log_likelihood", "cv_mean", "cv_se", "cv_folds_converged")

# Held-out log likelihood of rows under a diagonal Gaussian mixture, from the
# estimates alone.
hand_gaussian <- function(fit, rows) {
  shares <- drop(fit$profile_probabilities)
  density <- vapply(seq_along(shares), function(k) {
    shares[k] * stats::dnorm(rows$a, fit$means[k, "a"], sqrt(fit$variances[k, "a"])) *
      stats::dnorm(rows$b, fit$means[k, "b"], sqrt(fit$variances[k, "b"]))
  }, numeric(nrow(rows)))
  sum(log(rowSums(matrix(density, nrow(rows)))))
}

test_that("the held-out log likelihood of a profile grid equals the hand computation", {
  skip_on_cran()
  grid <- enumerate_lpa(cv_profiles, c("a", "b"), n_profiles = 1:4,
                        model = "EEI", n_starts = 3, seed = 7, cv = 5)
  table <- as.data.frame(grid)
  expect_true(all(cv_columns %in% names(table)))
  folds <- latents:::.latents_cv_folds(150L, 5L, 7)
  expect_identical(as.integer(table(folds)), rep(30L, 5L))
  held_out <- vapply(seq_len(5), function(fold) {
    training <- lpa(cv_profiles[folds != fold, ], c("a", "b"), 3, model = "EEI",
                    n_starts = 3, seed = 7)
    hand_gaussian(training, cv_profiles[folds == fold, ])
  }, numeric(1))
  three <- subset(table, n_profiles == 3)
  expect_equal(three$cv_log_likelihood, sum(held_out), tolerance = 1e-8)
  expect_equal(three$cv_mean, sum(held_out) / 150, tolerance = 1e-8)
  expect_equal(three$cv_se, stats::sd(held_out / 30) / sqrt(5), tolerance = 1e-8)
  expect_identical(three$cv_folds_converged, 5L)
  # The true number of profiles has the highest held-out log likelihood.
  expect_identical(table$n_profiles[which.max(table$cv_log_likelihood)], 3L)
})

test_that("the held-out density agrees with mclust's on the training estimates", {
  skip_on_cran()
  skip_if_not_installed("mclust")
  training <- lpa(cv_profiles[1:120, ], c("a", "b"), 3, model = "EEI",
                  n_starts = 3, seed = 7)
  held <- cv_profiles[121:150, ]
  parameters <- list(
    pro = drop(training$profile_probabilities), mean = t(training$means),
    variance = list(modelName = "EEI", d = 2L, G = 3L,
                    sigma = array(diag(training$variances[1L, ]), c(2L, 2L, 3L)),
                    Sigma = diag(training$variances[1L, ]),
                    scale = prod(training$variances[1L, ])^(1 / 2),
                    shape = training$variances[1L, ] /
                      prod(training$variances[1L, ])^(1 / 2)))
  reference <- sum(mclust::dens(as.matrix(held), modelName = "EEI",
                                parameters = parameters, logarithm = TRUE))
  expect_equal(latents:::.multilpa_holdout_log_likelihood(training, held),
               reference, tolerance = 1e-8)
})

test_that("cv equal to the number of units is leave-one-out", {
  skip_on_cran()
  small <- cv_profiles[c(1:10, 51:60, 101:110), ]
  grid <- enumerate_lpa(small, c("a", "b"), n_profiles = 2, model = "EEI",
                        n_starts = 2, seed = 3, cv = 30)
  left_out <- vapply(seq_len(30), function(row) {
    training <- lpa(small[-row, ], c("a", "b"), 2, model = "EEI", n_starts = 2,
                    seed = 3)
    hand_gaussian(training, small[row, ])
  }, numeric(1))
  table <- as.data.frame(grid)
  expect_equal(table$cv_log_likelihood, sum(left_out), tolerance = 1e-8)
  expect_equal(table$cv_mean, mean(left_out), tolerance = 1e-8)
  expect_equal(table$cv_se, stats::sd(left_out) / sqrt(30), tolerance = 1e-8)
})

test_that("the folds are reproducible from the seed and cover every unit once", {
  first <- latents:::.latents_cv_folds(103L, 5L, 11)
  expect_identical(first, latents:::.latents_cv_folds(103L, 5L, 11))
  expect_false(identical(first, latents:::.latents_cv_folds(103L, 5L, 12)))
  expect_identical(sort(as.integer(table(first))), c(20L, 20L, 21L, 21L, 21L))
  # The caller's random-number state is left as it was.
  set.seed(1)
  before <- .Random.seed
  latents:::.latents_cv_folds(10L, 2L, 5)
  expect_identical(.Random.seed, before)
  skip_on_cran()
  run <- function(seed) as.data.frame(enumerate_lpa(
    cv_profiles, c("a", "b"), n_profiles = 2:3, model = "EEI", n_starts = 2,
    seed = seed, cv = 3))
  expect_identical(run(5), run(5))
  expect_false(identical(run(5)$cv_log_likelihood, run(6)$cv_log_likelihood))
})

test_that("without cv the grid is the one fitted before, and cv adds columns only", {
  skip_on_cran()
  plain <- as.data.frame(enumerate_lpa(cv_profiles, c("a", "b"), n_profiles = 1:2,
                                       model = "EEI", n_starts = 2, seed = 7))
  explicit <- as.data.frame(enumerate_lpa(cv_profiles, c("a", "b"),
                                          n_profiles = 1:2, model = "EEI",
                                          n_starts = 2, seed = 7, cv = NULL))
  validated <- as.data.frame(enumerate_lpa(cv_profiles, c("a", "b"),
                                           n_profiles = 1:2, model = "EEI",
                                           n_starts = 2, seed = 7, cv = 3))
  expect_identical(plain, explicit)
  expect_false(any(cv_columns %in% names(plain)))
  expect_identical(validated[names(plain)], plain)
})

test_that("a latent class grid's held-out log likelihood equals the hand computation", {
  skip_on_cran()
  items <- latents:::.mixture_with_seed(102, {
    membership <- rbinom(300, 1, 0.5)
    responses <- as.data.frame(matrix(
      rbinom(1500, 1, ifelse(membership == 1, 0.9, 0.1)), 300, 5))
    names(responses) <- paste0("i", 1:5)
    responses
  })
  grid <- enumerate_lca(items, names(items), n_classes = 1:3, n_starts = 3,
                        seed = 7, cv = 4)
  table <- as.data.frame(grid)
  folds <- latents:::.latents_cv_folds(300L, 4L, 7)
  held_out <- vapply(seq_len(4), function(fold) {
    training <- lca(items[folds != fold, ], names(items), 2, n_starts = 3, seed = 7)
    held <- items[folds == fold, ]
    shares <- drop(training$profile_probabilities)
    density <- vapply(seq_along(shares), function(k) {
      shares[k] * Reduce(`*`, lapply(names(items), function(item) {
        training$response_probabilities[[item]][k, as.character(held[[item]])]
      }))
    }, numeric(nrow(held)))
    sum(log(rowSums(density)))
  }, numeric(1))
  two <- subset(table, n_profiles == 2)
  expect_equal(two$cv_log_likelihood, sum(held_out), tolerance = 1e-8)
  expect_identical(table$n_profiles[which.max(table$cv_log_likelihood)], 2L)
})

test_that("a two-level grid holds out whole groups", {
  skip_on_cran()
  activity <- c("browse", "lectures")
  grid <- enumerate_classes(course_engagement, activity, id = "student",
                            n_profiles = 2, n_group_classes = 2, model = "VVI",
                            n_starts = 2, seed = 1, cv = 3)
  students <- unique(course_engagement$student)
  folds <- latents:::.latents_cv_folds(length(students), 3L, 1)
  row_fold <- folds[match(course_engagement$student, students)]
  held_out <- vapply(seq_len(3), function(fold) {
    training <- multilpa(course_engagement[row_fold != fold, ], activity,
                         "student", 2, 2, model = "VVI", n_starts = 2, seed = 1)
    held <- course_engagement[row_fold == fold, ]
    # Each group: sum over its group class of the product over its rows of
    # the row's profile mixture.
    row_density <- vapply(seq_len(2), function(k) {
      stats::dnorm(held$browse, training$means[k, "browse"],
                   sqrt(training$variances[k, "browse"])) *
        stats::dnorm(held$lectures, training$means[k, "lectures"],
                     sqrt(training$variances[k, "lectures"]))
    }, numeric(nrow(held)))
    group_terms <- vapply(seq_len(2), function(h) {
      tapply(log(drop(row_density %*% training$profile_probabilities[h, ])),
             held$student, sum)
    }, numeric(length(unique(held$student))))
    sum(log(drop(exp(group_terms) %*% drop(training$group_probabilities))))
  }, numeric(1))
  table <- as.data.frame(grid)
  expect_equal(table$cv_log_likelihood, sum(held_out), tolerance = 1e-8)
  expect_equal(table$cv_mean, sum(held_out) / length(students), tolerance = 1e-8)
})

cv_counts <- latents:::.mixture_with_seed(103, {
  occasions <- (0:4) / 4
  membership <- rep(1:2, each = 30)
  do.call(rbind, lapply(seq_len(60), function(unit) {
    mean_count <- if (membership[unit] == 1) exp(0.2 + 0.1 * occasions) else
      exp(1.6 - 0.3 * occasions)
    data.frame(id = unit, time = occasions,
               y = ifelse(runif(5) < 0.2, 0, rpois(5, mean_count)))
  }))
})

test_that("count trajectories: held-out log likelihood and absolute error by hand", {
  skip_on_cran()
  # Some training folds estimate a zero-inflation probability at its bound;
  # the training fits' warnings are reported once, with their own class.
  expect_warning(
    grid <- enumerate_regressions(y ~ time, data = cv_counts, n_classes = 1:2,
                                  id = "id", class_level = "group",
                                  family = "zero_inflated_poisson", n_starts = 4,
                                  seed = 3, cv = 4),
    class = "latents_cv_training")
  table <- as.data.frame(grid)
  expect_true(all(c(cv_columns, "cv_absolute_error") %in% names(table)))
  expect_identical(table$n_classes[which.max(table$cv_log_likelihood)], 2L)
  training <- mixture_regression(y ~ time, data = subset(cv_counts, id <= 45),
                                 n_classes = 2, id = "id", class_level = "group",
                                 family = "zero_inflated_poisson", n_starts = 4,
                                 seed = 3)
  held <- subset(cv_counts, id > 45)
  params <- training$params
  shares <- exp(params$gamma[1L, ]) / sum(exp(params$gamma[1L, ]))
  rates <- exp(cbind(1, held$time) %*% params$beta)
  row_density <- vapply(seq_len(2), function(k) {
    params$inflation[k] * (held$y == 0) +
      (1 - params$inflation[k]) * stats::dpois(held$y, rates[, k])
  }, numeric(nrow(held)))
  unit_terms <- vapply(seq_len(2), function(k) {
    tapply(log(row_density[, k]), held$id, sum)
  }, numeric(15))
  hand_log_likelihood <- sum(log(drop(exp(unit_terms) %*% shares)))
  # crimCV's prediction: class means weighted by the unit's posterior.
  joint <- sweep(exp(unit_terms), 2L, shares, "*")
  posterior <- (joint / rowSums(joint))[as.character(held$id), ]
  class_means <- rates * rep(1 - params$inflation, each = nrow(held))
  scores <- latents:::.mixture_holdout_scores(training, held)
  expect_equal(scores[["log_likelihood"]], hand_log_likelihood, tolerance = 1e-8)
  expect_equal(scores[["absolute_error"]],
               sum(abs(held$y - rowSums(posterior * class_means))),
               tolerance = 1e-8)
  expect_identical(scores[["n_rows"]], 75)
})

test_that("a regression grid without cv is unchanged, and rows are the units without id", {
  skip_on_cran()
  plain <- as.data.frame(enumerate_regressions(score ~ hours, data = study_hours,
                                               n_classes = 1:2, n_starts = 3,
                                               seed = 1))
  validated <- as.data.frame(enumerate_regressions(score ~ hours,
                                                   data = study_hours,
                                                   n_classes = 1:2, n_starts = 3,
                                                   seed = 1, cv = 4))
  expect_identical(validated[names(plain)], plain)
  expect_false(anyNA(validated$cv_log_likelihood))
  expect_equal(validated$cv_mean, validated$cv_log_likelihood / nrow(study_hours))
})

test_that("cv is validated and refused where it does not apply", {
  expect_error(enumerate_lpa(cv_profiles, c("a", "b"), n_profiles = 1, cv = 1),
               class = "latents_bad_argument")
  expect_error(enumerate_lpa(cv_profiles, c("a", "b"), n_profiles = 1, cv = 2.5),
               class = "latents_bad_argument")
  expect_error(enumerate_lpa(cv_profiles, c("a", "b"), n_profiles = 1,
                             model = "EEI", n_starts = 1, seed = 1, cv = 151),
               class = "latents_bad_argument")
  expect_error(enumerate_lpa(cv_profiles, c("a", "b"), n_profiles = 1, cv = 3,
                             weights = rep(1, 150)),
               class = "latents_bad_argument")
  expect_error(enumerate_classes(course_engagement, c("browse", "lectures"),
                                 id = "student", time = "sequence",
                                 n_profiles = 2, cv = 3),
               class = "latents_bad_argument")
  expect_error(enumerate_regressions(score ~ hours, data = study_hours,
                                     n_classes = 1, cv = "five"),
               class = "latents_bad_argument")
})
