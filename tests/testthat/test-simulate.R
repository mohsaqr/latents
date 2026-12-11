# simulate() for the profile, class and transition models: the shape of the
# stacked data sets, the true classes, the seed, the sample size, the types
# of the drawn columns, the draws of every family, and the refusals.

simulate_data <- function(n = 240L, seed = 11L) {
  set.seed(seed)
  class <- sample(1:2, n, replace = TRUE, prob = c(0.4, 0.6))
  data.frame(
    id = rep(seq_len(n / 4L), each = 4L), time = rep(1:4, n / 4L),
    y1 = stats::rnorm(n, c(0, 2)[class]), y2 = stats::rnorm(n, c(0, 1.5)[class]),
    y3 = stats::rnorm(n), z = stats::rnorm(n),
    u1 = stats::rbinom(n, 1L, c(0.2, 0.8)[class]),
    u2 = stats::rbinom(n, 1L, c(0.3, 0.7)[class]),
    u3 = stats::rbinom(n, 1L, c(0.8, 0.3)[class]),
    grade = sample(1:4, n, replace = TRUE),
    events = stats::rpois(n, c(1, 4)[class]),
    region = sample(c("north", "south"), n, replace = TRUE))
}

quiet_fit <- function(expr) {
  withCallingHandlers(expr, warning = function(condition) {
    if (inherits(condition, "condition") && any(grepl("^latents_", class(condition)))) {
      invokeRestart("muffleWarning")
    }
  })
}

test_that("simulate() stacks nsim data sets with the true classes", {
  data <- simulate_data()
  fit <- quiet_fit(lpa(data, c("y1", "y2"), n_profiles = 2, n_starts = 2, seed = 1))
  drawn <- simulate(fit, nsim = 3, seed = 1)
  expect_s3_class(drawn, "data.frame")
  expect_identical(nrow(drawn), 3L * nrow(data))
  expect_identical(sort(unique(drawn$sim)), 1:3)
  expect_true(all(drawn$true_class %in% 1:2))
  expect_false("true_group_class" %in% names(drawn))
  # Every column of the fitted data is there, the non-indicators unchanged.
  expect_true(all(names(data) %in% names(drawn)))
  expect_identical(drawn$z[drawn$sim == 2], data$z)
  expect_false(isTRUE(all.equal(drawn$y1[drawn$sim == 1], data$y1)))
  expect_false(isTRUE(all.equal(drawn$y1[drawn$sim == 1], drawn$y1[drawn$sim == 2])))
})

test_that("a seed reproduces the draw and leaves the caller's stream alone", {
  data <- simulate_data()
  fit <- quiet_fit(lpa(data, c("y1", "y2"), n_profiles = 2, n_starts = 2, seed = 1))
  expect_identical(simulate(fit, seed = 7), simulate(fit, seed = 7))
  set.seed(99)
  expected <- stats::runif(2)
  set.seed(99)
  invisible(simulate(fit, seed = 7))
  expect_identical(stats::runif(2), expected)
  expect_identical(attr(simulate(fit, seed = 7), "seed"),
                   structure(7, kind = as.list(RNGkind())))
})

test_that("simulate() draws the classes and indicators the bootstrap draws", {
  data <- simulate_data()
  fit <- quiet_fit(lpa(data, c("y1", "y2"), n_profiles = 2, n_starts = 2, seed = 1))
  set.seed(3)
  bootstrap_draw <- .multilpa_simulate(fit)
  set.seed(3)
  with_classes <- .multilpa_simulate_truth(fit)
  expect_identical(with_classes$data, bootstrap_draw)
  set.seed(3)
  drawn <- simulate(fit)
  expect_identical(drawn$y1, bootstrap_draw$y1)
  expect_identical(drawn$true_class, with_classes$profile)
})

test_that("n draws that many units, rows of a single-level model and groups otherwise", {
  data <- simulate_data()
  fit <- quiet_fit(lpa(data, c("y1", "y2"), n_profiles = 2, n_starts = 2, seed = 1))
  expect_identical(nrow(simulate(fit, seed = 1, n = 50)), 50L)
  expect_identical(nrow(simulate(fit, seed = 1, n = 1000, nsim = 2)), 2000L)
  multilevel <- quiet_fit(multilpa(data, c("y1", "y2"), "id", n_profiles = 2,
                                   n_group_classes = 2, n_starts = 2, seed = 1))
  drawn <- simulate(multilevel, seed = 1, n = 100)
  expect_identical(length(unique(drawn$id)), 100L)
  expect_identical(nrow(drawn), 400L)
  expect_true(all(drawn$true_group_class %in% 1:2))
  # A group keeps one group class over its rows.
  expect_true(all(tapply(drawn$true_group_class, drawn$id, \(x) length(unique(x))) == 1L))
})

test_that("drawn categorical, ordinal and count columns keep the data's types", {
  data <- simulate_data()
  data$region_factor <- factor(data$region)
  fit <- quiet_fit(lca(data, c("u1", "u2", "grade", "events", "region_factor"),
                       n_classes = 2, ordinal = "grade", count = "events",
                       n_starts = 2, seed = 1))
  drawn <- simulate(fit, seed = 2)
  expect_identical(class(drawn$u1), class(data$u1))
  expect_identical(class(drawn$grade), class(data$grade))
  expect_true(all(drawn$grade %in% 1:4))
  expect_true(all(drawn$events >= 0 & drawn$events == round(drawn$events)))
  expect_s3_class(drawn$region_factor, "factor")
  expect_identical(levels(drawn$region_factor), levels(data$region_factor))
})

test_that("every family draws with its classes", {
  data <- simulate_data()
  fits <- quiet_fit(list(
    covariates = lpa(data, c("y1", "y2"), 2, profile_covariates = "z",
                     n_starts = 2, seed = 1),
    direct = lpa(data, c("y1", "y2", "y3"), 2, direct_effects = "y3 ~ z",
                 n_starts = 2, seed = 1),
    pairs = lca(data, c("u1", "u2", "u3", "grade"), 2, local_dependence = "u1:u2",
                n_starts = 2, seed = 1),
    factors = fmm(data, c("y1", "y2", "y3"), n_profiles = 2, n_starts = 2, seed = 1),
    transitions = lta(data, c("y1", "y2"), "id", 2, "time", n_starts = 2, seed = 1),
    occasions = lta(data, c("y1", "y2"), "id", 2, "time", transitions = "occasion",
                    transition_covariates = "z", n_starts = 2, seed = 1),
    intercept = lta(data, c("u1", "u2", "u3"), "id", 2, "time",
                    categorical = c("u1", "u2", "u3"), random_intercept = TRUE,
                    n_starts = 2, seed = 1),
    known = lpa(data, c("y1", "y2"), 2, known_class = "region", n_starts = 2, seed = 1)))
  invisible(lapply(names(fits), function(name) {
    drawn <- simulate(fits[[name]], nsim = 2, seed = 4)
    expect_identical(nrow(drawn), 2L * nrow(data), label = name)
    expect_true(all(drawn$true_class %in% 1:2), label = name)
    expect_false(anyNA(drawn[c("y1", "y2", "u1", "u2", "u3")]), label = name)
    # The design the model conditions on is kept.
    expect_identical(drawn$z[drawn$sim == 1], data$z, label = name)
    expect_identical(drawn$region[drawn$sim == 1], data$region, label = name)
  }))
  # Joined items come back as the caller's two items.
  pairs <- simulate(fits$pairs, seed = 4)
  expect_true(all(pairs$u1 %in% 0:1) && all(pairs$u2 %in% 0:1))
  expect_false("u1:u2" %in% names(pairs))
  additive <- quiet_fit(multilpa(data, c("y1", "y2"), "id", n_group_classes = 2,
                                 family = "additive", n_starts = 2, seed = 1))
  drawn <- simulate(additive, seed = 1)
  expect_false("true_class" %in% names(drawn))
  expect_true(all(drawn$true_group_class %in% 1:2))
})

test_that("class-conditional draws follow the fitted parameters", {
  data <- simulate_data()
  fit <- quiet_fit(lca(data, c("u1", "u2", "u3"), n_classes = 2, n_starts = 2, seed = 1))
  drawn <- simulate(fit, seed = 5, n = 40000)
  observed <- as.vector(tapply(drawn$u1 == 1, drawn$true_class, mean))
  expected <- fit$response_probabilities$u1[, "1"]
  expect_equal(observed, unname(expected), tolerance = 0.03)
  shares <- tabulate(drawn$true_class, 2L) / nrow(drawn)
  expect_equal(shares, unname(fit$profile_probabilities[1L, ]), tolerance = 0.02)
})

test_that("simulate() refuses invalid arguments and fits it cannot draw from", {
  data <- simulate_data()
  fit <- quiet_fit(lpa(data, c("y1", "y2"), n_profiles = 2, n_starts = 2, seed = 1))
  expect_error(simulate(fit, nsim = 0), class = "latents_bad_argument")
  expect_error(simulate(fit, n = -3), class = "latents_bad_argument")
  expect_error(simulate(fit, seed = "a"), class = "latents_bad_argument")
  expect_warning(simulate(fit, seed = 1, colour = "red"), class = "latents_unused_argument")
  cross <- quiet_fit(multilpa(data, c("y1", "y2"), "id", n_profiles = 2,
                              n_group_classes = 2, family = "full_cross_level",
                              n_starts = 2, seed = 1))
  expect_error(simulate(cross), class = "latents_unsupported_simulation")
})
