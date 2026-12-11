# Regression tests for the review of known classes in mixture_regression()
# (R/known-class-regression.R, R/known-class-regression-methods.R) and lta()
# (R/known-class-lta.R): each test names the review finding it guards.

skip_on_cran()

review_growth_data <- function(n = 120L, seed = 21L, times = 0:3) {
  withr::with_seed(seed, {
    g <- sample(c("a", "b"), n, replace = TRUE, prob = c(0.45, 0.55))
    k <- ifelse(stats::runif(n) < ifelse(g == "a", 0.7, 0.3), 1L, 2L)
    long <- expand.grid(time = times, id = seq_len(n))
    long$g <- g[long$id]
    long$x <- stats::rnorm(n)[long$id]
    person <- stats::rnorm(n, sd = 0.5)[long$id]
    long$y <- c(0, 3)[k[long$id]] + ifelse(long$g == "a", 0, 0.6) + person +
      c(1, -0.5)[k[long$id]] * long$time + stats::rnorm(nrow(long), sd = 0.8)
    long[c("id", "time", "g", "x", "y")]
  })
}

review_fit <- function(data, ..., n_classes = 2, n_starts = 2L) {
  mixture_regression(y ~ time, data, n_classes = n_classes, id = "id",
                     class_level = "group", known_class = "g", n_starts = n_starts,
                     seed = 1, ...)
}

review_lta_data <- function(n = 240L, seed = 31L) {
  withr::with_seed(seed, {
    g <- sample(c("girls", "boys"), n, replace = TRUE, prob = c(0.4, 0.6))
    h <- match(g, c("girls", "boys"))
    initial <- rbind(c(0.7, 0.3), c(0.3, 0.7))
    transition <- list(rbind(c(0.85, 0.15), c(0.3, 0.7)), rbind(c(0.6, 0.4), c(0.1, 0.9)))
    yes <- rbind(c(0.85, 0.8, 0.9, 0.75), c(0.15, 0.25, 0.2, 0.1))
    state <- vapply(seq_len(n), function(i) sample.int(2L, 1L, prob = initial[h[[i]], ]),
                    integer(1))
    states <- Reduce(function(previous, wave) {
      vapply(seq_len(n), function(i) {
        sample.int(2L, 1L, prob = transition[[h[[i]]]][previous[[i]], ])
      }, integer(1))
    }, seq_len(2L), state, accumulate = TRUE)
    long <- do.call(rbind, lapply(seq_along(states), function(wave) {
      items <- vapply(seq_len(4L), function(j) {
        as.integer(stats::runif(n) < yes[states[[wave]], j])
      }, integer(n))
      colnames(items) <- paste0("u", 1:4)
      data.frame(id = seq_len(n), wave = wave, g = g, items)
    }))
    long[order(long$id, long$wave), ]
  })
}

review_lta <- function(data, known_class = "g", ...) {
  lta(data, paste0("u", 1:4), id = "id", n_profiles = 2, time = "wave",
      categorical = paste0("u", 1:4), known_class = known_class, n_starts = 2,
      seed = 1, ...)
}

test_that("an LRT between invariance levels needs the same model otherwise (finding 1)", {
  data <- review_growth_data()
  varying <- review_fit(data, invariance = "variances", random = ~1,
                        random_covariance = "varying")
  equal <- review_fit(data, invariance = "none", random = ~1, random_covariance = "equal")
  expect_error(compare_models(varying, equal, test = "lrt"), class = "latents_bad_nesting")
  # Information criteria still compare them: same data, same known classes.
  expect_s3_class(compare_models(varying, equal), "latents_comparison")
})

test_that("separate fits share the joint design, so a spline basis is nested (finding 1)", {
  data <- review_growth_data(times = 0:5)
  # Known class a is not observed at the last occasion, so a basis rebuilt on
  # its rows alone would have other boundary knots.
  data <- data[!(data$g == "a" & data$time == 5), ]
  measurement <- mixture_regression(y ~ splines::bs(time, df = 3), data, 2, id = "id",
                                    class_level = "group", known_class = "g",
                                    n_starts = 2, seed = 1)
  none <- mixture_regression(y ~ splines::bs(time, df = 3), data, 2, id = "id",
                             class_level = "group", known_class = "g", invariance = "none",
                             n_starts = 2, seed = 1)
  invisible(lapply(c("a", "b"), function(level) {
    expect_equal(unname(none$views[[level]]$spec$x), unname(measurement$views[[level]]$spec$x),
                 tolerance = 0, info = level)
  }))
  table <- as.data.frame(compare_models(measurement, none, test = "lrt"))
  expect_equal(table$lr_df[[2L]], as.integer(none$n_parameters - measurement$n_parameters))
})

test_that("separate fits keep the joint categories and censoring bounds (finding 2)", {
  data <- review_growth_data()
  ordinal <- data
  ordinal$o <- cut(ordinal$y, c(-Inf, 1, 3, Inf), labels = c("lo", "mid", "hi"),
                   ordered_result = TRUE)
  ordinal$o[ordinal$g == "a" & ordinal$o == "hi"] <- "mid"
  expect_error(mixture_regression(o ~ time, ordinal, 2, id = "id", class_level = "group",
                                  family = "ordinal", known_class = "g", invariance = "none",
                                  n_starts = 1, seed = 1),
               class = "latents_bad_data")
  censored <- data
  censored$c <- pmax(censored$y, 0)
  censored$c[censored$g == "b"] <- pmax(censored$y[censored$g == "b"], 1)
  none <- mixture_regression(c ~ time, censored, 2, id = "id", class_level = "group",
                             family = "censored_normal", known_class = "g",
                             invariance = "none", n_starts = 1, seed = 1)
  bounds <- vapply(none$estimation, function(fit) fit$spec$bounds[["lower"]], numeric(1))
  expect_equal(unname(bounds), c(0, 0))
})

test_that("a known class must observe what its own parameters need (findings 1, 2)", {
  data <- review_growth_data()
  # Known class a only at the first two occasions: a cubic in time is not
  # identified there, under either level that frees the trajectories.
  short <- data[!(data$g == "a" & data$time >= 2), ]
  invisible(lapply(c("variances", "none"), function(level) {
    expect_error(mixture_regression(y ~ time + I(time^2), short, 2, id = "id",
                                    class_level = "group", known_class = "g",
                                    invariance = level, n_starts = 1, seed = 1),
                 class = "latents_bad_data", info = level)
  }))
})

test_that("the smallest class is the smallest over every known class (finding 3)", {
  none <- review_fit(review_growth_data(), invariance = "none")
  classes <- as.data.frame(get_results(none, "classes"))
  fit <- as.data.frame(get_results(none, "fit"))
  expect_equal(fit$smallest_share, min(classes$share), tolerance = 1e-10)
})

test_that("one latent class with known classes fits under every level (finding 6)", {
  data <- review_growth_data(n = 80L)
  fits <- lapply(c(full = "full", measurement = "measurement", variances = "variances"),
                 function(level) review_fit(data, invariance = level, n_classes = 1,
                                            n_starts = 1L))
  # With one class there are no class shares: "measurement" is "full".
  expect_equal(as.numeric(logLik(fits$measurement)), as.numeric(logLik(fits$full)),
               tolerance = 1e-8)
  expect_true(as.numeric(logLik(fits$variances)) >= as.numeric(logLik(fits$full)) - 1e-6)
})

test_that("a known class with no fitted persons is refused before fitting (finding 8)", {
  data <- review_growth_data(n = 80L)
  data$g[data$id <= 5L] <- "c"
  data$y[data$g == "c"] <- NA
  expect_error(expect_warning(review_fit(data, invariance = "none", missing = "omit"),
                              "Dropped 20"),
               class = "latents_bad_data")
})

test_that("a covariate named like a known-class indicator does not collide (finding 9)", {
  data <- review_growth_data(n = 100L)
  named <- data
  named$.known_2 <- named$x
  collided <- review_fit(named, membership = ~ .known_2)
  plain <- review_fit(data, membership = ~ x)
  expect_equal(as.numeric(logLik(collided)), as.numeric(logLik(plain)), tolerance = 1e-8)
  membership <- as.data.frame(get_results(collided, "membership"))
  expect_true(".known_2" %in% membership$term)
})

test_that("known-class fits on different samples are not compared (finding 10)", {
  data <- review_growth_data(n = 100L)
  first_a <- data$id[data$g == "a"][[1L]]
  first_b <- data$id[data$g == "b"][[1L]]
  swapped <- data
  swapped$y[swapped$id == first_a] <- data$y[data$id == first_b]
  swapped$y[swapped$id == first_b] <- data$y[data$id == first_a]
  reassigned <- data
  reassigned$g[reassigned$id == first_a] <- "b"
  reassigned$g[reassigned$id == first_b] <- "a"
  original <- review_fit(data, invariance = "full")
  expect_error(compare_models(original, review_fit(swapped)),
               class = "latents_incomparable_models")
  expect_error(compare_models(original, review_fit(reassigned)),
               class = "latents_incomparable_models")
})

test_that("separate fits report the rows of the caller's data (finding 12)", {
  data <- review_growth_data(n = 100L)
  data <- data[order(data$g, decreasing = TRUE), ]
  none <- review_fit(data, invariance = "none")
  measurement <- review_fit(data)
  rows <- function(fit, what) as.data.frame(get_results(fit, what))$row
  expect_setequal(rows(none, "assignments"), rows(measurement, "assignments"))
  expect_setequal(rows(none, "fitted"), seq_len(nrow(data)))
  assignments <- as.data.frame(get_results(none, "assignments"))
  expect_identical(data$id[assignments$row], assignments$id)
})

test_that("known classes are refused by the enumeration verbs, with the way to go (finding 14)", {
  data <- review_growth_data(n = 80L)
  expect_error(enumerate_regressions(y ~ time, data, n_classes = 2:3, id = "id",
                                     class_level = "group", known_class = "g",
                                     n_starts = 1, seed = 1),
               class = "latents_bad_argument")
  expect_error(enumerate_classes(review_lta_data(n = 60L), paste0("u", 1:4), "id",
                                 n_profiles = 2:3, time = "wave",
                                 categorical = paste0("u", 1:4), known_class = "g",
                                 seed = 1, n_starts = 1),
               class = "latents_bad_argument")
})

test_that("the seed expression is evaluated once for separate fits (finding 15)", {
  data <- review_growth_data(n = 80L)
  counter <- 0
  next_seed <- function() {
    counter <<- counter + 1
    counter
  }
  none <- mixture_regression(y ~ time, data, 2, id = "id", class_level = "group",
                             known_class = "g", invariance = "none", n_starts = 2,
                             seed = next_seed())
  expect_identical(counter, 1)
  expect_identical(unname(vapply(none$estimation, function(fit) fit$settings$seed,
                                 numeric(1))), c(1, 1))
})

test_that("separate fits report the replicated starts of each known class (finding 16)", {
  none <- review_fit(review_growth_data(n = 100L), invariance = "none", n_starts = 3L)
  known <- as.data.frame(get_results(none, "known_classes"))
  expect_identical(known$n_best_replicated,
                   unname(vapply(none$estimation, function(fit) {
                     as.integer(fit$n_best_replicated)
                   }, integer(1))))
  expect_output(print(none), "in each known class")
})

test_that("LTA simulation keeps each unit's observed known class (finding 4)", {
  data <- review_lta_data()
  fit <- review_lta(data)
  first <- data$wave == 1L
  simulated <- withr::with_seed(3, lapply(seq_len(10L), function(r) .lta_simulate(fit, data)))
  difference <- mean(vapply(simulated, function(sim) {
    means <- tapply(sim$u1[first], sim$g[first], mean)
    means[["girls"]] - means[["boys"]]
  }, numeric(1)))
  # Girls start mostly in the high-endorsement profile, boys in the low one:
  # about 0.85 * 0.4 + 0.15 * (-0.4) = 0.28 apart; redrawing the known
  # class from the marginal shares makes them alike.
  expect_gt(difference, 0.15)
  expect_identical(simulated[[1L]]$g, data$g)
})

test_that("LTA refits keep the known classes (finding 5)", {
  data <- review_lta_data()
  fit <- review_lta(data)
  refit <- .lta_refit(fit, data)
  expect_s3_class(refit, "multilpa_known_transitions")
  expect_identical(refit$known_class$levels, fit$known_class$levels)
  expect_equal(refit$log_likelihood, fit$log_likelihood, tolerance = 1e-6)
  aligned <- .lta_align_estimates(refit, fit)
  expect_equal(unname(aligned), unname(.lta_bootstrap_estimates(fit)), tolerance = 1e-4)
})

test_that("an LTA known class without an observed indicator is refused (finding 7)", {
  data <- review_lta_data()
  data$g[data$id <= 4L] <- "none_observed"
  data[data$g == "none_observed", paste0("u", 1:4)] <- NA
  expect_error(review_lta(data, missing = "fiml"), class = "latents_bad_data")
})

test_that("plain and known-class LTAs, or different known classes, are not compared (finding 11)", {
  data <- review_lta_data()
  known <- review_lta(data)
  plain <- lta(data, paste0("u", 1:4), id = "id", n_profiles = 2, time = "wave",
               categorical = paste0("u", 1:4), n_starts = 2, seed = 1)
  expect_error(compare_models(plain, known), class = "latents_bad_argument")
  moved <- data
  first_girl <- data$id[data$g == "girls"][[1L]]
  first_boy <- data$id[data$g == "boys"][[1L]]
  moved$g2 <- moved$g
  moved$g2[moved$id == first_girl] <- "boys"
  moved$g2[moved$id == first_boy] <- "girls"
  expect_error(compare_models(known, review_lta(moved, "g2")),
               class = "latents_incomparable_models")
})

test_that("LTA tables read a known class named group_class and a unit with no data (finding 13)", {
  data <- review_lta_data()
  renamed <- data
  renamed$group_class <- ifelse(renamed$g == "girls", "A", "B")
  renamed$g <- NULL
  fit <- review_lta(renamed, "group_class")
  frame <- as.data.frame(get_results(fit, "data"))
  expect_identical(frame$group_class, renamed$group_class)
  empty <- data
  empty[empty$id == 1L, paste0("u", 1:4)] <- NA
  fiml <- review_lta(empty, missing = "fiml")
  assignments <- as.data.frame(get_results(fiml, "assignments"))
  expect_identical(unique(assignments$known_class[assignments$id == 1L]),
                   data$g[data$id == 1L][[1L]])
  expect_false(anyNA(assignments$known_class))
})
