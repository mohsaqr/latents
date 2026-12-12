# Regression tests for the review of the lta() options added in M6 (perfect
# measurement, group-class covariates, direct effects, partial measurement
# invariance). Each test failed on the code it was written against.
skip_on_cran()

review_seed <- function(seed, code) {
  old <- if (exists(".Random.seed", globalenv())) get(".Random.seed", globalenv())
  on.exit(if (is.null(old)) rm(".Random.seed", envir = globalenv()) else
    assign(".Random.seed", old, globalenv()), add = TRUE)
  set.seed(seed)
  code
}

# A first-order chain of `n_occasions` draws.
review_chain <- function(n_occasions, initial, transition) {
  state <- integer(n_occasions)
  state[1L] <- sample(length(initial), 1L, prob = initial)
  for (t in seq_len(n_occasions)[-1L]) {  # simulation only: each draw needs the last
    state[t] <- sample(ncol(transition), 1L, prob = transition[state[t - 1L], ])
  }
  state
}

review_states <- function(n_units, n_occasions, initial, transition, seed) {
  review_seed(seed, do.call(rbind, lapply(seq_len(n_units), function(i) {
    data.frame(id = i, time = seq_len(n_occasions),
               state = review_chain(n_occasions, initial, transition))
  })))
}

sticky2 <- matrix(c(0.7, 0.3, 0.3, 0.7), 2L, byrow = TRUE)
sticky3 <- matrix(c(0.6, 0.2, 0.2, 0.2, 0.6, 0.2, 0.2, 0.2, 0.6), 3L, byrow = TRUE)

# Gaussian panel with covariates: z and w change over occasions, x and the
# weight describe the unit; u is a three-category item, c1 a count.
review_panel <- review_seed(11, do.call(rbind, lapply(seq_len(150), function(i) {
  n <- 3L
  s <- review_chain(n, c(0.6, 0.4), matrix(c(0.8, 0.2, 0.3, 0.7), 2L, byrow = TRUE))
  z <- stats::rnorm(n)
  data.frame(id = i, time = seq_len(n),
             y1 = stats::rnorm(n, c(-1, 1)[s]) + 0.6 * z,
             y2 = stats::rnorm(n, c(0, 1.5)[s] + 0.3 * seq_len(n), 0.8),
             y3 = stats::rnorm(n, c(-1, 1)[s]),
             u = c("a", "b", "c")[1L + stats::rbinom(n, 2L, c(0.2, 0.7)[s])],
             c1 = stats::rpois(n, c(1, 4)[s] * exp(0.3 * z)),
             z = z, w = stats::rnorm(n), x = round(stats::rnorm(1L), 3),
             wt = sample(1:3, 1L))
})))

test_that("a stayer class under perfect measurement takes an observed switch (1)", {
  panel <- review_seed(1, do.call(rbind, lapply(seq_len(80), function(i) {
    data.frame(id = i, time = 1:3,
               state = if (i <= 30) rep(sample(2L, 1L), 3L) else
                 review_chain(3L, c(0.5, 0.5), sticky2))
  })))
  panel$state[panel$id == 80] <- c(1L, 2L, 1L)
  fit <- quietly(lta(panel, "state", "id", n_profiles = 2, time = "time",
                     measurement = "perfect", mover_stayer = TRUE, n_starts = 2, seed = 1))
  expect_true(all(is.na(fit$starts$error)))
  expect_true(is.finite(fit$log_likelihood))
  # a unit that switches cannot be a stayer
  expect_identical(unname(fit$group_posteriors["80", "stayers"]), 0)
  expect_equal(sum(fit$group_probabilities), 1, tolerance = 1e-12)
  # the mixture likelihood, written out: stayers contribute only to constant
  # sequences
  shares <- fit$group_probabilities
  transition <- get_results(fit, "transitions")
  initial <- get_results(fit, "initial")
  mover_p <- matrix(transition$probability[transition$group_class == "group_class_1"],
                    2L, byrow = TRUE)
  start <- function(class) initial$probability[initial$group_class == class]
  by_unit <- vapply(split(panel$state, panel$id), function(s) {
    mover <- start("group_class_1")[s[1L]] * mover_p[s[1L], s[2L]] * mover_p[s[2L], s[3L]]
    stayer <- if (length(unique(s)) == 1L) start("stayers")[s[1L]] else 0
    log(shares[["group_class_1"]] * mover + shares[["stayers"]] * stayer)
  }, numeric(1))
  expect_equal(sum(by_unit), as.numeric(logLik(fit)), tolerance = 1e-8)
})

test_that("the identity emissions of perfect measurement are not a boundary (13)", {
  panel <- review_states(300L, 4L, c(0.4, 0.3, 0.3), sticky3, seed = 4)
  homogeneous <- lta(panel, "state", "id", n_profiles = 3, time = "time",
                     measurement = "perfect", n_starts = 1, seed = 1)
  by_occasion <- lta(panel, "state", "id", n_profiles = 3, time = "time",
                     measurement = "perfect", transitions = "occasion", n_starts = 1,
                     seed = 1)
  expect_false(homogeneous$boundary)
  expect_false(.latents_boundary_active(homogeneous))
  expect_no_warning(compared <- compare_models(homogeneous, by_occasion, test = "lrt"))
  expect_identical(as.data.frame(compared)$lr_df, c(NA, 12L))
})

test_that("a constant factor covariate is refused as a covariate (15)", {
  panel <- transform(review_panel, g = factor("a"))
  expect_error(lta(panel, c("y1", "y2"), "id", n_profiles = 2, time = "time",
                   n_group_classes = 2, group_covariates = "g", n_starts = 1, seed = 1),
               class = "latents_bad_covariate")
  expect_error(lta(panel, c("y1", "y2"), "id", n_profiles = 2, time = "time",
                   transition_covariates = "g", n_starts = 1, seed = 1),
               class = "latents_bad_covariate")
})

test_that("direct effects keep dotted indicator and covariate names (16)", {
  panel <- review_panel
  names(panel)[names(panel) == "y1"] <- "y.1"
  names(panel)[names(panel) == "z"] <- "z.raw"
  fit <- lta(panel, c("y.1", "y2"), "id", n_profiles = 2, time = "time",
             direct_effects = "y.1 ~ z.raw", n_starts = 2, seed = 1)
  effects <- get_results(fit, "direct_effects")
  expect_identical(effects$indicator, "y.1")
  expect_identical(effects$covariate, "z.raw")
  expect_identical(effects$profile, "shared")
  expect_equal(effects$estimate, 0.6, tolerance = 0.2)
})
