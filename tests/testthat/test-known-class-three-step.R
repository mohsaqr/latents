# three_step() and r3step() on a fit with known classes
# (R/known-class-three-step.R): the classification errors pooled over the
# known classes, as Mplus's BCH weights under KNOWNCLASS. The comparison with
# Mplus's manual three-step is in equivalence/test-mplus-known-class.R.

# More than 0.9 s under CRAN's settings: skipped there to keep the check within
# its time limit; it runs in CI and locally.
skip_on_cran()

known_three_step_data <- function(n = 360L) {
  withr::with_seed(31, {
    region <- rep(c("north", "south"), times = c(160L, n - 160L))
    profile <- ifelse(stats::runif(n) < ifelse(region == "north", 0.35, 0.65), 1L, 2L)
    data.frame(region = region,
               y1 = stats::rnorm(n, c(0, 2.4)[profile]),
               y2 = stats::rnorm(n, c(0, 2)[profile], 0.8),
               z = stats::rnorm(n, c(1, 3)[profile] + 0.5 * (region == "south")),
               x = stats::rnorm(n, ifelse(profile == 1L, -0.5, 0.5)),
               grade = sample(c("low", "mid", "high"), n, replace = TRUE))
  })
}

known_three_step_fit <- function(data, invariance = "measurement", ...) {
  lpa(data, c("y1", "y2"), n_profiles = 2, known_class = "region", invariance = invariance,
      n_starts = 4, seed = 1, ...)
}

# The definitions, on the posteriors the fit reports: the pooled error matrix
# D[t, s] = sum_i p_it 1(W_i = s) / sum_i p_it over every unit, BCH weights the
# rows of D^-1 for the units' most likely classes, and weighted means.
known_three_step_reference <- function(fit, z, inside = rep(TRUE, length(z))) {
  posteriors <- get_results(fit, "posteriors", format = "wide")
  p <- as.matrix(posteriors[order(posteriors$row),
                            c("posterior_profile_1", "posterior_profile_2")])
  assigned <- outer(max.col(p, ties.method = "first"), 1:2, `==`) * 1
  errors <- crossprod(p, assigned) / colSums(p)
  weights <- list(modal = assigned, proportional = p, bch = assigned %*% solve(errors))
  lapply(weights, function(w) {
    w <- w[inside, , drop = FALSE]
    means <- colSums(w * z[inside]) / colSums(w)
    n <- sum(inside)
    influence <- sweep(w * outer(z[inside], means, "-"), 2L, colSums(w), "/")
    list(estimate = unname(means),
         standard_error = unname(sqrt(n / (n - 1) * colSums(influence^2))))
  })
}

test_that("the pooled and per-known-class means are the weighted means of the definitions", {
  data <- known_three_step_data()
  fit <- known_three_step_fit(data)
  north <- data$region == "north"
  expected <- list(all = known_three_step_reference(fit, data$z),
                   north = known_three_step_reference(fit, data$z, north),
                   south = known_three_step_reference(fit, data$z, !north))
  invisible(lapply(c("bch", "proportional", "modal"), function(method) {
    result <- as.data.frame(three_step(fit, data, "z", method = method))
    expect_identical(result$known_class, rep(c(NA, "north", "south"), each = 2L))
    expect_identical(result$class, rep(1:2, 3L))
    blocks <- split(result, factor(ifelse(is.na(result$known_class), "all", result$known_class),
                                   c("all", "north", "south")))
    invisible(lapply(names(blocks), function(block) {
      expect_equal(blocks[[block]]$estimate, expected[[block]][[method]]$estimate,
                   tolerance = 1e-12)
      expect_equal(blocks[[block]]$standard_error, expected[[block]][[method]]$standard_error,
                   tolerance = 1e-10)
    }))
  }))
})

test_that("ML gives the pooled rows only, from the pooled errors and class sizes", {
  data <- known_three_step_data()
  fit <- known_three_step_fit(data)
  result <- three_step(fit, data, "z", method = "ml")
  expect_true(all(is.na(result$known_class)))
  expect_identical(result$class, 1:2)
  expect_match(attr(result, "title"), "pooled over the known classes")
  # The ML step-three likelihood written out, maximised by optim.
  posteriors <- get_results(fit, "posteriors", format = "wide")
  p <- as.matrix(posteriors[order(posteriors$row),
                            c("posterior_profile_1", "posterior_profile_2")])
  modal <- max.col(p, ties.method = "first")
  errors <- crossprod(p, outer(modal, 1:2, `==`) * 1) / colSums(p)
  sizes <- colMeans(p)
  negative <- function(theta) {
    joint <- vapply(1:2, function(t) {
      log(sizes[[t]]) + log(errors[t, modal]) +
        stats::dnorm(data$z, theta[[t]], exp(theta[[t + 2L]]), log = TRUE)
    }, numeric(nrow(data)))
    top <- apply(joint, 1L, max)
    -sum(top + log(rowSums(exp(joint - top))))
  }
  found <- stats::optim(c(1, 3, 0, 0), negative, method = "BFGS",
                        control = list(reltol = 1e-15, maxit = 5000L))
  expect_identical(found$convergence, 0L)
  expect_equal(result$estimate, found$par[1:2], tolerance = 1e-5)
  expect_equal(result$variance, exp(2 * found$par[3:4]), tolerance = 1e-4)
})

test_that("with shared everything, the pooled rows are three_step() on the ordinary fit", {
  # lpa() refuses a single known class; under invariance = "full" the known
  # classes share the profiles and their sizes, which is the ordinary model.
  data <- known_three_step_data()
  known <- known_three_step_fit(data, invariance = "full")
  plain <- lpa(data, c("y1", "y2"), n_profiles = 2, n_starts = 4, seed = 1)
  expect_equal(known$log_likelihood - known$known_log_likelihood, plain$log_likelihood,
               tolerance = 1e-8)
  invisible(lapply(c("bch", "proportional", "modal", "ml"), function(method) {
    pooled <- as.data.frame(three_step(known, data, "z", method = method))
    pooled <- pooled[is.na(pooled$known_class), , drop = FALSE]
    ordinary <- as.data.frame(three_step(plain, data, "z", method = method))
    expect_equal(pooled$estimate, ordinary$estimate, tolerance = 1e-6)
    expect_equal(pooled$standard_error, ordinary$standard_error, tolerance = 1e-5)
  }))
  pairs <- as.data.frame(three_step(known, data, "z", contrast = "pairs"))
  expect_equal(pairs$estimate[is.na(pairs$known_class)],
               three_step(plain, data, "z", contrast = "pairs")$estimate, tolerance = 1e-6)
  expect_equal(r3step(known, data, "x")$estimate, r3step(plain, data, "x")$estimate,
               tolerance = 1e-5)
})

test_that("the pooled rows do not depend on the order of the known classes", {
  data <- known_three_step_data()
  fit <- known_three_step_fit(data)
  reversed_data <- transform(data, region = factor(region, c("south", "north")))
  reversed <- known_three_step_fit(reversed_data)
  forward <- as.data.frame(three_step(fit, data, "z"))
  backward <- as.data.frame(three_step(reversed, reversed_data, "z"))
  expect_identical(backward$known_class, rep(c(NA, "south", "north"), each = 2L))
  key <- function(table) paste(table$known_class, table$class)
  expect_equal(backward$estimate[match(key(forward), key(backward))], forward$estimate,
               tolerance = 1e-6)
  expect_equal(r3step(reversed, reversed_data, "x")$estimate, r3step(fit, data, "x")$estimate,
               tolerance = 1e-5)
})

test_that("contrasts, categorical and missing outcomes follow three_step() on any fit", {
  data <- known_three_step_data()
  fit <- known_three_step_fit(data)
  pairs <- three_step(fit, data, "z", contrast = "pairs")
  expect_identical(pairs$known_class, c(NA, "north", "south"))
  expect_true(all(pairs$p_adjusted >= pairs$p_value))
  overall <- three_step(fit, data, "z", contrast = "overall")
  expect_identical(nrow(overall), 3L)
  expect_true(all(overall$df == 1L))
  categorical <- as.data.frame(three_step(fit, data, "grade"))
  expect_identical(nrow(categorical), 3L * 2L * 3L)
  sums <- tapply(categorical$estimate, paste(categorical$known_class, categorical$class), sum)
  expect_equal(as.vector(sums), rep(1, 6L), tolerance = 1e-12)
  # Units without the outcome leave step three; the errors stay those of
  # every classified unit, so the complete units' weights are unchanged.
  holes <- transform(data, z = replace(z, c(2L, 5L, 200L, 300L), NA))
  expect_error(three_step(fit, holes, "z"), class = "latents_bad_argument")
  excluded <- as.data.frame(three_step(fit, holes, "z", missing = "exclude"))
  kept <- !is.na(holes$z)
  expected <- known_three_step_reference(fit, holes$z, kept)
  expect_equal(excluded$estimate[is.na(excluded$known_class)], expected$bch$estimate,
               tolerance = 1e-12)
  south <- known_three_step_reference(fit, holes$z, kept & data$region == "south")
  expect_equal(excluded$estimate[excluded$known_class %in% "south"], south$bch$estimate,
               tolerance = 1e-12)
  named <- three_step(label_profiles(fit, c("low", "high")), data, "z")
  expect_identical(named$class, rep(c("low", "high"), 3L))
  expect_output(print(three_step(fit, data, "z")), "Known class")
})

test_that("r3step() regresses membership with the pooled errors held fixed", {
  data <- known_three_step_data()
  fit <- known_three_step_fit(data)
  result <- r3step(fit, data, "x")
  posteriors <- get_results(fit, "posteriors", format = "wide")
  p <- as.matrix(posteriors[order(posteriors$row),
                            c("posterior_profile_1", "posterior_profile_2")])
  modal <- max.col(p, ties.method = "first")
  errors <- crossprod(p, outer(modal, 1:2, `==`) * 1) / colSums(p)
  negative <- function(beta) {
    first <- stats::plogis(beta[[1L]] + beta[[2L]] * data$x)
    -sum(log(first * errors[1L, modal] + (1 - first) * errors[2L, modal]))
  }
  found <- stats::optim(c(0, 0), negative, method = "BFGS",
                        control = list(reltol = 1e-15, maxit = 5000L))
  expect_equal(result$estimate, found$par, tolerance = 1e-5)
  # The known class can enter as a covariate.
  with_region <- r3step(fit, transform(data, south = as.numeric(region == "south")),
                        c("x", "south"))
  expect_identical(with_region$term, c("(Intercept)", "x", "south"))
})

test_that("what a known-class three-step does not take is refused by class", {
  data <- known_three_step_data()
  fit <- known_three_step_fit(data)
  separate <- known_three_step_fit(data, invariance = "none")
  expect_error(three_step(separate, data, "z"), class = "latents_unsupported_three_step")
  expect_error(three_step(separate, data, "z"), "numbering of the")
  expect_error(r3step(separate, data, "x"), class = "latents_unsupported_three_step")
  expect_error(three_step(fit, data, "z", level = "groups"), class = "latents_bad_argument")
  expect_error(three_step(fit, data, "z", step_one = "estimated"),
               class = "latents_unsupported_three_step")
  expect_error(three_step(fit, data, "region"), class = "latents_bad_outcome")
  expect_error(three_step(fit, data, "y1"), class = "multilpa_indicator_reused")
  expect_error(r3step(fit, data, "y2"), class = "multilpa_indicator_reused")
  expect_error(r3step(fit, data, "x", by_group_class = TRUE), class = "latents_bad_argument")
  expect_error(r3step(fit, data, "x", level = "groups"), class = "latents_bad_argument")
  expect_error(three_step(fit, data[-1L, ], "z"), class = "latents_bad_inference_data")
  shuffled <- data[c(2L, 1L, seq_len(nrow(data))[-(1:2)]), ]
  expect_error(three_step(fit, shuffled, "z"), class = "latents_bad_inference_data")
  relabelled <- transform(data, region = rev(region))
  expect_error(three_step(fit, relabelled, "z"), class = "latents_bad_inference_data")
  expect_warning(three_step(fit, data["z"], "z"), class = "latents_unverified_alignment")
  expect_error(sensitivity(fit), class = "latents_bad_argument")
  expect_error(bootstrap_lrt(fit, fit), class = "latents_not_a_fit")
})
