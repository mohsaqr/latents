# Direct effects on ordinal and count indicators (R/direct-location.R, ledger
# row LCA-08) and direct effects that vary by class (`direct_effects =
# list("u ~ z" = "varying")`, LCA-09 and REG-12). The comparisons with Mplus,
# Latent GOLD, MoEClust and the one-class reductions are in
# tests/equivalence/test-direct-effects-m3.R; here are the contracts,
# refusals and invariants.

skip_on_cran()

# Two classes, binary items a b d, an ordinal o (four categories), a count k
# and a continuous y, each moved by z.
location_data <- function(seed = 21, n = 600) {
  set.seed(seed)
  class <- sample(1:2, n, TRUE)
  z <- round(stats::rnorm(n), 4)
  share <- c(0.2, 0.8)
  frame <- data.frame(z = z,
                      a = stats::rbinom(n, 1, share[class]),
                      b = stats::rbinom(n, 1, share[class]),
                      d = stats::rbinom(n, 1, 1 - share[class]))
  latent <- c(-0.8, 0.9)[class] + 0.7 * z + stats::rlogis(n)
  frame$o <- as.integer(cut(latent, c(-Inf, -1, 0, 1, Inf)))
  frame$k <- stats::rpois(n, exp(c(0.2, 1.1)[class] + c(0.5, -0.1)[class] * z))
  frame$y <- c(0, 2)[class] + c(0.8, -0.4)[class] * z + stats::rnorm(n)
  frame$y2 <- c(0, 1.5)[class] + stats::rnorm(n)
  frame
}
data <- location_data()
fit_items <- function(indicator, effects, ...) {
  quietly(lca(data, c("a", "b", "d", indicator), 2, n_starts = 3L, seed = 1L, tol = 1e-10,
              direct_effects = effects, ...))
}

test_that("an effect on an ordinal or count indicator is fitted and reported", {
  invisible(lapply(list(
    list(indicator = "o", args = list(ordinal = "o")),
    list(indicator = "o", args = list(ordinal = "o", ordinal_model = "cumulative")),
    list(indicator = "o", args = list(ordinal = "o", ordinal_model = "cumulative",
                                      link = "probit")),
    list(indicator = "k", args = list(count = "k")),
    list(indicator = "k", args = list(count = "k", count_model = "negative_binomial"))),
    function(case) {
      fit <- do.call(fit_items, c(list(case$indicator, sprintf("%s ~ z", case$indicator)),
                                  case$args))
      effects <- get_results(fit, "direct_effects")
      expect_s3_class(effects, "data.frame")
      expect_identical(nrow(effects), 1L)
      expect_identical(effects$indicator, case$indicator)
      expect_true(is.finite(effects$standard_error))
      # One parameter more than the model without the effect.
      plain <- do.call(fit_items, c(list(case$indicator, character()), case$args))
      expect_identical(fit$n_parameters, plain$n_parameters + 1L)
      expect_gte(fit$log_likelihood, plain$log_likelihood - 1e-6)
    }))
})

test_that("a zero-inflated count takes the effect on its count part", {
  fit <- fit_items("k", "k ~ z", count = "k", count_model = "zero_inflated_poisson")
  plain <- fit_items("k", character(), count = "k", count_model = "zero_inflated_poisson")
  expect_identical(fit$n_parameters, plain$n_parameters + 1L)
  # The inflation probabilities stay one per class, free of z.
  expect_identical(dim(fit$count_inflation), dim(plain$count_inflation))
})

test_that("a class-varying effect has one estimate per class and a profile column", {
  fit <- fit_items("k", list("k ~ z" = "varying"), count = "k")
  effects <- get_results(fit, "direct_effects")
  expect_identical(names(effects)[[1L]], "profile")
  expect_identical(sort(effects$profile), 1:2)
  shared <- fit_items("k", "k ~ z", count = "k")
  expect_identical(fit$n_parameters, shared$n_parameters + 1L)
  expect_gte(fit$log_likelihood, shared$log_likelihood - 1e-6)
  expect_match(paste(utils::capture.output(print(fit)), collapse = "\n"), "by class")
})

test_that("`\"equal\"` in a list is the released character form", {
  listed <- fit_items("o", list("o ~ z" = "equal"), ordinal = "o")
  plain <- fit_items("o", "o ~ z", ordinal = "o")
  expect_equal(listed$log_likelihood, plain$log_likelihood, tolerance = 1e-10)
  expect_equal(get_results(listed, "direct_effects"), get_results(plain, "direct_effects"),
               tolerance = 1e-8)
})

test_that("a class-varying effect on every continuous indicator is the expert network", {
  shared <- quietly(lpa(data, c("y", "y2"), 2, model = "VVV", n_starts = 3L, seed = 1L,
                        tol = 1e-10, direct_effects = list("y ~ z" = "varying",
                                                           "y2 ~ z" = "varying")))
  effects <- get_results(shared, "direct_effects")
  expect_identical(nrow(effects), 4L)
  # Two means, three covariance terms and two slopes per class, one class logit.
  expect_equal(shared$n_parameters, 2 * (2 + 3 + 2) + 1)
})

test_that("rescaling the covariate rescales the effects and leaves the fit", {
  # Scale equivariance: z * 2 halves every effect and its error, shared or by
  # class, and leaves the likelihood.
  doubled <- transform(data, z = 2 * z)
  invisible(lapply(list(list("k", list("k ~ z" = "varying"), list(count = "k")),
                        list("o", "o ~ z", list(ordinal = "o", ordinal_model = "cumulative"))),
                   function(case) {
    original <- do.call(fit_items, c(list(case[[1L]], case[[2L]]), case[[3L]]))
    rescaled <- quietly(do.call(lca, c(list(doubled, c("a", "b", "d", case[[1L]]), 2,
                                            n_starts = 3L, seed = 1L, tol = 1e-10,
                                            direct_effects = case[[2L]]), case[[3L]])))
    expect_equal(rescaled$log_likelihood, original$log_likelihood, tolerance = 1e-7)
    ours <- get_results(original, "direct_effects")
    theirs <- get_results(rescaled, "direct_effects")
    expect_equal(sort(theirs$estimate), sort(ours$estimate) / 2, tolerance = 1e-5)
    expect_equal(sort(theirs$standard_error), sort(ours$standard_error) / 2, tolerance = 1e-4)
  }))
})

test_that("direct effects the model cannot hold are refused by class", {
  expect_error(fit_items("o", list("o ~ z" = "sometimes"), ordinal = "o"),
               class = "latents_bad_argument")
  expect_error(fit_items("o", list("o ~ z" = c("equal", "varying")), ordinal = "o"),
               class = "latents_bad_argument")
  censored <- transform(data, s = pmax(y, 0))
  expect_error(quietly(lpa(censored, c("y2", "s"), 2, censored = "s", n_starts = 1L, seed = 1L,
                           direct_effects = "s ~ z")),
               class = "latents_bad_argument")
  expect_error(fit_items("o", "o ~ z", ordinal = "o", noise = TRUE),
               class = "latents_bad_argument")
  plain <- fit_items("k", character(), count = "k")
  expect_error(fit_items("k", "k ~ z", count = "k", start = starting_values(plain)),
               class = "latents_bad_argument")
  # An ellipsoidal structure with effects that vary by class needs the same
  # varying covariates on every continuous indicator (the expert network).
  expect_error(quietly(lpa(data, c("y", "y2"), 2, model = "VVV", n_starts = 1L, seed = 1L,
                           direct_effects = list("y ~ z" = "varying"))),
               class = "latents_bad_argument")
})

test_that("effects on ordinal and count indicators combine with membership covariates", {
  with_w <- transform(data, w = stats::rnorm(nrow(data)))
  invisible(lapply(list(list("k", list("k ~ z" = "varying"), list(count = "k")),
                        list("o", "o ~ z", list(ordinal = "o", ordinal_model = "cumulative"))),
                   function(case) {
    fit_with <- function(...) {
      quietly(do.call(lca, c(list(with_w, c("a", "b", "d", case[[1L]]), 2, n_starts = 3L,
                                  seed = 1L, tol = 1e-10, direct_effects = case[[2L]]),
                             case[[3L]], list(...))))
    }
    covariate <- fit_with(profile_covariates = "w")
    plain <- fit_with()
    expect_equal(covariate$n_parameters, plain$n_parameters + 1)
    expect_gte(covariate$log_likelihood, plain$log_likelihood - 1e-6)
    expect_identical(nrow(get_results(covariate, "direct_effects")),
                     nrow(get_results(plain, "direct_effects")))
  }))
})
