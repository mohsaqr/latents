# A regularised screen for item bias: `lca(penalty = "lasso")` frees every
# covariate x indicator direct effect of a latent class model with covariates
# under an L1 penalty (R/lasso-dif.R). The design, the references and the
# tolerances are in equivalence/lasso-dif/README.md.

skip_on_cran()

# The kit's tolerances are absolute differences, so they are asserted as
# max |a - b| < tolerance (expect_equal()'s tolerance is relative).

# Two classes, five binary items, covariates z and w; z moves class membership
# and has ONE direct effect, on u5. The other nine effects are zero.
lasso_dif_data <- function(seed = 1214, n = 600) {
  set.seed(seed)
  z <- round(stats::rnorm(n), 4)
  w <- round(stats::rnorm(n), 4)
  class <- 1L + stats::rbinom(n, 1, stats::plogis(0.5 * z))
  share <- c(0.2, 0.8)
  data.frame(z = z, w = w,
             u1 = stats::rbinom(n, 1, share[class]),
             u2 = stats::rbinom(n, 1, share[class]),
             u3 = stats::rbinom(n, 1, 1 - share[class]),
             u4 = stats::rbinom(n, 1, share[class]),
             u5 = stats::rbinom(n, 1, stats::plogis(c(-1.4, 1.4)[class] + 1.0 * z)))
}

lasso_items <- paste0("u", 1:5)
lasso_covariates <- c("z", "w")

lasso_screen <- function(data = lasso_dif_data(), ...) {
  quietly(lca(data, lasso_items, 2, profile_covariates = lasso_covariates,
              penalty = "lasso", n_starts = 3, seed = 1, ...))
}

# The observed-data log likelihood from the model's definition, at
# standardised covariates: sum_i log sum_k pi_k(z_i) prod_j P(u_ij | k, z_i).
lasso_definition_log_likelihood <- function(theta, data) {
  raw <- as.matrix(data[lasso_covariates])
  centered <- sweep(raw, 2L, colMeans(raw))
  z <- sweep(centered, 2L, sqrt(colMeans(centered^2)), "/")
  u <- as.matrix(data[lasso_items])
  odds <- exp(cbind(1, z) %*% theta$membership)
  priors <- odds / rowSums(odds)
  per_class <- vapply(seq_len(ncol(priors)), function(k) {
    probability <- stats::plogis(sweep(z %*% t(theta$effects), 2L,
                                       theta$intercepts[, k], "+"))
    priors[, k] * exp(rowSums(log(ifelse(u == 1, probability, 1 - probability))))
  }, numeric(nrow(data)))
  sum(log(rowSums(per_class)))
}

test_that("the soft-threshold operator is sign(x) max(|x| - t, 0)", {
  expect_equal(.latents_soft_threshold(c(-3, -0.5, 0, 0.2, 0.5, 2.25), 0.5),
               c(-2.5, 0, 0, 0, 0, 1.75), tolerance = 1e-15)
  expect_identical(.latents_soft_threshold(c(-1, 1), Inf), c(0, 0))
  expect_identical(.latents_soft_threshold(c(-1, 1), 0), c(-1, 1))
})

test_that("the screen returns one row per lambda, indicator and covariate", {
  screen <- lasso_screen()
  expect_s3_class(screen, "latents_lasso_dif")
  effects <- as.data.frame(screen)
  path <- as.data.frame(screen, what = "path")
  expect_named(effects, c("lambda", "indicator", "covariate", "category", "estimate",
                          "selected", "chosen"))
  expect_named(path, c("lambda", "df", "log_likelihood", "n_parameters", "bic",
                       "chosen", "iterations", "converged", "kkt"))
  expect_identical(nrow(path), 20L)
  expect_identical(nrow(effects), 20L * 5L * 2L)
  expect_identical(anyDuplicated(effects[c("lambda", "indicator", "covariate")]), 0L)
  expect_true(all(path$converged))
  expect_identical(sum(path$chosen), 1L)
  # The largest penalty of the grid is lambda_max: nothing is in the model.
  expect_identical(path$df[[1L]], 0L)
  # BIC counts the non-zero effects: 10 item intercepts + 3 membership logits.
  expect_identical(path$n_parameters, 13L + path$df)
  expect_equal(path$bic, -2 * path$log_likelihood + path$n_parameters * log(600),
               tolerance = 1e-12)
  expect_identical(path$bic[path$chosen], min(path$bic))
  counted <- stats::aggregate(estimate ~ lambda, effects, function(b) sum(b != 0))
  expect_identical(as.integer(counted$estimate[order(-counted$lambda)]), path$df)
  # The one true effect, u5 ~ z, is selected; at most 2 of the 9 null ones are.
  chosen <- subset(effects, chosen)
  expect_true(subset(chosen, indicator == "u5" & covariate == "z")$selected)
  expect_lte(sum(subset(chosen, !(indicator == "u5" & covariate == "z"))$selected), 2L)
  expect_gt(subset(chosen, indicator == "u5" & covariate == "z")$estimate, 0)
  expect_identical(chosen$selected, chosen$estimate != 0)
  kept <- as.data.frame(screen, what = "selected")
  expect_identical(nrow(kept), sum(chosen$selected))
  expect_output(print(screen), "BIC chose lambda")
  expect_output(print(screen), "u5 +z")
})

test_that("lambda = 0 is the unpenalised fit with every direct effect", {
  data <- lasso_dif_data()
  screen <- lasso_screen(data, lambda = 0, tol = 1e-9)
  reference <- quietly(lca(data, lasso_items, 2, profile_covariates = lasso_covariates,
                           direct_effects = paste(lasso_items, "~ z + w"),
                           n_starts = 3, seed = 1, tol = 1e-12))
  path <- as.data.frame(screen, what = "path")
  expect_lt(max(abs(path$log_likelihood -
                    (reference$log_likelihood))), 1e-5)
  expect_identical(path$df, 10L)
  expect_identical(path$n_parameters, as.integer(reference$n_parameters))
  both <- merge(as.data.frame(screen), get_results(reference, "direct_effects"),
                by = c("indicator", "covariate"), suffixes = c("_lasso", "_engine"))
  expect_identical(nrow(both), 10L)
  expect_lt(max(abs(both$estimate_lasso -
                    (both$estimate_engine))), 1e-4)
})

test_that("a large lambda sets every effect to exactly zero: the fit without DIF", {
  data <- lasso_dif_data()
  screen <- lasso_screen(data, lambda = 10, tol = 1e-9)
  reference <- quietly(lca(data, lasso_items, 2, profile_covariates = lasso_covariates,
                           n_starts = 3, seed = 1, tol = 1e-12))
  effects <- as.data.frame(screen)
  expect_identical(effects$estimate, numeric(10))
  expect_false(any(effects$selected))
  path <- as.data.frame(screen, what = "path")
  expect_lt(max(abs(path$log_likelihood -
                    (reference$log_likelihood))), 1e-5)
  expect_identical(path$n_parameters, as.integer(reference$n_parameters))
  expect_lt(max(abs(path$bic -
                    (-2 * reference$log_likelihood + reference$n_parameters * log(nrow(data))))), 1e-5)
  expect_identical(nrow(as.data.frame(screen, what = "selected")), 0L)
})

test_that("the Karush-Kuhn-Tucker conditions hold at the solution", {
  data <- lasso_dif_data()
  lambda <- 0.02
  screen <- lasso_screen(data, lambda = lambda, tol = 1e-9)
  theta <- screen$standardized[[1L]]
  # The gradient of the definition's log likelihood, by central differences,
  # per observation.
  step <- 1e-5
  gradient <- matrix(vapply(seq_along(theta$effects), function(index) {
    up <- down <- theta
    up$effects[index] <- up$effects[index] + step
    down$effects[index] <- down$effects[index] - step
    (lasso_definition_log_likelihood(up, data) -
       lasso_definition_log_likelihood(down, data)) / (2 * step)
  }, numeric(1)), nrow(theta$effects)) / nrow(data)
  zero <- theta$effects == 0
  # Both kinds are present at this penalty, or the test would be empty.
  expect_true(any(zero))
  expect_true(any(!zero))
  expect_true(all(abs(gradient[zero]) <= lambda + 1e-5))
  expect_lt(max(abs(gradient[!zero] -
                    (lambda * sign(theta$effects[!zero])))), 1e-5)
  # The log likelihood the screen reports is the definition's.
  expect_lt(max(abs(as.data.frame(screen, what = "path")$log_likelihood -
                    (lasso_definition_log_likelihood(theta, data)))), 1e-8)
  # The free parameters are stationary: intercepts and membership logits.
  free <- function(name, index) {
    up <- down <- theta
    up[[name]][index] <- up[[name]][index] + step
    down[[name]][index] <- down[[name]][index] - step
    (lasso_definition_log_likelihood(up, data) -
       lasso_definition_log_likelihood(down, data)) / (2 * step) / nrow(data)
  }
  expect_lt(max(abs(vapply(seq_along(theta$intercepts),
                           function(index) free("intercepts", index), numeric(1)))), 1e-5)
  expect_lt(max(abs(vapply(4:6, function(index) free("membership", index),
                           numeric(1)))), 1e-5)
})

test_that("lambda_max is the smallest penalty that keeps every effect out", {
  first <- lasso_screen()
  around <- lasso_screen(lambda = first$lambda_max * c(1.001, 0.95))
  expect_identical(as.data.frame(around, what = "path")$df[[1L]], 0L)
  expect_gte(as.data.frame(around, what = "path")$df[[2L]], 1L)
})

test_that("the screen does not depend on the unit of a covariate", {
  data <- lasso_dif_data()
  rescaled <- transform(data, z = 10 * z + 3)
  first <- as.data.frame(lasso_screen(data, lambda = c(0.05, 0.02), tol = 1e-9))
  second <- as.data.frame(lasso_screen(rescaled, lambda = c(0.05, 0.02), tol = 1e-9))
  expect_identical(first$selected, second$selected)
  unit <- ifelse(first$covariate == "z", 10, 1)
  expect_lt(max(abs(second$estimate * unit -
                    (first$estimate))), 1e-5)
})

test_that("without `penalty`, lca() is the fit it was", {
  data <- lasso_dif_data()
  screen <- lasso_screen(data, lambda = 0.05)
  plain <- quietly(lca(data, lasso_items, 2, profile_covariates = lasso_covariates,
                       n_starts = 3, seed = 1))
  expect_false(inherits(plain, "latents_lasso_dif"))
  expect_identical(screen$base$log_likelihood, plain$log_likelihood)
  expect_identical(screen$base$response_probabilities, plain$response_probabilities)
})

test_that("bad input is refused by class", {
  data <- lasso_dif_data()
  expect_error(lca(data, lasso_items, 2, penalty = "lasso"),
               class = "latents_bad_argument")
  expect_error(lca(data, lasso_items, 2, profile_covariates = "z", penalty = "ridge"),
               class = "latents_bad_argument")
  expect_error(lca(data, lasso_items, 2, profile_covariates = "z", penalty = "lasso",
                   lambda = -1), class = "latents_bad_argument")
  expect_error(lca(data, lasso_items, 2, profile_covariates = "z", penalty = "lasso",
                   direct_effects = "u1 ~ z"), class = "latents_bad_argument")
  expect_error(lca(data, lasso_items, 2, profile_covariates = "z", penalty = "lasso",
                   known_class = "u1"), class = "latents_bad_argument")
  expect_error(lca(transform(data, u1 = sample(1:3, 600, TRUE)), lasso_items, 2,
                   profile_covariates = "z", penalty = "lasso"),
               class = "latents_bad_categorical")
  expect_error(lca(transform(data, z = "a"), lasso_items, 2, profile_covariates = "z",
                   penalty = "lasso"), class = "latents_bad_covariate")
  expect_error(lca(transform(data, z = replace(z, 1, NA)), lasso_items, 2,
                   profile_covariates = "z", penalty = "lasso"),
               class = "latents_bad_data")
  # quietly() would muffle the class under test; it muffles nothing here but
  # the single-level notice.
  expect_warning(quietly(lca(data, lasso_items, 2, profile_covariates = lasso_covariates,
                             penalty = "lasso", n_starts = 3, seed = 1, lambda = 0.02,
                             max_iter = 2), classes = "none"),
                 class = "latents_no_converge")
})
