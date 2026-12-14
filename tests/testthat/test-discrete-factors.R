# Latent class factor analysis: lca(factor_levels = ) (R/discrete-factors.R).
# Designs and tolerances are those of equivalence/discrete-factors/README.md.

# Binary items from discrete factors: `intercepts` one per item, `loadings`
# items by factors, `level_probabilities` one vector per factor.
simulate_discrete_factors <- function(n, level_probabilities, intercepts, loadings) {
  scores <- vapply(level_probabilities, function(probability) {
    (sample.int(length(probability), n, replace = TRUE, prob = probability) - 1) /
      (length(probability) - 1)
  }, numeric(n))
  logits <- sweep(scores %*% t(loadings), 2L, intercepts, "+")
  items <- (matrix(runif(length(logits)), nrow = n) < plogis(logits)) + 0L
  setNames(as.data.frame(items), sprintf("y%d", seq_len(ncol(items))))
}

# The latent class log likelihood from class probabilities and a long table of
# response probabilities, computed without any package code.
hand_log_likelihood <- function(data, vars, classes, probabilities) {
  per_class <- vapply(classes$class, function(class) {
    per_item <- vapply(vars, function(indicator) {
      rows <- probabilities[probabilities$indicator == indicator &
                              probabilities$class == class, ]
      log(rows$probability[match(as.character(data[[indicator]]), rows$category)])
    }, numeric(nrow(data)))
    log(classes$probability[classes$class == class]) + rowSums(per_item, na.rm = TRUE)
  }, numeric(nrow(data)))
  sum(log(rowSums(exp(per_class))))
}

d2_design <- list(level_probabilities = list(c(0.3, 0.4, 0.3)),
                  intercepts = c(-1.5, -1.3, -1.1, -0.9, -0.7, -0.5),
                  loadings = cbind(c(2, 2.3, 2.6, 2.9, 3.2, 3.5)))

test_that("the default lca() result is unchanged by the new argument", {
  set.seed(1401)
  data <- simulate_discrete_factors(300, list(c(0.6, 0.4)), rep(-1, 4), cbind(rep(2.5, 4)))
  vars <- names(data)
  without <- lca(data, vars, n_classes = 2, seed = 11, n_starts = 3)
  with_null <- lca(data, vars, n_classes = 2, seed = 11, n_starts = 3,
                   factor_levels = NULL)
  expect_identical(as.numeric(logLik(without)), as.numeric(logLik(with_null)))
  expect_identical(get_results(without, "responses"), get_results(with_null, "responses"))
  expect_s3_class(without, "multilpa")
})

test_that("one factor with two levels is the two-class model (D1)", {
  set.seed(1401)
  class <- sample.int(2, 600, replace = TRUE, prob = c(0.6, 0.4))
  probability <- rbind(c(0.15, 0.2, 0.1, 0.25, 0.3), c(0.8, 0.7, 0.85, 0.75, 0.6))
  data <- setNames(as.data.frame((matrix(runif(600 * 5), 600) < probability[class, ]) + 0L),
                   sprintf("y%d", 1:5))
  vars <- names(data)
  factor_fit <- lca(data, vars, factor_levels = 2, seed = 21)
  class_fit <- lca(data, vars, n_classes = 2, seed = 21)
  expect_s3_class(factor_fit, "latents_discrete_factors")
  expect_lt(max(abs(as.numeric(logLik(factor_fit)) -
                     as.numeric(logLik(class_fit)))), 1e-5)
  expect_identical(attr(logLik(factor_fit), "df"), 11L)

  implied <- as.data.frame(factor_fit, what = "probabilities")
  free <- get_results(class_fit, "responses")
  yes_factor <- subset(implied, category == "1")
  yes_free <- free[as.character(free$category) == "1", ]
  factor_matrix <- matrix(yes_factor$probability, nrow = 2,
                          dimnames = list(NULL, unique(yes_factor$indicator)))
  free_matrix <- tapply(yes_free$probability,
                        list(yes_free$profile, as.character(yes_free$indicator)), mean)[, vars]
  free_matrix <- free_matrix[order(rowSums(free_matrix)), ]
  factor_matrix <- factor_matrix[order(rowSums(factor_matrix)), ]
  expect_lt(max(abs(unname(factor_matrix) -
                     unname(free_matrix))), 1e-3)

  skip_if_not_installed("poLCA")
  recoded <- as.data.frame(lapply(data, \(x) x + 1L))
  set.seed(3)
  reference <- poLCA::poLCA(cbind(y1, y2, y3, y4, y5) ~ 1, recoded, nclass = 2,
                            nrep = 5, verbose = FALSE, tol = 1e-12, maxiter = 5000)
  expect_lt(max(abs(as.numeric(logLik(factor_fit)) -
                     reference$llik)), 1e-5)
})

test_that("three levels: a restricted three-class model with the reported likelihood (D2)", {
  set.seed(1402)
  data <- do.call(simulate_discrete_factors, c(list(n = 800), d2_design))
  vars <- names(data)
  fit <- lca(data, vars, factor_levels = 3, seed = 22)
  free <- lca(data, vars, n_classes = 3, seed = 22)
  expect_lte(as.numeric(logLik(fit)), as.numeric(logLik(free)) + 1e-6)
  expect_identical(attr(logLik(fit), "df"), 14L)

  hand <- hand_log_likelihood(data, vars, as.data.frame(fit, what = "classes"),
                              as.data.frame(fit, what = "probabilities"))
  expect_lt(max(abs(as.numeric(logLik(fit)) -
                     hand)), 1e-8)

  # Invariants: probabilities sum to one; the logit is linear in the level.
  levels <- as.data.frame(fit, what = "levels")
  expect_equal(sum(levels$probability), 1, tolerance = 1e-12)
  implied <- as.data.frame(fit, what = "probabilities")
  sums <- aggregate(probability ~ indicator + class, implied, sum)
  expect_equal(sums$probability, rep(1, nrow(sums)), tolerance = 1e-12)
  yes <- subset(implied, category == "1")
  logit <- matrix(qlogis(yes$probability), nrow = 3)
  expect_equal(logit[2, ] - logit[1, ], logit[3, ] - logit[2, ], tolerance = 1e-8)
  parameters <- as.data.frame(fit, what = "parameters")
  expect_equal(subset(parameters, term == "loading")$estimate, logit[3, ] - logit[1, ],
               tolerance = 1e-8)
  expect_equal(subset(parameters, term == "intercept")$estimate, logit[1, ],
               tolerance = 1e-8)
  posteriors <- as.data.frame(fit, what = "posteriors")
  expect_identical(nrow(posteriors), nrow(data))
  expect_equal(rowSums(posteriors[sprintf("probability_%d", 1:3)]), rep(1, nrow(data)),
               tolerance = 1e-10, ignore_attr = TRUE)

  # Permuting the rows leaves the likelihood where it was.
  shuffled <- lca(data[rev(seq_len(nrow(data))), ], vars, factor_levels = 3, seed = 22)
  expect_lt(max(abs(as.numeric(logLik(shuffled)) -
                     as.numeric(logLik(fit)))), 1e-6)

  skip_if_not_installed("numDeriv")
  objective <- function(theta) latents:::.latents_dfactor_loglik(theta, fit$spec)
  expect_lt(max(abs(numDeriv::grad(objective, fit$estimates))), 1e-3)
  hessian <- numDeriv::hessian(objective, fit$estimates)
  reference_se <- sqrt(diag(solve(-hessian)))
  expect_equal(c(parameters$se), reference_se[-(1:2)], tolerance = 1e-3)
})

test_that("the analytic score is the gradient of the log likelihood (D3, D4)", {
  skip_if_not_installed("numDeriv")
  set.seed(1403)
  level <- sample.int(3, 600, replace = TRUE, prob = c(0.3, 0.4, 0.3))
  data <- setNames(as.data.frame(lapply(1:4, function(item) {
    logits <- cbind(0, -0.5 + 1.5 * (level - 1) / 2, -1 + 3 * (level - 1) / 2)
    probability <- exp(logits) / rowSums(exp(logits))
    cumulative <- t(apply(probability, 1L, cumsum))
    factor(c("a", "b", "c")[1L + rowSums(runif(600) > cumulative[, 1:2])])
  })), sprintf("y%d", 1:4))
  fit <- lca(data, names(data), factor_levels = 3, seed = 23, n_starts = 4)
  objective <- function(theta) latents:::.latents_dfactor_loglik(theta, fit$spec)
  away <- fit$estimates + seq(-0.3, 0.3, length.out = length(fit$estimates))
  expect_lt(max(abs(colSums(latents:::.latents_dfactor_scores(away, fit$spec)) -
                     numDeriv::grad(objective, away))), 1e-5)
  expect_lt(max(abs(numDeriv::grad(objective, fit$estimates))), 1e-3)
  expect_identical(attr(logLik(fit), "df"), 2L + 4L * 4L)
  hand <- hand_log_likelihood(data, names(data), as.data.frame(fit, what = "classes"),
                              as.data.frame(fit, what = "probabilities"))
  expect_lt(max(abs(as.numeric(logLik(fit)) -
                     hand)), 1e-8)

  set.seed(1404)
  two <- simulate_discrete_factors(
    1000, list(c(0.5, 0.5), c(0.6, 0.4)), rep(-1.2, 6),
    cbind(c(3, 3, 3, 0, 0, 1), c(0, 0, 0, 3, 3, 3)))
  fit_two <- lca(two, names(two), factor_levels = c(2, 2), seed = 24, n_starts = 6)
  objective_two <- function(theta) latents:::.latents_dfactor_loglik(theta, fit_two$spec)
  away_two <- fit_two$estimates + seq(0.2, -0.2, length.out = length(fit_two$estimates))
  expect_lt(max(abs(colSums(latents:::.latents_dfactor_scores(away_two, fit_two$spec)) -
                     numDeriv::grad(objective_two, away_two))), 1e-5)
  expect_identical(attr(logLik(fit_two), "df"), 2L + 6L * 3L)
  classes <- as.data.frame(fit_two, what = "classes")
  expect_identical(nrow(classes), 4L)
  # Independent factors: the joint class probabilities are the products.
  levels <- as.data.frame(fit_two, what = "levels")
  expect_equal(classes$probability,
               subset(levels, factor == 1)$probability[classes$factor_1] *
                 subset(levels, factor == 2)$probability[classes$factor_2],
               tolerance = 1e-12)
  hand_two <- hand_log_likelihood(two, names(two), classes,
                                  as.data.frame(fit_two, what = "probabilities"))
  expect_lt(max(abs(as.numeric(logLik(fit_two)) -
                     hand_two)), 1e-8)
  # Additive logits: the interaction contrast over the four classes is zero.
  yes <- subset(as.data.frame(fit_two, what = "probabilities"), category == "1")
  logit <- matrix(qlogis(yes$probability), nrow = 4)
  expect_equal(logit[4, ] - logit[3, ] - logit[2, ] + logit[1, ], rep(0, 6),
               tolerance = 1e-8)
  # The four-class restricted model is below the free four-class model.
  free <- lca(two, names(two), n_classes = 4, seed = 24)
  expect_lte(as.numeric(logLik(fit_two)), as.numeric(logLik(free)) + 1e-6)
})

test_that("the generating values are recovered (D5)", {
  set.seed(1405)
  data <- do.call(simulate_discrete_factors, c(list(n = 5000), d2_design))
  fit <- lca(data, names(data), factor_levels = 3, seed = 25, n_starts = 5)
  parameters <- as.data.frame(fit, what = "parameters")
  truth <- as.vector(rbind(d2_design$intercepts, d2_design$loadings[, 1]))
  expect_true(all(is.finite(parameters$se)))
  expect_lt(max(abs(parameters$estimate - truth) / parameters$se), 4)
  expect_lt(max(abs(parameters$estimate - truth)), 0.5)
  levels <- as.data.frame(fit, what = "levels")
  expect_lt(max(abs(levels$probability - c(0.3, 0.4, 0.3))), 0.05)
  # The same distance in standard errors, to tell sampling error from a wrong
  # solution when the absolute bound above is missed.
  expect_true(all(is.finite(levels$se)))
  expect_lt(max(abs(levels$probability - c(0.3, 0.4, 0.3)) / levels$se), 4)
  expect_output(print(fit), "Latent class factor model")
})

test_that("bad input is refused by class", {
  set.seed(1406)
  data <- simulate_discrete_factors(200, list(c(0.5, 0.5)), rep(-1, 4), cbind(rep(2, 4)))
  vars <- names(data)
  expect_error(lca(data, vars, factor_levels = 1), class = "latents_bad_argument")
  expect_error(lca(data, vars, factor_levels = 2.5), class = "latents_bad_argument")
  expect_error(lca(data, vars, n_classes = 3, factor_levels = 2),
               class = "latents_bad_argument")
  expect_error(lca(data, vars, factor_levels = 2, known_class = "y1"),
               class = "latents_bad_argument")
  expect_error(lca(data, vars, factor_levels = 2, ordinal = "y1"),
               class = "latents_bad_argument")
  expect_error(lca(data, c(vars, "absent"), factor_levels = 2),
               class = "latents_bad_argument")
  holes <- data
  holes$y1[1:5] <- NA
  expect_error(lca(holes, vars, factor_levels = 2), class = "latents_bad_data")
  fiml <- lca(holes, vars, factor_levels = 2, missing = "fiml", seed = 26, n_starts = 3)
  expect_identical(nrow(as.data.frame(fiml, what = "posteriors")), 200L)
  expect_error(as.data.frame(fiml, what = "nothing"), class = "latents_bad_argument")
})
