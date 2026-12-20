# The former Mplus AUXILIARY settings that three_step() covers (ledger row
# STEP-04): DCAT, the Lanza-Tran-Bray class probabilities of a categorical
# outcome (`method = "lanza"`), and the equality test of (e), the Wald test
# of equal class means pooled over pseudo-class draws (`method =
# "pseudo_class"`, `contrast = "overall"`). The comparisons with Mplus and
# with the published simulations are in tests/equivalence/
# test-step-three-auxiliary.R.

skip_on_cran()

.aux_data <- function(seed = 11L, n = 600L) {
  set.seed(seed)
  truth <- 1L + as.integer(stats::runif(n) > 0.45)
  items <- vapply(seq_len(5L), function(item) {
    as.integer(stats::runif(n) < ifelse(truth == 2L, 0.8, 0.25))
  }, integer(n))
  colnames(items) <- paste0("u", seq_len(5L))
  shares <- rbind(c(0.6, 0.3, 0.1), c(0.2, 0.3, 0.5))
  uniform <- stats::runif(n)
  code <- 1L + (uniform > shares[truth, 1L]) + (uniform > shares[truth, 1L] + shares[truth, 2L])
  data.frame(items, grade = factor(c("low", "mid", "high")[code], levels = c("low", "mid", "high")),
             mid = as.integer(code == 2L), high = as.integer(code == 3L),
             y = stats::rnorm(n, ifelse(truth == 2L, 0.7, 0)), z = stats::rnorm(n))
}
.aux_items <- paste0("u", seq_len(5L))
.aux_fit <- function(data, covariates = c("mid", "high")) {
  quietly(lca(data, .aux_items, n_classes = 2, n_starts = 6, seed = 1, tol = 1e-12,
              profile_covariates = covariates))
}

test_that("DCAT is Bayes' theorem on the membership model, by hand", {
  data <- .aux_data()
  fit <- .aux_fit(data)
  table <- as.data.frame(three_step(fit, data, "grade", method = "lanza"))
  expect_identical(table$method, rep("lanza", 6L))
  expect_identical(table$category, rep(c("low", "mid", "high"), 2L))
  # P(class | category) from the fitted logits (the last class is the
  # reference), the sample shares of the categories, then Bayes' theorem.
  design <- rbind(low = c(1, 0, 0), mid = c(1, 1, 0), high = c(1, 0, 1))
  logit <- as.vector(design %*% fit$profile_coefficients)
  given_category <- cbind(stats::plogis(logit), 1 - stats::plogis(logit))
  shares <- as.vector(table(data$grade)) / nrow(data)
  joint <- shares * given_category
  by_hand <- sweep(joint, 2L, colSums(joint), "/")
  expect_equal(table$estimate, as.vector(by_hand), tolerance = 1e-6)
  # Invariants: a distribution in every class, and the classes mix back to
  # the sample shares of the categories.
  expect_equal(as.vector(tapply(table$estimate, table$class, sum)), c(1, 1), tolerance = 1e-12)
  sizes <- colMeans(.multilpa_level_assignments(fit, "individuals")$posteriors)
  expect_equal(as.vector(matrix(table$estimate, 3L) %*% sizes), shares, tolerance = 1e-10)
  expect_true(all(table$conf_low < table$estimate & table$estimate < table$conf_high))
})

test_that("DCAT is the one-step model with the outcome as a nominal indicator", {
  data <- .aux_data()
  table <- as.data.frame(three_step(.aux_fit(data), data, "grade", method = "lanza"))
  # The membership model given the categories and the sample shares are a
  # saturated model of class and outcome: the same likelihood, up to the
  # constant sum(log(shares)), as the latent class model with the outcome as
  # one more indicator, whose response probabilities are then DCAT's.
  one_step <- quietly(lca(data, c(.aux_items, "grade"), n_classes = 2, n_starts = 6,
                          seed = 1, tol = 1e-12))
  inference <- as.data.frame(parameter_inference(one_step, vcov_type = "robust"))
  rows <- inference[inference$parameter == "response" & startsWith(inference$term, "grade:"), ]
  key <- paste(sub("^profile_", "", tolower(gsub(" ", "_", rows$outcome))),
               sub("^grade:", "", rows$term))
  at <- match(paste(table$class, table$category), key)
  expect_false(anyNA(at))
  # The classes may be numbered the other way round in the second fit.
  flipped <- match(paste(3L - table$class, table$category), key)
  if (sum(abs(rows$estimate[flipped] - table$estimate)) <
      sum(abs(rows$estimate[at] - table$estimate))) at <- flipped
  expect_equal(table$estimate, rows$estimate[at], tolerance = 1e-5)
  # The delta method takes the category shares as independent of the
  # membership coefficients, which they are in expectation; the one-step
  # sandwich keeps their sample cross-products, so the errors agree to a
  # fraction of a percent, not exactly (largest relative difference 0.006).
  expect_equal(table$standard_error, rows$standard_error[at], tolerance = 0.02)
})

test_that("DCAT reports class differences and the overall test", {
  data <- .aux_data()
  fit <- .aux_fit(data)
  means <- as.data.frame(three_step(fit, data, "grade", method = "lanza"))
  pairs <- as.data.frame(three_step(fit, data, "grade", method = "lanza", contrast = "pairs"))
  expect_equal(pairs$estimate, means$estimate[4:6] - means$estimate[1:3], tolerance = 1e-12)
  expect_true(all(pairs$standard_error > 0))
  # The differences of a distribution sum to zero.
  expect_equal(sum(pairs$estimate), 0, tolerance = 1e-12)
  overall <- as.data.frame(three_step(fit, data, "grade", method = "lanza",
                                      contrast = "overall"))
  expect_identical(overall$df, 2L)
  expect_true(overall$statistic > 0 && overall$p_value < 0.001)
  # A binary outcome needs one indicator column.
  data$top <- data$grade == "high"
  binary <- as.data.frame(three_step(.aux_fit(data, "high"), data, "top", method = "lanza"))
  expect_identical(nrow(binary), 4L)
})

test_that("DCAT refuses a fit that does not hold the categories, by class", {
  data <- .aux_data()
  expect_error(three_step(.aux_fit(data, "mid"), data, "grade", method = "lanza"),
               class = "latents_bad_argument")
  expect_error(three_step(.aux_fit(data, c("mid", "z")), data, "grade", method = "lanza"),
               class = "latents_bad_argument")
  expect_error(three_step(.aux_fit(data, c("mid", "high", "z")), data, "grade",
                          method = "lanza"), class = "latents_bad_argument")
  plain <- quietly(lca(data, .aux_items, n_classes = 2, n_starts = 6, seed = 1))
  expect_error(three_step(plain, data, "grade", method = "lanza"),
               class = "latents_bad_argument")
  fit <- .aux_fit(data)
  holed <- data
  holed$grade[1:3] <- NA
  expect_error(three_step(fit, holed, "grade", method = "lanza", missing = "exclude"),
               class = "latents_bad_argument")
  expect_error(three_step(fit, data, "grade", method = "lanza", covariates = "z"),
               class = "latents_bad_argument")
})

# The draws of three_step(), repeated by hand: one uniform per unit and
# draw, through the inverse of the cumulative posterior.
.aux_draws <- function(fit, draws, seed) {
  posteriors <- .multilpa_level_assignments(fit, "individuals")$posteriors
  cumulative <- t(apply(posteriors, 1L, cumsum))
  set.seed(seed)
  lapply(seq_len(draws), function(draw) {
    uniform <- stats::runif(nrow(posteriors))
    1L + rowSums(cumulative[, -ncol(cumulative), drop = FALSE] < uniform)
  })
}

test_that("the pooled test of equal class means is the Wald test of Mplus's note, by hand", {
  set.seed(5)
  n <- 450L
  truth <- sample(3L, n, replace = TRUE)
  data <- data.frame(a = stats::rnorm(n, c(-2, 0, 2)[truth]),
                     b = stats::rnorm(n, c(2, -2, 0)[truth]),
                     y = stats::rnorm(n, c(0, 0.3, 0.6)[truth]))
  fit <- quietly(lpa(data, c("a", "b"), n_profiles = 3, n_starts = 6, seed = 1))
  set.seed(42)
  pooled <- as.data.frame(three_step(fit, data, "y", method = "pseudo_class", draws = 7,
                                     contrast = "overall"))
  # Asparouhov and Muthen (2007): D_l the adjacent differences of the class
  # means in draw l, W_l = M A_l M' with A_l the diagonal of the variances of
  # the means, V = mean(W_l) + (1 + 1/L) cov(D_l), W = D' V^-1 D. The variance
  # of a mean carries the package's finite-sample factor n / (n - 1).
  adjacent <- rbind(c(1, -1, 0), c(0, 1, -1))
  by_draw <- lapply(.aux_draws(fit, 7L, 42L), function(class) {
    mean_of <- as.vector(tapply(data$y, class, mean))
    variance <- n / (n - 1) * as.vector(tapply(data$y, class, function(y) {
      sum((y - mean(y))^2) / length(y)^2
    }))
    list(difference = as.vector(adjacent %*% mean_of),
         within = adjacent %*% diag(variance) %*% t(adjacent))
  })
  differences <- vapply(by_draw, `[[`, numeric(2L), "difference")
  total <- Reduce(`+`, lapply(by_draw, `[[`, "within")) / 7 +
    (1 + 1 / 7) * stats::cov(t(differences))
  by_hand <- as.numeric(crossprod(rowMeans(differences), solve(total, rowMeans(differences))))
  expect_equal(pooled$statistic, by_hand, tolerance = 1e-8)
  expect_identical(pooled$df, 2L)
  expect_equal(pooled$p_value, stats::pchisq(by_hand, 2, lower.tail = FALSE), tolerance = 1e-10)
  expect_identical(pooled$method, "pseudo_class")
  expect_output(print(three_step(fit, data, "y", method = "pseudo_class", draws = 3,
                                 contrast = "overall")), "pseudo-class, 3 draws")
})

test_that("with separated classes the pooled test is the modal test", {
  set.seed(9)
  n <- 200L
  truth <- sample(2L, n, replace = TRUE)
  data <- data.frame(a = stats::rnorm(n, c(-6, 6)[truth]), b = stats::rnorm(n, c(-6, 6)[truth]),
                     y = stats::rnorm(n, c(0, 0.4)[truth]))
  fit <- quietly(lpa(data, c("a", "b"), n_profiles = 2, n_starts = 4, seed = 1))
  pooled <- as.data.frame(three_step(fit, data, "y", method = "pseudo_class", draws = 5,
                                     contrast = "overall"))
  modal <- as.data.frame(three_step(fit, data, "y", method = "modal", contrast = "overall"))
  expect_equal(pooled$statistic, modal$statistic, tolerance = 1e-8)
  expect_equal(pooled$p_value, modal$p_value, tolerance = 1e-8)
})

test_that("the pooled test is refused where no covariance is pooled, by class", {
  data <- .aux_data()
  fit <- quietly(lca(data, .aux_items, n_classes = 2, n_starts = 6, seed = 1))
  expect_error(three_step(fit, data, "grade", method = "pseudo_class", contrast = "overall"),
               class = "latents_unsupported_three_step")
  expect_error(three_step(fit, data, "y", method = "pseudo_class", contrast = "overall",
                          covariates = "z"), class = "latents_unsupported_three_step")
})
