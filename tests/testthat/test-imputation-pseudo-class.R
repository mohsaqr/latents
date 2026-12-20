# Pseudo-class draws (`three_step(method = "pseudo_class")`) and imputation
# from a fitted latent class or profile model (`impute_from()`).
# Design and tolerances: equivalence/imputation-pseudo-class/README.md.

skip_on_cran()

.pc_data <- function(seed = 1L, n = 300L, separation = 1.2) {
  set.seed(seed)
  truth <- 1L + as.integer(stats::runif(n) > 0.5)
  data.frame(a = stats::rnorm(n, ifelse(truth == 2L, separation, -separation)),
             b = stats::rnorm(n, ifelse(truth == 2L, separation, -separation)),
             y = stats::rnorm(n, ifelse(truth == 2L, 3, 0)),
             z = stats::rnorm(n),
             passed = stats::runif(n) < ifelse(truth == 2L, 0.7, 0.3))
}

.pc_fit <- function(data) {
  quietly(lpa(data, c("a", "b"), n_profiles = 2, n_starts = 4, seed = 1))
}

# The draws of three_step(), repeated by hand: one uniform per unit and
# draw, through the inverse of the cumulative posterior.
.pc_draws <- function(fit, draws, seed) {
  posteriors <- .multilpa_level_assignments(fit, "individuals")$posteriors
  cumulative <- t(apply(posteriors, 1L, cumsum))
  set.seed(seed)
  lapply(seq_len(draws), function(draw) {
    uniform <- stats::runif(nrow(posteriors))
    1L + rowSums(cumulative[, -ncol(cumulative), drop = FALSE] < uniform)
  })
}

test_that("pseudo-class means are Rubin's rules over the draws, by hand", {
  data <- .pc_data()
  fit <- .pc_fit(data)
  draws <- 5L
  set.seed(42)
  pooled <- as.data.frame(three_step(fit, data, "y", method = "pseudo_class",
                                     draws = draws, vcov_type = "independent"))
  classes <- .pc_draws(fit, draws, 42)
  n <- nrow(data)
  by_draw <- lapply(classes, function(class) {
    vapply(seq_len(2L), function(k) {
      values <- data$y[class == k]
      c(mean(values),
        (n / (n - 1)) * sum((values - mean(values))^2) / length(values)^2)
    }, numeric(2))
  })
  estimates <- vapply(by_draw, function(draw) draw[1L, ], numeric(2))
  variances <- vapply(by_draw, function(draw) draw[2L, ], numeric(2))
  q <- rowMeans(estimates)
  within <- rowMeans(variances)
  between <- apply(estimates, 1L, stats::var)
  total <- within + (1 + 1 / draws) * between
  riv <- (1 + 1 / draws) * between / within
  df <- (draws - 1) * (1 + 1 / riv)^2
  expect_identical(pooled$method, rep("pseudo_class", 2L))
  expect_equal(pooled$estimate, q, tolerance = 1e-10)
  expect_equal(pooled$standard_error, sqrt(total), tolerance = 1e-10)
  expect_equal(pooled$df, df, tolerance = 1e-10)
  expect_equal(pooled$within, within, tolerance = 1e-10)
  expect_equal(pooled$between, between, tolerance = 1e-10)
  expect_equal(pooled$conf_low, q - stats::qt(0.975, df) * sqrt(total), tolerance = 1e-10)
  expect_true(all(between > 0))

  skip_if_not_installed("mice")
  reference <- lapply(seq_len(2L), function(k) {
    mice::pool.scalar(estimates[k, ], variances[k, ], n = Inf)
  })
  expect_equal(pooled$estimate, vapply(reference, `[[`, numeric(1), "qbar"),
               tolerance = 1e-10)
  expect_equal(pooled$standard_error^2, vapply(reference, `[[`, numeric(1), "t"),
               tolerance = 1e-10)
  expect_equal(pooled$df, vapply(reference, `[[`, numeric(1), "df"), tolerance = 1e-10)
})

test_that("with perfectly separated classes the draws are the modal assignment", {
  data <- .pc_data(seed = 2L, separation = 6)
  fit <- .pc_fit(data)
  modal <- as.data.frame(three_step(fit, data, "y", method = "modal"))
  set.seed(7)
  pooled <- as.data.frame(three_step(fit, data, "y", method = "pseudo_class", draws = 6))
  expect_equal(pooled$estimate, modal$estimate, tolerance = 1e-10)
  expect_equal(pooled$standard_error, modal$standard_error, tolerance = 1e-10)
  expect_equal(pooled$conf_high, modal$conf_high, tolerance = 1e-10)
  expect_identical(pooled$between, c(0, 0))
  expect_true(all(is.infinite(pooled$df)) && all(pooled$fmi == 0))
})

test_that("pseudo-class draws are reproducible, and the default is untouched", {
  data <- .pc_data()
  fit <- .pc_fit(data)
  set.seed(3)
  first <- three_step(fit, data, "y", method = "pseudo_class", draws = 4)
  set.seed(3)
  second <- three_step(fit, data, "y", method = "pseudo_class", draws = 4)
  expect_identical(first, second)
  expect_s3_class(first, "latents_table")
  expect_output(print(first), "pseudo-class, 4 draws")
  # The default draws nothing: the stream is where it was, the table is BCH.
  set.seed(9)
  before <- .Random.seed
  default <- three_step(fit, data, "y")
  expect_identical(.Random.seed, before)
  expect_identical(default, three_step(fit, data, "y", method = "bch"))
  expect_identical(unique(default$method), "bch")
  expect_false("df" %in% names(default))
})

test_that("pooled differences, probabilities and slopes keep their structure", {
  data <- .pc_data()
  fit <- .pc_fit(data)
  draws <- 4L
  set.seed(5)
  means <- as.data.frame(three_step(fit, data, "y", method = "pseudo_class",
                                    draws = draws))
  set.seed(5)
  pairs <- as.data.frame(three_step(fit, data, "y", method = "pseudo_class",
                                    draws = draws, contrast = "pairs"))
  # Rubin's estimate is a mean, so it commutes with the difference.
  expect_equal(pairs$estimate, means$estimate[2L] - means$estimate[1L],
               tolerance = 1e-10)
  expect_true(all(c("statistic", "p_value", "p_adjusted", "df") %in% names(pairs)))
  expect_equal(pairs$p_value,
               2 * stats::pt(-abs(pairs$estimate / pairs$standard_error), pairs$df),
               tolerance = 1e-10)

  # A categorical outcome: each class's pooled probabilities sum to one.
  set.seed(5)
  shares <- as.data.frame(three_step(fit, data, "passed", method = "pseudo_class",
                                     draws = draws))
  expect_equal(as.vector(tapply(shares$estimate, shares$class, sum)), c(1, 1),
               tolerance = 1e-10)

  # A regression within class against lm() in each drawn class.
  set.seed(5)
  slopes <- as.data.frame(three_step(fit, data, "y", method = "pseudo_class",
                                     draws = draws, covariates = "z"))
  classes <- .pc_draws(fit, draws, 5)
  by_hand <- rowMeans(vapply(classes, function(class) {
    vapply(seq_len(2L), function(k) {
      stats::coef(stats::lm(y ~ z, data = data[class == k, ]))[["z"]]
    }, numeric(1))
  }, numeric(2)))
  pooled_slopes <- subset(slopes, term == "z")
  expect_equal(pooled_slopes$estimate, by_hand, tolerance = 1e-6)
})

test_that("pseudo-class membership regression is the pooled logit of the draws", {
  data <- .pc_data()
  fit <- .pc_fit(data)
  draws <- 4L
  set.seed(8)
  pooled <- as.data.frame(r3step(fit, data, "z", draws = draws, vcov_type = "observed"))
  classes <- .pc_draws(fit, draws, 8)
  # The last class is the reference: the logit of class 1 against class 2.
  fits <- lapply(classes, function(class) {
    summary(stats::glm(I(class == 1L) ~ z, family = stats::binomial(),
                       data = data))$coefficients
  })
  estimates <- vapply(fits, function(table) table[, "Estimate"], numeric(2))
  variances <- vapply(fits, function(table) table[, "Std. Error"]^2, numeric(2))
  total <- rowMeans(variances) + (1 + 1 / draws) * apply(estimates, 1L, stats::var)
  expect_identical(pooled$term, c("(Intercept)", "z"))
  expect_equal(pooled$estimate, unname(rowMeans(estimates)), tolerance = 1e-5)
  expect_equal(pooled$standard_error, unname(sqrt(total)), tolerance = 1e-4)
  expect_true(all(c("df", "within", "between", "fmi") %in% names(pooled)))
  # Without `draws` the table is the corrected regression, as before.
  expect_identical(r3step(fit, data, "z"), r3step(fit, data, "z", draws = NULL))
  expect_false("df" %in% names(r3step(fit, data, "z")))
  expect_error(r3step(fit, data, "z", draws = 1), class = "latents_bad_argument")
  expect_error(r3step(fit, data, "z", draws = 5, dif = "z"),
               class = "latents_unsupported_three_step")
})

test_that("pseudo-class arguments fail by class", {
  data <- .pc_data()
  fit <- .pc_fit(data)
  expect_error(three_step(fit, data, "y", method = "pseudo_class", draws = 1),
               class = "latents_bad_argument")
  expect_error(three_step(fit, data, "y", method = "pseudo_class", draws = 2.5),
               class = "latents_bad_argument")
  expect_error(three_step(fit, data, "y", draws = 10), class = "latents_bad_argument")
  # The overall test is pooled for a numeric outcome's means only
  # (test-step-three-auxiliary.R).
  expect_error(three_step(fit, data, "passed", method = "pseudo_class",
                          contrast = "overall"),
               class = "latents_unsupported_three_step")
  expect_error(three_step(fit, data, "y", method = "pseudo_class", covariates = "z",
                          contrast = "overall"),
               class = "latents_unsupported_three_step")
  expect_error(three_step(fit, data, "y", method = "pseudo_class",
                          step_one = "estimated"),
               class = "latents_unsupported_three_step")
})

# --- impute_from() ---------------------------------------------------------

.imp_class_data <- function(seed = 7L, n = 400L) {
  set.seed(seed)
  truth <- 1L + as.integer(stats::runif(n) > 0.45)
  item <- function(high) {
    factor(ifelse(stats::runif(n) < ifelse(truth == 2L, high, 1 - high), "yes", "no"),
           levels = c("no", "yes"))
  }
  data <- data.frame(u1 = item(0.85), u2 = item(0.9), u3 = item(0.9), u4 = item(0.85),
                     u5 = item(0.9), extra = stats::rnorm(n))
  data$u1[seq_len(120L)] <- NA
  data
}

.imp_class_fit <- function(data) {
  quietly(lca(data, paste0("u", seq_len(5L)), n_classes = 2, missing = "fiml",
              n_starts = 4, seed = 1))
}

.imp_profile_data <- function(seed = 8L, n = 300L) {
  set.seed(seed)
  truth <- 1L + as.integer(stats::runif(n) > 0.5)
  data <- data.frame(a = stats::rnorm(n, ifelse(truth == 2L, 2, -2)),
                     b = stats::rnorm(n, ifelse(truth == 2L, 2, -2)),
                     c = stats::rnorm(n, ifelse(truth == 2L, 2, -2)),
                     extra = replace(stats::rnorm(n), 3L, NA))
  data$a[seq_len(90L)] <- NA
  data$b[seq(60L, 110L)] <- NA
  data
}

.imp_profile_fit <- function(data) {
  quietly(lpa(data, c("a", "b", "c"), n_profiles = 2, missing = "fiml",
              n_starts = 4, seed = 1))
}

test_that("imputation leaves observed cells alone and fills every indicator", {
  data <- .imp_profile_data()
  fit <- .imp_profile_fit(data)
  completed <- quietly(impute_from(fit, m = 3, seed = 1))
  expect_s3_class(completed, "latents_imputations")
  expect_length(completed, 3L)
  vars <- c("a", "b", "c")
  observed <- !is.na(data[vars])
  invisible(lapply(completed, function(set) {
    expect_identical(names(set), names(data))
    expect_identical(dim(set), dim(data))
    expect_false(anyNA(set[vars]))
    expect_identical(as.matrix(set[vars])[observed], as.matrix(data[vars])[observed])
    # A column that is not an indicator keeps its values and its NA.
    expect_identical(set$extra, data$extra)
  }))
  # The bootstrap draws differ between the data sets.
  expect_false(identical(completed[[1L]]$a, completed[[2L]]$a))
  stacked <- as.data.frame(completed)
  expect_identical(nrow(stacked), 3L * nrow(data))
  expect_identical(names(stacked), c("imputation", names(data)))
  imputed <- as.data.frame(completed, what = "imputed")
  expect_identical(imputed$n_missing, unname(colSums(!observed)))
  expect_output(print(completed), "3 completed data sets")
})

test_that("categorical imputations keep the type and the class-conditional frequencies", {
  data <- .imp_class_data()
  fit <- .imp_class_fit(data)
  m <- 200L
  completed <- impute_from(fit, m = m, parameters = "estimates", seed = 11)
  vars <- paste0("u", seq_len(5L))
  absent <- is.na(data$u1)
  expect_true(all(vapply(completed, function(set) {
    is.factor(set$u1) && identical(levels(set$u1), levels(data$u1)) &&
      !anyNA(set$u1) && identical(set[!absent, vars], data[!absent, vars]) &&
      identical(set[c("u2", "u3", "u4", "u5", "extra")],
                data[c("u2", "u3", "u4", "u5", "extra")])
  }, logical(1))))
  # By hand: P(k | observed items) from the class sizes and the response
  # probabilities, then the probability of "yes" for the missing item.
  sizes <- as.vector(fit$profile_probabilities)
  # A block's columns follow the fit's record of the indicator's values.
  column <- function(name, value) {
    match(as.character(value), as.character(fit$categorical_values[[name]]))
  }
  likelihood <- vapply(seq_len(2L), function(k) {
    Reduce(`*`, lapply(vars[-1L], function(name) {
      unname(as.matrix(fit$response_probabilities[[name]]))[
        k, column(name, data[[name]][absent])]
    })) * sizes[k]
  }, numeric(sum(absent)))
  posterior <- likelihood / rowSums(likelihood)
  yes <- unname(as.matrix(fit$response_probabilities[["u1"]]))[, column("u1", "yes")]
  expected <- mean(posterior %*% yes)
  drawn <- mean(vapply(completed, function(set) mean(set$u1[absent] == "yes"),
                       numeric(1)))
  cells <- sum(absent) * m
  expect_lt(abs(drawn - expected), 4 * sqrt(expected * (1 - expected) / cells))
  # Within the units whose observed items point to one class, the imputed
  # frequency is that class's probability.
  sure <- posterior[, which.max(yes)] > 0.99
  expect_gt(sum(sure), 10L)
  drawn_sure <- mean(vapply(completed, function(set) {
    mean(set$u1[absent][sure] == "yes")
  }, numeric(1)))
  expected_sure <- mean(posterior[sure, , drop = FALSE] %*% yes)
  expect_lt(abs(drawn_sure - expected_sure),
            4 * sqrt(expected_sure * (1 - expected_sure) / (sum(sure) * m)))
})

test_that("continuous imputations have the class-conditional mean", {
  data <- .imp_profile_data()
  fit <- .imp_profile_fit(data)
  m <- 100L
  completed <- impute_from(fit, m = m, parameters = "estimates", seed = 12)
  # Rows with `a` missing and `b`, `c` observed.
  rows <- which(is.na(data$a) & !is.na(data$b))
  sizes <- as.vector(fit$profile_probabilities)
  at <- function(name) match(name, .multilpa_continuous_names(fit))
  density <- vapply(seq_len(2L), function(k) {
    sizes[k] *
      stats::dnorm(data$b[rows], fit$means[k, at("b")], sqrt(fit$variances[k, at("b")])) *
      stats::dnorm(data$c[rows], fit$means[k, at("c")], sqrt(fit$variances[k, at("c")]))
  }, numeric(length(rows)))
  posterior <- density / rowSums(density)
  expected <- mean(posterior %*% fit$means[, at("a")])
  values <- vapply(completed, function(set) set$a[rows], numeric(length(rows)))
  expect_lt(abs(mean(values) - expected), 4 * stats::sd(values) / sqrt(length(values)))
})

test_that("imputations are reproducible from the seed and leave the stream alone", {
  data <- .imp_profile_data()
  fit <- .imp_profile_fit(data)
  set.seed(99)
  before <- .Random.seed
  first <- quietly(impute_from(fit, m = 2, seed = 4))
  expect_identical(.Random.seed, before)
  expect_identical(first, quietly(impute_from(fit, m = 2, seed = 4)))
  expect_false(identical(first, quietly(impute_from(fit, m = 2, seed = 5))))
})

test_that("pool_imputations() takes the completed data sets", {
  data <- .imp_profile_data()
  fit <- .imp_profile_fit(data)
  completed <- quietly(impute_from(fit, m = 2, seed = 1))
  expect_equal(.multilpa_completed_data(completed), unclass(completed),
               ignore_attr = TRUE)
  pooled <- quietly(pool_imputations(completed, c("a", "b", "c"), id = NULL,
                                     n_profiles = 2, n_starts = 2, seed = 1))
  expect_s3_class(pooled, "latents_pooled")
  expect_true(all(as.data.frame(pooled)$between >= 0))
})

test_that("impute_from() fails by class", {
  data <- .imp_profile_data()
  fit <- .imp_profile_fit(data)
  expect_error(impute_from(data), class = "latents_not_a_fit")
  expect_error(impute_from(fit, m = 1), class = "latents_bad_argument")
  expect_error(impute_from(fit, seed = 1.5), class = "latents_bad_argument")
  complete <- stats::na.omit(data[c("a", "b", "c")])
  expect_error(impute_from(quietly(lpa(complete, c("a", "b", "c"), n_profiles = 2,
                                       n_starts = 2, seed = 1))),
               class = "latents_unsupported_imputation")
  expect_error(impute_from(quietly(lpa(complete, c("a", "b", "c"), n_profiles = 2,
                                       missing = "fiml", n_starts = 2, seed = 1))),
               class = "latents_nothing_to_impute")
})
