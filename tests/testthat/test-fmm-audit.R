# The robustness audit of fmm() and enumerate_fmm() (2026-12-23): arguments
# left out, the verbs the three classes of fit that are not `multilpa` lacked
# (predict(), confint(), parameter_inference(), compare_models()), the name of
# the covariance argument of vcov(), and the last line of print().

audit_continuous <- function(n = 240L, seed = 11L) {
  withr::with_seed(seed, {
    profile <- sample.int(2L, n, replace = TRUE, prob = c(0.45, 0.55))
    score <- stats::rnorm(n)
    centres <- rbind(rep(0, 6L), c(1.6, 1.2, 1.4, 0.8, 1.0, 1.2))
    values <- centres[profile, ] + outer(score, c(0.9, 0.8, 0.7, 0.6, 0.8, 0.5)) +
      matrix(stats::rnorm(n * 6L, sd = 0.6), n, 6L)
    frame <- stats::setNames(as.data.frame(values), paste0("y", 1:6))
    frame$x1 <- stats::rnorm(n) + 0.5 * (profile == 2L)
    frame
  })
}
audit_categorical <- function(n = 300L, seed = 5L) {
  withr::with_seed(seed, {
    profile <- stats::rbinom(n, 1L, 0.45)
    f <- stats::rnorm(n)
    binary <- vapply(1:6, \(j) stats::rbinom(n, 1L, stats::plogis(
      f + c(-1.5, -1, -1.2, 1.5, 1, 1.2)[j] * (2 * profile - 1))), numeric(n))
    stats::setNames(as.data.frame(binary), paste0("u", 1:6))
  })
}
audit_two_level <- function(n_clusters = 30L, size = 8L, seed = 3L) {
  withr::with_seed(seed, {
    cluster <- rep(seq_len(n_clusters), each = size)
    share <- stats::plogis(stats::rnorm(n_clusters, -0.4, 1.3))[cluster]
    profile <- stats::rbinom(length(cluster), 1, share)
    factor <- stats::rnorm(length(cluster))
    level <- stats::rnorm(n_clusters, sd = 0.6)[cluster]
    noise <- \() stats::rnorm(length(cluster), sd = 0.5)
    data.frame(school = paste0("s", cluster),
               y1 = 3 * profile + level + 0.6 * factor + noise(),
               y2 = 2.4 * profile + 0.8 * level + 0.5 * factor + noise(),
               y3 = 2.7 * profile + 0.9 * level + 0.7 * factor + noise())
  })
}
audit_y <- paste0("y", 1:6)
audit_u <- paste0("u", 1:6)
audit_d <- audit_continuous()
audit_c <- audit_categorical()
audit_t <- audit_two_level()
audit_fits <- quietly(list(
  continuous = fmm(audit_d, audit_y, n_starts = 2, seed = 1),
  structural = fmm(audit_d, audit_y, intercepts = "equal", profile_covariates = "x1",
                   n_starts = 3, seed = 1),
  categorical = fmm(audit_c, audit_u, categorical = audit_u, n_starts = 2, seed = 1),
  two_level = fmm(audit_t, c("y1", "y2", "y3"), intercepts = "equal", cluster = "school",
                  n_starts = 2, seed = 1)))
audit_own <- audit_fits[c("structural", "categorical", "two_level")]
audit_data <- list(structural = audit_d, categorical = audit_c, two_level = audit_t)

test_that("the fits of the audit are of the four classes of fmm()", {
  expect_s3_class(audit_fits$continuous, "multilpa")
  expect_s3_class(audit_fits$structural, "latents_fmm_structural")
  expect_s3_class(audit_fits$categorical, "latents_fmm_categorical")
  expect_s3_class(audit_fits$two_level, "latents_fmm_two_level")
})

test_that("fmm() and enumerate_fmm() without `data` or `vars` are refused by class", {
  expect_error(fmm(), class = "latents_bad_argument")
  expect_error(fmm(audit_d), class = "latents_bad_argument")
  expect_error(fmm(vars = audit_y), class = "latents_bad_argument")
  expect_error(enumerate_fmm(), class = "latents_bad_argument")
  expect_error(enumerate_fmm(audit_d), class = "latents_bad_argument")
  expect_error(fmm(audit_d), "needs `vars`")
  expect_error(enumerate_fmm(vars = audit_y), "needs `data`")
})

test_that("a `level` that is not one of the names is refused by class", {
  fit <- audit_fits$continuous
  expect_error(get_results(fit, "classification_errors", level = 0.9),
               class = "latents_bad_argument")
  expect_error(get_results(fit, "bch_weights", level = 0.9), class = "latents_bad_argument")
  table <- get_results(fit, "classification_errors", level = "individuals")
  expect_s3_class(table, "data.frame")
  expect_gt(nrow(table), 0L)
})

test_that("vcov() takes `vcov_type` on every class of fit, and `type` as before", {
  invisible(lapply(audit_own, function(fit) {
    expect_identical(vcov(fit, vcov_type = "robust"), vcov(fit, type = "robust"))
    expect_identical(vcov(fit, vcov_type = "observed"), vcov(fit))
    expect_false(isTRUE(all.equal(vcov(fit, vcov_type = "robust"), vcov(fit))))
    expect_error(vcov(fit, type = "robust", vcov_type = "robust"),
                 class = "latents_bad_argument")
    expect_error(vcov(fit, vcov_type = "bogus"), class = "latents_bad_argument")
    expect_error(vcov(fit, vcov_type = "bogus"), "vcov_type")
  }))
  expect_true(is.matrix(vcov(audit_fits$continuous, vcov_type = "robust")))
})

test_that("print() names the tables and get_results(x, \"all\"), with no `what =`", {
  invisible(lapply(audit_fits, function(fit) {
    printed <- paste(utils::capture.output(print(fit)), collapse = "\n")
    expect_false(grepl("what = ", printed, fixed = TRUE))
    expect_true(grepl("get_results(x, \"all\")", printed, fixed = TRUE))
    named <- regmatches(printed, gregexpr("get_results\\(x, \"[a-z_]+\"\\)", printed))[[1L]]
    tables <- setdiff(sub("get_results\\(x, \"([a-z_]+)\"\\)", "\\1", named), "all")
    expect_gt(length(tables), 0L)
    # Every table the print names is a table of the fit.
    invisible(lapply(tables, \(name) expect_s3_class(get_results(fit, name), "data.frame")))
  }))
})

test_that("predict() returns the same columns for every class of fit", {
  reference <- predict(audit_fits$continuous)
  posterior <- predict(audit_fits$continuous, type = "posterior")
  invisible(lapply(audit_own, function(fit) {
    classes <- predict(fit)
    expect_identical(names(classes), names(reference))
    expect_identical(names(classes), c("row", "profile", "posterior"))
    full <- predict(fit, type = "posterior")
    expect_identical(names(full), names(posterior))
    probabilities <- as.matrix(full[paste0("probability_profile_", 1:2)])
    expect_equal(unname(probabilities), unname(fit$posteriors), tolerance = 1e-12)
    expect_equal(rowSums(probabilities), rep(1, nrow(full)), tolerance = 1e-10)
    expect_identical(full$profile, max.col(probabilities, ties.method = "first"))
    expect_equal(full$posterior, apply(probabilities, 1L, max), tolerance = 1e-12)
    expect_identical(full[1:3], classes)
  }))
  expect_identical(predict(audit_fits$two_level)$row, audit_fits$two_level$used)
})

test_that("predict(newdata =) classifies the fitted rows as the fit did", {
  structural <- audit_fits$structural
  expect_equal(predict(structural, newdata = audit_d, type = "posterior"),
               predict(structural, type = "posterior"), tolerance = 1e-8)
  categorical <- audit_fits$categorical
  expect_equal(predict(categorical, newdata = audit_c, type = "posterior"),
               predict(categorical, type = "posterior"), tolerance = 1e-6)
  # Rows in another order, and one row, are classified one at a time.
  rows <- c(17L, 3L, 120L)
  expect_equal(predict(structural, newdata = audit_d[rows, ])$posterior,
               predict(structural)$posterior[rows], tolerance = 1e-8)
  expect_equal(predict(categorical, newdata = audit_c[rows[1L], ])$profile,
               predict(categorical)$profile[rows[1L]])
  # The categories of the fit, whatever the type of the new column.
  as_text <- as.data.frame(lapply(audit_c, as.character))
  expect_equal(predict(categorical, newdata = as_text)$profile, predict(categorical)$profile)
})

test_that("predict() refuses what it cannot classify, by class", {
  structural <- audit_fits$structural
  categorical <- audit_fits$categorical
  expect_error(predict(structural, type = "bogus"), class = "latents_bad_argument")
  expect_error(predict(categorical, type = "density"), class = "latents_bad_argument")
  expect_error(predict(structural, newdata = as.matrix(audit_d)), class = "latents_bad_data")
  expect_error(predict(structural, newdata = audit_d[audit_y]), class = "latents_bad_data")
  expect_error(predict(structural, newdata = audit_d[0L, ]), class = "latents_bad_data")
  expect_error(predict(categorical, newdata = audit_c[-1L]), class = "latents_bad_data")
  holed <- audit_d
  holed$y1[2L] <- NA
  expect_error(predict(structural, newdata = holed), class = "latents_bad_data")
  holed <- audit_d
  holed$x1[2L] <- NA
  expect_error(predict(structural, newdata = holed), class = "latents_bad_data")
  text <- audit_d
  text$y2 <- as.character(text$y2)
  expect_error(predict(structural, newdata = text), class = "latents_bad_data")
  unseen <- audit_c
  unseen$u1[3L] <- 7
  expect_error(predict(categorical, newdata = unseen), class = "latents_bad_data")
  expect_error(predict(categorical, newdata = unseen), "did not see")
  expect_error(predict(audit_fits$two_level, newdata = audit_t),
               class = "latents_unsupported_prediction")
  expect_warning(predict(structural, bogus = 1), class = "latents_unused_argument")
})

test_that("confint() gives Wald bounds of coef() and refuses a bad `level` or `parm`", {
  invisible(lapply(audit_own, function(fit) {
    bounds <- confint(fit)
    estimates <- coef(fit)
    expect_identical(dim(bounds), c(length(estimates), 2L))
    expect_identical(rownames(bounds), names(estimates))
    expect_identical(colnames(bounds), c("2.5 %", "97.5 %"))
    error <- sqrt(diag(vcov(fit)))
    known <- is.finite(error) & error > 0
    expect_true(any(known))
    expect_equal(unname(bounds[known, 1L]),
                 unname(estimates - stats::qnorm(0.975) * error)[known], tolerance = 1e-12)
    expect_equal(unname(bounds[known, 2L]),
                 unname(estimates + stats::qnorm(0.975) * error)[known], tolerance = 1e-12)
    narrow <- confint(fit, level = 0.5)
    expect_true(all((narrow[, 2L] - narrow[, 1L])[known] < (bounds[, 2L] - bounds[, 1L])[known]))
    expect_identical(colnames(narrow), c("25 %", "75 %"))
    expect_identical(confint(fit, parm = names(estimates)[2:1]), bounds[2:1, , drop = FALSE])
    expect_identical(confint(fit, parm = 1L), bounds[1L, , drop = FALSE])
    robust <- confint(fit, vcov_type = "robust")
    expect_false(isTRUE(all.equal(robust, bounds)))
    expect_error(confint(fit, level = 1.5), class = "latents_bad_argument")
    expect_error(confint(fit, level = "a"), class = "latents_bad_argument")
    expect_error(confint(fit, parm = "bogus"), class = "latents_bad_argument")
    expect_error(confint(fit, parm = 1e6), class = "latents_bad_argument")
    expect_error(confint(fit, vcov_type = "bogus"), class = "latents_bad_argument")
  }))
})

test_that("parameter_inference() is the coefficient table, and refuses resampling", {
  invisible(lapply(audit_own, function(fit) {
    table <- parameter_inference(fit)
    expect_s3_class(table, "data.frame")
    expect_equal(table, get_results(fit, "coefficients"), ignore_attr = TRUE)
    expect_equal(parameter_inference(fit, level = 0.8, vcov_type = "robust"),
                 get_results(fit, "coefficients", level = 0.8, vcov_type = "robust"),
                 ignore_attr = TRUE)
    expect_error(parameter_inference(fit, method = "bootstrap"),
                 class = "latents_unsupported_inference")
    expect_error(parameter_inference(fit, method = "jackknife"),
                 class = "latents_unsupported_inference")
    expect_error(parameter_inference(fit, method = "bogus"), class = "latents_bad_argument")
    expect_error(parameter_inference(fit, level = 2), class = "latents_bad_argument")
    expect_error(parameter_inference(fit, vcov_type = "opg"), class = "latents_bad_argument")
    expect_warning(parameter_inference(fit, iter = 10L), class = "latents_unused_argument")
    # `step` and `adjust` are arguments of the method, at the generic's
    # positions, and are reported like the others this table does not use.
    expect_warning(parameter_inference(fit, step = 1e-3), regexp = "`step`",
                   class = "latents_unused_argument")
    expect_warning(parameter_inference(fit, adjust = "holm"), regexp = "`adjust`",
                   class = "latents_unused_argument")
    expect_warning(parameter_inference(fit, iter = 10L, adjust = "holm", step = 1e-3),
                   regexp = "`step`, `adjust`, `iter`", class = "latents_unused_argument")
    expect_equal(suppressWarnings(parameter_inference(fit, step = 1e-3, adjust = "holm")),
                 table)
  }))
})

test_that("compare_models() compares fits of one class on their criteria", {
  wider <- quietly(list(
    structural = fmm(audit_d, audit_y, intercepts = "equal", variance_model = "varying",
                     profile_covariates = "x1", n_starts = 3, seed = 1),
    categorical = fmm(audit_c, audit_u, categorical = audit_u, n_profiles = 1, n_starts = 2,
                      seed = 1)))
  invisible(lapply(names(wider), function(name) {
    table <- compare_models(first = audit_fits[[name]], second = wider[[name]])
    expect_s3_class(table, "latents_comparison")
    expect_identical(table$model, c("first", "second"))
    expect_equal(table$bic, c(audit_fits[[name]]$bic, wider[[name]]$bic))
    expect_equal(table$log_likelihood,
                 c(audit_fits[[name]]$log_likelihood, wider[[name]]$log_likelihood))
    expect_equal(min(table$delta_bic), 0)
    expect_equal(sum(table$bic_weight), 1)
    expect_error(compare_models(first = audit_fits[[name]], second = wider[[name]],
                                test = "lrt"), class = "latents_bad_argument")
  }))
  other <- quietly(fmm(audit_d[-1L, ], audit_y, intercepts = "equal",
                       profile_covariates = "x1", n_starts = 3, seed = 1))
  expect_error(compare_models(audit_fits$structural, other),
               class = "latents_incomparable_models")
  expect_error(compare_models(audit_fits$structural, audit_fits$categorical),
               class = "latents_bad_argument")
})

test_that("the printed summary names a factor mixture as print() does", {
  header <- function(object) utils::capture.output(print(object))[[1L]]
  fit <- audit_fits$continuous
  expect_identical(header(summary(fit)), header(fit))
  expect_match(header(summary(fit)), "^Mixture of factor analysers: 2 profiles, 1 factor$")
  clark <- quietly(fmm(audit_d, audit_y, intercepts = "equal", factor_variances = "varying",
                       n_starts = 2, seed = 1))
  expect_identical(header(summary(clark)), header(clark))
  expect_match(header(summary(clark)), "^Factor mixture model FMM-2 ")
  plain <- quietly(lpa(audit_d, audit_y, n_profiles = 2, n_starts = 2, seed = 1))
  expect_match(header(summary(plain)), "^Latent profile analysis: 2 profiles$")
})

test_that("a factor mixture with more parameters than observations says so", {
  caught <- character()
  record <- function(expression) withCallingHandlers(expression, warning = function(w) {
    caught <<- c(caught, class(w)[[1L]])
    invokeRestart("muffleWarning")
  })
  few <- record(fmm(audit_d[1:8, ], audit_y, n_starts = 2, seed = 1))
  expect_true("latents_few_observations" %in% caught)
  expect_gt(few$n_parameters, 8L)
  expect_warning(quietly(fmm(audit_d[1:8, ], audit_y, n_starts = 2, seed = 1)),
                 "25 free parameters and the data 8 observations",
                 class = "latents_few_observations")
  # The estimates are those of the fit without the warning.
  expect_s3_class(few, "multilpa")
  caught <- character()
  enough <- record(fmm(audit_d, audit_y, n_starts = 2, seed = 1))
  expect_false("latents_few_observations" %in% caught)
  expect_identical(enough$log_likelihood, audit_fits$continuous$log_likelihood)
  caught <- character()
  # With a covariate of the profiles the fit is returned with the warning; an
  # error is no warning.
  covariates <- record(fmm(audit_d[1:12, ], audit_y, intercepts = "equal",
                           profile_covariates = "x1", n_starts = 3, seed = 1))
  expect_s3_class(covariates, "latents_fmm_structural")
  expect_true("latents_few_observations" %in% caught)
  expect_gt(covariates$n_parameters, 12L)
})

test_that("the printed summary of every class of fit has no `what =` wording", {
  invisible(lapply(audit_fits, function(fit) {
    printed <- paste(utils::capture.output(print(summary(fit))), collapse = "\n")
    expect_false(grepl("what = ", printed, fixed = TRUE))
    expect_true(grepl("get_results(x, \"all\")", printed, fixed = TRUE))
  }))
  plain <- quietly(lpa(audit_d, audit_y, n_profiles = 2, n_starts = 2, seed = 1))
  expect_false(grepl("what = ", paste(utils::capture.output(print(plain)), collapse = "\n"),
                     fixed = TRUE))
})

test_that("a data.table is read as a data frame by the model with covariates", {
  skip_if_not_installed("data.table")
  table <- data.table::as.data.table(audit_d)
  fit <- quietly(fmm(table, audit_y, intercepts = "equal", profile_covariates = "x1",
                     n_starts = 3, seed = 1))
  expect_s3_class(fit, "latents_fmm_structural")
  expect_equal(fit$log_likelihood, audit_fits$structural$log_likelihood)
  expect_equal(coef(fit), coef(audit_fits$structural))
})

test_that("a two-level model refuses a cluster column that is not a vector", {
  listed <- audit_t
  listed$school <- as.list(listed$school)
  expect_error(fmm(listed, c("y1", "y2", "y3"), intercepts = "equal", cluster = "school",
                   n_starts = 2, seed = 1), class = "latents_bad_data")
  expect_error(fmm(listed, c("y1", "y2", "y3"), intercepts = "equal", cluster = "school",
                   n_starts = 2, seed = 1), "must be a vector")
})

test_that("binary indicators held as factors are fitted in a two-level model", {
  binary <- withr::with_seed(3, {
    cluster <- rep(seq_len(30L), each = 8L)
    kind <- stats::rbinom(30L, 1, 0.5)[cluster]
    f <- stats::rnorm(length(cluster))
    answer <- \(x) stats::rbinom(length(cluster), 1, stats::plogis(x))
    data.frame(school = cluster, u1 = answer(f + 2 * kind - 1), u2 = answer(f + 2 * kind - 1),
               u3 = answer(f - 2 * kind + 1), u4 = answer(f + 2 * kind - 1))
  })
  items <- paste0("u", 1:4)
  # One start stops short of a maximum, a little higher, and the fit says so.
  expected <- c(.multilpa_expected_warnings, "latents_no_converge")
  numbers <- quietly(fmm(binary, items, categorical = items, cluster = "school",
                         n_group_classes = 2, n_starts = 2, seed = 1), expected)
  as_factor <- binary
  as_factor[items] <- lapply(binary[items], \(x) factor(x, levels = 0:1, labels = c("no", "yes")))
  factors <- quietly(fmm(as_factor, items, categorical = items, cluster = "school",
                         n_group_classes = 2, n_starts = 2, seed = 1), expected)
  expect_s3_class(factors, "latents_fmm_two_level")
  expect_equal(factors$log_likelihood, numbers$log_likelihood)
  expect_identical(unname(factors$response), rep("yes", 4L))
  expect_identical(unname(numbers$response), rep("1", 4L))
})

test_that("more profiles than distinct rows are refused by every engine", {
  expect_error(fmm(audit_t, c("y1", "y2", "y3"), n_profiles = 241, intercepts = "equal",
                   cluster = "school", n_starts = 2, seed = 1),
               class = "latents_unidentified")
  expect_error(fmm(audit_c, audit_u, n_profiles = 65, categorical = audit_u, n_starts = 2,
                   seed = 1), class = "latents_unidentified")
  counts <- withr::with_seed(1, data.frame(c1 = stats::rpois(60, 2), c2 = stats::rpois(60, 2),
                                           c3 = stats::rpois(60, 2)))
  expect_error(fmm(counts, names(counts), n_profiles = 61, count = names(counts),
                   n_starts = 2, seed = 1), class = "latents_unidentified")
  expect_error(fmm(audit_d, audit_y, n_profiles = 241, n_starts = 2, seed = 1),
               class = "latents_unidentified")
})
