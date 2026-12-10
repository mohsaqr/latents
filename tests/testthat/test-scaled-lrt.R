# compare_models(test = "scaled_lrt"): the Satorra-Bentler (2001) scaled
# difference test built from each fit's MLR scaling correction. Mplus and
# lavaan references are in equivalence/test-mplus-scaled-lrt.R.

# More than 0.9 s under CRAN's settings: skipped there to keep the check within
# its time limit; it runs in CI and locally.
skip_on_cran()

scaled_lrt_fits <- function(data = faithful, indicators = c("eruptions", "waiting"), ...) {
  list(EEI = lpa(data, indicators, 2, model = "EEI", n_starts = 4, seed = 1, ...),
       VVI = lpa(data, indicators, 2, model = "VVI", n_starts = 4, seed = 1, ...))
}

test_that("the scaled statistic is the plain one divided by the difference scaling", {
  fits <- scaled_lrt_fits()
  scaled <- as.data.frame(compare_models(EEI = fits$EEI, VVI = fits$VVI, test = "scaled_lrt"))
  plain <- as.data.frame(compare_models(EEI = fits$EEI, VVI = fits$VVI, test = "lrt"))
  corrections <- vapply(fits, function(fit) {
    attr(parameter_inference(fit, vcov_type = "robust"), "scaling_correction")
  }, numeric(1))
  p <- c(fits$EEI$n_parameters, fits$VVI$n_parameters)
  difference <- (p[1] * corrections[1] - p[2] * corrections[2]) / (p[1] - p[2])
  expect_equal(scaled$scaling_correction, unname(corrections), tolerance = 1e-12)
  expect_equal(scaled$lr_scaling, c(NA, unname(difference)), tolerance = 1e-12)
  expect_equal(scaled$lr_statistic[2], plain$lr_statistic[2] / unname(difference), tolerance = 1e-12)
  expect_identical(scaled$lr_df, plain$lr_df)
  expect_equal(scaled$lr_p_value[2],
               stats::pchisq(scaled$lr_statistic[2], scaled$lr_df[2], lower.tail = FALSE),
               tolerance = 1e-12)
  expect_false("scaling_correction" %in% names(plain))
})

test_that("the scaled test does not change when the indicators are rescaled", {
  rescaled <- transform(faithful, eruptions = 10 * eruptions, waiting = waiting / 60)
  original <- as.data.frame(do.call(compare_models, c(scaled_lrt_fits(), test = "scaled_lrt")))
  changed <- as.data.frame(do.call(compare_models,
                                   c(scaled_lrt_fits(rescaled), test = "scaled_lrt")))
  expect_equal(changed$scaling_correction, original$scaling_correction, tolerance = 1e-6)
  expect_equal(changed$lr_statistic, original$lr_statistic, tolerance = 1e-6)
})

test_that("a clustered fit keeps the single-level likelihood and scales for its clusters", {
  data <- course_engagement
  indicators <- c("browse", "lectures")
  single <- scaled_lrt_fits(data, indicators)
  clustered <- lapply(c(EEI = "EEI", VVI = "VVI"), function(model) {
    multilpa(data, indicators, "student", 2, 1, model = model, n_starts = 4, seed = 1)
  })
  expect_equal(clustered$EEI$log_likelihood, single$EEI$log_likelihood, tolerance = 1e-8)
  expect_equal(clustered$VVI$log_likelihood, single$VVI$log_likelihood, tolerance = 1e-8)
  rows <- as.data.frame(do.call(compare_models, c(single, test = "scaled_lrt")))
  groups <- as.data.frame(do.call(compare_models, c(clustered, test = "scaled_lrt")))
  # Rows of one student are correlated, which the clustered correction sees.
  expect_gt(abs(groups$scaling_correction[1] - rows$scaling_correction[1]), 0.05)
  expect_equal(groups$lr_statistic[2] * groups$lr_scaling[2],
               rows$lr_statistic[2] * rows$lr_scaling[2], tolerance = 1e-6)
})

test_that("only clustered single-level fits carry G / (G - 1) in the correction, as Mplus prints it", {
  # Mplus 9.1.1: TYPE = COMPLEX MIXTURE prints the correction with the factor,
  # single-level and TWOLEVEL MIXTURE without it (equivalence/mplus-fixtures,
  # equivalence/mplus/robust). The trace is recomputed from the fit's own
  # information and group scores.
  data <- course_engagement
  indicators <- c("browse", "lectures")
  trace_of <- function(fit) {
    inference <- parameter_inference(fit, vcov_type = "robust")
    information <- attr(inference, "hessian")
    scores <- attr(inference, "group_scores")
    c(reported = attr(inference, "scaling_correction"),
      trace = sum(diag(solve(information, crossprod(scores)))) / ncol(information),
      groups = nrow(scores))
  }
  single <- trace_of(lpa(data, indicators, 2, model = "EEI", n_starts = 4, seed = 1))
  clustered <- trace_of(multilpa(data, indicators, "student", 2, 1, model = "EEI",
                                 n_starts = 4, seed = 1))
  two_level <- trace_of(multilpa(data, indicators, "student", 2, 2, model = "EEI",
                                 n_starts = 4, seed = 1))
  expect_equal(single[["reported"]], single[["trace"]], tolerance = 1e-10)
  expect_equal(two_level[["reported"]], two_level[["trace"]], tolerance = 1e-10)
  groups <- clustered[["groups"]]
  expect_equal(clustered[["reported"]], clustered[["trace"]] * groups / (groups - 1),
               tolerance = 1e-10)
})

test_that("weighted fits are tested only with the scaled statistic", {
  weighted <- faithful
  weighted$wt <- rep(c(0.5, 1, 2), length.out = nrow(weighted))
  fits <- scaled_lrt_fits(weighted, weights = "wt")
  expect_error(compare_models(EEI = fits$EEI, VVI = fits$VVI, test = "lrt"),
               class = "latents_unsupported_weights")
  table <- as.data.frame(compare_models(EEI = fits$EEI, VVI = fits$VVI, test = "scaled_lrt"))
  expect_true(is.finite(table$lr_statistic[2]) && table$lr_statistic[2] >= 0)
})

test_that("fits without a scaling correction are refused by class", {
  data <- course_engagement
  covariate <- lapply(c("EEI", "VVI"), function(model) {
    multilpa(data, c("browse", "lectures"), "student", 2, 1, model = model,
             profile_covariates = "previous_grade", n_starts = 2, seed = 1)
  })
  expect_error(compare_models(a = covariate[[1]], b = covariate[[2]], test = "scaled_lrt"),
               class = "latents_unsupported_inference")
  expect_error(compare_models(scaled_lrt_fits()$EEI, test = "bad"),
               class = "latents_bad_argument")
})

test_that("a difference scaling that is not positive gives NA with a warning", {
  fits <- scaled_lrt_fits()
  local_mocked_bindings(parameter_inference = function(x, ...) {
    structure(list(), scaling_correction = if (x$n_parameters < 9) 10 else 1)
  })
  expect_warning(table <- as.data.frame(compare_models(EEI = fits$EEI, VVI = fits$VVI,
                                                       test = "scaled_lrt")),
                 class = "latents_negative_scaling")
  expect_true(is.na(table$lr_scaling[2]) && is.na(table$lr_statistic[2]) &&
                is.na(table$lr_p_value[2]))
})

test_that("multilca() with one group class keeps lca()'s likelihood", {
  items <- c("time_with_friends", "on_social_media", "tv_video_games", "sports")
  single <- lca(student_esm, items, 2, n_starts = 4, seed = 1)
  clustered <- multilca(student_esm, items, "student", 2, 1, n_starts = 4, seed = 1)
  expect_equal(clustered$log_likelihood, single$log_likelihood, tolerance = 1e-8)
})
