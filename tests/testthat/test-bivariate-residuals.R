.dependent_data <- function(seed = 4L, n_groups = 20L, per = 10L) {
  set.seed(seed)
  school <- rep(seq_len(n_groups), each = per)
  profile <- rep(rep(c(1L, 2L), length.out = n_groups), each = per)
  n <- length(school)
  # `a` and `b` share a term the profiles cannot explain; `c` does not.
  shared <- stats::rnorm(n)
  data.frame(school = school,
             a = stats::rnorm(n, ifelse(profile == 2L, 2, -2), 0.8) + shared,
             b = stats::rnorm(n, ifelse(profile == 2L, 2, -2), 0.8) + shared,
             c = stats::rnorm(n, ifelse(profile == 2L, 1, -1), 0.8))
}

test_that("a planted dependence is found and the innocent pairs are not", {
  data <- .dependent_data()
  fit <- multilpa(data, c("a", "b", "c"), "school", n_profiles = 2,
                  n_group_classes = 1, n_starts = 1, seed = 1)
  residuals <- get_results(fit, "residuals", data = data)
  worst <- head(residuals, 1L)

  # ordered worst first, and the worst pair is the one that shares a term
  expect_equal(worst$indicator_1, "a")
  expect_equal(worst$indicator_2, "b")
  expect_gt(worst$residual, 0.5)
  expect_lt(worst$p_value, 1e-6)
  innocent <- subset(residuals, !(indicator_1 == "a" & indicator_2 == "b"))
  expect_lt(max(abs(innocent$residual)), 0.25)
  expect_equal(abs(residuals$residual),
               sort(abs(residuals$residual), decreasing = TRUE))
})

test_that("estimating the association makes the residual vanish", {
  data <- .dependent_data()
  diagonal <- multilpa(data, c("a", "b", "c"), "school", n_profiles = 2,
                       n_group_classes = 1, n_starts = 1, seed = 1)
  full <- multilpa(data, c("a", "b", "c"), "school", n_profiles = 2,
                   n_group_classes = 1, n_starts = 1, seed = 1,
                   covariance_model = "full")

  flagged <- get_results(diagonal, "residuals", data = data)
  resolved <- get_results(full, "residuals", data = data)
  expect_gt(max(abs(flagged$residual)), 0.5)
  # The full model estimates what the diagonal one assumed away.
  expect_lt(max(abs(resolved$residual)), 1e-3)
  expect_true(all(resolved$p_value > 0.99))
  # and its expectation is the fitted correlation, not zero
  expect_true(all(flagged$expected == 0))
  expect_gt(max(abs(resolved$expected)), 0.5)
})

test_that("the table is tidy, complete and correctly weighted", {
  data <- .dependent_data()
  fit <- multilpa(data, c("a", "b", "c"), "school", n_profiles = 2,
                  n_group_classes = 1, n_starts = 1, seed = 1)
  residuals <- get_results(fit, "residuals", data = data)

  expect_named(residuals, c("profile", "indicator_1", "indicator_2", "kind",
                            "observed", "expected", "residual", "effective_n",
                            "statistic", "df", "p_value", "p_adjusted"))
  # three pairs for three indicators, assessed in each of two profiles
  expect_equal(nrow(residuals), 3L * 2L)
  expect_setequal(unique(residuals$profile), c("profile_1", "profile_2"))
  expect_true(all(residuals$kind == "gaussian"))
  # each profile's rows carry that profile's own effective size
  sizes <- unique(residuals[c("profile", "effective_n")])
  expect_equal(sizes$effective_n[order(sizes$profile)],
               unname(fit$effective_profile_counts))
  expect_equal(residuals$residual, residuals$observed - residuals$expected)
})

test_that("pooling gives one row per pair", {
  data <- .dependent_data()
  fit <- multilpa(data, c("a", "b", "c"), "school", n_profiles = 2,
                  n_group_classes = 1, n_starts = 1, seed = 1)
  pooled <- get_results(fit, "residuals", data = data, by = "overall")

  expect_equal(nrow(pooled), 3L)
  expect_true(all(pooled$profile == "overall"))
  expect_equal(unique(pooled$effective_n), nrow(data))
})

test_that("categorical pairs are assessed with a chi-square", {
  set.seed(6)
  n_groups <- 40L
  school <- rep(seq_len(n_groups), each = 12L)
  profile <- rep(rep(c(1L, 2L), length.out = n_groups), each = 12L)
  n <- length(school)
  # Five indicators, so a two-class model is not saturated: the table has 31
  # degrees of freedom against 11 free parameters. u1 and u2 additionally share
  # a coin the profiles cannot explain; u3 to u5 do not.
  chance <- function() stats::runif(n) < ifelse(profile == 2L, 0.8, 0.2)
  shared <- stats::runif(n) < 0.5
  data <- data.frame(
    school = school,
    u1 = as.integer(ifelse(shared, TRUE, chance())),
    u2 = as.integer(ifelse(shared, TRUE, chance())),
    u3 = as.integer(chance()), u4 = as.integer(chance()),
    u5 = as.integer(chance()))
  vars <- c("u1", "u2", "u3", "u4", "u5")
  fit <- multilpa(data, vars, "school", n_profiles = 2,
                  n_group_classes = 1, categorical = vars,
                  n_starts = 1, seed = 3)
  pooled <- get_results(fit, "residuals", data = data, by = "overall")

  expect_true(all(pooled$kind == "categorical"))
  expect_true(all(pooled$df == 1L))
  expect_equal(nrow(pooled), 10L)
  worst <- head(pooled, 1L)
  expect_setequal(c(worst$indicator_1, worst$indicator_2), c("u1", "u2"))
  expect_lt(worst$p_value, 0.01)
  # the pairs with no planted dependence are not flagged
  innocent <- subset(pooled, !(indicator_1 == "u1" & indicator_2 == "u2"))
  expect_gt(min(innocent$p_value), 0.01)
})

test_that("a covariate fit is assessed too", {
  data <- .dependent_data()
  data$x <- stats::rnorm(nrow(data))
  # The residuals read posteriors, not the logits, so they are defined whether
  # or not the membership regression converges. Whether this separated fixture
  # converges depends on the platform (it does on R-devel), so convergence is
  # not asserted here; separation itself is tested in test-bootstrap-inference.R.
  fit <- quietly(multilpa(data, c("a", "b", "c"), "school", n_profiles = 2,
                          n_group_classes = 2, profile_covariates = "x",
                          n_starts = 1, max_iter = 50, seed = 1))
  residuals <- get_results(fit, "residuals", data = data)

  expect_equal(nrow(residuals), 3L * 2L)
  expect_gt(max(abs(residuals$residual)), 0.4)
})

test_that("a broken contract is refused", {
  data <- .dependent_data()
  fit <- multilpa(data, c("a", "b", "c"), "school", n_profiles = 2,
                  n_group_classes = 1, n_starts = 1, seed = 1)

  expect_error(get_results(fit, "residuals", data = data[1:10, ]),
               "one row per observation")
  expect_error(get_results(fit, "residuals", data = subset(data, select = c(school, a))),
               "must contain the fitted indicators")
  expect_error(get_results("not a fit", "residuals", data = data),
               class = "latents_bad_argument")
})

test_that("a single indicator has no pair to assess", {
  data <- .dependent_data()
  fit <- multilpa(data, "a", "school", n_profiles = 2, n_group_classes = 1,
                  n_starts = 1, seed = 1)
  residuals <- get_results(fit, "residuals", data = data)

  expect_s3_class(residuals, "data.frame")
  expect_equal(nrow(residuals), 0L)
  expect_named(residuals, c("profile", "indicator_1", "indicator_2", "kind",
                            "observed", "expected", "residual", "effective_n",
                            "statistic", "df", "p_value", "p_adjusted"))
})

activity <- c("browse", "lectures", "forum_read", "forum_post", "attendance")

test_that("the residual table corrects for the number of pairs it tests", {
  skip_on_cran()
  activity <- activity
  fit <- multilpa(engagement_small, activity, "student", n_profiles = 2,
                  n_group_classes = 2, n_starts = 1, seed = 1)

  # `attendance` is generated from the click measures, so these indicators are
  # deliberately locally dependent and the table has real findings in it. Ten
  # pairs are tested at once, which is what `adjust` is for.
  unadjusted <- get_results(fit, "residuals", by = "overall", adjust = "none")
  expect_true("p_adjusted" %in% names(unadjusted))
  # `adjust = "none"` leaves the column equal to the raw p-value rather than
  # absent, so a caller reading `p_adjusted` always gets the stated correction.
  expect_equal(unadjusted$p_adjusted, unadjusted$p_value)

  # Benjamini-Hochberg unless told otherwise (review 2026-11-04).
  adjusted <- get_results(fit, "residuals", by = "overall")
  expect_equal(adjusted$p_value, unadjusted$p_value)
  expect_true(all(adjusted$p_adjusted >= adjusted$p_value))
  # Correction can only remove findings, never create them.
  expect_lte(sum(adjusted$p_adjusted < 0.05), sum(adjusted$p_value < 0.05))
  expect_gt(sum(adjusted$p_adjusted < 0.05), 0L)

  expect_error(get_results(fit, "residuals", adjust = "not_a_method"))
})

# ---- a Gaussian and a categorical indicator ------------------------------------
# Under by = "overall" such a pair has a score statistic: an effect of each
# category on the mean of the Gaussian indicator, the same in every profile,
# is left out of the model, and the statistic is sum_m g_m^2 / (-h_mm) with
# g_m and h_mm the first and second derivative of the log likelihood in the
# effect of category m at zero (Latent GOLD's bivariate residual times its
# df; kit equivalence/bivariate-residuals).

.mixed_pair_data <- function(n = 500L, seed = 11L, effect = 0) {
  set.seed(seed)
  class <- sample(1:2, n, replace = TRUE, prob = c(0.45, 0.55))
  u <- vapply(class, function(k) sample.int(3L, 1L, prob = if (k == 1L) c(0.6, 0.3, 0.1) else c(0.1, 0.3, 0.6)),
              integer(1))
  shared <- stats::rnorm(n)
  data.frame(a = stats::rnorm(n, c(-1.5, 1.5)[class]) + 0.5 * shared + effect * (u == 2L),
             b = stats::rnorm(n, c(1, -1)[class], c(1, 1.4)[class]) + 0.5 * shared,
             u = c("low", "mid", "high")[u],
             v = c("no", "yes")[1L + (stats::runif(n) < c(0.2, 0.7)[class])],
             stringsAsFactors = FALSE)
}

.mixed_pair_fit <- function(data, ...) {
  quietly(lpa(data, vars = c("a", "b", "u", "v"), n_profiles = 2L, categorical = c("u", "v"),
              n_starts = 4L, seed = 1L, tol = 1e-12, max_iter = 20000L, ...))
}

# The statistic from its definition: the log likelihood with an effect of
# each category of `item` on the mean of `outcome`, differentiated by numDeriv.
.mixed_pair_definition <- function(fit, data, outcome, item) {
  continuous <- c("a", "b")
  levels_of <- colnames(fit$response_probabilities[[item]])
  dummy <- outer(data[[item]], levels_of, `==`) * 1
  observed <- which(!is.na(data[[item]]) & !is.na(data[[outcome]]))
  log_likelihood <- function(effect) {
    shift <- matrix(0, nrow(data), length(continuous), dimnames = list(NULL, continuous))
    shift[observed, outcome] <- drop(dummy[observed, , drop = FALSE] %*% effect)
    total <- vapply(seq_len(fit$n_profiles), function(k) {
      sigma <- if (identical(fit$covariance_model, "full")) {
        matrix(fit$covariances[continuous, continuous, k], 2L, 2L)
      } else diag(fit$variances[k, continuous], 2L)
      vapply(seq_len(nrow(data)), function(i) {
        seen <- which(!is.na(unlist(data[i, continuous])))
        gaussian <- if (length(seen) == 0L) 0 else {
          residual <- unlist(data[i, continuous[seen]]) - fit$means[k, continuous[seen]] -
            shift[i, seen]
          part <- sigma[seen, seen, drop = FALSE]
          -0.5 * (length(seen) * log(2 * pi) + log(det(part)) +
                    drop(residual %*% solve(part) %*% residual))
        }
        discrete <- sum(vapply(c("u", "v"), function(name) {
          if (is.na(data[[name]][[i]])) 0 else
            log(fit$response_probabilities[[name]][k, data[[name]][[i]]])
        }, numeric(1)))
        log(fit$profile_probabilities[[k]]) + gaussian + discrete
      }, numeric(1))
    }, numeric(nrow(data)))
    sum(log(rowSums(exp(total))))
  }
  kept <- colSums(dummy[observed, , drop = FALSE]) > 0
  # Steps of 0.05 and less: numDeriv's default at zero, 1e-4, leaves a
  # second difference of a log likelihood of hundreds five digits.
  steps <- list(eps = 0.05)
  gradient <- numDeriv::grad(log_likelihood, numeric(length(levels_of)), method.args = steps)[kept]
  curvature <- diag(numDeriv::hessian(log_likelihood, numeric(length(levels_of)),
                                      method.args = steps))[kept]
  c(statistic = sum(gradient^2 / -curvature), df = sum(kept) - 1)
}

test_that("a Gaussian and a categorical indicator have the score statistic of the definition", {
  skip_if_not_installed("numDeriv")
  data <- .mixed_pair_data(n = 200L)
  invisible(lapply(c("diagonal", "full"), function(covariance) {
    fit <- .mixed_pair_fit(data, variance_model = "varying", covariance_model = covariance)
    table <- get_results(fit, "residuals", by = "overall", adjust = "none")
    mixed <- table[table$kind == "mixed", ]
    expect_identical(nrow(mixed), 4L)
    invisible(lapply(seq_len(nrow(mixed)), function(row) {
      reference <- .mixed_pair_definition(fit, data, mixed$indicator_1[[row]], mixed$indicator_2[[row]])
      expect_equal(mixed$statistic[[row]], reference[["statistic"]], tolerance = 1e-6,
                   info = paste(covariance, mixed$indicator_1[[row]], mixed$indicator_2[[row]]))
      expect_identical(mixed$df[[row]], as.integer(reference[["df"]]))
    }))
    # Categories less one; no reference distribution, so no p-value.
    expect_identical(mixed$df[match(c("u", "v"), mixed$indicator_2)], c(2L, 1L))
    expect_true(all(is.na(mixed$p_value)) && all(is.na(mixed$p_adjusted)))
    expect_true(all(mixed$statistic >= 0))
  }))
})

test_that("the statistic of a mixed pair leaves every other number of the table as it was", {
  data <- .mixed_pair_data()
  fit <- .mixed_pair_fit(data)
  with_statistic <- get_results(fit, "residuals", by = "overall")
  local_mocked_bindings(.multilpa_mean_scores = function(...) NULL)
  without <- get_results(fit, "residuals", by = "overall")
  mixed <- with_statistic$kind == "mixed"
  expect_true(all(is.na(without$statistic[mixed])) && all(is.na(without$df[mixed])))
  expect_true(all(is.finite(with_statistic$statistic[mixed])))
  expect_identical(with_statistic[!mixed, ], without[!mixed, ])
  unchanged <- setdiff(names(without), c("statistic", "df"))
  expect_identical(with_statistic[unchanged], without[unchanged])
})

test_that("the statistic of a mixed pair is given for the whole model only, and finds a planted effect", {
  plain <- .mixed_pair_fit(.mixed_pair_data())
  by_profile <- get_results(plain, "residuals")
  expect_true(all(is.na(by_profile$statistic[by_profile$kind == "mixed"])))
  expect_true(all(is.na(by_profile$df[by_profile$kind == "mixed"])))
  # The middle category of `u` moves the mean of `a` by 1.2 in both classes.
  planted <- .mixed_pair_data(effect = 1.2)
  table <- get_results(.mixed_pair_fit(planted), "residuals", by = "overall")
  of <- function(first, second) {
    table$statistic[table$indicator_1 == first & table$indicator_2 == second]
  }
  expect_gt(of("a", "u"), 20)
  expect_lt(of("b", "v"), 8)
  # Missing values: a unit enters a pair when it has both indicators.
  holes <- .mixed_pair_data()
  holes$a[c(3L, 40L, 77L)] <- NA
  holes$u[c(5L, 40L, 120L)] <- NA
  fit <- .mixed_pair_fit(holes, missing = "fiml")
  with_holes <- get_results(fit, "residuals", by = "overall")
  expect_true(all(is.finite(with_holes$statistic[with_holes$kind == "mixed"])))
  skip_if_not_installed("numDeriv")
  reference <- .mixed_pair_definition(fit, holes, "a", "u")
  expect_equal(with_holes$statistic[with_holes$indicator_1 == "a" & with_holes$indicator_2 == "u"],
               reference[["statistic"]], tolerance = 1e-6)
  expect_identical(with_holes$effective_n[with_holes$indicator_1 == "a" & with_holes$indicator_2 == "u"],
                   nrow(holes) - 5)
})

test_that("a fit of another family has no statistic for its mixed pairs", {
  data <- .mixed_pair_data(n = 400L)
  data$school <- rep(seq_len(40L), each = 10L)
  fit <- quietly(multilpa(data, c("a", "b", "u"), "school", n_profiles = 2L, n_group_classes = 2L,
                          categorical = "u", n_starts = 2L, seed = 1L))
  table <- get_results(fit, "residuals", data = data, by = "overall")
  expect_true(all(is.na(table$statistic[table$kind == "mixed"])))
  expect_true(all(is.na(table$df[table$kind == "mixed"])))
})
