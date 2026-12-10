# The verbs that take a fit with known classes (R/known-class-methods.R,
# R/known-class-diagnostics.R, R/labels.R): label_profiles(), coef(),
# vcov(), confint() and diagnostics().

# More than 0.9 s under CRAN's settings: skipped there to keep the check within
# its time limit; it runs in CI and locally.
skip_on_cran()

verbs_profile_data <- function(n = 300L) {
  withr::with_seed(11, {
    group <- rep(c("north", "south"), times = c(140L, n - 140L))
    profile <- ifelse(stats::runif(n) < ifelse(group == "north", 0.3, 0.7), 1L, 2L)
    data.frame(region = group,
               y1 = stats::rnorm(n, c(0, 2.5)[profile], ifelse(group == "north", 1, 0.7)),
               y2 = stats::rnorm(n, c(0, 2)[profile], ifelse(group == "north", 0.8, 0.6)),
               y3 = stats::rnorm(n, c(1, -1)[profile], 1))
  })
}

verbs_class_data <- function(n = 450L) {
  withr::with_seed(12, {
    group <- rep(c("a", "b", "c"), each = n / 3)
    class <- ifelse(stats::runif(n) < c(a = 0.25, b = 0.55, c = 0.8)[group], 1L, 2L)
    items <- vapply(seq_len(4L), function(item) {
      ifelse(stats::runif(n) < c(0.85, 0.2)[class], "yes", "no")
    }, character(n))
    data.frame(school = group, setNames(as.data.frame(items), paste0("u", 1:4)))
  })
}

verbs_fit <- function(invariance, model = "EEI") {
  lpa(verbs_profile_data(), c("y1", "y2", "y3"), n_profiles = 2, model = model,
      known_class = "region", invariance = invariance, n_starts = 3, seed = 1, tol = 1e-10)
}

# The posterior of every profile from the definition, from the fit's tables:
# P(k | y_i, g_i) proportional to P(k | g_i) prod_j dnorm(y_ij; mu_kgj, s_kgj).
verbs_posteriors <- function(fit, data, vars) {
  profiles <- get_results(fit, "profiles")
  sizes <- get_results(fit, "profile_probabilities")
  labels <- data$region
  t(vapply(seq_len(nrow(data)), function(i) {
    own <- profiles[profiles$known_class == labels[[i]], , drop = FALSE]
    weights <- sizes$probability[sizes$known_class == labels[[i]]]
    joint <- weights * vapply(seq_len(fit$n_profiles), function(k) {
      rows <- own[own$profile == k, , drop = FALSE]
      prod(stats::dnorm(unlist(data[i, rows$indicator]), rows$mean, sqrt(rows$variance)))
    }, numeric(1))
    joint / sum(joint)
  }, numeric(fit$n_profiles)))
}

test_that("label_profiles() names the profiles of a known-class fit everywhere", {
  skip_if_not_installed("ggplot2")
  fit <- verbs_fit("measurement")
  named <- label_profiles(fit, c("low", "high"), colours = c("#D55E00", "#009E73"))
  expect_s3_class(named, "multilpa_known_class")
  # Display only: the numbered fit underneath is the same fit.
  expect_identical(get_results(.latents_unlabelled(named), "all"), get_results(fit, "all"))
  plain <- get_results(fit, "profiles")
  shown <- get_results(named, "profiles")
  expect_identical(shown$profile, c("low", "high")[plain$profile])
  expect_identical(shown[setdiff(names(shown), "profile")],
                   plain[setdiff(names(plain), "profile")])
  assigned <- get_results(named, "assignments")
  expect_identical(assigned$posterior_high,
                   get_results(fit, "assignments")$posterior_profile_2)
  expect_setequal(unique(get_results(named, "profile_probabilities")$profile), c("low", "high"))
  inference <- parameter_inference(named)
  expect_true(all(c("low", "high") %in% inference$outcome))
  predicted <- predict(named, type = "posterior")
  expect_identical(predicted$probability_low,
                   predict(fit, type = "posterior")$probability_profile_1)
  expect_setequal(unique(predicted$profile), c("low", "high"))
  expect_output(print(named), "Names: profile_1 = low, profile_2 = high")
  expect_output(print(named), "known_class +low +high")
  drawn <- plot(named)
  expect_identical(levels(drawn$data$profile), c("low", "high"))
  expect_setequal(unique(ggplot2::layer_data(drawn, 1L)$colour), c("#D55E00", "#009E73"))
  # The other levels with shared profiles take names too.
  expect_identical(unique(get_results(label_profiles(verbs_fit("means"), c("a1", "a2")),
                                      "profiles")$profile), c("a1", "a2"))
  classes <- lca(verbs_class_data(), paste0("u", 1:4), 2, known_class = "school",
                 n_starts = 2, seed = 1)
  expect_setequal(unique(get_results(label_profiles(classes, c("first", "second")),
                                     "responses")$profile), c("first", "second"))
})

test_that("label_profiles() refuses what has no one name per profile number", {
  fit <- verbs_fit("none")
  expect_error(label_profiles(fit, c("low", "high")), class = "latents_bad_argument")
  expect_error(label_profiles(fit, colours = c("red", "blue")), class = "latents_bad_argument")
  expect_error(label_profiles(fit, c("low", "high")), "separate mixture")
  shared <- verbs_fit("measurement")
  expect_error(label_groups(shared, c("n", "s")), class = "latents_bad_argument")
  expect_error(label_groups(shared, c("n", "s")), "values of `region`")
  expect_error(label_profiles(shared, c("only")), class = "latents_bad_argument")
})

test_that("coef(), vcov() and confint() agree with parameter_inference()", {
  fits <- c(lapply(stats::setNames(nm = c("full", "measurement", "means", "none")), verbs_fit),
            list(lca = lca(verbs_class_data(), paste0("u", 1:4), 2, known_class = "school",
                           n_starts = 3, seed = 1)))
  invisible(lapply(fits, function(fit) {
    estimates <- coef(fit)
    invisible(lapply(c("observed", "robust"), function(type) {
      table <- parameter_inference(fit, vcov_type = type)
      covariance <- vcov(fit, vcov_type = type)
      intervals <- confint(fit, vcov_type = type)
      expect_identical(unname(estimates), table$estimate)
      expect_identical(rownames(covariance), names(estimates))
      expect_identical(colnames(covariance), names(estimates))
      expect_identical(rownames(intervals), names(estimates))
      expect_true(isSymmetric(covariance))
      expect_equal(unname(sqrt(diag(covariance))), table$standard_error, tolerance = 1e-12)
      expect_identical(unname(intervals[, 1L]), table$conf_low)
      expect_identical(unname(intervals[, 2L]), table$conf_high)
    }))
    # The known classes' own proportions: multinomial, nothing shared.
    p <- unname(fit$known_class$proportions)
    known <- grep("^known_class\\.probability\\.", names(estimates))
    covariance <- vcov(fit)
    expect_equal(unname(covariance[known, known]),
                 (diag(p) - tcrossprod(p)) / fit$n_observations, tolerance = 1e-14)
    expect_identical(max(abs(covariance[known, -known])), 0)
  }))
  # The names: shared, one known class's, the known class itself.
  names <- names(coef(fits$means))
  expect_true("measurement.mean.profile_1.y1" %in% names)
  expect_true(all(c("known_class_north.measurement.variance.shared.y1",
                    "known_class.probability.south",
                    "known_class_south.profile.probability.profile_2") %in% names))
  expect_false(any(grepl("^known_class_[a-z]+\\.measurement\\.mean\\.", names)))
  # 95% by default; another level widens or narrows the same intervals.
  expect_identical(colnames(confint(fits$full)), c("2.5 %", "97.5 %"))
  narrow <- confint(fits$full, level = 0.5)
  wide <- confint(fits$full)
  mean_rows <- grep("\\.mean\\.", rownames(wide))
  expect_true(all(narrow[mean_rows, 2L] - narrow[mean_rows, 1L] <
                    wide[mean_rows, 2L] - wide[mean_rows, 1L]))
  expect_identical(rownames(confint(fits$full, c(2L, 1L))), names(coef(fits$full))[c(2L, 1L)])
  # A label changes no coefficient name.
  expect_identical(names(coef(label_profiles(fits$full, c("a", "b")))), names(coef(fits$full)))
})

test_that("vcov() blocks are the ordinary fits' covariances", {
  # "full" is one mixture of every unit: its block is vcov() of that fit.
  # A one-group fit names its class sizes "...profile_1.group_class_1"; the
  # known-class fit says whose they are in front instead.
  ours <- function(stems) sub("\\.group_class_1$", "", stems)
  full <- verbs_fit("full", model = "VVI")
  pooled <- full$estimation[[1L]]
  reference <- vcov(pooled)
  shared <- grep("^(measurement|profile)\\.", rownames(reference), value = TRUE)
  expect_equal(unname(vcov(full)[ours(shared), ours(shared)]),
               unname(reference[shared, shared]), tolerance = 1e-12)
  # "none" is a separate mixture per known class: each block is vcov() of
  # the fit to that known class's rows, and the blocks do not covary.
  none <- verbs_fit("none", model = "VVI")
  covariance <- vcov(none)
  invisible(lapply(c("north", "south"), function(label) {
    own <- vcov(none$views[[label]])
    stems <- grep("^(measurement|profile)\\.", rownames(own), value = TRUE)
    named <- paste0("known_class_", label, ".", ours(stems))
    expect_equal(unname(covariance[named, named]), unname(own[stems, stems]),
                 tolerance = 1e-12)
  }))
  north <- grep("^known_class_north\\.", rownames(covariance))
  south <- grep("^known_class_south\\.", rownames(covariance))
  expect_identical(max(abs(covariance[north, south])), 0)
})

test_that("coef(), vcov() and confint() refuse what they do not take, by class", {
  fit <- verbs_fit("measurement")
  expect_error(coef(fit, scale = "unconstrained"), class = "latents_bad_argument")
  expect_error(vcov(fit, type = "robust"), class = "latents_bad_argument")
  expect_error(vcov(fit, vcov_type = "sandwich"), class = "latents_bad_argument")
  expect_error(vcov(fit, step = -1), class = "latents_bad_argument")
  expect_error(confint(fit, "measurement.mean.profile_9.y1"), class = "latents_bad_argument")
  expect_error(confint(fit, level = 2), class = "latents_bad_argument")
})

test_that("diagnostics() follows each unit's posterior given its known class", {
  data <- verbs_profile_data()
  vars <- c("y1", "y2", "y3")
  fit <- verbs_fit("measurement")
  checked <- diagnostics(fit, plots = FALSE)
  expect_s3_class(checked, "multilpa_diagnostics")
  posteriors <- verbs_posteriors(fit, data, vars)
  classification <- get_results(checked, "classification")
  # Per known class: the estimated counts are the posterior sums from the
  # definition, and the modal counts its most likely profiles.
  invisible(lapply(c("north", "south"), function(label) {
    own <- classification[classification$known_class %in% label, , drop = FALSE]
    rows <- data$region == label
    expect_equal(own$estimated_n, colSums(posteriors[rows, , drop = FALSE]), tolerance = 1e-8)
    expect_identical(own$n_modal,
                     tabulate(max.col(posteriors[rows, , drop = FALSE], "first"), 2L))
  }))
  pooled <- classification[is.na(classification$known_class), , drop = FALSE]
  expect_equal(pooled$estimated_n, colSums(posteriors), tolerance = 1e-8)
  # The pooled entropy, from the definition, is the fit's relative entropy.
  entropy <- get_results(checked, "entropy")
  expected <- 1 + sum(posteriors * log(pmax(posteriors, 1e-300))) / (nrow(data) * log(2))
  expect_equal(entropy$relative_entropy[is.na(entropy$known_class)], expected,
               tolerance = 1e-8)
  expect_equal(entropy$relative_entropy[is.na(entropy$known_class)],
               get_results(fit, "information_criteria")$relative_entropy, tolerance = 1e-12)
  expect_identical(entropy$known_class, c(NA, "north", "south"))
  # One family of tests over all known classes.
  residuals <- get_results(checked, "residuals")
  expect_setequal(unique(residuals$known_class), c("north", "south"))
  expect_identical(residuals$p_adjusted, stats::p.adjust(residuals$p_value, "BH"))
  checks <- get_results(checked, "checks")
  expect_identical(names(checks)[[1L]], "known_class")
  expect_setequal(checks$known_class[checks$domain == "Local independence"],
                  c("north", "south"))
  expect_output(print(checked), "known north")
  expect_identical(nrow(get_results(checked, "replication")), 1L)
  # Labels reach the tables.
  named <- diagnostics(label_profiles(fit, c("low", "high")), plots = FALSE)
  expect_setequal(get_results(named, "classification")$class, c("low", "high"))
})

test_that("diagnostics() does not pool profiles that differ between known classes", {
  fit <- verbs_fit("none")
  checked <- diagnostics(fit, plots = FALSE, by = "overall")
  expect_false(anyNA(get_results(checked, "classification")$known_class))
  expect_false(anyNA(get_results(checked, "average_posteriors")$known_class))
  entropy <- get_results(checked, "entropy")
  expect_identical(sum(is.na(entropy$known_class)), 1L)
  # Each separate fit has its own starts.
  replication <- get_results(checked, "replication")
  expect_identical(replication$known_class, c("north", "south"))
  checks <- get_results(checked, "checks")
  expect_setequal(checks$known_class[checks$domain == "Estimation"], c("north", "south"))
  expect_identical(unique(get_results(checked, "residuals")$profile), "overall")
  classes <- lca(verbs_class_data(), paste0("u", 1:4), 2, known_class = "school",
                 n_starts = 2, seed = 1)
  expect_setequal(unique(get_results(diagnostics(classes, plots = FALSE), "residuals")$kind),
                  "categorical")
})

test_that("diagnostics() of a known-class fit refuses what it does not take, by class", {
  fit <- verbs_fit("measurement")
  expect_error(diagnostics(fit, data = verbs_profile_data()), class = "latents_bad_argument")
  expect_error(diagnostics(fit, level = "groups"), class = "latents_bad_argument")
  expect_error(diagnostics(fit, by = "pair"), class = "latents_bad_argument")
  expect_error(diagnostics(fit, plots = NA), class = "latents_bad_argument")
  expect_message(checked <- diagnostics(fit), "no classification plots")
  expect_error(plot(checked), class = "latents_no_plot")
})
