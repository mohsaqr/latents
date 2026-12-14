# Group-class families with missing ratings (missing = "fiml"). The Mplus
# comparison is in equivalence/test-mplus-families-fiml.R.

fiml_parameters <- list(
  means = rbind(c(-1, 0.5), c(1, -0.5)), between = rbind(c(0.3, 0.5), c(0.6, 0.2)),
  within = rbind(c(0.9, 1.1), c(0.9, 1.1)), weights = c(0.55, 0.45))
fiml_vars <- c("y1", "y2")

#' Ratings of 40 groups with missing cells: scattered cells, whole rows, one
#' group with no y2 rating and one group with no rating at all.
fiml_data <- function() {
  data <- additive_draw(list(means = fiml_parameters$means, between = fiml_parameters$between,
                             within = fiml_parameters$within[1L, ],
                             weights = fiml_parameters$weights),
                        sizes = rep_len(c(3L, 5L, 8L, 12L), 40L), seed = 20261214)
  withr::with_seed(77, {
    lost_y1 <- stats::runif(nrow(data)) < 0.12
    lost_y2 <- stats::runif(nrow(data)) < 0.20
    lost_row <- stats::runif(nrow(data)) < 0.04
  })
  first <- !duplicated(data$group)
  lost_y1[first] <- FALSE
  lost_row[first] <- FALSE
  data$y1[lost_y1 | lost_row | data$group == "g17"] <- NA
  data$y2[lost_y2 | lost_row | data$group %in% c("g05", "g17")] <- NA
  data
}

#' Observed-data log density of one group under one class, from the dense
#' covariance of the ratings it has on each indicator.
fiml_dense_group <- function(ratings, mu, between, within) {
  sum(vapply(seq_along(mu), function(r) {
    y <- ratings[!is.na(ratings[, r]), r]
    n <- length(y)
    if (n == 0L) return(0)
    factor <- chol(diag(within[r], n) + matrix(between[r], n, n))
    z <- backsolve(factor, y - mu[r], transpose = TRUE)
    -0.5 * (n * log(2 * pi) + 2 * sum(log(diag(factor))) + sum(z^2))
  }, numeric(1)))
}

test_that("the density of a group with missing ratings is that of the ratings it has", {
  data <- fiml_data()
  stats <- .additive_prepare(data, fiml_vars, "group", missing = "fiml")
  dense <- t(vapply(additive_blocks(data, fiml_vars, "group"), function(ratings) {
    vapply(seq_len(2L), function(h) {
      fiml_dense_group(ratings, fiml_parameters$means[h, ], fiml_parameters$between[h, ],
                       fiml_parameters$within[h, ])
    }, numeric(1))
  }, numeric(2)))
  expect_equal(unname(.additive_log_density(stats, fiml_parameters)), dense, tolerance = 1e-12)
  # The group with no rating has density 1 under every class.
  expect_equal(unname(.additive_log_density(stats, fiml_parameters)["g17", ]), c(0, 0))
  mixture <- log(exp(dense) %*% fiml_parameters$weights)
  expect_equal(.additive_expectation(stats, fiml_parameters)$log_likelihood, sum(mixture),
               tolerance = 1e-12)
})

test_that("the statistics count observed ratings per group and indicator", {
  data <- fiml_data()
  stats <- .additive_prepare(data, fiml_vars, "group", missing = "fiml")
  expect_equal(unname(.additive_counts(stats)),
               unname(as.matrix(rowsum(+!is.na(as.matrix(data[fiml_vars])), data$group))))
  expect_equal(stats$counts["g17", ], c(y1 = 0, y2 = 0))
  expect_equal(stats$counts[["g05", "y2"]], 0)
  expect_identical(stats$n_used_groups, 39L)
  expect_identical(stats$n_used_obs, sum(rowSums(!is.na(data[fiml_vars])) > 0))
  expect_equal(stats$averages[["g03", "y1"]], mean(subset(data, group == "g03")$y1, na.rm = TRUE))
})

test_that("the scores under missing ratings are the gradient of the log likelihood", {
  skip_if_not_installed("numDeriv")
  data <- fiml_data()
  stats <- .additive_prepare(data, fiml_vars, "group", missing = "fiml")
  class_names <- c("group_class_1", "group_class_2")
  check <- function(family, between_variance) {
    structure <- .additive_structure(family, between_variance)
    parameters <- fiml_parameters
    if (identical(structure$means, "equal")) parameters$means[2L, ] <- parameters$means[1L, ]
    if (identical(structure$between, "equal")) parameters$between[2L, ] <- parameters$between[1L, ]
    if (identical(structure$within, "varying")) parameters$within[2L, ] <- c(1.6, 0.7)
    theta <- .additive_pack(parameters, structure, class_names, fiml_vars)
    objective <- function(value) {
      .additive_expectation(stats, .additive_unpack(value, 2L, 2L, structure))$log_likelihood
    }
    scores <- .additive_group_scores(stats, parameters, structure, class_names, fiml_vars)
    expect_equal(unname(colSums(scores)), numDeriv::grad(objective, theta), tolerance = 1e-7)
    expect_equal(unname(scores["g17", ]), rep(0, length(theta)))
  }
  check("additive", "varying")
  check("additive", "equal")
  check("additive_dispersion", "varying")
  check("dispersion", "equal")
})

test_that("a fit with missing ratings is a maximum of the observed-data likelihood", {
  data <- fiml_data()
  fit <- multilpa(data, vars = fiml_vars, id = "group", n_group_classes = 2L,
                  family = "additive", missing = "fiml", n_starts = 10L, tol = 1e-12,
                  seed = 4L)
  expect_true(fit$converged)
  expect_identical(fit$missing, "fiml")
  expect_identical(fit$n_missing, sum(is.na(data[fiml_vars])))
  expect_identical(fit$n_used_groups, 39L)
  expect_equal(fit$bic, -2 * fit$log_likelihood + fit$n_parameters * log(39))
  stats <- fit$sufficient_statistics
  structure <- .additive_structure("additive", "varying")
  class_names <- c("group_class_1", "group_class_2")
  parameters <- list(means = unname(fit$means), between = unname(fit$between_variances),
                     within = unname(fit$within_variances),
                     weights = unname(fit$group_probabilities))
  expect_equal(.additive_expectation(stats, parameters)$log_likelihood, fit$log_likelihood,
               tolerance = 1e-10)
  scores <- .additive_group_scores(stats, parameters, structure, class_names, fiml_vars)
  expect_lt(max(abs(colSums(scores))), 1e-4)
  # The group with no rating keeps its prior as posterior.
  expect_equal(unname(fit$group_posteriors["g17", ]), unname(fit$group_probabilities),
               tolerance = 1e-10)
  expect_output(print(fit), "missing rating\\(s\\) left out of the likelihood")
  expect_output(print(fit), "1 group\\(s\\) with no rating are not counted")
})

test_that("missing = \"fiml\" on complete ratings is the complete-data fit", {
  data <- additive_draw(list(means = fiml_parameters$means, between = fiml_parameters$between,
                             within = fiml_parameters$within[1L, ],
                             weights = fiml_parameters$weights),
                        sizes = rep_len(c(3L, 5L, 8L, 12L), 120L), seed = 11L)
  fit <- function(missing) {
    multilpa(data, vars = fiml_vars, id = "group", n_group_classes = 2L, family = "additive",
             missing = missing, n_starts = 5L, seed = 2L)
  }
  complete <- fit("error")
  fiml <- fit("fiml")
  expect_identical(fiml$log_likelihood, complete$log_likelihood)
  expect_identical(fiml$means, complete$means)
  expect_identical(fiml$within_variances, complete$within_variances)
  expect_identical(fiml$between_variances, complete$between_variances)
  expect_identical(fiml$n_missing, 0L)
})

test_that("rows and groups with nothing observed, and row order, leave the fit unchanged", {
  data <- fiml_data()
  stats <- .additive_prepare(data, fiml_vars, "group", missing = "fiml")
  reference <- .additive_expectation(stats, fiml_parameters)$log_likelihood
  empty_rows <- rbind(data, data.frame(group = c("g01", "g99", "g99"), y1 = NA_real_,
                                       y2 = NA_real_))
  padded <- .additive_prepare(empty_rows, fiml_vars, "group", missing = "fiml")
  expect_equal(.additive_expectation(padded, fiml_parameters)$log_likelihood, reference,
               tolerance = 1e-12)
  expect_identical(padded$n_used_groups, stats$n_used_groups)
  expect_identical(padded$n_used_obs, stats$n_used_obs)
  shuffled <- withr::with_seed(5, data[sample.int(nrow(data)), ])
  reordered <- .additive_prepare(shuffled, fiml_vars, "group", missing = "fiml")
  expect_equal(.additive_expectation(reordered, fiml_parameters)$log_likelihood, reference,
               tolerance = 1e-10)
  # A missing rating is a smaller group: deleting a wholly missing cell's
  # indicator from the group's count is what the density reads.
  listwise_y1 <- subset(data, !is.na(y1), select = c("group", "y1"))
  only_y1 <- .additive_prepare(transform(data, y2 = NULL), "y1", "group", missing = "fiml")
  dropped <- .additive_prepare(listwise_y1, "y1", "group")
  one <- list(means = fiml_parameters$means[, 1L, drop = FALSE],
              between = fiml_parameters$between[, 1L, drop = FALSE],
              within = fiml_parameters$within[, 1L, drop = FALSE],
              weights = fiml_parameters$weights)
  expect_equal(.additive_expectation(only_y1, one)$log_likelihood,
               .additive_expectation(dropped, one)$log_likelihood, tolerance = 1e-12)
})

test_that("refusals under missing ratings are classed", {
  data <- fiml_data()
  expect_error(multilpa(data, vars = fiml_vars, id = "group", n_group_classes = 2L,
                        family = "additive"),
               class = "latents_bad_data")
  expect_error(.additive_prepare(data, fiml_vars, "group", missing = "error"),
               class = "latents_bad_data")
  # No group keeps two y2 ratings: its two variances are seen only as a sum.
  single <- data
  single$y2[duplicated(single$group)] <- NA
  expect_error(.additive_prepare(single, fiml_vars, "group", missing = "fiml"),
               class = "latents_unidentified")
  nothing <- transform(data, y1 = NA_real_, y2 = NA_real_)
  expect_error(.additive_prepare(nothing, fiml_vars, "group", missing = "fiml"),
               class = "latents_bad_data")
  infinite <- data
  infinite$y1[2L] <- Inf
  expect_error(.additive_prepare(infinite, fiml_vars, "group", missing = "fiml"),
               class = "latents_bad_data")
})

test_that("a bootstrap draw keeps the data's missing ratings, and inference reads them", {
  data <- fiml_data()
  fit <- multilpa(data, vars = fiml_vars, id = "group", n_group_classes = 2L,
                  family = "additive", missing = "fiml", n_starts = 10L, seed = 4L)
  drawn <- withr::with_seed(3, .additive_simulate(fit))
  expect_identical(unname(is.na(as.matrix(drawn[fiml_vars]))),
                   unname(is.na(as.matrix(data[fiml_vars]))))
  # 39 groups in two classes: the weak-class warning is this design's, not FIML's.
  expect_warning(table <- parameter_inference(fit, data = data), class = "latents_weak_class")
  expect_s3_class(table, "data.frame")
  expect_true(all(is.finite(table$std_error)))
  changed <- data
  changed$y2[which(!is.na(changed$y2))[1L]] <- NA
  expect_error(parameter_inference(fit, data = changed), class = "latents_bad_inference_data")
})

test_that("enumeration and the bootstrap test take missing ratings", {
  data <- fiml_data()
  table <- as.data.frame(enumerate_classes(
    data, vars = fiml_vars, id = "group", n_group_classes = 1:2, family = "additive",
    between_variance = "varying", missing = "fiml", n_starts = 5L, seed = 4L))
  fits <- lapply(1:2, function(h) {
    multilpa(data, vars = fiml_vars, id = "group", n_group_classes = h, family = "additive",
             missing = "fiml", n_starts = 5L, seed = 4L)
  })
  expect_equal(table$log_likelihood, vapply(fits, `[[`, numeric(1), "log_likelihood"),
               tolerance = 1e-8)
  expect_error(enumerate_classes(data, vars = fiml_vars, id = "group", n_group_classes = 1:2,
                                 family = "additive", listwise = TRUE),
               class = "latents_bad_argument")
  test <- withr::with_seed(9, bootstrap_lrt(fits[[1L]], fits[[2L]], data = data, iter = 9L))
  expect_s3_class(test, "multilpa_bootstrap_lrt")
  expect_equal(test$statistic, 2 * (fits[[2L]]$log_likelihood - fits[[1L]]$log_likelihood),
               tolerance = 1e-8)
})
