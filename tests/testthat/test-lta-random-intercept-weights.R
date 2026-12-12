# Sampling weights in lta(random_intercept = TRUE): the pseudo likelihood
# weights each person's log likelihood. Checked against replicated data, a
# hand-built sandwich and the unweighted fit; the comparison with Mplus is
# in equivalence/ri-lta-weights/.

# More than a second under CRAN's settings: skipped there to keep the check
# within its time limit; it runs in CI and locally.
skip_on_cran()

riw_items <- c("u1", "u2", "u3")

# Binary panel data with a random intercept, long format, a weight per person.
riw_simulate <- function(n, seed) {
  .latents_local_seed(seed)
  intercepts <- rbind(c(-1.4, -1.0, -1.8), c(1.2, 1.5, 0.9))
  loadings <- c(0.9, 1.4, 0.6)
  transition <- rbind(c(0.8, 0.2), c(0.3, 0.7))
  eta <- stats::rnorm(n)
  first <- 1L + (stats::runif(n) > 0.6)
  states <- Reduce(function(previous, occasion) {
    1L + (stats::runif(n) > transition[previous, 1L])
  }, seq_len(2L), accumulate = TRUE, init = first)
  weight <- sample(1:3, n, replace = TRUE)
  do.call(rbind, lapply(seq_len(3L), function(occasion) {
    logit <- intercepts[states[[occasion]], , drop = FALSE] + outer(eta, loadings)
    responses <- matrix(stats::rbinom(length(logit), 1L, stats::plogis(logit)), n,
                        dimnames = list(NULL, riw_items))
    data.frame(id = seq_len(n), time = occasion, w = weight, responses)
  }))
}

riw_fit <- function(data, ...) {
  lta(data, riw_items, id = "id", time = "time", n_profiles = 2,
      categorical = riw_items, random_intercept = TRUE, n_starts = 2, seed = 1, ...)
}

riw_data <- riw_simulate(400L, seed = 31L)
riw_weighted <- riw_fit(riw_data, weights = "w")

test_that("whole-number weights are replicated persons", {
  copies <- riw_data[rep(seq_len(nrow(riw_data)), riw_data$w), ]
  copies$id <- paste(copies$id, sequence(riw_data$w), sep = ".")
  replicated <- riw_fit(copies)
  # The two fits may label the profiles in either order.
  same <- function(table, value) {
    expect_equal(sort(get_results(riw_weighted, table)[[value]]),
                 sort(get_results(replicated, table)[[value]]), tolerance = 1e-5)
  }
  same("transitions", "probability")
  same("initial", "probability")
  same("loadings", "estimate")
  expect_equal(sort(riw_weighted$intercepts), sort(replicated$intercepts),
               tolerance = 1e-5)
  # The weights are scaled to sum to the number of persons.
  scale <- 400 / sum(riw_data$w[riw_data$time == 1L])
  expect_equal(as.numeric(logLik(riw_weighted)), scale * as.numeric(logLik(replicated)),
               tolerance = 1e-8)
  expect_identical(nobs(riw_weighted), 400L)
})

test_that("the sandwich is built from the persons' weighted scores", {
  # Each person's score from the design without weights, at the weighted
  # estimates: patterns are evaluated once, persons read their pattern's row.
  measurement <- .multilpa_prepare_indicators(riw_data, riw_items, riw_items,
                                              "error", 1e-10)
  groups <- .multilpa_prepare_groups(riw_data$id)
  layout <- .multilpa_sequence_layout(groups$index, riw_data$time, groups$n, "observed")
  design <- .lta_ri_design(matrix(as.numeric(measurement$codes), nrow(riw_data)), layout)
  at <- .lta_ri_at(coef(riw_weighted), design, .quadrature_rule(riw_weighted$n_nodes),
                   2L)
  person_scores <- at$evaluation$unit_scores[design$pattern_of_group, , drop = FALSE]
  weights <- riw_weighted$sampling_weights
  expect_equal(sum(weights), 400)
  expect_equal(colSums(weights * person_scores), rep(0, 12L), tolerance = 1e-3,
               ignore_attr = TRUE)
  bread <- solve(riw_weighted$information)
  meat <- crossprod(weights * person_scores)
  # With the finite-sample factor of the package's sandwich, n / (n - 1).
  by_hand <- bread %*% meat %*% bread * 400 / 399
  expect_equal(unname(vcov(riw_weighted)), unname(by_hand), tolerance = 1e-5)
  expect_identical(vcov(riw_weighted), vcov(riw_weighted, type = "robust"))
})

test_that("equal weights change nothing but the default covariance", {
  flat <- riw_fit(transform(riw_data, w = 2.5), weights = "w")
  plain <- riw_fit(riw_data)
  expect_equal(coef(flat), coef(plain), tolerance = 1e-6)
  expect_equal(as.numeric(logLik(flat)), as.numeric(logLik(plain)), tolerance = 1e-9)
  expect_equal(vcov(flat), vcov(plain, type = "robust"), tolerance = 1e-5)
  expect_equal(get_results(flat, "transitions")$standard_error,
               get_results(plain, "transitions", vcov_type = "robust")$standard_error,
               tolerance = 1e-5)
})

test_that("a person of weight zero is not in the sample", {
  zeroed <- transform(riw_data, w = ifelse(id <= 40L, 0, w))
  kept <- riw_data[riw_data$id > 40L, ]
  with_zero <- riw_fit(zeroed, weights = "w")
  without <- riw_fit(kept, weights = "w")
  expect_equal(sort(with_zero$intercepts), sort(without$intercepts), tolerance = 1e-5)
  expect_equal(unname(with_zero$loadings), unname(without$loadings), tolerance = 1e-5)
  expect_equal(as.numeric(logLik(with_zero)), as.numeric(logLik(without)),
               tolerance = 1e-8)
  expect_identical(nobs(with_zero), 360L)
  expect_equal(with_zero$bic, without$bic, tolerance = 1e-8)
})

test_that("the weights follow their persons when the rows are reordered", {
  reordered <- riw_data[order(-riw_data$time, riw_data$u1, riw_data$id), ]
  refit <- riw_fit(reordered, weights = "w")
  expect_equal(as.numeric(logLik(refit)), as.numeric(logLik(riw_weighted)),
               tolerance = 1e-8)
  expect_equal(sort(refit$intercepts), sort(riw_weighted$intercepts), tolerance = 1e-5)
})

test_that("refusals of a weighted fit are classed", {
  expect_error(vcov(riw_weighted, type = "observed"),
               class = "latents_unsupported_weights")
  expect_error(get_results(riw_weighted, "transitions", vcov_type = "opg"),
               class = "latents_unsupported_weights")
  varying <- transform(riw_data, w = w + time)
  expect_error(riw_fit(varying, weights = "w"), class = "latents_bad_weights")
  expect_error(riw_fit(riw_data, weights = "nothing"), class = "latents_bad_weights")
  expect_output(print(riw_weighted), "Sampling weights `w`")
})
