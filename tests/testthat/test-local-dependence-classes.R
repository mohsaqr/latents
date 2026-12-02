# A pair dependent in chosen classes only: `local_dependence = list("a:b" =
# classes)`. The comparison with Mplus User's Guide example 7.16 and an
# independent likelihood is equivalence/test-mplus-ug-local-dependence.R.

skip_on_cran()

# Two binary items copied into each other for half of class 1, so dependent
# there and independent in class 2; six rows observe only one of them.
pair_data <- function() {
  skip_if_not_installed("withr")
  withr::local_seed(20261202)
  n <- 600
  class <- rep(1:2, c(330, 270))
  p <- c(0.75, 0.3)
  draw <- function() stats::rbinom(n, 1, p[class])
  u1 <- draw()
  u2 <- draw()
  u4 <- draw()
  copied <- class == 1 & stats::runif(n) < 0.5
  u3 <- ifelse(copied, u2, draw())
  u2[c(3, 40, 77, 150, 401, 520)] <- NA
  u3[c(9, 41, 160, 333, 402, 598)] <- NA
  y1 <- stats::rnorm(n, c(0, 2)[class])
  y2 <- y1 * 0.5 + stats::rnorm(n, c(1, -1)[class])
  data.frame(u1 = u1, u2 = u2, u3 = u3, u4 = u4, y1 = y1, y2 = y2)
}

pair_fit <- function(data, pairs, ...) {
  quietly(lca(data, c("u1", "u2", "u3", "u4"), 2, local_dependence = pairs,
              missing = "fiml", n_starts = 5, seed = 1, tol = 1e-12, ...))
}

test_that("a fit without a class list is the fit of 1.4.15, to ten digits", {
  # Values from the 1.4.15 source (d9d3db28) on this fixture, before the
  # class-restricted form existed.
  data <- pair_data()
  fit <- pair_fit(data, "u2:u3")
  expect_equal(fit$log_likelihood, -1537.9927827059, tolerance = 1e-10)
  expect_equal(fit$n_parameters, 11)
  expect_equal(unname(coef(fit, scale = "unconstrained")),
               c(-1.1030842705, 0.9826437797, -1.8451635442, -1.7048920202,
                 -2.0747838267, 2.0766307802, 0.9130848089, 1.2300193826,
                 -1.1387014652, 0.8640139910, 0.0841856082), tolerance = 1e-8)
  expect_false(any(grepl("response_association", names(coef(fit, scale = "unconstrained")))))
  expect_equal(parameter_inference(fit)$standard_error,
               c(0.0428614175, 0.0428614175, 0.0492678095, 0.0492678095, 0.0405701753,
                 0.0279804882, 0.0260324148, 0.0583026927, 0.0494766205, 0.0305526067,
                 0.0331110546, 0.0487689684, 0.0435862815, 0.0435862815, 0.0463273385,
                 0.0463273385, 0.0670059938, 0.0670059938, 0), tolerance = 1e-6)
  expect_null(fit$local_dependence$classes)
  expect_null(attr(fit$categorical_data, "latents_independent"))
  covariance <- quietly(lpa(data, c("y1", "y2"), 2, local_dependence = "y1:y2",
                            n_starts = 5, seed = 1, tol = 1e-12))
  expect_equal(covariance$log_likelihood, -1983.8272657094, tolerance = 1e-10)
  expect_equal(covariance$n_parameters, 11)
})

test_that("a list naming every class is the character form exactly", {
  data <- pair_data()
  joint <- pair_fit(data, "u2:u3")
  every <- pair_fit(data, list("u2:u3" = 2:1))
  fields <- c("log_likelihood", "n_parameters", "response_probabilities",
              "profile_probabilities", "subject_posteriors", "local_dependence",
              "categorical_data")
  expect_identical(every[fields], joint[fields])
  covariance <- quietly(lpa(data, c("y1", "y2"), 2, local_dependence = list("y1:y2" = 1:2),
                            n_starts = 5, seed = 1, tol = 1e-12))
  reference <- quietly(lpa(data, c("y1", "y2"), 2, local_dependence = "y1:y2",
                           n_starts = 5, seed = 1, tol = 1e-12))
  expect_identical(covariance[c("log_likelihood", "local_dependence", "covariances")],
                   reference[c("log_likelihood", "local_dependence", "covariances")])
})

test_that("one class is the saturated pair, none the independent pair, in closed form", {
  # With one class the restricted M-step is the whole fit, so the log
  # likelihood is the multinomial one written from the counts.
  data <- na.omit(pair_data()[c("u2", "u3")])
  counts <- table(data$u2, data$u3)
  n <- sum(counts)
  saturated <- sum(counts * log(counts / n))
  margins <- sum(rowSums(counts) * log(rowSums(counts) / n)) +
    sum(colSums(counts) * log(colSums(counts) / n))
  fit_one <- function(classes) {
    quietly(lca(data, c("u2", "u3"), 1, local_dependence = list("u2:u3" = classes),
                n_starts = 1, seed = 1, tol = 1e-12))
  }
  dependent <- fit_one(1)
  independent <- fit_one(integer())
  expect_equal(dependent$log_likelihood, saturated, tolerance = 1e-10)
  expect_equal(independent$log_likelihood, margins, tolerance = 1e-10)
  expect_equal(dependent$n_parameters, 3)
  expect_equal(independent$n_parameters, 2)
})

test_that("the pair is free in its classes and the product of its margins elsewhere", {
  data <- pair_data()
  fit <- pair_fit(data, list("u2:u3" = 1))
  plain <- quietly(lca(data, c("u1", "u2", "u3", "u4"), 2, missing = "fiml",
                       n_starts = 5, seed = 1, tol = 1e-12))
  # One association parameter in class 1 beyond the plain model.
  expect_equal(fit$n_parameters, plain$n_parameters + 1)
  joint <- fit$response_probabilities[["u2:u3"]][2, ]
  first <- c(joint[["0:0"]] + joint[["0:1"]], joint[["1:0"]] + joint[["1:1"]])
  second <- c(joint[["0:0"]] + joint[["1:0"]], joint[["0:1"]] + joint[["1:1"]])
  expect_equal(unname(joint[c("0:0", "0:1", "1:0", "1:1")]),
               c(first[1] * second, first[2] * second), tolerance = 1e-14)
  table <- get_results(fit, "local_dependence")
  expect_equal(subset(table, profile == 2)$ratio, rep(1, 4), tolerance = 1e-12)
  expect_gt(max(abs(subset(table, profile == 1)$ratio - 1)), 0.1)
  # Nested between the plain model and the pair in every class.
  every <- pair_fit(data, "u2:u3")
  expect_gte(fit$log_likelihood, plain$log_likelihood - 1e-8)
  expect_lte(fit$log_likelihood, every$log_likelihood + 1e-8)
  expect_output(print(fit), "Pair u2:u3 modelled jointly in class 1; independent in class 2")
})

test_that("the dependent class is class 1 whatever the seed", {
  data <- pair_data()
  fits <- lapply(1:3, function(seed) {
    quietly(lca(data, c("u1", "u2", "u3", "u4"), 2, local_dependence = list("u2:u3" = 1),
                missing = "fiml", n_starts = 5, seed = seed, tol = 1e-12))
  })
  likelihoods <- vapply(fits, `[[`, numeric(1), "log_likelihood")
  expect_lt(max(likelihoods) - min(likelihoods), 1e-8)
  invisible(lapply(fits[-1L], function(other) {
    expect_equal(other$response_probabilities, fits[[1L]]$response_probabilities,
                 tolerance = 1e-6)
  }))
})

test_that("Wald inference holds the associations at zero where the pair is independent", {
  data <- pair_data()
  fit <- pair_fit(data, list("u2:u3" = 1))
  coefficients <- coef(fit, scale = "unconstrained")
  association <- grepl("response_association", names(coefficients))
  expect_identical(sum(association), 2L)
  expect_equal(unname(coefficients[grepl("profile_2", names(coefficients)) & association]),
               0, tolerance = 1e-12)
  inference <- parameter_inference(fit)
  free <- attr(inference, "covariance_unconstrained")
  expect_identical(nrow(free), as.integer(fit$n_parameters))
  expect_false(any(grepl("response_association.profile_2", rownames(free))))
  # The log odds ratio is the coordinate; its error is the delta method's.
  joint <- fit$response_probabilities[["u2:u3"]][1, ]
  expect_equal(unname(coefficients[grepl("response_association.profile_1", names(coefficients))]),
               log(joint[["0:0"]] * joint[["1:1"]] / (joint[["0:1"]] * joint[["1:0"]])),
               tolerance = 1e-12)
  # Renumbering the classes moves the restriction and leaves the errors.
  swapped <- .multilpa_permute_profiles(fit, c(2L, 1L))
  expect_identical(swapped$local_dependence$classes[[1L]], 2L)
  expect_identical(attr(swapped$categorical_data, "latents_independent")[["u2:u3"]]$profiles, 1L)
  expect_equal(sort(parameter_inference(swapped)$standard_error),
               sort(inference$standard_error), tolerance = 1e-6)
  expect_equal(predict(fit, newdata = data)$posterior,
               unname(apply(fit$subject_posteriors, 1L, max)), tolerance = 1e-10)
})

test_that("a two-level fit counts and infers the restriction", {
  skip_if_not_installed("withr")
  withr::local_seed(7)
  groups <- 60
  size <- 15
  group_class <- rep(rep(1:2, each = 30), each = size)
  profile <- ifelse(stats::runif(groups * size) < c(0.8, 0.2)[group_class], 1L, 2L)
  p <- c(0.8, 0.2)[profile]
  u2 <- stats::rbinom(length(p), 1, p)
  data <- data.frame(g = rep(seq_len(groups), each = size),
                     u1 = stats::rbinom(length(p), 1, p), u2 = u2,
                     u3 = ifelse(profile == 1 & stats::runif(length(p)) < 0.5, u2,
                                 stats::rbinom(length(p), 1, p)),
                     u4 = stats::rbinom(length(p), 1, p))
  fit <- quietly(multilca(data, c("u1", "u2", "u3", "u4"), id = "g", n_profiles = 2,
                          n_group_classes = 2, local_dependence = list("u2:u3" = 1),
                          n_starts = 5, seed = 1, tol = 1e-10))
  joint <- quietly(multilca(data, c("u1", "u2", "u3", "u4"), id = "g", n_profiles = 2,
                            n_group_classes = 2, local_dependence = "u2:u3",
                            n_starts = 5, seed = 1, tol = 1e-10))
  expect_equal(fit$n_parameters, joint$n_parameters - 1)
  inference <- parameter_inference(fit)
  expect_identical(nrow(attr(inference, "covariance_unconstrained")),
                   as.integer(fit$n_parameters))
  expect_true(all(is.finite(inference$standard_error)))
})

test_that("a nested likelihood-ratio test follows the classes of dependence", {
  data <- pair_data()
  restricted <- pair_fit(data, list("u2:u3" = 1))
  every <- pair_fit(data, "u2:u3")
  comparison <- as.data.frame(compare_models(restricted, every, test = "lrt"))
  expect_equal(comparison$lr_df[[2L]], 1)
  expect_error(compare_models(every, restricted, test = "lrt"), class = "latents_bad_nesting")
})

test_that("malformed or unsupported class lists are refused by class", {
  data <- pair_data()
  expect_error(pair_fit(data, list("u2:u3" = 3)), class = "latents_bad_argument")
  expect_error(pair_fit(data, list("u2:u3" = 1.5)), class = "latents_bad_argument")
  expect_error(pair_fit(data, list("u2:u3" = c(1, 1))), class = "latents_bad_argument")
  expect_error(pair_fit(data, list(1)), class = "latents_bad_argument")
  expect_error(quietly(lpa(data, c("y1", "y2"), 2, local_dependence = list("y1:y2" = 1),
                           n_starts = 2, seed = 1)), class = "latents_bad_argument")
  expect_error(pair_fit(transform(data, z = stats::rnorm(nrow(data))), list("u2:u3" = 1),
                        profile_covariates = "z"), class = "latents_bad_argument")
  fit <- pair_fit(data, list("u2:u3" = 1))
  expect_error(parameter_inference(fit, method = "bootstrap", iter = 2, seed = 1),
               class = "latents_unsupported_inference")
})
