# Classification of new data from a fitted mixture: predict(newdata = ) for
# profile, class, membership-covariate and transition fits, and the scoring
# equations of get_scoring() (ledger LPA-07, INF-13; kit
# equivalence/scoring-new-data).

quietly <- function(expr) suppressMessages(expr)

probability_matrix <- function(prediction) {
  unname(as.matrix(prediction[grep("^probability_profile_", names(prediction))]))
}

# Posterior probabilities from the scoring table alone: no fit, no package
# function. One score per profile, then the softmax over profiles.
scoring_posteriors <- function(scoring, newdata) {
  profiles <- unique(scoring$profile)
  scores <- vapply(profiles, function(one) {
    # Not named `profile`: subset() would read that as the column itself and
    # keep every row.
    rows <- scoring[scoring$profile == one, , drop = FALSE]
    contributions <- Map(function(term, indicator, indicator_2, category, coefficient) {
      switch(term,
             intercept = rep(coefficient, nrow(newdata)),
             linear = , covariate = coefficient * newdata[[indicator]],
             quadratic = coefficient * newdata[[indicator]] * newdata[[indicator_2]],
             # A missing category matches none: its term is left out.
             category = ifelse(as.character(newdata[[indicator]]) %in% category,
                               coefficient, 0))
    }, rows$term, rows$indicator, rows$indicator_2, rows$category, rows$coefficient)
    Reduce(`+`, contributions)
  }, numeric(nrow(newdata)))
  scores <- matrix(scores, nrow(newdata))
  weights <- exp(scores - apply(scores, 1L, max))
  unname(weights / rowSums(weights))
}

# The Gaussian mixture posterior on the observed coordinates of each row.
observed_posteriors <- function(fit, newdata) {
  vars <- fit$vars
  n_profiles <- fit$n_profiles
  shares <- as.vector(fit$profile_probabilities)
  covariance_of <- function(k) {
    if (is.null(fit$covariances)) diag(fit$variances[k, ], length(vars)) else
      matrix(fit$covariances[, , k], length(vars), length(vars))
  }
  t(vapply(seq_len(nrow(newdata)), function(i) {
    value <- unlist(newdata[i, vars])
    seen <- which(!is.na(value))
    log_joint <- vapply(seq_len(n_profiles), function(k) {
      covariance <- covariance_of(k)[seen, seen, drop = FALSE]
      deviation <- value[seen] - fit$means[k, seen]
      log(shares[k]) - 0.5 * as.numeric(determinant(covariance)$modulus) -
        0.5 * sum(deviation * solve(covariance, deviation))
    }, numeric(1))
    weights <- exp(log_joint - max(log_joint))
    weights / sum(weights)
  }, numeric(n_profiles)))
}

# A latents profile fit as an "Mclust" object for mclust's own predict().
# Every covariance structure is a member of the unconstrained "VVV" family.
as_mclust <- function(fit, data) {
  vars <- fit$vars
  sigma <- vapply(seq_len(fit$n_profiles), function(k) {
    if (is.null(fit$covariances)) diag(fit$variances[k, ], length(vars)) else
      matrix(fit$covariances[, , k], length(vars), length(vars))
  }, matrix(0, length(vars), length(vars)))
  structure(list(
    data = as.matrix(data[vars]), modelName = "VVV", G = fit$n_profiles,
    hypvol = NA, d = length(vars),
    parameters = list(
      pro = as.vector(fit$profile_probabilities), mean = t(fit$means),
      variance = list(modelName = "VVV", d = length(vars), G = fit$n_profiles,
                      sigma = sigma,
                      cholsigma = array(apply(sigma, 3L, chol), dim(sigma))))),
    class = "Mclust")
}

iris_vars <- names(iris)[1:4]
iris_structures <- list(
  diagonal_varying = list(),
  diagonal_equal = list(variance_model = "equal"),
  full_varying = list(covariance_model = "full"),
  full_equal = list(covariance_model = "full", variance_model = "equal"))
iris_fit <- function(structure, ...) {
  quietly(do.call(lpa, c(list(iris, iris_vars, n_profiles = 3, n_starts = 4, seed = 1),
                         iris_structures[[structure]], list(...))))
}

test_that("lpa: predict on the fitted rows is the fit's posteriors, every structure", {
  invisible(lapply(names(iris_structures), function(structure) {
    fit <- iris_fit(structure)
    fitted_rows <- probability_matrix(predict(fit, type = "posterior"))
    expect_equal(fitted_rows, unname(fit$subject_posteriors), tolerance = 1e-12,
                 info = structure)
    expect_equal(probability_matrix(predict(fit, iris, type = "posterior")),
                 fitted_rows, tolerance = 1e-12, info = structure)
  }))
})

test_that("lpa: predict on new rows equals mclust::predict.Mclust at the same estimates", {
  skip_if_not_installed("mclust")
  set.seed(2)
  shuffled <- iris[sample(nrow(iris)), ]
  shuffled[iris_vars] <- shuffled[iris_vars] + rnorm(4 * nrow(iris), sd = 0.2)
  invisible(lapply(names(iris_structures), function(structure) {
    fit <- iris_fit(structure)
    ours <- predict(fit, shuffled, type = "posterior")
    reference <- predict(as_mclust(fit, iris), newdata = as.matrix(shuffled[iris_vars]))
    expect_equal(probability_matrix(ours), unname(reference$z), tolerance = 1e-10,
                 info = structure)
    expect_identical(ours$profile, as.integer(reference$classification),
                     info = structure)
  }))
})

test_that("lpa: missing values in newdata use the observed coordinates", {
  set.seed(3)
  holes <- iris[sample(nrow(iris), 20), iris_vars]
  holes[matrix(runif(80) < 0.3, 20)] <- NA
  # No row loses every indicator: such a row is not classified at all.
  holes$Sepal.Width[rowSums(!is.na(holes)) == 0L] <- 3
  expect_true(anyNA(holes))
  invisible(lapply(names(iris_structures), function(structure) {
    fit <- iris_fit(structure, missing = "fiml")
    prediction <- predict(fit, holes, type = "posterior")
    expect_equal(probability_matrix(prediction), observed_posteriors(fit, holes),
                 tolerance = 1e-10, info = structure)
  }))
  expect_error(predict(iris_fit("diagonal_varying"), holes), class = "latents_bad_data")
})

test_that("lca: predict equals poLCA::poLCA.posterior at the same estimates", {
  skip_if_not_installed("poLCA")
  carcinoma <- NULL
  utils::data("carcinoma", package = "poLCA", envir = environment())
  items <- LETTERS[1:7]
  fit <- quietly(lca(carcinoma, items, n_classes = 3, n_starts = 4, seed = 1))
  expect_equal(probability_matrix(predict(fit, type = "posterior")),
               unname(fit$subject_posteriors), tolerance = 1e-12)
  set.seed(4)
  patterns <- as.data.frame(matrix(sample(1:2, 7 * 60, replace = TRUE), 60,
                                   dimnames = list(NULL, items)))
  codes <- vapply(items, function(item) {
    match(as.character(patterns[[item]]), fit$categorical_levels[[item]])
  }, integer(nrow(patterns)))
  reference <- poLCA::poLCA.posterior(
    lc = list(probs = lapply(fit$response_probabilities, unname),
              P = as.vector(fit$profile_probabilities),
              x = matrix(1, nrow(patterns), 1L)),
    y = codes)
  ours <- probability_matrix(predict(fit, patterns, type = "posterior"))
  expect_equal(ours, unname(reference), tolerance = 1e-10)
  expect_equal(scoring_posteriors(get_scoring(fit), patterns), ours, tolerance = 1e-10)
  # A missing item is scored by leaving its term out.
  patterns$C[1:5] <- NA
  fiml <- quietly(lca(carcinoma, items, n_classes = 3, n_starts = 4, seed = 1,
                      missing = "fiml"))
  expect_equal(scoring_posteriors(get_scoring(fiml), patterns),
               probability_matrix(predict(fiml, patterns, type = "posterior")),
               tolerance = 1e-10)
})

test_that("get_scoring() reproduces the posteriors from the table alone", {
  set.seed(2)
  shuffled <- iris[sample(nrow(iris)), ]
  shuffled[iris_vars] <- shuffled[iris_vars] + rnorm(4 * nrow(iris), sd = 0.2)
  tables <- lapply(names(iris_structures), function(structure) {
    fit <- iris_fit(structure)
    scoring <- get_scoring(fit)
    expect_s3_class(scoring, "data.frame")
    expect_named(scoring, c("profile", "term", "indicator", "indicator_2",
                            "category", "coefficient"))
    expect_equal(scoring_posteriors(scoring, shuffled),
                 probability_matrix(predict(fit, shuffled, type = "posterior")),
                 tolerance = 1e-10, info = structure)
    scoring
  })
  names(tables) <- names(iris_structures)
  # Equal (co)variances cancel: the rule is linear. Varying ones keep the
  # squares, and a full matrix the cross-products.
  expect_false("quadratic" %in% tables$diagonal_equal$term)
  expect_false("quadratic" %in% tables$full_equal$term)
  expect_identical(sum(tables$diagonal_varying$term == "quadratic"), 3L * 4L)
  expect_identical(sum(tables$full_varying$term == "quadratic"), 3L * 10L)
})

test_that("get_scoring() of a mixed fit: Gaussian and categorical terms add", {
  mixed <- quietly(lpa(iris, names(iris), n_profiles = 2, categorical = "Species",
                       n_starts = 2, seed = 1))
  expect_equal(scoring_posteriors(get_scoring(mixed), iris),
               probability_matrix(predict(mixed, iris, type = "posterior")),
               tolerance = 1e-10)
})

covariate_data <- function() {
  set.seed(11)
  n <- 300
  z <- rnorm(n)
  class <- 1L + (runif(n) < stats::plogis(-0.3 + z))
  data.frame(y1 = rnorm(n, c(0, 2)[class]), y2 = rnorm(n, c(0, -1.5)[class]),
             y3 = rnorm(n, c(1, 3)[class]), z = z)
}

test_that("membership covariates: prior class probabilities come from newdata", {
  data <- covariate_data()
  vars <- c("y1", "y2", "y3")
  fit <- quietly(lpa(data, vars, n_profiles = 2, profile_covariates = "z",
                     n_starts = 2, seed = 1))
  expect_s3_class(fit, "multilpa_covariates")
  fitted_rows <- probability_matrix(predict(fit, type = "posterior"))
  expect_equal(fitted_rows, unname(fit$subject_posteriors), tolerance = 1e-12)
  set.seed(12)
  new <- data.frame(y1 = rnorm(40, 1), y2 = rnorm(40), y3 = rnorm(40, 2),
                    z = rnorm(40, sd = 2))
  prediction <- predict(fit, new, type = "posterior")
  expect_identical(nrow(prediction), 40L)
  # By hand: log prior from the multinomial logit of z, plus the diagonal
  # Gaussian log density.
  log_prior <- cbind(1, new$z) %*% cbind(fit$profile_coefficients, 0)
  log_density <- vapply(1:2, function(k) {
    rowSums(vapply(seq_along(vars), function(j) {
      stats::dnorm(new[[vars[j]]], fit$means[k, j], sqrt(fit$variances[k, j]), log = TRUE)
    }, numeric(40)))
  }, numeric(40))
  by_hand <- exp(log_prior + log_density)
  by_hand <- by_hand / rowSums(by_hand)
  expect_equal(probability_matrix(prediction), unname(by_hand), tolerance = 1e-10)
  # The covariate moves the classification of the same indicators.
  shifted <- transform(new, z = z + 3)
  expect_true(all(predict(fit, shifted, type = "posterior")$probability_profile_1 !=
                    prediction$probability_profile_1))
  expect_equal(scoring_posteriors(get_scoring(fit), new), probability_matrix(prediction),
               tolerance = 1e-10)
  expect_true("covariate" %in% get_scoring(fit)$term)
  expect_error(predict(fit, new[vars]), class = "latents_bad_data")
  expect_error(predict(fit, transform(new, z = NA_real_)), class = "latents_bad_data")
  expect_error(predict(fit, new, type = "density"), class = "latents_bad_argument")
})

transition_data <- function(n_units, seed) {
  set.seed(seed)
  occasions <- 4L
  move <- matrix(c(0.8, 0.2, 0.3, 0.7), 2L, byrow = TRUE)
  state <- matrix(NA_integer_, n_units, occasions)
  state[, 1L] <- 1L + (runif(n_units) < 0.4)
  # Each occasion's state is drawn from the row of the one before it.
  for (t in 2:occasions) state[, t] <- 1L + (runif(n_units) < move[state[, t - 1L], 2L])
  data.frame(id = rep(seq_len(n_units), each = occasions),
             wave = rep(seq_len(occasions), times = n_units),
             y1 = rnorm(n_units * occasions, c(0, 2)[as.vector(t(state))]),
             y2 = rnorm(n_units * occasions, c(1, -1)[as.vector(t(state))]))
}

test_that("lta: predict gives the filtered probabilities of new sequences", {
  panel <- transition_data(120L, 21L)
  fit <- quietly(lta(panel, c("y1", "y2"), id = "id", time = "wave", n_profiles = 2,
                     n_starts = 2, seed = 1))
  expect_s3_class(fit, "multilpa_transitions")
  fitted_rows <- predict(fit, type = "posterior")
  expect_identical(nrow(fitted_rows), nrow(panel))
  filtered <- get_filtered(fit)
  first <- subset(filtered, filtered$profile == filtered$profile[1L])
  expect_equal(fitted_rows$probability_profile_1, first$probability, tolerance = 1e-12)
  expect_equal(probability_matrix(predict(fit, panel, type = "posterior")),
               probability_matrix(fitted_rows), tolerance = 1e-12)
  # New sequences, by a forward recursion written here.
  new <- transition_data(15L, 22L)
  prediction <- predict(fit, new, type = "posterior")
  initial <- as.vector(fit$initial_probabilities[1L, ])
  move <- matrix(fit$transition_probabilities[, , 1L], 2L)
  density <- vapply(1:2, function(k) {
    stats::dnorm(new$y1, fit$means[k, "y1"], sqrt(fit$variances[k, "y1"])) *
      stats::dnorm(new$y2, fit$means[k, "y2"], sqrt(fit$variances[k, "y2"]))
  }, numeric(nrow(new)))
  filter_unit <- function(rows) {
    first <- initial * density[rows[1L], ]
    Reduce(function(previous, row) {
      weights <- drop(previous %*% move) * density[row, ]
      weights / sum(weights)
    }, rows[-1L], accumulate = TRUE, init = first / sum(first))
  }
  by_hand <- do.call(rbind, unlist(lapply(split(seq_len(nrow(new)), new$id), filter_unit),
                                   recursive = FALSE))
  expect_equal(probability_matrix(prediction), unname(by_hand), tolerance = 1e-10)
  expect_identical(prediction$profile, max.col(by_hand, ties.method = "first"))
  # Rows in another order: the same probabilities, in that order.
  set.seed(23)
  order_new <- sample(nrow(new))
  expect_equal(probability_matrix(predict(fit, new[order_new, ], type = "posterior")),
               probability_matrix(prediction)[order_new, ], tolerance = 1e-12)
  expect_error(predict(fit, new[c("id", "y1", "y2")]), class = "latents_bad_data")
  expect_error(predict(fit, new[c("id", "wave", "y1")]), class = "latents_bad_data")
  expect_error(predict(fit, rbind(new, new[1L, ])), class = "latents_bad_data")
  expect_error(get_scoring(fit), class = "latents_not_a_fit")
})

test_that("permuting the rows of newdata permutes the predictions", {
  fit <- iris_fit("full_varying")
  set.seed(5)
  shuffle <- sample(nrow(iris))
  whole <- predict(fit, iris, type = "posterior")
  permuted <- predict(fit, iris[shuffle, ], type = "posterior")
  expect_equal(probability_matrix(permuted), probability_matrix(whole)[shuffle, ],
               tolerance = 1e-12)
  expect_identical(permuted$profile, whole$profile[shuffle])
})

test_that("wrong columns and unsupported fits are refused by class", {
  fit <- iris_fit("diagonal_varying")
  expect_error(predict(fit, iris[c("Sepal.Length", "Species")]), class = "latents_bad_data")
  expect_error(predict(fit, transform(iris, Sepal.Width = as.character(Sepal.Width))),
               class = "latents_bad_data")
  expect_error(predict(fit, as.matrix(iris[iris_vars])), class = "latents_bad_data")
  expect_error(get_scoring(stats::lm(Sepal.Length ~ Sepal.Width, iris)),
               class = "latents_not_a_fit")
  centred <- quietly(lpa(iris, iris_vars, n_profiles = 2, n_starts = 2, seed = 1,
                         centering = "grand"))
  expect_error(get_scoring(centred), class = "latents_unsupported_scoring")
})

test_that("the profile and class fits' predict() is as it was", {
  fit <- iris_fit("diagonal_varying")
  expect_named(predict(fit, iris[1:3, ]), c("row", "profile", "posterior"))
  expect_named(predict(fit, iris[1:3, ], type = "density"), c("row", "log_density"))
})
