# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# Three results of a profile model that mclust computes from the same
# estimates or on the same rows:
#
#   mclust::dens()            the log density of held-out rows at the training
#                             estimates (the cross-validated log likelihood)
#   predict.Mclust()          posterior probabilities and modal profiles of new
#                             rows at latents' estimates
#   mclust::mclustBIC()       the number of profiles with the best BIC in
#                             bootstrap resamples
#
# These comparisons stood in tests/testthat/ (test-cross-validation.R,
# test-scoring-new-data.R, test-sensitivity-grid.R) with the tolerances they
# have here.

test_that("the held-out log density is mclust::dens()'s at the training estimates", {
  skip_without_reference("mclust")
  profiles <- latents:::.mixture_with_seed(101, {
    centers <- rbind(c(0, 0), c(6, 0), c(0, 6))
    data.frame(a = rnorm(150) + rep(centers[, 1], each = 50),
               b = rnorm(150) + rep(centers[, 2], each = 50))
  })
  training <- lpa(profiles[1:120, ], c("a", "b"), 3, model = "EEI", n_starts = 3, seed = 7)
  held <- profiles[121:150, ]
  parameters <- list(
    pro = drop(training$profile_probabilities), mean = t(training$means),
    variance = list(modelName = "EEI", d = 2L, G = 3L,
                    sigma = array(diag(training$variances[1L, ]), c(2L, 2L, 3L)),
                    Sigma = diag(training$variances[1L, ]),
                    scale = prod(training$variances[1L, ])^(1 / 2),
                    shape = training$variances[1L, ] /
                      prod(training$variances[1L, ])^(1 / 2)))
  reference <- sum(mclust::dens(as.matrix(held), modelName = "EEI",
                                parameters = parameters, logarithm = TRUE))
  expect_reference(latents:::.multilpa_holdout_log_likelihood(training, held), reference,
                   reference = "mclust", covers = "enumerate_classes()", tolerance = 1e-8,
                   measure = "relative",
                   quantity = "log density of 30 held-out rows at the estimates of 120 training rows",
                   note = "Package side: the internal held-out log likelihood (.multilpa_holdout_log_likelihood) behind enumerate_classes(cv =); reference: mclust::dens() given latents' estimates.")
})

# ---- Prediction on new rows ------------------------------------------------------

prediction_vars <- names(iris)[1:4]
prediction_structures <- list(
  diagonal_varying = list(),
  diagonal_equal = list(variance_model = "equal"),
  full_varying = list(covariance_model = "full"),
  full_equal = list(covariance_model = "full", variance_model = "equal"))

# latents' estimates as an object of class Mclust, so that predict.Mclust()
# scores new rows at them.
prediction_as_mclust <- function(fit, data) {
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

test_that("predict() on new rows is mclust's predict.Mclust() at the same estimates", {
  skip_without_reference("mclust")
  shuffled <- withr::with_seed(2, {
    rows <- iris[sample(nrow(iris)), ]
    rows[prediction_vars] <- rows[prediction_vars] + rnorm(4 * nrow(iris), sd = 0.2)
    rows
  })
  covers <- c("lpa()", "predict.multilpa()")
  invisible(lapply(names(prediction_structures), function(structure) {
    fit <- quietly(do.call(lpa, c(list(iris, prediction_vars, n_profiles = 3, n_starts = 4,
                                       seed = 1), prediction_structures[[structure]])))
    ours <- predict(fit, shuffled, type = "posterior")
    reference <- predict(prediction_as_mclust(fit, iris),
                         newdata = as.matrix(shuffled[prediction_vars]))
    probabilities <- unname(as.matrix(ours[grep("^probability_profile_", names(ours))]))
    # Probabilities, of order one at most: the difference is absolute.
    expect_reference(probabilities, unname(reference$z), reference = "mclust", covers = covers,
                     tolerance = 1e-10,
                     quantity = sprintf("posterior probabilities of 150 new rows, %s", structure))
    expect_reference(ours$profile, as.integer(reference$classification), reference = "mclust",
                     covers = covers, tolerance = 0,
                     quantity = sprintf("modal profile of 150 new rows, %s", structure))
  }))
})

# ---- The number of profiles BIC selects in resamples -----------------------------

# Twenty bootstrap resamples of two separated profiles, each fitted with one,
# two and three profiles by latents and by mclust. Computed once, on the first
# call, for the two tests below.
selection_cache <- new.env()
selection_study <- function() {
  if (!is.null(selection_cache$study)) return(selection_cache$study)
  data <- withr::with_seed(11, {
    data.frame(a = c(stats::rnorm(100L, -2), stats::rnorm(100L, 2)),
               b = c(stats::rnorm(100L, -1.5), stats::rnorm(100L, 1.5)))
  })
  draws <- withr::with_seed(20261214, {
    lapply(seq_len(20L), function(i) sample.int(200L, 200L, replace = TRUE))
  })
  seeds <- withr::with_seed(5L, {
    matrix(sample.int(.Machine$integer.max, length(draws) * 3L), nrow = length(draws), byrow = TRUE)
  })
  compared <- vapply(seq_along(draws), function(i) {
    resampled <- data[unique(draws[[i]]), , drop = FALSE]
    n <- nrow(resampled)
    reference <- mclust::mclustBIC(
      resampled, G = 1:3, modelNames = "EEI", verbose = FALSE,
      control = mclust::emControl(tol = c(1e-10, 1e-10)))
    reference_bic <- as.numeric(reference[, "EEI"])
    fits <- lapply(1:3, function(k) {
      lpa(resampled, c("a", "b"), n_profiles = k, model = "EEI", n_starts = 3L,
          seed = seeds[i, k])
    })
    ours <- vapply(fits, function(fit) fit$log_likelihood, numeric(1))
    parameters <- vapply(fits, function(fit) as.numeric(fit$n_parameters), numeric(1))
    # mclust's BIC is 2 logL - p log(n): the log likelihood it reached.
    theirs <- (reference_bic + parameters * log(n)) / 2
    our_bic <- -2 * ours + parameters * log(n)
    c(same = as.numeric(all(abs(ours - theirs) < 1e-4)),
      ours = which.min(our_bic), theirs = which.max(reference_bic),
      ours_one = ours[[1L]], theirs_one = theirs[[1L]])
  }, numeric(5))
  selection_cache$study <- list(data = data, draws = draws, compared = compared)
  selection_cache$study
}

test_that("BIC picks of resamples are mclust::mclustBIC()'s wherever both reach the same maxima", {
  skip_without_reference("mclust")
  compared <- selection_study()$compared
  resample <- sprintf("resample %d", seq_len(ncol(compared)))
  # One profile is closed form: the two likelihoods are one number, to the
  # 1e-6 the comparison had (mclust's is read back from its BIC).
  expect_reference(stats::setNames(compared["ours_one", ], resample),
                   stats::setNames(compared["theirs_one", ], resample), reference = "mclust",
                   covers = "lpa()", tolerance = 1e-6,
                   quantity = "log likelihood of one profile",
                   note = "mclust's log likelihood is taken from its BIC: (BIC + p log n) / 2.")
  same <- compared["same", ] == 1
  expect_gte(sum(same), ncol(compared) / 2)
  expect_reference(stats::setNames(compared["ours", same], resample[same]),
                   stats::setNames(compared["theirs", same], resample[same]), reference = "mclust",
                   covers = "lpa()", tolerance = 0,
                   quantity = "number of profiles with the best BIC, in the resamples where both programs reach the same maxima",
                   note = "A resample counts when the three log likelihoods of latents and mclust agree within 1e-4; the two programs start their searches differently and may stop at different local maxima.")
})

test_that("where every resample compares, the BIC counts of the resampled enumeration are mclust::mclustBIC()'s picks", {
  skip_without_reference("mclust")
  study <- selection_study()
  compared <- study$compared
  skip_if(!all(compared["same", ] == 1), "some resamples reached different maxima in mclust")
  grid <- enumerate_lpa(study$data, c("a", "b"), n_profiles = 1:3, model = "EEI",
                        n_starts = 3L, seed = 1L)
  table <- withr::with_seed(5L, {
    as.data.frame(latents:::.sensitivity_bootstrap_grid(
      grid, NULL, length(study$draws), NULL, NULL, NULL, 1L, draws = study$draws))
  })
  bic <- subset(table, criterion == "bic" & convention %in% c("individuals", NA))
  expect_reference(stats::setNames(bic$selected, sprintf("%d profiles", 1:3)),
                   stats::setNames(tabulate(compared["theirs", ], nbins = 3L),
                                   sprintf("%d profiles", 1:3)),
                   reference = "mclust", covers = "sensitivity()", tolerance = 0,
                   quantity = "resamples in which BIC selects each number of profiles",
                   note = "Package side: the internal bootstrap of an enumeration (.sensitivity_bootstrap_grid) behind sensitivity(), given the same resamples.")
})
