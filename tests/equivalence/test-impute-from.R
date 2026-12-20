# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# impute_from(): multiple imputation of missing indicator values from a fitted
# latent class or profile model (ledger row EST-10). References:
#   Latent GOLD 6.1   `outfile ... imputation=200 em` (every data set drawn from
#                     the ML estimates) and `imputation=200` (parameters from a
#                     nonparametric bootstrap refit) of six models (kit
#                     equivalence/impute-from): i1 (2 classes, 5 binary items),
#                     i2 (3 classes, 6 items of 2 and 3 categories, missing at
#                     random), i3 (3 profiles, 4 continuous indicators), i4 (2
#                     classes, 2 continuous and 3 categorical indicators), r1
#                     (datasets::airquality, 2 profiles) and r2
#                     (poLCA::election, 12 items of 4 categories, 3 classes).
#                     Its statistics are stored in
#                     fixtures/impute-from-latentgold.json by
#                     fixtures/make-impute-from-latentgold.R.
#   independent       the expectation of each statistic under the fitted
#                     parameters, written from the model's definition
#                     (helper-impute-from.R); and the recovery of a known
#                     population over simulated incomplete samples.
# The two programs draw with their own random numbers, so the imputed cells
# cannot be compared one by one: the statistics of helper-impute-from.R
# (shares of imputed categories, means and mean squares of imputed values, and
# their cross moments with the observed indicators) are compared as Monte
# Carlo estimates. Tolerances, fixed before the comparison: a mean of m data
# sets within four standard errors of the difference (both values are divided
# by that error, tolerance 4); the standard deviation of a statistic over the
# data sets within 4 sqrt(2 / m) on the log scale (four standard errors of the
# log ratio of two standard deviations of m values with kurtosis up to 5); the
# imputation model's log likelihood within half a unit of Latent GOLD's fourth
# decimal plus 1e-6 of its value, and its parameter count exactly.

latentgold_imputations <- reference_fixture("fixtures/impute-from-latentgold.json")
impute_covers <- c("impute_from()", "as.data.frame.latents_imputations()")
impute_m <- 200L
impute_cache <- new.env()

split_names <- function(text) if (is.na(text) || !nzchar(text)) character() else strsplit(text, ",", fixed = TRUE)[[1L]]

# One kit case: its data, the latents fit Latent GOLD's syntax states, and the
# statistics of latents' imputations in both modes.
impute_case <- function(name) {
  if (!is.null(impute_cache[[name]])) return(impute_cache[[name]])
  case <- latentgold_imputations$cases[latentgold_imputations$cases$case == name, ]
  data <- utils::read.delim(reference_data(sprintf("data/impute-from-%s.dat", name)), na.strings = ".")
  categorical <- split_names(case$categorical)
  continuous <- split_names(case$continuous)
  vars <- c(categorical, continuous)
  fit <- quietly(if (length(continuous) == 0L) {
    lca(data, vars, n_classes = case$classes, missing = "fiml", n_starts = 50L, seed = 1L,
        tol = 1e-12, max_iter = 20000L)
  } else {
    lpa(data, vars, n_profiles = case$classes, categorical = categorical, model = "VVI",
        missing = "fiml", n_starts = 50L, seed = 1L, tol = 1e-12, max_iter = 20000L)
  })
  statistics <- function(parameters, seed) {
    completed <- quietly(impute_from(fit, m = impute_m, parameters = parameters, seed = seed))
    stacked <- as.data.frame(completed)
    sets <- unname(split(stacked[vars], stacked$imputation))
    sets <- lapply(sets, function(set) as.data.frame(lapply(set, function(column) as.numeric(as.character(column)))))
    impute_statistics(sets, data, categorical, continuous)
  }
  result <- list(case = case, data = data, fit = fit, categorical = categorical, continuous = continuous,
                 em = statistics("estimates", 11L), boot = statistics("bootstrap", 12L))
  assign(name, result, envir = impute_cache)
  result
}

impute_reference <- function(name, mode) {
  rows <- latentgold_imputations$statistics
  rows[rows$case == name & rows$mode == mode, ]
}

impute_cases <- latentgold_imputations$cases$case

test_that("the imputation models are Latent GOLD's", {
  invisible(lapply(impute_cases, function(name) {
    one <- impute_case(name)
    expect_reference(one$fit$log_likelihood, one$case$log_likelihood, reference = latentgold_imputations,
                     covers = if (length(one$continuous) == 0L) "lca()" else "lpa()",
                     quantity = sprintf("log likelihood of the imputation model, %s", name),
                     tolerance = 5e-5 + 1e-6 * abs(one$case$log_likelihood))
    expect_reference(one$fit$n_parameters, one$case$n_parameters, reference = latentgold_imputations,
                     covers = if (length(one$continuous) == 0L) "lca()" else "lpa()",
                     quantity = sprintf("free parameters of the imputation model, %s", name), tolerance = 0)
  }))
})

# Two Monte Carlo means of one expectation, both divided by the standard error
# of their difference.
impute_in_errors <- function(ours, theirs) {
  stopifnot("the two sides have the same statistics" = identical(ours$statistic, theirs$statistic))
  error <- pmax(sqrt(ours$sd^2 / ours$m + theirs$sd^2 / theirs$m), 1e-12)
  list(actual = data.frame(statistic = ours$statistic, value = ours$mean / error),
       expected = data.frame(statistic = theirs$statistic, value = theirs$mean / error))
}

test_that("imputations from the estimates have the statistics of Latent GOLD's", {
  invisible(lapply(impute_cases, function(name) {
    one <- impute_case(name)
    theirs <- impute_reference(name, "em")
    theirs <- theirs[match(one$em$statistic, theirs$statistic), ]
    scaled <- impute_in_errors(one$em, theirs)
    expect_reference(scaled$actual, scaled$expected, reference = latentgold_imputations, covers = impute_covers,
                     key = "statistic", tolerance = 4,
                     quantity = sprintf("statistics of the imputed cells in Monte Carlo standard errors, parameters = \"estimates\", %s", name),
                     note = paste("Seeded Monte Carlo, 200 data sets on each side: both values are divided by the",
                                  "standard error of their difference, so the tolerance is four standard errors."))
  }))
})

test_that("imputations from the estimates have the expectation the model gives", {
  invisible(lapply(impute_cases, function(name) {
    one <- impute_case(name)
    fit <- one$fit
    probabilities <- lapply(stats::setNames(one$categorical, one$categorical), function(v) {
      block <- unname(as.matrix(fit$response_probabilities[[v]]))
      block[, order(as.numeric(as.character(fit$categorical_values[[v]]))), drop = FALSE]
    })
    names_continuous <- .multilpa_continuous_names(fit)
    moments <- function(matrix) {
      if (length(one$continuous) == 0L) return(NULL)
      out <- matrix[, match(one$continuous, names_continuous), drop = FALSE]
      colnames(out) <- one$continuous
      out
    }
    expected <- impute_expectation(one$data, as.vector(fit$profile_probabilities), probabilities,
                                   moments(fit$means), moments(fit$variances))
    stopifnot("the expectation has the statistics" = identical(names(expected), one$em$statistic))
    error <- pmax(one$em$sd / sqrt(one$em$m), 1e-12)
    expect_reference(data.frame(statistic = one$em$statistic, value = one$em$mean / error),
                     data.frame(statistic = one$em$statistic, value = unname(expected) / error),
                     reference = "independent: the expectation of each statistic under the fitted parameters, from the posterior of the classes given the observed values",
                     covers = impute_covers, key = "statistic", tolerance = 4,
                     quantity = sprintf("statistics of the imputed cells in Monte Carlo standard errors, parameters = \"estimates\", %s", name),
                     note = "Seeded Monte Carlo, 200 data sets: both values are divided by the standard error of the mean over the data sets.")
  }))
})

test_that("bootstrap imputations have the means and the spread of Latent GOLD's", {
  invisible(lapply(impute_cases, function(name) {
    one <- impute_case(name)
    theirs <- impute_reference(name, "boot")
    theirs <- theirs[match(one$boot$statistic, theirs$statistic), ]
    scaled <- impute_in_errors(one$boot, theirs)
    expect_reference(scaled$actual, scaled$expected, reference = latentgold_imputations, covers = impute_covers,
                     key = "statistic", tolerance = 4,
                     quantity = sprintf("statistics of the imputed cells in Monte Carlo standard errors, parameters = \"bootstrap\", %s", name),
                     note = paste("Seeded Monte Carlo, 200 data sets on each side: both values are divided by the",
                                  "standard error of their difference, so the tolerance is four standard errors."))
    expect_reference(data.frame(statistic = one$boot$statistic, value = log(one$boot$sd)),
                     data.frame(statistic = theirs$statistic, value = log(theirs$sd)),
                     reference = latentgold_imputations, covers = impute_covers, key = "statistic",
                     tolerance = 4 * sqrt(2 / impute_m),
                     quantity = sprintf("log standard deviation of each statistic over the bootstrap imputations, %s", name),
                     note = "Seeded Monte Carlo: four standard errors of the log ratio of two standard deviations of 200 values (kurtosis up to 5).")
    # The bootstrap carries the parameters' uncertainty: over the statistics its
    # spread is above that of the draws from the estimates.
    expect_gt(mean(log(one$boot$sd / pmax(one$em$sd, 1e-12))), 0)
  }))
})

# Recovery: samples from a known two-class model with values missing at
# random, imputed and analysed with complete-data estimators pooled by
# Rubin's rules.
test_that("pooled analyses of the imputations recover the population", {
  sizes <- c(0.55, 0.45)
  high <- rbind(c(0.85, 0.8, 0.9, 0.75, 0.8), c(0.2, 0.15, 0.25, 0.3, 0.1))
  # The population table of u1 by u2: the classes' tables mixed by their sizes.
  joint12 <- Reduce(`+`, lapply(seq_along(sizes), function(k) {
    sizes[[k]] * outer(c(1 - high[k, 1L], high[k, 1L]), c(1 - high[k, 2L], high[k, 2L]))
  }))
  truth <- c(proportion = sum(sizes * high[, 1L]),
             log_odds_ratio = log(joint12[1L, 1L] * joint12[2L, 2L] / (joint12[1L, 2L] * joint12[2L, 1L])))
  replications <- 200L
  m <- 10L
  n <- 500L
  one_sample <- function(seed) {
    set.seed(seed)
    class <- sample(2L, n, replace = TRUE, prob = sizes)
    data <- as.data.frame(vapply(seq_len(5L), function(j) as.integer(stats::runif(n) < high[class, j]), integer(n)))
    names(data) <- paste0("u", seq_len(5L))
    complete <- data
    # u1 is missing more often when u5 is 1 (at random given u5); u2 completely at random.
    data$u1[stats::runif(n) < ifelse(data$u5 == 1L, 0.5, 0.15)] <- NA
    data$u2[stats::runif(n) < 0.2] <- NA
    fit <- quietly(lca(data, names(data), n_classes = 2L, missing = "fiml", n_starts = 5L, seed = 1L))
    completed <- quietly(impute_from(fit, m = m, seed = seed))
    analysed <- vapply(completed, function(set) {
      u1 <- as.numeric(as.character(set$u1))
      u2 <- as.numeric(as.character(set$u2))
      share <- mean(u1)
      table <- table(factor(u1, 0:1), factor(u2, 0:1))
      c(share, share * (1 - share) / n,
        log(table[1L, 1L] * table[2L, 2L] / (table[1L, 2L] * table[2L, 1L])), sum(1 / table))
    }, numeric(4))
    pool <- function(estimates, variances) {
      between <- stats::var(estimates)
      total <- mean(variances) + (1 + 1 / m) * between
      df <- (m - 1) * (1 + mean(variances) / ((1 + 1 / m) * between))^2
      c(mean(estimates), sqrt(total), df)
    }
    c(pool(analysed[1L, ], analysed[2L, ]), pool(analysed[3L, ], analysed[4L, ]),
      mean(complete$u1[!is.na(data$u1)]))
  }
  results <- vapply(1000L + seq_len(replications), one_sample, numeric(7))
  summarise <- function(rows, target) {
    estimate <- results[rows[1L], ]
    error <- results[rows[2L], ]
    half <- stats::qt(0.975, results[rows[3L], ]) * error
    c(mean = mean(estimate), error = stats::sd(estimate) / sqrt(replications),
      coverage = mean(abs(estimate - target) <= half))
  }
  summaries <- list(proportion = summarise(1:3, truth[["proportion"]]),
                    log_odds_ratio = summarise(4:6, truth[["log_odds_ratio"]]))
  reference <- "independent: recovery of the population of a two-class model over 200 simulated samples with values missing at random"
  invisible(lapply(names(summaries), function(name) {
    summary <- summaries[[name]]
    expect_reference(summary[["mean"]] / summary[["error"]], truth[[name]] / summary[["error"]],
                     reference = reference, covers = impute_covers, tolerance = 4,
                     quantity = sprintf("mean pooled %s over the samples, in Monte Carlo standard errors", name),
                     note = "200 samples of n = 500, 10 imputations each; four Monte Carlo standard errors of the mean, fixed before the run.")
    expect_reference(summary[["coverage"]], 0.95, reference = reference, covers = impute_covers,
                     tolerance = 4 * sqrt(0.95 * 0.05 / replications),
                     quantity = sprintf("coverage of the pooled 95%% interval of the %s", name),
                     note = "Four binomial standard errors of a coverage of 0.95 over 200 samples, fixed before the run.")
  }))
  # The observed values of u1 alone are a biased sample: the imputation is
  # what removes the bias.
  observed_only <- results[7L, ]
  expect_gt(abs(mean(observed_only) - truth[["proportion"]]) / (stats::sd(observed_only) / sqrt(replications)), 4)
})
