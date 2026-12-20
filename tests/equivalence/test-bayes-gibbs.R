# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# Bayesian estimation by Gibbs sampling, lca(estimator = "bayes") and
# lpa(estimator = "bayes"). test-packages-bayes-gibbs.R holds the comparison
# with BayesLCA and the convergence diagnostics, test-bayes-constants.R the
# posterior-mode constants of Latent GOLD. Here:
#   Mplus 9.1.1   ESTIMATOR = BAYES on two latent class datasets and one latent
#                 profile dataset, with the same priors: Dirichlet(1, 1) class
#                 sizes; uniform response probabilities (Mplus's probit
#                 thresholds with a N(0, 1) prior); N(0, 100) means and
#                 IG(1, 1) variances. Posterior means within the Monte Carlo
#                 error of the two samplers; fixtures/make-bayes-gibbs-mplus.R.
#   recovery      data drawn in base R from known parameters, three seeds for
#                 each of the two models.
# Programs that do not fit the model: Latent GOLD has no posterior sampling
# (its Bayes constants give posterior modes, compared in test-bayes-constants.R).

bayes_data <- function(case) {
  utils::read.csv(reference_data(file.path("data", sprintf("bayes-gibbs-%s.csv", case))))
}
bayes_fit <- function(case) {
  data <- bayes_data(case)
  common <- list(data, names(data), 2, estimator = "bayes", n_chains = 4, n_iter = 6000, burn_in = 1000,
                 seed = 1)
  suppressMessages(if (identical(case, "lpa")) {
    do.call(lpa, c(common, list(mean_prior = c(0, 100), variance_prior = c(1, 1))))
  } else {
    do.call(lca, common)
  })
}
# One row per posterior quantity, keyed alike in the two programs.
keyed <- function(table) {
  table$cell <- ifelse(is.na(table$indicator), table$parameter,
                       ifelse(is.na(table$category), sprintf("%s %s", table$parameter, table$indicator),
                              sprintf("%s %s = %s", table$parameter, table$indicator, table$category)))
  table
}
# The reference's classes in the order of the fit's: the pairing with the
# smallest squared distance between the posterior means.
class_order <- function(ours, theirs) {
  cells <- intersect(ours$cell[ours$class == 1L], theirs$cell[theirs$class == 1L])
  wide <- \(table) vapply(1:2, \(class) {
    rows <- table[table$class == class, ]
    rows$mean[match(cells, rows$cell)]
  }, numeric(length(cells)))
  latents:::.multilpa_match_order(t(wide(ours)), t(wide(theirs)))
}

test_that("the posterior means and standard deviations agree with Mplus's Bayes estimator", {
  mplus <- reference_fixture("fixtures/bayes-gibbs-mplus.json")
  # The parameter table as each of its three accessors returns it: the fit is
  # sampled once and every accessor's table is compared with Mplus.
  accessors <- list("as.data.frame.latents_bayes()" = \(fit) as.data.frame(fit),
                    "summary.latents_bayes()" = \(fit) summary(fit),
                    "get_results.latents_bayes()" = \(fit) get_results(fit))
  cases <- expand.grid(accessor = names(accessors), case = c("lca-a", "lca-b", "lpa"),
                       stringsAsFactors = FALSE)
  fits <- lapply(stats::setNames(nm = unique(cases$case)), bayes_fit)
  invisible(Map(\(case, accessor) {
    covers <- c(if (identical(case, "lpa")) "lpa()" else "lca()", accessor)
    read_by <- if (identical(accessor, "as.data.frame.latents_bayes()")) "" else
      sprintf(", read by %s", accessor)
    ours <- keyed(accessors[[accessor]](fits[[case]]))
    theirs <- keyed(mplus$posterior[mplus$posterior$case == case, ])
    theirs$category <- as.character(theirs$category)
    order <- class_order(ours, theirs)
    theirs$class <- match(theirs$class, order)
    key <- \(table) sprintf("class %d, %s", table$class, table$cell)
    ours <- ours[match(key(theirs), key(ours)), ]
    expect_false(anyNA(ours$mean))
    ours_error <- ours$sd / sqrt(ours$ess)
    combined <- sqrt(ours_error^2 + theirs$mcse^2)
    # Two Monte Carlo estimates of one posterior mean, each divided by the
    # standard error of their difference: four standard errors.
    expect_reference(stats::setNames(ours$mean / combined, key(theirs)),
                     stats::setNames(theirs$mean / combined, key(theirs)),
                     reference = mplus, covers = covers, tolerance = 4, measure = "absolute",
                     quantity = sprintf("posterior means in Monte Carlo standard errors, dataset %s%s", case, read_by),
                     note = sprintf(paste(
                       "Seeded Monte Carlo: both values are divided by the Monte Carlo standard error of their",
                       "difference (ours: sd / sqrt(ess), 4 chains of 5000 kept draws; Mplus: batch means of",
                       "2 chains of 10000 kept draws), so the tolerance is four standard errors. The largest",
                       "standard error of a difference here is %.5f."), max(combined)))
    # A posterior standard deviation from m effective draws has the relative
    # standard error sqrt(1 / (2 m)); the smaller effective size of each
    # sampler over the quantities of this dataset bounds it.
    effective <- c(min(ours$ess), min((theirs$sd / theirs$mcse)^2))
    relative_error <- sqrt(sum(1 / (2 * effective)))
    expect_reference(stats::setNames(ours$sd, key(theirs)), stats::setNames(theirs$sd, key(theirs)),
                     reference = mplus, covers = covers, tolerance = 4 * relative_error, measure = "relative",
                     quantity = sprintf("posterior standard deviations, dataset %s%s", case, read_by),
                     note = sprintf(paste(
                       "Four relative Monte Carlo standard errors of a standard deviation, sqrt(1 / (2 m)) for",
                       "each sampler at its smallest effective size (ours %.0f, Mplus %.0f): 4 * %.4f."),
                       effective[[1L]], effective[[2L]], relative_error))
  }, cases$case, cases$accessor))
})

# ---- recovery -----------------------------------------------------------------

recovery_classes <- c(0.6, 0.4)
recovery_probabilities <- rbind(c(0.85, 0.8, 0.9, 0.75, 0.85, 0.8), c(0.15, 0.25, 0.1, 0.2, 0.3, 0.15))
recovery_means <- rbind(c(0, 1, -1), c(2.5, -1.5, 1.5))
recovery_variances <- rbind(c(1, 0.64, 1.44), c(2.25, 1, 0.81))
draw_classes <- function(n) sample(1:2, n, replace = TRUE, prob = recovery_classes)
draw_items <- function(seed, n) {
  set.seed(seed)
  class <- draw_classes(n)
  items <- (matrix(stats::runif(n * ncol(recovery_probabilities)), n) < recovery_probabilities[class, ]) + 0L
  stats::setNames(as.data.frame(items), sprintf("u%d", seq_len(ncol(items))))
}
draw_profiles <- function(seed, n) {
  set.seed(seed)
  class <- draw_classes(n)
  values <- recovery_means[class, ] +
    matrix(stats::rnorm(n * ncol(recovery_means)), n) * sqrt(recovery_variances[class, ])
  stats::setNames(as.data.frame(values), sprintf("y%d", seq_len(ncol(values))))
}
# The truth as a table with the fit's keys; the fit's classes are paired with
# the generating ones by the distance between the posterior means and the truth.
truth_table <- function(model) {
  sizes <- data.frame(parameter = "class_size", class = 1:2, indicator = NA_character_,
                      category = NA_character_, mean = recovery_classes)
  cell <- \(parameter, values, category) data.frame(
    parameter = parameter, class = rep(1:2, times = ncol(values)),
    indicator = rep(sprintf("%s%d", if (identical(model, "lca")) "u" else "y", seq_len(ncol(values))), each = 2L),
    category = category, mean = as.vector(values))
  keyed(rbind(sizes, if (identical(model, "lca")) {
    rbind(cell("response_probability", recovery_probabilities, "1"),
          cell("response_probability", 1 - recovery_probabilities, "0"))
  } else {
    rbind(cell("mean", recovery_means, NA_character_), cell("variance", recovery_variances, NA_character_))
  }))
}

test_that("the posterior means recover the parameters that generated the data", {
  n <- 1000L
  invisible(lapply(c("lca", "lpa"), \(model) {
    truth <- truth_table(model)
    invisible(lapply(c(501L, 502L, 503L), \(seed) {
      data <- if (identical(model, "lca")) draw_items(seed, n) else draw_profiles(seed, n)
      fit <- suppressMessages(do.call(model, list(data, names(data), 2, estimator = "bayes", n_chains = 2,
                                                  n_iter = 2500, burn_in = 500, seed = 1)))
      ours <- keyed(as.data.frame(fit))
      order <- class_order(ours, truth)
      expected <- truth
      expected$class <- match(expected$class, order)
      key <- \(table) sprintf("class %d, %s", table$class, table$cell)
      ours <- ours[match(key(expected), key(ours)), ]
      expect_false(anyNA(ours$mean))
      # The posterior standard deviation is the sampling error of the estimate
      # in this design (n = 1000, priors of one observation's weight).
      expect_reference(stats::setNames(ours$mean / ours$sd, key(expected)),
                       stats::setNames(expected$mean / ours$sd, key(expected)),
                       reference = sprintf("independent: recovery of a two-class latent %s model drawn in base R",
                                           if (identical(model, "lca")) "class" else "profile"),
                       covers = c(sprintf("%s()", model), "as.data.frame.latents_bayes()"),
                       tolerance = 4, measure = "absolute",
                       quantity = sprintf("posterior means in posterior standard deviations, %s, seed %d", model, seed),
                       note = sprintf(paste(
                         "Both values are divided by the posterior standard deviation, the standard error of the",
                         "design (n = %d; between %.4f and %.4f here), so the tolerance is four standard errors."),
                         n, min(ours$sd), max(ours$sd)))
    }))
  }))
})
