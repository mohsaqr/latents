# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# Posterior-mode estimation under Latent GOLD's Bayes constants,
# lca(prior = bayes_constants()) and lpa(prior = bayes_constants()). References:
#   Latent GOLD 6.1  nine Cluster models (equivalence/latentgold-bayes-constants,
#                    b01-b09): latent class, latent profile (VVI, EEI, VVV, EEE)
#                    and mixed models, with and without missing values, at the
#                    default constants and at others, and all constants 0; values
#                    from the write= files at full precision, stored in
#                    fixtures/bayes-constants-latentgold.json by
#                    fixtures/make-bayes-constants-latentgold.R.
#   BayesLCA         blca.em(), the posterior mode of a binary latent class model
#                    under Beta and Dirichlet priors: with delta = 1 + latent / K
#                    and Beta parameters 1 + (categorical / K) m, its prior is
#                    Latent GOLD's.
#   mclust           me() under its conjugate prior with shrinkage 0: for the
#                    structures VVI, EEI, EEE and VVV its covariance M-step is the
#                    variances constant's when the scale is that constant's
#                    pseudo-cases times the observed variances and the
#                    denominator's pseudo-cases equal (mclust fixes dof = d + 2).
# Tolerances were fixed before the comparisons: both sides stop when the log
# posterior moves by about 1e-12, so it is compared at 1e-8; the likelihood,
# the log prior and the parameters move along flat directions by more, and are
# compared at 1e-6.

lg_bayes <- reference_fixture("fixtures/bayes-constants-latentgold.json")

read_lg_data <- function(file) {
  utils::read.delim(reference_data(file.path("data", file)), na.strings = ".")
}

# latents' values in the fixture's long shape: quantity, class, indicator,
# indicator_2, category, value.
bayes_long <- function(fit, continuous, categorical, full) {
  row <- function(quantity, value, class = NA_integer_, indicator = NA_character_,
                  indicator_2 = NA_character_, category = NA_integer_) {
    data.frame(quantity = quantity, class = class, indicator = indicator,
               indicator_2 = indicator_2, category = category, value = value)
  }
  criteria <- get_results(fit, "information_criteria")
  sizes <- get_results(fit, "profile_probabilities")
  parts <- list(row("log_likelihood", criteria$log_likelihood),
                row("log_prior", criteria$log_prior),
                row("log_posterior", criteria$log_posterior),
                row("class_proportion", sizes$probability, class = sizes$profile))
  if (length(continuous) > 0L) {
    profiles <- get_results(fit, "profiles")
    parts <- c(parts, list(
      row("mean", profiles$mean, class = profiles$profile, indicator = profiles$indicator),
      row("variance", profiles$variance, class = profiles$profile,
          indicator = profiles$indicator, indicator_2 = profiles$indicator)))
    if (full) {
      covariances <- subset(get_results(fit, "covariances"),
                            match(indicator, continuous) < match(indicator_2, continuous))
      parts <- c(parts, list(row("covariance", covariances$covariance,
                                 class = covariances$profile, indicator = covariances$indicator,
                                 indicator_2 = covariances$indicator_2)))
    }
  }
  if (length(categorical) > 0L) {
    responses <- get_results(fit, "responses")
    parts <- c(parts, list(row("probability", responses$probability, class = responses$profile,
                               indicator = responses$indicator,
                               category = as.integer(responses$category))))
  }
  do.call(rbind, parts)
}

# One key per quantity, with latents' two classes renumbered as the reference's
# when the swapped class proportions are nearer.
bayes_keyed <- function(table, reference_sizes = NULL) {
  if (!is.null(reference_sizes)) {
    sizes <- table$value[table$quantity == "class_proportion"]
    if (max(abs(rev(sizes) - reference_sizes)) < max(abs(sizes - reference_sizes))) {
      table$class <- 3L - table$class
    }
  }
  data.frame(key = paste(table$quantity, table$class, table$indicator, table$indicator_2,
                         table$category, sep = "|"),
             quantity = table$quantity, value = table$value)
}

test_that("bayes_constants() reproduces Latent GOLD 6.1's posterior modes", {
  cases <- lg_bayes$cases
  invisible(lapply(seq_len(nrow(cases)), function(row) {
    case <- cases[row, ]
    data <- read_lg_data(case$data)
    dependents <- strsplit(case$dependents, " ")[[1L]]
    categorical <- if (nzchar(case$categorical)) strsplit(case$categorical, " ")[[1L]] else
      character()
    continuous <- setdiff(dependents, categorical)
    prior <- bayes_constants(case$latent, case$categorical_constant, case$variances)
    missing <- if (anyNA(data[dependents])) "fiml" else "error"
    fit <- if (length(continuous) == 0L) {
      lca(data, dependents, n_classes = 2L, prior = prior, missing = missing,
          n_starts = 10L, seed = 1L, tol = 1e-14, max_iter = 20000L)
    } else {
      lpa(data, dependents, n_profiles = 2L, categorical = categorical, model = case$structure,
          prior = prior, missing = missing, n_starts = 10L, seed = 1L, tol = 1e-14,
          max_iter = 20000L)
    }
    reference <- subset(lg_bayes$values, case == cases$case[row])
    reference_sizes <- subset(reference, quantity == "class_proportion")$value
    expected <- bayes_keyed(reference)
    actual <- bayes_keyed(bayes_long(fit, continuous, categorical,
                                     case$structure %in% c("VVV", "EEE")),
                          reference_sizes)
    covers <- c(if (length(continuous) == 0L) "lca()" else "lpa()", "bayes_constants()")
    label <- sprintf("%s (%s, constants %s/%s/%s)", cases$case[row],
                     if (length(continuous) == 0L) "latent class" else case$structure,
                     case$latent, case$categorical_constant, case$variances)
    expect_reference(subset(actual, quantity == "log_posterior", c("key", "value")),
                     subset(expected, quantity == "log_posterior", c("key", "value")),
                     reference = lg_bayes, covers = covers, key = "key",
                     quantity = paste("log posterior,", label), tolerance = 1e-8)
    expect_reference(subset(actual, quantity != "log_posterior", c("key", "value")),
                     subset(expected, quantity != "log_posterior", c("key", "value")),
                     reference = lg_bayes, covers = covers, key = "key",
                     quantity = paste("log likelihood, log prior and estimates,", label),
                     tolerance = 1e-6)
  }))
})

test_that("bayes_constants() on binary items is BayesLCA's posterior mode", {
  skip_if_not_installed("BayesLCA")
  set.seed(7)
  membership <- sample(1:2, 250, replace = TRUE, prob = c(0.6, 0.4))
  agree <- rbind(c(0.9, 0.8, 0.85, 0.2, 0.1, 0.99), c(0.2, 0.3, 0.1, 0.7, 0.8, 0.5))
  items <- as.data.frame(vapply(1:6, function(item) {
    1 + stats::rbinom(250, 1, 1 - agree[membership, item])
  }, numeric(250)))
  names(items) <- paste0("u", 1:6)
  latent <- 1.5
  categorical <- 2
  fit <- lca(items, names(items), n_classes = 2, prior = bayes_constants(latent, categorical, 0),
             n_starts = 10, seed = 1, tol = 1e-14, max_iter = 1e5)
  # Latent GOLD's category shares: the observed ones to the power 1.01.
  second <- colMeans(items == 2)
  share <- second^1.01 / (second^1.01 + (1 - second)^1.01)
  set.seed(1)
  reference <- BayesLCA::blca.em(
    as.matrix(items) - 1, 2,
    alpha = matrix(1 + categorical / 2 * share, 2, 6, byrow = TRUE),
    beta = matrix(1 + categorical / 2 * (1 - share), 2, 6, byrow = TRUE),
    delta = rep(1 + latent / 2, 2), restarts = 20, iter = 1e5, conv = 1e-14, verbose = FALSE)
  # BayesLCA's item probabilities are of the second category (the 1 of 0/1).
  ours <- subset(get_results(fit, "responses"), category == "2")
  sizes <- get_results(fit, "profile_probabilities")$probability
  order <- if (max(abs(rev(sizes) - reference$classprob)) < max(abs(sizes - reference$classprob)))
    2:1 else 1:2
  expected <- data.frame(key = c(paste0("class_", 1:2), sprintf("%s_%d", rep(names(items), each = 2),
                                                                   rep(1:2, 6))),
                         value = c(reference$classprob, as.vector(reference$itemprob)))
  actual <- data.frame(key = expected$key,
                       value = c(sizes[order],
                                 as.vector(vapply(names(items), function(item) {
                                   subset(ours, indicator == item)$probability[order]
                                 }, numeric(2)))))
  expect_reference(actual, expected, reference = "BayesLCA", covers = c("lca()", "bayes_constants()"),
                   key = "key", tolerance = 1e-6,
                   quantity = "class proportions and item probabilities at the posterior mode")
})

test_that("the variances constant's M-step is mclust's conjugate-prior M-step", {
  skip_if_not_installed("mclust")
  data <- read_lg_data("bayes-lg-lpa.dat")[c("y1", "y2", "y3")]
  y <- as.matrix(data)
  observed <- colMeans(sweep(y, 2, colMeans(y))^2)
  standardized <- sweep(sweep(y, 2, colMeans(y)), 2, sqrt(observed), "/")
  # mclust's denominators carry dof + 2 (VVI), dof + 1 (EEI), dof + d + 1
  # (EEE) and, with shrinkage 0 too, dof + d + 2 (VVV) pseudo-cases, with
  # dof = d + 2 = 5: the variances constant whose per-class (or shared) count
  # equals it, and the scale that count times the observed variances (the
  # structures ending in I take a single scale, so their data are
  # standardized to observed variances of 1).
  cases <- list(VVI = list(constant = 14, pseudo = 7, data = standardized),
                EEI = list(constant = 6, pseudo = 6, data = standardized),
                EEE = list(constant = 9, pseudo = 9, data = y),
                VVV = list(constant = 20, pseudo = 10, data = y))
  invisible(lapply(names(cases), function(structure) {
    case <- cases[[structure]]
    frame <- as.data.frame(case$data)
    fit <- lpa(frame, names(frame), n_profiles = 2, model = structure,
               prior = bayes_constants(0, 0, case$constant), n_starts = 5, seed = 1,
               tol = 1e-14, max_iter = 1e5)
    scale <- if (structure %in% c("VVI", "EEI")) case$pseudo else
      case$pseudo * diag(observed)
    # mclust's me() dispatches to an unqualified meVVI() etc., so the
    # structure's own function is called.
    reference <- getExportedValue("mclust", paste0("me", structure))(
      case$data, z = fit$subject_posteriors,
      prior = mclust::priorControl(shrinkage = 0, scale = scale),
      control = mclust::emControl(tol = c(1e-14, 1e-14), itmax = c(1e5, 1e5)))
    covariances <- if (structure %in% c("VVV", "EEE")) fit$covariances else
      array(apply(fit$variances, 1L, diag), c(3L, 3L, 2L))
    expect_reference(
      c(log_likelihood = fit$log_likelihood, proportion = as.vector(fit$profile_probabilities),
        mean = as.vector(fit$means), covariance = as.vector(covariances)),
      c(log_likelihood = reference$loglik, proportion = reference$parameters$pro,
        mean = as.vector(t(reference$parameters$mean)),
        covariance = as.vector(reference$parameters$variance$sigma)),
      reference = "mclust", covers = c("lpa()", "bayes_constants()"), tolerance = 1e-6,
      quantity = sprintf("%s fit under the variances constant %s (no prior on the proportions)",
                         structure, case$constant))
  }))
})
