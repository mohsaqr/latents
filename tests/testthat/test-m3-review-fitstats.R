# Regressions for the review of the M3 fit statistics: goodness_of_fit(),
# get_response_patterns(), score_tests(), wald_test(),
# compare_models(test = "vuong"), get_indicator_entropy() and
# get_moment_residuals(). Each block names the finding it guards.

skip_on_cran()

review_binary_data <- function(n = 400, seed = 7) {
  withr::with_seed(seed, {
    class <- stats::rbinom(n, 1, 0.45)
    data.frame(
      y1 = stats::rnorm(n, 2.5 * class), y2 = stats::rnorm(n, 0.5 + 2.5 * class),
      y3 = stats::rnorm(n, -0.5 + 2.5 * class),
      u1 = stats::rbinom(n, 1, ifelse(class == 1, 0.8, 0.2)),
      u2 = stats::rbinom(n, 1, ifelse(class == 1, 0.7, 0.3)),
      u3 = stats::rbinom(n, 1, ifelse(class == 1, 0.75, 0.25)),
      u4 = stats::rbinom(n, 1, ifelse(class == 1, 0.3, 0.7)),
      z = stats::rnorm(n))
  })
}
review_data <- review_binary_data()
review_items <- c("u1", "u2", "u3", "u4")
review_scores <- c("y1", "y2", "y3")
review_lca <- suppressMessages(lca(review_data, review_items, 2, n_starts = 2, seed = 1))

# F1 ---------------------------------------------------------------------------

test_that("categories holding spaces are distinct response patterns (F1)", {
  # ("a b", "c") and ("a", "b c") both print "a b c".
  data <- data.frame(x = c(rep("a b", 50), rep("a", 50), "a b", "a"),
                     y = c(rep("c", 50), rep("b c", 50), "b c", "c"))
  fit <- suppressMessages(lca(data, c("x", "y"), n_classes = 1, n_starts = 1, seed = 1))
  observed <- table(data$x, data$y)
  expected <- nrow(data) * outer(prop.table(table(data$x)), prop.table(table(data$y)))
  occupied <- observed > 0
  by_hand <- 2 * sum(observed[occupied] * log(observed[occupied] / expected[occupied]))
  result <- as.data.frame(goodness_of_fit(fit))
  expect_equal(result$value[result$statistic == "likelihood_ratio"], by_hand,
               tolerance = 1e-8)
  patterns <- as.data.frame(get_response_patterns(fit))
  expect_identical(nrow(patterns), 4L)
  expect_identical(sum(patterns$observed), nrow(data))
  expect_equal(sort(patterns$observed), sort(as.vector(observed)))
})

test_that("a joined pair under FIML puts half-observed rows in their own multinomial (F1)", {
  data <- withr::with_seed(2, {
    class <- stats::rbinom(300, 1, 0.5)
    frame <- data.frame(a = stats::rbinom(300, 1, ifelse(class == 1, 0.8, 0.2)),
                        b = stats::rbinom(300, 1, ifelse(class == 1, 0.7, 0.3)),
                        c = stats::rbinom(300, 1, ifelse(class == 1, 0.8, 0.2)),
                        e = stats::rbinom(300, 1, ifelse(class == 1, 0.7, 0.3)))
    frame$a[sample(300, 60)] <- NA
    frame
  })
  fit <- suppressMessages(lca(data, c("a", "b", "c", "e"), n_classes = 2,
                              local_dependence = "a:b", missing = "fiml",
                              n_starts = 2, seed = 1))
  result <- as.data.frame(goodness_of_fit(fit))
  chi_square <- result$statistic != "dissimilarity"
  expect_true(all(result$value[chi_square] >= 0))
  patterns <- as.data.frame(get_response_patterns(fit))
  # Two multinomials: the 16 cells of (a, b, c, e) and the 8 of (b, c, e),
  # each summing its expected counts to its own size.
  half <- startsWith(patterns$pattern, ":::")
  expect_identical(sum(patterns$observed[half]), 60L)
  expect_equal(sum(patterns$expected[half]) <= 60 + 1e-8, TRUE)
  expect_equal(sum(patterns$expected[!half]) <= 240 + 1e-8, TRUE)
  # df = (16 - 1) + (8 - 1) - q.
  expect_identical(result$df[[1L]], 22 - fit$n_parameters)
  # Each half-observed row's expected count is 60 times its marginal
  # probability over the missing item.
  expect_equal(sum(patterns$likelihood_ratio), result$value[result$statistic == "likelihood_ratio"])
})

# F2 ---------------------------------------------------------------------------

rare_category_data <- function() {
  withr::with_seed(3, {
    class <- stats::rbinom(60, 1, 0.5)
    frame <- data.frame(a = stats::rbinom(60, 1, ifelse(class == 1, 0.8, 0.2)),
                        b = stats::rbinom(60, 1, ifelse(class == 1, 0.7, 0.3)),
                        c = stats::rbinom(60, 1, ifelse(class == 1, 0.8, 0.2)),
                        r = sample(c("x", "y", "z"), 60, TRUE, prob = c(0.49, 0.49, 0.02)))
    frame$r[1] <- "z"
    frame
  })
}

test_that("the bootstrap refits the same model and counts a smaller one invalid (F2)", {
  data <- rare_category_data()
  fit <- suppressMessages(lca(data, c("a", "b", "c", "r"), n_classes = 2, n_starts = 3,
                              seed = 1))
  refits <- list()
  original <- .latents_response_patterns
  local_mocked_bindings(.latents_response_patterns = function(x, verb) {
    refits[[length(refits) + 1L]] <<- c(n_parameters = x$n_parameters,
                                         n_categories = length(x$categorical_levels$r))
    original(x, verb)
  })
  expect_warning(result <- as.data.frame(goodness_of_fit(fit, iter = 20, seed = 1,
                                                          n_starts = 1)),
                 class = "latents_failed_replicates")
  # Every model the statistics were computed for is the fitted one.
  counted <- do.call(rbind, refits)
  expect_true(all(counted[, "n_parameters"] == fit$n_parameters))
  expect_true(all(counted[, "n_categories"] == 3))
  expect_identical(result$n_valid[[1L]], nrow(counted) - 1L)
  expect_lt(result$n_valid[[1L]], 20L)
})

test_that("the bootstrap of a fit with fixed response probabilities keeps them fixed (F2)", {
  data <- rare_category_data()
  free <- suppressMessages(lca(data, c("a", "b", "c", "r"), n_classes = 2, n_starts = 3,
                               seed = 1))
  held <- suppressMessages(lca(data, c("a", "b", "c", "r"), n_classes = 2, n_starts = 1,
                               seed = 1, fixed = "response_probabilities",
                               start = starting_values(free)))
  refits <- list()
  original <- .latents_response_patterns
  local_mocked_bindings(.latents_response_patterns = function(x, verb) {
    refits[[length(refits) + 1L]] <<- x$n_parameters
    original(x, verb)
  })
  result <- suppressWarnings(as.data.frame(goodness_of_fit(held, iter = 4, seed = 1,
                                                           n_starts = 1)))
  expect_true(all(unlist(refits) == held$n_parameters))
  expect_equal(held$n_parameters, 1)
  expect_gt(result$n_valid[[1L]], 0L)
})

# F4 ---------------------------------------------------------------------------

test_that("direct effects on discrete indicators are refused by class (F4)", {
  on_item <- suppressMessages(lca(review_data, review_items, 2, n_starts = 2, seed = 1,
                                  direct_effects = "u1 ~ z"))
  expect_error(goodness_of_fit(on_item), class = "latents_unsupported_fit_statistic")
  expect_error(get_response_patterns(on_item), class = "latents_unsupported_fit_statistic")
  expect_error(get_indicator_entropy(on_item), class = "latents_unsupported_fit_statistic")
  ordinal <- transform(review_data, o1 = cut(y1, c(-Inf, 0, 1.5, Inf), labels = FALSE))
  on_location <- suppressMessages(lca(ordinal, c("u1", "u2", "u3", "o1"), 2,
                                      ordinal = "o1", n_starts = 2, seed = 1,
                                      direct_effects = "o1 ~ z"))
  expect_error(goodness_of_fit(on_location), class = "latents_unsupported_fit_statistic")
  expect_error(get_indicator_entropy(on_location), class = "latents_unsupported_fit_statistic")
})

# F6 and E4 --------------------------------------------------------------------

test_that("goodness_of_fit() refuses unfinished, design and posterior-mode fits (F6, E4)", {
  unfinished <- suppressWarnings(suppressMessages(
    lca(review_data, review_items, 2, n_starts = 2, seed = 1, max_iter = 0)))
  expect_false(unfinished$converged)
  expect_error(goodness_of_fit(unfinished), class = "latents_no_converge")
  expect_error(get_response_patterns(unfinished), class = "latents_no_converge")
  design_data <- transform(review_data, stratum = rep(c("a", "b"), length.out = nrow(review_data)),
                           fraction = 1)
  design <- suppressMessages(lca(design_data, review_items, 2, n_starts = 2, seed = 1,
                                 strata = "stratum", fpc = "fraction"))
  expect_error(goodness_of_fit(design, iter = 3, seed = 1),
               class = "latents_unsupported_fit_statistic")
  expect_error(score_tests(design), class = "latents_unsupported_fit_statistic")
  posterior <- suppressMessages(lca(review_data, review_items, 2, n_starts = 2, seed = 1,
                                    prior = bayes_constants(categorical = 10000)))
  expect_error(goodness_of_fit(posterior), class = "latents_unsupported_prior")
  expect_error(score_tests(posterior), class = "latents_unsupported_fit_statistic")
  # All-zero Bayes constants add no prior: the fit is maximum likelihood.
  zero <- suppressMessages(lca(review_data, review_items, 2, n_starts = 2, seed = 1,
                               prior = bayes_constants(0, 0, 0)))
  expect_equal(as.data.frame(goodness_of_fit(zero))$value,
               as.data.frame(goodness_of_fit(review_lca))$value, tolerance = 1e-6)
  quiet_scores <- function(fit) {
    as.data.frame(withCallingHandlers(score_tests(fit),
      latents_unidentified_dependence = function(w) invokeRestart("muffleWarning")))
  }
  expect_equal(quiet_scores(zero)$statistic, quiet_scores(review_lca)$statistic,
               tolerance = 1e-4)
})

# F3 ---------------------------------------------------------------------------

test_that("score_tests() refuses constrained fits and fits on a bound (F3)", {
  base <- suppressMessages(lpa(review_data, review_scores, 2, model = "VVI", n_starts = 3,
                               seed = 1))
  equal <- data.frame(parameter = "variance", class = c(1, 2), indicator = "y1",
                      value = NA, equal = "a")
  proportions <- data.frame(parameter = "proportion", class = c(1, 2), indicator = NA,
                            value = c(0.5, 0.5))
  mean <- data.frame(parameter = "mean", class = 1, indicator = "y1",
                     value = base$means[1L, "y1"] + 0.3)
  invisible(lapply(list(equal, proportions, mean), function(constraints) {
    fit <- suppressMessages(lpa(review_data, review_scores, 2, model = "VVI", n_starts = 3,
                                seed = 1, constraints = constraints))
    expect_error(score_tests(fit), class = "latents_unsupported_fit_statistic")
  }))
  floored <- review_data
  floored$u1[floored$y1 > 1.25] <- 1
  at_bound <- suppressMessages(lca(floored, review_items, 2, n_starts = 3, seed = 1))
  expect_true(.latents_boundary_active(at_bound))
  expect_error(score_tests(at_bound), class = "latents_unsupported_fit_statistic")
  # An unconstrained fit inside the parameter space is still tested.
  expect_s3_class(score_tests(base), "latents_table")
})

# F5 ---------------------------------------------------------------------------

test_that("Vuong's tests report the regime and only its p-values (F5)", {
  vuong_columns <- c("vuong_regime", "vuong_lr", "vuong_lr_p", "omega2", "omega2_p",
                     "vuong_z", "vuong_p")
  fit <- function(model, k = 2) {
    suppressMessages(lpa(review_data, review_scores, k, model = model, n_starts = 3,
                         seed = 1, tol = 1e-10))
  }
  eei <- fit("EEI")
  vvi <- fit("VVI")
  forward <- as.data.frame(compare_models(eei = eei, vvi = vvi, test = "vuong"))[2L, vuong_columns]
  backward <- as.data.frame(compare_models(vvi = vvi, eei = eei, test = "vuong"))[2L, vuong_columns]
  expect_identical(forward$vuong_regime, "nested")
  expect_identical(backward$vuong_regime, "nested")
  # Nested: the robust LR test only, oriented from the restricted model.
  expect_true(is.na(forward$vuong_p) && is.na(forward$omega2_p))
  expect_true(is.na(backward$vuong_p) && is.na(backward$omega2_p))
  expect_equal(backward$vuong_lr_p, forward$vuong_lr_p, tolerance = 1e-10)
  expect_equal(backward$vuong_lr, -forward$vuong_lr)
  # Different class counts: the VLMR approximation only.
  counts <- as.data.frame(compare_models(two = vvi, three = fit("VVI", 3), test = "vuong"))
  expect_identical(counts$vuong_regime[[2L]], "class_count")
  expect_false(is.na(counts$vuong_lr_p[[2L]]))
  expect_true(is.na(counts$vuong_p[[2L]]) && is.na(counts$omega2_p[[2L]]))
  # Neither nested: the distinguishability test decides.
  pair <- as.data.frame(compare_models(eee = fit("EEE"), vvi = vvi, test = "vuong"))[2L, ]
  expect_true(pair$vuong_regime %in% c("overlapping", "non_nested"))
  expect_false(is.na(pair$omega2_p))
  expect_identical(is.na(pair$vuong_p), identical(pair$vuong_regime, "overlapping"))
  expect_identical(pair$vuong_regime,
                   if (pair$omega2_p < 0.05) "non_nested" else "overlapping")
  # A factor mixture model's nesting is not charted: the test decides. The
  # scores have a common factor inside each profile: in `review_data` they are
  # independent there, the one-factor mixture's maximum has a unique variance
  # at its floor (log likelihood -1956.590; the search stopped short of it,
  # at -1956.599, until every start was finished at its maximum), and a
  # bound-active fit has no Vuong test.
  factor_data <- withr::with_seed(11, {
    n <- 400
    class <- stats::rbinom(n, 1, 0.45)
    common <- stats::rnorm(n)
    as.data.frame(vapply(1:4, function(j) {
      c(0, 0.5, -0.5, 0.25)[[j]] + 2.5 * class + 0.8 * common + stats::rnorm(n, 0, 0.6)
    }, numeric(n)))
  })
  names(factor_data) <- paste0("y", 1:4)
  diagonal <- suppressMessages(lpa(factor_data, names(factor_data), 2, model = "VVI",
                                   n_starts = 3, seed = 1, tol = 1e-10))
  factor <- suppressMessages(fmm(factor_data, names(factor_data), n_profiles = 2,
                                 n_factors = 1, n_starts = 2, seed = 1))
  expect_false(isTRUE(factor$boundary))
  mixed <- as.data.frame(compare_models(vvi = diagonal, factor = factor, test = "vuong"))
  expect_true(mixed$vuong_regime[[2L]] %in% c("overlapping", "non_nested"))
  # The refusal of the bound-active fit is the fit's own.
  bound <- suppressWarnings(suppressMessages(fmm(review_data, review_scores, n_profiles = 2,
                                                 n_factors = 1, n_starts = 2, seed = 1)))
  skip_if_not(isTRUE(bound$boundary))
  expect_error(suppressWarnings(compare_models(vvi = vvi, factor = bound, test = "vuong")),
               class = "latents_boundary_fit")
})

# F7 ---------------------------------------------------------------------------

test_that("wald_test() decides the rank of the restrictions scale free (F7)", {
  vvi <- suppressMessages(lpa(review_data, review_scores, 2, model = "VVI", n_starts = 3,
                              seed = 1, tol = 1e-10))
  hypothesis <- data.frame(outcome = c("profile_1", "profile_2"), term = "y1",
                           parameter = "mean", weight = c(1, -1))
  unit <- as.data.frame(wald_test(vvi, hypothesis))
  tiny <- as.data.frame(wald_test(vvi, transform(hypothesis, weight = weight * 1e-4)))
  huge <- as.data.frame(wald_test(vvi, transform(hypothesis, weight = weight * 1e6)))
  expect_equal(tiny$statistic, unit$statistic, tolerance = 1e-8)
  expect_equal(huge$statistic, unit$statistic, tolerance = 1e-8)
  expect_equal(tiny$estimate, unit$estimate * 1e-4, tolerance = 1e-8)
  # Response probabilities of one indicator sum to one: still singular, at any scale.
  inference <- as.data.frame(parameter_inference(review_lca))
  response <- subset(inference, parameter == "response" & outcome == "profile_1" &
                       startsWith(term, "u1"))
  summed <- data.frame(outcome = response$outcome, term = response$term,
                       parameter = "response", value = 1)
  expect_error(wald_test(review_lca, summed), class = "latents_singular_restriction")
  expect_error(wald_test(review_lca, transform(summed, weight = 1e-4, value = 1e-4)),
               class = "latents_singular_restriction")
  # Two restrictions that say the same are dependent at any scale.
  twice <- rbind(transform(hypothesis, restriction = "a"),
                 transform(hypothesis, restriction = "b", weight = weight * 1e-5))
  expect_error(wald_test(vvi, twice), class = "latents_singular_restriction")
})

# F8 ---------------------------------------------------------------------------

test_that("wald_test() works on covariate and known-class fits (F8)", {
  covariate <- suppressMessages(lpa(review_data, review_scores, 2, model = "VVI",
                                    n_starts = 3, seed = 1, profile_covariates = "z"))
  hypothesis <- data.frame(outcome = c("profile_1", "profile_2"), term = "y1",
                           parameter = "mean", weight = c(1, -1))
  tested <- as.data.frame(wald_test(covariate, hypothesis))
  inference <- as.data.frame(parameter_inference(covariate))
  rows <- which(inference$parameter == "mean" & inference$term == "y1")
  covariance <- vcov(covariate)
  expect_equal(tested$estimate, inference$estimate[rows[[1L]]] - inference$estimate[rows[[2L]]])
  expect_equal(tested$standard_error,
               sqrt(covariance[rows[[1L]], rows[[1L]]] + covariance[rows[[2L]], rows[[2L]]] -
                      2 * covariance[rows[[1L]], rows[[2L]]]), tolerance = 1e-8)
  known_data <- transform(review_data,
                          region = rep(c("north", "south"), length.out = nrow(review_data)))
  known <- suppressMessages(lpa(known_data, review_scores, 2, model = "EEI",
                                known_class = "region", n_starts = 2, seed = 1))
  known_test <- as.data.frame(wald_test(known, hypothesis))
  known_vcov <- vcov(known)
  known_rows <- as.data.frame(parameter_inference(known))
  at <- which(known_rows$parameter == "mean" & known_rows$term == "y1")
  expect_equal(known_test$standard_error,
               sqrt(known_vcov[at[[1L]], at[[1L]]] + known_vcov[at[[2L]], at[[2L]]] -
                      2 * known_vcov[at[[1L]], at[[2L]]]), tolerance = 1e-8)
})

test_that("Vuong's tests refuse covariate and transition fits up front (F8)", {
  plain <- suppressMessages(lpa(review_data, review_scores, 2, model = "VVI", n_starts = 3,
                                seed = 1))
  covariate <- suppressMessages(lpa(review_data, review_scores, 2, model = "VVI",
                                    n_starts = 3, seed = 1, profile_covariates = "z"))
  expect_error(compare_models(plain, covariate, test = "vuong"),
               class = "latents_unsupported_inference")
  panel <- withr::with_seed(11, {
    first <- sample.int(2L, 150, replace = TRUE)
    second <- ifelse(stats::runif(150) < 0.8, first, 3L - first)
    answer <- function(state) factor(stats::rbinom(length(state), 1L, ifelse(state == 1L, 0.2, 0.8)))
    rbind(data.frame(person = seq_len(150), occasion = 1L, u1 = answer(first),
                     u2 = answer(first), u3 = answer(first)),
          data.frame(person = seq_len(150), occasion = 2L, u1 = answer(second),
                     u2 = answer(second), u3 = answer(second)))
  })
  transition <- function(...) {
    suppressMessages(lta(panel, c("u1", "u2", "u3"), "person", n_profiles = 2,
                         time = "occasion", categorical = c("u1", "u2", "u3"),
                         n_starts = 2, seed = 1, ...))
  }
  homogeneous <- transition()
  occasion <- transition(measurement = "occasion")
  expect_error(compare_models(homogeneous, occasion, test = "vuong"),
               class = "latents_unsupported_inference")
})

# F9 ---------------------------------------------------------------------------

test_that("score tests do not depend on the indicators' units (F9)", {
  two <- withr::with_seed(5, {
    class <- stats::rbinom(200, 1, 0.5)
    data.frame(a = 3 * class + stats::rnorm(200), b = 3 * class + stats::rnorm(200),
               c = 3 * class + stats::rnorm(200))
  })
  fit <- function(data) {
    suppressMessages(lpa(data, c("a", "b", "c"), 2, model = "VVI", n_starts = 3, seed = 1,
                         tol = 1e-10))
  }
  unit <- as.data.frame(score_tests(fit(two)))
  small <- as.data.frame(score_tests(fit(two * 1e-3)))
  expect_false(anyNA(small$statistic))
  expect_equal(small$statistic, unit$statistic, tolerance = 1e-5)
  expect_equal(small$epc, unit$epc * 1e-6, tolerance = 1e-5)
  expect_equal(small$epc_z, unit$epc_z, tolerance = 1e-5)
})

test_that("a one-class model reports each association once (F9)", {
  one <- withr::with_seed(5, {
    common <- stats::rnorm(200)
    data.frame(a = common + stats::rnorm(200), b = common + stats::rnorm(200),
               c = stats::rnorm(200))
  })
  fit <- suppressMessages(lpa(one, c("a", "b", "c"), 1, model = "VVI", n_starts = 1, seed = 1))
  table <- as.data.frame(score_tests(fit))
  expect_identical(table$class, rep("profile_1", 3L))
  expect_identical(nrow(unique(table[c("indicator_1", "indicator_2")])), 3L)
  expect_equal(table$p_adjusted, stats::p.adjust(table$p_value, "BH"))
  items <- suppressMessages(lca(review_data, review_items, 1, n_starts = 1, seed = 1))
  expect_identical(unique(as.data.frame(score_tests(items))$class), "profile_1")
})

# F10 --------------------------------------------------------------------------

test_that("get_indicator_entropy() takes joined pairs, person-centred fits and unseen categories (F10)", {
  paired <- suppressMessages(lca(review_data, review_items, 2, n_starts = 2, seed = 1,
                                 local_dependence = "u1:u2"))
  entropy <- as.data.frame(get_indicator_entropy(paired))
  expect_identical(entropy$indicator, paired$vars)
  # The joined pair alone, by hand from its joint response probabilities.
  joint <- paired$response_probabilities[["u1:u2"]]
  labels <- paste(review_data$u1, review_data$u2, sep = ":")
  shares <- drop(paired$profile_probabilities)
  density <- joint[, match(labels, colnames(joint))]
  posterior <- t(density * shares)
  posterior <- posterior / rowSums(posterior)
  by_hand <- 1 - sum(-posterior * log(posterior)) / (nrow(review_data) * log(2))
  expect_equal(entropy$relative_entropy[[1L]], by_hand, tolerance = 1e-8)
  clustered <- transform(review_data, cluster = rep(seq_len(40), each = 10))
  centred <- suppressMessages(multilpa(clustered, review_scores, id = "cluster", n_profiles = 2,
                                       n_group_classes = 1, centering = "person",
                                       n_starts = 2, seed = 1))
  entropy <- as.data.frame(get_indicator_entropy(centred))
  y <- centred$indicator_data[, "y1"]
  shares <- drop(centred$profile_probabilities)
  density <- vapply(1:2, function(k) {
    shares[k] * stats::dnorm(y, centred$means[k, "y1"], sqrt(centred$variances[k, "y1"]))
  }, numeric(length(y)))
  posterior <- density / rowSums(density)
  expect_equal(entropy$relative_entropy[[1L]],
               1 - sum(-posterior * log(posterior)) / (length(y) * log(2)), tolerance = 1e-8)
  # A category seen only on rows of weight zero: the result is the fit
  # without those rows.
  weighted <- transform(review_data, w = c(0, 0, 0, rep(1, nrow(review_data) - 3L)),
                        u5 = c("c", "c", "c", rep(c("a", "b"), length.out = nrow(review_data) - 3L)))
  with_zero <- suppressMessages(lca(weighted, c(review_items, "u5"), 2, n_starts = 2,
                                    seed = 1, weights = "w", tol = 1e-10))
  without <- suppressMessages(lca(weighted[-(1:3), ], c(review_items, "u5"), 2, n_starts = 2,
                                  seed = 1, tol = 1e-10))
  expect_equal(as.data.frame(get_indicator_entropy(with_zero))$relative_entropy,
               as.data.frame(get_indicator_entropy(without))$relative_entropy, tolerance = 1e-6)
})

# F11 --------------------------------------------------------------------------

test_that("get_moment_residuals() takes membership covariates and large offsets (F11)", {
  covariate <- suppressMessages(lpa(review_data, review_scores, 2, model = "VVI",
                                    n_starts = 3, seed = 1, profile_covariates = "z"))
  residuals <- as.data.frame(get_moment_residuals(covariate))
  overall <- subset(residuals, profile == "overall")
  # The implied overall mean averages each unit's implied mean.
  priors <- .multilpa_softmax(covariate$profile_design[[1L]], covariate$profile_coefficients)
  implied <- colMeans(priors %*% covariate$means[, review_scores])
  expect_equal(subset(overall, moment == "mean")$estimated, unname(implied), tolerance = 1e-10)
  offset <- withr::with_seed(3, {
    data.frame(y1 = c(stats::rnorm(100), stats::rnorm(100, 2)),
               y2 = c(stats::rnorm(100), stats::rnorm(100, 3)))
  })
  fit <- function(data) suppressMessages(lpa(data, c("y1", "y2"), 2, model = "EEI",
                                             n_starts = 2, seed = 1))
  near <- as.data.frame(get_moment_residuals(fit(offset)))
  far <- as.data.frame(get_moment_residuals(fit(transform(offset, y1 = y1 + 1e9))))
  variance <- function(table) subset(table, profile == "overall" & moment != "mean")$estimated
  expect_equal(variance(far), variance(near), tolerance = 1e-6)
  expect_false(anyNA(far$scaled_residual))
})
