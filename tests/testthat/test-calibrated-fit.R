# goodness_of_fit() and get_response_patterns() for fits beyond a plain
# lca(): membership covariates, two-level multilca() and lta() with
# categorical indicators (BEY-04). The formulas are checked against a hand
# computation from the fitted class-conditional response probabilities on
# three binary items (8 cells per occasion); poLCA is the independent
# reference for the covariate table. Kit: equivalence/calibrated-fit.

cf_items <- c("y1", "y2", "y3")
cf_truth <- rbind(c(0.85, 0.80, 0.75), c(0.20, 0.25, 0.30))
cf_draw_items <- function(class) {
  drawn <- lapply(seq_along(cf_items), function(j) {
    ifelse(stats::runif(length(class)) < cf_truth[class, j], "yes", "no")
  })
  as.data.frame(stats::setNames(drawn, cf_items), stringsAsFactors = FALSE)
}
cf_covariate_data <- withr::with_seed(11, {
  x <- stats::rnorm(300)
  class <- 1L + (stats::runif(300) < stats::plogis(-0.3 + x))
  cbind(data.frame(x = x), cf_draw_items(class))
})
cf_two_level_data <- withr::with_seed(12, {
  group <- rep(seq_len(40), each = 8)
  group_class <- sample.int(2, 40, replace = TRUE)[group]
  class <- 1L + (stats::runif(320) > c(0.8, 0.3)[group_class])
  cbind(data.frame(g = group), cf_draw_items(class))
})
cf_sequence_data <- withr::with_seed(13, {
  first <- sample.int(2, 150, replace = TRUE)
  second <- ifelse(stats::runif(150) < 0.8, first, 3L - first)
  third <- ifelse(stats::runif(150) < 0.8, second, 3L - second)
  long <- data.frame(id = rep(sprintf("u%03d", seq_len(150)), times = 3),
                     t = rep(seq_len(3), each = 150), stringsAsFactors = FALSE)
  long <- cbind(long, cf_draw_items(c(first, second, third)))
  # Rows in no particular order: the table is built by unit and occasion.
  long[sample.int(nrow(long)), ]
})

cf_plain <- suppressMessages(lca(cf_covariate_data, cf_items, n_classes = 2, n_starts = 3,
                                 seed = 1, tol = 1e-10))
cf_covariates <- suppressMessages(lca(cf_covariate_data, cf_items, n_classes = 2,
                                      profile_covariates = "x", n_starts = 3, seed = 1,
                                      tol = 1e-10))
cf_two_level <- suppressMessages(multilca(cf_two_level_data, cf_items, id = "g",
                                          n_profiles = 2, n_group_classes = 2,
                                          n_starts = 3, seed = 1, tol = 1e-10))
cf_sequences <- suppressMessages(lta(cf_sequence_data, cf_items, id = "id", time = "t",
                                     n_profiles = 2, categorical = cf_items,
                                     n_starts = 3, seed = 1, tol = 1e-10))

# The 8 cells of three binary items and their probability in each class,
# from the fit's response probabilities alone.
cf_cells <- function(fit) {
  grid <- expand.grid(lapply(fit$categorical_levels[cf_items], as.character),
                      stringsAsFactors = FALSE)
  by_class <- vapply(seq_len(fit$n_profiles), function(k) {
    per_item <- vapply(cf_items, function(item) {
      fit$response_probabilities[[match(item, fit$categorical)]][
        k, match(grid[[item]], fit$categorical_levels[[item]])]
    }, numeric(nrow(grid)))
    apply(per_item, 1L, prod)
  }, numeric(nrow(grid)))
  # Unnamed: the cells are identified by `pattern`, not by dimnames.
  list(pattern = do.call(paste, grid[cf_items]), by_class = unname(by_class))
}
cf_counts <- function(data, pattern) {
  as.vector(table(factor(do.call(paste, data[cf_items]), levels = pattern)))
}
# The four statistics over every cell of the table, empty cells included.
cf_hand <- function(observed, expected) {
  n <- sum(observed)
  seen <- observed > 0
  c(likelihood_ratio = 2 * sum(observed[seen] * log(observed[seen] / expected[seen])),
    pearson = sum((observed - expected)^2 / expected),
    cressie_read = 1.8 * sum(observed[seen] *
                               ((observed[seen] / expected[seen])^(2 / 3) - 1)),
    dissimilarity = sum(abs(observed - expected)) / (2 * n))
}
cf_values <- function(fit) {
  result <- as.data.frame(goodness_of_fit(fit))
  stats::setNames(result$value, result$statistic)
}
cf_expect_table <- function(fit, pattern, observed, expected) {
  expect_equal(sum(expected), sum(observed), tolerance = 1e-8)
  expect_equal(cf_values(fit), cf_hand(observed, expected), tolerance = 1e-8)
  patterns <- as.data.frame(get_response_patterns(fit))
  at <- match(patterns$pattern, pattern)
  expect_false(anyNA(at))
  expect_equal(patterns$observed, observed[at])
  expect_equal(patterns$expected, expected[at], tolerance = 1e-8)
  expect_equal(patterns$pearson, (observed[at] - expected[at])^2 / expected[at],
               tolerance = 1e-8)
  # Invariant: the listed cells' Pearson terms and the empty cells' expected
  # counts make up X2.
  expect_equal(sum(patterns$pearson) + sum(observed) - sum(patterns$expected),
               cf_values(fit)[["pearson"]], tolerance = 1e-8)
}

test_that("a covariate fit's table is the hand-computed table collapsed over the covariate", {
  cells <- cf_cells(cf_covariates)
  prior <- .multilpa_softmax(cf_covariates$profile_design[[1L]],
                             cf_covariates$profile_coefficients)
  expect_gt(stats::sd(prior[, 1L]), 0.01)
  expected <- drop(cells$by_class %*% colSums(prior))
  observed <- cf_counts(cf_covariate_data, cells$pattern)
  cf_expect_table(cf_covariates, cells$pattern, observed, expected)
  result <- as.data.frame(goodness_of_fit(cf_covariates))
  expect_true(all(is.na(result$df)))
  expect_true(all(is.na(result$p_value)))
})

test_that("the covariate table agrees with poLCA's Gsq and Chisq", {
  skip_if_not_installed("poLCA")
  coded <- cf_covariate_data
  coded[cf_items] <- lapply(coded[cf_items], \(v) as.integer(factor(v)))
  reference <- withr::with_seed(3, poLCA::poLCA(
    cbind(y1, y2, y3) ~ x, data = coded, nclass = 2, nrep = 5, tol = 1e-12,
    maxiter = 20000, verbose = FALSE))
  # Absolute tolerances, fixed in the kit README before the comparison.
  expect_lt(abs(reference$llik - cf_covariates$log_likelihood), 1e-5)
  values <- cf_values(cf_covariates)
  expect_lt(abs(values[["likelihood_ratio"]] - reference$Gsq), 1e-3)
  expect_lt(abs(values[["pearson"]] - reference$Chisq), 1e-3)
})

test_that("a two-level fit's table is the rows' table, marginal over the group classes", {
  cells <- cf_cells(cf_two_level)
  shares <- drop(cf_two_level$group_probabilities %*% cf_two_level$profile_probabilities)
  expect_equal(sum(shares), 1)
  expected <- nrow(cf_two_level_data) * drop(cells$by_class %*% shares)
  observed <- cf_counts(cf_two_level_data, cells$pattern)
  cf_expect_table(cf_two_level, cells$pattern, observed, expected)
  expect_true(all(is.na(as.data.frame(goodness_of_fit(cf_two_level))$p_value)))
})

test_that("a transition fit's table is the units' sequences, by a sum over the state paths", {
  fit <- cf_sequences
  cells <- cf_cells(fit)
  initial <- fit$initial_probabilities[1L, ]
  transition <- fit$transition_probabilities[, , 1L]
  # P(cells a, b, c at occasions 1, 2, 3): the forward recursion written out.
  triples <- expand.grid(a = seq_len(8), b = seq_len(8), c = seq_len(8))
  probability <- vapply(seq_len(nrow(triples)), function(row) {
    forward <- initial * cells$by_class[triples$a[row], ]
    forward <- drop(forward %*% transition) * cells$by_class[triples$b[row], ]
    forward <- drop(forward %*% transition) * cells$by_class[triples$c[row], ]
    sum(forward)
  }, numeric(1))
  expect_equal(sum(probability), 1, tolerance = 1e-10)
  ordered <- cf_sequence_data[order(cf_sequence_data$id, cf_sequence_data$t), ]
  cell_of <- match(do.call(paste, ordered[cf_items]), cells$pattern)
  by_unit <- matrix(cell_of, ncol = 3, byrow = TRUE)
  sequence <- (by_unit[, 1] - 1) + 8 * (by_unit[, 2] - 1) + 64 * (by_unit[, 3] - 1) + 1
  observed <- tabulate(sequence, nbins = 512)
  expected <- 150 * probability
  expect_equal(cf_values(fit), cf_hand(observed, expected), tolerance = 1e-8)
  patterns <- as.data.frame(get_response_patterns(fit))
  expect_identical(sum(patterns$observed), 150L)
  expect_equal(sort(patterns$expected), sort(expected[observed > 0]), tolerance = 1e-8)
  result <- as.data.frame(goodness_of_fit(fit))
  expect_equal(result$df[result$statistic == "pearson"], min(511, 150) - fit$n_parameters)
  expect_false(is.na(result$p_value[result$statistic == "pearson"]))
})

test_that("a plain lca() keeps its table, degrees of freedom and p-values", {
  expect_identical(.latents_pattern_kind(cf_plain), "single")
  cells <- cf_cells(cf_plain)
  expected <- 300 * drop(cells$by_class %*% drop(cf_plain$profile_probabilities))
  observed <- cf_counts(cf_covariate_data, cells$pattern)
  # Two classes on three binary items have 7 parameters for 7 independent
  # cells: the statistics are zero up to convergence, so a relative
  # comparison would compare noise. The expected counts carry the check, and
  # the statistics are compared on the absolute scale of the kit (1e-8).
  patterns <- as.data.frame(get_response_patterns(cf_plain))
  expect_equal(patterns$expected, expected[match(patterns$pattern, cells$pattern)],
               tolerance = 1e-8)
  expect_lt(max(abs(cf_values(cf_plain) - cf_hand(observed, expected))), 1e-8)
  result <- as.data.frame(goodness_of_fit(cf_plain))
  expect_equal(result$df[1:3], rep(7 - cf_plain$n_parameters, 3L))
  # The general tabulation gives the plain table when every row has one prior.
  general <- .latents_row_patterns(cf_plain)
  expect_equal(general, .latents_response_patterns(cf_plain, "goodness_of_fit"),
               tolerance = 1e-10)
})

test_that("the bootstrap draws and refits each kind of fit, reproducibly", {
  skip_on_cran()
  fits <- list(cf_covariates, cf_two_level, cf_sequences)
  invisible(lapply(fits, function(fit) {
    run <- function() {
      withCallingHandlers(
        as.data.frame(goodness_of_fit(fit, iter = 9, seed = 4, n_starts = 1)),
        latents_failed_replicates = function(w) invokeRestart("muffleWarning"))
    }
    first <- run()
    expect_identical(first, run())
    expect_true(all(first$n_valid >= 5 & first$n_valid <= 9))
    expect_true(all(first$bootstrap_p > 0 & first$bootstrap_p <= 1))
    expect_equal(first$bootstrap_se,
                 sqrt(first$bootstrap_p * (1 - first$bootstrap_p) / (first$n_valid + 1)))
  }))
})

test_that("fits whose cells are not one table are refused by class", {
  with_covariate <- cf_sequence_data
  with_covariate$z <- withr::with_seed(5, stats::rnorm(nrow(with_covariate)))
  covariate_lta <- suppressMessages(lta(
    with_covariate, cf_items, id = "id", time = "t", n_profiles = 2,
    categorical = cf_items, transition_covariates = "z", n_starts = 2, seed = 1))
  expect_error(goodness_of_fit(covariate_lta), class = "latents_unsupported_fit_statistic")
  expect_error(get_response_patterns(covariate_lta),
               class = "latents_unsupported_fit_statistic")
  expect_error(goodness_of_fit(cf_covariates, iter = 1), class = "latents_bad_argument")
  expect_error(goodness_of_fit(cf_two_level, seed = "a"), class = "latents_bad_argument")
  expect_error(goodness_of_fit(cf_covariate_data), class = "latents_not_a_fit")
})
