# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# Comparisons of tests/testthat/test-scoring-new-data.R's models with other R packages. They are
# here because those packages are not in Suggests.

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
