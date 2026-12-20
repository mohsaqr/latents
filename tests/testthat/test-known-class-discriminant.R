# predict(type = "known_class"): the known class of a row from its indicators
# (R/known-class-methods.R, `.latents_known_classify()`).

skip_on_cran()

discriminant_data <- function(n = 300L, seed = 7L) {
  withr::with_seed(seed, {
    region <- sample(c("north", "south", "west"), n, replace = TRUE, prob = c(0.5, 0.3, 0.2))
    profile <- sample(1:2, n, replace = TRUE)
    centre <- c(north = 0, south = 2.5, west = -2)[region]
    data.frame(region = region,
               y1 = centre + c(-1, 1)[profile] + stats::rnorm(n, sd = 0.7),
               y2 = centre * 0.5 + c(1, -1)[profile] + stats::rnorm(n, sd = 0.7),
               y3 = stats::rnorm(n, mean = ifelse(region == "west", 1.5, 0)),
               stringsAsFactors = FALSE)
  })
}

discriminant_fit <- function(data, invariance = "none") {
  lpa(data, c("y1", "y2", "y3"), n_profiles = 2, known_class = "region",
      invariance = invariance, n_starts = 4, seed = 1)
}

# The rule from its definition, P(h | y) proportional to P(h) f_h(y), with
# f_h read through the released `type = "density"` by naming every row h.
discriminant_by_definition <- function(fit, data) {
  levels <- c("north", "south", "west")
  proportion <- as.numeric(table(factor(fit$known_class$values, levels))) /
    length(fit$known_class$values)
  joint <- vapply(seq_along(levels), function(h) {
    relabelled <- data
    relabelled$region <- levels[[h]]
    log(proportion[[h]]) + predict(fit, relabelled, type = "density")$log_density
  }, numeric(nrow(data)))
  weights <- exp(joint - apply(joint, 1L, max))
  weights / rowSums(weights)
}

test_that("the known class of a row is the fitted proportion times the class's density", {
  data <- discriminant_data()
  fit <- discriminant_fit(data)
  fresh <- discriminant_data(n = 60L, seed = 8L)
  predicted <- predict(fit, fresh[c("y1", "y2", "y3")], type = "known_class")
  expect_identical(names(predicted), c("row", "known_class", "posterior",
                                       "probability_north", "probability_south",
                                       "probability_west"))
  expect_identical(predicted$row, seq_len(60L))
  probabilities <- as.matrix(predicted[4:6])
  expect_equal(unname(probabilities), unname(discriminant_by_definition(fit, fresh)),
               tolerance = 1e-10)
  expect_equal(rowSums(probabilities), rep(1, 60L), tolerance = 1e-12, ignore_attr = TRUE)
  expect_identical(predicted$known_class,
                   c("north", "south", "west")[max.col(probabilities, ties.method = "first")])
  expect_equal(predicted$posterior, apply(probabilities, 1L, max))
  # The classes are separated: most new rows are put in their own.
  expect_gt(mean(predicted$known_class == fresh$region), 0.75)
  # The known-class column of `newdata` is not read.
  expect_identical(predict(fit, fresh, type = "known_class"), predicted)
})

test_that("the fitted rows are classified in the order of the data", {
  data <- discriminant_data()
  fit <- discriminant_fit(data, "means")
  fitted <- predict(fit, type = "known_class")
  expect_identical(nrow(fitted), nrow(data))
  expect_equal(fitted, predict(fit, data, type = "known_class"), tolerance = 1e-12)
})

test_that("under full invariance the indicators say nothing about the known class", {
  data <- discriminant_data()
  fit <- discriminant_fit(data, "full")
  predicted <- predict(fit, data[1:5, ], type = "known_class")
  proportion <- as.numeric(table(data$region)) / nrow(data)
  expect_equal(unname(as.matrix(predicted[4:6])), matrix(proportion, 5L, 3L, byrow = TRUE),
               tolerance = 1e-10)
})

test_that("known-class prediction refuses a bad type and data without the indicators", {
  data <- discriminant_data()
  fit <- discriminant_fit(data)
  expect_error(predict(fit, data, type = "region"), class = "latents_bad_argument")
  expect_error(predict(fit, data["region"], type = "known_class"), class = "latents_bad_data")
  # The other types still need the known-class column.
  expect_error(predict(fit, data[c("y1", "y2", "y3")]), class = "latents_bad_data")
})
