# The data frame a fit keeps: every column, every row, unchanged.

# More than 0.9 s under CRAN's settings: skipped there to keep the check within
# its time limit; it runs in CI and locally.
skip_on_cran()

kept_data <- function() {
  old_seed <- if (exists(".Random.seed", globalenv())) get(".Random.seed", globalenv())
  on.exit(if (!is.null(old_seed)) assign(".Random.seed", old_seed, globalenv()))
  set.seed(20261208)
  high <- rep(rep(c(FALSE, TRUE), each = 5), 24)
  item <- function() ifelse(stats::runif(240) < ifelse(high, 0.85, 0.15), 2L, 1L)
  data <- data.frame(
    person = rep(1:24, each = 10), occasion = rep(1:10, 24),
    a = item(), b = item(), c = item(), d = item(),
    y = stats::rnorm(240, ifelse(high, 3, 0)), z = stats::rnorm(240, ifelse(high, 3, 0)),
    # Not in any model, and named like columns the package writes.
    class = rep(1:2, 120), from = 2, to = 1L, level = "groups", course = "maths",
    when = as.Date("2023-11-07") + seq_len(240), stringsAsFactors = FALSE)
  data$a[3] <- NA
  data$course[7] <- NA
  data
}
items <- c("a", "b", "c", "d")
extra <- c("class", "from", "to", "level", "course", "when")

test_that("a multilca fit returns all the data it was given, with the classes", {
  data <- kept_data()
  evaluated <- 0L
  supply <- function() {
    evaluated <<- evaluated + 1L
    data
  }
  fit <- multilca(supply(), items, id = "person", time = "occasion", n_profiles = 2,
                  n_starts = 2, seed = 1, missing = "fiml")
  expect_identical(evaluated, 1L)
  expect_identical(get_results(fit, "data"), data)
  assigned <- get_results(fit, "assignments")
  expect_identical(assigned[names(data)], data)
  expect_identical(assigned$profile, fit$subject_profiles)
  expect_identical(assigned, get_results(fit, "assignments", data = data))
  expect_null(attr(assigned, "latents_data_columns"))
  expect_identical(get_results(fit, "all")$data, data)
})

test_that("labels are put into the class columns, never into the caller's", {
  data <- kept_data()
  fit <- multilca(data, items, id = "person", n_profiles = 2, n_starts = 2,
                  seed = 1, missing = "fiml") |>
    label_profiles(c("Low", "High")) |>
    label_groups(c("One", "Two"))
  expect_identical(get_results(fit, "data"), data)
  expect_identical(get_results(fit, "all")$data, data)
  lapply(list(get_results(fit, "assignments"),
              get_results(fit, "assignments", data = data)), function(assigned) {
    expect_identical(assigned[extra], data[extra])
    expect_setequal(assigned$profile, c("Low", "High"))
    expect_true(all(assigned$group_class %in% c("One", "Two")))
    expect_true(all(c("posterior_Low", "posterior_High") %in% names(assigned)))
  })
})

test_that("class columns of an earlier model are kept under another name", {
  data <- kept_data()
  data$profile <- 4L
  data$posterior_Low <- 9
  data$profile_data <- "earlier"
  fit <- label_profiles(multilca(data, items, id = "person", n_profiles = 2, n_starts = 2,
                                 seed = 1, missing = "fiml"), c("Low", "High"))
  expect_identical(get_results(fit, "data"), data)
  assigned <- get_results(fit, "assignments")
  expect_false(anyDuplicated(names(assigned)) > 0L)
  expect_identical(assigned$profile_data, data$profile_data)
  expect_identical(assigned$profile_data.1, data$profile)
  expect_identical(assigned$posterior_Low_data, data$posterior_Low)
  # Data the caller passes are the caller's choice, and the clash is an error.
  expect_error(get_results(fit, "assignments", data = data), class = "latents_bad_data")
})

test_that("every fitting verb keeps the data", {
  data <- kept_data()
  complete <- data
  complete$a[3] <- 1L
  continuous <- c("y", "z")
  fits <- suppressMessages(list(
    lpa = lpa(complete, continuous, 2, n_starts = 2, seed = 1),
    lca = lca(complete, items, 2, n_starts = 2, seed = 1),
    local = lca(complete, items, 2, n_starts = 2, seed = 1, local_dependence = "a:b"),
    known = lpa(complete, continuous, 2, known_class = "class", n_starts = 2, seed = 1),
    covariate = multilpa(complete, continuous, "person", 2, n_group_classes = 1,
                         profile_covariates = "class", n_starts = 2, seed = 1),
    staged = fit_staged(complete, continuous, "person", 2, n_starts = 2, seed = 1),
    transitions = lta(complete, continuous, "person", 2, "occasion", n_starts = 2, seed = 1)
  )) |> suppressWarnings(classes = c("latents_small_classes", "latents_boundary"))
  lapply(names(fits), function(name) {
    expect_identical(get_results(fits[[name]], "data"), complete, label = name)
    assigned <- get_results(fits[[name]], "assignments")
    expect_identical(assigned[names(complete)], complete, label = name)
  })
  expect_null(fits$staged$stage_one$data)
})

test_that("the other model families keep the data", {
  data <- kept_data()
  continuous <- c("y", "z")
  # The families' own warnings (boundary, working likelihood) are tested elsewhere.
  quiet <- function(fit) suppressWarnings(fit, classes = "warning")
  fits <- list(
    additive = quiet(multilpa(data, continuous, "person", family = "additive",
                              n_group_classes = 2, n_starts = 2, seed = 1)),
    cross = quiet(multilpa(data, continuous, "person", 2, 2, n_starts = 2, seed = 1,
                           family = "restricted_cross_level")),
    general = quiet(lta(data, continuous, "person", 2, "occasion", n_starts = 2, seed = 1,
                        transitions = "occasion")))
  lapply(names(fits), function(name) {
    expect_identical(get_results(fits[[name]], "data"), data, label = name)
    expect_identical(get_results(fits[[name]], "all")$data, data, label = name)
  })
  expect_identical(get_results(fits$general, "assignments")[names(data)], data)
})

test_that("a grid holds the data once and gives it to a candidate taken out", {
  data <- kept_data()
  grid <- suppressMessages(enumerate_classes(
    data, items, "person", n_profiles = 1:2, n_group_classes = 1:2,
    categorical = items, missing = "fiml", n_starts = 2, seed = 1))
  families <- suppressWarnings(enumerate_classes(
    data, c("y", "z"), "person", family = "additive", n_group_classes = 1:2,
    n_starts = 2, seed = 1), classes = "warning")
  covariate <- suppressMessages(enumerate_classes(
    data, c("y", "z"), "person", n_profiles = 2:3, n_group_classes = 1, model = "VVI",
    profile_covariates = "class", n_starts = 2, seed = 1))
  lapply(list(grid, families, covariate), function(current) {
    stored <- .subset2(current, "fits")
    expect_true(all(vapply(stored, function(fit) is.null(fit[["data"]]), logical(1))))
    expect_identical(names(current$fits), names(stored))
    # A candidate that could not be fitted (one profile, two group classes) stays empty.
    expect_identical(lapply(current$fits, is.null), lapply(stored, is.null))
    lapply(Filter(Negate(is.null), current$fits), function(fit) {
      expect_identical(get_results(fit, "data"), data)
    })
  })
  expect_identical(get_results(get_candidate(grid, 2, 2), "data"), data)
  expect_identical(get_results(get_candidate(grid, "classes2_groups1"), "data"), data)
  expect_identical(get_results(grid$classes2_groups2, "data"), data)
})

test_that("a tibble's class and a subset's row names do not reach the table", {
  data <- subset(kept_data(), occasion > 2)
  tibble <- structure(data, class = c("tbl_df", "tbl", "data.frame"))
  fit <- suppressMessages(lpa(tibble, c("y", "z"), 2, n_starts = 2, seed = 1))
  plain <- suppressMessages(lpa(data, c("y", "z"), 2, n_starts = 2, seed = 1))
  row.names(data) <- NULL
  expect_identical(get_results(fit, "data"), data)
  expect_identical(get_results(plain, "data"), data)
})

test_that("a fit saved before the data were kept still has its tables", {
  data <- kept_data()
  fit <- multilca(data, items, id = "person", time = "occasion", n_profiles = 2,
                  n_starts = 2, seed = 1, missing = "fiml")
  fit[["data"]] <- NULL
  model_columns <- c("person", "occasion", items)
  expect_identical(get_results(fit, "data"), data[model_columns])
  expect_identical(get_results(fit, "assignments")[model_columns], data[model_columns])
})
