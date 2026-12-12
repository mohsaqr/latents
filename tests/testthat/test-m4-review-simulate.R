# Regression tests of the review of simulate() and monte_carlo() (M4): each
# test states the defect it guards against and fails on the code reviewed.

m4_quiet <- function(expr) {
  withCallingHandlers(expr, warning = function(condition) invokeRestart("muffleWarning"))
}

# The first of two replication streams; the caller's generator is restored.
m4_stream <- function() .mc_streams(2L, 1L)[[1L]]

# Restore the caller's generator and state when the test ends.
m4_local_rng <- function(frame = parent.frame()) {
  kind <- RNGkind()
  withr::local_preserve_seed(.local_envir = frame)
  withr::defer(RNGkind(kind[[1L]], kind[[2L]], kind[[3L]]), envir = frame)
}

m4_profile_data <- function(n = 200L, seed = 5L) {
  set.seed(seed)
  class <- sample(1:2, n, replace = TRUE, prob = c(0.4, 0.6))
  means <- rbind(c(0, 0, 0), c(2.5, 2, 0.3))
  data <- as.data.frame(matrix(stats::rnorm(n * 3L), n) + means[class, ])
  names(data) <- c("y1", "y2", "y3")
  data
}

m4_population <- function(n = 200L) {
  m4_quiet(lpa(m4_profile_data(n), c("y1", "y2", "y3"), n_profiles = 2, model = "EEI",
               n_starts = 3, seed = 1))
}

# Persons in one of two states over `n_times` occasions, staying with
# probability 0.8.
m4_chain <- function(n_persons, n_times, seed = 1L) {
  set.seed(seed)
  moves <- matrix(stats::runif(n_persons * n_times) < 0.2, n_persons, n_times)
  moves[, 1L] <- stats::runif(n_persons) < 0.5
  states <- 1L + t(apply(moves, 1L, cumsum)) %% 2L
  as.vector(t(states))
}

m4_transition_data <- function(n_persons = 150L, n_times = 4L, seed = 1L) {
  state <- m4_chain(n_persons, n_times, seed)
  n <- length(state)
  data.frame(id = rep(seq_len(n_persons), each = n_times),
             time = rep(seq_len(n_times), n_persons),
             y1 = stats::rnorm(n, c(0, 3)[state]), y2 = stats::rnorm(n, c(0, 2)[state]))
}

test_that("a general transition model draws each categorical item from its own block (1)", {
  state <- m4_chain(200L, 3L)
  n <- length(state)
  data <- data.frame(id = rep(seq_len(200L), each = 3L), time = rep(1:3, 200L),
                     u1 = stats::rbinom(n, 1L, c(0.05, 0.95)[state]),
                     u2 = ifelse(stats::runif(n) < c(0.8, 0.1)[state], "a",
                                 ifelse(stats::runif(n) < 0.5, "b", "c")),
                     u3 = stats::rbinom(n, 1L, c(0.9, 0.1)[state]))
  fit <- m4_quiet(lta(data, c("u1", "u2", "u3"), "id", 2, "time",
                      categorical = c("u3", "u2", "u1"), transitions = "occasion",
                      n_starts = 3, seed = 1))
  # The items are stored in the order of their blocks, codes and levels.
  expect_identical(fit$categorical, names(fit$categorical_levels))
  expect_identical(fit$categorical, colnames(fit$codes) %||% fit$categorical)
  drawn <- simulate(fit, nsim = 20, seed = 1)
  fitted <- fit$measurement[[1L]]$response_probabilities
  names(fitted) <- fit$categorical
  simulated <- function(item, value) {
    as.vector(tapply(as.character(drawn[[item]]) == value, drawn$true_class, mean))
  }
  expect_equal(simulated("u1", "1"), fitted$u1[, 2L], tolerance = 0.03)
  expect_equal(simulated("u3", "1"), fitted$u3[, 2L], tolerance = 0.03)
  expect_equal(simulated("u2", "a"), fitted$u2[, 1L], tolerance = 0.03)
})

test_that("monte_carlo() refits the specification it was given, or refuses (2)", {
  population <- m4_population()
  fixed <- m4_quiet(lpa(population$data, c("y1", "y2", "y3"), 2, model = "EEI",
                        start = starting_values(population), fixed = "means"))
  study <- m4_quiet(monte_carlo(population, n = 150, reps = 2, seed = 1, analysis = fixed))
  # Means held fixed stay fixed: the refits have the fit's four parameters.
  expect_identical(get_candidates(study)$n_parameters, rep(as.integer(fixed$n_parameters), 2L))
  expect_error(monte_carlo(population, reps = 2, analysis = fixed, n_classes = 3),
               class = "latents_unsupported_simulation")
  # A sampling design is not a property of a simulated data set.
  data <- population$data
  data$weight <- rep(c(0.5, 1.5), length.out = nrow(data))
  data$stratum <- rep(c("a", "b"), each = nrow(data) / 2)
  designed <- m4_quiet(lpa(data, c("y1", "y2", "y3"), 2, model = "EEI", n_starts = 2,
                           seed = 1, weights = "weight", strata = "stratum"))
  expect_error(monte_carlo(designed, reps = 2), class = "latents_unsupported_simulation")
  # A staged fit is not refitted in one step.
  set.seed(2)
  group <- rep(seq_len(40L), each = 6L)
  kind <- rep(sample(1:2, 40L, replace = TRUE), each = 6L)
  class <- 1L + (stats::runif(240L) < c(0.2, 0.8)[kind])
  nested <- data.frame(id = group, y1 = stats::rnorm(240L, c(0, 3)[class]),
                       y2 = stats::rnorm(240L, c(0, 2)[class]),
                       x = stats::rnorm(240L), weight = rep(stats::runif(40L, 0.5, 2), each = 6L))
  staged <- m4_quiet(fit_staged(nested, c("y1", "y2"), "id", n_profiles = 2,
                                n_group_classes = 2, n_starts = 2, seed = 1))
  expect_error(monte_carlo(staged, reps = 2), class = "latents_unsupported_simulation")
  # The sampling weights of a covariate model are part of its refit.
  weighted <- m4_quiet(multilpa(nested, c("y1", "y2"), "id", n_profiles = 2,
                                n_group_classes = 1, profile_covariates = "x",
                                weights = "weight", n_starts = 2, seed = 1))
  design <- .latents_simulate_design(weighted)
  refit <- m4_quiet(.mc_refitter(weighted, 2L, FALSE, NULL, NULL, NULL, design)(design))
  expect_identical(refit$weights, "weight")
  expect_equal(refit$log_likelihood, weighted$log_likelihood, tolerance = 1e-6)
})

test_that("lrt takes a restriction and selection one set of indicators (3)", {
  population <- m4_population()
  data <- population$data
  fixed <- m4_quiet(lpa(data, c("y1", "y2", "y3"), 2, model = "EEI",
                        start = starting_values(population), fixed = "means"))
  # Fewer parameters, but a conditional likelihood: not a restriction.
  expect_error(monte_carlo(population, reps = 2, lrt = c("fixed", "full"),
                           analysis = list(fixed = fixed, full = population)),
               class = "latents_bad_nesting")
  two <- m4_quiet(lpa(data, c("y1", "y2"), 2, model = "EEI", n_starts = 2, seed = 1))
  expect_error(monte_carlo(population, reps = 2, analysis = list(two = two, three = population)),
               class = "latents_bad_argument")
  data$z <- stats::rnorm(nrow(data))
  other <- m4_quiet(lpa(data, c("y1", "z"), 2, model = "EEI", n_starts = 2, seed = 1))
  expect_error(monte_carlo(population, reps = 2, analysis = other),
               class = "latents_bad_argument")
})

test_that("a model with another number of classes has no population values (4)", {
  population <- m4_population()
  one <- m4_quiet(lpa(population$data, c("y1", "y2", "y3"), 1, model = "EEI",
                      n_starts = 1, seed = 1))
  study <- m4_quiet(monte_carlo(population, n = 150, reps = 3, seed = 1, analysis = one))
  parameters <- as.data.frame(study)
  expect_false(any(parameters$aligned))
  expect_true(all(is.na(parameters$population)))
  expect_true(all(is.na(parameters$bias)))
  expect_true(all(is.na(parameters$mse)))
  expect_true(all(is.na(parameters$coverage)))
  expect_true(all(is.finite(parameters$average)))
  expect_true(all(is.finite(parameters$sd)))
})

test_that("a renamed class never carries a reference-coded parameter (5)", {
  set.seed(3)
  n <- 400L
  x <- stats::rnorm(n)
  class <- 1L + (stats::runif(n) < stats::plogis(-0.3 + 1.2 * x))
  data <- data.frame(id = rep(seq_len(n / 4L), each = 4L), x = x,
                     y1 = stats::rnorm(n, c(0, 3)[class]), y2 = stats::rnorm(n, c(0, 2)[class]))
  fit <- m4_quiet(multilpa(data, c("y1", "y2"), "id", n_profiles = 2, n_group_classes = 1,
                           profile_covariates = "x", n_starts = 2, seed = 1))
  modal <- .mc_modal_classes(fit)
  # A data set whose true classes are the fit's, numbered the other way.
  drawn <- list(data = data, class = 3L - modal, group_class = NULL)
  model <- list(name = "analysis", n_classes = 2L, population_structure = TRUE,
                refit = function(data) fit)
  truth <- list(n_classes = 2L, n_group_classes = 1L, drawn = TRUE)
  result <- m4_quiet(.mc_fit_one(model, drawn, truth, 0.95, 1L))
  expect_identical(result$row$permutation, "2 1")
  expect_true(result$row$relabelled)
  estimates <- result$estimates
  # The membership logits against the last class are left out, not renamed.
  expect_false(any(estimates$parameter == "coefficient"))
  first <- subset(estimates, outcome == "profile_1" & term == "y1" & parameter == "mean")
  expect_equal(first$estimate, unname(fit$means[2L, "y1"]))
  own <- m4_quiet(.mc_fit_one(model, list(data = data, class = modal, group_class = NULL),
                              truth, 0.95, 1L))
  expect_false(own$row$relabelled)
  expect_true(any(own$estimates$parameter == "coefficient"))
  expect_true(all(own$estimates$reference_coded[own$estimates$parameter == "coefficient"]))
  # A class's own probabilities are renamed with it; a logit is not.
  expect_identical(
    .mc_reference_coded(data.frame(parameter = c("transition_probability", "mean", "logit"))),
    c(FALSE, FALSE, TRUE))
})

test_that("transition studies key every label and stack every family (6, 7, 12)", {
  data <- m4_transition_data()
  homogeneous <- m4_quiet(lta(data, c("y1", "y2"), "id", 2, "time", n_starts = 2, seed = 1))
  general <- m4_quiet(lta(data, c("y1", "y2"), "id", 2, "time", transitions = "occasion",
                          n_starts = 2, seed = 1))
  second <- m4_quiet(lta(data, c("y1", "y2"), "id", 2, "time", order = 2, n_starts = 2,
                         seed = 1))
  study <- m4_quiet(monte_carlo(second, reps = 2, seed = 1))
  parameters <- as.data.frame(study)
  # The previous state tells the second-order transitions apart.
  expect_true(all(parameters$n_estimates <= 2L))
  expect_identical(sum(parameters$block == "transition2"), 4L)
  expect_false(anyNA(subset(parameters, block == "transition2")$previous))
  # The measurement coefficients of a general model are rows too.
  measurement <- subset(parameters, block == "measurement")
  expect_identical(nrow(measurement), 8L)
  means <- subset(measurement, startsWith(term, "mean."))
  expect_equal(means$population[order(means$term)],
               as.vector(t(second$measurement[[1L]]$means)), ignore_attr = TRUE)
  # A homogeneous and a general model in one study: their tables differ.
  mixed <- m4_quiet(monte_carlo(homogeneous, reps = 2, seed = 1,
                                analysis = list(homogeneous = homogeneous, general = general)))
  expect_setequal(unique(as.data.frame(mixed)$model), c("homogeneous", "general"))
  expect_identical(nrow(get_candidates(mixed)), 4L)
  # The directly read values are the parameter table's own estimates.
  table <- as.data.frame(m4_quiet(parameter_inference(general)))
  values <- .mc_label_frame(.mc_lta_values(general))
  expect_equal(values$estimate[match(.mc_label_frame(table)$key, values$key)],
               table$estimate)
})

test_that("the population values are the generating model's own (8, 12)", {
  population <- m4_population()
  reference <- .mc_population_table(population)
  table <- .mc_label_frame(as.data.frame(m4_quiet(parameter_inference(population))))
  expect_identical(reference$key, table$key)
  expect_equal(reference$estimate, table$estimate)
  # A category too rare to appear in any sample still has its value.
  set.seed(8)
  design <- data.frame(u1 = sample(c("a", "b", "c"), 60, replace = TRUE),
                       u2 = sample(c("a", "b"), 60, replace = TRUE),
                       u3 = sample(c("a", "b"), 60, replace = TRUE))
  rare <- m4_quiet(lca(design, c("u1", "u2", "u3"), n_classes = 2, max_iter = 0,
                       start = list(
                         response_probabilities = list(
                           u1 = rbind(c(0.8, 0.1999, 0.0001), c(0.2, 0.7999, 0.0001)),
                           u2 = rbind(c(0.9, 0.1), c(0.2, 0.8)),
                           u3 = rbind(c(0.8, 0.2), c(0.1, 0.9))),
                         profile_probabilities = rbind(c(0.5, 0.5)),
                         group_probabilities = 1)))
  values <- .mc_population_table(rare)
  expect_false(anyNA(values$estimate))
  expect_true(any(abs(values$estimate - 0.0001) < 1e-12))
  # A transition model at its values: the coefficients it holds, not a refit's.
  data <- m4_transition_data()
  given <- m4_quiet(lta(data, c("y1", "y2"), "id", 2, "time", transitions = "occasion",
                        max_iter = 0, seed = 1))
  values <- .mc_population_table(given)
  initial <- .lta_theta(given)[startsWith(.lta_names(given), "initial.")]
  expect_equal(values$estimate[values$block == "initial"], unname(initial))
  # A mean the population holds fixed is a known value of a model that frees it.
  fixed <- m4_quiet(lpa(population$data, c("y1", "y2", "y3"), 2, model = "EEI",
                        start = starting_values(population), fixed = "means"))
  study <- m4_quiet(monte_carlo(fixed, n = 150, reps = 2, seed = 1, analysis = population))
  means <- subset(as.data.frame(study), parameter == "mean")
  expect_identical(nrow(means), 6L)
  expect_equal(means$population[order(means$outcome, means$term)],
               as.vector(t(fixed$means)), ignore_attr = TRUE)
})

test_that("a draw is on the scale of the data the model was fitted to (9)", {
  set.seed(1)
  n <- 300L
  class <- sample(1:2, n, replace = TRUE)
  data <- data.frame(id = rep(seq_len(n / 3L), each = 3L),
                     y1 = stats::rnorm(n, c(0, 300)[class], 50),
                     y2 = stats::rnorm(n, c(10, 14)[class], 1))
  fit <- m4_quiet(lpa(data, c("y1", "y2"), 2, scaling = "grand", centering = "grand",
                      n_starts = 2, seed = 1))
  drawn <- simulate(fit, nsim = 10, seed = 1)
  expect_equal(mean(drawn$y1), mean(data$y1), tolerance = 0.05)
  expect_equal(stats::sd(drawn$y1), stats::sd(data$y1), tolerance = 0.05)
  expect_equal(stats::sd(drawn$y2), stats::sd(data$y2), tolerance = 0.05)
  # Scaled as the fit scaled its data, the draw has the model's own moments.
  scaled <- (drawn$y1 - fit$centering_offsets[1L, "y1"]) / fit$scaling_factors[1L, "y1"]
  expect_equal(as.vector(tapply(scaled, drawn$true_class, mean)), unname(fit$means[, "y1"]),
               tolerance = 0.05)
  person <- m4_quiet(multilpa(data, c("y1", "y2"), "id", n_profiles = 2, n_group_classes = 1,
                              centering = "person", n_starts = 2, seed = 1))
  expect_error(simulate(person), class = "latents_unsupported_simulation")
  expect_error(monte_carlo(person, reps = 2), class = "latents_unsupported_simulation")
})

test_that("every statistic has its own count and denominator (10)", {
  estimates <- data.frame(
    replication = 1:4, model = "analysis", level = "measurement", outcome = "profile_1",
    term = "y1", parameter = "mean", estimate = c(1, 2, 3, NA),
    standard_error = c(0.5, NA, NA, NA), p_value = c(0.01, NA, NA, NA),
    conf_low = c(0, NA, NA, NA), conf_high = c(2, NA, NA, NA),
    key = "k", reference_coded = FALSE, aligned = TRUE, stringsAsFactors = FALSE)
  attr(estimates, "labels") <- c("level", "outcome", "term", "parameter")
  models <- list(analysis = list(population_structure = TRUE))
  candidates <- data.frame(model = "analysis", inference = TRUE, relabelled = FALSE)
  reference <- data.frame(key = "k", estimate = 1.5)
  row <- .mc_parameters(estimates, reference, models, candidates, alpha = 0.05)
  expect_identical(row$n_estimates, 3L)
  expect_identical(row$n_se, 1L)
  expect_identical(row$n_tests, 1L)
  expect_equal(row$power, 1)
  expect_equal(row$average, 2)
  expect_equal(row$coverage, 1)
  population <- m4_population()
  study <- m4_quiet(monte_carlo(population, n = 150, reps = 3, seed = 1))
  candidates <- get_candidates(study)
  expect_true(all(c("fitted", "converged", "inference", "boundary", "aligned") %in%
                    names(candidates)))
  summary_table <- as.data.frame(summary(study))
  expect_identical(summary_table$n_fitted, 3L)
  expect_identical(summary_table$n_converged, 3L)
  expect_identical(summary_table$n_inference, 3L)
  expect_identical(as.data.frame(study)$n_tests[1L], 3L)
  expect_output(print(study), "3 with standard errors")
})

test_that("a negative likelihood-ratio statistic is no test (11)", {
  candidates <- data.frame(
    replication = rep(1:3, each = 2L), model = rep(c("restricted", "full"), 3L),
    log_likelihood = c(-100, -98, -100, -103, -100, -99),
    n_parameters = c(4L, 6L, 4L, 6L, 6L, 6L), valid = TRUE, aic = 1, bic = 1, sabic = 1,
    stringsAsFactors = FALSE)
  tested <- .mc_lrt(candidates, c("restricted", "full"), alpha = 0.05)
  full <- subset(tested, model == "full")
  expect_equal(full$lrt_statistic, c(4, NA, NA))
  expect_identical(full$lrt_df, c(2L, NA, NA))
  expect_match(full$lrt_error[2L], "lower likelihood")
  expect_match(full$lrt_error[3L], "number of parameters")
  models <- list(restricted = list(n_classes = 2L), full = list(n_classes = 2L))
  selection <- .mc_selection(tested, models, c("restricted", "full"), 3L)
  lrt <- subset(selection, criterion == "lrt")
  expect_identical(lrt$n_valid, c(1L, 1L))
  expect_identical(lrt$n_invalid, c(2L, 2L))
})

test_that("classes are matched exactly, uniquely and one vote per group (13)", {
  expect_identical(.mc_assignment(rbind(c(10, 9), c(9, 0))), c(2L, 1L))
  # Eight classes, where taking the largest cell first is not the best match.
  score <- diag(1, 8L)
  score[1:2, 1:2] <- rbind(c(10, 9), c(9, 0))
  expect_identical(.mc_assignment(score), c(2L, 1L, 3:8))
  set.seed(4)
  random <- matrix(sample.int(50L, 36L, replace = TRUE), 6L)
  grid <- as.matrix(expand.grid(rep(list(1:6), 6L)))
  permutations <- grid[apply(grid, 1L, anyDuplicated) == 0L, ]
  best <- max(vapply(seq_len(nrow(permutations)), function(row) {
    sum(random[cbind(1:6, permutations[row, ])])
  }, numeric(1)))
  expect_equal(sum(random[cbind(1:6, .mc_assignment(random))]), best)
  # A tie and an empty class leave the classes unmatched.
  expect_null(.mc_match_classes(c(1L, 1L, 2L, 2L), c(1L, 2L, 1L, 2L), 2L))
  expect_null(.mc_match_classes(c(1L, 1L, 1L, 1L), c(1L, 1L, 2L, 2L), 2L))
  expect_identical(.mc_match_classes(c(2L, 2L, 1L, 1L, 1L), c(1L, 1L, 2L, 2L, 2L), 2L),
                   c(2L, 1L))
  # One group of ten rows does not outvote four groups of one row.
  index <- c(rep(1L, 10L), 2:5)
  posteriors <- rbind(c(1, 0), c(1, 0), c(1, 0), c(0, 1), c(0, 1))
  fit <- list(subject_profiles = rep(1L, 14L), group_posteriors = posteriors,
              group_index = index)
  drawn <- list(class = rep(1L, 14L), group_class = c(1L, 2L, 2L, 1L, 1L)[index])
  matched <- .mc_alignment(fit, drawn, 1L, list(n_classes = 1L, n_group_classes = 2L))
  expect_true(matched$aligned)
  expect_identical(matched$group_class, c(2L, 1L))
})

test_that("a data set without the population's occasions is not refitted (14)", {
  data <- m4_transition_data(n_persons = 60L, n_times = 3L)
  data$time <- c(1, 3, 4)[data$time]
  # Only the first person is observed at time 2.
  data <- rbind(data, data.frame(id = 1L, time = 2, y1 = 0.1, y2 = -0.2))
  data <- data[order(data$id, data$time), ]
  fit <- m4_quiet(lta(data, c("y1", "y2"), "id", 2, "time", occasions = "grid",
                      n_starts = 2, seed = 1))
  design <- .latents_simulate_design(fit)
  refit <- .mc_refitter(fit, 2L, FALSE, NULL, NULL, NULL, design)
  expect_error(refit(subset(design, id != 1L)), class = "latents_bad_data")
  study <- m4_quiet(monte_carlo(fit, n = 20, reps = 4, seed = 1))
  candidates <- get_candidates(study)
  lost <- grepl("occasions of the population", candidates$error)
  expect_true(any(lost))
  expect_false(any(candidates$valid[lost]))
  expect_true(all(candidates$valid | lost))
})

test_that("a replication that cannot be drawn or returned is a counted failure (15)", {
  population <- m4_population()
  models <- list(analysis = list(name = "analysis", n_classes = 2L,
                                 population_structure = TRUE,
                                 refit = function(data) stop("not reached")))
  broken <- structure(list(), class = "multilpa")
  m4_local_rng()
  stream <- m4_stream()
  result <- .mc_replicate(1L, stream, broken, population$data, NULL, models,
                          list(n_classes = 2L, n_group_classes = 1L, drawn = TRUE), 0.95)
  expect_identical(nrow(result$fits), 1L)
  expect_false(result$fits$valid)
  expect_match(result$fits$error, "could not be drawn")
  lost <- .mc_failed_replication(3L, models, "the worker process ended")
  expect_identical(lost$fits$replication, 3L)
  expect_false(lost$fits$fitted)
  expect_identical(lost$fits$error, "the worker process ended")
})

test_that("a draw of another size takes each chosen unit's own rows (16)", {
  data <- m4_transition_data(n_persons = 30L, n_times = 3L)
  fit <- m4_quiet(lta(data, c("y1", "y2"), "id", 2, "time", n_starts = 2, seed = 1))
  design <- .latents_simulate_design(fit)
  set.seed(6)
  drawn <- .latents_simulate_units(fit, design, 70L)
  expect_identical(drawn$data$id, rep(seq_len(70L), each = 3L))
  expect_identical(drawn$data$time, rep(1:3, 70L))
  expect_identical(length(drawn$class), 210L)
  # The same draw as taking the units one at a time.
  set.seed(6)
  copies <- lapply(1:3, function(copy) .latents_simulate_once(fit, design))
  chosen <- sort(sample.int(90L, 70L))
  rows <- unlist(lapply(chosen, function(unit) {
    ((unit - 1L) %/% 30L) * 90L + which(design$id == (unit - 1L) %% 30L + 1L)
  }))
  stacked <- do.call(rbind, lapply(copies, `[[`, "data"))
  expect_identical(drawn$data$y1, stacked$y1[rows])
  expect_identical(drawn$class, unlist(lapply(copies, `[[`, "class"))[rows])
})

test_that("a study can carry the population sample's missing values (17)", {
  data <- m4_profile_data()
  data$y2[c(3, 17, 40)] <- NA
  data$y3[c(5, 17)] <- NA
  population <- m4_quiet(lpa(data, c("y1", "y2", "y3"), 2, model = "EEI", missing = "fiml",
                             n_starts = 2, seed = 1))
  design <- .latents_simulate_design(population)
  models <- list(analysis = list(name = "analysis", n_classes = 2L,
                                 population_structure = TRUE,
                                 refit = function(data) stop(paste(which(is.na(data$y2)),
                                                                   collapse = " "))))
  truth <- list(n_classes = 2L, n_group_classes = 1L, drawn = TRUE)
  m4_local_rng()
  stream <- m4_stream()
  carried <- .mc_replicate(1L, stream, population, design, NULL, models, truth, 0.95,
                           carried = c("y1", "y2", "y3"))
  expect_identical(carried$fits$error, "3 17 40")
  complete <- .mc_replicate(1L, stream, population, design, NULL, models, truth, 0.95)
  expect_identical(complete$fits$error, "")
  study <- m4_quiet(monte_carlo(population, reps = 2, seed = 1, missing_pattern = "observed"))
  expect_true(all(get_candidates(study)$valid))
  expect_error(monte_carlo(population, n = 100, reps = 2, missing_pattern = "observed"),
               class = "latents_bad_argument")
  expect_error(monte_carlo(m4_population(), reps = 2, missing_pattern = "observed"),
               class = "latents_bad_argument")
})

test_that("simulate() refuses data whose columns it would overwrite (18)", {
  data <- m4_profile_data()
  names(data)[1L] <- "true_class"
  fit <- m4_quiet(lpa(data, c("true_class", "y2"), 2, n_starts = 2, seed = 1))
  expect_error(simulate(fit), class = "latents_bad_data")
  data <- m4_profile_data()
  data$sim <- 99
  fit <- m4_quiet(lpa(data, c("y1", "y2"), 2, n_starts = 2, seed = 1))
  expect_error(simulate(fit), class = "latents_bad_data")
})

test_that("joined items are split whole and their joined column is drawn (19)", {
  split <- .latents_split_simulated_pairs(
    data.frame(joined = c("A:", "B:x", ":y"), stringsAsFactors = FALSE),
    list(name = "joined", item_1 = "first", item_2 = "second"))
  expect_identical(split$first, c("A", "B", ""))
  expect_identical(split$second, c("", "x", "y"))
  set.seed(3)
  data <- data.frame(u1 = sample(c("a", "b"), 300, replace = TRUE),
                     u2 = sample(c("x", "y"), 300, replace = TRUE),
                     u3 = sample(c("p", "q"), 300, replace = TRUE),
                     u4 = sample(1:2, 300, replace = TRUE))
  fit <- m4_quiet(lca(data, c("u1", "u2", "u3", "u4"), 2, local_dependence = "u1:u2",
                      n_starts = 2, seed = 1))
  fit$data <- NULL
  fitted <- as.character(.multilpa_model_frame(fit)[["u1:u2"]])
  drawn <- simulate(fit, seed = 1)
  # Without the stored data the design holds the joined column: it is drawn,
  # and the two items it joins are added.
  expect_false(identical(as.character(drawn[["u1:u2"]]), fitted))
  expect_identical(paste(drawn$u1, drawn$u2, sep = ":"), as.character(drawn[["u1:u2"]]))
})

test_that("drawn columns keep a type that holds their values (20)", {
  expect_identical(.latents_simulated_column(c(3e9, 5), c(1L, 2L)), c(3e9, 5))
  expect_identical(.latents_simulated_column(c(3, 5), c(1L, 2L)), c(3L, 5L))
  expect_identical(
    .latents_simulated_column(factor(c("TRUE", "FALSE", "TRUE")), c(TRUE, FALSE, FALSE)),
    c(TRUE, FALSE, TRUE))
})

test_that("monte_carlo() refuses and resolves its arguments up front (21)", {
  population <- m4_population()
  expect_error(monte_carlo(population, reps = 2, cores = 1e10),
               class = "latents_bad_argument")
  # The population model passed as the analysis still starts from its values.
  design <- .latents_simulate_design(population)
  truth <- .mc_population_classes(population)
  models <- .mc_models(population, design, population, quote(population), NULL,
                       "population", NULL, NULL, NULL, truth)
  expect_true(models$analysis$population_start)
  data <- m4_transition_data()
  general <- m4_quiet(lta(data, c("y1", "y2"), "id", 2, "time", transitions = "occasion",
                          n_starts = 2, seed = 1))
  expect_error(monte_carlo(general, reps = 2, n_classes = 1:2),
               class = "latents_bad_argument")
  # A transition model at given values is refitted with lta()'s iterations.
  given <- m4_quiet(lta(data, c("y1", "y2"), "id", 2, "time", max_iter = 0, seed = 1))
  design <- .latents_simulate_design(given)
  refit <- m4_quiet(.mc_refitter(given, 2L, FALSE, 1L, NULL, NULL, design)(design))
  expect_identical(as.integer(refit$max_iter), as.integer(formals(lta)$max_iter))
})

test_that("a replication's normals do not depend on the one before it (22)", {
  m4_local_rng()
  RNGkind("L'Ecuyer-CMRG", normal.kind = "Box-Muller")
  set.seed(9)
  first <- get(".Random.seed", envir = globalenv())
  second <- parallel::nextRNGStream(first)
  .mc_set_stream(second)
  alone <- stats::rnorm(2L)
  # An odd number of normals leaves the Box-Muller generator one in hand.
  .mc_set_stream(first)
  invisible(stats::rnorm(3L))
  .mc_set_stream(second)
  expect_identical(stats::rnorm(2L), alone)
  skip_on_cran()
  skip_on_os("windows")
  population <- m4_population(n = 201L)
  serial <- m4_quiet(monte_carlo(population, reps = 3, seed = 9))
  parallel <- m4_quiet(monte_carlo(population, reps = 3, seed = 9, cores = 2))
  expect_identical(get_candidates(parallel)$log_likelihood,
                   get_candidates(serial)$log_likelihood)
})
