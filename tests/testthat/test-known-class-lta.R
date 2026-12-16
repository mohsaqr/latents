# Known classes in lta() (`known_class`, R/known-class-lta.R): initial and
# transition probabilities free in every known class, measurement shared.

skip_on_cran()

known_lta_data <- function(n = 300L, seed = 31L, levels = c("girls", "boys")) {
  withr::with_seed(seed, {
    g <- sample(levels, n, replace = TRUE, prob = c(0.4, 0.6))
    h <- match(g, levels)
    initial <- rbind(c(0.7, 0.3), c(0.3, 0.7))
    transition <- list(rbind(c(0.85, 0.15), c(0.3, 0.7)), rbind(c(0.6, 0.4), c(0.1, 0.9)))
    yes <- rbind(c(0.85, 0.8, 0.9, 0.75), c(0.15, 0.25, 0.2, 0.1))
    state <- vapply(seq_len(n), function(i) sample.int(2L, 1L, prob = initial[h[[i]], ]),
                    integer(1))
    states <- Reduce(function(previous, wave) {
      vapply(seq_len(n), function(i) sample.int(2L, 1L, prob = transition[[h[[i]]]][previous[[i]], ]),
             integer(1))
    }, seq_len(2L), state, accumulate = TRUE)
    long <- do.call(rbind, lapply(seq_along(states), function(wave) {
      items <- vapply(seq_len(4L), function(j) {
        as.integer(stats::runif(n) < yes[states[[wave]], j])
      }, integer(n))
      colnames(items) <- paste0("u", 1:4)
      data.frame(id = seq_len(n), wave = wave, g = g, items)
    }))
    long[order(long$id, long$wave), ]
  })
}

known_lta_fit <- function(data, ...) {
  lta(data, paste0("u", 1:4), id = "id", n_profiles = 2, time = "wave",
      categorical = paste0("u", 1:4), known_class = "g", n_starts = 4, seed = 1,
      tol = 1e-10, ...)
}

# The log likelihood from its definition and the fit's tables: per unit,
# log P(h) + log sum over paths of P(s_1 | h) prod_t P(s_t | s_(t-1), h)
# prod_t prod_j P(u_tj | s_t), by the forward recursion.
known_lta_likelihood <- function(fit, data) {
  responses <- as.data.frame(get_results(fit, "responses"))
  initial <- as.data.frame(get_results(fit, "initial"))
  transitions <- as.data.frame(get_results(fit, "transitions"))
  known <- as.data.frame(get_results(fit, "known_classes"))
  profiles <- sort(unique(responses$profile))
  emission <- function(row) {
    vapply(profiles, function(k) {
      prod(vapply(paste0("u", 1:4), function(item) {
        responses$probability[responses$profile == k & responses$indicator == item &
                                responses$category == as.character(row[[item]])]
      }, numeric(1)))
    }, numeric(1))
  }
  sum(vapply(split(data, data$id), function(unit) {
    h <- unit$g[[1L]]
    start <- initial$probability[initial$known_class == h][order(
      initial$profile[initial$known_class == h])]
    own <- transitions[transitions$known_class == h, ]
    matrix_h <- matrix(own$probability[order(own$from, own$to)], length(profiles),
                       byrow = TRUE)
    forward <- Reduce(function(alpha, t) drop(alpha %*% matrix_h) * emission(unit[t, ]),
                      seq_len(nrow(unit))[-1L], start * emission(unit[1L, ]))
    log(known$proportion[known$known_class == h]) + log(sum(forward))
  }, numeric(1)))
}

test_that("the log likelihood is its definition, with the known classes' own term", {
  data <- known_lta_data()
  fit <- known_lta_fit(data)
  expect_s3_class(fit, "multilpa_known_transitions")
  expect_equal(known_lta_likelihood(fit, data), fit$log_likelihood, tolerance = 1e-8)
  counts <- as.vector(table(unique(data[c("id", "g")])$g))
  expect_equal(fit$known_log_likelihood, sum(counts * log(counts / sum(counts))))
  # Measurement shared: 4 items x 2 profiles; per known class 1 initial and
  # 2 transition logits; 1 known-class logit.
  expect_identical(as.integer(fit$n_parameters), 8L + 2L * (1L + 2L) + 1L)
})

test_that("the known classes' proportions are observed, their tables complete", {
  data <- known_lta_data()
  fit <- known_lta_fit(data)
  known <- as.data.frame(get_results(fit, "known_classes"))
  expect_identical(known$known_class, c("boys", "girls"))
  expect_equal(known$n, as.vector(table(unique(data[c("id", "g")])$g)))
  expect_equal(sum(known$proportion), 1)
  initial <- as.data.frame(get_results(fit, "initial"))
  expect_equal(as.vector(tapply(initial$probability, initial$known_class, sum)), c(1, 1))
  transitions <- as.data.frame(get_results(fit, "transitions"))
  expect_true(all(c("known_class", "known_class_proportion") %in% names(transitions)))
  expect_false(any(c("group_class", "group_class_probability") %in% names(transitions)))
  rows <- aggregate(probability ~ known_class + from, transitions, sum)
  expect_equal(rows$probability, rep(1, 4L))
  classification <- as.data.frame(get_results(fit, "classification"))
  expect_false(any(classification$level %in% c("groups", "group")))
  assignments <- as.data.frame(get_results(fit, "assignments"))
  expect_identical(assignments$known_class, assignments$g)
})

test_that("relabelling the known classes moves their probabilities with them", {
  data <- known_lta_data()
  renamed <- data
  renamed$g <- c(girls = "z", boys = "a")[data$g]
  original <- known_lta_fit(data)
  relabelled <- known_lta_fit(renamed)
  expect_equal(relabelled$log_likelihood, original$log_likelihood, tolerance = 1e-8)
  stay <- function(fit, label) {
    table <- as.data.frame(get_results(fit, "transitions"))
    sort(table$probability[table$known_class == label])
  }
  expect_equal(stay(relabelled, "z"), stay(original, "girls"), tolerance = 1e-5)
  expect_equal(stay(relabelled, "a"), stay(original, "boys"), tolerance = 1e-5)
})

test_that("the group scores of the masked model are the gradient of its log likelihood", {
  skip_if_not_installed("numDeriv")
  data <- known_lta_data(n = 120L)
  fit <- known_lta_fit(data)
  x_matrix <- matrix(numeric(0), fit$n_observations, 0L)
  layout <- .multilpa_sequence_layout(fit$group_index, fit$time_values, fit$n_groups,
                                      fit$occasions)
  view <- .multilpa_transition_view(fit, numeric(0))
  expect_false(is.null(view$group_log_density))
  blocks <- .multilpa_transition_shared_blocks(view, "unconstrained")
  widths <- c(measurement = length(blocks$measurement), group = length(blocks$group))
  theta <- .multilpa_transition_encode(fit, "unconstrained", numeric(0))
  theta <- unname(theta) + withr::with_seed(2, stats::rnorm(length(theta), sd = 0.05))
  value <- function(v) {
    .multilpa_transition_expectation(
      x_matrix, layout, .multilpa_transition_decode(v, view, widths[["measurement"]],
                                                    widths[["group"]]),
      fit$categorical_data)$log_likelihood
  }
  scores <- colSums(.multilpa_transition_group_scores(theta, x_matrix, layout, view, widths,
                                                      fit$categorical_data))
  expect_equal(unname(scores), numDeriv::grad(value, theta), tolerance = 1e-6)
  inference <- as.data.frame(parameter_inference(fit))
  expect_true(all(is.finite(inference$standard_error)))
  shares <- inference[inference$parameter == "probability" & inference$level == "group", ]
  proportion <- as.data.frame(get_results(fit, "known_classes"))$proportion
  expect_equal(shares$standard_error, sqrt(proportion * (1 - proportion) / fit$n_groups),
               tolerance = 1e-6)
})

test_that("print, summary and plot describe the known classes", {
  fit <- known_lta_fit(known_lta_data())
  expect_output(print(fit), "known classes of `g` \\(boys, girls\\)")
  expect_output(print(summary(fit)), "known_classes")
  expect_s3_class(plot(fit), "ggplot")
  expect_identical(as.data.frame(fit), as.data.frame(get_results(fit)))
  expect_error(label_groups(fit, c("A", "B")), class = "latents_bad_argument")
  expect_s3_class(label_profiles(fit, c("Low", "High")), "multilpa_known_transitions")
})

test_that("known classes are refused where they are not defined", {
  data <- known_lta_data(n = 60L)
  varying <- data
  varying$g[[1L]] <- setdiff(c("girls", "boys"), varying$g[[2L]])
  expect_error(known_lta_fit(varying), class = "latents_bad_data")
  few <- data
  few$g <- ifelse(few$id <= 2L, "girls", "boys")
  expect_error(known_lta_fit(few), class = "latents_bad_data")
  expect_error(known_lta_fit(data, n_group_classes = 2), class = "latents_bad_argument")
  expect_error(known_lta_fit(data, transitions = "occasion"), class = "latents_bad_argument")
  expect_error(known_lta_fit(data, random_intercept = TRUE), class = "latents_bad_argument")
  expect_error(lta(data, paste0("u", 1:4), id = "id", n_profiles = 2, time = "wave",
                   categorical = paste0("u", 1:4), known_class = "id"),
               class = "latents_bad_data")
  expect_error(lta(data, paste0("u", 1:4), id = "id", n_profiles = 2, time = "wave",
                   categorical = paste0("u", 1:4), known_class = "missing_column"),
               class = "latents_bad_data")
})
