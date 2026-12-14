# Response-style classes for ordinal items: lca(response_style = ).
# Design and tolerances: equivalence/class-trees-response-styles (R1).

skip_on_cran()

# Absolute agreement: every element within `tolerance`.
expect_close <- function(object, expected, tolerance) {
  expect_identical(length(object), length(expected))
  expect_lt(max(abs(as.vector(object) - as.vector(expected))), tolerance)
}

style_truth <- list(
  intercepts = c(0, 0.6, 0.9, 0.6, 0), location = c(0.8, 0),
  class_share = c(0.5, 0.5), style_share = c(0.6, 0.4), effect = c(0, 2),
  score = c(1, 0, 0, 0, 1))

# R1, drawn from the model itself.
style_items <- function(seed = 20261218, n = 1200, n_items = 6) {
  set.seed(seed)
  class <- sample(1:2, n, TRUE, style_truth$class_share)
  style <- sample(1:2, n, TRUE, style_truth$style_share)
  draw <- function() {
    logits <- matrix(style_truth$intercepts, n, 5, byrow = TRUE) +
      outer(style_truth$location[class], 0:4) +
      outer(style_truth$effect[style], style_truth$score)
    probabilities <- exp(logits) / rowSums(exp(logits))
    uniform <- runif(n)
    as.integer(1L + rowSums(uniform > t(apply(probabilities, 1L, cumsum))[, 1:4]))
  }
  items <- as.data.frame(replicate(n_items, draw(), simplify = FALSE))
  names(items) <- paste0("q", seq_len(n_items))
  list(data = items, class = class, style = style)
}

# The log likelihood from the parameter table alone, unit by unit.
brute_log_likelihood <- function(fit, data) {
  table <- as.data.frame(fit)
  value <- function(name) subset(table, parameter == name)
  class_share <- value("class_probability")$estimate
  style_share <- value("style_probability")$estimate
  effect <- value("style_effect")$estimate
  items <- unique(value("intercept")$indicator)
  cell <- expand.grid(class = seq_along(class_share), style = seq_along(style_share))
  item_probability <- function(item, class, style) {
    a <- subset(table, parameter == "intercept" & indicator == item)$estimate
    b <- subset(table, parameter == "location" & indicator == item)$estimate[class]
    k <- length(a)
    logits <- a + (seq_len(k) - 1) * b + effect[style] * (seq_len(k) %in% c(1L, k))
    exp(logits) / sum(exp(logits))
  }
  unit <- vapply(seq_len(nrow(data)), function(i) {
    sum(vapply(seq_len(nrow(cell)), function(at) {
      class_share[cell$class[at]] * style_share[cell$style[at]] *
        prod(vapply(items, function(item) {
          item_probability(item, cell$class[at], cell$style[at])[data[[item]][i]]
        }, numeric(1L)))
    }, numeric(1L)))
  }, numeric(1L))
  sum(log(unit))
}

test_that("without a style class the engine is the ordinal latent class model", {
  design <- style_items(n = 600)
  vars <- names(design$data)
  set.seed(21)
  plain <- .response_style_fit(design$data, vars, 2L, "extreme", n_styles = 1L,
                               n_starts = 5L)
  set.seed(21)
  reference <- lca(design$data, vars, n_classes = 2, ordinal = vars)
  expect_close(plain$log_likelihood, as.numeric(reference$log_likelihood), 1e-4)
  expect_identical(plain$n_parameters, as.integer(reference$n_parameters))
})

test_that("the reported log likelihood is the model's, and a maximum", {
  design <- style_items(n = 400)
  vars <- names(design$data)
  set.seed(22)
  fit <- lca(design$data, vars, n_classes = 2, ordinal = vars,
             response_style = "extreme", n_starts = 4)
  expect_s3_class(fit, "latents_response_style")
  expect_close(fit$log_likelihood, brute_log_likelihood(fit, design$data), 1e-8)
  expect_equal(as.numeric(logLik(fit)), fit$log_likelihood)
  codes <- .response_style_codes(design$data, vars)
  at_estimate <- .response_style_gradient(fit$estimate, codes, fit$layout)
  expect_lt(max(abs(at_estimate)), 1e-2)
  # Analytic gradient against central differences, away from the maximum.
  set.seed(23)
  theta <- fit$estimate + rnorm(length(fit$estimate), sd = 0.3)
  numeric_gradient <- vapply(seq_along(theta), function(at) {
    step <- replace(numeric(length(theta)), at, 1e-5)
    (.response_style_value(theta + step, codes, fit$layout)$value -
       .response_style_value(theta - step, codes, fit$layout)$value) / 2e-5
  }, numeric(1L))
  expect_close(.response_style_gradient(theta, codes, fit$layout),
               numeric_gradient, 1e-3)
  # Posteriors: one row per unit, content class and style class.
  posteriors <- as.data.frame(fit, what = "posteriors")
  expect_identical(names(posteriors), c("row", "class", "style", "posterior"))
  expect_identical(nrow(posteriors), 4L * nrow(design$data))
  expect_close(as.vector(tapply(posteriors$posterior, posteriors$row, sum)),
               rep(1, nrow(design$data)), 1e-12)
  expect_identical(fit$n_parameters, 1L + 1L + 6L * 4L + 6L + 1L)
})

test_that("an extreme response style is recovered and preferred", {
  design <- style_items()
  vars <- names(design$data)
  set.seed(24)
  fit <- lca(design$data, vars, n_classes = 2, response_style = "extreme",
             n_starts = 6)
  set.seed(24)
  plain <- .response_style_fit(design$data, vars, 2L, "extreme", n_styles = 1L,
                               n_starts = 6L)
  summary_row <- as.data.frame(fit, what = "fit")
  expect_true(summary_row$converged)
  expect_gt(fit$log_likelihood, plain$log_likelihood)
  expect_lt(fit$bic, plain$bic)
  effect <- fit$style_effects[[2L]]
  # Style class 2 is the extreme one when its effect is positive; otherwise
  # the reference class is, with the mirrored share.
  share <- if (effect > 0) fit$style_probabilities[[2L]] else
    fit$style_probabilities[[1L]]
  expect_lt(abs(abs(effect) - 2), 0.5)
  expect_lt(abs(share - 0.4), 0.1)
  printed <- capture.output(print(fit))
  expect_match(printed[1L], "response-style class \\(extreme responding\\)")
  expect_false(any(grepl("$", printed, fixed = TRUE)))
})

test_that("midpoint responding scores the middle category", {
  design <- style_items(n = 300)
  layout <- .response_style_layout(
    .response_style_codes(design$data, names(design$data)), 2L, 2L, "midpoint")
  expect_identical(layout$scores[[1L]], c(0, 0, 1, 0, 0))
  even <- .response_style_layout(list(labels = list(1:4, 1:4)), 2L, 2L, "midpoint")
  expect_identical(even$scores[[1L]], c(0, 1, 1, 0))
  extreme <- .response_style_layout(list(labels = list(1:4, 1:4)), 2L, 2L, "extreme")
  expect_identical(extreme$scores[[1L]], c(1, 0, 0, 1))
})

test_that("lca() is unchanged without response_style", {
  design <- style_items(n = 300)
  vars <- names(design$data)
  set.seed(25)
  default <- lca(design$data, vars, n_classes = 2, ordinal = vars)
  set.seed(25)
  explicit <- lca(design$data, vars, n_classes = 2, ordinal = vars,
                  response_style = NULL)
  expect_identical(default$log_likelihood, explicit$log_likelihood)
  expect_identical(default$subject_posteriors, explicit$subject_posteriors)
  expect_s3_class(explicit, "multilpa")
})

test_that("invalid response-style calls are refused by class", {
  design <- style_items(n = 300)
  vars <- names(design$data)
  expect_error(lca(design$data, vars, n_classes = 2, response_style = "acquiescent"),
               class = "latents_bad_argument")
  expect_error(lca(design$data, vars, n_classes = 2, response_style = "extreme",
                   weights = "q1"), class = "latents_bad_argument")
  expect_error(lca(design$data, vars, n_classes = 2, response_style = "extreme",
                   ordinal = vars[1:2]), class = "latents_bad_argument")
  expect_error(lca(design$data, vars, n_classes = 2, response_style = "extreme",
                   constraints = data.frame(class = 1)),
               class = "latents_bad_argument")
  binary <- transform(design$data, q1 = as.integer(q1 > 2))
  expect_error(lca(binary, vars, n_classes = 2, response_style = "extreme"),
               class = "latents_bad_argument")
  real <- transform(design$data, q1 = q1 + 0.5)
  expect_error(lca(real, vars, n_classes = 2, response_style = "extreme"),
               class = "latents_bad_argument")
})
