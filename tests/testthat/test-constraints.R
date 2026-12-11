# Fixed and equal response probabilities: lca(constraints = ) (R/constraints.R).
# The comparisons with Mplus (User's Guide example 7.13) and Latent GOLD are in
# equivalence/test-mplus-ug-constraints.R; here, the contracts.

# More than 0.9 s under CRAN's settings: skipped there to keep the check within
# its time limit; it runs in CI and locally.
skip_on_cran()

constrained_data <- function(n = 600L, seed = 7L) {
  set.seed(seed)
  class <- sample(1:2, n, TRUE, prob = c(0.4, 0.6))
  one <- rbind(a = c(0.2, 0.9), b = c(0.3, 0.8), c = c(0.3, 0.6))
  frame <- as.data.frame(lapply(c(a = "a", b = "b", c = "c"), function(item) {
    as.integer(stats::runif(n) < one[item, class])
  }))
  frame$t <- vapply(class, function(k) {
    sample.int(3L, 1L, prob = list(c(0.5, 0.3, 0.2), c(0.2, 0.3, 0.5))[[k]])
  }, integer(1))
  frame
}

constrained_rules <- data.frame(
  class = c(2, 1, 1),
  indicator = c("a", "b", "c"),
  category = c("1", "1", "1"),
  value = c(0.9, NA, NA),
  equal = c(NA, "b_c", "b_c"))

fit_constrained <- function(data = constrained_data(), constraints = constrained_rules,
                            seed = 1L, ...) {
  quietly(lca(data, c("a", "b", "c", "t"), n_classes = 2, constraints = constraints,
              n_starts = 4, seed = seed, tol = 1e-12, ...))
}

test_that("constraints hold exactly and remove their parameters", {
  fit <- fit_constrained()
  expect_identical(fit$response_probabilities$a["profile_2", "1"], 0.9)
  expect_identical(fit$response_probabilities$b["profile_1", "1"],
                   fit$response_probabilities$c["profile_1", "1"])
  expect_true(all(abs(vapply(fit$response_probabilities, function(block) {
    max(abs(rowSums(block) - 1))
  }, numeric(1))) < 1e-12))
  # 2 classes x (1 + 1 + 1 + 2) response parameters + 1 class logit = 11,
  # less one fixed and one equality.
  expect_identical(as.integer(fit$n_parameters), 9L)
  table <- get_results(fit, "constraints")
  expect_s3_class(table, "data.frame")
  expect_named(table, c("profile", "parameter", "indicator", "category", "constraint",
                        "set", "value", "estimate"))
  expect_identical(table$constraint, c("fixed", "equal", "equal"))
  expect_output(print(fit), "Constrained parameters: 1 fixed, 2 held equal in 1 set")
})

test_that("the log likelihood is the constrained maximum of the model's definition", {
  data <- constrained_data()
  fit <- fit_constrained(data)
  # The likelihood written from the definition, in logits of P(item = 1):
  # class-1 a, class-1 b = c, class-2 b, class-2 c, t's two logits per class
  # and the class logit; class-2 a is fixed at 0.9.
  loglik <- function(theta) {
    one <- rbind(a = stats::plogis(c(theta[[1L]], stats::qlogis(0.9))),
                 b = stats::plogis(c(theta[[2L]], theta[[3L]])),
                 c = stats::plogis(c(theta[[2L]], theta[[4L]])))
    t_logits <- rbind(c(0, theta[5:6]), c(0, theta[7:8]))
    t_probabilities <- exp(t_logits) / rowSums(exp(t_logits))
    share <- stats::plogis(theta[[9L]])
    density <- vapply(1:2, function(k) {
      item <- function(name) ifelse(data[[name]] == 1, one[name, k], 1 - one[name, k])
      item("a") * item("b") * item("c") * t_probabilities[k, data$t]
    }, numeric(nrow(data)))
    sum(log(share * density[, 1L] + (1 - share) * density[, 2L]))
  }
  p <- fit$response_probabilities
  at_fit <- c(stats::qlogis(c(p$a[1, "1"], p$b[1, "1"], p$b[2, "1"], p$c[2, "1"])),
              log(p$t[1, 2:3] / p$t[1, 1]), log(p$t[2, 2:3] / p$t[2, 1]),
              stats::qlogis(fit$profile_probabilities[1, 1]))
  expect_equal(loglik(at_fit), fit$log_likelihood, tolerance = 1e-10)
  optimum <- stats::nlminb(at_fit + 0.2, function(theta) -loglik(theta),
                           control = list(rel.tol = 1e-14, iter.max = 1000))
  expect_lte(abs(-optimum$objective - fit$log_likelihood), 1e-6)
  free <- quietly(lca(data, c("a", "b", "c", "t"), n_classes = 2, n_starts = 4, seed = 1))
  expect_lte(fit$log_likelihood, free$log_likelihood + 1e-8)
})

test_that("the constrained M-step is exact: closed forms and the dual agree", {
  # One set holding one cell of each of two simplexes, no fixed cell: the
  # pooled proportion N_g / (N_g + R).
  counts <- c(30, 10, 50, 20)
  shares <- latents:::.latents_component_shares(
    counts, simplex = c(1, 1, 2, 2), role = c("equal", "free", "equal", "free"),
    value = rep(NA_real_, 4), set = c(1L, NA, 1L, NA))
  theta <- (30 + 50) / (30 + 50 + 10 + 20)
  expect_equal(shares, c(theta, 1 - theta, theta, 1 - theta), tolerance = 1e-14)
  dual <- latents:::.latents_constraint_dual(c(10, 20), c(0, 0), 80, matrix(1, 2, 1))
  expect_equal(80 / dual$Lambda, theta, tolerance = 1e-12)
  # A fixed cell beside a set member has no closed form; the dual's solution
  # must be the maximum of the M-step objective, which a general optimizer on
  # the two free coordinates (the set's value and a free share) confirms.
  counts <- c(12, 5, 8, 9, 4, 20)
  role <- c("equal", "free", "fixed", "equal", "free", "free")
  value <- c(NA, NA, 0.3, NA, NA, NA)
  shares <- latents:::.latents_component_shares(
    counts, simplex = c(1, 1, 1, 2, 2, 2), role = role, value = value,
    set = c(1L, NA, NA, 1L, NA, NA))
  objective <- function(x) {
    theta <- x[[1L]]
    p <- c(theta, 0.7 - theta, 0.3, theta, x[[2L]], 1 - theta - x[[2L]])
    if (any(p <= 0)) return(Inf)
    -sum(counts[-3] * log(p[-3]))
  }
  optimum <- stats::optim(c(0.3, 0.3), objective, control = list(reltol = 1e-15))
  expect_equal(shares[c(1L, 5L)], optimum$par, tolerance = 1e-5)
  expect_lte(objective(shares[c(1L, 5L)]), optimum$value + 1e-10)
  expect_equal(shares[[1L]], shares[[4L]])
  expect_equal(sum(shares[1:3]), 1)
  expect_equal(sum(shares[4:6]), 1)
})

test_that("the constrained class keeps its number whatever the start", {
  data <- constrained_data()
  rules <- data.frame(class = 1, indicator = "a", category = "1", value = 0.15)
  fits <- lapply(1:3, function(seed) fit_constrained(data, rules, seed = seed))
  invisible(lapply(fits, function(fit) {
    expect_identical(fit$response_probabilities$a["profile_1", "1"], 0.15)
  }))
  likelihoods <- vapply(fits, `[[`, numeric(1), "log_likelihood")
  expect_lte(max(likelihoods) - min(likelihoods), 1e-6)
  # Relabelling the classes carries the constraints with them, and the
  # alignment of align_labels() and the bootstrap swaps only classes the
  # constraints treat alike.
  swapped <- latents:::.multilpa_permute_profiles(fits[[1L]], c(2L, 1L))
  expect_identical(swapped$constraints$table$class, 2L)
  expect_identical(get_results(swapped, "constraints")$estimate, 0.15)
  expect_false(latents:::.latents_constraints_preserved(fits[[1L]]$constraints, c(2L, 1L)))
  aligned <- align_labels(swapped, reference = fits[[1L]])
  expect_identical(aligned$response_probabilities$a["profile_2", "1"], 0.15)
  # Sets with other labels are not matched up: the conservative answer.
  labelled <- fit_constrained(data, data.frame(class = c(1, 1, 2, 2),
                                               indicator = c("b", "c", "b", "c"),
                                               category = "1",
                                               equal = c("one", "one", "two", "two")))
  expect_false(latents:::.latents_constraints_preserved(labelled$constraints, c(2L, 1L)))
  symmetric <- fit_constrained(data, data.frame(class = c(1, 1, 2, 2),
                                                indicator = c("b", "c", "b", "c"),
                                                category = "1", value = 0.5))
  expect_true(latents:::.latents_constraints_preserved(symmetric$constraints, c(2L, 1L)))
})

test_that("standard errors: a fixed probability has none, equal ones share one", {
  fit <- fit_constrained()
  inference <- parameter_inference(fit)
  expect_identical(attr(inference, "fixed_by_constraints"),
                   c("measurement.response.profile_2.a:0", "measurement.response.profile_2.a:1"))
  responses <- get_results(fit, "responses")
  fixed <- responses$profile == 2 & responses$indicator == "a"
  expect_true(all(is.na(responses$probability_standard_error[fixed])))
  error <- function(indicator) {
    responses$probability_standard_error[responses$profile == 1 &
                                           responses$indicator == indicator &
                                           responses$category == "1"]
  }
  expect_equal(error("b"), error("c"), tolerance = 1e-12)
  expect_true(all(is.finite(responses$probability_standard_error[!fixed])))
  robust <- parameter_inference(fit, vcov_type = "robust")
  expect_identical(nrow(robust), nrow(inference))
  # The observed information is taken in the constrained chart: its dimension
  # is the parameter count.
  expect_identical(nrow(attr(inference, "covariance_unconstrained")),
                   as.integer(fit$n_parameters))
})

test_that("a likelihood-ratio test compares the constrained and the free model", {
  data <- constrained_data()
  constrained <- fit_constrained(data)
  free <- quietly(lca(data, c("a", "b", "c", "t"), n_classes = 2, n_starts = 4, seed = 1,
                      tol = 1e-12))
  table <- compare_models(constrained, free, test = "lrt")
  expect_identical(table$lr_df[[2L]], 2L)
  expect_equal(table$lr_statistic[[2L]],
               2 * (free$log_likelihood - constrained$log_likelihood), tolerance = 1e-10)
  expect_error(compare_models(free, constrained, test = "lrt"), class = "latents_bad_nesting")
  fewer <- fit_constrained(data, constrained_rules[2:3, ])
  expect_silent(compare_models(constrained, fewer, test = "lrt"))
  expect_error(compare_models(fewer, constrained, test = "lrt"), class = "latents_bad_nesting")
})

test_that("predict(), refits and the bootstrap keep the constraints", {
  data <- constrained_data()
  fit <- fit_constrained(data)
  predicted <- predict(fit, newdata = data, type = "posterior")
  expect_s3_class(predicted, "data.frame")
  expect_identical(nrow(predicted), nrow(data))
  # Every verb that refits (bootstrap, seed sensitivity, bootstrap_lrt())
  # reads its arguments from one place, which carries the constraints.
  arguments <- latents:::.multilpa_refit_arguments(fit)
  expect_identical(arguments$constraints, latents:::.latents_constraints_input(fit))
  expect_identical(arguments$constraints$parameter, rep("probability", 3L))
  boot <- quietly(parameter_inference(fit, method = "bootstrap", iter = 3, n_starts = 1,
                                      seed = 1))
  expect_false(any(boot$outcome == "profile_2" & boot$term %in% c("a:0", "a:1")))
  expect_true(all(boot$standard_error[boot$parameter == "response"] > 0))
})

test_that("a constraint the model cannot meet is refused by class", {
  data <- constrained_data()
  refused <- function(rules) {
    expect_error(lca(data, c("a", "b", "c", "t"), n_classes = 2, constraints = rules,
                     n_starts = 1, seed = 1), class = "latents_bad_constraints")
  }
  rule <- function(...) {
    utils::modifyList(list(class = 1, indicator = "a", category = "1", value = 0.5), list(...)) |>
      as.data.frame()
  }
  refused(rule(value = 0))                    # outside (min_probability, 1)
  refused(rule(value = 1.2))
  refused(rule(indicator = "z"))              # not an indicator
  refused(rule(category = "7"))               # not a category
  refused(rule(class = 3))                    # no such class
  refused(data.frame(class = 1, indicator = "a", category = "1", equal = "s"))  # set of one
  refused(data.frame(class = c(1, 1), indicator = "a", category = "1",
                     value = c(0.4, 0.5)))    # the same probability twice
  refused(data.frame(class = 1, indicator = "a", category = "1", value = 0.4,
                     equal = "s"))            # both a value and a set
  refused(data.frame(class = 1, indicator = "a", category = c("0", "1"),
                     value = c(0.7, 0.7)))    # cannot sum to one
  # a's "0" equal in the two classes, but its "1" fixed at 0.3 in one and 0.4
  # in the other: no probabilities satisfy both.
  refused(data.frame(class = c(1, 2, 1, 2), indicator = "a",
                     category = c("0", "0", "1", "1"), value = c(NA, NA, 0.3, 0.4),
                     equal = c("s", "s", NA, NA)))
  refused(list(class = 1))                    # not a data frame
  refused(data.frame(class = 1, item = "a", category = "1", value = 0.5))
})

test_that("constraints are refused with options they do not combine with", {
  data <- constrained_data()
  data$x <- stats::rnorm(nrow(data))
  data$g <- rep(c("p", "q"), length.out = nrow(data))
  refused <- function(...) {
    expect_error(lca(data, c("a", "b", "c", "t"), n_classes = 2,
                     constraints = constrained_rules, n_starts = 1, seed = 1, ...),
                 class = "latents_bad_argument")
  }
  refused(known_class = "g")
  # Membership covariates are accepted since LCA-11
  # (test-parameter-constraints.R, equivalence/test-constraints-covariates.R).
  refused(direct_effects = "b ~ x")
  refused(local_dependence = "b:c")
  expect_error(three_step(fit_constrained(data), data, outcome = "x",
                          step_one = "estimated"),
               class = "latents_unsupported_three_step")
})

test_that("a fit without constraints is the fit it always was", {
  # Values of latents 1.4.15, before constraints existed, on macOS; Linux
  # differs from them in the twelfth digit, so they are compared at 1e-8.
  # equivalence/mplus-ug-constraints/unchanged-fits.R compares eleven fits
  # with the old source exactly, on one platform.
  esm <- c("time_with_friends", "on_social_media", "tv_video_games", "sports")
  fit <- quietly(lca(student_esm, esm, n_classes = 2, n_starts = 3, seed = 1))
  expect_null(fit$constraints)
  expect_equal(fit$log_likelihood, -4560.2392309660, tolerance = 1e-10)
  expect_identical(as.integer(fit$n_parameters), 9L)
  expect_equal(unname(unlist(lapply(fit$response_probabilities, function(b) b[, 1]))),
               c(0.781804953287, 0.897460794195, 0.999999806341, 0.552116876488,
                 0.999653403033, 0.670140548223, 0.902134448730, 0.942828008888),
               tolerance = 1e-8)
  inference <- quietly(parameter_inference(fit, boundary = "fix"))
  expect_equal(inference$standard_error[1:4],
               c(0.018899057469, 0.018899057469, 0.009412193709, 0.009412193709),
               tolerance = 1e-6)
  expect_null(attr(inference, "fixed_by_constraints"))
  expect_false("constraints" %in% names(latents:::.multilpa_catalogue(fit)))
})
