# Bayesian two-level latent class and profile analysis by Gibbs sampling,
# `multilca(estimator = "bayes")` and `multilpa(estimator = "bayes")`
# (R/bayes-gibbs-two-level.R): the group classes' weights against an
# enumeration of every row's class, the relabelling at both levels, the
# posterior against the ML fit, the refusals. Stan, an independent sampler and
# recovery are in equivalence/test-bayes-two-level.R.

two_level_data <- function(groups = 50, size = 12, seed = 4601) {
  withr::with_seed(seed, {
    sizes <- rbind(c(0.8, 0.2), c(0.25, 0.75))
    group_class <- sample(1:2, groups, replace = TRUE, prob = c(0.5, 0.5))
    group <- rep(seq_len(groups), each = size)
    state <- 1L + (stats::runif(length(group)) < sizes[group_class[group], 2L])
    data.frame(school = sprintf("s%02d", group),
               u1 = as.integer(stats::runif(length(state)) < c(0.85, 0.15)[state]),
               u2 = as.integer(stats::runif(length(state)) < c(0.8, 0.2)[state]),
               u3 = as.integer(stats::runif(length(state)) < c(0.9, 0.25)[state]),
               y1 = stats::rnorm(length(state), c(0, 2.5)[state], c(1, 1.3)[state]),
               y2 = stats::rnorm(length(state), c(1, -1.5)[state], c(0.8, 1)[state]))
  })
}
nested <- two_level_data()
binary <- c("u1", "u2", "u3")
bayes_two <- function(...) suppressMessages(multilpa(..., estimator = "bayes"))
classes <- suppressMessages(multilca(nested, binary, id = "school", n_profiles = 2,
                                     n_group_classes = 2, estimator = "bayes", n_chains = 4,
                                     n_iter = 1200, burn_in = 400, seed = 1))

test_that("a draw from weights of one column takes that column for every row", {
  expect_identical(latents:::.latents_gibbs_lta_draw(matrix(c(0.2, 1, 3), 3L, 1L)), rep(1L, 3L))
})

test_that("the group classes' weights equal an enumeration of every row's class", {
  emission <- withr::with_seed(12, matrix(log(stats::runif(14, 0.05, 1)), 7L, 2L))
  group <- c(1L, 1L, 1L, 2L, 2L, 3L, 3L)
  group_sizes <- c(0.3, 0.5, 0.2)
  sizes <- rbind(c(0.7, 0.3), c(0.4, 0.6), c(0.1, 0.9))
  weights <- latents:::.latents_gibbs_two_level_weights(emission, group, 3L, group_sizes, sizes)
  # P(rows of a group, group class h), every assignment of its rows to the
  # classes written out.
  joint <- vapply(seq_len(3L), function(one) {
    rows <- which(group == one)
    assignments <- as.matrix(expand.grid(rep(list(1:2), length(rows))))
    vapply(seq_len(3L), function(group_class) {
      group_sizes[group_class] * sum(apply(assignments, 1L, function(assignment) {
        prod(sizes[group_class, assignment] * exp(emission[cbind(rows, assignment)]))
      }))
    }, numeric(1))
  }, numeric(3))
  expect_equal(weights$log_likelihood, sum(log(colSums(joint))), tolerance = 1e-12)
  expect_equal(weights$groups, t(joint) / colSums(joint), tolerance = 1e-12)
  expect_equal(rowSums(weights$groups), rep(1, 3L), tolerance = 1e-14)
})

test_that("relabelling restores the classes and then the group classes", {
  # Two chains holding the same draws: the second with its three classes in
  # the order 2, 3, 1 and its three group classes in the order 3, 1, 2.
  draws <- withr::with_seed(23, {
    means <- matrix(rep(c(-4, 0, 4), each = 150L), 150L) + stats::rnorm(450, 0, 0.1)
    centre <- rbind(c(0.8, 0.1, 0.1), c(0.1, 0.8, 0.1), c(0.1, 0.1, 0.8))
    sizes <- array(rep(centre, each = 150L) + stats::runif(1350, -0.02, 0.02), c(150L, 3L, 3L))
    list(means = means, sizes = sizes, groups = matrix(rep(c(0.5, 0.3, 0.2), each = 150L), 150L) +
           stats::runif(450, -0.02, 0.02))
  })
  pack <- function(class_order, group_order) {
    do.call(rbind, lapply(seq_len(150L), function(draw) {
      c(draws$means[draw, class_order], as.vector(draws$sizes[draw, group_order, class_order]),
        draws$groups[draw, group_order])
    }))
  }
  chains <- list(list(draws = pack(1:3, 1:3), log_likelihood = rep(0, 150L)),
                 list(draws = pack(c(2L, 3L, 1L), c(3L, 1L, 2L)), log_likelihood = rep(0, 150L)))
  labels <- data.frame(parameter = rep(c("mean", "class_size", "group_class_size"), c(3, 9, 3)),
                       group_class = c(rep(NA, 3), rep(1:3, 3), 1:3),
                       class = c(1:3, rep(1:3, each = 3), rep(NA, 3)),
                       indicator = c(rep("y", 3), rep(NA, 12)), category = NA_character_)
  fit <- latents:::.latents_bayes_result(
    chains, list(n_classes = 3L, n_chains = 2L, n_iter = 150L, burn_in = 0L, thin = 1L, pivot = "ml"),
    log_prior = function(raw) rep(0, nrow(raw)), pivot = matrix(c(-4, 0, 4), 3L), columns = 1:3,
    scale = 1, labels = labels, conditional = function(draw) matrix(1 / 3, 2L, 3L),
    model = "multilpa", vars = "y", priors = "none", call = NULL, class_columns = 1:3,
    shares = matrix(1 / 3, 300L, 3L), draw_names = sprintf("p%d", 1:15),
    second_level = list(n = 3L, columns = 4:12, size_columns = 13:15,
                        pivot = rbind(c(0.8, 0.1, 0.1), c(0.1, 0.8, 0.1), c(0.1, 0.1, 0.8)),
                        shares = rbind(draws$groups, draws$groups[, c(3L, 1L, 2L)])))
  relabelled <- unname(as.matrix(fit$draws[sprintf("p%d", 1:15)]))
  expect_equal(relabelled[1:150, ], pack(1:3, 1:3), tolerance = 1e-14)
  expect_equal(relabelled[151:300, ], pack(1:3, 1:3), tolerance = 1e-14)
  expect_equal(fit$chains$relabelled, c(0, 1))
  expect_equal(fit$chains$relabelled_groups, c(0, 1))
  expect_equal(fit$chains$smallest_group_class, rep(min(colMeans(draws$groups)), 2L),
               tolerance = 1e-14)
  expect_equal(fit$relabelled_groups, 0.5)
})

test_that("the result holds the posterior of every parameter of the two-level model", {
  expect_s3_class(classes, "latents_bayes")
  table <- as.data.frame(classes)
  expect_identical(names(table)[1:5], c("parameter", "group_class", "class", "indicator", "category"))
  # Two group class sizes, two class sizes in each group class, and two
  # response probabilities per class and item.
  expect_identical(as.vector(table(table$parameter)[c("class_size", "group_class_size",
                                                      "response_probability")]),
                   c(4L, 2L, 12L))
  expect_true(all(table$rhat < 1.1))
  expect_output(print(classes), "two-level latent class")
  expect_output(print(classes), "Group classes relabelled")
  expect_identical(summary(classes), table)
})

test_that("every draw is a set of probabilities at both levels", {
  draws <- as.data.frame(classes, what = "draws")
  expect_equal(draws[["group_class_size[1]"]] + draws[["group_class_size[2]"]],
               rep(1, nrow(draws)), tolerance = 1e-12)
  invisible(lapply(1:2, function(group_class) {
    expect_equal(draws[[sprintf("class_size[%d,1]", group_class)]] +
                   draws[[sprintf("class_size[%d,2]", group_class)]],
                 rep(1, nrow(draws)), tolerance = 1e-12)
  }))
  expect_equal(draws[["response_probability[1,u1,0]"]] + draws[["response_probability[1,u1,1]"]],
               rep(1, nrow(draws)), tolerance = 1e-12)
})

test_that("the posteriors have a row per row of the data and a row per group", {
  rows <- as.data.frame(classes, what = "posteriors")
  expect_identical(nrow(rows), nrow(nested))
  expect_identical(rows$school, nested$school)
  expect_equal(rows$probability_1 + rows$probability_2, rep(1, nrow(rows)), tolerance = 1e-12)
  # The groups' table comes from the verb that gives it for a
  # maximum-likelihood fit, in its two formats.
  groups <- get_results(classes, "group_posteriors", format = "wide")
  expect_identical(groups$group, unique(nested$school))
  expect_identical(groups$group_size, as.vector(table(factor(nested$school, unique(nested$school)))))
  expect_equal(groups$posterior_group_class_1 + groups$posterior_group_class_2,
               rep(1, nrow(groups)), tolerance = 1e-12)
  expect_identical(groups$group_class,
                   max.col(as.matrix(groups[c("posterior_group_class_1",
                                              "posterior_group_class_2")]),
                           ties.method = "first"))
  long <- get_results(classes, "group_posteriors")
  expect_identical(names(long), c("group", "group_size", "group_class", "posterior", "modal"))
  expect_identical(nrow(long), 2L * nrow(groups))
  expect_identical(long$posterior, c(groups$posterior_group_class_1,
                                     groups$posterior_group_class_2))
  expect_identical(long$group_class[long$modal], groups$group_class[order(groups$group_class)])
  ml <- suppressMessages(multilca(nested, binary, id = "school", n_profiles = 2,
                                  n_group_classes = 2, n_starts = 2, seed = 1))
  expect_identical(setdiff(names(get_results(ml, "group_posteriors")), names(long)),
                   "log_likelihood")
  expect_error(get_results(classes, "group_posteriors", format = "other"),
               class = "latents_bad_argument")
  # The selector of as.data.frame() has no such value.
  expect_error(as.data.frame(classes, what = "group_posteriors"))
  single <- suppressMessages(lca(nested, binary, n_classes = 2, estimator = "bayes", n_chains = 2,
                                 n_iter = 300, seed = 1))
  expect_error(get_results(single, "group_posteriors"), class = "latents_bad_argument")
})

test_that("the posterior means are close to the maximum likelihood estimates", {
  ml <- suppressMessages(multilca(nested, binary, id = "school", n_profiles = 2,
                                  n_group_classes = 2, n_starts = 5, seed = 1))
  table <- as.data.frame(classes)
  sizes <- table[table$parameter == "class_size", ]
  ours <- matrix(sizes$mean[order(sizes$class, sizes$group_class)], 2L)
  # The pivot is this fit, so the labels agree; the uniform priors and 600
  # rows leave the posterior means within a few posterior standard deviations.
  expect_true(all(abs(ours - unname(as.matrix(ml$profile_probabilities))) < 0.1))
  groups <- table[table$parameter == "group_class_size", ]
  expect_true(all(abs(groups$mean - as.vector(ml$group_probabilities)) < 0.15))
  # The groups are classified as by the ML fit, but for those near the middle.
  # (The fit's matrix of group posteriors has the groups in their order of
  # appearance, as the sampler's table has.)
  assigned <- get_results(classes, "group_posteriors", format = "wide")
  expect_identical(nrow(ml$group_posteriors), nrow(assigned))
  expect_gt(mean(assigned$group_class == max.col(ml$group_posteriors, ties.method = "first")), 0.9)
})

test_that("a seed reproduces the draws and leaves the caller's random stream alone", {
  run <- function() {
    bayes_two(nested, c("u1", "y1"), id = "school", n_profiles = 2, categorical = "u1",
              n_chains = 2, n_iter = 200, seed = 9)
  }
  set.seed(77)
  before <- stats::runif(1)
  set.seed(77)
  first <- run()
  expect_identical(stats::runif(1), before)
  expect_identical(as.data.frame(first, what = "draws"), as.data.frame(run(), what = "draws"))
})

test_that("continuous and mixed indicators, shared variances and missing values are fitted", {
  holes <- nested
  withr::with_seed(8, {
    holes$y1[sample(nrow(holes), 40L)] <- NA
    holes$u1[sample(nrow(holes), 40L)] <- NA
  })
  expect_error(bayes_two(holes, c("u1", "y1", "y2"), id = "school", n_profiles = 2,
                         categorical = "u1", n_chains = 2, n_iter = 200, seed = 1),
               class = "latents_bad_data")
  fit <- bayes_two(holes, c("u1", "y1", "y2"), id = "school", n_profiles = 2, categorical = "u1",
                   variance_model = "equal", missing = "fiml", n_chains = 2, n_iter = 800,
                   burn_in = 300, seed = 1)
  table <- as.data.frame(fit)
  variances <- table[table$parameter == "variance", ]
  expect_identical(variances$indicator, c("y1", "y2"))
  expect_true(all(is.na(variances$class)))
  means <- table[table$parameter == "mean" & table$indicator == "y1", ]
  expect_equal(sort(means$mean), c(0, 2.5), tolerance = 0.2)
  expect_identical(nrow(as.data.frame(fit, what = "posteriors")), nrow(holes))
  expect_output(print(fit), "two-level latent profile")
})

test_that("one group class is the single-level model", {
  one <- bayes_two(nested, binary, id = "school", n_profiles = 2, n_group_classes = 1,
                   categorical = binary, n_chains = 2, n_iter = 6000, burn_in = 1000, seed = 3)
  single <- suppressMessages(lca(nested, binary, n_classes = 2, estimator = "bayes", n_chains = 2,
                                 n_iter = 6000, burn_in = 1000, seed = 3))
  ours <- as.data.frame(one)
  theirs <- as.data.frame(single)
  expect_equal(ours$mean[ours$parameter == "group_class_size"], 1)
  pick <- function(table, parameter) {
    rows <- table[table$parameter == parameter, ]
    rows[order(rows$class, rows$indicator, rows$category), ]
  }
  # Two samplers of one posterior: the means differ by Monte Carlo error only.
  # Each mean has the standard error sd / sqrt(ess); five of the two combined.
  # (Chains of 40000 kept draws gave 0.5168 and 0.5174 for the first class
  # size, each with a standard error of 0.0007 to 0.0008.)
  within_error <- function(parameter) {
    a <- pick(ours, parameter)
    b <- pick(theirs, parameter)
    abs(a$mean - b$mean) / sqrt(a$sd^2 / a$ess + b$sd^2 / b$ess)
  }
  expect_lt(max(within_error("class_size")), 5)
  expect_lt(max(within_error("response_probability")), 5)
  expect_equal(pick(ours, "response_probability")$sd, pick(theirs, "response_probability")$sd,
               tolerance = 0.1)
})

test_that("arguments the sampler does not have are refused by name", {
  expect_error(bayes_two(nested, binary, id = "school", n_profiles = 2, categorical = binary,
                         n_starts = 3), class = "latents_bad_argument", regexp = "n_starts")
  expect_error(bayes_two(nested, binary, id = "school", n_profiles = 2, categorical = binary,
                         profile_covariates = "y1"),
               class = "latents_bad_argument", regexp = "profile_covariates")
  expect_error(bayes_two(nested, binary, id = "school", n_profiles = 2, categorical = binary,
                         sweeps = 10), class = "latents_bad_argument", regexp = "sweeps")
  expect_error(bayes_two(nested, binary, id = "school", n_profiles = 2, categorical = binary,
                         group_prior = -1), class = "latents_bad_argument", regexp = "group_prior")
  expect_error(bayes_two(nested, binary, id = "school", n_profiles = 2, categorical = binary,
                         n_group_classes = 0), class = "latents_bad_argument")
  expect_error(bayes_two(nested, binary, n_profiles = 2, categorical = binary),
               class = "latents_bad_argument", regexp = "id")
  expect_error(bayes_two(nested, binary, id = "school", n_profiles = 1, categorical = binary),
               class = "latents_unidentified")
  expect_error(suppressMessages(multilca(nested, binary, id = "school", n_profiles = 2,
                                         estimator = "bayes", ordinal = "u1")),
               class = "latents_bad_argument", regexp = "ordinal")
})

test_that("the sampler's settings are refused by the maximum likelihood estimator", {
  expect_error(multilpa(nested, binary, id = "school", n_profiles = 2, categorical = binary,
                        n_chains = 2), class = "latents_bad_argument", regexp = "n_chains")
  expect_error(multilpa(nested, binary, id = "school", n_profiles = 2, categorical = binary,
                        estimator = "mcmc"), class = "latents_bad_argument")
  expect_error(enumerate_classes(nested, binary, id = "school", n_profiles = 1:2,
                                 categorical = binary, estimator = "bayes"),
               class = "latents_bad_argument", regexp = "estimator")
})

test_that("estimator = \"ml\" is the fit without the argument", {
  named <- suppressMessages(multilpa(nested, binary, id = "school", n_profiles = 2,
                                     categorical = binary, n_starts = 2, seed = 1, estimator = "ml"))
  plain <- suppressMessages(multilpa(nested, binary, id = "school", n_profiles = 2,
                                     categorical = binary, n_starts = 2, seed = 1))
  expect_identical(named$log_likelihood, plain$log_likelihood)
  expect_identical(named$profile_probabilities, plain$profile_probabilities)
  # The formals after the released ones: `estimator`, the third level's
  # `cluster` and `n_cluster_classes`, then the sampler's settings in `...`.
  expect_identical(tail(names(formals(multilpa)), 4L),
                   c("estimator", "cluster", "n_cluster_classes", "..."))
})
