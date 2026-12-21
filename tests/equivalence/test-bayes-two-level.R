# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# Bayesian two-level latent class and profile analysis by Gibbs sampling,
# multilca(estimator = "bayes") and multilpa(estimator = "bayes"): group
# classes that differ in their class sizes, the measurement shared.
#   Stan 2.32.2   NUTS on the likelihood with both sets of classes summed out
#                 (per group, the sum over its group class of the product over
#                 its rows of the mixture over the classes), four datasets:
#                 binary items with 2 group classes and 3 classes; items of
#                 three categories with 3 group classes and 2 classes; normal
#                 indicators with class variances; binary items and normal
#                 indicators together; fixtures/make-bayes-extensions-stan.R.
#   independent   a sampler written here that does not sum the classes out:
#                 it draws every row's class given its group's group class,
#                 and every group's group class given its rows' classes. A
#                 binary item, an item of three categories and a normal
#                 indicator with a variance shared by the classes, 8% of the
#                 values missing.
#   recovery      data drawn in base R from known parameters, three seeds for
#                 each of two models.
# Programs that do not fit the model: Mplus's Bayes estimator has neither
# TYPE = TWOLEVEL MIXTURE nor a second categorical latent variable (its
# message is in equivalence/bayes-extensions/mplus/probe-twolevel.out), and
# the model cannot be restated with one class variable, a group's rows being
# exchangeable only given its group class; Latent GOLD has no posterior
# sampling; BayesLCA has one level.

two_level_data <- function(file) utils::read.csv(reference_data(file.path("data", file)))
two_level_pair <- \(text) as.numeric(strsplit(text, ", ")[[1L]])
two_level_fit <- function(row, n_iter = 6000, burn_in = 1000, n_chains = 4) {
  data <- two_level_data(row$data)
  items <- setdiff(names(data), "group")
  categorical <- grep("^u", items, value = TRUE)
  settings <- list(n_profiles = row$n_profiles, n_group_classes = row$n_group_classes, estimator = "bayes",
                   n_chains = n_chains, n_iter = n_iter, burn_in = burn_in, seed = 1, class_prior = row$class_prior,
                   group_prior = row$group_prior, item_prior = row$item_prior)
  # A model of categorical items alone is fitted through multilca().
  if (length(categorical) == length(items)) {
    return(suppressMessages(do.call(multilca, c(list(data, items, id = "group"), settings))))
  }
  suppressMessages(do.call(multilpa, c(
    list(data, items, id = "group", categorical = categorical, mean_prior = two_level_pair(row$mean_prior),
         variance_prior = two_level_pair(row$variance_prior)), settings)))
}
two_level_covers <- \(row_or_items) c(if (row_or_items) "multilca()" else "multilpa()", "as.data.frame.latents_bayes()")

test_that("the posterior agrees with Stan's sampler on the marginal likelihood of four two-level models", {
  stan <- reference_fixture("fixtures/bayes-extensions-stan.json")
  cases <- stan$cases[stan$cases$model == "two_level", ]
  invisible(lapply(cases$case, \(case) {
    row <- cases[cases$case == case, ]
    theirs <- stan$posterior[stan$posterior$case == case, ]
    bayes_expect_posterior(two_level_fit(row), theirs, stan, case, "Stan", row$draws,
                           two_level_covers(!any(theirs$parameter == "mean")))
  }))
})

# ---- a sampler written here, the classes not summed out ---------------------------------

# Two group classes, two classes; u1 binary, u2 of three categories, y1 normal
# with one variance for both classes; 8% of the values missing. Nothing of the
# package is used.
nested_data <- function(seed = 4801L, groups = 60L, size = 10L) {
  set.seed(seed)
  sizes <- rbind(c(0.85, 0.15), c(0.2, 0.8))
  group_class <- sample(1:2, groups, replace = TRUE, prob = c(0.55, 0.45))
  group <- rep(seq_len(groups), each = size)
  state <- 1L + (stats::runif(length(group)) < sizes[group_class[group], 2L])
  three <- rbind(c(0.7, 0.2, 0.1), c(0.1, 0.3, 0.6))
  uniform <- stats::runif(length(state))
  data <- data.frame(group = group, u1 = as.integer(stats::runif(length(state)) < c(0.8, 0.2)[state]),
                     u2 = (uniform > three[state, 1L]) + (uniform > three[state, 1L] + three[state, 2L]),
                     y1 = round(stats::rnorm(length(state), c(0, 2)[state], 1.2), 6L))
  hidden <- matrix(stats::runif(length(state) * 3L) < 0.08, length(state))
  data[c("u1", "u2", "y1")][hidden] <- NA
  data
}
nested_sampler <- function(data, n_iter, burn_in, seed) {
  set.seed(seed)
  group <- data$group
  n_groups <- max(group)
  parameters <- list(groups = c(0.5, 0.5), sizes = rbind(c(0.7, 0.3), c(0.3, 0.7)), p1 = c(0.7, 0.3),
                     p2 = rbind(c(0.6, 0.3, 0.1), c(0.1, 0.3, 0.6)), mean = c(0, 2), variance = 1)
  group_class <- sample(1:2, n_groups, replace = TRUE)
  none <- \(value) ifelse(is.na(value), 0, value)
  kept <- matrix(NA_real_, n_iter - burn_in, 19L)
  # A `for` loop over sweeps: a Markov chain, each sweep drawn given the last.
  for (sweep in seq_len(n_iter)) {
    # The class of every row given its group's group class.
    log_joint <- vapply(1:2, \(k) {
      log(parameters$sizes[group_class[group], k]) +
        none(stats::dbinom(data$u1, 1L, parameters$p1[k], log = TRUE)) +
        none(log(parameters$p2[k, data$u2 + 1L])) +
        none(stats::dnorm(data$y1, parameters$mean[k], sqrt(parameters$variance), log = TRUE))
    }, numeric(nrow(data)))
    class <- 1L + (stats::runif(nrow(data)) < 1 / (1 + exp(log_joint[, 1L] - log_joint[, 2L])))
    # The group class of every group given the classes of its rows.
    in_class <- table(factor(group, seq_len(n_groups)), factor(class, 1:2))
    log_group <- in_class %*% t(log(parameters$sizes)) + rep(log(parameters$groups), each = n_groups)
    group_class <- 1L + (stats::runif(n_groups) < 1 / (1 + exp(log_group[, 1L] - log_group[, 2L])))
    parameters$groups <- bayes_dirichlet_rows(matrix(1 + tabulate(group_class, 2L), 1L))[1L, ]
    parameters$sizes <- bayes_dirichlet_rows(1 + table(factor(group_class[group], 1:2), factor(class, 1:2)))
    parameters$p1 <- vapply(1:2, \(k) stats::rbeta(1L, 1 + sum(data$u1[class == k] == 1L, na.rm = TRUE),
                                                  1 + sum(data$u1[class == k] == 0L, na.rm = TRUE)), numeric(1))
    parameters$p2 <- bayes_dirichlet_rows(1 + table(factor(class, 1:2), factor(data$u2, 0:2)))
    seen <- !is.na(data$y1)
    parameters$mean <- vapply(1:2, \(k) {
      values <- data$y1[class == k & seen]
      precision <- 1 / 100 + length(values) / parameters$variance
      stats::rnorm(1L, (sum(values) / parameters$variance) / precision, sqrt(1 / precision))
    }, numeric(1))
    parameters$variance <- 1 / stats::rgamma(1L, 1 + sum(seen) / 2,
                                             1 + sum((data$y1[seen] - parameters$mean[class[seen]])^2) / 2)
    if (sweep > burn_in) {
      kept[sweep - burn_in, ] <- c(parameters$groups, as.vector(parameters$sizes), 1 - parameters$p1,
                                   parameters$p1, as.vector(parameters$p2), parameters$mean, parameters$variance)
    }
  }
  kept
}
nested_layout <- function() {
  row <- \(parameter, group_class = NA_integer_, class = NA_integer_, indicator = NA_character_,
           category = NA_character_) {
    data.frame(parameter = parameter, group_class = group_class, class = class, indicator = indicator,
               category = category)
  }
  rbind(row("group_class_size", 1:2), row("class_size", rep(1:2, 2L), rep(1:2, each = 2L)),
        row("response_probability", class = 1:2, indicator = "u1", category = "0"),
        row("response_probability", class = 1:2, indicator = "u1", category = "1"),
        row("response_probability", class = rep(1:2, 3L), indicator = "u2",
            category = rep(c("0", "1", "2"), each = 2L)),
        row("mean", class = 1:2, indicator = "y1"), row("variance", indicator = "y1"))
}

test_that("the posterior agrees with a sampler that draws the two levels in turn", {
  data <- nested_data()
  # Two chains of 11000 sweeps, the first 1000 of each discarded.
  draws <- rbind(nested_sampler(data, 11000L, 1000L, 621L), nested_sampler(data, 11000L, 1000L, 622L))
  # The sampler written here does not relabel: its two chains must sit in one
  # labelling for their draws to be pooled. Class 1 has the lower mean of y1
  # and group class 1 the larger share of class 1 in every draw of this data.
  mean_columns <- 17:18
  expect_true(all(draws[, mean_columns[1L]] < draws[, mean_columns[2L]]))
  expect_true(all(draws[, 3L] > draws[, 4L]))
  theirs <- bayes_reference_table(nested_layout(), draws)
  fit <- suppressMessages(multilpa(data, c("u1", "u2", "y1"), id = "group", n_profiles = 2, n_group_classes = 2,
                                   categorical = c("u1", "u2"), variance_model = "equal", missing = "fiml",
                                   estimator = "bayes", n_chains = 4, n_iter = 6000, burn_in = 1000, seed = 1,
                                   mean_prior = c(0, 100), variance_prior = c(1, 1)))
  bayes_expect_posterior(
    fit, theirs,
    "independent: a Gibbs sampler written in the test that draws every row's class given its group's group class and every group's group class given its rows' classes",
    "60 groups of 10 rows, a binary item, an item of three categories and a normal indicator with a shared variance, 8% missing",
    "the two-step sampler", "2 chains of 10000 kept draws", c("multilpa()", "as.data.frame.latents_bayes()"))
})

# ---- recovery ----------------------------------------------------------------------------

recovery_groups <- c(0.55, 0.45)
recovery_sizes <- rbind(c(0.8, 0.2), c(0.25, 0.75))
recovery_three <- list(rbind(c(0.7, 0.2, 0.1), c(0.1, 0.3, 0.6)), rbind(c(0.6, 0.3, 0.1), c(0.15, 0.25, 0.6)),
                       rbind(c(0.65, 0.25, 0.1), c(0.1, 0.2, 0.7)), rbind(c(0.75, 0.15, 0.1), c(0.2, 0.3, 0.5)))
recovery_means <- rbind(c(0, 1, -1), c(2.5, -1.5, 1.5))
recovery_variances <- rbind(c(1, 0.64, 1.44), c(2.25, 1, 0.81))
recovery_nested <- function(seed, model, groups = 100L, size = 10L) {
  set.seed(seed)
  group_class <- sample(1:2, groups, replace = TRUE, prob = recovery_groups)
  group <- rep(seq_len(groups), each = size)
  state <- 1L + (stats::runif(length(group)) < recovery_sizes[group_class[group], 2L])
  items <- if (identical(model, "categorical")) {
    values <- vapply(recovery_three, \(item) {
      uniform <- stats::runif(length(state))
      (uniform > item[state, 1L]) + (uniform > item[state, 1L] + item[state, 2L])
    }, numeric(length(state)))
    stats::setNames(as.data.frame(values), sprintf("u%d", 1:4))
  } else {
    values <- recovery_means[state, ] + matrix(stats::rnorm(length(state) * 3L), length(state)) *
      sqrt(recovery_variances[state, ])
    stats::setNames(as.data.frame(values), sprintf("y%d", 1:3))
  }
  cbind(data.frame(group = group), items)
}
recovery_table <- function(model) {
  row <- \(parameter, group_class = NA_integer_, class = NA_integer_, indicator = NA_character_,
           category = NA_character_, mean) {
    data.frame(parameter = parameter, group_class = group_class, class = class, indicator = indicator,
               category = category, mean = mean)
  }
  rbind(row("group_class_size", 1:2, mean = recovery_groups),
        row("class_size", rep(1:2, 2L), rep(1:2, each = 2L), mean = as.vector(recovery_sizes)),
        if (identical(model, "categorical")) {
          do.call(rbind, lapply(1:4, \(item) {
            row("response_probability", class = rep(1:2, 3L), indicator = sprintf("u%d", item),
                category = rep(c("0", "1", "2"), each = 2L), mean = as.vector(recovery_three[[item]]))
          }))
        } else {
          rbind(row("mean", class = rep(1:2, 3L), indicator = rep(sprintf("y%d", 1:3), each = 2L),
                    mean = as.vector(recovery_means)),
                row("variance", class = rep(1:2, 3L), indicator = rep(sprintf("y%d", 1:3), each = 2L),
                    mean = as.vector(recovery_variances)))
        })
}

test_that("the posterior means recover the parameters of both levels", {
  invisible(lapply(c("categorical", "normal"), \(model) {
    invisible(lapply(c(721L, 722L, 723L), \(seed) {
      data <- recovery_nested(seed, model)
      items <- setdiff(names(data), "group")
      settings <- list(data, items, id = "group", n_profiles = 2, n_group_classes = 2, estimator = "bayes",
                       n_chains = 2, n_iter = 2500, burn_in = 500, seed = 1)
      fit <- suppressMessages(do.call(if (identical(model, "categorical")) multilca else multilpa, settings))
      bayes_expect_recovery(
        fit, recovery_table(model),
        sprintf("independent: recovery of a two-level model of 2 group classes and 2 classes with %s drawn in base R",
                if (identical(model, "categorical")) "four items of three categories" else "three normal indicators"),
        two_level_covers(identical(model, "categorical")),
        sprintf("posterior means in posterior standard deviations, %s indicators, seed %d", model, seed),
        "100 groups of 10 rows")
    }))
  }))
})
