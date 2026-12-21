# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# Bayesian latent transition analysis, lta(estimator = "bayes"): a transition
# matrix per step (transitions = "occasion") and items of more than two
# categories. The basic model is in test-bayes-lta.R.
#   Mplus 9.1.1   ESTIMATOR = BAYES on three two-occasion datasets with items of
#                 two to four categories (one with normal indicators and
#                 missing values), each run as K^2 classes with tied
#                 measurement and ordered probit thresholds free in every
#                 class, N(0, 1) on each: a uniform prior on the response
#                 probabilities. Two occasions have one step, so both values
#                 of `transitions` are this model and both are compared;
#                 fixtures/make-bayes-lta-poly-mplus.R.
#   Stan 2.32.2   NUTS on the likelihood with the profiles summed out by the
#                 forward recursion, a transition matrix per step: three
#                 occasions with items of three categories and a normal
#                 indicator; four occasions, three profiles, binary items;
#                 fixtures/make-bayes-extensions-stan.R.
#   independent   a sampler written here: three occasions, a matrix per step,
#                 an item of three categories, a binary item and a normal
#                 indicator with missing values; every unit's sequence drawn
#                 from its probabilities over all 2^3 sequences.
#   recovery      four occasions drawn in base R from known parameters, items
#                 of three categories, three seeds.
# Programs that do not fit the model: Mplus's Bayes estimator takes one
# categorical latent variable, so three or more occasions cannot be stated
# (K^T free proportions are not a first-order chain); Latent GOLD has no
# posterior sampling.

occasion_covers <- c("lta()", "as.data.frame.latents_bayes()")
occasion_data <- function(file) utils::read.csv(reference_data(file.path("data", file)))
occasion_pair <- \(text) if (is.na(text)) NULL else as.numeric(strsplit(text, ", ")[[1L]])
occasion_fit <- function(row, transitions, n_iter = 6000, burn_in = 1000, n_chains = 4) {
  data <- occasion_data(row$data)
  items <- setdiff(names(data), c("id", "time"))
  arguments <- c(
    list(data, items, id = "id", n_profiles = row$n_profiles, time = "time", estimator = "bayes",
         categorical = grep("^u", items, value = TRUE), transitions = transitions, n_chains = n_chains,
         n_iter = n_iter, burn_in = burn_in, seed = 1, class_prior = row$class_prior,
         transition_prior = row$transition_prior),
    if (anyNA(data)) list(missing = "fiml"),
    if (!is.null(occasion_pair(row$mean_prior))) list(mean_prior = occasion_pair(row$mean_prior)),
    if (!is.null(occasion_pair(row$variance_prior))) list(variance_prior = occasion_pair(row$variance_prior)))
  suppressMessages(do.call(lta, arguments))
}

test_that("items of two to four categories agree with Mplus's Bayes estimator, under both transition models", {
  mplus <- reference_fixture("fixtures/bayes-lta-poly-mplus.json")
  invisible(lapply(mplus$cases$case, \(case) {
    row <- mplus$cases[mplus$cases$case == case, ]
    theirs <- mplus$posterior[mplus$posterior$case == case, ]
    invisible(lapply(c("homogeneous", "occasion"), \(transitions) {
      # Two occasions: the one step moves into occasion 2.
      if (identical(transitions, "occasion")) theirs$occasion[theirs$parameter == "transition"] <- 2L
      bayes_expect_posterior(occasion_fit(row, transitions), theirs, mplus,
                             sprintf("%s, transitions = \"%s\"", case, transitions), "Mplus",
                             "2 chains of 10000 kept draws", occasion_covers)
    }))
  }))
})

test_that("a transition matrix per step agrees with Stan's sampler on the marginal likelihood", {
  stan <- reference_fixture("fixtures/bayes-extensions-stan.json")
  cases <- stan$cases[stan$cases$model == "lta", ]
  invisible(lapply(cases$case, \(case) {
    row <- cases[cases$case == case, ]
    theirs <- stan$posterior[stan$posterior$case == case, ]
    bayes_expect_posterior(occasion_fit(row, "occasion"), theirs, stan, case, "Stan", row$draws, occasion_covers)
  }))
})

# ---- three occasions, a matrix per step: a sampler written here -----------------------

# Two profiles, three occasions; an item of three categories, a binary item
# and a normal indicator, 8% of the values missing. Each sweep computes, unit
# by unit, the probability of each of the eight sequences of profiles (a
# missing value has no factor), draws one, and then draws the parameters from
# their conjugate conditionals. Nothing of the package is used.
stepped_panel <- function(seed = 4701L, n = 300L) {
  set.seed(seed)
  steps <- list(rbind(c(0.85, 0.15), c(0.3, 0.7)), rbind(c(0.55, 0.45), c(0.5, 0.5)))
  states <- matrix(NA_integer_, n, 3L)
  states[, 1L] <- sample(1:2, n, replace = TRUE, prob = c(0.55, 0.45))
  states[, 2L] <- 1L + (stats::runif(n) < steps[[1L]][states[, 1L], 2L])
  states[, 3L] <- 1L + (stats::runif(n) < steps[[2L]][states[, 2L], 2L])
  state <- as.vector(states)
  three <- rbind(c(0.7, 0.2, 0.1), c(0.1, 0.3, 0.6))
  uniform <- stats::runif(3L * n)
  data <- data.frame(id = rep(seq_len(n), times = 3L), time = rep(1:3, each = n),
                     u1 = (uniform > three[state, 1L]) + (uniform > three[state, 1L] + three[state, 2L]),
                     u2 = as.integer(stats::runif(3L * n) < c(0.8, 0.2)[state]),
                     y1 = round(stats::rnorm(3L * n, c(0, 1.8)[state], c(1, 1.4)[state]), 6L))
  hidden <- matrix(stats::runif(3L * n * 3L) < 0.08, 3L * n)
  data[c("u1", "u2", "y1")][hidden] <- NA
  data
}
stepped_sampler <- function(data, n_iter, burn_in, seed) {
  set.seed(seed)
  n <- length(unique(data$id))
  at <- \(column) matrix(data[[column]][order(data$time, data$id)], n, 3L)
  u1 <- at("u1"); u2 <- at("u2"); y1 <- at("y1")
  sequences <- as.matrix(expand.grid(1:2, 1:2, 1:2))
  parameters <- list(initial = c(0.5, 0.5), steps = rep(list(rbind(c(0.7, 0.3), c(0.3, 0.7))), 2L),
                     p1 = rbind(c(0.6, 0.3, 0.1), c(0.1, 0.3, 0.6)), p2 = c(0.7, 0.3), mean = c(0, 2),
                     variance = c(1, 1))
  log_density <- \(occasion, profile) {
    one <- log(parameters$p1[profile, u1[, occasion] + 1L])
    two <- stats::dbinom(u2[, occasion], 1L, parameters$p2[profile], log = TRUE)
    normal <- stats::dnorm(y1[, occasion], parameters$mean[profile], sqrt(parameters$variance[profile]), log = TRUE)
    ifelse(is.na(one), 0, one) + ifelse(is.na(two), 0, two) + ifelse(is.na(normal), 0, normal)
  }
  kept <- matrix(NA_real_, n_iter - burn_in, 24L)
  # A `for` loop over sweeps: a Markov chain, each sweep drawn given the last.
  for (sweep in seq_len(n_iter)) {
    log_joint <- vapply(seq_len(8L), \(s) {
      path <- sequences[s, ]
      log(parameters$initial[path[1L]]) + log(parameters$steps[[1L]][path[1L], path[2L]]) +
        log(parameters$steps[[2L]][path[2L], path[3L]]) +
        log_density(1L, path[1L]) + log_density(2L, path[2L]) + log_density(3L, path[3L])
    }, numeric(n))
    # One sequence per unit by the Gumbel maximum.
    drawn <- sequences[max.col(log_joint - log(-log(matrix(stats::runif(n * 8L), n))), ties.method = "first"), ]
    parameters$initial <- bayes_dirichlet_rows(matrix(1 + tabulate(drawn[, 1L], 2L), 1L))[1L, ]
    parameters$steps <- lapply(1:2, \(step) {
      bayes_dirichlet_rows(1 + table(factor(drawn[, step], 1:2), factor(drawn[, step + 1L], 1:2)))
    })
    parameters$p1 <- bayes_dirichlet_rows(1 + table(factor(drawn, 1:2), factor(u1, 0:2)))
    parameters$p2 <- vapply(1:2, \(k) stats::rbeta(1L, 1 + sum(u2[drawn == k] == 1L, na.rm = TRUE),
                                                  1 + sum(u2[drawn == k] == 0L, na.rm = TRUE)), numeric(1))
    parameters$mean <- vapply(1:2, \(k) {
      values <- y1[drawn == k & !is.na(y1)]
      precision <- 1 / 100 + length(values) / parameters$variance[k]
      stats::rnorm(1L, (sum(values) / parameters$variance[k]) / precision, sqrt(1 / precision))
    }, numeric(1))
    parameters$variance <- vapply(1:2, \(k) {
      values <- y1[drawn == k & !is.na(y1)]
      1 / stats::rgamma(1L, 1 + length(values) / 2, 1 + sum((values - parameters$mean[k])^2) / 2)
    }, numeric(1))
    if (sweep > burn_in) {
      kept[sweep - burn_in, ] <- c(parameters$initial, as.vector(parameters$steps[[1L]]),
                                   as.vector(parameters$steps[[2L]]), as.vector(parameters$p1),
                                   1 - parameters$p2, parameters$p2, parameters$mean, parameters$variance)
    }
  }
  kept
}
stepped_layout <- function() {
  row <- \(parameter, class, to = NA_integer_, occasion = NA_integer_, indicator = NA_character_,
           category = NA_character_) {
    data.frame(parameter = parameter, class = class, to = to, occasion = occasion, indicator = indicator,
               category = category)
  }
  rbind(row("initial", 1:2),
        row("transition", rep(1:2, 2L), rep(1:2, each = 2L), 2L), row("transition", rep(1:2, 2L), rep(1:2, each = 2L), 3L),
        row("response_probability", rep(1:2, 3L), indicator = "u1", category = rep(c("0", "1", "2"), each = 2L)),
        row("response_probability", 1:2, indicator = "u2", category = "0"),
        row("response_probability", 1:2, indicator = "u2", category = "1"),
        row("mean", 1:2, indicator = "y1"), row("variance", 1:2, indicator = "y1"))
}

test_that("with a matrix per step the posterior agrees with a sampler that enumerates the sequences", {
  data <- stepped_panel()
  # Two chains of 11000 sweeps, the first 1000 of each discarded.
  draws <- rbind(stepped_sampler(data, 11000L, 1000L, 611L), stepped_sampler(data, 11000L, 1000L, 612L))
  theirs <- bayes_reference_table(stepped_layout(), draws)
  fit <- suppressMessages(lta(data, c("u1", "u2", "y1"), id = "id", n_profiles = 2, time = "time",
                              estimator = "bayes", categorical = c("u1", "u2"), transitions = "occasion",
                              missing = "fiml", n_chains = 4, n_iter = 6000, burn_in = 1000, seed = 1,
                              mean_prior = c(0, 100), variance_prior = c(1, 1)))
  bayes_expect_posterior(
    fit, theirs,
    "independent: a Gibbs sampler written in the test that draws each unit's sequence from all 2^3 sequences by enumeration, a transition matrix per step",
    "three occasions, an item of three categories, a binary item and a normal indicator, 8% missing",
    "the enumeration sampler", "2 chains of 10000 kept draws", occasion_covers)
})

# ---- recovery -----------------------------------------------------------------------

recovery_steps <- list(rbind(c(0.85, 0.15), c(0.2, 0.8)), rbind(c(0.6, 0.4), c(0.4, 0.6)),
                       rbind(c(0.75, 0.25), c(0.1, 0.9)))
recovery_start <- c(0.6, 0.4)
recovery_items <- list(rbind(c(0.7, 0.2, 0.1), c(0.1, 0.3, 0.6)), rbind(c(0.6, 0.3, 0.1), c(0.15, 0.25, 0.6)),
                       rbind(c(0.65, 0.25, 0.1), c(0.1, 0.2, 0.7)), rbind(c(0.75, 0.15, 0.1), c(0.2, 0.3, 0.5)))
recovery_panel <- function(seed, n) {
  set.seed(seed)
  states <- matrix(NA_integer_, n, 4L)
  states[, 1L] <- sample(1:2, n, replace = TRUE, prob = recovery_start)
  invisible(lapply(1:3, \(step) {
    states[, step + 1L] <<- 1L + (stats::runif(n) < recovery_steps[[step]][states[, step], 2L])
  }))
  state <- as.vector(states)
  items <- vapply(recovery_items, \(item) {
    uniform <- stats::runif(length(state))
    (uniform > item[state, 1L]) + (uniform > item[state, 1L] + item[state, 2L])
  }, numeric(length(state)))
  cbind(data.frame(id = rep(seq_len(n), times = 4L), time = rep(1:4, each = n)),
        stats::setNames(as.data.frame(items), sprintf("u%d", 1:4)))
}
recovery_truth <- function() {
  row <- \(parameter, class, to = NA_integer_, occasion = NA_integer_, indicator = NA_character_,
           category = NA_character_, mean) {
    data.frame(parameter = parameter, class = class, to = to, occasion = occasion, indicator = indicator,
               category = category, mean = mean)
  }
  rbind(row("initial", 1:2, mean = recovery_start),
        do.call(rbind, lapply(1:3, \(step) {
          row("transition", rep(1:2, 2L), rep(1:2, each = 2L), step + 1L, mean = as.vector(recovery_steps[[step]]))
        })),
        do.call(rbind, lapply(1:4, \(item) {
          row("response_probability", rep(1:2, 3L), indicator = sprintf("u%d", item),
              category = rep(c("0", "1", "2"), each = 2L), mean = as.vector(recovery_items[[item]]))
        })))
}

test_that("the posterior means recover a transition matrix per step and items of three categories", {
  n <- 500L
  invisible(lapply(c(711L, 712L, 713L), \(seed) {
    data <- recovery_panel(seed, n)
    items <- sprintf("u%d", 1:4)
    fit <- suppressMessages(lta(data, items, id = "id", n_profiles = 2, time = "time", estimator = "bayes",
                                categorical = items, transitions = "occasion", n_chains = 2, n_iter = 2500,
                                burn_in = 500, seed = 1))
    bayes_expect_recovery(
      fit, recovery_truth(),
      "independent: recovery of a two-profile latent transition model of four occasions with a transition matrix per step and four items of three categories drawn in base R",
      occasion_covers, sprintf("posterior means in posterior standard deviations, seed %d", seed),
      sprintf("n = %d units at four occasions", n))
  }))
})
