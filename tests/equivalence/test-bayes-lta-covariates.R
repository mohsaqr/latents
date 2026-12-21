# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# Bayesian latent transition analysis with covariates of the initial and the
# transition probabilities, lta(estimator = "bayes", initial_covariates = ,
# transition_covariates = ): the logit coefficients are drawn by a
# Metropolis-Hastings step inside the Gibbs sampler.
#   Stan 2.32.2   NUTS on the likelihood with the profiles summed out, three
#                 occasions, two and three profiles, the priors of the package
#                 (three profiles: the initial coefficients of the profiles
#                 are correlated a priori, and every draw's coefficients are
#                 restated against the profile that is last after
#                 relabelling); fixtures/make-bayes-lta-covariates-stan.R.
#   independent   a sampler written here: every unit's sequence drawn from its
#                 probabilities over all 2^3 sequences, the coefficients by
#                 random-walk Metropolis steps (the package proposes from a t
#                 distribution at the conditional mode instead).
#   recovery      four occasions drawn in base R from known coefficients, three
#                 seeds.
# Programs that do not fit the model: Mplus's Bayes estimator takes one
# categorical latent variable, and a two-occasion model restated as K^2
# classes regressed on the covariates is another model (the probability of the
# first profile is then not a logit linear in the covariate); Latent GOLD has
# no posterior sampling.

covariate_covers <- c("lta()", "as.data.frame.latents_bayes()")

test_that("the posterior with covariates agrees with Stan's sampler on the marginal likelihood", {
  stan <- reference_fixture("fixtures/bayes-lta-covariates-stan.json")
  invisible(lapply(stan$cases$case, \(case) {
    row <- stan$cases[stan$cases$case == case, ]
    data <- utils::read.csv(reference_data(file.path("data", row$data)))
    items <- grep("^u", names(data), value = TRUE)
    fit <- suppressMessages(lta(data, items, id = "id", n_profiles = row$n_profiles, time = "time",
                                estimator = "bayes", categorical = items, initial_covariates = "x",
                                transition_covariates = "z", coefficient_prior = row$coefficient_prior,
                                item_prior = row$item_prior, n_chains = 4, n_iter = 6000, burn_in = 1000, seed = 1))
    bayes_expect_posterior(fit, stan$posterior[stan$posterior$case == case, ], stan, case, "Stan", row$draws,
                           covariate_covers)
  }))
})

# ---- a sampler written here: enumeration and random-walk Metropolis ----------------------

# Two profiles, three occasions, three binary items; `x` moves the initial
# logit, `z` (read at the occasion moved into) the logits of the two moves.
# Nothing of the package is used.
covariate_panel <- function(seed = 4901L, n = 300L, occasions = 3L) {
  set.seed(seed)
  x <- round(stats::rnorm(n), 6L)
  z <- matrix(round(stats::rnorm(n * occasions), 6L), n)
  states <- matrix(NA_integer_, n, occasions)
  states[, 1L] <- 2L - (stats::runif(n) < stats::plogis(0.3 + 0.9 * x))
  moves <- rbind(c(-1.3, 0.8), c(-0.9, -0.7))
  invisible(lapply(seq_len(occasions)[-1L], \(occasion) {
    from <- states[, occasion - 1L]
    moved <- stats::runif(n) < stats::plogis(moves[from, 1L] + moves[from, 2L] * z[, occasion])
    states[, occasion] <<- ifelse(moved, 3L - from, from)
  }))
  state <- as.vector(states)
  probabilities <- rbind(c(0.85, 0.8, 0.9), c(0.15, 0.25, 0.1))
  items <- (matrix(stats::runif(length(state) * 3L), length(state)) < probabilities[state, ]) + 0L
  cbind(data.frame(id = rep(seq_len(n), times = occasions), time = rep(seq_len(occasions), each = n),
                   x = rep(x, times = occasions), z = as.vector(z)),
        stats::setNames(as.data.frame(items), sprintf("u%d", 1:3)))
}
covariate_sampler <- function(data, n_iter, burn_in, seed, prior_variance = 5) {
  set.seed(seed)
  n <- length(unique(data$id))
  at <- \(column) matrix(data[[column]][order(data$time, data$id)], n, 3L)
  items <- lapply(sprintf("u%d", 1:3), at)
  x <- at("x")[, 1L]
  z <- at("z")
  sequences <- as.matrix(expand.grid(1:2, 1:2, 1:2))
  parameters <- list(b = c(0, 0), g = rbind(c(-1, 0), c(-1, 0)), p = rbind(c(0.7, 0.7, 0.7), c(0.3, 0.3, 0.3)))
  # log P(first profile), units by profiles; log P(move), units by profiles moved to.
  log_initial <- \(b) {
    first <- stats::plogis(b[1L] + b[2L] * x, log.p = TRUE)
    cbind(first, first - (b[1L] + b[2L] * x))
  }
  log_move <- \(g, from, occasion) {
    move <- stats::plogis(g[1L] + g[2L] * z[, occasion], log.p = TRUE)
    stay <- move - (g[1L] + g[2L] * z[, occasion])
    if (from == 1L) cbind(stay, move) else cbind(move, stay)
  }
  log_prior <- \(value) sum(stats::dnorm(value, 0, sqrt(prior_variance), log = TRUE))
  # Three random-walk Metropolis steps on a pair of coefficients.
  metropolis <- \(value, log_target) {
    Reduce(\(current, step) {
      proposal <- current + stats::rnorm(2L, 0, 0.2)
      if (log(stats::runif(1L)) < log_target(proposal) - log_target(current)) proposal else current
    }, 1:3, value)
  }
  kept <- matrix(NA_real_, n_iter - burn_in, 26L)
  # A `for` loop over sweeps: a Markov chain, each sweep drawn given the last.
  for (sweep in seq_len(n_iter)) {
    start <- log_initial(parameters$b)
    moves <- lapply(2:3, \(occasion) lapply(1:2, \(from) log_move(parameters$g[from, ], from, occasion)))
    density <- \(occasion, profile) rowSums(vapply(1:3, \(item) {
      stats::dbinom(items[[item]][, occasion], 1L, parameters$p[profile, item], log = TRUE)
    }, numeric(n)))
    log_joint <- vapply(seq_len(8L), \(s) {
      path <- sequences[s, ]
      start[, path[1L]] + moves[[1L]][[path[1L]]][, path[2L]] + moves[[2L]][[path[2L]]][, path[3L]] +
        density(1L, path[1L]) + density(2L, path[2L]) + density(3L, path[3L])
    }, numeric(n))
    drawn <- sequences[max.col(log_joint - log(-log(matrix(stats::runif(n * 8L), n))), ties.method = "first"), ]
    parameters$b <- metropolis(parameters$b, \(b) {
      sum(log_initial(b)[cbind(seq_len(n), drawn[, 1L])]) + log_prior(b)
    })
    parameters$g <- t(vapply(1:2, \(from) {
      metropolis(parameters$g[from, ], \(g) {
        sum(vapply(2:3, \(occasion) {
          rows <- which(drawn[, occasion - 1L] == from)
          sum(log_move(g, from, occasion)[cbind(rows, drawn[rows, occasion])])
        }, numeric(1))) + log_prior(g)
      })
    }, numeric(2)))
    parameters$p <- t(vapply(1:2, \(profile) vapply(1:3, \(item) {
      values <- items[[item]][drawn == profile]
      stats::rbeta(1L, 1 + sum(values), 1 + sum(1 - values))
    }, numeric(1)), numeric(3)))
    if (sweep > burn_in) {
      first <- colMeans(exp(log_initial(parameters$b)))
      average <- t(vapply(1:2, \(from) {
        colMeans(rbind(exp(log_move(parameters$g[from, ], from, 2L)), exp(log_move(parameters$g[from, ], from, 3L))))
      }, numeric(2)))
      kept[sweep - burn_in, ] <- c(parameters$b, -parameters$b, parameters$g[1L, ], parameters$g[2L, ], first,
                                   as.vector(average), as.vector(1 - parameters$p), as.vector(parameters$p))
    }
  }
  kept
}
covariate_layout <- function() {
  row <- \(parameter, class, to = NA_integer_, indicator = NA_character_, category = NA_character_) {
    data.frame(parameter = parameter, class = class, to = to, indicator = indicator, category = category)
  }
  rbind(row("initial_coefficient", 1L, 2L, c("(Intercept)", "x")), row("initial_coefficient", 2L, 1L, c("(Intercept)", "x")),
        row("transition_coefficient", 1L, 2L, c("(Intercept)", "z")),
        row("transition_coefficient", 2L, 1L, c("(Intercept)", "z")),
        row("initial", 1:2), row("transition", rep(1:2, 2L), rep(1:2, each = 2L)),
        row("response_probability", rep(1:2, 3L), indicator = rep(sprintf("u%d", 1:3), each = 2L), category = "0"),
        row("response_probability", rep(1:2, 3L), indicator = rep(sprintf("u%d", 1:3), each = 2L), category = "1"))
}

test_that("with covariates the posterior agrees with a sampler of enumeration and random-walk Metropolis", {
  data <- covariate_panel()
  # Two chains of 21000 sweeps, the first 1000 of each discarded.
  draws <- rbind(covariate_sampler(data, 21000L, 1000L, 631L), covariate_sampler(data, 21000L, 1000L, 632L))
  # The sampler written here does not relabel: profile 1 answers the items
  # with the higher probability in every draw of this data.
  expect_true(all(draws[, 21L] > draws[, 22L]))
  theirs <- bayes_reference_table(covariate_layout(), draws)
  fit <- suppressMessages(lta(data, sprintf("u%d", 1:3), id = "id", n_profiles = 2, time = "time",
                              estimator = "bayes", categorical = sprintf("u%d", 1:3), initial_covariates = "x",
                              transition_covariates = "z", n_chains = 4, n_iter = 6000, burn_in = 1000, seed = 1))
  bayes_expect_posterior(
    fit, theirs,
    "independent: a sampler written in the test that draws each unit's sequence from all 2^3 sequences by enumeration and the logit coefficients by random-walk Metropolis steps",
    "300 units, three occasions, three binary items, a covariate of the initial and one of the transition logits",
    "the enumeration sampler", "2 chains of 20000 kept draws", covariate_covers)
})

# ---- recovery ----------------------------------------------------------------------------

recovery_first <- c(0.4, 0.8)
recovery_moves <- rbind(c(-1.4, 0.7), c(-1.0, -0.6))
recovery_answers <- rbind(c(0.85, 0.8, 0.9, 0.75), c(0.15, 0.25, 0.1, 0.2))
recovery_covariate_panel <- function(seed, n, occasions = 4L) {
  set.seed(seed)
  x <- stats::rnorm(n)
  z <- matrix(stats::rnorm(n * occasions), n)
  states <- matrix(NA_integer_, n, occasions)
  states[, 1L] <- 2L - (stats::runif(n) < stats::plogis(recovery_first[1L] + recovery_first[2L] * x))
  invisible(lapply(seq_len(occasions)[-1L], \(occasion) {
    from <- states[, occasion - 1L]
    moved <- stats::runif(n) < stats::plogis(recovery_moves[from, 1L] + recovery_moves[from, 2L] * z[, occasion])
    states[, occasion] <<- ifelse(moved, 3L - from, from)
  }))
  state <- as.vector(states)
  items <- (matrix(stats::runif(length(state) * 4L), length(state)) < recovery_answers[state, ]) + 0L
  cbind(data.frame(id = rep(seq_len(n), times = occasions), time = rep(seq_len(occasions), each = n),
                   x = rep(x, times = occasions), z = as.vector(z)),
        stats::setNames(as.data.frame(items), sprintf("u%d", 1:4)))
}
recovery_coefficients <- function() {
  row <- \(parameter, class, to = NA_integer_, indicator = NA_character_, category = NA_character_, mean) {
    data.frame(parameter = parameter, class = class, to = to, indicator = indicator, category = category, mean = mean)
  }
  rbind(row("initial_coefficient", 1L, 2L, c("(Intercept)", "x"), mean = recovery_first),
        row("initial_coefficient", 2L, 1L, c("(Intercept)", "x"), mean = -recovery_first),
        row("transition_coefficient", 1L, 2L, c("(Intercept)", "z"), mean = recovery_moves[1L, ]),
        row("transition_coefficient", 2L, 1L, c("(Intercept)", "z"), mean = recovery_moves[2L, ]),
        row("response_probability", rep(1:2, 4L), indicator = rep(sprintf("u%d", 1:4), each = 2L), category = "1",
            mean = as.vector(recovery_answers)))
}

test_that("the posterior means recover the coefficients of the initial and the transition logits", {
  n <- 600L
  invisible(lapply(c(731L, 732L, 733L), \(seed) {
    data <- recovery_covariate_panel(seed, n)
    items <- sprintf("u%d", 1:4)
    fit <- suppressMessages(lta(data, items, id = "id", n_profiles = 2, time = "time", estimator = "bayes",
                                categorical = items, initial_covariates = "x", transition_covariates = "z",
                                n_chains = 2, n_iter = 2500, burn_in = 500, seed = 1))
    bayes_expect_recovery(
      fit, recovery_coefficients(),
      "independent: recovery of a two-profile latent transition model of four occasions with a covariate of the initial logit and one of the transition logits, drawn in base R",
      covariate_covers, sprintf("posterior means in posterior standard deviations, seed %d", seed),
      sprintf("n = %d units at four occasions", n))
  }))
})
