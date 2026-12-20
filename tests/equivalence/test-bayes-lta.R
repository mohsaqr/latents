# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# Bayesian latent transition analysis by Gibbs sampling, lta(estimator = "bayes").
#   Mplus 9.1.1   ESTIMATOR = BAYES on five two-occasion datasets (binary items
#                 with 2 and 3 profiles; normal indicators with profile
#                 variances and with shared variances; binary and normal
#                 indicators with missing values), each run as a mixture of
#                 K^2 classes with tied measurement, the only form Mplus's
#                 Bayes estimator takes. A Dirichlet(a) prior on the K^2
#                 proportions is Dirichlet(K a) on the initial probabilities
#                 and Dirichlet(a) on each transition row. Posterior means,
#                 medians, 95% limits and standard deviations within the
#                 Monte Carlo error of the two samplers;
#                 fixtures/make-bayes-lta-mplus.R.
#   Stan 2.32.7   NUTS on the likelihood with the profiles summed out, the
#                 stored draws of two further two-occasion datasets (three
#                 binary items; two normal indicators with shared variances);
#                 fixtures/make-bayes-lta-stan.R.
#   independent   a sampler written here for three occasions (the transition
#                 matrix then pools the moves of two steps, which the
#                 two-occasion references cannot show): every unit's sequence
#                 is drawn from its probabilities over all 2^3 sequences, by
#                 enumeration and not by a forward filter.
#   recovery      data of four occasions drawn in base R from known
#                 parameters, three seeds for each of two models.
# Programs that do not fit the model: Latent GOLD has no posterior sampling.

lta_data <- function(file) utils::read.csv(reference_data(file.path("data", file)))
pair <- \(text) if (is.na(text)) NULL else as.numeric(strsplit(text, ", ")[[1L]])
# The fit of one reference case, with the priors the reference states.
lta_fit <- function(row, n_iter = 6000, burn_in = 1000, n_chains = 4) {
  data <- lta_data(row$data)
  items <- setdiff(names(data), c("id", "time"))
  arguments <- c(
    list(data, items, id = "id", n_profiles = row$n_profiles, time = "time", estimator = "bayes",
         categorical = grep("^u", items, value = TRUE), n_chains = n_chains, n_iter = n_iter,
         burn_in = burn_in, seed = 1, class_prior = row$class_prior,
         transition_prior = row$transition_prior),
    if (anyNA(data)) list(missing = "fiml"),
    if (!is.na(row$variance_model)) list(variance_model = row$variance_model),
    if (!is.null(pair(row$mean_prior))) list(mean_prior = pair(row$mean_prior)),
    if (!is.null(pair(row$variance_prior))) list(variance_prior = pair(row$variance_prior)))
  suppressMessages(do.call(lta, arguments))
}
statistics <- list(mean = mean, median = stats::median,
                   lower = \(x) stats::quantile(x, 0.025, names = FALSE),
                   upper = \(x) stats::quantile(x, 0.975, names = FALSE))
# The posterior table with the Monte Carlo standard error of each statistic by
# batch means: the standard deviation of the statistic over 40 batches of
# successive draws, over sqrt(40). The references' errors are formed alike.
with_errors <- function(fit) {
  table <- as.data.frame(fit)
  draws <- as.data.frame(fit, what = "draws")
  values <- as.matrix(draws[setdiff(names(draws), c("chain", "iteration", "log_posterior"))])
  stopifnot("one column of draws per parameter" = ncol(values) == nrow(table),
            "the draws divide into 40 batches" = nrow(values) %% 40L == 0L)
  batch <- rep(seq_len(40L), each = nrow(values) %/% 40L)
  errors <- vapply(statistics, \(statistic) {
    apply(values, 2L, \(column) stats::sd(tapply(column, batch, statistic)) / sqrt(40))
  }, numeric(ncol(values)))
  colnames(errors) <- paste0(colnames(errors), "_mcse")
  cbind(table, errors)
}
# One row per posterior quantity, keyed alike in the two programs.
keyed <- function(table) {
  table$cell <- ifelse(table$parameter == "transition", "transition",
                       ifelse(is.na(table$indicator), table$parameter,
                              ifelse(is.na(table$category), sprintf("%s %s", table$parameter, table$indicator),
                                     sprintf("%s %s = %s", table$parameter, table$indicator, table$category))))
  table
}
key <- \(table) ifelse(is.na(table$class), table$cell,
                       ifelse(is.na(table$to), sprintf("profile %d, %s", table$class, table$cell),
                              sprintf("profile %d to %d, %s", table$class, table$to, table$cell)))
# The reference's profiles in the order of the fit's: the pairing with the
# smallest squared distance between the posterior means of the measurement.
profile_order <- function(ours, theirs) {
  measured <- \(table) table[table$parameter %in% c("response_probability", "mean"), ]
  ours <- measured(ours)
  theirs <- measured(theirs)
  profiles <- sort(unique(ours$class))
  cells <- unique(ours$cell)
  wide <- \(table) vapply(profiles, \(profile) {
    rows <- table[table$class == profile, ]
    rows$mean[match(cells, rows$cell)]
  }, numeric(length(cells)))
  scale <- pmax(apply(wide(ours), 1L, stats::sd), 1e-8)
  latents:::.multilpa_match_order(t(wide(ours) / scale), t(wide(theirs) / scale))
}
# The reference's table with its profiles renumbered as the fit's.
renumbered <- function(ours, theirs) {
  order <- profile_order(ours, theirs)
  theirs$class <- match(theirs$class, order)
  theirs$to <- match(theirs$to, order)
  theirs
}
# The comparisons of one fit with one reference posterior.
expect_posterior <- function(fit, theirs, reference, case, sampler, their_draws) {
  covers <- c("lta()", "as.data.frame.latents_bayes()")
  ours <- keyed(with_errors(fit))
  theirs <- renumbered(ours, keyed(theirs))
  ours <- ours[match(key(theirs), key(ours)), ]
  expect_false(anyNA(ours$mean))
  expect_identical(nrow(ours), nrow(as.data.frame(fit)))
  invisible(lapply(names(statistics), \(statistic) {
    error <- paste0(statistic, "_mcse")
    combined <- sqrt(ours[[error]]^2 + theirs[[error]]^2)
    expect_reference(
      stats::setNames(ours[[statistic]] / combined, key(theirs)),
      stats::setNames(theirs[[statistic]] / combined, key(theirs)),
      reference = reference, covers = covers, tolerance = 4, measure = "absolute",
      quantity = sprintf("posterior %s in Monte Carlo standard errors, dataset %s",
                         c(mean = "means", median = "medians", lower = "2.5% limits",
                           upper = "97.5% limits")[[statistic]], case),
      note = sprintf(paste(
        "Seeded Monte Carlo: both values are divided by the Monte Carlo standard error of their",
        "difference, each sampler's error by batch means over 40 batches of successive draws (ours: 4",
        "chains of 5000 kept draws; %s: %s), so the tolerance is four standard errors. The largest",
        "standard error of a difference here is %.5f."), sampler, their_draws, max(combined)))
  }))
  # A posterior standard deviation from m effective draws has the relative
  # standard error sqrt(1 / (2 m)); the smaller effective size of each
  # sampler over the quantities of this dataset bounds it.
  effective <- c(min(ours$ess), min((theirs$sd / theirs$mean_mcse)^2))
  relative_error <- sqrt(sum(1 / (2 * effective)))
  expect_reference(
    stats::setNames(ours$sd, key(theirs)), stats::setNames(theirs$sd, key(theirs)),
    reference = reference, covers = covers, tolerance = 4 * relative_error, measure = "relative",
    quantity = sprintf("posterior standard deviations, dataset %s", case),
    note = sprintf(paste(
      "Four relative Monte Carlo standard errors of a standard deviation, sqrt(1 / (2 m)) for each",
      "sampler at its smallest effective size (ours %.0f, %s %.0f): 4 * %.4f."),
      effective[[1L]], sampler, effective[[2L]], relative_error))
}

test_that("the posterior agrees with Mplus's Bayes estimator on five two-occasion datasets", {
  mplus <- reference_fixture("fixtures/bayes-lta-mplus.json")
  invisible(lapply(mplus$cases$case, \(case) {
    row <- mplus$cases[mplus$cases$case == case, ]
    theirs <- mplus$posterior[mplus$posterior$case == case, ]
    theirs$category <- as.character(theirs$category)
    expect_posterior(lta_fit(row), theirs, mplus, case, "Mplus", "2 chains of 10000 kept draws")
  }))
})

test_that("the posterior agrees with Stan's sampler on the marginal likelihood", {
  stan <- reference_fixture("fixtures/bayes-lta-stan.json")
  invisible(lapply(stan$cases$case, \(case) {
    row <- stan$cases[stan$cases$case == case, ]
    theirs <- stan$posterior[stan$posterior$case == case, ]
    theirs$category <- as.character(theirs$category)
    expect_posterior(lta_fit(row), theirs, stan, case, "Stan", stan$cases$draws[[1L]])
  }))
})

# ---- three occasions: a sampler written here --------------------------------------

# Two profiles, three occasions, two binary items and one normal indicator.
# Each sweep computes, unit by unit, the probability of each of the eight
# sequences of profiles from dbinom() and dnorm(), draws one, and then draws
# the parameters from their conjugate conditionals with rbeta(), rnorm() and
# rgamma(). Nothing of the package is used.
three_occasions <- function(seed = 4501L, n = 250L) {
  set.seed(seed)
  transition <- rbind(c(0.8, 0.2), c(0.35, 0.65))
  states <- matrix(NA_integer_, n, 3L)
  states[, 1L] <- sample(1:2, n, replace = TRUE, prob = c(0.55, 0.45))
  states[, 2L] <- 1L + (stats::runif(n) < transition[states[, 1L], 2L])
  states[, 3L] <- 1L + (stats::runif(n) < transition[states[, 2L], 2L])
  state <- as.vector(states)
  data.frame(id = rep(seq_len(n), times = 3L), time = rep(1:3, each = n),
             u1 = as.integer(stats::runif(3L * n) < c(0.8, 0.25)[state]),
             u2 = as.integer(stats::runif(3L * n) < c(0.75, 0.2)[state]),
             y1 = round(stats::rnorm(3L * n, c(0, 1.8)[state], c(1, 1.4)[state]), 6L))
}
enumeration_sampler <- function(data, n_iter, burn_in, seed, start) {
  set.seed(seed)
  n <- length(unique(data$id))
  at <- \(column) matrix(data[[column]][order(data$time, data$id)], n, 3L)
  u1 <- at("u1"); u2 <- at("u2"); y1 <- at("y1")
  sequences <- as.matrix(expand.grid(1:2, 1:2, 1:2))
  parameters <- start
  kept <- matrix(NA_real_, n_iter - burn_in, 18L)
  # A `for` loop over sweeps: a Markov chain, each sweep drawn given the last.
  for (sweep in seq_len(n_iter)) {
    # log P(sequence, data of the unit), units by the 8 sequences
    log_joint <- vapply(seq_len(8L), \(s) {
      path <- sequences[s, ]
      log(parameters$initial[path[1L]]) + log(parameters$transition[path[1L], path[2L]]) +
        log(parameters$transition[path[2L], path[3L]]) +
        rowSums(vapply(1:3, \(occasion) {
          profile <- path[occasion]
          stats::dbinom(u1[, occasion], 1L, parameters$p1[profile], log = TRUE) +
            stats::dbinom(u2[, occasion], 1L, parameters$p2[profile], log = TRUE) +
            stats::dnorm(y1[, occasion], parameters$mean[profile], sqrt(parameters$variance[profile]),
                         log = TRUE)
        }, numeric(n)))
    }, numeric(n))
    # One sequence per unit by the Gumbel maximum.
    drawn <- sequences[max.col(log_joint - log(-log(matrix(stats::runif(n * 8L), n))),
                               ties.method = "first"), ]
    first <- tabulate(drawn[, 1L], 2L)
    from <- c(drawn[, 1L], drawn[, 2L])
    to <- c(drawn[, 2L], drawn[, 3L])
    starts_first <- stats::rbeta(1L, 1 + first[1L], 1 + first[2L])
    parameters$initial <- c(starts_first, 1 - starts_first)
    parameters$transition <- t(vapply(1:2, \(profile) {
      stay <- stats::rbeta(1L, 1 + sum(from == profile & to == 1L), 1 + sum(from == profile & to == 2L))
      c(stay, 1 - stay)
    }, numeric(2)))
    in_profile <- \(profile) drawn == profile
    parameters$p1 <- vapply(1:2, \(k) stats::rbeta(1L, 1 + sum(u1[in_profile(k)]),
                                                  1 + sum(1 - u1[in_profile(k)])), numeric(1))
    parameters$p2 <- vapply(1:2, \(k) stats::rbeta(1L, 1 + sum(u2[in_profile(k)]),
                                                  1 + sum(1 - u2[in_profile(k)])), numeric(1))
    parameters$mean <- vapply(1:2, \(k) {
      values <- y1[in_profile(k)]
      precision <- 1 / 100 + length(values) / parameters$variance[k]
      stats::rnorm(1L, (sum(values) / parameters$variance[k]) / precision, sqrt(1 / precision))
    }, numeric(1))
    parameters$variance <- vapply(1:2, \(k) {
      values <- y1[in_profile(k)]
      1 / stats::rgamma(1L, 1 + length(values) / 2, 1 + sum((values - parameters$mean[k])^2) / 2)
    }, numeric(1))
    if (sweep > burn_in) {
      kept[sweep - burn_in, ] <- c(parameters$initial, as.vector(parameters$transition),
                                   1 - parameters$p1, parameters$p1, 1 - parameters$p2, parameters$p2,
                                   parameters$mean, parameters$variance)
    }
  }
  kept
}
enumeration_layout <- function() {
  row <- \(parameter, class, to = NA_integer_, indicator = NA_character_, category = NA_character_) {
    data.frame(parameter = parameter, class = class, to = to, indicator = indicator, category = category)
  }
  rbind(row("initial", 1:2), row("transition", rep(1:2, 2L), rep(1:2, each = 2L)),
        row("response_probability", 1:2, indicator = "u1", category = "0"),
        row("response_probability", 1:2, indicator = "u1", category = "1"),
        row("response_probability", 1:2, indicator = "u2", category = "0"),
        row("response_probability", 1:2, indicator = "u2", category = "1"),
        row("mean", 1:2, indicator = "y1"), row("variance", 1:2, indicator = "y1"))
}

test_that("with three occasions the posterior agrees with a sampler that enumerates the sequences", {
  data <- three_occasions()
  start <- list(initial = c(0.5, 0.5), transition = rbind(c(0.7, 0.3), c(0.3, 0.7)), p1 = c(0.7, 0.3),
                p2 = c(0.7, 0.3), mean = c(0, 2), variance = c(1, 1))
  # Two chains of 11000 sweeps, the first 1000 of each discarded.
  draws <- rbind(enumeration_sampler(data, 11000L, 1000L, 601L, start),
                 enumeration_sampler(data, 11000L, 1000L, 602L, start))
  batch <- rep(seq_len(40L), each = nrow(draws) %/% 40L)
  summary_of <- \(statistic) apply(draws, 2L, statistic)
  error_of <- \(statistic) apply(draws, 2L, \(column) {
    stats::sd(tapply(column, batch, statistic)) / sqrt(40)
  })
  theirs <- cbind(enumeration_layout(),
                  as.data.frame(lapply(statistics, summary_of)),
                  stats::setNames(as.data.frame(lapply(statistics, error_of)),
                                  paste0(names(statistics), "_mcse")),
                  sd = apply(draws, 2L, stats::sd))
  fit <- suppressMessages(lta(data, c("u1", "u2", "y1"), id = "id", n_profiles = 2, time = "time",
                              estimator = "bayes", categorical = c("u1", "u2"), n_chains = 4,
                              n_iter = 6000, burn_in = 1000, seed = 1, mean_prior = c(0, 100),
                              variance_prior = c(1, 1)))
  expect_posterior(
    fit, theirs,
    "independent: a Gibbs sampler written in the test that draws each unit's sequence from all 2^3 sequences by enumeration",
    "three occasions, two binary items and a normal indicator", "the enumeration sampler",
    "2 chains of 10000 kept draws")
})

# ---- recovery -----------------------------------------------------------------

recovery_initial <- c(0.6, 0.4)
recovery_transition <- rbind(c(0.8, 0.2), c(0.3, 0.7))
recovery_probabilities <- rbind(c(0.85, 0.8, 0.9, 0.75), c(0.15, 0.25, 0.1, 0.2))
recovery_means <- rbind(c(0, 1, -1), c(2.5, -1.5, 1.5))
recovery_variances <- rbind(c(1, 0.64, 1.44), c(2.25, 1, 0.81))
draw_panel <- function(seed, n, model, occasions = 4L) {
  set.seed(seed)
  states <- matrix(NA_integer_, n, occasions)
  states[, 1L] <- sample(1:2, n, replace = TRUE, prob = recovery_initial)
  invisible(lapply(seq_len(occasions)[-1L], \(occasion) {
    states[, occasion] <<- 1L + (stats::runif(n) < recovery_transition[states[, occasion - 1L], 2L])
  }))
  state <- as.vector(states)
  rows <- length(state)
  items <- if (identical(model, "binary")) {
    values <- (matrix(stats::runif(rows * 4L), rows) < recovery_probabilities[state, ]) + 0L
    stats::setNames(as.data.frame(values), sprintf("u%d", 1:4))
  } else {
    values <- recovery_means[state, ] + matrix(stats::rnorm(rows * 3L), rows) * sqrt(recovery_variances[state, ])
    stats::setNames(as.data.frame(values), sprintf("y%d", 1:3))
  }
  cbind(data.frame(id = rep(seq_len(n), times = occasions), time = rep(seq_len(occasions), each = n)), items)
}
truth_table <- function(model) {
  row <- \(parameter, class, to = NA_integer_, indicator = NA_character_, category = NA_character_, mean) {
    data.frame(parameter = parameter, class = class, to = to, indicator = indicator, category = category,
               mean = mean)
  }
  cell <- \(parameter, values, prefix, category = NA_character_) {
    row(parameter, rep(1:2, times = ncol(values)),
        indicator = rep(sprintf("%s%d", prefix, seq_len(ncol(values))), each = 2L), category = category,
        mean = as.vector(values))
  }
  keyed(rbind(
    row("initial", 1:2, mean = recovery_initial),
    row("transition", rep(1:2, 2L), rep(1:2, each = 2L), mean = as.vector(recovery_transition)),
    if (identical(model, "binary")) {
      rbind(cell("response_probability", recovery_probabilities, "u", "1"),
            cell("response_probability", 1 - recovery_probabilities, "u", "0"))
    } else {
      rbind(cell("mean", recovery_means, "y"), cell("variance", recovery_variances, "y"))
    }))
}

test_that("the posterior means recover the parameters that generated four occasions", {
  n <- 400L
  invisible(lapply(c("binary", "normal"), \(model) {
    truth <- truth_table(model)
    invisible(lapply(c(701L, 702L, 703L), \(seed) {
      data <- draw_panel(seed, n, model)
      items <- setdiff(names(data), c("id", "time"))
      fit <- suppressMessages(lta(data, items, id = "id", n_profiles = 2, time = "time", estimator = "bayes",
                                  categorical = if (identical(model, "binary")) items else character(),
                                  n_chains = 2, n_iter = 2500, burn_in = 500, seed = 1))
      ours <- keyed(as.data.frame(fit))
      expected <- renumbered(ours, truth)
      ours <- ours[match(key(expected), key(ours)), ]
      expect_false(anyNA(ours$mean))
      # The posterior standard deviation is the sampling error of the estimate
      # in this design (400 units at four occasions, priors of one
      # observation's weight).
      expect_reference(
        stats::setNames(ours$mean / ours$sd, key(expected)),
        stats::setNames(expected$mean / ours$sd, key(expected)),
        reference = sprintf("independent: recovery of a two-profile latent transition model of four occasions with %s indicators drawn in base R",
                            model),
        covers = c("lta()", "as.data.frame.latents_bayes()"), tolerance = 4, measure = "absolute",
        quantity = sprintf("posterior means in posterior standard deviations, %s indicators, seed %d", model, seed),
        note = sprintf(paste(
          "Both values are divided by the posterior standard deviation, the standard error of the",
          "design (n = %d units at four occasions; between %.4f and %.4f here), so the tolerance is four",
          "standard errors."), n, min(ours$sd), max(ours$sd)))
    }))
  }))
})
