# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# get_transition_checks() (R/transition-checks.R; ledger row LTA-19) against
# other software. Three datasets: three well separated profiles of two
# indicators (300 units, 5 occasions), two overlapping profiles of one
# indicator (150 units, 8 occasions), and `course_engagement` (three
# indicators, 106 students with 10 to 15 sequences each). References:
#   depmixS4   the smoothed state probabilities of its forward-backward
#              recursion at latents' estimates (depmixS4::forwardbackward()),
#              whose most likely state per observation is the local decoding
#              the check starts from; its likelihood at the same estimates.
#   msm        the table of moves between consecutive states of a unit,
#              msm::statetable.msm(), on depmixS4's decoding.
#   stats      the Pearson statistic and residuals of each origin's row of
#              that table against the fitted probabilities, chisq.test(p = );
#              the likelihood-ratio statistic as the Poisson deviance of the
#              same counts, poisson()$dev.resids.
#   expm       the stationary distribution as a row of a high power of the
#              fitted matrix, expm::`%^%`.
#   depmixS4   the ordinary pseudo-residuals from its scaled forward and
#              backward variables (forwardbackward()$alpha, $beta) by the
#              conditional distribution of Zucchini, MacDonald and Langrock
#              (2016, section 5.1 and 6.2.1): the weights of the states at
#              occasion t given every other observation are proportional to
#              (alpha_{t-1} P)_k beta_t(k), times the densities of the other
#              indicators of the occasion.
# hmmTMB's HMM$pseudores() is not a reference here: it returns forecast
# pseudo-residuals (given the earlier occasions only), another quantity.
# Tolerances: counts exactly; expected counts, residuals and statistics 1e-8
# relative (the same arithmetic on the same probabilities); stationary
# distribution 1e-10; pseudo-residuals 1e-8 on the uniform scale.

checks_covers <- "get_transition_checks()"

checks_chain <- function(seed, n, n_occasions, transition, means) {
  old <- if (exists(".Random.seed", globalenv())) get(".Random.seed", globalenv())
  on.exit(if (is.null(old)) rm(".Random.seed", envir = globalenv()) else
    assign(".Random.seed", old, globalenv()), add = TRUE)
  set.seed(seed)
  k <- nrow(transition)
  cumulative <- t(apply(transition, 1L, cumsum))
  cumulative[, k] <- 1
  state <- matrix(0L, n, n_occasions)
  state[, 1L] <- sample(k, n, replace = TRUE)
  # A Markov chain is drawn occasion by occasion: each draw needs the last.
  for (t in seq_len(n_occasions)[-1L]) {  # simulation only
    state[, t] <- 1L + rowSums(stats::runif(n) > cumulative[state[, t - 1L], , drop = FALSE])
  }
  states <- as.vector(t(state))
  data <- data.frame(id = rep(seq_len(n), each = n_occasions),
                     time = rep(seq_len(n_occasions), n))
  values <- vapply(seq_len(ncol(means)), function(j) {
    stats::rnorm(n * n_occasions, means[states, j])
  }, numeric(n * n_occasions))
  colnames(values) <- paste0("y", seq_len(ncol(means)))
  cbind(data, values)
}

checks_cases <- function() {
  engagement <- latents::course_engagement
  engagement <- engagement[order(engagement$student, engagement$sequence), ]
  list(
    separated = list(
      data = checks_chain(20261214L, 300L, 5L,
                          matrix(c(.80, .12, .08, .14, .74, .12, .06, .14, .80), 3L, byrow = TRUE),
                          cbind(c(-3, 0, 3), c(3, 0, -3))),
      vars = c("y1", "y2"), id = "id", time = "time", n_profiles = 3L),
    overlapping = list(
      data = checks_chain(20261220L, 150L, 8L, matrix(c(.85, .15, .25, .75), 2L, byrow = TRUE),
                          cbind(c(-1, 1))),
      vars = "y1", id = "id", time = "time", n_profiles = 2L),
    engagement = list(data = engagement, vars = c("browse", "lectures", "forum_read"),
                      id = "student", time = "sequence", n_profiles = 2L))
}

checks_fit <- function(case, ...) {
  lta(case$data, vars = case$vars, id = case$id, n_profiles = case$n_profiles,
      time = case$time, n_starts = 5, seed = 1, tol = 1e-12, ...)
}

# A depmixS4 hidden Markov model of the case, set to the fit's estimates. Its
# parameters: the initial probabilities, the transition matrix row by row,
# then per state the intercept and standard deviation of each indicator.
checks_depmix <- function(case, fit) {
  model <- depmixS4::depmix(
    lapply(case$vars, function(v) stats::as.formula(paste(v, "~ 1"))), data = case$data,
    nstates = case$n_profiles,
    family = rep(list(stats::gaussian()), length(case$vars)),
    ntimes = as.vector(table(factor(case$data[[case$id]], unique(case$data[[case$id]])))))
  measurement <- unlist(lapply(seq_len(case$n_profiles), function(k) {
    as.vector(rbind(fit$means[k, case$vars], sqrt(fit$variances[k, case$vars])))
  }))
  depmixS4::setpars(model, c(fit$initial_probabilities[1L, ],
                             as.vector(t(fit$transition_probabilities[, , 1L])),
                             measurement))
}

checks_cells <- function(k) {
  cells <- expand.grid(to = seq_len(k), from = seq_len(k))
  data.frame(key = sprintf("%d -> %d", cells$from, cells$to), from = cells$from, to = cells$to)
}

test_that("observed and expected moves are those of depmixS4's decoding, msm's table and chisq.test", {
  skip_without_reference(c("depmixS4", "msm"))
  cases <- checks_cases()
  invisible(lapply(names(cases), function(name) {
    case <- cases[[name]]
    fit <- checks_fit(case)
    model <- checks_depmix(case, fit)
    expect_reference(fit$log_likelihood, as.numeric(depmixS4::logLik(model)),
                     reference = "depmixS4", covers = "lta()", tolerance = 1e-8,
                     quantity = sprintf("%s: log likelihood at latents' estimate, by depmixS4", name))
    smoothed <- depmixS4::forwardbackward(model)$gamma
    decoded <- max.col(smoothed, ties.method = "first")
    moves <- msm::statetable.msm(decoded, case$data[[case$id]])
    k <- case$n_profiles
    cells <- checks_cells(k)
    observed <- matrix(0, k, k)
    observed[cbind(as.integer(rownames(moves)), rep(as.integer(colnames(moves)), each = nrow(moves)))] <-
      as.vector(moves)
    probability <- fit$transition_probabilities[, , 1L]
    rows <- lapply(seq_len(k), function(i) {
      stats::chisq.test(observed[i, ], p = probability[i, ] / sum(probability[i, ]))
    }) |> suppressWarnings()  # chisq.test warns of small expected counts; only its arithmetic is read
    expected <- t(vapply(rows, function(row) as.vector(row$expected), numeric(k)))
    residual <- t(vapply(rows, function(row) as.vector(row$residuals), numeric(k)))
    table <- get_transition_checks(fit, what = "transition_fit")
    ours <- data.frame(key = sprintf("%s -> %s", sub("profile_", "", table$from),
                                     sub("profile_", "", table$to)), table)
    at <- cbind(cells$from, cells$to)
    expect_reference(ours[c("key", "observed")],
                     data.frame(key = cells$key, observed = observed[at]),
                     reference = "msm", covers = checks_covers, tolerance = 0,
                     key = "key",
                     note = "msm::statetable.msm() on the most likely states of depmixS4::forwardbackward() at latents' estimates.",
                     quantity = sprintf("%s: moves between modal profiles", name))
    expect_reference(ours[c("key", "expected")],
                     data.frame(key = cells$key, expected = expected[at]),
                     reference = "stats", covers = checks_covers, tolerance = 1e-8,
                     measure = "relative", key = "key",
                     quantity = sprintf("%s: expected moves", name))
    expect_reference(ours[c("key", "residual")],
                     data.frame(key = cells$key, residual = residual[at]),
                     reference = "stats", covers = checks_covers, tolerance = 1e-8,
                     key = "key", quantity = sprintf("%s: Pearson residuals", name))
    statistic <- get_transition_checks(fit, what = "fit_statistic")
    deviance <- sum(stats::poisson()$dev.resids(observed[at], expected[at], 1))
    expect_reference(c(statistic$n_transitions, statistic$chi_square, statistic$g_square),
                     c(sum(moves), sum(vapply(rows, function(row) unname(row$statistic), numeric(1))),
                       deviance),
                     reference = "stats", covers = checks_covers, tolerance = 1e-8,
                     measure = "relative",
                     quantity = sprintf("%s: number of moves, Pearson and likelihood-ratio statistics",
                                        name))
  }))
})

test_that("the test of a structured matrix has the restrictions as degrees of freedom", {
  skip_without_reference(c("depmixS4", "msm"))
  case <- checks_cases()$separated
  fit <- checks_fit(case, transition_structure = "symmetric")
  model <- checks_depmix(case, fit)
  decoded <- max.col(depmixS4::forwardbackward(model)$gamma, ties.method = "first")
  moves <- unclass(msm::statetable.msm(decoded, case$data$id))
  probability <- fit$transition_probabilities[, , 1L]
  expected <- rowSums(moves) * probability
  chi_square <- sum((moves - expected)^2 / expected)
  # A symmetric matrix of three profiles has three free probabilities where
  # the table of moves has six free cells: three restrictions.
  df <- 3L
  statistic <- get_transition_checks(fit, what = "fit_statistic")
  expect_identical(statistic$df, df)
  expect_reference(c(statistic$chi_square, statistic$p_chi_square),
                   c(chi_square, stats::pchisq(chi_square, df, lower.tail = FALSE)),
                   reference = "msm", covers = checks_covers,
                   tolerance = 1e-8, measure = "relative",
                   note = "Counts by msm::statetable.msm() on depmixS4's decoding; the p-value by stats::pchisq().",
                   quantity = "Pearson statistic of a symmetric matrix and its p-value")
})

test_that("the stationary distribution is a row of a high power of the matrix", {
  skip_without_reference("expm")
  cases <- checks_cases()
  invisible(lapply(names(cases), function(name) {
    fit <- checks_fit(cases[[name]])
    probability <- fit$transition_probabilities[, , 1L]
    power <- expm::`%^%`(probability, 4096L)
    table <- get_transition_checks(fit, what = "stationary")
    expect_reference(table$stationary, as.vector(power[1L, ]), reference = "expm",
                     covers = checks_covers, tolerance = 1e-10,
                     quantity = sprintf("%s: stationary distribution", name))
  }))
})

test_that("the pseudo-residuals are those of depmixS4's forward and backward variables", {
  skip_without_reference("depmixS4")
  cases <- checks_cases()
  invisible(lapply(names(cases), function(name) {
    case <- cases[[name]]
    fit <- checks_fit(case)
    recursion <- depmixS4::forwardbackward(checks_depmix(case, fit))
    probability <- fit$transition_probabilities[, , 1L]
    k <- case$n_profiles
    first <- !duplicated(case$data[[case$id]])
    # The states' probabilities before the occasion's own observation: the
    # initial distribution at a unit's first occasion, alpha_{t-1} P later.
    predicted <- rbind(NA, recursion$alpha[-nrow(recursion$alpha), , drop = FALSE] %*% probability)
    predicted[first, ] <- matrix(fit$initial_probabilities[1L, ], sum(first), k, byrow = TRUE)
    outside <- predicted * recursion$beta
    expected <- do.call(rbind, lapply(case$vars, function(variable) {
      others <- setdiff(case$vars, variable)
      weight <- outside * vapply(seq_len(k), function(state) {
        Reduce(`*`, lapply(others, function(other) {
          stats::dnorm(case$data[[other]], fit$means[state, other],
                       sqrt(fit$variances[state, other]))
        }), rep(1, nrow(case$data)))
      }, numeric(nrow(case$data)))
      weight <- weight / rowSums(weight)
      distribution <- vapply(seq_len(k), function(state) {
        stats::pnorm(case$data[[variable]], fit$means[state, variable],
                     sqrt(fit$variances[state, variable]))
      }, numeric(nrow(case$data)))
      data.frame(key = paste(case$data[[case$id]], case$data[[case$time]], variable),
                 uniform = rowSums(weight * distribution), stringsAsFactors = FALSE)
    }))
    table <- get_transition_checks(fit, what = "pseudo_residuals")
    ours <- data.frame(key = paste(table$group, table$time, table$indicator),
                       uniform = table$uniform, normal = table$normal, stringsAsFactors = FALSE)
    expect_reference(ours[c("key", "uniform")], expected, reference = "depmixS4",
                     covers = checks_covers, tolerance = 1e-8, key = "key",
                     quantity = sprintf("%s: ordinary pseudo-residuals, uniform scale", name),
                     note = "Zucchini, MacDonald and Langrock (2016), conditional distribution of an observation given all others, from depmixS4's alpha and beta.")
    expected$normal <- stats::qnorm(expected$uniform)
    expect_reference(ours[c("key", "normal")], expected[c("key", "normal")],
                     reference = "depmixS4", covers = checks_covers, tolerance = 1e-6,
                     key = "key",
                     quantity = sprintf("%s: ordinary pseudo-residuals, normal scale", name))
  }))
})
