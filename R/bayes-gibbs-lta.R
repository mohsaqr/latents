# Bayesian latent transition analysis by Gibbs sampling, `lta(estimator = "bayes")`.
#
# The model is the basic model of `lta()`: one first-order Markov chain of
# profiles per unit, the same transition matrix at every occasion or, with
# `transitions = "occasion"`, one matrix per step, the same
# measurement at every occasion (categorical indicators with free response
# probabilities, Gaussian indicators with profile means and variances that
# differ between profiles or are shared by them). Priors, all independent:
#   initial probabilities       ~ Dirichlet(class_prior)
#   each transition row         ~ Dirichlet(transition_prior)
#   response probabilities      ~ Dirichlet(item_prior)
#   means, variances            ~ N(m, v), inverse gamma(a, b), as in lpa()
# The sampler augments the data with every unit's sequence of profiles, drawn
# jointly by forward filtering and backward sampling (Carter & Kohn 1994;
# Fruehwirth-Schnatter 1994; Scott 2002), and then draws the parameters from
# their conjugate full conditionals given the sequences:
#   initial      ~ Dirichlet(class_prior + units starting in each profile)
#   row i        ~ Dirichlet(transition_prior + moves from profile i)
#                  (of every step, or of the one step the matrix belongs to)
#   measurement  the conditionals of lca() and lpa(), the rows of the data
#                taking the place of the units.
# With `initial_covariates` the initial probabilities of a unit, and with
# `transition_covariates` its transition probabilities at every step, are
# multinomial logits linear in the covariates (the initial ones against the
# last profile, the moves from a profile against staying in it), with normal
# priors on the coefficients. Given the sequences each block of coefficients
# (the initial ones; the moves from one profile) is the coefficient vector of
# a multinomial logit regression, drawn by a Metropolis-Hastings step whose
# proposal does not depend on the current value: a multivariate t with 5
# degrees of freedom at the mode of the block's conditional density, scaled
# by the inverse of its negative Hessian there (Newton's method from zero).
# A missing value adds nothing to a conditional; a skipped occasion (a row
# with no observed indicator, or a position of `occasions = "grid"` without
# a row) keeps its transition and has no emission.
# Relabelling, summaries and diagnostics are those of R/bayes-gibbs.R.

#' Emission log densities of every row in every profile
#'
#' @param design The one-hot design of the categorical indicators, or `NULL`.
#' @param parts The list of `.latents_gibbs_gaussian_data()`, or `NULL`.
#' @param probabilities Profiles-by-design-columns response probabilities.
#' @param means,variances Profiles-by-items matrices.
#' @return A rows-by-profiles matrix of log densities; a row with no observed
#'   indicator is a row of zeros.
#' @noRd
.latents_gibbs_lta_emission <- function(design, parts, probabilities, means, variances) {
  categorical <- if (is.null(design)) 0 else tcrossprod(design, log(probabilities))
  gaussian <- if (is.null(parts)) 0 else -0.5 * (
    tcrossprod(parts$observed, log(2 * pi * variances) + means^2 / variances) +
      tcrossprod(parts$square, 1 / variances) -
      2 * tcrossprod(parts$value, means / variances))
  categorical + gaussian
}

#' The largest value of every row
#' @param x A numeric matrix with at least one column.
#' @return One value per row.
#' @noRd
.latents_gibbs_lta_row_max <- function(x) {
  do.call(pmax, lapply(seq_len(ncol(x)), function(column) x[, column]))
}

#' Draw one column per row with probability proportional to the row's weights
#'
#' Inverse-CDF sampling, one uniform per row; the cumulative weights are
#' formed column by column, so the cost does not grow with an R call per row.
#'
#' @param weights Matrix of non-negative weights, each row with a positive sum.
#' @return An integer vector, one column index per row.
#' @noRd
.latents_gibbs_lta_draw <- function(weights) {
  columns <- lapply(seq_len(ncol(weights)), function(column) weights[, column])
  cumulative <- Reduce(`+`, columns, accumulate = TRUE)
  target <- stats::runif(nrow(weights)) * cumulative[[length(cumulative)]]
  # The number of cumulative weights below the target, plus one; the last
  # column is never passed, so a rounding shortfall cannot leave the range.
  # A single column leaves nothing to count: every row takes it.
  below <- lapply(cumulative[-length(cumulative)], function(total) total < target)
  1L + as.integer(Reduce(`+`, below, accumulate = FALSE, integer(nrow(weights))))
}

#' The transition matrix of one step
#'
#' @param transition One profiles-by-profiles matrix (the same at every step),
#'   or a list with one matrix per step, the first from the first occasion to
#'   the second.
#' @param step The step.
#' @return The profiles-by-profiles matrix of the step.
#' @noRd
.latents_gibbs_lta_step <- function(transition, step) {
  if (is.list(transition)) transition[[step]] else transition
}

#' The profile probabilities one step on
#'
#' @param current Units-by-profiles probabilities.
#' @param step The step's transition matrix, or a units-by-profiles-by-profiles
#'   array holding every unit's own matrix.
#' @return Units-by-profiles probabilities of the next occasion's profile.
#' @noRd
.latents_gibbs_lta_predict <- function(current, step) {
  if (is.matrix(step)) return(current %*% step)
  Reduce(`+`, lapply(seq_len(ncol(current)), function(from) {
    current[, from] * matrix(step[, from, ], nrow(current))
  }))
}

#' Forward filtering over the occasions, all units at once
#'
#' @param emission Rows-by-profiles log densities.
#' @param layout The list of `.latents_gibbs_lta_layout()`.
#' @param initial Initial probabilities, or a units-by-profiles matrix of
#'   every unit's own.
#' @param transition Profiles-by-profiles transition matrix, rows summing to
#'   one, or a list with one element per step (`.latents_gibbs_lta_step()`):
#'   a matrix, or a units-by-profiles-by-profiles array of every unit's own.
#' @return A list with `filtered` (one units-by-profiles matrix per occasion:
#'   the probability of each profile given the unit's data up to the occasion;
#'   beyond a unit's last occasion, that of its last occasion) and
#'   `log_likelihood` (the observed-data log likelihood).
#' @noRd
.latents_gibbs_lta_forward <- function(emission, layout, initial, transition) {
  padded <- rbind(emission, 0)
  n_units <- nrow(layout$index)
  filtered <- vector("list", layout$n_occasions)
  log_likelihood <- 0
  predicted <- if (is.matrix(initial)) initial else {
    matrix(initial, n_units, length(initial), byrow = TRUE)
  }
  # A `for` loop over occasions is the recursion: each occasion is filtered
  # from the one before it. Everything inside is vectorised over units.
  for (occasion in seq_len(layout$n_occasions)) {
    log_density <- padded[layout$index[, occasion], , drop = FALSE]
    highest <- .latents_gibbs_lta_row_max(log_density)
    joint <- predicted * exp(log_density - highest)
    total <- rowSums(joint)
    inside <- layout$span >= occasion
    current <- joint / total
    if (occasion > 1L) {
      current[!inside, ] <- filtered[[occasion - 1L]][!inside, , drop = FALSE]
    }
    log_likelihood <- log_likelihood + sum((highest + log(total))[inside])
    filtered[[occasion]] <- current
    if (occasion < layout$n_occasions) {
      predicted <- .latents_gibbs_lta_predict(
        current, .latents_gibbs_lta_step(transition, occasion))
    }
  }
  list(filtered = filtered, log_likelihood = log_likelihood)
}

#' Draw every unit's sequence of profiles given the filtered probabilities
#'
#' Backward sampling: the last occasion from its filtered probabilities, each
#' earlier one from the filtered probabilities times the probability of the
#' move to the profile drawn after it.
#'
#' @param filtered The `filtered` list of `.latents_gibbs_lta_forward()`.
#' @param layout The list of `.latents_gibbs_lta_layout()`.
#' @param transition The transition matrix.
#' @return A units-by-occasions integer matrix, `NA` beyond a unit's last
#'   occasion.
#' @noRd
.latents_gibbs_lta_sequences <- function(filtered, layout, transition) {
  states <- matrix(NA_integer_, nrow(layout$index), layout$n_occasions)
  # A `for` loop backwards over occasions: each draw conditions on the next.
  for (occasion in rev(seq_len(layout$n_occasions))) {
    active <- which(layout$span >= occasion)
    weights <- filtered[[occasion]][active, , drop = FALSE]
    later <- layout$span[active] > occasion
    if (any(later)) {
      step <- .latents_gibbs_lta_step(transition, occasion)
      drawn <- states[active[later], occasion + 1L]
      # The probability of the move into the profile drawn next, from every
      # profile: a column of the step's matrix, or of the unit's own matrix.
      into <- if (is.matrix(step)) t(step)[drawn, , drop = FALSE] else {
        matrix(step[cbind(rep(active[later], times = ncol(weights)),
                          rep(seq_len(ncol(weights)), each = length(drawn)),
                          rep(drawn, times = ncol(weights)))], length(drawn))
      }
      weights[later, ] <- weights[later, , drop = FALSE] * into
    }
    states[active, occasion] <- .latents_gibbs_lta_draw(weights)
  }
  states
}

#' Smoothed profile probabilities of every row
#'
#' The probability of each profile at each occasion given all of the unit's
#' data, by the backward recursion on the filtered probabilities.
#'
#' @param emission,layout,initial,transition As in
#'   `.latents_gibbs_lta_forward()`.
#' @return A rows-by-profiles matrix whose rows sum to one.
#' @noRd
.latents_gibbs_lta_smoothed <- function(emission, layout, initial, transition) {
  filtered <- .latents_gibbs_lta_forward(emission, layout, initial, transition)$filtered
  smoothed <- matrix(NA_real_, nrow(emission), ncol(emission))
  later <- NULL
  # A `for` loop backwards over occasions: each one is smoothed from the next.
  for (occasion in rev(seq_len(layout$n_occasions))) {
    current <- filtered[[occasion]]
    if (!is.null(later)) {
      step <- .latents_gibbs_lta_step(transition, occasion)
      ratio <- later / .latents_gibbs_lta_predict(current, step)
      continued <- current * if (is.matrix(step)) tcrossprod(ratio, step) else {
        vapply(seq_len(ncol(current)), function(from) {
          rowSums(ratio * matrix(step[, from, ], nrow(current)))
        }, numeric(nrow(current)))
      }
      inside <- layout$span > occasion
      current[inside, ] <- continued[inside, , drop = FALSE]
    }
    rows <- layout$slot[, occasion]
    present <- !is.na(rows)
    smoothed[rows[present], ] <- current[present, , drop = FALSE]
    later <- current
  }
  smoothed
}

#' Counts of the sampled sequences
#'
#' @param states Units-by-occasions sampled profiles.
#' @param layout The list of `.latents_gibbs_lta_layout()`.
#' @param n_classes Number of profiles.
#' @param by_step Whether the moves are counted step by step.
#' @return A list with `initial` (units starting in each profile), `moves`
#'   (profiles by profiles: moves from the row's profile to the column's; with
#'   `by_step`, a list of such matrices, one per step) and `membership` (the
#'   profile of every row of the data).
#' @noRd
.latents_gibbs_lta_counts <- function(states, layout, n_classes, by_step = FALSE) {
  from <- states[, -ncol(states), drop = FALSE]
  to <- states[, -1L, drop = FALSE]
  moved <- !is.na(to)
  membership <- integer(layout$n_rows)
  membership[layout$slot[layout$cells]] <- states[layout$cells]
  count <- function(from, to) {
    matrix(tabulate((to - 1L) * n_classes + from, n_classes^2), n_classes)
  }
  list(initial = tabulate(states[, 1L], n_classes),
       moves = if (by_step) {
         lapply(seq_len(ncol(to)), function(step) {
           count(from[moved[, step], step], to[moved[, step], step])
         })
       } else count(from[moved], to[moved]),
       membership = membership)
}

#' The occasions of every unit, for the sampler
#'
#' @param layout The list of `.multilpa_sequence_layout()`.
#' @return A list with `slot` (units by occasions: the row of the data, or
#'   `NA`), `index` (the same with `NA` replaced by one past the last row, a
#'   row of zero log density), `span` (occasions of each unit), `cells` (the
#'   positions of `slot` that hold a row), `n_occasions` and `n_rows`.
#' @noRd
.latents_gibbs_lta_layout <- function(layout) {
  index <- layout$slot
  index[is.na(index)] <- layout$n_observations + 1L
  list(slot = layout$slot, index = index, span = layout$span,
       cells = which(!is.na(layout$slot)), n_occasions = layout$n_occasions,
       n_rows = layout$n_observations)
}

#' Draw the measurement parameters given the sampled profiles
#'
#' The conjugate full conditionals of `lca()` and `lpa()`, the rows of the
#' data taking the place of the units: the response probabilities, then the
#' means given the current variances, then the variances given the new means.
#'
#' @param design,parts The categorical design and the Gaussian data, or `NULL`.
#' @param membership The profile of every row.
#' @param n_classes Number of profiles.
#' @param means,variances The current profiles-by-items values.
#' @param priors A list with `item`, `mean` and `variance`.
#' @param equal_variances Whether the profiles share each indicator's variance.
#' @return A list with `probabilities` (`NULL` without categorical
#'   indicators), `means` and `variances`.
#' @noRd
.latents_gibbs_measurement <- function(design, parts, membership, n_classes, means,
                                       variances, priors, equal_variances) {
  n_items <- ncol(means)
  probabilities <- if (!is.null(design)) {
    .latents_gibbs_dirichlet(
      .latents_gibbs_conditional(design, membership, n_classes, 0,
                                 priors$item)$items, attr(design, "item"))
  }
  if (n_items > 0L) {
    for_means <- .latents_gibbs_gaussian_conditional(
      parts, membership, n_classes, means, variances, priors$mean,
      priors$variance)
    means <- matrix(stats::rnorm(n_classes * n_items, for_means$mean_location,
                                 sqrt(for_means$mean_variance)), n_classes)
    for_variances <- .latents_gibbs_gaussian_conditional(
      parts, membership, n_classes, means, variances, priors$mean,
      priors$variance)
    shape <- for_variances$variance_shape
    scale <- for_variances$variance_scale
    if (equal_variances) {
      # One variance per indicator: the profiles' counts and sums of
      # squares add, and the prior enters once.
      shape <- matrix(colSums(shape) - (n_classes - 1L) * priors$variance$shape,
                      n_classes, n_items, byrow = TRUE)
      scale <- matrix(colSums(scale) - (n_classes - 1L) * priors$variance$scale,
                      n_classes, n_items, byrow = TRUE)
      gamma <- matrix(stats::rgamma(n_items, shape[1L, ]), n_classes, n_items,
                      byrow = TRUE)
    } else {
      gamma <- stats::rgamma(n_classes * n_items, shape)
    }
    variances <- matrix(scale / pmax(gamma, .Machine$double.xmin), n_classes)
  }
  list(probabilities = probabilities, means = means, variances = variances)
}

#' Log probabilities of a multinomial logit with a reference outcome
#'
#' @param design Rows-by-covariates design matrix (with its column of ones).
#' @param coefficients Covariates by the outcomes other than the reference,
#'   in their order.
#' @param reference The outcome whose linear predictor is zero.
#' @param n_outcomes Number of outcomes.
#' @return A rows-by-outcomes matrix of log probabilities.
#' @noRd
.latents_gibbs_logit_log <- function(design, coefficients, reference, n_outcomes) {
  predictor <- matrix(0, nrow(design), n_outcomes)
  predictor[, -reference] <- design %*% coefficients
  if (nrow(design) == 0L) return(predictor)
  predictor <- predictor - .latents_gibbs_lta_row_max(predictor)
  predictor - log(rowSums(exp(predictor)))
}

#' The mode and curvature of the conditional density of logit coefficients
#'
#' Newton's method from zero on the log of the multinomial logit likelihood
#' times a normal prior of mean zero, a concave function; a step that does
#' not raise it is halved.
#'
#' @param design,reference,n_outcomes As in `.latents_gibbs_logit_log()`.
#' @param indicator Rows-by-outcomes matrix of zeros and ones: the outcome of
#'   every row.
#' @param precision The prior precision matrix of the coefficients, stacked
#'   outcome by outcome.
#' @return A list with `mode` (covariates by outcomes other than the
#'   reference), `information` (the negative Hessian at the mode) and
#'   `log_density` (a function of a coefficient matrix: the log density up to
#'   a constant).
#' @noRd
.latents_gibbs_logit_mode <- function(design, indicator, reference, n_outcomes,
                                      precision) {
  others <- seq_len(n_outcomes)[-reference]
  n_covariates <- ncol(design)
  log_density <- function(value) {
    sum(indicator * .latents_gibbs_logit_log(design, value, reference, n_outcomes)) -
      0.5 * sum(as.vector(value) * (precision %*% as.vector(value)))
  }
  curvature <- function(value) {
    probability <- exp(.latents_gibbs_logit_log(design, value, reference,
                                                n_outcomes))[, others, drop = FALSE]
    blocks <- lapply(seq_along(others), function(column) {
      do.call(rbind, lapply(seq_along(others), function(row) {
        weight <- probability[, row] * ((row == column) - probability[, column])
        crossprod(design * weight, design)
      }))
    })
    list(gradient = as.vector(crossprod(design, indicator[, others, drop = FALSE] -
                                          probability)) -
           as.vector(precision %*% as.vector(value)),
         information = precision + do.call(cbind, blocks))
  }
  value <- matrix(0, n_covariates, length(others))
  height <- log_density(value)
  # A `for` loop is the iteration: each Newton step starts from the last.
  for (iteration in seq_len(100L)) {
    local <- curvature(value)
    step <- matrix(solve(local$information, local$gradient), n_covariates)
    size <- 1
    candidate <- log_density(value + step)
    while (candidate < height && size > 1e-8) {
      size <- size / 2
      candidate <- log_density(value + size * step)
    }
    value <- value + size * step
    height <- candidate
    if (max(abs(size * step)) < 1e-10) break
  }
  list(mode = value, information = curvature(value)$information,
       log_density = log_density)
}

#' Draw a block of logit coefficients by an independence Metropolis-Hastings step
#'
#' The proposal is a multivariate t with 5 degrees of freedom at the mode of
#' the block's conditional density, scaled by the inverse of the negative
#' Hessian there: it depends on the data and the sampled profiles only, not
#' on the current coefficients, and its tails are heavier than the target's.
#'
#' @param design,indicator,reference,n_outcomes,precision As in
#'   `.latents_gibbs_logit_mode()`.
#' @param current The current coefficient matrix.
#' @return A list with `coefficients` (the proposal when it is accepted, else
#'   `current`) and `accepted`.
#' @noRd
.latents_gibbs_logit_draw <- function(design, indicator, reference, n_outcomes,
                                      precision, current) {
  fit <- .latents_gibbs_logit_mode(design, indicator, reference, n_outcomes, precision)
  degrees <- 5
  size <- length(fit$mode)
  root <- chol(fit$information)
  proposal <- fit$mode + matrix(backsolve(root, stats::rnorm(size)) /
                                  sqrt(stats::rchisq(1L, degrees) / degrees),
                                nrow(fit$mode))
  log_proposal <- function(value) {
    distance <- sum((root %*% as.vector(value - fit$mode))^2)
    -0.5 * (degrees + size) * log1p(distance / degrees)
  }
  log_ratio <- fit$log_density(proposal) - fit$log_density(current) +
    log_proposal(current) - log_proposal(proposal)
  accepted <- is.finite(log_ratio) && log(stats::runif(1L)) < log_ratio
  list(coefficients = if (accepted) proposal else current, accepted = accepted)
}

#' The initial and transition probabilities of every unit under covariates
#'
#' @param covariates The list the engine builds: `initial` (units by
#'   covariates, or `NULL`), `transition` (a list of such matrices, one per
#'   step, read at the occasion moved into, or `NULL`).
#' @param initial,transition The probabilities drawn without covariates.
#' @param initial_coefficients Covariates by profiles but the last.
#' @param transition_coefficients A list with, for every profile, the
#'   covariates-by-other-profiles coefficients of the moves from it.
#' @param n_classes Number of profiles.
#' @return A list with `initial` and `transition` as
#'   `.latents_gibbs_lta_forward()` takes them.
#' @noRd
.latents_gibbs_lta_unit_chain <- function(covariates, initial, transition,
                                          initial_coefficients,
                                          transition_coefficients, n_classes) {
  if (!is.null(covariates$initial)) {
    initial <- exp(.latents_gibbs_logit_log(covariates$initial, initial_coefficients,
                                            n_classes, n_classes))
  }
  if (!is.null(covariates$transition)) {
    transition <- lapply(covariates$transition, function(design) {
      aperm(vapply(seq_len(n_classes), function(from) {
        exp(.latents_gibbs_logit_log(design, transition_coefficients[[from]], from,
                                     n_classes))
      }, matrix(0, nrow(design), n_classes)), c(1L, 3L, 2L))
    })
  }
  list(initial = initial, transition = transition)
}

#' The transition matrix averaged over the moves the units make
#'
#' @param moves The stacked design of every move: rows by covariates.
#' @param transition_coefficients As in `.latents_gibbs_lta_unit_chain()`.
#' @param n_classes Number of profiles.
#' @return A profiles-by-profiles matrix, rows summing to one.
#' @noRd
.latents_gibbs_lta_average <- function(moves, transition_coefficients, n_classes) {
  t(vapply(seq_len(n_classes), function(from) {
    colMeans(exp(.latents_gibbs_logit_log(moves, transition_coefficients[[from]], from,
                                          n_classes)))
  }, numeric(n_classes)))
}

#' Run one chain of the latent transition Gibbs sampler
#'
#' @param design,parts The categorical design and the Gaussian data, or `NULL`.
#' @param layout The list of `.latents_gibbs_lta_layout()`.
#' @param n_classes Number of profiles.
#' @param n_iter,burn_in,thin Sweeps, sweeps discarded, and the thinning step.
#' @param priors A list with `class`, `transition`, `item` (Dirichlet
#'   parameters), `mean` and `variance` (as in
#'   `.latents_gibbs_gaussian_conditional()`).
#' @param equal_variances Whether the profiles share each indicator's variance.
#' @param centre,spread The Gaussian indicators' means and variances, for the
#'   start.
#' @param by_step Whether every step has its own transition matrix
#'   (`transitions = "occasion"`).
#' @param covariates `NULL`, or the list the engine builds for
#'   `initial_covariates` and `transition_covariates`: `initial`,
#'   `transition` (see `.latents_gibbs_lta_unit_chain()`), `moves` (the
#'   stacked design of every move), `unit` and `step` (the unit and the step
#'   of every row of `moves`), `initial_precision` and `transition_precision`
#'   (the prior precision of a block of coefficients). With covariates the
#'   stored initial probabilities and transition matrix are the averages over
#'   the units and over the moves, and the coefficients are stored after the
#'   shared variances: the initial ones, then those of the moves from every
#'   profile.
#' @return A list with `draws` (kept sweeps by parameters: the initial
#'   probabilities, the response probabilities, the means and, when they
#'   differ between profiles, the variances, each profiles by columns; then
#'   the transition matrix column by column, with `by_step` one matrix after
#'   another in the order of the steps; then the shared variances),
#'   `shares` (kept sweeps by profiles: the share of the rows sampled in each
#'   profile) and `log_likelihood`.
#' @noRd
.latents_gibbs_lta_chain <- function(design, parts, layout, n_classes, n_iter,
                                     burn_in, thin, priors, equal_variances,
                                     centre, spread, by_step = FALSE,
                                     covariates = NULL) {
  item <- attr(design, "item")
  n_columns <- if (is.null(design)) 0L else ncol(design)
  n_items <- length(centre)
  kept <- seq.int(burn_in + thin, n_iter, by = thin)
  slot <- match(seq_len(n_iter), kept)
  n_steps <- if (by_step) layout$n_occasions - 1L else 1L
  with_initial <- !is.null(covariates$initial)
  with_moves <- !is.null(covariates$transition)
  initial_coefficients <- if (with_initial) {
    matrix(0, ncol(covariates$initial), n_classes - 1L)
  }
  transition_coefficients <- if (with_moves) {
    rep(list(matrix(0, ncol(covariates$moves), n_classes - 1L)), n_classes)
  }
  width <- n_classes * (1L + n_columns + n_items * (2L - equal_variances)) +
    n_steps * n_classes^2 + n_items * equal_variances +
    length(initial_coefficients) + length(unlist(transition_coefficients))
  draws <- matrix(NA_real_, length(kept), width)
  accepted <- c(initial = 0, transition = 0)
  shares <- matrix(NA_real_, length(kept), n_classes)
  log_likelihood <- rep(NA_real_, length(kept))
  # The start: equal initial and transition probabilities, response
  # probabilities drawn from their prior, means scattered around the
  # indicators' means by one standard deviation. Chains start apart.
  initial <- rep(1 / n_classes, n_classes)
  transition <- matrix(1 / n_classes, n_classes, n_classes)
  if (by_step) transition <- rep(list(transition), n_steps)
  probabilities <- if (n_columns > 0L) {
    .latents_gibbs_dirichlet(matrix(priors$item, n_classes, n_columns), item)
  }
  variances <- matrix(rep(spread, each = n_classes), n_classes)
  means <- matrix(rep(centre, each = n_classes) +
                    stats::rnorm(n_classes * n_items) * sqrt(variances), n_classes)
  one_block <- rep(1L, n_classes)
  # A `for` loop over sweeps is the algorithm: a Markov chain, each sweep
  # drawn given the one before it.
  for (sweep in seq_len(n_iter)) {
    emission <- .latents_gibbs_lta_emission(design, parts, probabilities, means,
                                            variances)
    units <- .latents_gibbs_lta_unit_chain(covariates, initial, transition,
                                           initial_coefficients,
                                           transition_coefficients, n_classes)
    forward <- .latents_gibbs_lta_forward(emission, layout, units$initial,
                                          units$transition)
    # The likelihood computed here belongs to the parameters of the previous
    # sweep, so it is stored with that sweep's draw.
    if (sweep > 1L && !is.na(slot[sweep - 1L])) {
      log_likelihood[slot[sweep - 1L]] <- forward$log_likelihood
    }
    states <- .latents_gibbs_lta_sequences(forward$filtered, layout, units$transition)
    counts <- .latents_gibbs_lta_counts(states, layout, n_classes, by_step)
    if (with_initial) {
      drawn <- .latents_gibbs_logit_draw(
        covariates$initial, diag(n_classes)[states[, 1L], , drop = FALSE], n_classes,
        n_classes, covariates$initial_precision, initial_coefficients)
      initial_coefficients <- drawn$coefficients
      accepted[["initial"]] <- accepted[["initial"]] + drawn$accepted
      initial <- colMeans(exp(.latents_gibbs_logit_log(
        covariates$initial, initial_coefficients, n_classes, n_classes)))
    } else {
      initial <- .latents_gibbs_dirichlet(
        matrix(priors$class + counts$initial, 1L), one_block)[1L, ]
    }
    if (with_moves) {
      from <- states[cbind(covariates$unit, covariates$step)]
      to <- states[cbind(covariates$unit, covariates$step + 1L)]
      moved <- lapply(seq_len(n_classes), function(origin) {
        rows <- which(from == origin)
        .latents_gibbs_logit_draw(
          covariates$moves[rows, , drop = FALSE],
          diag(n_classes)[to[rows], , drop = FALSE], origin, n_classes,
          covariates$transition_precision, transition_coefficients[[origin]])
      })
      transition_coefficients <- lapply(moved, `[[`, "coefficients")
      accepted[["transition"]] <- accepted[["transition"]] +
        mean(vapply(moved, `[[`, logical(1), "accepted"))
      transition <- .latents_gibbs_lta_average(covariates$moves,
                                               transition_coefficients, n_classes)
    } else {
      transition <- if (by_step) {
        lapply(counts$moves, function(moves) {
          .latents_gibbs_dirichlet(priors$transition + moves, one_block)
        })
      } else .latents_gibbs_dirichlet(priors$transition + counts$moves, one_block)
    }
    measured <- .latents_gibbs_measurement(design, parts, counts$membership,
                                           n_classes, means, variances, priors,
                                           equal_variances)
    probabilities <- measured$probabilities
    means <- measured$means
    variances <- measured$variances
    if (!is.na(slot[sweep])) {
      draws[slot[sweep], ] <- c(initial, probabilities, means,
                                if (!equal_variances) variances,
                                unlist(transition, use.names = FALSE),
                                if (equal_variances) variances[1L, ],
                                initial_coefficients,
                                unlist(transition_coefficients, use.names = FALSE))
      shares[slot[sweep], ] <- tabulate(counts$membership, n_classes) / layout$n_rows
    }
  }
  final <- .latents_gibbs_lta_emission(design, parts, probabilities, means, variances)
  units <- .latents_gibbs_lta_unit_chain(covariates, initial, transition,
                                         initial_coefficients, transition_coefficients,
                                         n_classes)
  log_likelihood[length(kept)] <- .latents_gibbs_lta_forward(
    final, layout, units$initial, units$transition)$log_likelihood
  list(draws = draws, shares = shares, log_likelihood = log_likelihood,
       accepted = accepted / n_iter)
}

#' The measurement signature of the maximum likelihood fit, the pivot
#'
#' @param arguments The arguments of the `lta()` call that define the model.
#' @param n_classes Number of profiles.
#' @param categorical,continuous The indicators of each kind, in the sampler's
#'   order.
#' @param seed The seed of the search.
#' @return A profiles-by-features matrix: the response probabilities of the
#'   categorical indicators, then the means of the continuous ones.
#' @noRd
.latents_bayes_lta_pivot <- function(arguments, n_classes, categorical, continuous,
                                     seed) {
  fit <- do.call(lta, c(arguments, list(n_profiles = n_classes, seed = seed)))
  probabilities <- if (length(categorical) > 0L) {
    do.call(cbind, lapply(fit$response_probabilities[categorical], as.matrix))
  }
  means <- if (length(continuous) > 0L) {
    as.matrix(fit$means)[, continuous, drop = FALSE]
  }
  unname(cbind(probabilities, means))
}

#' The covariates of the initial and transition probabilities, for the sampler
#'
#' @param data,vars The data and the indicator names.
#' @param layout The list of `.latents_gibbs_lta_layout()`.
#' @param n_classes Number of profiles.
#' @param initial_covariates,transition_covariates,coefficient_prior As in
#'   `.latents_bayes_lta()`.
#' @param by_step Whether `transitions = "occasion"` was asked for.
#' @return `NULL` without covariates, else the list
#'   `.latents_gibbs_lta_chain()` takes as `covariates`.
#' @noRd
.latents_bayes_lta_covariates <- function(data, vars, layout, n_classes,
                                          initial_covariates, transition_covariates,
                                          coefficient_prior, by_step) {
  refuse <- function(message, class = "latents_bad_argument") {
    stop(errorCondition(message, class = class, call = NULL))
  }
  check <- function(names, argument) {
    valid <- is.character(names) && !anyNA(names) && anyDuplicated(names) == 0L &&
      all(names %in% names(data)) && !any(names %in% vars)
    if (!valid) {
      refuse(sprintf(paste("`%s` must name distinct columns of `data` that are not",
                           "indicators."), argument))
    }
    numeric_columns <- vapply(data[names], is.numeric, logical(1))
    if (!all(numeric_columns)) {
      refuse(sprintf("`%s` must be numeric; %s not.", argument,
                     paste(sprintf("`%s` is", names[!numeric_columns]), collapse = ", ")))
    }
  }
  check(initial_covariates, "initial_covariates")
  check(transition_covariates, "transition_covariates")
  with_initial <- length(initial_covariates) > 0L
  with_moves <- length(transition_covariates) > 0L
  if (!with_initial && !with_moves) return(NULL)
  valid_prior <- is.numeric(coefficient_prior) && length(coefficient_prior) == 1L &&
    is.finite(coefficient_prior) && coefficient_prior > 0
  if (!valid_prior) {
    refuse("`coefficient_prior` must be a single positive number (a prior variance).")
  }
  if (with_moves && by_step) {
    refuse(paste("`estimator = \"bayes\"` does not take `transition_covariates` with",
                 "`transitions = \"occasion\"`: the coefficients are the same at every step."))
  }
  design_at <- function(rows, names, argument) {
    design <- cbind(1, as.matrix(data[rows, names, drop = FALSE]))
    storage.mode(design) <- "double"
    colnames(design) <- c("(Intercept)", names)
    if (anyNA(design)) {
      refuse(sprintf("`%s` have missing values in rows the model reads them at.",
                     argument), "latents_bad_data")
    }
    design
  }
  others <- n_classes - 1L
  covariates <- list()
  if (with_initial) {
    first <- layout$slot[, 1L]
    if (anyNA(first)) {
      refuse(paste("`initial_covariates` are read at each unit's first occasion, and a",
                   "unit has no row there."), "latents_bad_data")
    }
    covariates$initial <- design_at(first, initial_covariates, "initial_covariates")
    # Differences from the last profile of independent N(0, variance / 2)
    # coefficients: variance on the diagonal, half of it elsewhere.
    covariates$initial_precision <- kronecker(
      solve(coefficient_prior / 2 * (diag(others) + 1)), diag(ncol(covariates$initial)))
  }
  if (with_moves) {
    steps <- seq_len(layout$n_occasions - 1L)
    n_units <- nrow(layout$slot)
    covariates$transition <- lapply(steps, function(step) {
      rows <- layout$slot[, step + 1L]
      moving <- layout$span > step
      if (anyNA(rows[moving])) {
        refuse(paste("`transition_covariates` are read at the occasion moved into, and a",
                     "unit has no row at an occasion inside its sequence."),
               "latents_bad_data")
      }
      design <- matrix(0, n_units, length(transition_covariates) + 1L,
                       dimnames = list(NULL, c("(Intercept)", transition_covariates)))
      design[moving, ] <- design_at(rows[moving], transition_covariates,
                                    "transition_covariates")
      design
    })
    moving <- lapply(steps, function(step) which(layout$span > step))
    covariates$moves <- do.call(rbind, lapply(steps, function(step) {
      covariates$transition[[step]][moving[[step]], , drop = FALSE]
    }))
    covariates$unit <- unlist(moving)
    covariates$step <- rep(steps, times = lengths(moving))
    covariates$transition_precision <- diag(ncol(covariates$moves) * others) /
      coefficient_prior
  }
  covariates
}

#' Relabel the logit coefficients of every draw
#'
#' The initial coefficients are differences from the last profile: with the
#' profiles in a new order they are the differences from the profile that is
#' last in it. The coefficients of the moves are differences from staying,
#' which a new order leaves a stay: only the origins and destinations move.
#'
#' @param draws,raw The draws relabelled so far and as sampled.
#' @param orders Draws by profiles: new profile `j` of a draw is its sampled
#'   profile `orders[, j]`.
#' @param initial_columns,move_columns The columns of the coefficients.
#' @param n_initial,n_moves The covariates (with the intercept) of each block.
#' @return `draws` with the coefficient columns relabelled.
#' @noRd
.latents_bayes_lta_relabel_logits <- function(draws, raw, orders, initial_columns,
                                              move_columns, n_initial, n_moves) {
  n_classes <- ncol(orders)
  classes <- seq_len(n_classes)
  key <- apply(orders, 1L, paste, collapse = "-")
  Reduce(function(draws, one) {
    rows <- which(key == one)
    order <- orders[rows[[1L]], ]
    if (n_initial > 0L) {
      # Draws by covariates by profiles, zeros for the last profile.
      full <- array(0, c(length(rows), n_initial, n_classes))
      full[, , -n_classes] <- raw[rows, initial_columns]
      moved <- full[, , order, drop = FALSE] -
        as.vector(full[, , order[n_classes], drop = FALSE])
      draws[rows, initial_columns] <- moved[, , -n_classes, drop = FALSE]
    }
    if (n_moves > 0L) {
      # Draws by covariates by origins by destinations, zeros for staying.
      block <- n_moves * (n_classes - 1L)
      full <- array(0, c(length(rows), n_moves, n_classes, n_classes))
      invisible(lapply(classes, function(from) {
        full[, , from, -from] <<- raw[rows, move_columns[(from - 1L) * block +
                                                           seq_len(block)]]
      }))
      moved <- full[, , order, order, drop = FALSE]
      draws[rows, move_columns] <- do.call(cbind, lapply(classes, function(from) {
        matrix(moved[, , from, -from, drop = FALSE], length(rows))
      }))
    }
    draws
  }, unique(key), draws)
}

#' Fit a latent transition model by Gibbs sampling
#'
#' The engine behind `lta(estimator = "bayes")`.
#'
#' @param data,vars,id,time,variance_model,missing,categorical,occasions As in
#'   [lta()].
#' @param transitions `"homogeneous"` (default): one transition matrix.
#'   `"occasion"`: one matrix per step, each row of each with the prior
#'   Dirichlet(`transition_prior`).
#' @param initial_covariates,transition_covariates Numeric columns of `data`.
#'   The initial logits against the last profile are linear in the first, read
#'   at each unit's first occasion; the logits of a move against staying are
#'   linear in the second, read at the occasion moved into.
#' @param coefficient_prior The prior variance of a logit coefficient, with
#'   mean zero (default 5). The initial coefficients of the profiles are the
#'   differences from the last profile of independent N(0, half of it)
#'   coefficients, one set per profile, so that the prior does not depend on
#'   which profile is last: each has the stated variance.
#' @param n_classes The number of profiles.
#' @param n_chains,n_iter,burn_in,thin,seed,pivot,call As in
#'   `.latents_bayes_lca()`.
#' @param class_prior Dirichlet parameter of the initial probabilities
#'   (default 1: uniform).
#' @param transition_prior Dirichlet parameter of each row of the transition
#'   matrix (default 1: uniform).
#' @param item_prior Dirichlet parameter of the response probabilities of a
#'   categorical indicator (default 1).
#' @param mean_prior,variance_prior As in `.latents_bayes_lpa()`.
#' @return An object of class `latents_bayes`.
#' @noRd
.latents_bayes_lta <- function(data, vars, n_classes, id = NULL, time = NULL,
                               variance_model = c("varying", "equal"),
                               missing = c("error", "fiml"),
                               categorical = character(),
                               occasions = c("observed", "grid"),
                               transitions = c("homogeneous", "occasion"),
                               initial_covariates = character(),
                               transition_covariates = character(),
                               n_chains = 4L, n_iter = 2000L,
                               burn_in = floor(n_iter / 2), thin = 1L, seed = NULL,
                               class_prior = 1, transition_prior = 1, item_prior = 1,
                               mean_prior = NULL, variance_prior = NULL,
                               coefficient_prior = 5,
                               pivot = c("ml", "map"), call = NULL) {
  .latents_require(
    "`id` must be a single column name; a transition model needs the units whose occasions it orders" =
      is.character(id) && length(id) == 1L && !is.na(id),
    "`time` must be supplied; a transition model is defined by the ordering" =
      !is.null(time),
    "`categorical` must be a character vector of indicator names" =
      is.character(categorical) && !anyNA(categorical))
  variance_model <- .latents_match_arg(variance_model, c("varying", "equal"),
                                       "variance_model")
  missing <- .latents_match_arg(missing, c("error", "fiml"), "missing")
  occasions <- .latents_match_arg(occasions, c("observed", "grid"), "occasions")
  transitions <- .latents_match_arg(transitions, c("homogeneous", "occasion"),
                                    "transitions")
  by_step <- identical(transitions, "occasion")
  .multilpa_check_columns(data, vars, id)
  if (anyDuplicated(categorical) || !all(categorical %in% vars)) {
    stop(errorCondition("`categorical` must name distinct indicators listed in `vars`.",
                        class = "latents_bad_categorical", call = NULL))
  }
  settings <- .latents_bayes_settings(data, vars, n_classes, n_chains, n_iter,
                                      burn_in, thin, seed, class_prior, pivot)
  n_classes <- settings$n_classes
  if (n_classes < 2L) {
    stop(errorCondition(
      "`n_profiles` must be at least two; a single profile has nothing to move between.",
      class = "latents_bad_transition", call = NULL))
  }
  settings$transition_prior <- .latents_bayes_positive(transition_prior,
                                                       "transition_prior")
  settings$item_prior <- .latents_bayes_positive(item_prior, "item_prior")
  mean_prior <- .latents_bayes_pair(mean_prior, "mean_prior", first_positive = FALSE)
  variance_prior <- .latents_bayes_pair(variance_prior, "variance_prior",
                                        first_positive = TRUE)
  time_values <- .multilpa_time_values(data, time, id, vars)
  measurement <- .multilpa_prepare_indicators(data, vars, categorical, missing,
                                              formals(lta)$min_probability)
  continuous <- measurement$continuous
  groups <- .multilpa_prepare_groups(data[[id]])
  sequence_layout <- .multilpa_sequence_layout(groups$index, time_values, groups$n,
                                               occasions)
  if (sequence_layout$n_occasions < 2L) {
    stop(errorCondition(
      "No group is observed at two occasions, so no transition can be estimated.",
      class = "latents_bad_transition", call = NULL))
  }
  layout <- .latents_gibbs_lta_layout(sequence_layout)
  covariates <- .latents_bayes_lta_covariates(data, vars, layout, n_classes,
                                              initial_covariates,
                                              transition_covariates, coefficient_prior,
                                              by_step)
  with_initial <- !is.null(covariates$initial)
  with_moves <- !is.null(covariates$transition)
  settings$coefficient_prior <- if (with_initial || with_moves) coefficient_prior

  design <- if (length(categorical) > 0L) {
    .latents_gibbs_design(measurement$codes, measurement$n_categories)
  }
  n_columns <- if (is.null(design)) 0L else ncol(design)
  item <- attr(design, "item")
  n_items <- length(continuous)
  parts <- if (n_items > 0L) .latents_gibbs_gaussian_data(measurement$x)
  centre <- colMeans(measurement$x, na.rm = TRUE)
  spread <- apply(measurement$x, 2L, stats::var, na.rm = TRUE)
  equal_variances <- identical(variance_model, "equal") && n_items > 0L
  priors <- list(
    class = settings$class_prior, transition = settings$transition_prior,
    item = settings$item_prior,
    mean = list(
      mean = if (is.null(mean_prior)) centre else rep(mean_prior[[1L]], n_items),
      variance = if (is.null(mean_prior)) 100 * spread else rep(mean_prior[[2L]], n_items)),
    variance = list(
      shape = rep(if (is.null(variance_prior)) 1 else variance_prior[[1L]], n_items),
      scale = if (is.null(variance_prior)) spread else rep(variance_prior[[2L]], n_items)))
  settings$mean_prior <- priors$mean
  settings$variance_prior <- priors$variance
  settings$variance_model <- variance_model
  settings$transitions <- transitions

  # The pivot is found before the sampler's seed is set, so the ML search
  # does not move the chains' stream. It is the measurement of the model with
  # one transition matrix, whatever `transitions` is: the profiles are told
  # apart by their measurement alone.
  pivot_signature <- if (identical(settings$pivot, "ml")) {
    .latents_bayes_lta_pivot(
      list(data = data, vars = vars, id = id, time = time,
           variance_model = variance_model, missing = missing,
           categorical = categorical, occasions = occasions),
      n_classes, categorical, continuous, seed %||% 1L)
  }

  .latents_local_seed(seed)
  chains <- lapply(seq_len(settings$n_chains), function(chain) {
    .latents_gibbs_lta_chain(design, parts, layout, n_classes, settings$n_iter,
                             settings$burn_in, settings$thin, priors,
                             equal_variances, centre, spread, by_step, covariates)
  })

  classes <- seq_len(n_classes)
  block <- n_classes * n_items
  probability_columns <- n_classes + seq_len(n_classes * n_columns)
  mean_columns <- n_classes * (1L + n_columns) + seq_len(block)
  class_width <- n_classes * (1L + n_columns + n_items * (2L - equal_variances))
  n_steps <- if (by_step) layout$n_occasions - 1L else 1L
  variance_columns <- if (equal_variances) {
    class_width + n_steps * n_classes^2 + seq_len(n_items)
  } else max(mean_columns, n_classes) + seq_len(block)
  transition_columns <- class_width + seq_len(n_steps * n_classes^2)
  n_initial <- if (with_initial) ncol(covariates$initial) else 0L
  n_moves <- if (with_moves) ncol(covariates$moves) else 0L
  others <- n_classes - 1L
  initial_coefficient_columns <- class_width + n_steps * n_classes^2 +
    n_items * equal_variances + seq_len(n_initial * others)
  move_coefficient_columns <- class_width + n_steps * n_classes^2 +
    n_items * equal_variances + n_initial * others +
    seq_len(n_classes * n_moves * others)
  # The coefficients of a draw, as the chain holds them.
  initial_coefficients_at <- function(draw) {
    if (with_initial) matrix(draw[initial_coefficient_columns], n_initial)
  }
  move_coefficients_at <- function(draw) {
    if (!with_moves) return(NULL)
    lapply(seq_len(n_classes), function(from) {
      matrix(draw[move_coefficient_columns[(from - 1L) * n_moves * others +
                                             seq_len(n_moves * others)]], n_moves)
    })
  }
  # The transition matrices of a draw: one matrix, or one per step.
  transition_at <- function(draw) {
    if (!by_step) return(matrix(draw[transition_columns], n_classes))
    lapply(seq_len(n_steps), function(step) {
      matrix(draw[transition_columns[(step - 1L) * n_classes^2 + seq_len(n_classes^2)]],
             n_classes)
    })
  }
  missing_text <- NA_character_
  # With a matrix per step the table names the occasion moved into, as the
  # "transitions" table of the maximum likelihood fit does.
  label <- function(parameter, class, to = NA_integer_, indicator = missing_text,
                    category = missing_text, occasion = NA_integer_) {
    row <- data.frame(parameter = parameter, class = class, to = to,
                      indicator = indicator, category = category,
                      stringsAsFactors = FALSE)
    if (by_step) row <- cbind(row[c("parameter", "class", "to")], occasion = occasion,
                              row[c("indicator", "category")])
    row
  }
  class_labels <- rbind(
    label("initial", classes),
    if (n_columns > 0L) {
      label("response_probability", rep(classes, times = n_columns),
            indicator = rep(categorical[item], each = n_classes),
            category = rep(unlist(measurement$encoded$levels, use.names = FALSE),
                           each = n_classes))
    },
    if (n_items > 0L) {
      label("mean", rep(classes, times = n_items),
            indicator = rep(continuous, each = n_classes))
    },
    if (n_items > 0L && !equal_variances) {
      label("variance", rep(classes, times = n_items),
            indicator = rep(continuous, each = n_classes))
    })
  labels <- rbind(
    class_labels,
    label("transition", rep(classes, times = n_classes * n_steps),
          to = rep(rep(classes, each = n_classes), times = n_steps),
          occasion = if (by_step) rep(seq_len(n_steps) + 1L, each = n_classes^2) else
            NA_integer_),
    if (equal_variances) label("variance", NA_integer_, indicator = continuous),
    if (with_initial) {
      label("initial_coefficient", rep(classes[-n_classes], each = n_initial),
            indicator = rep(colnames(covariates$initial), times = others))
    },
    if (with_moves) {
      label("transition_coefficient", rep(classes, each = n_moves * others),
            to = unlist(lapply(classes, function(from) rep(classes[-from], each = n_moves))),
            indicator = rep(colnames(covariates$moves), times = n_classes * others))
    })
  draw_names <- ifelse(
    labels$parameter == "transition_coefficient",
    sprintf("transition_coefficient[%d,%d,%s]", labels$class, labels$to, labels$indicator),
    ifelse(
    labels$parameter == "transition",
    if (by_step) {
      sprintf("transition[%d,%d,%d]", labels$occasion, labels$class, labels$to)
    } else sprintf("transition[%d,%d]", labels$class, labels$to),
    ifelse(is.na(labels$indicator), sprintf("%s[%d]", labels$parameter, labels$class),
           ifelse(is.na(labels$class), sprintf("variance[%s]", labels$indicator),
                  ifelse(is.na(labels$category),
                         sprintf("%s[%d,%s]", labels$parameter, labels$class,
                                 labels$indicator),
                         sprintf("%s[%d,%s,%s]", labels$parameter, labels$class,
                                 labels$indicator, labels$category))))))

  measurement_at <- function(draw) {
    variances <- if (n_items == 0L) matrix(0, n_classes, 0L) else if (equal_variances) {
      matrix(draw[variance_columns], n_classes, n_items, byrow = TRUE)
    } else matrix(draw[variance_columns], n_classes)
    .latents_gibbs_lta_emission(
      design, parts,
      if (n_columns > 0L) matrix(draw[probability_columns], n_classes),
      matrix(draw[mean_columns], n_classes), variances)
  }
  log_dirichlet <- function(values, parameter, size) {
    lgamma(size * parameter) - size * lgamma(parameter) +
      (parameter - 1) * rowSums(log(values))
  }
  # The log density of normal coefficients of mean zero, one block per row.
  log_normal <- function(values, precision) {
    0.5 * as.numeric(determinant(precision)$modulus) -
      0.5 * ncol(values) * log(2 * pi) - 0.5 * rowSums((values %*% precision) * values)
  }
  log_prior <- function(raw) {
    # With covariates the stored probabilities are averages of the units'
    # own, not parameters: the prior is on the coefficients.
    density <- if (with_initial) {
      log_normal(raw[, initial_coefficient_columns, drop = FALSE],
                 covariates$initial_precision)
    } else log_dirichlet(raw[, classes, drop = FALSE], priors$class, n_classes)
    density <- density + if (with_moves) {
      Reduce(`+`, lapply(seq_len(n_classes), function(from) {
        log_normal(raw[, move_coefficient_columns[(from - 1L) * n_moves * others +
                                                    seq_len(n_moves * others)],
                       drop = FALSE], covariates$transition_precision)
      }))
    } else {
      n_steps * n_classes * (lgamma(n_classes * priors$transition) -
                               n_classes * lgamma(priors$transition)) +
        (priors$transition - 1) * rowSums(log(raw[, transition_columns, drop = FALSE]))
    }
    if (n_columns > 0L) {
      density <- density +
        n_classes * sum(lgamma(measurement$n_categories * priors$item) -
                          measurement$n_categories * lgamma(priors$item)) +
        (priors$item - 1) * rowSums(log(raw[, probability_columns, drop = FALSE]))
    }
    if (n_items > 0L) {
      times <- if (equal_variances) 1L else n_classes
      shape <- rep(priors$variance$shape, each = times)
      scale <- rep(priors$variance$scale, each = times)
      prior_mean <- rep(priors$mean$mean, each = n_classes)
      prior_sd <- sqrt(rep(priors$mean$variance, each = n_classes))
      density <- density + apply(raw, 1L, function(draw) {
        variance <- draw[variance_columns]
        sum(stats::dnorm(draw[mean_columns], prior_mean, prior_sd, log = TRUE)) +
          sum(shape * log(scale) - lgamma(shape) - (shape + 1) * log(variance) -
                scale / variance)
      })
    }
    density
  }
  describe <- function(prior, default, template) {
    if (is.null(prior)) default else sprintf(template, format(prior[[1L]]),
                                             format(prior[[2L]]))
  }
  fit <- .latents_bayes_result(
    chains, settings, log_prior = log_prior, pivot = pivot_signature,
    columns = c(probability_columns, mean_columns),
    scale = c(rep(1, n_columns), sqrt(spread)), labels = labels,
    conditional = function(draw) {
      units <- .latents_gibbs_lta_unit_chain(
        covariates, draw[classes], transition_at(draw), initial_coefficients_at(draw),
        move_coefficients_at(draw), n_classes)
      .latents_gibbs_lta_smoothed(measurement_at(draw), layout, units$initial,
                                  units$transition)
    },
    model = "lta", vars = vars,
    priors = paste(c(
      if (with_initial) {
        sprintf("initial logit coefficients N(0, %s)", format(coefficient_prior))
      } else sprintf("initial probabilities Dirichlet(%s)", format(priors$class)),
      if (with_moves) {
        sprintf("transition logit coefficients N(0, %s)", format(coefficient_prior))
      } else {
        sprintf("transition rows Dirichlet(%s)%s", format(priors$transition),
                if (by_step) sprintf(" (%d matrices, one per step)", n_steps) else "")
      },
      if (n_columns > 0L) sprintf("response probabilities Dirichlet(%s)",
                                  format(priors$item)),
      if (n_items > 0L) sprintf(
        "means %s, variances %s",
        describe(mean_prior, "N(indicator mean, 100 x indicator variance)", "N(%s, %s)"),
        describe(variance_prior, "inverse gamma(1, indicator variance)",
                 "inverse gamma(%s, %s)"))), collapse = ", "),
    call = call, class_columns = seq_len(class_width),
    transition_columns = transition_columns,
    shares = do.call(rbind, lapply(chains, `[[`, "shares")),
    draw_names = draw_names,
    after_relabel = if (with_initial || with_moves) {
      function(draws, raw, orders) {
        .latents_bayes_lta_relabel_logits(draws, raw, orders, initial_coefficient_columns,
                                          move_coefficient_columns, n_initial, n_moves)
      }
    })
  if (with_initial) {
    fit$chains$accepted_initial <- vapply(chains, function(chain) {
      chain$accepted[["initial"]]
    }, numeric(1))
  }
  if (with_moves) {
    fit$chains$accepted_transition <- vapply(chains, function(chain) {
      chain$accepted[["transition"]]
    }, numeric(1))
  }
  # The posteriors are one row per row of the data: its unit and occasion
  # are named beside it.
  fit$posteriors <- cbind(
    fit$posteriors["row"],
    stats::setNames(data.frame(data[[id]], data[[time]], stringsAsFactors = FALSE),
                    c(id, time)),
    fit$posteriors[setdiff(names(fit$posteriors), "row")])
  fit$n <- groups$n
  fit$n_rows <- layout$n_rows
  fit$n_occasions <- layout$n_occasions
  fit
}
