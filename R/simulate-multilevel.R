# simulate() for the models with random effects of clusters: mixtures with a
# random class logit or a random intercept of the clusters
# (R/multilevel-random.R), transition models with random logits
# (R/lta-random-logits.R) and two-level factor mixtures
# (R/factor-mixture-twolevel.R).
#
# Every draw is on the fitted design (clusters, persons, occasions and
# covariates as fitted) at the fitted parameters: the clusters' effects from
# their normal distributions (and a cluster's class from the fitted
# probabilities), each unit's class given its cluster's effects, then the
# unit's data from its class. A model of indicators returns the fitted data
# with every indicator drawn and the classes it was drawn from, the data sets
# stacked, as the profile, class and transition models do; a regression
# returns one column per draw, as the single-outcome regression does.

#' Draws of the indicators of a model, stacked on its fitted rows
#' @param object A fitted model.
#' @param nsim Number of draws.
#' @param seed `NULL` or a seed.
#' @param frame The fitted rows: the columns that are not drawn.
#' @param draw A function of no argument returning a list with `data` (the
#'   drawn indicators, one row per row of `frame`), `class` and
#'   `group_class` (one per row, or `NULL`).
#' @return The data sets stacked: `sim`, the columns of `frame` with the
#'   drawn indicators in place, `true_class` and, where the model has classes
#'   of clusters, `true_group_class`; the attribute `"seed"` as
#'   [stats::simulate()] records it.
#' @noRd
.latents_simulate_frames <- function(nsim, seed, frame, draw) {
  .latents_simulate_check(nsim, seed)
  .latents_simulate_check_names(frame)
  if (is.null(seed)) {
    if (!exists(".Random.seed", envir = globalenv(), inherits = FALSE)) stats::runif(1L)
    state <- get(".Random.seed", envir = globalenv())
  } else {
    state <- structure(seed, kind = as.list(RNGkind()))
  }
  .latents_local_seed(seed)
  draws <- lapply(seq_len(nsim), function(sim) {
    drawn <- draw()
    out <- cbind(data.frame(sim = rep(sim, nrow(frame))), frame)
    invisible(lapply(names(drawn$data), function(name) {
      out[[name]] <<- if (is.null(frame[[name]])) drawn$data[[name]] else
        .latents_simulated_column(drawn$data[[name]], frame[[name]])
    }))
    out$true_class <- drawn$class
    if (!is.null(drawn$group_class)) out$true_group_class <- drawn$group_class
    out
  })
  result <- do.call(rbind, draws)
  row.names(result) <- NULL
  attr(result, "seed") <- state
  result
}

#' The stored data of a fit, when they are its fitted rows
#' @param object A fitted model.
#' @param n The number of fitted rows.
#' @return The stored data, or `NULL` when the fit stores none or other rows.
#' @noRd
.latents_simulate_stored <- function(object, n) {
  stored <- .latents_fit_data(object)
  if (is.null(stored) || !identical(nrow(stored), as.integer(n))) return(NULL)
  stored
}

# ---------------------------------------------------------------------------
# Mixtures with random effects of the clusters.

#' Draw the data of one measurement block, every unit in its class
#' @param block A block of R/multilevel-random.R.
#' @param par The block's parameters.
#' @param classes Each unit's class.
#' @param shift `NULL`, or what the cluster's random intercept adds to the
#'   mean of each unit.
#' @return A named list of drawn columns: one per indicator (a factor of the
#'   indicator's categories, or numbers), or `outcome` for a regression
#'   (one value per unit) or a trajectory (one value per fitted row).
#' @noRd
.mlr_draw_block <- function(block, par, classes, shift = NULL) {
  n <- length(classes)
  switch(block$kind,
    categorical = stats::setNames(lapply(seq_along(block$items), function(d) {
      probability <- exp(block$log_probabilities(par)[[d]])
      labels <- block$levels[[d]]
      factor(labels[.latents_draw_rows(probability[classes, , drop = FALSE])],
             levels = labels)
    }), block$items),
    gaussian = stats::setNames(lapply(seq_along(block$items), function(d) {
      stats::rnorm(n, par[block$mean_index[classes, d]],
                   exp(par[block$sd_index[classes, d]]))
    }), block$items),
    regression = list(outcome = stats::rnorm(
      n, block$mean(par, shift)[cbind(seq_len(n), classes)],
      exp(par[block$sd_index])[classes])),
    trajectory = list(outcome = .mixture_draw_outcome(
      block$outcome, block$unpack(par), classes[block$outcome$unit_index])))
}

#' One draw from a mixture with random effects of the clusters
#'
#' The model of R/multilevel-random.R: a cluster's group class from the
#' fitted probabilities and its effects `u_c` (on the class logits) and
#' `u_y` (on the outcome's intercept) standard normal; each unit's class
#' from the multinomial logit `gamma_gk + z_i' a_k + lambda_k (u_c + w_j' b)`;
#' its data from the class's blocks, a regression's mean moved by
#' `tau u_y`.
#' @param object A `latents_multilevel_random` fit.
#' @return A list with `data` (the drawn columns), `class` (each unit's
#'   class) and `group_class` (each unit's cluster's, or `NULL` with one).
#' @noRd
.mlr_draw <- function(object) {
  spec <- object$spec
  parts <- .mlr_unpack(spec, unname(object$theta))
  if (is.null(spec$blocks[[1L]]$kind) ||
      (identical(spec$blocks[[1L]]$kind, "regression") && is.null(spec$blocks[[1L]]$mean))) {
    stop(errorCondition(paste(
      "This fit was made by an earlier version of latents and does not hold",
      "what a draw needs. Refit it with the current version."),
      class = "latents_incomplete_fit", call = NULL))
  }
  n <- spec$n_units
  cluster <- spec$cluster
  group <- .latents_draw_rows(matrix(exp(parts$log_group), spec$n_clusters,
                                     spec$n_group_classes, byrow = TRUE))
  membership <- if (spec$random_membership) stats::rnorm(spec$n_clusters)
  intercept <- if (spec$random_intercept) stats::rnorm(spec$n_clusters)
  eta <- parts$intercepts[group[cluster], , drop = FALSE]
  if (ncol(spec$covariates) > 0L) eta <- eta + spec$covariates %*% parts$slopes
  if (spec$random_membership) {
    factor_mean <- if (ncol(spec$factor_covariates) > 0L) {
      drop(spec$factor_covariates %*% parts$factor_slopes)
    } else 0
    eta <- eta + outer(membership[cluster] + factor_mean, parts$loadings)
  }
  classes <- .latents_draw_rows(exp(eta - .latents_log_sum_exp(eta)))
  shift <- if (spec$random_intercept) parts$tau * intercept[cluster]
  data <- unlist(lapply(seq_along(spec$blocks), function(b) {
    .mlr_draw_block(spec$blocks[[b]], parts$blocks[[b]], classes,
                    if (isTRUE(spec$blocks[[b]]$shifted)) shift)
  }), recursive = FALSE)
  list(data = data, class = classes,
       group_class = if (spec$n_group_classes > 1L) group[cluster])
}

#' The fitted rows of a profile or class model with a random class logit
#'
#' The stored data, or, for a fit that stores none, the clusters and the
#' covariates the model holds.
#' @param object A `latents_multilevel_random` fit of kind `"profiles"`.
#' @return A data frame, one row per fitted row.
#' @noRd
.mlr_frame <- function(object) {
  spec <- object$spec
  stored <- .latents_simulate_stored(object, spec$n_units)
  if (!is.null(stored)) return(stored)
  frame <- stats::setNames(data.frame(object$cluster_values[spec$cluster]), object$id)
  frame[colnames(spec$covariates)] <- as.data.frame(spec$covariates)
  frame[colnames(spec$factor_covariates)] <- as.data.frame(spec$factor_covariates)
  frame
}

#' Simulate from a mixture with random effects of the clusters
#'
#' A latent class or profile model with a random class logit returns the
#' fitted data with every indicator drawn, `true_class` and, with classes of
#' clusters, `true_group_class`, the data sets stacked under `sim`. A
#' regression or a latent class growth model returns one column per draw
#' (`sim_1`, ...), one value per fitted row.
#' @param object A `latents_multilevel_random` fit.
#' @param nsim,seed Number of draws and `NULL` or a seed.
#' @param ... Unused.
#' @return A data frame.
#' @noRd
#' @export
simulate.latents_multilevel_random <- function(object, nsim = 1, seed = NULL, ...) {
  if (!identical(object$kind, "profiles")) {
    return(.latents_simulate_columns(nsim, seed, function() .mlr_draw(object)$data$outcome))
  }
  .latents_simulate_frames(nsim, seed, .mlr_frame(object), function() .mlr_draw(object))
}

# ---------------------------------------------------------------------------
# Transition models with random logits.

#' One draw from a transition model with random effects of the clusters
#'
#' The model of R/lta-random-logits.R: a cluster's effects `z` standard
#' normal, moving the logits by `G Lambda z`; each person's first profile
#' from the initial logits and each later one from the logits of the moves
#' out of the profile before, at the person's covariates and the cluster's
#' shift; each row's indicators from its profile's distributions. A person's
#' chain runs over the occasions of the person's span, from the first
#' observed one.
#' @param object A `multilpa_random_lta` fit.
#' @return A list with `data` (the drawn indicators), `class` (each row's
#'   profile) and `group_class` (`NULL`).
#' @noRd
.lrl_draw <- function(object) {
  spec <- object$spec
  parts <- .lrl_unpack(spec, unname(object$theta))
  n_profiles <- spec$n_profiles
  n_free <- n_profiles - 1L
  free <- seq_len(n_free)
  n_units <- spec$n_units
  effects <- matrix(stats::rnorm(spec$n_clusters * spec$n_random), spec$n_clusters,
                    spec$n_random)
  shift <- (effects %*% t(parts$shift))[spec$cluster, , drop = FALSE]
  states <- matrix(NA_integer_, n_units, spec$n_occasions)
  states[, 1L] <- .latents_draw_rows(.lrl_softmax(
    cbind(spec$initial %*% parts$initial + shift[, free, drop = FALSE], 0)))
  # Each occasion's profile depends on the one before: the draw is vectorized
  # over persons and sequential over occasions.
  invisible(lapply(seq_len(spec$n_occasions)[-1L], function(t) {
    fixed <- spec$transition[[t - 1L]] %*% parts$transition
    origin <- states[, t - 1L]
    probability <- matrix(0, n_units, n_profiles)
    lapply(seq_len(n_profiles), function(k) {
      members <- which(origin == k)
      if (length(members) == 0L) return(NULL)
      columns <- (k - 1L) * n_free + free
      logits <- matrix(0, length(members), n_profiles)
      logits[, -k] <- fixed[members, columns, drop = FALSE] +
        shift[members, n_free + columns, drop = FALSE]
      probability[members, ] <<- .lrl_softmax(logits)
      NULL
    })
    states[, t] <<- .latents_draw_rows(probability)
  }))
  observed <- !is.na(spec$slot)
  profile <- integer(spec$n_rows)
  profile[spec$slot[observed]] <- states[observed]
  data <- unlist(lapply(seq_along(spec$blocks), function(b) {
    .mlr_draw_block(spec$blocks[[b]], parts$blocks[[b]], profile)
  }), recursive = FALSE)
  list(data = data, class = profile, group_class = NULL)
}

#' Simulate from a transition model with random effects of the clusters
#' @param object A `multilpa_random_lta` fit.
#' @param nsim,seed Number of draws and `NULL` or a seed.
#' @param ... Unused.
#' @return The fitted data with every indicator drawn and `true_class` (the
#'   profile of each row), the data sets stacked under `sim`.
#' @noRd
#' @export
simulate.multilpa_random_lta <- function(object, nsim = 1, seed = NULL, ...) {
  frame <- .latents_simulate_stored(object, object$spec$n_rows)
  if (is.null(frame)) {
    stop(errorCondition(paste(
      "This fit does not store the data it was fitted to, so its design (persons,",
      "occasions, clusters and covariates) cannot be rebuilt to simulate on."),
      class = "latents_incomplete_fit", call = NULL))
  }
  .latents_simulate_frames(nsim, seed, frame, function() .lrl_draw(object))
}

# ---------------------------------------------------------------------------
# Two-level factor mixtures.

#' One draw from a two-level factor mixture
#'
#' The model of R/factor-mixture-twolevel.R, in the indicators' units. With
#' a cluster factor: `b_j ~ N(0, tau2)` and `u_j ~ N(0, 1)` per cluster; a
#' person's profile from `logit P(c) = gamma_c + delta_c u_j`, the person's
#' factor `eta ~ N(0, psi_c)` and
#' `y = nu_c + lambda_b (alpha_c + b_j) + lambda_w eta + e`,
#' `e ~ N(0, Theta)`. With classes of clusters: the cluster's class from the
#' fitted probabilities, the person's profile from the fitted proportions,
#' and `y = nu_cg + lambda_w eta + e`. Binary, ordinal and count indicators
#' are drawn from their distributions at the same linear value.
#' @param object A `latents_fmm_two_level` fit.
#' @return A list with `data` (the drawn indicators; binary ones as 0 and 1,
#'   1 the higher of the two fitted values), `class` and `group_class`
#'   (`NULL` with a cluster factor).
#' @noRd
.ftl_draw <- function(object) {
  spec <- object$spec
  parts <- .ftl_unpack(spec, object$coefficients, natural = TRUE)
  covariates <- object$data$covariates
  raw <- function(block) {
    if (is.null(block)) return(NULL)
    sweep(sweep(block$values, 2L, block$scale, "*"), 2L, block$centre, "+")
  }
  predicted <- function(slopes, block) if (is.null(block)) 0 else drop(raw(block) %*% slopes)
  cluster <- object$data$cluster
  n <- object$data$n
  n_clusters <- object$data$n_clusters
  d <- spec$d
  by_factor <- identical(spec$design, "factor")
  if (by_factor) {
    level <- stats::rnorm(n_clusters, sd = abs(parts$sd))
    effect <- stats::rnorm(n_clusters)
    group <- rep(1L, n_clusters)
    random <- outer(effect[cluster], parts$slope)
  } else {
    group <- .latents_draw_rows(exp(.ftl_log_prior(parts$omega, parts$group,
                                                   raw(covariates$group), n_clusters)))
    random <- matrix(0, n, spec$n_profiles)
  }
  linear <- random + rep(parts$logit, each = n) +
    if (is.null(covariates$member)) 0 else tcrossprod(raw(covariates$member), parts$member)
  profile <- .latents_draw_rows(exp(linear - .latents_log_sum_exp(linear)))
  eta <- stats::rnorm(n, sd = sqrt(parts$psi[profile])) +
    predicted(parts$beta, covariates$within)
  nu <- matrix(parts$nu[cbind(rep(profile, d), rep(group[cluster], d),
                              rep(seq_len(d), each = n))], n, d)
  common <- if (!by_factor) rep(0, n) else {
    parts$alpha[profile] + level[cluster] + predicted(parts$kappa, covariates$between)
  }
  linear <- (if (is.matrix(parts$within)) .ftl_wide_draw(parts, profile) else
    outer(eta, parts$within)) + outer(common, parts$between)
  # Direct effects of covariates on the indicators, by profile.
  if (!is.null(covariates$direct)) {
    values <- raw(covariates$direct)
    invisible(lapply(unique(profile), function(one) {
      rows <- profile == one
      linear[rows, ] <<- linear[rows, , drop = FALSE] + tcrossprod(
        values[rows, , drop = FALSE], matrix(parts$direct[one, , ], d, ncol(values)))
    }))
  }
  if (identical(spec$family, "gaussian")) {
    values <- as.data.frame(nu + linear +
                              matrix(stats::rnorm(n * d), n, d) * sqrt(parts$theta[profile, ]))
  } else {
    values <- as.data.frame(lapply(seq_len(d), function(item) {
      if (spec$kind[[item]] == "count") {
        return(stats::rpois(n, exp(nu[, item] + linear[, item])))
      }
      if (spec$kind[[item]] == "binary") {
        return(as.integer(stats::runif(n) < stats::plogis(linear[, item] - nu[, item])))
      }
      drawn <- integer(n)
      invisible(lapply(split(seq_len(n), list(profile, group[cluster]), drop = TRUE),
                       function(rows) {
        thresholds <- .ftl_thresholds(spec, parts, profile[[rows[[1L]]]],
                                      group[[cluster[[rows[[1L]]]]]], item)
        drawn[rows] <<- .latents_draw_rows(exp(.ftl_categories(
          linear[rows, item], thresholds, spec$cumulative)$log))
      }))
      labels <- object$levels[[item]]
      numbers <- utils::type.convert(labels, as.is = TRUE)
      if (is.numeric(numbers)) numbers[drawn] else
        factor(labels[drawn], levels = labels, ordered = TRUE)
    }))
  }
  list(data = stats::setNames(values, spec$vars), class = profile,
       group_class = if (!by_factor) group[cluster])
}

#' Simulate from a two-level factor mixture
#'
#' The fit holds its indicators and clusters, not the caller's other
#' columns, so a data set is the cluster of every fitted person, the model's
#' covariates and the drawn indicators.
#' @param object A `latents_fmm_two_level` fit.
#' @param nsim,seed Number of draws and `NULL` or a seed.
#' @param ... Unused.
#' @return A data frame, the data sets stacked: `sim`, the cluster column,
#'   every indicator drawn (a binary one as 0 and 1, 1 the higher of its two
#'   fitted values), `true_class` and, with classes of clusters,
#'   `true_group_class`.
#' @noRd
#' @export
simulate.latents_fmm_two_level <- function(object, nsim = 1, seed = NULL, ...) {
  frame <- stats::setNames(data.frame(object$cluster_values[object$data$cluster]),
                           object$cluster)
  invisible(lapply(names(object$data$covariates), function(name) {
    block <- object$data$covariates[[name]]
    values <- sweep(sweep(block$values, 2L, block$scale, "*"), 2L, block$centre, "+")
    if (name == "group") values <- values[object$data$cluster, , drop = FALSE]
    frame[object$spec$covariates[[name]]] <<- as.data.frame(values)
  }))
  .latents_simulate_frames(nsim, seed, frame, function() .ftl_draw(object))
}
