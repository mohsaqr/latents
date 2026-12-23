# Starting values, start selection and class ordering for mixture_regression().

#' Restrict a specification to the units that carry positive sampling weight
#'
#' A unit of weight zero is absent (ML-1): the deterministic residual start,
#' the neutral variance, the random labels and the selection among starts must
#' see the same sample as the weighted likelihood, or padding the data with
#' zero-weight rows changes which maximum is reported. The random labels are
#' drawn for these units only, so the random stream does not depend on how many
#' zero-weight units there are. Fits without zero weights are returned
#' unchanged.
#'
#' @param spec A regression or growth specification.
#' @return The specification restricted to the rows of positive weight, and to
#'   the `id` groups that carry them.
#' @noRd
.mixture_carrying_spec <- function(spec) {
  if (is.null(spec$sampling_weights)) return(spec)
  rows <- spec$row_weights > 0
  if (all(rows)) return(spec)
  grouped <- !is.null(spec$group_index)
  # The units the weights belong to: the `id` groups, or else the rows.
  used <- if (grouped) spec$sampling_weights > 0 else rows
  stopifnot("a weighted fit has units of positive weight" = any(used),
            "one weight per unit" = length(used) == length(spec$sampling_weights))
  .mixture_unit_subset(spec, used)
}

#' Neutral parameters to seed the first M-step
#' @param spec The model specification.
#' @return A parameter list.
#' @noRd
.mixture_null_params <- function(spec) {
  n_classes <- spec$n_classes
  class_names <- paste0("class_", seq_len(n_classes))
  # A nominal class has a coefficient vector per category but the first.
  rows <- .mixture_coefficient_rows(spec, colnames(spec$x))
  common <- .mixture_coefficient_rows(spec, colnames(spec$z))
  params <- list(
    beta = matrix(0, length(rows), n_classes, dimnames = list(rows, class_names)),
    common = stats::setNames(numeric(length(common)), common),
    sigma2 = rep(if (.mixture_normal(spec$family))
      max(stats::var(spec$y), spec$min_variance) else if (.mixture_beta(spec$family))
        .mixture_beta_moment_precision(spec$y) else 1, n_classes))
  if (.mixture_zero_inflated(spec$family)) {
    # Half the observed zeros as structural: a start inside the bounds.
    params$inflation <- stats::setNames(
      rep(min(max(mean(spec$y == 0) / 2, 0.01), 0.9), n_classes), class_names)
    if (.mixture_inflation_regressed(spec)) {
      params$inflation_slopes <- stats::setNames(numeric(ncol(spec$inflation_x)),
                                                 colnames(spec$inflation_x))
    }
  }
  if (identical(spec$family, "ordinal")) {
    params$thresholds <- .ordinal_start_thresholds(spec)
  }
  if (identical(spec$nesting, "two-level")) {
    params$delta <- matrix(0, ncol(spec$v), spec$n_group_classes)
    params$class_logits <- matrix(0, spec$n_group_classes + ncol(spec$w),
                                  n_classes)
  } else {
    params$gamma <- matrix(0, ncol(spec$w), n_classes)
  }
  params
}

#' The precision of a beta sample by moments
#'
#' `mean (1 - mean) / variance - 1`, the precision at which a beta variable
#' of that mean has that variance; at least one, so a start is unimodal.
#' @param y Proportions.
#' @return One number.
#' @noRd
.mixture_beta_moment_precision <- function(y) {
  centre <- mean(y)
  max(centre * (1 - centre) / mean((y - centre)^2) - 1, 1)
}

#' Soften a hard partition into posterior-like weights
#' @param labels Integer labels.
#' @param n_categories Number of categories.
#' @return A matrix whose rows sum to one.
#' @noRd
.mixture_soften <- function(labels, n_categories) {
  weights <- matrix(0.2 / n_categories, length(labels), n_categories)
  weights[cbind(seq_along(labels), labels)] <-
    weights[cbind(seq_along(labels), labels)] + 0.8
  weights
}

#' Residuals of one pooled regression
#'
#' The model with a single class, fitted once; its residuals, on the scale of
#' the outcome, are what the classes have to explain. A nominal outcome has
#' a residual per category but the first (its indicator less its fitted
#' probability).
#'
#' @param spec The model specification.
#' @return One residual per row, or for a nominal outcome an `n x (C - 1)`
#'   matrix.
#' @noRd
.mixture_pooled_residuals <- function(spec) {
  pooled <- spec
  pooled$n_classes <- 1L
  pooled$nesting <- "observation"
  # The pooled regression of one class is a start heuristic: it is not
  # constrained by the classes' coefficient constraints.
  pooled$coefficient_constraints <- NULL
  pooled$training <- pooled$training_log_prior <- NULL
  params <- .mixture_null_params(pooled)
  params$sigma2 <- params$sigma2[1L]
  params <- .mixture_update_regression(pooled, params,
                                      matrix(1, spec$n, 1L))
  if (identical(spec$family, "nominal")) return(.nominal_pooled_residuals(pooled, params))
  spec$y - spec$trials *
    switch(spec$family,
           gaussian = ,
           censored_normal = drop(.mixture_linear_predictors(pooled, params)),
           binomial = .mixture_inverse_link(
             drop(.mixture_linear_predictors(pooled, params)), .mixture_link(spec)),
           beta = stats::plogis(drop(.mixture_linear_predictors(pooled, params))),
           poisson = ,
           zero_inflated_poisson = ,
           zero_inflated_negative_binomial = ,
           negative_binomial = exp(
             drop(.mixture_linear_predictors(pooled, params))),
           ordinal = drop(.mixture_class_means(pooled, params)))
}

#' Labels from the residuals of one pooled regression
#'
#' Classes that differ in intercept separate along the residuals of a pooled
#' fit, so cutting them into quantile bins is a deterministic start that
#' finds the common case directly.
#'
#' @param spec The model specification.
#' @return Integer labels per top-level unit.
#' @noRd
.mixture_residual_labels <- function(spec) {
  residual <- .mixture_pooled_residuals(spec)
  if (identical(spec$nesting, "group")) {
    residual <- rowsum(residual, spec$group_index, reorder = TRUE) /
      tabulate(spec$group_index)
  }
  # A nominal outcome's residuals are reduced to their first principal axis.
  residual <- if (identical(spec$family, "nominal")) {
    .nominal_principal_residual(as.matrix(residual))
  } else drop(residual)
  ranks <- rank(residual, ties.method = "first")
  as.integer(ceiling(ranks * spec$n_classes / length(ranks)))
}

#' The outcome on the scale of its linear predictor, for summaries
#'
#' Gaussian: the outcome less its offset; binomial: the empirical logit of
#' the proportion, `log((y + 0.5) / (trials - y + 0.5))` (its probit,
#' `qnorm((y + 0.5) / (trials + 1))`, under `link = "probit"`); Poisson and negative
#' binomial: `log(y + 0.5)` less the offset; beta: the logit of the outcome
#' less the offset; ordinal: the category's number.
#' The halves keep zero counts and proportions of zero or one finite.
#'
#' @param spec The model specification.
#' @return One value per row.
#' @noRd
.mixture_working_outcome <- function(spec) {
  switch(spec$family,
         gaussian = ,
         censored_normal = spec$y - spec$offset,
         binomial = if (.mixture_probit(spec)) {
           stats::qnorm((spec$y + 0.5) / (spec$trials + 1)) - spec$offset
         } else log((spec$y + 0.5) / (spec$trials - spec$y + 0.5)) - spec$offset,
         poisson = ,
         zero_inflated_poisson = ,
         zero_inflated_negative_binomial = ,
         negative_binomial = log(spec$y + 0.5) - spec$offset,
         beta = stats::qlogis(spec$y) - spec$offset,
         ordinal = spec$y - spec$offset)
}

#' What each unit's own data say about its class
#'
#' The features the informed starts cluster, one row per unit that a start
#' labels (a person under `class_level = "group"`, a row otherwise), and the
#' unit's membership covariates beside them. Under `class_level = "group"`
#' the outcome features are the person's own least-squares coefficients of
#' the outcome on its linear-predictor scale (`.mixture_working_outcome()`)
#' on an intercept and the class-specific predictors: the person's own level
#' and slopes. A person with no more rows than coefficients keeps the mean
#' and no slopes, and a coefficient a person's rows cannot estimate (a
#' predictor constant within the person) is zero. A row is a unit of one
#' observation, which has no slopes of its own; its feature is its residual
#' from the pooled regression (`.mixture_pooled_residuals()`). Classes differ
#' in exactly these things: their regressions, which move the outcome
#' features, and their shares, which move with the covariates. Every column
#' is standardized; a constant one is left out.
#'
#' The persons' coefficients are taken on the outcome itself, not on the
#' residuals of the pooled regression: when the covariates of the membership
#' model also enter the regression as shared (`common`) terms, the pooled
#' regression gives them the class differences they predict, and the
#' residuals lose exactly the separation the starts are for (on the lcga-x
#' case of equivalence/mplus-ug-ordinal/, 15 of 40 starts from residual
#' coefficients reached the maximum, 34 of 40 from the persons' own).
#'
#' @param spec The model specification.
#' @return A numeric matrix with one row per unit (possibly no columns).
#' @noRd
.mixture_informed_features <- function(spec) {
  grouped <- identical(spec$nesting, "group")
  outcome <- if (grouped && identical(spec$family, "nominal")) {
    # A person's share of each category but the first: an unordered outcome
    # has no scale to regress on.
    rowsum(.nominal_indicators(spec$y, spec$n_categories), spec$group_index,
           reorder = TRUE) / tabulate(spec$group_index, spec$n_groups)
  } else if (grouped) {
    working <- .mixture_working_outcome(spec)
    # With known classes the persons' own trajectories are read on the
    # uncrossed design (R/known-class-regression.R).
    own <- spec$known_seed_x %||% spec$x
    slopes <- own[, colnames(own) != "(Intercept)", drop = FALSE]
    design <- cbind(1, slopes)
    rows <- split(seq_len(spec$n), spec$group_index)
    stopifnot("every unit has rows" = length(rows) == spec$n_groups)
    t(vapply(rows, function(at) {
      if (length(at) <= ncol(design)) {
        return(c(mean(working[at]), numeric(ncol(slopes))))
      }
      fitted <- qr.coef(qr(design[at, , drop = FALSE]), working[at])
      ifelse(is.na(fitted), 0, fitted)
    }, numeric(ncol(design)))) |> matrix(length(rows), ncol(design))
  } else matrix(.mixture_pooled_residuals(spec), nrow = spec$n)
  covariates <- spec$w[, !colnames(spec$w) %in% c("(Intercept)", spec$known_columns),
                       drop = FALSE]
  features <- unname(cbind(outcome, covariates))
  stopifnot("one feature row per unit" = nrow(features) == nrow(outcome))
  spread <- apply(features, 2L, stats::sd)
  usable <- is.finite(spread) & spread > 0
  centred <- sweep(features[, usable, drop = FALSE], 2L,
                   colMeans(features[, usable, drop = FALSE]))
  sweep(centred, 2L, spread[usable], "/")
}

#' Labels of one informed start
#'
#' Lloyd's k-means of the standardized features (`.mixture_informed_features()`)
#' after adding independent normal noise of standard deviation
#' `.mixture_informed_noise` to every value, so that the informed starts are
#' different partitions around what the data suggest rather than one
#' partition repeated. Without features the labels are a random partition.
#'
#' @param features The standardized features.
#' @param n_classes Number of classes.
#' @return Integer labels per unit.
#' @noRd
.mixture_informed_labels <- function(features, n_classes) {
  units <- nrow(features)
  if (ncol(features) == 0L) return(sample(rep_len(seq_len(n_classes), units)))
  noisy <- features + matrix(stats::rnorm(length(features), sd = .mixture_informed_noise),
                             units)
  .multilpa_start_kmeans(noisy, n_classes)$cluster
}

#' The spread of the noise added to the features of an informed start
#' @noRd
.mixture_informed_noise <- 0.5

#' Number of informed starts that come with `n_starts` random ones
#' @param n_starts Number of random starts.
#' @return A single integer.
#' @noRd
.mixture_informed_count <- function(n_starts) as.integer(ceiling(n_starts / 2))

#' Evaluate code on its own random-number stream
#'
#' The stream's seed is drawn from the caller's stream, and the caller's
#' stream is then left exactly where it was: the draws made inside do not
#' move the draws made after. The informed starts draw this way, so the
#' random starts, and every later draw of a fit (such as the group labels of
#' a multilevel growth mixture's starts), are those of the search without
#' them.
#'
#' @param code The code to evaluate.
#' @return The value of `code`.
#' @noRd
.mixture_side_stream <- function(code) {
  had_seed <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  saved <- if (had_seed) get(".Random.seed", envir = globalenv())
  stream <- sample.int(.Machine$integer.max, 1L)
  if (had_seed) {
    assign(".Random.seed", saved, envir = globalenv())  # nolint: object_name_linter. R's name for the RNG state.
  } else {
    rm(".Random.seed", envir = globalenv())
  }
  .latents_local_seed(stream, after = FALSE)
  code
}

#' Pseudo E-step from labels, used to launch EM
#' @param spec The model specification.
#' @param labels Labels per top-level unit.
#' @param group_labels Group-class labels (two-level model only).
#' @return A list shaped like `.mixture_expectation()`'s result.
#' @noRd
.mixture_seed_expectation <- function(spec, labels, group_labels = NULL) {
  switch(spec$nesting,
    observation = list(tau = .mixture_soften(labels, spec$n_classes)),
    group = {
      group_tau <- .mixture_soften(labels, spec$n_classes)
      list(group_tau = group_tau,
           tau = group_tau[spec$group_index, , drop = FALSE])
    },
    "two-level" = {
      rho <- .mixture_soften(group_labels, spec$n_group_classes)
      tau <- .mixture_soften(labels, spec$n_classes)
      # Group classes start with different class mixes, or the second level
      # would begin at a symmetric point EM cannot leave.
      tau_by_group_class <- lapply(seq_len(spec$n_group_classes), function(h) {
        tilt <- matrix(1, spec$n, spec$n_classes)
        tilt[, 1L + (h - 1L) %% spec$n_classes] <- 2
        tilted <- tau * tilt
        rho[spec$group_index, h] * tilted / rowSums(tilted)
      })
      list(rho = rho, tau = Reduce(`+`, tau_by_group_class),
           tau_by_group_class = tau_by_group_class)
    })
}

#' Run EM from every start
#'
#' The search `"random"` is the residual start and `n_starts` random
#' partitions. The search `"informed"` adds `.mixture_informed_count(n_starts)`
#' partitions from the units' own data (`.mixture_informed_labels()`), drawn
#' on their own random-number stream after the others. Each set is screened
#' on its own (the better half of the residual and random starts, at least
#' two, and the better half of the informed ones, at least one, continue), so
#' the residual and random starts, their screening and their results are
#' exactly those of the search `"random"`; `.mixture_pick_start()` reports an
#' informed start only for a higher maximum.
#'
#' @param spec The model specification.
#' @param n_starts Number of random starts.
#' @param max_iter Maximum EM iterations.
#' @param tol Convergence tolerance.
#' @param search `"informed"` or `"random"`.
#' @return A list of EM results, the first from the residual start, each with
#'   its `kind` (`"residuals"`, `"random"` or `"informed"`).
#' @noRd
.mixture_run_starts <- function(spec, n_starts, max_iter, tol,
                                search = c("informed", "random")) {
  search <- match.arg(search)
  units <- if (identical(spec$nesting, "observation")) spec$n else spec$n_groups
  random_labels <- function() sample(rep_len(seq_len(spec$n_classes), units))
  random_group_labels <- function() {
    if (!identical(spec$nesting, "two-level")) return(NULL)
    sample(rep_len(seq_len(spec$n_group_classes), spec$n_groups))
  }
  row_labels <- function(labels) {
    if (identical(spec$nesting, "two-level") && length(labels) != spec$n) {
      labels[spec$group_index]
    } else labels
  }
  launches <- c(
    list(list(labels = .mixture_residual_labels(spec),
              group_labels = random_group_labels(), kind = "residuals")),
    lapply(seq_len(n_starts), function(start) {
      list(labels = random_labels(), group_labels = random_group_labels(),
           kind = "random")
    }))
  n_informed <- if (identical(search, "informed")) .mixture_informed_count(n_starts) else 0L
  if (n_informed > 0L) {
    features <- .mixture_informed_features(spec)
    launches <- c(launches, .mixture_side_stream(lapply(seq_len(n_informed), function(start) {
      list(labels = .mixture_informed_labels(features, spec$n_classes),
           group_labels = random_group_labels(), kind = "informed")
    })))
  }
  kinds <- vapply(launches, `[[`, character(1), "kind")
  # Two stages, as Mplus's STARTS = a b: every start is run for a short
  # screening phase, and only the more promising half is carried on to
  # convergence. A start stalled near a saddle point would otherwise spend
  # the whole iteration budget going nowhere.
  screening <- min(max_iter, 50L)
  screened <- lapply(launches, function(launch) {
    labels <- launch$labels
    if (identical(spec$nesting, "two-level")) labels <- row_labels(labels)
    seed <- .mixture_seed_expectation(spec, labels, launch$group_labels)
    params <- .mixture_maximization(spec, .mixture_null_params(spec), seed)
    result <- .mixture_em(spec, params, screening, tol)
    result$stage <- "screened"
    result$kind <- launch$kind
    result
  })
  log_likelihood <- vapply(screened, function(r) r$expectation$log_likelihood,
                           numeric(1))
  finalists <- .mixture_finalists(log_likelihood, kinds == "informed")
  lapply(seq_along(screened), function(start) {
    result <- screened[[start]]
    if (!start %in% finalists || result$converged || result$degenerate ||
        max_iter <= screening) {
      if (start %in% finalists || result$converged) result$stage <- "completed"
      return(result)
    }
    continued <- .mixture_em(spec, result$params, max_iter - screening, tol)
    continued$iterations <- continued$iterations + result$iterations
    continued$history <- c(result$history, continued$history[-1L])
    continued$stage <- "completed"
    continued$kind <- result$kind
    continued
  })
}

#' The screened starts that continue to convergence
#'
#' Within the original starts (residual and random), the better half, at
#' least two, as before the informed starts existed; within the informed
#' starts, the better half, at least one. Ranking each set on its own keeps
#' the original set's finalists unchanged by the informed ones.
#'
#' @param log_likelihood Screened log likelihoods, in start order.
#' @param informed Whether each start is an informed one.
#' @return The indices of the finalists.
#' @noRd
.mixture_finalists <- function(log_likelihood, informed) {
  stopifnot("one flag per start" = length(informed) == length(log_likelihood))
  best_half <- function(members, at_least) {
    if (length(members) == 0L) return(integer())
    kept <- max(at_least, ceiling(length(members) / 2))
    utils::head(members[order(-log_likelihood[members])], kept)
  }
  c(best_half(which(!informed), 2L), best_half(which(informed), 1L))
}

#' The start a fit reports, informed starts only for a new maximum
#'
#' The start `select_start` picks among all usable starts, unless it is an
#' informed one whose log likelihood is within `tolerance` (the replication
#' tolerance, within which two starts count as the same maximum) of the start
#' the rule picks among the residual, random and trajectory starts: then that
#' start is reported. A maximum the original starts also reached is therefore
#' reported exactly as the search `"random"` reports it, not at an informed
#' start's slightly different stopping point; an informed start is reported
#' only where it reaches a higher maximum.
#'
#' @param log_likelihood,converged One value per start.
#' @param candidates Indices of the usable starts.
#' @param informed Whether each start is an informed one.
#' @param select_start,tie As in `.multilpa_select_start()`.
#' @param tolerance The replication tolerance.
#' @return The index of the reported start.
#' @noRd
.mixture_pick_start <- function(log_likelihood, converged, candidates, informed,
                                select_start, tie, tolerance) {
  stopifnot("one flag per start" = length(informed) == length(log_likelihood),
            "at least one usable start" = length(candidates) > 0L)
  pick <- function(among) {
    among[.multilpa_select_start(log_likelihood[among], converged[among], select_start,
                                 tie = tie)]
  }
  original <- candidates[!informed[candidates]]
  if (length(original) == 0L) return(pick(candidates))
  # The original starts' choice is made among them alone: the tie window of
  # the rule is anchored at the best value, which an informed start at the
  # same maximum could otherwise move.
  fallback <- pick(original)
  new <- candidates[informed[candidates]]
  if (length(new) == 0L) return(fallback)
  challenger <- pick(new)
  if (log_likelihood[[challenger]] - log_likelihood[[fallback]] > tolerance) {
    challenger
  } else fallback
}

#' Choose among starts, order the classes, and assemble the fit
#' @param spec The model specification.
#' @param results EM results from `.mixture_run_starts()`.
#' @param select_start Selection rule.
#' @param tie The start-selection tie, `tol` per outcome (see
#'   `.multilpa_select_start()`).
#' @return An object of class `latents_mixture_regression` without inference.
#' @noRd
.mixture_select <- function(spec, results, select_start, tie = NULL) {
  log_likelihood <- vapply(results, function(r) r$expectation$log_likelihood,
                           numeric(1))
  converged <- vapply(results, `[[`, logical(1), "converged")
  degenerate <- vapply(results, `[[`, logical(1), "degenerate")
  usable <- is.finite(log_likelihood) & !degenerate
  if (!any(usable)) {
    stop(errorCondition(sprintf(paste(
      "Every one of the %d starts degenerated: a class emptied or collapsed",
      "onto too few rows to estimate its regression. Fewer classes, more",
      "starts, or a larger `min_variance` may help."), length(results)),
      class = "latents_no_valid_start", call = NULL))
  }
  if (any(degenerate)) {
    warning(warningCondition(sprintf(paste(
      "%d of %d starts degenerated (an emptied class or a collapsed",
      "%s) and were set aside."), sum(degenerate), length(results),
      if (.mixture_beta(spec$family)) paste(
        "class: a beta precision at its ceiling, a class that fits its rows",
        "exactly, where the likelihood has no maximum") else "variance"),
      class = "latents_degenerate_start", call = NULL))
  }
  replication_tolerance <- .latents_replication_tolerance(.mixture_observed(spec))
  best <- .mixture_pick_start(log_likelihood, converged, which(usable),
                              vapply(results, `[[`, character(1), "kind") == "informed",
                              select_start, tie, replication_tolerance)
  chosen <- results[[best]]
  if (!chosen$converged) {
    warning(warningCondition(sprintf(paste(
      "The selected start did not converge in %d iterations; the estimates",
      "are not a maximum. Raise `max_iter` or use",
      "`select_start = \"converged\"`."), chosen$iterations),
      class = "latents_unconverged", call = NULL))
  }
  # A fit started from given estimates (a replicate's one start) keeps the
  # order of their classes.
  params <- if (isTRUE(chosen$from_estimates)) chosen$params else
    .mixture_order_classes(spec, chosen$params, chosen$expectation)
  # Reported posteriors are each unit's own; the likelihood is the weighted one.
  expectation <- .mixture_expectation(spec, params, weighted = FALSE)
  # Inflation intercepts are held at +-15; a row's logit well beyond that
  # hold (odds e^5 further) comes from a slope separating zeros from counts.
  inflation_separation <- .mixture_inflation_regressed(spec) &&
    any(abs(.mixture_inflation_logits(spec, params)) > 5 - .latents_min_inflation_logit)
  if (isTRUE(params$separation) || isTRUE(params$membership_separation) ||
      isTRUE(params$group_separation) || inflation_separation) {
    warning(warningCondition(paste(
      "A fitted logit, probit or log mean is extreme, or its likelihood has",
      "gone flat: a class may be separating on some predictor. Check its fitted probabilities and the reliability",
      "of its coefficients and standard errors."),
      class = "latents_separation", call = NULL))
  }
  if (.mixture_overdispersed(spec$family) &&
      any(params$sigma2 <= .latents_min_dispersion * (1 + 1e-6))) {
    warning(warningCondition(paste(
      "A negative-binomial dispersion is estimated at zero: that class's",
      "counts show no overdispersion, which is the Poisson limit. This is a",
      "boundary fit; its dispersion has no standard error, and",
      "`family = \"poisson\"` may suit those data."),
      class = "latents_boundary", call = NULL))
  }
  if (.mixture_zero_inflated(spec$family) &&
      any(abs(stats::qlogis(params$inflation)) >=
            -.latents_min_inflation_logit - 1e-6)) {
    warning(warningCondition(paste(
      "A zero-inflation probability is estimated at 0 or 1: at 0 that class",
      "has no more zeros than its counts' distribution gives. This is a boundary",
      "fit; that probability has no standard error."),
      class = "latents_boundary", call = NULL))
  }
  unsupported <- which(.mixture_inflation_unsupported(spec, params))
  if (length(unsupported) > 0L) {
    warning(warningCondition(sprintf(paste(
      "%s %s less than one positive count, so %s structural-zero probability",
      "and count part are not separately identified (only %s probability of",
      "a zero is). This is a boundary fit; those estimates have no standard",
      "error."), paste0("class_", unsupported, collapse = ", "),
      if (length(unsupported) == 1L) "holds" else "hold",
      if (length(unsupported) == 1L) "its" else "their",
      if (length(unsupported) == 1L) "its" else "each class's"),
      class = "latents_boundary", call = NULL))
  }
  if (identical(spec$family, "ordinal")) {
    # Shared thresholds have one set of gaps, the first class's column.
    shared <- .ordinal_shared(spec)
    gaps <- log(diff(params$thresholds[, if (shared) 1L else seq_len(spec$n_classes),
                                       drop = FALSE]))
    held <- which(gaps < .ordinal_min_log_gap, arr.ind = TRUE)
    if (length(held) > 0L) {
      held <- matrix(held, ncol = 2L)
      warning(warningCondition(sprintf(paste(
        "An ordinal threshold gap is estimated at zero (%s): %s no row the",
        "category between the two thresholds. This is a boundary fit; the gap",
        "and the thresholds above it have no standard error."),
        paste(sprintf("%s, category %s",
                      if (shared) "shared thresholds" else sprintf("class_%d", held[, 2L]),
                      spec$category_levels[held[, 1L] + 1L]), collapse = "; "),
        if (shared) "the classes give" else "that class gives"),
        class = "latents_boundary", call = NULL))
    }
  }
  best_value <- log_likelihood[best]
  completed <- vapply(results, function(r) identical(r$stage, "completed"),
                      logical(1))
  replicated <- sum(usable & completed &
                      abs(log_likelihood - best_value) <= replication_tolerance)
  starts <- data.frame(
    start = seq_along(results),
    kind = vapply(results, `[[`, character(1), "kind"),
    log_likelihood = log_likelihood, converged = converged,
    iterations = vapply(results, `[[`, integer(1), "iterations"),
    stage = vapply(results, `[[`, character(1), "stage"),
    degenerate = degenerate, selected = seq_along(results) == best)
  structure(list(
    spec = spec, params = params, expectation = expectation,
    log_likelihood = .mixture_expectation(spec, params)$log_likelihood,
    n_parameters = .mixture_count_parameters(spec),
    converged = chosen$converged, iterations = chosen$iterations,
    history = chosen$history, starts = starts,
    n_best_replicated = replicated, replication_tolerance = replication_tolerance),
    class = "latents_mixture_regression")
}

#' Number of free parameters
#' @param spec The model specification.
#' @return A single integer.
#' @noRd
.mixture_count_parameters <- function(spec) {
  k <- spec$n_classes
  regression <- (ncol(spec$x) * k + ncol(spec$z)) * .mixture_n_equations(spec)
  dispersion <- if (.mixture_normal(spec$family) ||
                    .mixture_overdispersed(spec$family) ||
                    .mixture_beta(spec$family)) {
    if (identical(spec$variance, "equal")) 1L else k
  } else if (identical(spec$family, "ordinal")) {
    .ordinal_n_coordinates(spec)
  } else 0L
  if (.mixture_zero_inflated(spec$family)) {
    dispersion <- dispersion + (if (identical(spec$inflation, "equal")) 1L else k) +
      if (.mixture_inflation_regressed(spec)) ncol(spec$inflation_x) else 0L
  }
  mixing <- if (identical(spec$nesting, "two-level")) {
    ncol(spec$v) * (spec$n_group_classes - 1L) +
      (spec$n_group_classes + ncol(spec$w)) * (k - 1L)
  } else ncol(spec$w) * (k - 1L)
  # Fixed and equal coefficients remove what they determine.
  held <- spec$coefficient_constraints$reduction %||% 0L
  as.integer(regression + dispersion + mixing - held)
}

#' Put classes in a deterministic order
#'
#' Classes are ordered by decreasing size, then by their first coefficient.
#' Group classes are ordered by decreasing probability of the (largest) first
#' class among their rows: group classes exist to differ in that composition,
#' whereas their sizes are often nearly equal, and ordering on a near-tie
#' would let the labels swap between otherwise identical fits. Label
#' switching would otherwise make the numbering depend on the start that won.
#'
#' @param spec The model specification.
#' @param params The parameter list.
#' @param expectation The E-step at `params`.
#' @return The reordered parameter list.
#' @noRd
.mixture_order_classes <- function(spec, params, expectation) {
  orders <- .mixture_class_orders(spec, params, expectation)
  # Constrained coefficients belong to the classes the caller numbered: the
  # canonical order is taken only when it moves no constraint.
  # So do the classes of training data (R/training-data.R).
  if (!.mixture_constraints_preserved(spec$coefficient_constraints, orders$class_order) ||
      !is.null(spec$training)) {
    orders$class_order <- seq_len(spec$n_classes)
  }
  .mixture_permute(spec, params, orders$class_order, orders$group_order)
}

#' The canonical order of the classes and group classes
#'
#' Classes by decreasing size, ties by their first coefficient; group classes
#' by how much of the largest class they hold, then by size.
#'
#' @param spec The structure.
#' @param params The parameter list (for `beta`).
#' @param expectation The structure's E-step.
#' @return A list of `class_order` and `group_order` (`NULL` for one level).
#' @noRd
.mixture_class_orders <- function(spec, params, expectation) {
  sizes <- colSums(expectation$tau)
  # An ordinal class may have no class-specific slope; its first threshold
  # breaks the tie instead.
  tie_break <- if (nrow(params$beta) > 0L) params$beta[1L, ] else params$thresholds[1L, ]
  class_order <- order(-round(sizes, 8), tie_break)
  group_order <- NULL
  if (identical(spec$nesting, "two-level")) {
    first_class <- class_order[1L]
    composition <- vapply(seq_len(spec$n_group_classes), function(h) {
      weight <- expectation$rho[spec$group_index, h]
      sum(expectation$tau_by_group_class[[h]][, first_class]) /
        max(sum(weight), .Machine$double.xmin)
    }, numeric(1))
    group_order <- order(-round(composition, 8),
                         -colSums(expectation$rho))
  }
  list(class_order = class_order, group_order = group_order)
}

#' Relabel classes and group classes
#'
#' Every logit block is re-expressed with the new first class (and first
#' group class) as its reference, which leaves the likelihood unchanged.
#'
#' @param spec The model specification.
#' @param params The parameter list.
#' @param class_order New order of the classes (old indices).
#' @param group_order New order of the group classes, or `NULL`.
#' @return The relabelled parameter list.
#' @noRd
.mixture_permute <- function(spec, params, class_order, group_order = NULL) {
  stopifnot(
    "`class_order` must be a permutation of the classes" =
      setequal(class_order, seq_len(spec$n_classes)) &&
      length(class_order) == spec$n_classes)
  params$beta <- params$beta[, class_order, drop = FALSE]
  colnames(params$beta) <- paste0("class_", seq_len(spec$n_classes))
  params$sigma2 <- params$sigma2[class_order]
  # The dispersions follow their classes, and so do their names.
  if (length(params$sigma2) == spec$n_classes) names(params$sigma2) <- colnames(params$beta)
  if (!is.null(params$inflation)) {
    params$inflation <- stats::setNames(params$inflation[class_order],
                                        colnames(params$beta))
  }
  if (!is.null(params$thresholds)) {
    params$thresholds <- params$thresholds[, class_order, drop = FALSE]
    colnames(params$thresholds) <- colnames(params$beta)
  }
  if (identical(spec$nesting, "two-level")) {
    group_order <- group_order %||% seq_len(spec$n_group_classes)
    params$delta <- .latents_rebase_logits(params$delta, group_order, "first")
    logits <- .latents_rebase_logits(params$class_logits, class_order, "first")
    intercepts <- seq_len(spec$n_group_classes)
    logits[intercepts, ] <- logits[intercepts[group_order], , drop = FALSE]
    params$class_logits <- logits
  } else {
    params$gamma <- .latents_rebase_logits(params$gamma, class_order, "first")
  }
  params
}
