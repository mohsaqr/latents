# Binomial, beta-binomial and zero-truncated count indicators.
#
# Four more values of `count_model` for the indicators named in `count`
# (R/extra-indicators.R); each is conditionally independent of the other
# indicators given the profile and enters the E-step as one n x C block of
# log densities, as the Poisson and negative-binomial counts do.
#
#   binomial                     y successes of n trials, P(y) = dbinom(y, n, p),
#                                one probability p per profile; the trials come
#                                from `count_trials` (a constant or a column).
#   beta_binomial                the binomial with a beta-distributed
#                                probability of mean p and intra-class
#                                correlation rho (Skellam, 1948): shapes
#                                a = p (1 - rho) / rho, b = (1 - p)(1 - rho) / rho,
#                                variance n p (1 - p)(1 + (n - 1) rho).
#   truncated_poisson            a Poisson count observed only when positive:
#                                dpois(y, lambda) / (1 - exp(-lambda)), y >= 1.
#   truncated_negative_binomial  the NB2 count observed only when positive:
#                                dnbinom(y) / (1 - (1 + alpha mu)^(-1 / alpha)).
#
# They reuse the count indicators' parameter blocks: `count_means` holds p
# (binomial families) or the rate of the untruncated count (truncated
# families), `count_dispersion` holds rho or alpha. Both are estimated on the
# log scale by the Wald machinery, as the Poisson mean and the NB2 dispersion
# are, so the scores below are per unit of log mean and log dispersion.

#' The count models of this file
#' @noRd
.latents_count_family_models <- c("binomial", "beta_binomial", "truncated_poisson",
                                  "truncated_negative_binomial")

#' Is a count model one of this file's?
#' @param extra Prepared indicators.
#' @return One logical.
#' @noRd
.latents_count_family <- function(extra) {
  (extra$count_model %||% "poisson") %in% .latents_count_family_models
}

#' Count models of this file with a dispersion (rho or alpha)
#' @noRd
.latents_count_family_dispersed <- function(count_model) {
  count_model %in% c("beta_binomial", "truncated_negative_binomial")
}

#' Count models whose indicator is a number of successes of `count_trials`
#' @noRd
.latents_count_family_binomial <- function(count_model) {
  count_model %in% c("binomial", "beta_binomial")
}

#' Count models observed only when positive
#' @noRd
.latents_count_family_truncated <- function(count_model) {
  count_model %in% c("truncated_poisson", "truncated_negative_binomial")
}

#' How print() names a count model of this file
#' @noRd
.latents_count_family_label <- function(extra) {
  label <- c(binomial = "binomial", beta_binomial = "beta-binomial",
             truncated_poisson = "zero-truncated Poisson",
             truncated_negative_binomial = "zero-truncated negative binomial")[[
               extra$count_model]]
  if (!.latents_count_family_dispersed(extra$count_model)) return(label)
  sprintf("%s, %s dispersion", label, extra$count_dispersion %||% "varying")
}

#' Smallest and largest success probability and correlation
#'
#' The dispersion floor is that of the negative binomial
#' (`.latents_min_dispersion`), so a correlation estimated at it is reported
#' as a boundary by the same rule.
#' @noRd
.latents_count_family_bounds <- function(count_model) {
  binomial <- .latents_count_family_binomial(count_model)
  list(mean = if (binomial) c(1e-10, 1 - 1e-10) else c(1e-10, Inf),
       dispersion = if (binomial) c(1e-8, 1 - 1e-6) else c(1e-8, 1e6))
}

#' Check `count_trials` and the counts against the count model
#'
#' @param extra Prepared indicators (`.latents_prepare_extra()`), or `NULL`.
#' @param data The data frame of the fit.
#' @param count_model The matched count model.
#' @param count_trials `NULL`; one positive whole number; the name of a column
#'   of `data`; or one of either per count indicator, named by the indicators.
#' @param contributing `NULL`, or one logical per row (`FALSE` for a row of
#'   sampling weight zero, which is absent from the checks on the data).
#' @param unsupported Named logicals: options these count models do not take
#'   yet; a `TRUE` one is refused.
#' @return `extra`, with `count_trials` (an n x J matrix, binomial families)
#'   and `count_trials_argument` (the argument, for a refit). Raises
#'   `latents_bad_argument` for a malformed `count_trials`, `latents_bad_data`
#'   for counts the model cannot produce, `latents_unsupported_indicator` for
#'   an option not supported yet, and warns `latents_unused_argument` when
#'   `count_trials` is given to a model without trials.
#' @noRd
.latents_set_count_family <- function(extra, data, count_model, count_trials = NULL,
                                      contributing = NULL, unsupported = list()) {
  count <- colnames(extra$count)
  binomial <- .latents_count_family_binomial(count_model) && length(count) > 0L
  if (!binomial) {
    if (!is.null(count_trials)) {
      .latents_warn_unused_arguments(
        list(count_trials = count_trials), "This model",
        "`count_trials` applies to `count_model = \"binomial\"` and `\"beta_binomial\"`.")
    }
    if (length(count) == 0L || !count_model %in% .latents_count_family_models) {
      return(extra)
    }
  }
  .latents_refuse_count_family(count, count_model, unsupported)
  contributing <- contributing %||% rep(TRUE, nrow(data))
  carried <- extra$count[contributing, , drop = FALSE]
  if (.latents_count_family_truncated(count_model)) {
    # A missing count is unobserved, not a zero; it is judged nowhere.
    zero <- count[colSums(carried == 0, na.rm = TRUE) > 0]
    if (length(zero) > 0L) {
      stop(errorCondition(sprintf(paste(
        "Count indicator %s holds zeros, which a zero-truncated `count_model`",
        "cannot produce."), paste(sprintf("`%s`", zero), collapse = ", ")),
        class = "latents_bad_data", call = NULL))
    }
    return(extra)
  }
  bad_argument <- function(message) {
    stop(errorCondition(message, class = "latents_bad_argument", call = NULL))
  }
  if (is.null(count_trials)) {
    bad_argument(sprintf(paste(
      "`count_model = \"%s\"` needs `count_trials`: the number of trials, as one",
      "whole number or the name of a column of `data`."), count_model))
  }
  if (!(is.character(count_trials) || is.numeric(count_trials)) || anyNA(count_trials) ||
      !(length(count_trials) == 1L ||
        (length(count_trials) == length(count) && !is.null(names(count_trials)) &&
         setequal(names(count_trials), count)))) {
    bad_argument(paste(
      "`count_trials` must be one whole number or one column name, or one of",
      "either per count indicator, named by the indicators."))
  }
  if (is.character(count_trials) && !all(count_trials %in% names(data))) {
    bad_argument(sprintf("`count_trials` names no column of `data`: %s.", paste(
      sprintf("`%s`", setdiff(count_trials, names(data))), collapse = ", ")))
  }
  per_indicator <- if (length(count_trials) == 1L) {
    stats::setNames(rep(unname(count_trials), length(count)), count)
  } else count_trials[count]
  trials <- matrix(vapply(count, function(name) {
    value <- if (is.character(per_indicator)) data[[per_indicator[[name]]]] else
      rep(per_indicator[[name]], nrow(data))
    if (!is.numeric(value)) {
      bad_argument(sprintf("The `count_trials` column `%s` must be numeric.",
                           per_indicator[[name]]))
    }
    as.numeric(value)
  }, numeric(nrow(data))), nrow(data), length(count), dimnames = list(NULL, count))
  # The trials protect the arithmetic (a count above its trials has no
  # density), so they are judged on every row whose count is observed, rows
  # of weight zero included, as the whole-number check of the counts is.
  needed <- !is.na(extra$count)
  if (any(is.na(trials) & needed)) {
    stop(errorCondition(
      "`count_trials` is missing on a row whose count is observed.",
      class = "latents_bad_data", call = NULL))
  }
  judged <- trials[needed]
  if (any(!is.finite(judged)) || any(judged < 1) || any(judged != round(judged))) {
    stop(errorCondition("`count_trials` must hold positive whole numbers.",
                        class = "latents_bad_data", call = NULL))
  }
  if (any(extra$count[needed] > judged)) {
    stop(errorCondition(
      "A count indicator exceeds its number of trials (`count_trials`).",
      class = "latents_bad_data", call = NULL))
  }
  extra$count_trials <- trials
  extra$count_trials_argument <- count_trials
  extra
}

#' Refuse an option the count models of this file do not take yet
#' @param count The count indicators.
#' @param count_model The matched count model.
#' @param unsupported Named logicals; a `TRUE` one is refused.
#' @return `NULL`, invisibly; raises `latents_unsupported_indicator`.
#' @noRd
.latents_refuse_count_family <- function(count, count_model, unsupported) {
  if (length(count) == 0L || !count_model %in% .latents_count_family_models) {
    return(invisible(NULL))
  }
  refused <- names(unsupported)[vapply(unsupported, isTRUE, logical(1))]
  if (length(refused) > 0L) {
    stop(errorCondition(sprintf(
      "`count_model = \"%s\"` is not supported with %s yet.", count_model,
      paste(refused, collapse = ", ")),
      class = "latents_unsupported_indicator", call = NULL))
  }
  invisible(NULL)
}

#' Log densities of one count indicator under a count model of this file
#'
#' @param y Observed counts.
#' @param count_model One of `.latents_count_family_models`.
#' @param means One per profile: p (binomial families) or the rate of the
#'   untruncated count.
#' @param dispersion One per profile (rho or alpha), `NULL` without one.
#' @param trials The trials of each count (binomial families).
#' @return A `length(y)` x C matrix of log densities.
#' @references Skellam, J. G. (1948). A probability distribution derived from
#'   the binomial distribution by regarding the probability of success as
#'   variable between the sets of trials. Journal of the Royal Statistical
#'   Society B, 10(2), 257-261.
#'
#'   Grogger, J. T., & Carson, R. T. (1991). Models for truncated counts.
#'   Journal of Applied Econometrics, 6(3), 225-238.
#' @noRd
.latents_count_family_log_density <- function(y, count_model, means, dispersion = NULL,
                                              trials = NULL) {
  n_profiles <- length(means)
  shape <- function(value) matrix(value, length(y), n_profiles, byrow = TRUE)
  mu <- shape(means)
  count <- matrix(y, length(y), n_profiles)
  if (identical(count_model, "binomial")) {
    return(matrix(stats::dbinom(count, matrix(trials, length(y), n_profiles), mu,
                                log = TRUE), length(y), n_profiles))
  }
  if (identical(count_model, "beta_binomial")) {
    size <- matrix(trials, length(y), n_profiles)
    total <- (1 - shape(dispersion)) / shape(dispersion)
    first <- mu * total
    second <- (1 - mu) * total
    return(lchoose(size, count) + lbeta(count + first, size - count + second) -
             lbeta(first, second))
  }
  if (identical(count_model, "truncated_poisson")) {
    # log(1 - exp(-lambda)), stable for a small rate.
    return(matrix(stats::dpois(count, mu, log = TRUE), length(y), n_profiles) -
             log(-expm1(-mu)))
  }
  alpha <- shape(dispersion)
  .mixture_negative_binomial_log_density(y, mu, alpha) -
    log(-expm1(-log1p(alpha * mu) / alpha))
}

#' Per-row scores on the log mean and the log dispersion
#'
#' Binomial: d log f / d log p = (y - n p) / (1 - p). Beta-binomial, with
#' s = (1 - rho) / rho, A = psi(y + a) - psi(a) and B = psi(n - y + b) -
#' psi(b) less the common psi(n + s) - psi(s): d / d log p = p s (A - B),
#' d / d log rho = -(p A + (1 - p) B) / rho. Truncated Poisson:
#' y - lambda / (1 - exp(-lambda)). Truncated NB2: the NB2 scores plus
#' f0 / (1 - f0) times the derivative of log f0 = -log(1 + alpha mu) / alpha.
#'
#' @inheritParams .latents_count_family_log_density
#' @return A list of `log_mean` and `log_dispersion` (`NULL` without a
#'   dispersion), each `length(y)` x C.
#' @noRd
.latents_count_family_scores <- function(y, count_model, means, dispersion = NULL,
                                         trials = NULL) {
  n_profiles <- length(means)
  shape <- function(value) matrix(value, length(y), n_profiles, byrow = TRUE)
  mu <- shape(means)
  count <- matrix(y, length(y), n_profiles)
  if (identical(count_model, "binomial")) {
    size <- matrix(trials, length(y), n_profiles)
    return(list(log_mean = (count - size * mu) / (1 - mu), log_dispersion = NULL))
  }
  if (identical(count_model, "beta_binomial")) {
    size <- matrix(trials, length(y), n_profiles)
    rho <- shape(dispersion)
    total <- (1 - rho) / rho
    first <- mu * total
    second <- (1 - mu) * total
    common <- digamma(size + total) - digamma(total)
    by_first <- digamma(count + first) - digamma(first) - common
    by_second <- digamma(size - count + second) - digamma(second) - common
    return(list(log_mean = mu * total * (by_first - by_second),
                log_dispersion = -(mu * by_first + (1 - mu) * by_second) / rho))
  }
  if (identical(count_model, "truncated_poisson")) {
    return(list(log_mean = count - mu / (-expm1(-mu)), log_dispersion = NULL))
  }
  alpha <- shape(dispersion)
  untruncated <- .latents_negative_binomial_scores(y, means, dispersion)
  log_zero <- -log1p(alpha * mu) / alpha
  # f0 / (1 - f0)
  odds <- exp(log_zero) / (-expm1(log_zero))
  list(log_mean = untruncated$log_mean - odds * mu / (1 + alpha * mu),
       log_dispersion = untruncated$log_dispersion +
         odds * (-log_zero - mu / (1 + alpha * mu)))
}

#' Maximize one count indicator's expected log likelihood
#'
#' The binomial probability is the weighted successes over the weighted
#' trials. The other models have no closed form: the means and dispersions of
#' every profile are solved together by a bounded quasi-Newton search
#' (`stats::nlminb()`) with the analytic gradient, on the logit scale for a
#' probability or correlation and the log scale for a rate or NB2 dispersion,
#' from the current point. A search that ends below its start keeps the start,
#' so the M-step never lowers the objective; one that does not converge is
#' reported in the `solved` element.
#'
#' @param value The indicator's counts (`NA` where unobserved).
#' @param trials Its trials, or `NULL`.
#' @param posteriors n x C posterior weights.
#' @param count_model One of `.latents_count_family_models`.
#' @param means,dispersion The current point, one per profile (`dispersion`
#'   `NULL` without one).
#' @param shared Whether one dispersion is shared by every profile.
#' @return A list with `means`, `dispersion` and `solved` (one logical).
#' @noRd
.latents_count_family_maximize <- function(value, trials, posteriors, count_model,
                                           means, dispersion = NULL, shared = FALSE) {
  observed <- !is.na(value)
  y <- value[observed]
  size <- if (is.null(trials)) NULL else trials[observed]
  weight <- posteriors[observed, , drop = FALSE]
  n_profiles <- ncol(posteriors)
  bounds <- .latents_count_family_bounds(count_model)
  clamp <- function(point, range) pmin(pmax(point, range[[1L]]), range[[2L]])
  if (identical(count_model, "binomial")) {
    probability <- colSums(weight * y) / pmax(colSums(weight * size), .Machine$double.xmin)
    return(list(means = clamp(probability, bounds$mean), dispersion = NULL, solved = TRUE))
  }
  dispersed <- .latents_count_family_dispersed(count_model)
  binomial <- .latents_count_family_binomial(count_model)
  # Working coordinates: logit for (0, 1) quantities, log otherwise.
  to_work <- if (binomial) stats::qlogis else log
  from_work <- if (binomial) stats::plogis else exp
  # d natural-log / d working coordinate: 1 - p on the logit scale, 1 on the log.
  chain <- function(natural) if (binomial) 1 - natural else rep(1, length(natural))
  mean_index <- seq_len(n_profiles)
  decode <- function(theta) {
    list(means = from_work(theta[mean_index]),
         dispersion = if (dispersed) rep_len(from_work(theta[-mean_index]), n_profiles))
  }
  objective <- function(theta) {
    at <- decode(theta)
    -sum(weight * .latents_count_family_log_density(y, count_model, at$means,
                                                    at$dispersion, size))
  }
  gradient <- function(theta) {
    at <- decode(theta)
    parts <- .latents_count_family_scores(y, count_model, at$means, at$dispersion, size)
    by_mean <- colSums(weight * parts$log_mean) * chain(at$means)
    if (!dispersed) return(-by_mean)
    by_dispersion <- colSums(weight * parts$log_dispersion) * chain(at$dispersion)
    -c(by_mean, if (shared) sum(by_dispersion) else by_dispersion)
  }
  start_dispersion <- if (dispersed) {
    clamp(if (shared) mean(dispersion) else dispersion, bounds$dispersion)
  }
  start <- to_work(c(clamp(means, bounds$mean), start_dispersion))
  n_dispersion <- length(start_dispersion)
  lower <- to_work(c(rep(bounds$mean[[1L]], n_profiles),
                     rep(bounds$dispersion[[1L]], n_dispersion)))
  upper <- to_work(c(rep(bounds$mean[[2L]], n_profiles),
                     rep(bounds$dispersion[[2L]], n_dispersion)))
  fitted <- stats::nlminb(start, objective, gradient, lower = lower, upper = upper,
                          control = list(rel.tol = 1e-14, x.tol = 1e-12,
                                         iter.max = 200L, eval.max = 400L))
  improved <- is.finite(fitted$objective) && fitted$objective <= objective(start)
  at <- decode(if (improved) fitted$par else start)
  # nlminb reports "false convergence" when it cannot improve at the tight
  # tolerance; a point with a vanishing gradient has settled all the same.
  settled <- fitted$convergence == 0L ||
    max(abs(gradient(fitted$par))) <= 1e-6 * (1 + sum(weight))
  list(means = at$means, dispersion = at$dispersion, solved = improved && settled)
}

#' Starting dispersion of a count model of this file
#'
#' A moment value from the weighted spread of the counts within each profile:
#' for the beta-binomial the excess of the variance of y / n over the binomial
#' one, as a correlation; for the truncated negative binomial the NB2 moment
#' dispersion (`.latents_moment_dispersion()`). Held within (0.01, 0.5) and
#' (0.01, 5).
#' @noRd
.latents_count_family_start_dispersion <- function(value, trials, posteriors,
                                                   count_model, means) {
  if (identical(count_model, "truncated_negative_binomial")) {
    return(pmin(pmax(.latents_moment_dispersion(value, posteriors, means), 0.01), 5))
  }
  observed <- !is.na(value)
  weight <- posteriors[observed, , drop = FALSE]
  size <- trials[observed]
  share <- value[observed] / size
  total <- pmax(colSums(weight), .Machine$double.xmin)
  spread <- colSums(weight * (outer(share, means, "-"))^2) / total
  mean_size <- colSums(weight * size) / total
  binomial_spread <- means * (1 - means) * colSums(weight / size) / total
  excess <- (spread - binomial_spread) /
    pmax(means * (1 - means) * (1 - colSums(weight / size) / total),
         .Machine$double.xmin)
  correlation <- ifelse(mean_size > 1, excess, 0.1)
  pmin(pmax(correlation, 0.01), 0.5)
}

#' The M-step of every count indicator under a count model of this file
#'
#' @param extra Prepared indicators.
#' @param posteriors n x C posterior weights.
#' @param previous The current parameters (`count_means`, `count_dispersion`),
#'   or a start without them.
#' @param poisson_means The weighted mean counts (C x J), the start of a rate.
#' @return A list with `count_means` and `count_dispersion` (C x J, `NULL`
#'   without a dispersion) and `solved`, `FALSE` when an inner search did not
#'   settle; the caller passes it to EM's stopping rule as `attr(, "solved")`.
#' @noRd
.latents_count_family_maximize_all <- function(extra, posteriors, previous,
                                               poisson_means) {
  count_model <- extra$count_model
  n_profiles <- ncol(posteriors)
  dispersed <- .latents_count_family_dispersed(count_model)
  shared <- identical(extra$count_dispersion, "equal")
  solved <- lapply(seq_len(ncol(extra$count)), function(j) {
    value <- extra$count[, j]
    trials <- if (is.null(extra$count_trials)) NULL else extra$count_trials[, j]
    start_means <- previous$count_means[, j] %||%
      if (is.null(trials)) poisson_means[, j] else {
        observed <- !is.na(value)
        colSums(posteriors[observed, , drop = FALSE] * value[observed]) /
          pmax(colSums(posteriors[observed, , drop = FALSE] * trials[observed]),
               .Machine$double.xmin)
      }
    start_dispersion <- if (dispersed) previous$count_dispersion[, j] %||%
      .latents_count_family_start_dispersion(value, trials, posteriors, count_model,
                                             start_means)
    .latents_count_family_maximize(value, trials, posteriors, count_model,
                                   start_means, start_dispersion, shared)
  })
  block <- function(field) {
    matrix(vapply(solved, `[[`, numeric(n_profiles), field), n_profiles,
           dimnames = list(NULL, colnames(extra$count)))
  }
  list(count_means = block("means"),
       count_dispersion = if (dispersed) block("dispersion"),
       solved = all(vapply(solved, `[[`, logical(1), "solved")))
}

#' One count indicator's n x C block of log densities, zero where unobserved
#' @param extra Prepared indicators.
#' @param parameters The parameter blocks.
#' @param j The count indicator's position.
#' @return An n x C matrix.
#' @noRd
.latents_count_family_block <- function(extra, parameters, j) {
  value <- extra$count[, j]
  observed <- !is.na(value)
  means <- parameters$count_means[, j]
  contribution <- matrix(0, length(value), length(means))
  contribution[observed, ] <- .latents_count_family_log_density(
    value[observed], extra$count_model, means, parameters$count_dispersion[, j],
    if (is.null(extra$count_trials)) NULL else extra$count_trials[observed, j])
  contribution
}

#' One count indicator's posterior-weighted score columns
#'
#' @param extra Prepared indicators.
#' @param posteriors n x C posterior weights.
#' @param parameters The parameter blocks.
#' @param j The count indicator's position.
#' @return n rows by C log-mean columns, then C (or one shared) log-dispersion
#'   columns when the model has a dispersion; zero on unobserved rows.
#' @noRd
.latents_count_family_score_columns <- function(extra, posteriors, parameters, j) {
  value <- extra$count[, j]
  observed <- !is.na(value)
  n_profiles <- ncol(posteriors)
  parts <- .latents_count_family_scores(
    value[observed], extra$count_model, parameters$count_means[, j],
    parameters$count_dispersion[, j],
    if (is.null(extra$count_trials)) NULL else extra$count_trials[observed, j])
  spread <- function(part) {
    full <- matrix(0, length(value), n_profiles)
    full[observed, ] <- posteriors[observed, , drop = FALSE] * part
    full
  }
  mean_scores <- spread(parts$log_mean)
  if (is.null(parts$log_dispersion)) return(mean_scores)
  dispersion_scores <- spread(parts$log_dispersion)
  if (identical(extra$count_dispersion, "equal")) {
    dispersion_scores <- matrix(rowSums(dispersion_scores), length(value))
  }
  cbind(mean_scores, dispersion_scores)
}

#' Draw one count indicator from its profiles
#'
#' A zero-truncated count is drawn by inversion on the part of the
#' distribution above zero, so every draw is positive without a rejection
#' step.
#' @param extra Prepared indicators.
#' @param means,dispersion The value of each draw's profile.
#' @param trials The trials of each draw (binomial families).
#' @return A numeric vector of counts.
#' @noRd
.latents_count_family_draw <- function(extra, means, dispersion = NULL, trials = NULL) {
  n_draws <- length(means)
  count_model <- extra$count_model
  if (identical(count_model, "binomial")) {
    return(as.numeric(stats::rbinom(n_draws, trials, means)))
  }
  if (identical(count_model, "beta_binomial")) {
    total <- (1 - dispersion) / dispersion
    probability <- stats::rbeta(n_draws, means * total, (1 - means) * total)
    return(as.numeric(stats::rbinom(n_draws, trials, probability)))
  }
  if (identical(count_model, "truncated_poisson")) {
    zero <- stats::dpois(0, means)
    return(as.numeric(stats::qpois(zero + stats::runif(n_draws) * (1 - zero), means)))
  }
  zero <- stats::dnbinom(0, size = 1 / dispersion, mu = means)
  as.numeric(stats::qnbinom(zero + stats::runif(n_draws) * (1 - zero),
                            size = 1 / dispersion, mu = means))
}
