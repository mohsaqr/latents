# Separation effect sizes of a profile or class fit, for every pair of
# profiles: on the continuous indicators the standardised mean difference and
# the overlapping coefficient of each indicator, the Mahalanobis distance and
# the Bhattacharyya coefficient over all of them; on each categorical
# indicator the log odds ratio, odds ratio and risk difference (two
# categories) or the total variation distance (more). Each with a delta-method
# standard error and interval from the fit's natural-scale parameter
# covariance. Reached as `get_results(fit, "separation")`.

#' Where the Gaussian parameters sit in the natural coefficient vector
#'
#' The positions are found by the labels `.multilpa_coefficients_raw()` writes,
#' built here with the same grammar, so a fit whose location or spread is not
#' the plain mean and covariance of each profile (a family this table does not
#' cover) fails to match and is refused by the caller.
#'
#' @param object A fitted `multilpa` model.
#' @param labels The raw labels of its natural coefficients.
#' @return A list: `means`, a profile-by-indicator matrix of positions, and
#'   `covariances`, an indicator-by-indicator-by-profile array of positions
#'   (zero where the model fixes the covariance at zero).
#' @noRd
.separation_positions <- function(object, labels) {
  continuous <- .latents_parameter_component(.multilpa_continuous_names(object))
  n_profiles <- object$n_profiles
  dimension <- length(continuous)
  shared <- .multilpa_spread_shared(object)
  full <- identical(object$covariance_model, "full")
  means <- matrix(match(as.vector(outer(seq_len(n_profiles), continuous,
    function(profile, indicator) sprintf("mean[%s,%s]", profile, indicator))), labels),
    n_profiles, dimension)
  rows <- as.vector(row(diag(dimension)))
  columns <- as.vector(col(diag(dimension)))
  covariances <- vapply(seq_len(n_profiles), function(profile) {
    owner <- if (shared) "shared" else as.character(profile)
    wanted <- if (full) {
      # The lower triangle is stored: the larger index first.
      sprintf("covariance[%s,%s,%s]", owner, continuous[pmax(rows, columns)],
              continuous[pmin(rows, columns)])
    } else sprintf("variance[%s,%s]", owner, continuous[rows])
    at <- match(wanted, labels)
    if (!full) at[rows != columns] <- 0L
    at
  }, integer(dimension^2))
  list(means = means,
       covariances = array(covariances, c(dimension, dimension, n_profiles)))
}

#' The profile pairs of a fit, lower-numbered profile first
#' @param n_profiles The number of profiles.
#' @return A two-column integer matrix, `from` and `to`, one row per pair.
#' @noRd
.separation_pairs <- function(n_profiles) {
  pairs <- which(upper.tri(diag(n_profiles)), arr.ind = TRUE)
  pairs <- pairs[order(pairs[, 1L], pairs[, 2L]), , drop = FALSE]
  matrix(pairs, ncol = 2L, dimnames = list(NULL, c("from", "to")))
}

#' Standardised mean differences and Mahalanobis distances from the natural
#' coefficients
#'
#' For the pair `(a, b)`, `d_j = (mu_bj - mu_aj) / sqrt((v_aj + v_bj) / 2)` on
#' indicator `j`, and `D = sqrt(delta' S^-1 delta)` with `delta = mu_b - mu_a`
#' and `S = (Sigma_a + Sigma_b) / 2`. The two profiles weigh equally, so the
#' effect size does not move with the profile sizes.
#'
#' @param theta The natural coefficient vector.
#' @param positions The result of `.separation_positions()`.
#' @param pairs The result of `.separation_pairs()`.
#' @return A numeric vector: per pair, one difference per indicator, then the
#'   distance.
#' @noRd
.separation_values <- function(theta, positions, pairs) {
  dimension <- ncol(positions$means)
  means <- matrix(theta[positions$means], nrow(positions$means), dimension)
  at <- positions$covariances
  covariances <- array(0, dim(at))
  covariances[at > 0L] <- theta[at[at > 0L]]
  unlist(lapply(seq_len(nrow(pairs)), function(index) {
    from <- pairs[index, "from"]
    to <- pairs[index, "to"]
    difference <- means[to, ] - means[from, ]
    pooled <- (matrix(covariances[, , from], dimension, dimension) +
                 matrix(covariances[, , to], dimension, dimension)) / 2
    distance <- sqrt(sum(difference * qr.solve(pooled, difference)))
    c(difference / sqrt(diag(pooled)), distance)
  }), use.names = FALSE)
}

#' Where the response probabilities sit in the natural coefficient vector
#'
#' @param object A fitted `multilpa` model.
#' @param labels The raw labels of its natural coefficients.
#' @return A named list, one profiles-by-categories matrix of positions per
#'   categorical indicator that has effect sizes: an indicator joined to
#'   another by `local_dependence`, or with direct effects (its odds move with
#'   the covariates), has none and is left out.
#' @noRd
.separation_response_positions <- function(object, labels) {
  items <- object$categorical %||% character()
  if (length(items) == 0L || !is.null(object$local_dependence)) return(list())
  direct <- .latents_categorical_direct_columns(object$extra_data)
  items <- items[!(seq_along(items) %in% direct)]
  positions <- lapply(stats::setNames(items, items), function(item) {
    block <- object$response_probabilities[[item]]
    categories <- .latents_parameter_component(
      colnames(block) %||% as.character(seq_len(ncol(block))))
    matrix(match(as.vector(outer(seq_len(object$n_profiles), categories, function(profile, category) {
      sprintf("response[%s,%s,%s]", profile, .latents_parameter_component(item), category)
    })), labels), object$n_profiles, length(categories))
  })
  Filter(function(at) ncol(at) >= 2L && !anyNA(at), positions)
}

#' The overlapping coefficient of two normal densities
#'
#' The area under the smaller of the two densities (Weitzman, 1970; Inman and
#' Bradley, 1989). The densities cross where
#' `a x^2 + b x + c = 0`, `a = 1/v_1 - 1/v_2`,
#' `b = -2 (m_1/v_1 - m_2/v_2)`, `c = m_1^2/v_1 - m_2^2/v_2 + log(v_1/v_2)`:
#' twice when the variances differ, once when they are equal (then the
#' coefficient is `2 pnorm(-|m_2 - m_1| / (2 sd))`). One density is the
#' smaller throughout each of the regions the crossings cut, so the area is
#' the sum over the regions of the smaller of the two probabilities.
#'
#' @param mean_1,variance_1,mean_2,variance_2 The two normal distributions.
#' @return A single number in (0, 1].
#' @noRd
.separation_normal_overlap <- function(mean_1, variance_1, mean_2, variance_2) {
  a <- 1 / variance_1 - 1 / variance_2
  b <- -2 * (mean_1 / variance_1 - mean_2 / variance_2)
  c <- mean_1^2 / variance_1 - mean_2^2 / variance_2 + log(variance_1 / variance_2)
  if (a == 0 && b == 0) return(1)
  # The root form that loses no digits when `a` is small against `b`: one
  # crossing then runs off to infinity, where both tails vanish.
  q <- -(b + (if (b < 0) -1 else 1) * sqrt(max(b^2 - 4 * a * c, 0))) / 2
  crossings <- sort(c(if (a != 0) q / a, if (q != 0) c / q))
  cuts <- c(-Inf, crossings, Inf)
  region <- function(mean, variance) {
    low <- (cuts[-length(cuts)] - mean) / sqrt(variance)
    high <- (cuts[-1L] - mean) / sqrt(variance)
    # In the upper tail the probability is taken from above, which keeps the
    # digits of a small one.
    ifelse(low > 0, stats::pnorm(low, lower.tail = FALSE) - stats::pnorm(high, lower.tail = FALSE),
           stats::pnorm(high) - stats::pnorm(low))
  }
  sum(pmin(region(mean_1, variance_1), region(mean_2, variance_2)))
}

#' Overlap of the continuous indicators and effect sizes of the categorical
#' ones, from the natural coefficients
#'
#' For the pair `(a, b)`: the overlapping coefficient of the two normal
#' densities of each continuous indicator; the Bhattacharyya coefficient of the
#' two multivariate normal densities, `exp(-B)` with
#' `B = delta' S^-1 delta / 8 + log(|S| / sqrt(|Sigma_a| |Sigma_b|)) / 2`,
#' `S = (Sigma_a + Sigma_b) / 2`; for an indicator of two categories the log
#' odds ratio, the odds ratio and the risk difference of the second category,
#' `b` against `a`; for one of more categories the total variation distance,
#' half the sum of the absolute differences of the response probabilities.
#'
#' @param theta The natural coefficient vector.
#' @param positions The result of `.separation_positions()`, or `NULL`
#'   without a continuous indicator.
#' @param responses The result of `.separation_response_positions()`.
#' @param pairs The result of `.separation_pairs()`.
#' @return A numeric vector: per pair, one overlap per continuous indicator
#'   and the Bhattacharyya coefficient, then per categorical indicator three
#'   values (two categories) or one.
#' @noRd
.separation_added_values <- function(theta, positions, responses, pairs) {
  dimension <- if (is.null(positions)) 0L else ncol(positions$means)
  if (dimension > 0L) {
    means <- matrix(theta[positions$means], nrow(positions$means), dimension)
    at <- positions$covariances
    covariances <- array(0, dim(at))
    covariances[at > 0L] <- theta[at[at > 0L]]
  }
  log_determinant <- function(matrix) as.numeric(determinant(matrix, logarithm = TRUE)$modulus)
  unlist(lapply(seq_len(nrow(pairs)), function(index) {
    from <- pairs[index, "from"]
    to <- pairs[index, "to"]
    continuous <- if (dimension > 0L) {
      sigma_from <- matrix(covariances[, , from], dimension, dimension)
      sigma_to <- matrix(covariances[, , to], dimension, dimension)
      pooled <- (sigma_from + sigma_to) / 2
      difference <- means[to, ] - means[from, ]
      distance <- sum(difference * qr.solve(pooled, difference)) / 8 +
        (log_determinant(pooled) - (log_determinant(sigma_from) + log_determinant(sigma_to)) / 2) / 2
      c(vapply(seq_len(dimension), function(j) {
        .separation_normal_overlap(means[from, j], sigma_from[j, j], means[to, j], sigma_to[j, j])
      }, numeric(1)), exp(-distance))
    }
    categorical <- lapply(responses, function(item) {
      p_from <- theta[item[from, ]]
      p_to <- theta[item[to, ]]
      if (length(p_from) > 2L) return(sum(abs(p_to - p_from)) / 2)
      # The odds of the second category against the first.
      log_odds_ratio <- log(p_to[[2L]] / p_to[[1L]]) - log(p_from[[2L]] / p_from[[1L]])
      c(log_odds_ratio, exp(log_odds_ratio), p_to[[2L]] - p_from[[2L]])
    })
    c(continuous, unlist(categorical, use.names = FALSE))
  }), use.names = FALSE)
}

#' The rows of the overlap and categorical effect sizes, without their values
#'
#' @param continuous The continuous indicators.
#' @param responses The result of `.separation_response_positions()`.
#' @param pairs The result of `.separation_pairs()`.
#' @return A data frame in the order of `.separation_added_values()`: `from`,
#'   `to`, `indicator`, `measure` and `kind`, the scale the interval is formed
#'   on (`.multilpa_wald_bounds()`).
#' @noRd
.separation_added_rows <- function(continuous, responses, pairs) {
  binary <- vapply(responses, ncol, integer(1)) == 2L
  indicator <- c(continuous, if (length(continuous) > 0L) NA_character_,
                 rep(names(responses), times = ifelse(binary, 3L, 1L)))
  measure <- c(rep("overlap", length(continuous)), if (length(continuous) > 0L) "bhattacharyya",
               unlist(lapply(binary, function(two) {
                 if (two) c("log_odds_ratio", "odds_ratio", "risk_difference") else "total_variation"
               }), use.names = FALSE))
  kind <- c(overlap = "probability", bhattacharyya = "probability", log_odds_ratio = "real",
            odds_ratio = "positive", risk_difference = "real", total_variation = "probability")
  data.frame(from = rep(pairs[, "from"], each = length(measure)),
             to = rep(pairs[, "to"], each = length(measure)),
             indicator = rep(indicator, times = nrow(pairs)),
             measure = rep(measure, times = nrow(pairs)),
             kind = rep(unname(kind[measure]), times = nrow(pairs)),
             stringsAsFactors = FALSE)
}

#' The separation table of a profile or class fit
#'
#' @param x A fitted model with profile means and covariances, or response
#'   probabilities.
#' @param data `NULL` for the columns the fit carries, or the fitted data.
#' @param level The confidence level.
#' @param vcov_type `NULL` for [parameter_inference()]'s default, or one of
#'   its covariance estimators.
#' @return `from`, `to`, `indicator`, `measure`, `estimate`, `standard_error`,
#'   `conf_low`, `conf_high`; an effect size is of `to` against `from`. First,
#'   for a fit with continuous indicators, one row per pair of profiles and
#'   indicator (`measure = "smd"`) and one per pair for the distance
#'   (`"mahalanobis"`, `indicator` missing). Then, per pair: one row per
#'   continuous indicator (`"overlap"`), one for all of them
#'   (`"bhattacharyya"`, `indicator` missing), and per categorical indicator
#'   `"log_odds_ratio"`, `"odds_ratio"` and `"risk_difference"` (two
#'   categories) or `"total_variation"` (more). The interval of a difference
#'   or a log odds ratio is symmetric; that of a distance or an odds ratio is
#'   formed on the log scale, and that of an overlap, a Bhattacharyya
#'   coefficient or a total variation distance on the logit scale.
#' @noRd
.latents_separation_frame <- function(x, data = NULL, level = 0.95, vcov_type = NULL) {
  .latents_require(
    "`level` must be a single number in (0, 1)" =
      is.numeric(level) && length(level) == 1L && is.finite(level) &&
      level > 0 && level < 1)
  continuous <- .multilpa_continuous_names(x)
  # Only the plain profile fit: the other families lay their coefficients out
  # differently, and a location that is not the profile mean (a factor model,
  # a direct effect on an indicator) would make these the wrong quantities.
  plain <- inherits(x, "multilpa") &&
    !inherits(x, c("multilpa_covariates", "multilpa_transitions")) &&
    !.latents_is_factor_structure(x$covariance_structure) &&
    !.latents_is_clark_structure(x$covariance_structure) &&
    is.null(x$extra_data$direct) && is.null(x$extra_data$location_direct)
  raw <- if (plain) .multilpa_coefficients_raw(x, "natural")
  responses <- if (plain) .separation_response_positions(x, names(raw)) else list()
  if (length(continuous) == 0L && length(responses) == 0L &&
      (plain || length(x$categorical %||% character()) == 0L)) {
    stop(errorCondition(paste(
      "This fit has no continuous and no categorical indicator with effect",
      "sizes between its profiles: no standardised mean difference, distance,",
      "overlap, odds ratio or risk difference."),
      class = "latents_no_continuous", call = NULL))
  }
  gaussian <- length(continuous) > 0L
  positions <- if (plain && gaussian) .separation_positions(x, names(raw))
  diagonal <- if (plain && gaussian) apply(positions$covariances, 3L, diag)
  if (!plain || (gaussian && (anyNA(positions$means) || anyNA(positions$covariances) ||
                              any(diagonal == 0L)))) {
    stop(errorCondition(paste(
      "`what = \"separation\"` is available for a profile or class fit of",
      "`lpa()`, `lca()` or `multilpa()` whose profiles have their own means and",
      "a diagonal or full covariance, without direct effects; this fit is of",
      "another family."),
      class = "latents_unsupported_inference", call = NULL))
  }
  pairs <- .separation_pairs(x$n_profiles)
  n_pairs <- nrow(pairs)
  dimension <- length(continuous)
  first <- if (gaussian) dimension + 1L else 0L
  frame <- data.frame(
    from = rep(pairs[, "from"], each = first),
    to = rep(pairs[, "to"], each = first),
    indicator = rep(c(continuous, if (gaussian) NA_character_), times = n_pairs),
    measure = rep(c(rep("smd", dimension), if (gaussian) "mahalanobis"), times = n_pairs),
    stringsAsFactors = FALSE)
  added <- .separation_added_rows(continuous, responses, pairs)
  kind <- c(ifelse(frame$measure == "mahalanobis", "positive", "real"), added$kind)
  frame <- rbind(frame, added[c("from", "to", "indicator", "measure")])
  frame$estimate <- numeric(nrow(frame))
  frame$standard_error <- numeric(nrow(frame))
  frame$conf_low <- numeric(nrow(frame))
  frame$conf_high <- numeric(nrow(frame))
  # A single profile has no pair: the empty table, without an information matrix.
  if (n_pairs == 0L) return(frame)
  arguments <- c(list(x, data = data, level = level),
                 if (!is.null(vcov_type)) list(vcov_type = vcov_type))
  covariance <- attr(do.call(.latents_inference, arguments), "covariance")
  tidy <- .multilpa_parameter_names(.multilpa_tidy_labels(names(raw), x))
  # A coefficient the fit held fixed is in `coef()` and not in the covariance:
  # it does not move, so it has no column in the Jacobian.
  estimated <- match(rownames(covariance), tidy)
  stopifnot("the covariance must be named like the coefficients" = !anyNA(estimated))
  theta <- unname(raw)
  # The differences and distances, then the overlaps and categorical effect
  # sizes: two transformations, each with its own Jacobian.
  transforms <- c(
    if (gaussian) list(function(moved) .separation_values(moved, positions, pairs)),
    list(function(moved) .separation_added_values(moved, positions, responses, pairs)))
  parts <- lapply(transforms, function(values) {
    transform <- function(free) {
      moved <- theta
      moved[estimated] <- free
      values(moved)
    }
    jacobian <- .inference_numeric_jacobian(transform, theta[estimated],
                                            scale = sqrt(pmax(diag(covariance), 0)))
    list(estimate = values(theta), standard_error = .inference_delta_se(jacobian, covariance))
  })
  frame$estimate <- unlist(lapply(parts, `[[`, "estimate"), use.names = FALSE)
  frame$standard_error <- unlist(lapply(parts, `[[`, "standard_error"), use.names = FALSE)
  bounds <- .multilpa_wald_bounds(frame$estimate, frame$standard_error, kind,
                                  stats::qnorm((1 + level) / 2))
  frame$conf_low <- bounds$low
  frame$conf_high <- bounds$high
  rownames(frame) <- NULL
  frame
}
