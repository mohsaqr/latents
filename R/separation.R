# Separation effect sizes of a Gaussian profile fit: for every pair of
# profiles, the standardised mean difference on each indicator and the
# Mahalanobis distance over all of them, with delta-method standard errors and
# intervals from the fit's natural-scale parameter covariance. Reached as
# `get_results(fit, "separation")`.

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

#' The separation table of a Gaussian profile fit
#'
#' @param x A fitted model with profile means and covariances.
#' @param data `NULL` for the columns the fit carries, or the fitted data.
#' @param level The confidence level.
#' @param vcov_type `NULL` for [parameter_inference()]'s default, or one of
#'   its covariance estimators.
#' @return One row per pair of profiles and indicator (`measure = "smd"`),
#'   then one row per pair for the distance (`measure = "mahalanobis"`,
#'   `indicator` missing): `from`, `to`, `indicator`, `measure`, `estimate`,
#'   `standard_error`, `conf_low`, `conf_high`. The difference is `to` minus
#'   `from`. The interval of a difference is symmetric; that of a distance is
#'   formed on the log scale, so it stays positive.
#' @noRd
.latents_separation_frame <- function(x, data = NULL, level = 0.95, vcov_type = NULL) {
  .latents_require(
    "`level` must be a single number in (0, 1)" =
      is.numeric(level) && length(level) == 1L && is.finite(level) &&
      level > 0 && level < 1)
  continuous <- .multilpa_continuous_names(x)
  if (length(continuous) == 0L) {
    stop(errorCondition(paste(
      "This fit has no continuous indicator, so it has no standardised mean",
      "difference and no Mahalanobis distance between its profiles."),
      class = "latents_no_continuous", call = NULL))
  }
  # Only the plain profile fit: the other families lay their coefficients out
  # differently, and a location that is not the profile mean (a factor model,
  # a direct effect on an indicator) would make these the wrong quantities.
  plain <- inherits(x, "multilpa") &&
    !inherits(x, c("multilpa_covariates", "multilpa_transitions")) &&
    !.latents_is_factor_structure(x$covariance_structure) &&
    !.latents_is_clark_structure(x$covariance_structure) &&
    is.null(x$extra_data$direct) && is.null(x$extra_data$location_direct)
  raw <- if (plain) .multilpa_coefficients_raw(x, "natural")
  positions <- if (plain) .separation_positions(x, names(raw))
  diagonal <- if (plain) apply(positions$covariances, 3L, diag)
  if (!plain || anyNA(positions$means) || anyNA(positions$covariances) ||
      any(diagonal == 0L)) {
    stop(errorCondition(paste(
      "`what = \"separation\"` is available for a Gaussian profile fit of",
      "`lpa()` or `multilpa()` whose profiles have their own means and a",
      "diagonal or full covariance, without direct effects; this fit is of",
      "another family."),
      class = "latents_unsupported_inference", call = NULL))
  }
  pairs <- .separation_pairs(x$n_profiles)
  n_pairs <- nrow(pairs)
  dimension <- length(continuous)
  frame <- data.frame(
    from = rep(pairs[, "from"], each = dimension + 1L),
    to = rep(pairs[, "to"], each = dimension + 1L),
    indicator = rep(c(continuous, NA_character_), times = n_pairs),
    measure = rep(c(rep("smd", dimension), "mahalanobis"), times = n_pairs),
    estimate = numeric(n_pairs * (dimension + 1L)),
    standard_error = numeric(n_pairs * (dimension + 1L)),
    conf_low = numeric(n_pairs * (dimension + 1L)),
    conf_high = numeric(n_pairs * (dimension + 1L)),
    stringsAsFactors = FALSE)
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
  transform <- function(free) {
    moved <- theta
    moved[estimated] <- free
    .separation_values(moved, positions, pairs)
  }
  jacobian <- .inference_numeric_jacobian(transform, theta[estimated],
                                          scale = sqrt(pmax(diag(covariance), 0)))
  frame$estimate <- .separation_values(theta, positions, pairs)
  frame$standard_error <- .inference_delta_se(jacobian, covariance)
  bounds <- .multilpa_wald_bounds(
    frame$estimate, frame$standard_error,
    ifelse(frame$measure == "mahalanobis", "positive", "real"),
    stats::qnorm((1 + level) / 2))
  frame$conf_low <- bounds$low
  frame$conf_high <- bounds$high
  rownames(frame) <- NULL
  frame
}
