# Observation-level (within-cluster) sampling weights in two-level mixtures
# and the scaling of the weights of both levels (Mplus WTSCALE and BWTSCALE).
#
# With w_j the weight of cluster j and w_ij the scaled weight of its row i,
# the pseudo log likelihood of the two-level mixture is
#
#   l = sum_j w_j log sum_b pi_b prod_i [ sum_k p_{k|b} f_k(y_ij) ]^{w_ij}
#
# (Asparouhov 2006; Rabe-Hesketh and Skrondal 2006). The within weights raise
# each row's density inside the cluster's product, so their scale matters,
# unlike the scale of the cluster weights: they are scaled within each cluster
# (Pfeffermann et al. 1998) before the fit.
#
# The within weights travel with the cluster weights, as the attribute
# `within` (one scaled weight per row) of the per-cluster vector the engine
# already carries, so every likelihood, score and sandwich of the two-level
# engine reads them through `.multilpa_expectation()`.

#' Scale observation-level weights within their clusters
#'
#' @param values Positive weights, one per row.
#' @param group_index Cluster of each row.
#' @param scale `"cluster"` (the weights of a cluster sum to its number of
#'   rows; Pfeffermann et al. 1998, method 2), `"ecluster"` (they sum to the
#'   cluster's effective sample size `(sum w)^2 / sum w^2`; method 1) or
#'   `"unscaled"`.
#' @return The scaled weights, one per row.
#' @noRd
.latents_scale_within_weights <- function(values, group_index,
                                          scale = c("cluster", "ecluster", "unscaled")) {
  scale <- match.arg(scale)
  stopifnot(
    "`values` must be positive and finite" =
      is.numeric(values) && all(is.finite(values)) && all(values > 0),
    "one cluster per row" = length(group_index) == length(values))
  if (identical(scale, "unscaled")) return(as.numeric(values))
  total <- as.vector(rowsum(values, group_index, reorder = TRUE))
  factor <- if (identical(scale, "cluster")) {
    as.vector(rowsum(rep(1, length(values)), group_index, reorder = TRUE)) / total
  } else {
    total / as.vector(rowsum(values^2, group_index, reorder = TRUE))
  }
  # rowsum(reorder = TRUE) orders the clusters by value; map each row to it.
  as.numeric(values * factor[match(group_index, sort(unique(group_index)))])
}

#' Read the level-weight options of a call
#'
#' @param weights,weights_within The column names as given (or `NULL`).
#' @param weight_scale,weight_scale_between The scaling options as given.
#' @param given Named logical: whether `scale` and `between` were supplied.
#' @param conflicts Named logical of the options the level weights do not
#'   work with; only read when a level-weight option is in use.
#' @return `NULL` when no level-weight option is in use, otherwise a list
#'   with `within` (the column), `scale` and `between` (the matched options).
#' @noRd
.latents_level_weight_options <- function(weights, weights_within, weight_scale,
                                          weight_scale_between, given, conflicts) {
  bad <- function(message) {
    stop(errorCondition(message, class = "latents_bad_argument", call = NULL))
  }
  if (is.null(weights_within) && !any(given)) return(NULL)
  scale <- tryCatch(match.arg(weight_scale, c("cluster", "ecluster", "unscaled")),
                    error = function(error) bad(
                      "`weight_scale` must be \"cluster\", \"ecluster\" or \"unscaled\"."))
  between <- tryCatch(
    match.arg(weight_scale_between, c("sample", "unscaled", "sample_size")),
    error = function(error) bad(paste(
      "`weight_scale_between` must be \"sample\", \"unscaled\" or",
      "\"sample_size\".")))
  if (is.null(weights_within) && given[["scale"]]) {
    bad("`weight_scale` scales the observation-level weights: it needs `weights_within`.")
  }
  if (is.null(weights_within) && is.null(weights)) {
    bad("`weight_scale_between` scales the cluster weights: it needs `weights` or `weights_within`.")
  }
  if (!is.null(weights_within) &&
      (!is.character(weights_within) || length(weights_within) != 1L ||
       is.na(weights_within))) {
    stop(errorCondition(
      "`weights_within` must name one column of `data` holding a weight per row.",
      class = "latents_bad_weights", call = NULL))
  }
  if (any(conflicts)) {
    stop(errorCondition(sprintf(paste(
      "Observation-level weights and the scaling of the level weights",
      "(`weights_within`, `weight_scale`, `weight_scale_between`) belong to the",
      "two-level profile model (`id` and two or more group classes) and are",
      "not supported with %s."), names(conflicts)[conflicts][[1L]]),
      class = "latents_unsupported_weights", call = NULL))
  }
  list(within = weights_within, scale = scale, between = between)
}

#' Combine the cluster weights with the observation-level weights
#'
#' @param sampling_weights The scaled cluster weights of the fit, or `NULL`.
#' @param options The result of `.latents_level_weight_options()`, or `NULL`.
#' @param data The data frame of the fit.
#' @param weights The cluster-weight column, or `NULL`.
#' @param group_index Cluster of each row, `1..n_groups`.
#' @param n_groups Number of clusters.
#' @return `sampling_weights` unchanged without `options`; otherwise the
#'   cluster weights (one per cluster; as given under
#'   `weight_scale_between = "unscaled"`, ones without `weights`; under
#'   `"sample_size"` scaled by `.latents_scale_to_sample_size()`), with the
#'   attributes `within` (the scaled weight of every row, when
#'   `weights_within` was given) and `level_weights` (the options).
#' @noRd
.latents_apply_level_weights <- function(sampling_weights, options, data, weights,
                                         group_index, n_groups) {
  if (is.null(options)) return(sampling_weights)
  refuse <- function(message) {
    stop(errorCondition(message, class = "latents_bad_weights", call = NULL))
  }
  between <- if (is.null(weights)) rep(1, n_groups) else
    if (identical(options$between, "unscaled")) {
      # Validated by `.latents_sampling_weights()`: constant within a cluster.
      as.vector(tapply(data[[weights]], group_index, min))
    } else as.vector(sampling_weights)
  stopifnot("one weight per cluster" = length(between) == n_groups)
  if (is.null(options$within)) {
    between <- .latents_scale_to_sample_size(between, rep(1, length(group_index)),
                                             group_index, data, weights, options)
    return(structure(between, level_weights = options))
  }
  if (!options$within %in% names(data)) {
    refuse("`weights_within` must name one column of `data` holding a weight per row.")
  }
  values <- data[[options$within]]
  if (!is.numeric(values) || anyNA(values) || any(!is.finite(values)) ||
      any(values < 0)) {
    refuse(sprintf(
      "Observation-level weights in `%s` must be finite, non-missing and non-negative.",
      options$within))
  }
  # A row of weight zero is absent from counts, criteria and starts under the
  # package's rule; the two-level starts and counts do not yet know rows that
  # are absent inside a present cluster, so such a row is refused, not kept.
  if (any(values <= 0)) {
    refuse(sprintf(paste(
      "Observation-level weights in `%s` must be positive: a row of weight",
      "zero is not supported yet; leave the row out."), options$within))
  }
  within <- .latents_scale_within_weights(values, group_index, options$scale)
  between <- .latents_scale_to_sample_size(between, within, group_index, data, weights,
                                           options)
  structure(between, within = within, level_weights = options)
}

#' Scale the cluster weights to the sample size (Mplus `BWTSCALE = SAMPLE`)
#'
#' Under `weight_scale_between = "sample_size"` the cluster weights are
#' multiplied by one constant, so that the products of each cluster's weight
#' and its rows' scaled weights sum to the number of rows:
#' `w_j * N / sum_j (w_j * sum_i w_ij)`. The estimates and their sandwich
#' errors do not depend on that constant; the pseudo log likelihood and what
#' is computed from it do.
#' @param between The cluster weights of the fit, one per cluster.
#' @param within The scaled observation-level weights, one per row (ones
#'   without `weights_within`).
#' @param group_index Cluster of each row, `1..n_groups`.
#' @param data,weights The data frame and the cluster-weight column (or
#'   `NULL`): the weights are read as given.
#' @param options The result of `.latents_level_weight_options()`.
#' @return `between` unchanged under any other scaling; otherwise the scaled
#'   cluster weights.
#' @noRd
.latents_scale_to_sample_size <- function(between, within, group_index, data, weights,
                                          options) {
  if (!identical(options$between, "sample_size")) return(between)
  stopifnot("one scaled weight per row" = length(within) == length(group_index))
  given <- if (is.null(weights)) rep(1, length(between)) else
    as.vector(tapply(data[[weights]], group_index, min))
  cluster_totals <- as.vector(rowsum(within, group_index, reorder = TRUE))
  # Rows of clusters of weight zero are outside the sample.
  n_rows <- sum(given[group_index] > 0)
  given * n_rows / sum(given * cluster_totals)
}

#' The weights of the reported (per-unit) expectation of a weighted fit
#'
#' A unit's classification is its own posterior, so the reported expectation
#' drops the cluster weights; the within weights stay, since they are part of
#' the cluster's likelihood and so of its posterior.
#' @param sampling_weights The fit's cluster weights, or `NULL`.
#' @return `NULL` without within weights, otherwise unit cluster weights
#'   carrying the within weights and the mark `report`, which keeps the
#'   posteriors unweighted.
#' @noRd
.latents_report_weights <- function(sampling_weights) {
  within <- attr(sampling_weights, "within", exact = TRUE)
  if (is.null(within)) return(NULL)
  structure(rep(1, length(sampling_weights)), within = within, report = TRUE)
}

#' Print the observation-level weight line of a fit
#' @param x A fit.
#' @return `NULL`, invisibly; prints one line for a fit with level-weight
#'   options, nothing otherwise.
#' @noRd
.latents_print_level_weights <- function(x) {
  options <- attr(x$sampling_weights, "level_weights", exact = TRUE)
  if (is.null(options)) return(invisible(NULL))
  cat(sprintf("Level weights: %scluster weights %s\n",
              if (is.null(options$within)) "" else sprintf(
                "observation weights `%s` (scale \"%s\"), ", options$within, options$scale),
              switch(options$between, sample = "scaled to the number of clusters",
                     sample_size = "scaled to the number of rows", "unscaled")))
  invisible(NULL)
}
