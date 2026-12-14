# How well each indicator alone separates the classes: the univariate
# entropy Mplus reports under OUTPUT: ENTROPY (Asparouhov and Muthen 2018).

#' Get how well each indicator on its own separates the classes
#'
#' @description
#' `get_indicator_entropy()` returns, for every indicator of a profile or
#' class model, the relative entropy of the classification that indicator
#' alone would give under the fitted model: the classes' estimated shares
#' combined with that indicator's class-specific distribution, every other
#' indicator left out. It is the univariate entropy of Mplus's OUTPUT:
#' ENTROPY. An indicator near zero barely separates the classes; one near
#' the model's own relative entropy ([get_entropy()]) carries most of the
#' separation by itself.
#'
#' @details
#' For indicator `j`, each unit's posterior is
#' `P(k | y_j) = pi_k f_jk(y_j) / sum_l pi_l f_jl(y_j)`, with `pi` the class
#' shares and `f_jk` the indicator's marginal distribution in class `k`
#' (for correlated continuous indicators, the marginal of the class's normal
#' distribution). The relative entropy is
#' `1 - sum_i sum_k -P log P / (n_j log K)` over the `n_j` units that
#' observed the indicator; with sampling weights each unit's entropy and
#' count are weighted.
#'
#' @param x A fitted profile or class model from [lpa()], [lca()],
#'   [multilpa()] or [multilca()] with one set of class shares (no group
#'   classes, membership covariates, noise component or direct effects on
#'   a categorical, ordinal or count indicator).
#' @return A data frame of class `latents_table`, one row per indicator
#'   (a joined `local_dependence` pair is one indicator):
#'   `indicator`, `n_classes`, `n_units` (units that observed it; their
#'   summed weights for a weighted fit), `entropy_sum` and
#'   `relative_entropy`.
#'
#'   Errors: `latents_unsupported_fit_statistic` for a fit with group
#'   classes, membership covariates, a noise component, a direct effect on a
#'   categorical, ordinal or count indicator, or a transition, additive or
#'   cross-level model; `latents_not_a_fit` for an object that
#'   is not a fit.
#' @references
#' Asparouhov, T., & Muthén, B. (2018). *Variable-specific entropy
#' contribution*. Mplus technical appendix. Muthén & Muthén.
#'
#' Ramaswamy, V., DeSarbo, W. S., Reibstein, D. J., & Robinson, W. T.
#' (1993). An empirical pooling approach for estimating marketing mix
#' elasticities with PIMS data. *Marketing Science*, 12(1), 103-124.
#' @seealso [get_entropy()] for the classification as a whole.
#' @examples
#' fit <- lpa(student_esm, c("happy", "relaxed", "exhausted"),
#'            n_profiles = 2, n_starts = 2, seed = 1)
#' get_indicator_entropy(fit)
#' @export
get_indicator_entropy <- function(x) {
  .latents_require_single_prior(x, "get_indicator_entropy")
  extra <- x$extra_data
  if (!is.null(extra$item_direct) || !is.null(extra$location_direct)) {
    stop(errorCondition(paste(
      "get_indicator_entropy() is not available for this fit: a direct effect",
      "on a categorical, ordinal or count indicator makes its class-specific",
      "distribution each unit's own."),
      class = "latents_unsupported_fit_statistic", call = NULL))
  }
  data <- .multilpa_fit_data(x)
  # A joined `local_dependence` pair is one indicator of the model; the
  # model's own frame holds it under its joint name.
  if (!all(x$vars %in% names(data))) {
    frame <- .multilpa_model_frame(x)
    joined <- setdiff(x$vars, names(data))
    data[joined] <- frame[joined]
  }
  local <- x
  # The prediction rows are prepared as for a fit with missing values, since
  # masking the other indicators makes every row incomplete.
  local$missing <- "fiml"
  parameters <- x[intersect(c("means", "variances", "covariances",
                              "profile_probabilities", "group_probabilities",
                              "response_probabilities", "ordinal_intercepts",
                              "ordinal_locations", "count_means", "count_dispersion",
                              "count_inflation", "censored_means", "censored_variances",
                              "direct_effects", "categorical_effects",
                              .latents_positive_blocks()), names(x))]
  shares <- drop(parameters$group_probabilities %*% parameters$profile_probabilities)
  parameters$profile_probabilities <- matrix(shares, nrow = 1L)
  parameters$group_probabilities <- 1
  # With one group class the rows are independent given the shares, so each
  # is its own unit; a person-centred or person-scaled fit keeps its groups,
  # which its indicators are centred within.
  within_person <- identical(x$centering, "person") || identical(x$scaling, "person")
  if (!is.null(x$id) && x$id %in% names(data) && !isTRUE(x$single_level) &&
      !within_person) {
    data[[x$id]] <- seq_len(nrow(data))
  }
  kept <- .multilpa_reported_rows(x)
  weights <- if (is.null(x$sampling_weights)) rep(1, nrow(data)) else
    unname(x$sampling_weights)[x$group_index]
  # A row of weight zero enters no entropy, and a category seen only on such
  # rows has no fitted probability: its discrete values are not predicted.
  excluded <- weights <= 0
  if (any(excluded)) {
    discrete <- intersect(c(x$categorical %||% character(), x$ordinal %||% character(),
                            x[["count"]] %||% character(),
                            names(x$categorical_levels %||% list())), names(data))
    data[discrete] <- lapply(data[discrete], function(column) {
      column[excluded] <- NA
      column
    })
  }
  rows <- lapply(x$vars, function(indicator) {
    masked <- data
    others <- setdiff(x$vars, indicator)
    masked[others] <- lapply(masked[others], function(column) {
      column[] <- NA
      column
    })
    prepared <- .multilpa_prediction_rows(local, masked)
    expectation <- .multilpa_expectation(prepared$x, seq_len(nrow(prepared$x)),
                                         parameters, prepared$codes,
                                         extra = prepared$extra)
    observed <- kept & !is.na(data[[indicator]]) & weights > 0
    posteriors <- expectation$subject_posteriors[observed, , drop = FALSE]
    entropy_sum <- .multilpa_entropy_sum(posteriors, weights[observed])
    n_units <- sum(weights[observed])
    data.frame(indicator = indicator, n_classes = x$n_profiles, n_units = n_units,
               entropy_sum = entropy_sum,
               relative_entropy = if (x$n_profiles > 1L)
                 1 - entropy_sum / (n_units * log(x$n_profiles)) else NA_real_,
               stringsAsFactors = FALSE)
  })
  .latents_table(do.call(rbind, rows), title = "Entropy of each indicator alone")
}

#' Refuse a fit whose rows do not share one set of class shares
#'
#' @param x The object.
#' @param verb The calling verb, for the message.
#' @return `NULL`, invisibly; raises `latents_not_a_fit` or
#'   `latents_unsupported_fit_statistic`.
#' @noRd
.latents_require_single_prior <- function(x, verb) {
  if (!inherits(x, .latents_model_classes) && !inherits(x, "multilpa_known_class")) {
    stop(errorCondition(sprintf(
      "%s() takes a fitted profile or class model, but `x` is %s.", verb,
      .latents_describe(x)),
      class = c("latents_not_a_fit", "latents_bad_argument"), call = NULL))
  }
  reason <- if (!inherits(x, "multilpa") ||
                inherits(x, c("multilpa_covariates", "multilpa_transitions",
                              "multilpa_lta", "multilpa_additive",
                              "multilpa_cross_level"))) {
    "it needs a profile or class model from lpa(), lca(), multilpa() or multilca() without membership covariates."
  } else if (x$n_group_classes > 1L) {
    "with group classes, the class shares differ between groups."
  } else if (isTRUE(x$noise)) {
    "a noise component has no indicator-wise distribution."
  }
  if (!is.null(reason)) {
    stop(errorCondition(sprintf("%s() is not available for this fit: %s", verb, reason),
                        class = "latents_unsupported_fit_statistic", call = NULL))
  }
  invisible(NULL)
}
