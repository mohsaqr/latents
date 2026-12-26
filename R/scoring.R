# Scoring equations: the classification rule of a fitted mixture as a table.
#
# The posterior probability of class k for a row with complete indicators is
# the softmax over classes of a score that is a polynomial in the row's
# values. For Gaussian indicators with class mean mu_k and covariance S_k
# (precision P_k = S_k^-1) and mixing probability pi_k,
#
#   log pi_k + log N(x; mu_k, S_k)
#     = [log pi_k - log|S_k| / 2 - mu_k' P_k mu_k / 2]      (intercept)
#       + (P_k mu_k)' x                                      (linear)
#       - x' P_k x / 2                                       (quadratic)
#       - p log(2 pi) / 2                                    (common, dropped)
#
# and a categorical indicator adds log P(x_j = c | k) for its observed
# category (Latent GOLD's "scoring equations": Vermunt and Magidson 2016,
# Technical guide for Latent GOLD 5.1, section on classification of new
# cases; McLachlan and Peel 2000, section 1.15.2 for the Gaussian rule).
# Membership covariates replace log pi_k by a multinomial logit, whose
# coefficients enter the score as they are.

#' Get the scoring equations of a fitted profile or class model
#'
#' @description
#' `get_scoring()` returns the classification rule of a fitted latent profile
#' or latent class model as a table of scoring equations. Researchers can use
#' this table to compute posterior class probabilities for new observations
#' outside R.
#'
#' @details
#' To score an observation for a given profile, add the terms that apply to
#' that profile:
#'
#' * The profile's `"intercept"`.
#' * For each continuous indicator, its `"linear"` coefficient multiplied by
#'   the indicator's value.
#' * For each `"quadratic"` row, its coefficient multiplied by the product of
#'   `indicator` and `indicator_2` (the square when both names match).
#' * For each categorical indicator, the `"category"` coefficient for the
#'   category observed on that row.
#' * For each membership covariate, its `"covariate"` coefficient multiplied by
#'   the covariate's value.
#'
#' Compute the posterior probability of a profile by taking the exponential of
#' its score and dividing by the sum of exponentials across all profiles. The
#' predicted profile is the one with the largest score. These probabilities
#' match `predict(x, newdata, type = "posterior")`.
#'
#' When the quadratic terms are all identical in every profile, they cancel in
#' that ratio and are omitted. As a result, a model with equal variances or one
#' equal covariance matrix yields a linear rule. A row with a missing
#' categorical indicator is scored exactly by omitting that indicator's term.
#' Missing continuous indicators have no closed scoring rule here, so use
#' `predict()` for those rows.
#'
#' @param x A fitted object from [lpa()], [lca()], [multilpa()], or
#'   [multilca()] for a single-level model. It takes continuous and categorical
#'   indicators, with or without covariates of class membership. A fit with group
#'   classes or repeated rows per group, a noise component, ordinal, count or
#'   censored indicators, direct effects, local dependence, known classes, a
#'   non-normal within-profile distribution, or centred or scaled indicators has
#'   no scoring equations here.
#' @return
#' A data frame with one row per profile and term. Its columns are `profile`,
#' `term` (`"intercept"`, `"linear"`, `"quadratic"`, `"category"`, or
#' `"covariate"`), `indicator` (the indicator or covariate name, or `NA` for
#' the intercept), `indicator_2` (the second indicator of a quadratic term,
#' otherwise `NA`), `category` (the category of a categorical indicator,
#' otherwise `NA`), and `coefficient`.
#' @references
#' McLachlan, G. J., & Peel, D. (2000). Finite mixture models. Wiley.
#'
#' Vermunt, J. K., & Magidson, J. (2016). Technical guide for Latent GOLD 5.1:
#' Basic, advanced, and syntax. Statistical Innovations.
#' @seealso
#' `predict()` for the same probabilities in R.
#' @examples
#' profiles <- lpa(faithful, c("eruptions", "waiting"), n_profiles = 2,
#'                 n_starts = 2, seed = 1)
#' get_scoring(profiles)
#' @export
get_scoring <- function(x) {
  .scoring_check(x)
  n_profiles <- x$n_profiles
  pieces <- c(list(.scoring_mixing(x)),
              if (.scoring_has_gaussian(x)) list(.scoring_gaussian(x)),
              list(.scoring_categorical(x)))
  table <- do.call(rbind, pieces)
  # One intercept per profile: the mixing and the Gaussian constants add.
  is_intercept <- table$term == "intercept"
  intercept <- data.frame(
    profile = seq_len(n_profiles), term = "intercept", indicator = NA_character_,
    indicator_2 = NA_character_, category = NA_character_,
    coefficient = as.vector(rowsum(table$coefficient[is_intercept],
                                   table$profile[is_intercept], reorder = TRUE)),
    stringsAsFactors = FALSE)
  table <- rbind(intercept, table[!is_intercept, , drop = FALSE])
  terms <- c("intercept", "linear", "quadratic", "category", "covariate")
  table <- table[order(table$profile, match(table$term, terms)), , drop = FALSE]
  rownames(table) <- NULL
  stopifnot("every scoring coefficient is a number" = !anyNA(table$coefficient))
  .latents_relabel(table, x)
}

#' Refuse a fit whose posterior is not the softmax of a closed polynomial
#' @param x The object handed to `get_scoring()`.
#' @return `NULL`, invisibly; raises a classed error.
#' @noRd
.scoring_check <- function(x) {
  if (!inherits(x, c("multilpa", "multilpa_covariates"))) {
    stop(errorCondition(sprintf(paste(
      "`get_scoring()` takes a profile or class fit from lpa(), lca(),",
      "multilpa() or multilca(); this object is of class %s."),
      paste(sprintf("\"%s\"", class(x)), collapse = ", ")),
      class = c("latents_not_a_fit", "latents_bad_argument"), call = NULL))
  }
  reasons <- c(
    "a two-level model" = !isTRUE(x$single_level) && !is.null(x$id) &&
      (x$n_group_classes > 1L || anyDuplicated(x$group_index) > 0L),
    "known classes" = inherits(x, "multilpa_known_class"),
    "a noise component" = isTRUE(x$noise),
    "ordinal, count or censored indicators" =
      length(c(x$ordinal, x$count, x$censored)) > 0L,
    "direct effects" = !is.null(x$direct_effects) ||
      !is.null(x$categorical_effects) || !is.null(x$location_effects),
    "local dependence" = !is.null(x$local_dependence),
    "centred or scaled indicators" =
      !identical(x$centering %||% "none", "none") ||
      !identical(x$scaling %||% "none", "none"))
  if (any(reasons)) {
    stop(errorCondition(sprintf(paste(
      "`get_scoring()` has no scoring equations for a fit with %s. Use",
      "predict(x, newdata, type = \"posterior\") to classify new rows."),
      paste(names(reasons)[reasons], collapse = ", ")),
      class = c("latents_unsupported_scoring", "latents_bad_argument"),
      call = NULL))
  }
  invisible(NULL)
}

#' Whether a fit has continuous indicators
#' @param x A profile or class fit.
#' @return `TRUE` or `FALSE`.
#' @noRd
.scoring_has_gaussian <- function(x) {
  !is.null(x$means) && ncol(x$means) > 0L
}

#' One block of scoring rows
#' @param profile,term,indicator,indicator_2,category,coefficient The columns.
#' @return A `data.frame` in the layout of `get_scoring()`.
#' @noRd
.scoring_rows <- function(profile, term, coefficient, indicator = NA_character_,
                          indicator_2 = NA_character_, category = NA_character_) {
  data.frame(profile = profile, term = term, indicator = indicator,
             indicator_2 = indicator_2, category = category,
             coefficient = coefficient, stringsAsFactors = FALSE)
}

#' The mixing part of the scores: log shares, or the membership logits
#' @param x A profile or class fit.
#' @return Scoring rows: an intercept per profile and, with membership
#'   covariates, a `"covariate"` row per profile and covariate (zero for the
#'   reference profile, the last).
#' @noRd
.scoring_mixing <- function(x) {
  profiles <- seq_len(x$n_profiles)
  if (!inherits(x, "multilpa_covariates")) {
    shares <- as.vector(matrix(x$profile_probabilities, ncol = x$n_profiles)[1L, ])
    return(.scoring_rows(profiles, "intercept", log(shares)))
  }
  # Terms by profiles, the reference profile's logit fixed at zero.
  logits <- cbind(x$profile_coefficients, 0)
  covariates <- x$profile_covariates
  rbind(
    .scoring_rows(profiles, "intercept", as.vector(logits[1L, ])),
    .scoring_rows(rep(profiles, each = length(covariates)), "covariate",
                  as.vector(logits[-1L, , drop = FALSE]),
                  indicator = rep(covariates, times = x$n_profiles)))
}

#' The Gaussian part of the scores
#' @param x A profile fit with continuous indicators.
#' @return Scoring rows: an intercept, the linear coefficients and (unless
#'   they are the same in every profile) the quadratic coefficients.
#' @noRd
.scoring_gaussian <- function(x) {
  indicators <- .multilpa_continuous_names(x)
  n_indicators <- length(indicators)
  profiles <- seq_len(x$n_profiles)
  pairs <- which(upper.tri(diag(n_indicators), diag = TRUE), arr.ind = TRUE)
  full <- !is.null(x$covariances)
  if (!full) pairs <- pairs[pairs[, 1L] == pairs[, 2L], , drop = FALSE]
  by_profile <- lapply(profiles, function(k) {
    covariance <- if (full) {
      matrix(x$covariances[, , k], n_indicators, n_indicators)
    } else diag(x$variances[k, ], n_indicators)
    cholesky <- chol(covariance)
    precision <- chol2inv(cholesky)
    mean <- x$means[k, ]
    slope <- drop(precision %*% mean)
    # x' P x / 2 = sum_j P_jj x_j^2 / 2 + sum_{j < l} P_jl x_j x_l.
    quadratic <- ifelse(pairs[, 1L] == pairs[, 2L], -0.5, -1) * precision[pairs]
    list(intercept = -sum(log(diag(cholesky))) - 0.5 * sum(mean * slope),
         linear = slope, quadratic = quadratic)
  })
  quadratic <- vapply(by_profile, `[[`, numeric(nrow(pairs)), "quadratic")
  quadratic <- matrix(quadratic, nrow(pairs), x$n_profiles)
  # A term that is the same in every profile cancels in the posterior.
  common <- all(quadratic == quadratic[, 1L])
  rbind(
    .scoring_rows(profiles, "intercept",
                  vapply(by_profile, `[[`, numeric(1), "intercept")),
    .scoring_rows(rep(profiles, each = n_indicators), "linear",
                  as.vector(vapply(by_profile, `[[`, numeric(n_indicators), "linear")),
                  indicator = rep(indicators, times = x$n_profiles)),
    if (!common) .scoring_rows(
      rep(profiles, each = nrow(pairs)), "quadratic", as.vector(quadratic),
      indicator = rep(indicators[pairs[, 1L]], times = x$n_profiles),
      indicator_2 = rep(indicators[pairs[, 2L]], times = x$n_profiles)))
}

#' The categorical part of the scores
#' @param x A profile or class fit.
#' @return Scoring rows, one per profile, categorical indicator and category:
#'   the log response probability. `NULL` without categorical indicators.
#' @noRd
.scoring_categorical <- function(x) {
  items <- x$categorical %||% character()
  if (length(items) == 0L) return(NULL)
  do.call(rbind, lapply(items, function(item) {
    # Profiles by categories.
    probability <- x$response_probabilities[[item]]
    levels <- x$categorical_levels[[item]]
    .scoring_rows(rep(seq_len(nrow(probability)), times = ncol(probability)),
                  "category", as.vector(log(probability)), indicator = item,
                  category = rep(as.character(levels), each = nrow(probability)))
  }))
}
