# Residuals of a Gaussian profile model's moments: within each class, the
# posterior-weighted sample means and covariances against the class's
# estimated ones (Mplus TECH7 and RESIDUAL for TYPE = MIXTURE), and over the
# whole sample, the observed means and covariances against those the mixture
# implies (McLachlan and Peel 2000, section 3.2).

#' Get the residuals of the class-implied means, variances and covariances
#'
#' @description
#' `get_moment_residuals()` compares the means, variances and covariances of
#' a profile model's continuous indicators with those the model implies:
#' within each profile, and over the whole sample. Large covariance
#' residuals within a profile point to local dependence the model leaves
#' out; large overall residuals, to a mixture that does not reproduce the
#' observed covariance matrix.
#'
#' @details
#' Within profile `k`, each unit is weighted by its posterior probability
#' (times its sampling weight): the observed moments are the weighted mean
#' `m_k` and the weighted covariance `sum w (y - m_k)(y - m_k)' / sum w`
#' (Mplus TECH7), and the estimated moments the profile's mean vector and
#' covariance matrix. Overall, the observed moments are the sample mean and
#' the maximum-likelihood covariance (divisor `n`), and the estimated ones
#' those of the mixture, `mu = sum pi_k mu_k` and
#' `Sigma = sum pi_k (Sigma_k + mu_k mu_k') - mu mu'`. `residual` is
#' observed minus estimated (Mplus RESIDUAL), and `scaled_residual` the
#' residual divided by the estimated standard deviation of a mean, or by
#' the product of the two estimated standard deviations of a variance or
#' covariance: a residual correlation.
#'
#' At a maximum of the likelihood the within-profile mean residuals of a
#' model whose means are free are zero, as are the variance residuals of a
#' model whose variances are free in every profile.
#'
#' @param x A fitted model with continuous indicators from [lpa()],
#'   [multilpa()], [fmm()] or a class model with continuous indicators,
#'   without a noise component, direct effects, centering, scaling or
#'   missing continuous values.
#' @return A data frame of class `latents_table`, one row per profile (then
#'   `"overall"`), moment and indicator pair: `profile` (`"profile_1"`, ...,
#'   `"overall"`), `moment` (`"mean"`, `"variance"`, `"covariance"`),
#'   `indicator_1`, `indicator_2` (`NA` for a mean), `observed`,
#'   `estimated`, `residual` and `scaled_residual`.
#'
#'   Errors: `latents_unsupported_fit_statistic` for a fit without
#'   continuous indicators or with a noise component, direct effects on
#'   them, centering, scaling or missing continuous values, and for a
#'   transition, additive or cross-level model; `latents_not_a_fit` for an
#'   object that is not a fit.
#' @references
#' McLachlan, G. J., & Peel, D. (2000). *Finite mixture models*. Wiley.
#'
#' Muthén, L. K., & Muthén, B. O. (1998-2017). *Mplus user's guide* (8th
#' ed.), OUTPUT: RESIDUAL and TECH7. Muthén & Muthén.
#' @seealso [get_residuals()] for bivariate residuals of every indicator
#'   type.
#' @examples
#' fit <- lpa(student_esm, c("happy", "relaxed", "exhausted"),
#'            n_profiles = 2, n_starts = 2, seed = 1)
#' get_moment_residuals(fit)
#' @export
get_moment_residuals <- function(x) {
  verb <- "get_moment_residuals"
  if (!inherits(x, .latents_model_classes) && !inherits(x, "multilpa_known_class")) {
    stop(errorCondition(sprintf(
      "%s() takes a fitted profile model, but `x` is %s.", verb, .latents_describe(x)),
      class = c("latents_not_a_fit", "latents_bad_argument"), call = NULL))
  }
  refuse <- function(reason) {
    stop(errorCondition(sprintf("%s() is not available for this fit: %s", verb, reason),
                        class = "latents_unsupported_fit_statistic", call = NULL))
  }
  if (!inherits(x, c("multilpa", "multilpa_covariates")) ||
      inherits(x, c("multilpa_transitions", "multilpa_lta", "multilpa_additive",
                    "multilpa_cross_level"))) {
    refuse("it needs a profile model from lpa(), multilpa() or fmm().")
  }
  continuous <- .multilpa_continuous_names(x)
  if (length(continuous) == 0L) refuse("the fit has no continuous indicators.")
  if (isTRUE(x$noise)) refuse("a noise component has no mean or covariance.")
  if (!is.null(x$extra_data$direct)) {
    refuse("direct effects make each unit's implied mean its own.")
  }
  if (!identical(x$centering %||% "none", "none") ||
      !identical(x$scaling %||% "none", "none")) {
    refuse("the moments of centred or scaled indicators are not those of the data.")
  }
  y <- x$indicator_data[, continuous, drop = FALSE]
  if (anyNA(y)) {
    refuse(paste("the observed moments of incomplete data are not defined without",
                 "imputing them; the fit has missing continuous values."))
  }
  rows <- .multilpa_reported_rows(x)
  weights <- if (is.null(x$sampling_weights)) rep(1, nrow(y)) else
    unname(x$sampling_weights)[x$group_index]
  keep <- rows & weights > 0
  y <- y[keep, , drop = FALSE]
  weights <- weights[keep]
  posteriors <- x$subject_posteriors[keep, seq_len(x$n_profiles), drop = FALSE]
  n_profiles <- x$n_profiles
  covariance_of <- function(k) {
    if (!is.null(x$covariances)) return(x$covariances[, , k])
    diag(x$variances[k, ], nrow = length(continuous))
  }
  means <- x$means[, continuous, drop = FALSE]
  estimated <- lapply(seq_len(n_profiles), function(k) {
    list(mean = means[k, ], covariance = covariance_of(k))
  })
  observed <- lapply(seq_len(n_profiles), function(k) {
    w <- weights * posteriors[, k]
    .latents_weighted_moments(y, w)
  })
  shares <- drop(x$group_probabilities %*% x$profile_probabilities)
  mixture_mean <- drop(crossprod(shares, means))
  second <- Reduce(`+`, lapply(seq_len(n_profiles), function(k) {
    shares[k] * (estimated[[k]]$covariance + tcrossprod(estimated[[k]]$mean))
  }))
  estimated$overall <- list(mean = mixture_mean,
                            covariance = second - tcrossprod(mixture_mean))
  observed$overall <- .latents_weighted_moments(y, weights)
  labels <- c(sprintf("profile_%d", seq_len(n_profiles)), "overall")
  table <- do.call(rbind, Map(.latents_moment_rows, labels, observed, estimated,
                              MoreArgs = list(names = continuous)))
  row.names(table) <- NULL
  .latents_table(table, title = "Residuals of the means, variances and covariances")
}

#' Weighted mean vector and covariance matrix, divisor the summed weight
#' @param y A complete numeric matrix.
#' @param w Non-negative weights, one per row.
#' @return A list of `mean` and `covariance`.
#' @noRd
.latents_weighted_moments <- function(y, w) {
  stopifnot("weights must be non-negative with a positive sum" =
              all(w >= 0) && sum(w) > 0, "one weight per row" = length(w) == nrow(y))
  total <- sum(w)
  mean <- colSums(y * w) / total
  centred <- sweep(y, 2L, mean, "-")
  list(mean = mean, covariance = crossprod(centred * sqrt(w)) / total)
}

#' The rows of one profile's moment residuals
#' @param profile The profile label.
#' @param observed,estimated Lists of `mean` and `covariance`.
#' @param names The indicator names.
#' @return A data frame: the means, then the lower triangle of the
#'   covariance matrix by columns.
#' @noRd
.latents_moment_rows <- function(profile, observed, estimated, names) {
  sd <- sqrt(diag(estimated$covariance))
  pairs <- which(lower.tri(estimated$covariance, diag = TRUE), arr.ind = TRUE)
  pairs <- pairs[order(pairs[, "col"], pairs[, "row"]), , drop = FALSE]
  first <- pairs[, "col"]
  second <- pairs[, "row"]
  means <- data.frame(profile = profile, moment = "mean", indicator_1 = names,
                      indicator_2 = NA_character_, observed = unname(observed$mean),
                      estimated = unname(estimated$mean), stringsAsFactors = FALSE)
  means$residual <- means$observed - means$estimated
  means$scaled_residual <- means$residual / sd
  covariances <- data.frame(
    profile = profile, moment = ifelse(first == second, "variance", "covariance"),
    indicator_1 = names[first], indicator_2 = names[second],
    observed = observed$covariance[cbind(second, first)],
    estimated = estimated$covariance[cbind(second, first)], stringsAsFactors = FALSE)
  covariances$residual <- covariances$observed - covariances$estimated
  covariances$scaled_residual <- covariances$residual / (sd[first] * sd[second])
  rbind(means, covariances)
}
