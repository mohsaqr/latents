# Posterior-mode estimation under Latent GOLD's Bayes constants.
#
# Vermunt, J. K., & Magidson, J. (2016). Technical guide for Latent GOLD 5.1:
# Basic, Advanced, and Syntax. Statistical Innovations. Section 7.3, "Prior
# distributions".
#
# Latent GOLD keeps its estimates off the boundary with conjugate priors whose
# weights, the Bayes constants, count pseudo-observations:
#
# * a Dirichlet prior on the class proportions, adding `latent / K` cases to
#   every class: log p = (latent / K) sum_k log pi_k;
# * a Dirichlet prior on each categorical indicator's response probabilities,
#   adding `categorical / K` cases to every class spread over the categories
#   in proportion to the indicator's marginal distribution `m`:
#   log p = sum_k sum_c (categorical / K) m_c log p_kc;
# * an inverse-Wishart-type prior on the error (co)variances, adding
#   `variances / K` cases to every class at one observed standard deviation
#   from its mean with zero covariances (D the diagonal matrix of the observed
#   variances): log p = -(variances / K) / 2 (log |S_k| + tr(D S_k^-1)), the
#   inverse-Wishart kernel without its -(d + 1) / 2 log |S_k| term, so that a
#   constant of zero gives maximum likelihood. Variances shared by the classes
#   carry the K classes' prior together, `variances` cases.
#
# The log posterior, log L + log p, is maximized; the means have no prior.
# Every M-step is closed form: the class proportions (n_k + a/K) / (N + a),
# the response probabilities (n_kc + (b/K) m_c) / (n_k + b/K), and the
# covariances (S_k + (c/K) D) / (n_k + c/K), or (sum_k S_k + c D) / (N + c)
# when shared.
#
# Two details were read off Latent GOLD 6.1's own fixed points
# (equivalence/latentgold-bayes-constants): D holds the observed variances
# with denominator n (the available cases of each indicator), and the
# categorical prior's `m` is the observed marginal raised to the power 1.01
# and renormalised. The second is not in the technical guide; the implied
# `m` is the same to ten digits whatever the constants and the fit, so it is
# a property of the data, and that power reproduces it to 1e-9.

#' Set Latent GOLD's Bayes constants, priors that keep class and response
#' probabilities and variances off their boundaries
#'
#' @description
#' `bayes_constants()` specifies the priors Latent GOLD calls *Bayes
#' constants*. Passed to the `prior` argument of [lca()], [lpa()] or
#' [multilpa()], it turns maximum likelihood into posterior-mode estimation
#' with the priors Latent GOLD 6.1 applies by default, so a fit can reproduce
#' Latent GOLD's default output. Each constant is a number of
#' pseudo-observations added to the data: a larger one pulls the estimates
#' further from the boundary, and a constant of zero removes its prior.
#'
#' * `latent`: a Dirichlet prior on the class proportions, `latent / K`
#'   cases added to each of the `K` classes.
#' * `categorical`: a Dirichlet prior on the response probabilities of each
#'   categorical indicator, `categorical / K` cases added to each class and
#'   spread over the categories by the indicator's observed distribution.
#' * `variances`: a prior on the error variances and covariances of the
#'   continuous indicators, `variances / K` cases added to each class at one
#'   observed standard deviation from the class mean, with zero covariances;
#'   variances shared by the classes take `variances` cases in all.
#'
#' @section Interpretation:
#' The estimates are posterior modes, not maximum-likelihood estimates. The
#' fit reports the log likelihood at those estimates (`log_likelihood`, on
#' which the information criteria are based, as in Latent GOLD), the log
#' prior and their sum, the log posterior, which is what was maximized and
#' what chooses among the starts. `print()` shows all three, and
#' `get_results(fit, "information_criteria")` has `log_prior` and
#' `log_posterior` columns. Wald standard errors and likelihood-ratio tests
#' are not available for such fits (`latents_unsupported_inference`,
#' `latents_unsupported_prior`); the bootstrap refits each resample with the
#' same constants. With every constant zero the fit is the maximum-likelihood
#' fit.
#'
#' @section Where the constants apply:
#' A single-level model (or one group class) of continuous and unordered
#' categorical indicators, with each class's own or shared variances and with
#' or without covariances (the structures `"VVI"`, `"EEI"`, `"VVV"` and
#' `"EEE"`), and with complete or missing (`missing = "fiml"`) indicators.
#' The other covariance structures, ordinal, count and censored indicators,
#' `local_dependence`, `direct_effects`, membership covariates, `fixed`,
#' `constraints`, `noise`, sampling `weights`, known classes, more than one
#' group class, and `centering` or `scaling` are refused with
#' `latents_unsupported_prior`, which also inherits from
#' `latents_bad_argument`.
#'
#' @details
#' The priors are those of Latent GOLD's technical guide (section 7.3), with
#' `K` the number of classes:
#' `log p = (latent / K) sum_k log pi_k + sum_j sum_k sum_c (categorical / K)
#' m_jc log p_jkc - (variances / K) / 2 sum_k (log |S_k| + tr(D S_k^-1))`,
#' where `m_j` is indicator `j`'s observed distribution and `D` the diagonal
#' matrix of the observed variances (denominator `n`, over the cases that
#' observe each indicator). Two details follow Latent GOLD 6.1's output rather
#' than the guide: `m_j` is the observed distribution raised to the power
#' 1.01 and renormalised, and a shared covariance carries the prior of every
#' class, `variances` cases rather than `variances / K`.
#' Latent GOLD's dialog applies constants of 1 by default; its syntax uses 0
#' for a constant that is not written. Its `poisson` constant (count
#' indicators) and its `perclass`, `percategory` and `uniform` options have
#' no counterpart here.
#'
#' @param latent Non-negative Bayes constant of the class proportions
#'   (default 1, Latent GOLD's).
#' @param categorical Non-negative Bayes constant of the response
#'   probabilities of categorical indicators (default 1).
#' @param variances Non-negative Bayes constant of the error variances and
#'   covariances of continuous indicators (default 1).
#' @return An object of class `latents_bayes_constants`: a list with
#'   `latent`, `categorical` and `variances`. Its `print()` method shows them
#'   and returns the object invisibly. It holds settings only; nothing is
#'   estimated until it is passed to a fitting function.
#' @section Conditions:
#'   `latents_bad_argument` for a constant that is not a single finite
#'   non-negative number.
#' @references
#' Vermunt, J. K., & Magidson, J. (2016). *Technical guide for Latent GOLD
#' 5.1: Basic, Advanced, and Syntax*. Statistical Innovations. Section 7.3.
#'
#' Galindo-Garre, F., Vermunt, J. K., & Bergsma, W. (2004). Bayesian
#' posterior estimation of logit parameters with small samples.
#' *Sociological Methods and Research*, 33, 88-117.
#' @seealso [prior_control()] for mclust's conjugate prior on Gaussian
#'   profiles.
#' @examples
#' bayes_constants()
#'
#' # Latent GOLD's default fit of a latent class model:
#' items <- data.frame(
#'   a = c(1, 1, 2, 2, 1, 2, 1, 1, 2, 2, 1, 1, 2, 1, 2, 2, 1, 1, 2, 2),
#'   b = c(1, 1, 2, 2, 1, 2, 1, 2, 2, 2, 1, 1, 2, 1, 1, 2, 1, 1, 2, 2),
#'   c = c(1, 2, 2, 2, 1, 2, 1, 1, 2, 1, 1, 1, 2, 1, 2, 2, 1, 2, 2, 2))
#' fit <- lca(items, c("a", "b", "c"), n_classes = 2,
#'            prior = bayes_constants(), n_starts = 2, seed = 1)
#' fit
#' get_results(fit, "information_criteria")
#' @export
bayes_constants <- function(latent = 1, categorical = 1, variances = 1) {
  check <- function(value, name) {
    if (!is.numeric(value) || length(value) != 1L || !is.finite(value) ||
        value < 0) {
      stop(errorCondition(sprintf(
        "`%s` must be a single finite non-negative number.", name),
        class = "latents_bad_argument", call = NULL))
    }
    as.numeric(value)
  }
  constants <- list(latent = check(latent, "latent"),
                    categorical = check(categorical, "categorical"),
                    variances = check(variances, "variances"))
  # A settings object, not a condition: its class is set apart from the
  # `class =` of the condition catalogue (test-review-1015-accessors.R).
  class(constants) <- "latents_bayes_constants"
  constants
}

#' @noRd
#' @export
print.latents_bayes_constants <- function(x, ...) {
  cat("Latent GOLD Bayes constants (posterior-mode estimation)\n")
  cat(sprintf("  latent:      %s\n  categorical: %s\n  variances:   %s\n",
              format(x$latent), format(x$categorical), format(x$variances)))
  invisible(x)
}

#' Does a fit or a prior carry Latent GOLD's Bayes constants?
#' @param prior `NULL`, a `latents_prior` or a `latents_bayes_constants`.
#' @return A single logical.
#' @noRd
.latents_is_bayes <- function(prior) inherits(prior, "latents_bayes_constants")

#' Refuse a model the Bayes constants are not defined for here
#'
#' @param conflicts A named logical vector: the option and whether the call
#'   used it.
#' @return `NULL`, invisibly; raises `latents_unsupported_prior` (which also
#'   inherits from `latents_bad_argument`) naming the first conflict.
#' @noRd
.latents_check_bayes_conflicts <- function(conflicts) {
  used <- names(conflicts)[conflicts]
  if (length(used) == 0L) return(invisible(NULL))
  stop(errorCondition(sprintf(paste(
    "`prior = bayes_constants()` is defined here for a single-level model of",
    "continuous and unordered categorical indicators; it cannot be combined",
    "with %s."), used[[1L]]),
    class = c("latents_unsupported_prior", "latents_bad_argument"), call = NULL))
}

#' The hyperparameters of the Bayes constants for one data set
#'
#' @param prior A `latents_bayes_constants`.
#' @param x The continuous indicators the EM sees (any translation; variances
#'   do not depend on it), possibly with missing values.
#' @param codes Categorical codes, or `NULL`.
#' @param n_categories Categories per categorical indicator.
#' @param n_profiles `K`.
#' @param structure The covariance structure code.
#' @return A list of class `latents_bayes_hyper`: the three constants, `K`,
#'   `shared` (whether the classes share their covariance), `full` (whether
#'   it has covariances), `observed_variances` (one per continuous indicator)
#'   and `marginals` (one probability vector per categorical indicator).
#' @noRd
.latents_bayes_hyper <- function(prior, x, codes, n_categories, n_profiles,
                                 structure) {
  stopifnot("`prior` must be bayes constants" = .latents_is_bayes(prior),
            "`x` must be a numeric matrix" = is.matrix(x) && is.numeric(x))
  observed_variances <- vapply(seq_len(ncol(x)), function(indicator) {
    value <- x[!is.na(x[, indicator]), indicator]
    mean((value - mean(value))^2)
  }, numeric(1))
  marginals <- if (is.null(codes)) list() else {
    lapply(seq_len(ncol(codes)), function(indicator) {
      code <- codes[!is.na(codes[, indicator]), indicator]
      share <- tabulate(code, n_categories[[indicator]]) / length(code)
      # Latent GOLD 6.1's marginal, read off its fixed points (see the head
      # of this file).
      powered <- share^1.01
      powered / sum(powered)
    })
  }
  hyper <- list(latent = prior$latent, categorical = prior$categorical,
                variances = prior$variances, n_profiles = as.integer(n_profiles),
                shared = structure %in% c("EEI", "EEE"),
                full = structure %in% c("VVV", "EEE"),
                observed_variances = observed_variances, marginals = marginals)
  class(hyper) <- "latents_bayes_hyper"
  hyper
}

#' The posterior-mode class proportions
#' @param counts Group-classes-by-profiles expected counts.
#' @param hyper From `.latents_bayes_hyper()`.
#' @return The proportions, rows summing to one.
#' @noRd
.latents_bayes_proportions <- function(counts, hyper) {
  pseudo <- hyper$latent / hyper$n_profiles
  (counts + pseudo) / (rowSums(counts) + hyper$latent)
}

#' The pseudo-counts the categorical prior adds to every class
#' @param hyper From `.latents_bayes_hyper()`.
#' @return One vector per categorical indicator, or `NULL` with no prior.
#' @noRd
.latents_bayes_pseudo <- function(hyper) {
  if (!inherits(hyper, "latents_bayes_hyper") || hyper$categorical == 0) return(NULL)
  lapply(hyper$marginals, function(marginal) {
    hyper$categorical / hyper$n_profiles * marginal
  })
}

#' Whether the Bayes constants define the M-step of an empty profile
#'
#' A profile whose posterior weight underflows to zero has no data, but its
#' update is still defined by the priors' pseudo-counts: the proportion from
#' `latent`, the response probabilities from `categorical`, the covariance
#' from `variances` (or from the other classes when it is shared); its mean,
#' which has no prior, keeps its previous value.
#' @param prior `NULL`, or the hyperparameters of `.latents_bayes_hyper()`.
#' @param gaussian,categorical Whether the model has continuous and
#'   categorical indicators.
#' @return A single logical; `FALSE` without Bayes constants.
#' @noRd
.latents_bayes_fills_empty <- function(prior, gaussian, categorical) {
  inherits(prior, "latents_bayes_hyper") && prior$latent > 0 &&
    (!gaussian || prior$variances > 0 || isTRUE(prior$shared)) &&
    (!categorical || prior$categorical > 0)
}

#' The posterior-mode Gaussian M-step
#'
#' The means are the posterior-weighted means; the covariances add the
#' prior's pseudo-cases to the expected scatter. With missing values the
#' scatter is the expected complete-data scatter of the conditional moments,
#' so the EM fixed point is the posterior mode of the observed data. A
#' profile of zero weight keeps its previous means and takes the prior's
#' covariance (see `.latents_bayes_fills_empty()`).
#'
#' @param x The continuous indicators, possibly with missing values.
#' @param expectation The E-step, with `gaussian_moments` when indicators are
#'   missing or covariances are full.
#' @param hyper From `.latents_bayes_hyper()`.
#' @param min_variance The variance (eigenvalue) lower bound.
#' @param previous_means `NULL`, or the profiles-by-indicators means of the
#'   previous point, kept by a profile of zero weight.
#' @return A list with `means`, `variances` and, with covariances,
#'   `covariances`.
#' @noRd
.latents_bayes_gaussian <- function(x, expectation, hyper, min_variance,
                                    previous_means = NULL) {
  posteriors <- expectation$subject_posteriors
  weights <- colSums(posteriors)
  d <- ncol(x)
  moments <- expectation$gaussian_moments
  pieces <- lapply(seq_along(weights), function(profile) {
    responsibility <- posteriors[, profile]
    expected <- if (is.null(moments)) x else moments[[profile]]$expected
    if (weights[profile] <= 0) {
      if (is.null(previous_means)) {
        stop(errorCondition(paste(
          "A profile has zero effective membership and no previous means to",
          "keep."), class = "latents_empty_profile", call = NULL))
      }
      return(list(means = previous_means[profile, ], scatter = matrix(0, d, d)))
    }
    means <- colSums(expected * responsibility) / weights[profile]
    residuals <- sweep(expected, 2L, means, "-")
    scatter <- crossprod(residuals, residuals * responsibility)
    if (!is.null(moments)) {
      scatter <- scatter + Reduce(`+`, lapply(moments[[profile]]$adjustments,
        function(adjustment) adjustment$covariance * sum(responsibility[adjustment$rows])),
        matrix(0, d, d))
    }
    list(means = means, scatter = scatter)
  })
  scatters <- lapply(pieces, `[[`, "scatter")
  prior_scatter <- diag(hyper$observed_variances, d)
  per_class <- hyper$variances / hyper$n_profiles
  covariances <- if (hyper$shared) {
    rep(list((Reduce(`+`, scatters) + hyper$variances * prior_scatter) /
               (sum(weights) + hyper$variances)), length(weights))
  } else {
    lapply(seq_along(weights), function(profile) {
      (scatters[[profile]] + per_class * prior_scatter) / (weights[profile] + per_class)
    })
  }
  means <- matrix(vapply(pieces, `[[`, numeric(d), "means"), length(weights), d,
                  byrow = TRUE)
  if (!hyper$full) {
    variances <- matrix(vapply(covariances, diag, numeric(d)), length(weights), d,
                        byrow = TRUE)
    return(list(means = means, variances = pmax(variances, min_variance)))
  }
  bounded <- lapply(covariances, .multilpa_bound_covariance, min_variance = min_variance)
  list(means = means,
       variances = matrix(vapply(bounded, diag, numeric(d)), length(weights), d,
                          byrow = TRUE),
       covariances = array(unlist(bounded, use.names = FALSE),
                           c(d, d, length(weights))))
}

#' The log prior of the Bayes constants at a parameter point
#'
#' Without the priors' normalising constants, as Latent GOLD reports it.
#'
#' @param parameters The fit's parameter list (one group class).
#' @param hyper From `.latents_bayes_hyper()`.
#' @return A single number.
#' @noRd
.latents_bayes_log_prior <- function(parameters, hyper) {
  k <- hyper$n_profiles
  latent <- if (hyper$latent == 0) 0 else
    hyper$latent / k * sum(log(parameters$profile_probabilities))
  categorical <- if (hyper$categorical == 0 || length(hyper$marginals) == 0L) 0 else {
    sum(vapply(seq_along(hyper$marginals), function(indicator) {
      probabilities <- parameters$response_probabilities[[indicator]]
      sum(sweep(log(probabilities), 2L, hyper$marginals[[indicator]], "*"))
    }, numeric(1))) * hyper$categorical / k
  }
  d <- length(hyper$observed_variances)
  variances <- if (hyper$variances == 0 || d == 0L) 0 else {
    # One term per class, or one for the covariance the classes share, which
    # carries all of their pseudo-cases.
    profiles <- if (hyper$shared) 1L else seq_len(k)
    weight <- if (hyper$shared) hyper$variances else hyper$variances / k
    sum(vapply(profiles, function(profile) {
      covariance <- if (hyper$full) {
        matrix(parameters$covariances[, , profile], d, d)
      } else diag(parameters$variances[profile, ], d)
      factor <- chol(covariance)
      inverse_diagonal <- diag(chol2inv(factor))
      -weight / 2 * (2 * sum(log(diag(factor))) +
                       sum(hyper$observed_variances * inverse_diagonal))
    }, numeric(1)))
  }
  latent + categorical + variances
}
