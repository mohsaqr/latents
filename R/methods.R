#' @noRd
#' @export
print.multilpa <- function(x, rows = 20L, ...) {
  stopifnot(inherits(x, "multilpa"))
  ## A single-level fit has one observation per unit and one group class, so
  ## naming either would describe machinery rather than the model asked for.
  ## The header names the model that was fitted: a latent class analysis when
  ## every indicator is categorical, where a residual covariance means nothing,
  ## and a latent profile analysis otherwise.
  n_continuous <- length(.multilpa_continuous_names(x))
  n_categorical <- length(x$categorical %||% character())
  class_model <- n_continuous == 0L
  unit <- if (class_model) "class" else "profile"
  plural <- function(n, word) sprintf("%d %s%s", n, word,
                                      if (n == 1L) "" else if (endsWith(word, "s")) "es" else "s")
  kind <- if (class_model) "latent class analysis" else "latent profile analysis"
  factor <- .latents_factor_structure(x$covariance_structure)
  if (identical(factor$family, "clark")) {
    cat(sprintf("Factor mixture model %s: %s, %s\n",
                .latents_clark_title(factor), plural(x$n_profiles, unit),
                plural(factor$n_factors, "factor")))
  } else if (!is.null(factor)) {
    cat(sprintf("Mixture of factor analysers: %s, %s\n", plural(x$n_profiles, unit),
                plural(factor$n_factors, "factor")))
  } else if (isTRUE(x$single_level)) {
    cat(sprintf("%s%s: %s\n", toupper(substr(kind, 1L, 1L)), substring(kind, 2L),
                plural(x$n_profiles, unit)))
  } else {
    cat(sprintf("Two-level %s: %s, %s\n", kind, plural(x$n_profiles, unit),
                plural(x$n_group_classes, "group class")))
  }
  units <- if (isTRUE(x$single_level)) "observations" else
    sprintf("individuals in %d groups", x$n_groups)
  measurement <- if (class_model) {
    plural(n_categorical, "categorical indicator")
  } else if (identical(factor$family, "clark")) {
    sharing <- function(shared) if (shared) "equal" else "varying"
    sprintf(paste("intercepts %s, loadings %s, factor variances %s and unique",
                  "variances %s across profiles (%s)"),
            sharing(factor$intercepts_shared), sharing(factor$loadings_shared),
            factor$factor_variances, sharing(factor$uniqueness_shared),
            x$covariance_structure)
  } else if (!is.null(factor)) {
    sharing <- function(shared) if (shared) "equal" else "varying"
    correlations <- if (is.null(factor$sets) || factor$n_factors < 2L) "" else
      if (factor$correlated) "factors correlated, " else "factors uncorrelated, "
    sprintf("%sloadings %s and unique variances %s across profiles (%s)",
            correlations, sharing(factor$loadings_shared),
            if (.latents_factor_diagonal_model(factor$variance_model))
              sharing(factor$uniqueness_shared) else
                gsub("_", " and ", sub("equal_volume", "of equal volume",
                                       factor$variance_model), fixed = TRUE),
            x$covariance_structure)
  } else {
    covariance_model <- x$covariance_model %||% "diagonal"
    paste0(if (!is.null(x$covariance_pattern)) {
      sprintf("%s diagonal residual covariance with covariances for %s (%s)",
              x$variance_model,
              paste(.latents_pattern_pairs(x$covariance_pattern), collapse = ", "),
              .latents_pattern_label(x))
    } else sprintf("%s %s residual covariance%s", x$variance_model,
                   covariance_model,
                   if (is.null(x$covariance_structure)) "" else
                     sprintf(" (%s)", x$covariance_structure)),
           if (n_categorical > 0L) sprintf(", %s",
             plural(n_categorical, "categorical indicator")) else "")
  }
  cat(sprintf("%d %s; %s\n", x$n_observations, units, measurement))
  .latents_print_rotation(x)
  .latents_print_restricted_pairs(x, unit)
  .latents_print_extra(x)
  .latents_print_weights(x)
  .latents_print_design(x)
  .latents_print_defaults(x)
  if (class_model) {
    cat("Classes are labelled profile_1, profile_2, ... in every table.\n")
  }
  .latents_print_constraints(x)
  if (identical(x$centering %||% "none", "person")) {
    cat("Indicators person-centred, so the profiles are profiles of change\n")
  } else if (identical(x$centering %||% "none", "grand")) {
    cat("Indicators grand-centred, so the means are deviations from the overall mean\n")
  }
  if (!identical(x$scaling %||% "none", "none")) {
    cat(sprintf(paste("Indicators divided by their %s standard deviation, so",
                      "the means are in standard-deviation units\n"),
                if (identical(x$scaling, "person")) "within-person" else "overall"))
  }
  if (isTRUE(x$noise)) {
    cat(sprintf(paste("Noise component: proportion %.4f, %d observation%s",
                      "assigned to it (profile 0); hypervolume %.6g\n"),
                x$noise_probability, x$n_noise, if (x$n_noise == 1L) "" else "s",
                x$hypervolume))
  }
  if (.latents_is_bayes(x$prior)) {
    cat(sprintf(paste("Posterior mode under Latent GOLD's Bayes constants (latent %s,",
                      "categorical %s, variances %s): log prior %.6f, log posterior",
                      "%.6f; the log likelihood and criteria below are unpenalized\n"),
                format(x$prior$latent), format(x$prior$categorical),
                format(x$prior$variances), x$log_prior, x$log_posterior))
  } else if (!is.null(x$prior)) {
    cat(paste("Posterior mode under mclust's conjugate prior; the log likelihood",
              "and criteria below are unpenalized\n"))
  }
  cat(sprintf("Log likelihood: %.6f | AIC: %.3f | %s: %.3f\n",
              x$log_likelihood, x$aic,
              if (isTRUE(x$single_level)) "BIC" else "BIC (groups)", x$bic))
  cat(sprintf("Converged: %s | iterations: %d | %s\n", x$converged, x$iterations,
              .multilpa_replication_phrase(
                x, subject = if (.latents_is_bayes(x$prior)) "best log posterior " else
                  "best log likelihood ")))
  if (!is.null(x$n_informative) && x$n_informative < x$n_observations) {
    n_empty <- x$n_observations - x$n_informative
    cat(sprintf("%s no observed indicator; the individual-level BIC uses %d.\n",
                if (n_empty == 1L) "1 row carries" else sprintf("%d rows carry", n_empty),
                x$n_informative))
  }
  if (length(x$fixed %||% character()) > 0L) {
    cat(sprintf("Held fixed, not estimated here: %s%s\n",
                paste(x$fixed, collapse = ", "),
                if (isTRUE(x$staged)) " (first stage)" else ""))
    cat(sprintf("Parameters estimated here: %d; with the held measurement: %d\n",
                x$n_parameters,
                x$n_parameters_with_measurement %||% x$n_parameters))
  }
  edge <- .latents_factor_bounds(x)
  if (nrow(edge) > 0L) {
    .latents_bound_print(edge, isTRUE(x$converged))
  } else if (x$boundary) {
    cat(if (.latents_proportion_at_ceiling(x, x$extra_data)) paste(
      "A beta precision is at its ceiling: a profile sits on one repeated value.\n") else
      "A variance is at its specified lower bound.\n")
  }
  if (x$small_classes) cat("An effective class membership is below one.\n")
  .latents_print_gaussian_diagnostics(.latents_relabel(x$gaussian_diagnostics, x))
  .multilpa_print_primary(x, rows = rows)
  invisible(x)
}

#' @noRd
#' @export
summary.multilpa <- function(object, ...) {
  stopifnot("`object` must be an `multilpa` fit" = inherits(object, "multilpa"))
  # The summary collects the fit's tables as they are; none of them takes a
  # `level` or `vcov_type`, so a supplied one (or a misspelt anything) was
  # dropped without a word under a call that asked for something else
  # (review 2026-10-27). 0.9.21 accepted and ignored them, so the summary is
  # still built, and the warning names what it did not use.
  .latents_warn_unused_arguments(list(...), "summary()", .multilpa_summary_advice())
  # Built field by field rather than by subsetting the fit with a vector of
  # names: subsetting a list by a name it does not carry yields a `NULL`
  # element keyed `NA`, so an absent field became an unnamed hole in the
  # summary instead of a documented default.
  result <- list(
    call = object$call,
    n_observations = object$n_observations,
    n_informative = object$n_informative %||% object$n_observations,
    n_groups = object$n_groups,
    n_profiles = object$n_profiles,
    n_group_classes = object$n_group_classes,
    variance_model = object$variance_model,
    covariance_model = object$covariance_model %||% "diagonal",
    covariance_structure = object$covariance_structure,
    # "error" is the mode every fit made before the field was recorded used;
    # "listwise" is not a mode this package has.
    missing = object$missing %||% "error",
    single_level = isTRUE(object$single_level),
    continuous = .multilpa_continuous_names(object),
    categorical = object$categorical %||% character(),
    fixed = object$fixed %||% character(),
    staged = isTRUE(object$staged),
    means = object$means,
    variances = object$variances,
    standard_deviations = object$standard_deviations,
    covariances = object$covariances,
    response_probabilities = object$response_probabilities,
    profile_probabilities = object$profile_probabilities,
    group_probabilities = object$group_probabilities,
    effective_profile_counts = object$effective_profile_counts %||%
      colSums(object$subject_posteriors),
    effective_group_counts = object$effective_group_counts %||%
      colSums(object$group_posteriors),
    weights = object$weights,
    log_likelihood = object$log_likelihood,
    n_parameters = object$n_parameters,
    n_parameters_with_measurement =
      object$n_parameters_with_measurement %||% object$n_parameters,
    aic = object$aic,
    bic = object$bic,
    bic_individual = object$bic_individual,
    converged = object$converged,
    iterations = object$iterations,
    boundary = object$boundary,
    min_variance = object$min_variance,
    small_classes = object$small_classes,
    starts = object$starts,
    best_start = object$best_start,
    n_best_replicated = object$n_best_replicated,
    # The starts run to the end; under emEM the table also holds the screened.
    n_starts = object$n_starts %||% nrow(object$starts),
    replication_tolerance = object$replication_tolerance)
  if (isTRUE(object$noise)) {
    result$noise <- TRUE
    result$noise_posteriors <- object$noise_posteriors
  }
  stopifnot("the summary must not carry an unnamed field" =
              !anyNA(names(result)) && !any(names(result) == ""))
  # Every table the fit can produce, built once here, so `get_results()` on the
  # summary serves the same tables the fit would and `print()` can show them
  # all without recomputing anything.
  result$tables <- get_results(object, "all")
  class(result) <- "summary_multilpa"
  result
}

#' What a summary takes instead of an argument it does not use
#' @return One sentence for `.multilpa_reject_extra_arguments()` or
#'   `.latents_warn_unused_arguments()`.
#' @noRd
.multilpa_summary_advice <- function() {
  paste("It takes no further arguments: print(summary(x), digits = , rows = )",
        "sets the printing, and get_results(x, what = ) takes each table's own",
        "arguments.")
}

#' @noRd
#' @export
as.data.frame.summary_multilpa <- function(x, row.names = NULL, optional = FALSE, ...) {
  stopifnot("`x` must be an object of class `summary_multilpa`" = inherits(x, "summary_multilpa"))
  .multilpa_coerce(x, row.names, list(...))
}

#' Effective class memberships at both levels as a tidy table
#'
#' Read from the summary's stored counts where there are any and summed from
#' the posteriors otherwise, so the one definition serves a fit and its summary
#' alike. A family with no discrete group classes contributes one level rather
#' than an empty second one.
#'
#' @param x A fitted model of this package, or its summary.
#' @return One row per class at each level the object has.
#' @noRd
.multilpa_count_frame <- function(x) {
  individuals <- x$effective_profile_counts %||% colSums(x$subject_posteriors)
  if (isTRUE(x$noise)) {
    individuals <- c(individuals, noise = sum(x$noise_posteriors))
  }
  groups <- x$effective_group_counts
  if (is.null(groups) && !is.null(x$group_posteriors)) {
    groups <- colSums(x$group_posteriors)
  }
  counts <- Filter(Negate(is.null),
                   list(individuals = individuals, groups = groups))
  rows <- lapply(names(counts), function(level) {
    count <- unname(counts[[level]])
    classes <- seq_along(count)
    if (identical(level, "individuals") && isTRUE(x$noise)) {
      classes[length(classes)] <- 0L
    }
    data.frame(level = level, class = classes,
               effective_count = count,
               effective_proportion = count / sum(count))
  })
  result <- do.call(rbind, rows)
  row.names(result) <- NULL
  result
}

#' Within-profile residual covariances as a tidy table
#'
#' The diagonal parameterization carries no covariance array, but it does state
#' a covariance matrix: the variances on the diagonal and exact zeros off it.
#' Reporting that explicitly means one shape answers both parameterizations.
#'
#' @param x A `summary_multilpa` object.
#' @return One row per profile and ordered pair of continuous indicators.
#' @noRd
.multilpa_covariance_frame <- function(x) {
  vars <- .multilpa_continuous_names(x)
  n_indicators <- length(vars)
  n_profiles <- x$n_profiles
  if (n_indicators == 0L) {
    return(data.frame(profile = integer(), indicator = character(),
                      indicator_2 = character(), covariance = numeric()))
  }
  blocks <- lapply(seq_len(n_profiles), function(profile) {
    block <- if (is.null(x$covariances)) {
      diag(x$variances[profile, ], n_indicators, n_indicators)
    } else {
      matrix(x$covariances[, , profile], n_indicators, n_indicators)
    }
    data.frame(profile = profile,
               indicator = rep(vars, times = n_indicators),
               indicator_2 = rep(vars, each = n_indicators),
               covariance = as.vector(block))
  })
  do.call(rbind, blocks)
}

#' The one-row description of a fit as a tidy table
#'
#' Family-shaped rather than one column set for every family: a random
#' intercept records its integration diagnostics and a covariate model its
#' predictor counts, and padding those onto a two-level fit would make the
#' common case mostly `NA`. Comparing fits across families is what the
#' information criteria are for, and that table does have one column set.
#'
#' @param x A fitted model of this package.
#' @return One row, describing the whole fit.
#' @noRd
.multilpa_fit_frame <- function(x) {
  if (inherits(x, "multilpa_covariates")) {
    return(.multilpa_covariate_fit_frame(x))
  }
  # A field an older fit or another family does not carry is absent, not
  # short: `NULL` and a length-two vector would both corrupt the row.
  data.frame(n_observations = .multilpa_one(x$n_observations, NA_integer_),
             n_informative = .multilpa_one(x$n_informative %||% x$n_observations,
                                           NA_integer_),
             n_groups = .multilpa_one(x$n_groups, NA_integer_),
             n_profiles = .multilpa_one(x$n_profiles, NA_integer_),
             n_group_classes = .multilpa_one(x$n_group_classes, NA_integer_),
             centering = .multilpa_one(x$centering %||% "none", NA_character_),
             scaling = .multilpa_one(x$scaling %||% "none", NA_character_),
             # A pattern fit is estimated as a full covariance; its label names
             # the diagonal it extends and the pairs, not VVV or EEE.
             covariance_structure = .multilpa_one(
               if (is.null(x$covariance_pattern)) x$covariance_structure else
                 .latents_pattern_label(x), NA_character_),
             n_parameters = .multilpa_one(x$n_parameters, NA_integer_),
             n_parameters_with_measurement =
               .multilpa_one(x$n_parameters_with_measurement %||%
                               x$n_parameters, NA_integer_),
             log_likelihood = .multilpa_one(x$log_likelihood, NA_real_),
             aic = .multilpa_one(x$aic, NA_real_),
             bic_groups = .multilpa_one(x$bic, NA_real_),
             bic_individual = .multilpa_one(x$bic_individual, NA_real_),
             converged = .multilpa_one(x$converged, NA),
             iterations = .multilpa_one(x$iterations, NA_integer_),
             boundary = .multilpa_one(x$boundary, NA),
             small_classes = .multilpa_one(x$small_classes, NA),
             best_start = .multilpa_one(x$best_start, NA_integer_),
             n_best_replicated = .multilpa_one(x$n_best_replicated, NA_integer_),
             weights = .multilpa_one(x$weights, NA_character_),
             row.names = NULL)
}

#' One scalar, or a stated absence
#'
#' A field an older fit or another family does not carry is `NULL`, and one
#' recorded per class is longer than one. Either would corrupt a one-row frame,
#' so both become the absent value of the right type.
#'
#' @param value The field.
#' @param absent What to report when it is not a single value.
#' @return A length-one vector.
#' @noRd
.multilpa_one <- function(value, absent) {
  if (is.null(value) || length(value) != 1L) absent else value
}

#' The one-row description of a covariate fit
#' @param x A fitted `multilpa_covariates` model.
#' @return One row.
#' @noRd
.multilpa_covariate_fit_frame <- function(x) {
  data.frame(
    n_observations = x$n_observations,
    n_groups = x$n_groups,
    n_profiles = x$n_profiles,
    n_group_classes = x$n_group_classes,
    n_profile_covariates = length(x$profile_covariates),
    n_group_covariates = length(x$group_covariates),
    variance_model = x$variance_model,
    covariance_model = x$covariance_model %||% "diagonal",
    n_parameters = x$n_parameters,
    log_likelihood = x$log_likelihood,
    aic = x$aic,
    bic_groups = x$bic,
    bic_individual = x$bic_individual,
    converged = x$converged,
    boundary = x$boundary,
    extreme_logits = x$extreme_logits,
    n_starts = x$n_starts %||% nrow(x$starts),
    weights = .multilpa_one(x$weights, NA_character_),
    centering = x$centering %||% "none",
    scaling = x$scaling %||% "none",
    row.names = NULL, stringsAsFactors = FALSE)
}

#' @noRd
#' @export
print.summary_multilpa <- function(x, digits = NULL, rows = 10L, ...) {
  stopifnot("`x` must be a `summary_multilpa` object" =
              inherits(x, "summary_multilpa"))
  .multilpa_check_print_arguments(digits, rows)
  # Named as print() names the fit: a latent class analysis when every
  # indicator is categorical, and a single-level fit without the one-row
  # groups and the single group class it was fitted through.
  class_model <- length(x$continuous) == 0L && length(x$categorical) > 0L
  kind <- if (class_model) "latent class analysis" else "latent profile analysis"
  plural <- function(n, word) {
    sprintf("%d %s%s", n, word,
            if (n == 1L) "" else if (endsWith(word, "s")) "es" else "s")
  }
  classes <- plural(x$n_profiles, if (class_model) "class" else "profile")
  # A fit of fmm() is named as print() names it, not as a profile analysis.
  factor <- .latents_factor_structure(x$covariance_structure)
  if (!is.null(factor)) {
    cat(sprintf("%s: %s, %s\n", if (identical(factor$family, "clark")) {
      paste("Factor mixture model", .latents_clark_title(factor))
    } else "Mixture of factor analysers", classes, plural(factor$n_factors, "factor")))
    cat(sprintf("Observations: %d; parameters: %d; converged: %s\n",
                x$n_observations, x$n_parameters, x$converged))
  } else if (isTRUE(x$single_level)) {
    cat(sprintf("%s%s: %s\n", toupper(substr(kind, 1L, 1L)), substring(kind, 2L),
                classes))
    cat(sprintf("Observations: %d; parameters: %d; converged: %s\n",
                x$n_observations, x$n_parameters, x$converged))
  } else {
    cat(sprintf("Two-level %s: %s, %s\n", kind, classes,
                plural(x$n_group_classes, "group class")))
    cat(sprintf("Individuals: %d; groups: %d; parameters: %d; converged: %s\n",
                x$n_observations, x$n_groups, x$n_parameters, x$converged))
  }
  if (length(x$fixed %||% character()) > 0L) {
    cat(sprintf("Held fixed%s: %s; parameters with the held measurement: %d\n",
                if (isTRUE(x$staged)) " from the first stage" else "",
                paste(x$fixed, collapse = ", "),
                x$n_parameters_with_measurement %||% x$n_parameters))
  }
  cat(sprintf("Log likelihood: %.6f; AIC: %.3f\nBIC (groups): %.3f; BIC (individuals): %.3f\n",
              x$log_likelihood, x$aic, x$bic, x$bic_individual))
  cat(sprintf("Best likelihood replicated in %d/%d starts (absolute tolerance %.3g).\n",
              x$n_best_replicated, x$n_starts %||% nrow(x$starts),
              x$replication_tolerance))
  if (!x$converged) cat("WARNING: best start did not converge.\n")
  if (x$boundary) cat("WARNING: at least one variance is at min_variance.\n")
  if (x$small_classes) cat("WARNING: an effective class membership is below one.\n")
  .multilpa_print_tables(x$tables, rows = rows, digits = digits)
  .multilpa_print_table_footer(x$tables)
  invisible(x)
}

#' @noRd
#' @export
#' @importFrom stats logLik
logLik.multilpa <-function(object, ...) {
  stopifnot(inherits(object, "multilpa"))
  structure(object$log_likelihood, df = object$n_parameters,
            nobs = .multilpa_group_sample_size(object), class = "logLik")
}

#' @noRd
#' @export
#' @importFrom stats nobs
nobs.multilpa <-function(object, ...) {
  stopifnot(inherits(object, "multilpa"))
  .multilpa_group_sample_size(object)
}
