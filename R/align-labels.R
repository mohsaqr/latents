#' Renumber one fit's profiles and group classes to match the most similar ones of another fit
#'
#' @description
#' `align_labels()` renumbers the profiles of `fit`, and its group classes in a
#' two-level model, so they match the closest counterparts in `reference`.
#' Because latent classes and profiles have no inherent order, separate fits
#' across samples, waves, or subgroups often assign different numbers to the
#' same pattern. The function does not re-estimate the model; log likelihoods,
#' parameter estimates, and assignments stay unchanged under the new labels.
#'
#' @details
#' Profiles are paired using their measurement parameters expressed in
#' `reference` units, with profile share breaking ties. Measurement parameters
#' include means, variances, correlations when both fits estimate them,
#' response probabilities, and ordinal and count parameters. For up to seven
#' profiles, all permutations are evaluated; above that size, each reference
#' profile takes its nearest unclaimed match.
#'
#' Group classes are matched next using each class's profile mixture. When
#' aligning a covariate model to a reference without covariates, its share uses
#' mean posterior probability and membership logits are re-expressed against
#' the new last profile. This matching procedure also underpins cluster
#' bootstrap alignment, [sensitivity()], and [pool_imputations()].
#'
#' @param fit The model fit to renumber, which must be a profile or class model
#'   from [lpa()], [lca()], [multilpa()], or [multilca()] with or without
#'   membership covariates. Fits from additive, dispersion, or cross-level
#'   families, from [lta()], or from [mixture_regression()] are not accepted, and
#'   neither is a fit with `known_class` or with a `distribution` other than the
#'   normal one.
#' @param reference The target fit supplying the label order that `fit` adopts.
#'   It must use the same indicators, the same coding, and the same numbers of
#'   profiles and group classes, though it may come from other data and omit
#'   membership covariates present in `fit`.
#' @return
#' Returns `fit` with renumbered profiles and, when present, group classes so
#' [get_results()], assignments, and posterior probabilities all reflect the
#' new labels. Alignment fails if either object is not a supported profile or
#' class model, if the indicators or the numbers of profiles or group classes
#' differ, if count modeling differs, or if categorical or ordinal categories
#' or their order differ. In the last case the message names each such
#' indicator.
#' @seealso
#' [compare_models()] to compare fits on their criteria.
#' @examples
#' first_days <- subset(student_esm, day <= 3)
#' last_days <- subset(student_esm, day > 3)
#' feelings <- c("happy", "exhausted")
#' early <- lpa(first_days, feelings, n_profiles = 2, n_starts = 2, seed = 1)
#' late <- lpa(last_days, feelings, n_profiles = 2, n_starts = 2, seed = 1)
#' # The later days' fit numbers the same two profiles the other way round.
#' get_results(early, "profiles")
#' get_results(late, "profiles")
#' get_results(align_labels(late, early), "profiles")
#' @export
align_labels <- function(fit, reference) {
  supported <- c("multilpa", "multilpa_covariates")
  invisible(Map(function(x, name) {
    if (!inherits(x, supported)) {
      stop(errorCondition(sprintf(paste(
        "`%s` must be a profile or class model from lpa(), lca(), multilpa()",
        "or multilca(), but it is %s."), name, .latents_describe(x)),
        class = "latents_bad_argument", call = NULL))
    }
  }, list(fit, reference), c("fit", "reference")))
  layout <- function(x) {
    list(profiles = x$n_profiles, group_classes = x$n_group_classes,
         continuous = colnames(x$means),
         categorical = names(x$response_probabilities %||% list()),
         ordinal = x$ordinal %||% character(), count = x[["count"]] %||% character(),
         count_dispersion = length(x$count_dispersion) > 0L)
  }
  differs <- !vapply(names(layout(fit)), function(part) {
    identical(layout(fit)[[part]], layout(reference)[[part]])
  }, logical(1))
  if (any(differs)) {
    described <- c(profiles = "numbers of profiles", group_classes = "numbers of group classes",
                   continuous = "continuous indicators",
                   categorical = "categorical indicators",
                   ordinal = "ordinal indicators", count = "count indicators",
                   count_dispersion = "count models")
    stop(errorCondition(sprintf(paste(
      "`fit` and `reference` must be the same model of the same indicators to",
      "be aligned; they differ in their %s."),
      paste(described[names(differs)[differs]], collapse = ", ")),
      class = "latents_bad_argument", call = NULL))
  }
  # Probabilities are matched by category position, so the same indicator
  # must have the same categories in the same order in both fits; equal
  # category counts do not make two codings the same.
  coding <- function(x) {
    categories <- lapply(x$response_probabilities %||% list(), colnames)
    ordinal <- lapply(stats::setNames(nm = x$ordinal %||% character()), function(name) {
      list(levels = x$extra_data$ordinal_levels[[name]],
           values = x$extra_data$ordinal_values[[name]])
    })
    c(categories, ordinal)
  }
  fit_coding <- coding(fit)
  reference_coding <- coding(reference)
  recoded <- names(fit_coding)[!vapply(names(fit_coding), function(name) {
    identical(fit_coding[[name]], reference_coding[[name]])
  }, logical(1))]
  if (length(recoded) > 0L) {
    categories <- function(entry) {
      paste(if (is.list(entry)) entry$levels else entry, collapse = ", ")
    }
    stop(errorCondition(sprintf(paste(
      "`fit` and `reference` must code each indicator with the same categories in",
      "the same order to be aligned; they differ for %s."),
      paste(vapply(recoded, function(name) {
        sprintf("`%s` (`fit`: %s; `reference`: %s)", name,
                categories(fit_coding[[name]]), categories(reference_coding[[name]]))
      }, character(1)), collapse = "; ")),
      class = "latents_bad_argument", call = NULL))
  }
  .multilpa_align_labels(fit, reference)
}
