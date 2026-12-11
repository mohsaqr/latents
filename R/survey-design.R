# Stratified sampling designs and the finite population correction
# (Mplus STRATIFICATION and FINITE under TYPE = COMPLEX).
#
# A design changes only the variance of the estimates, never the estimates:
# the pseudo likelihood is the same, and the sandwich's meat becomes the
# between-unit variance of the unit scores within each stratum,
#
#   meat = sum_h (1 - f_h) n_h / (n_h - 1) sum_i (u_hi - ubar_h)(u_hi - ubar_h)'
#
# with u_hi the score of unit (cluster, or row of a single-level fit) i in
# stratum h, n_h the units of stratum h and f_h its sampling fraction
# (Asparouhov 2005; Wolter 2007, ch. 6; Lumley 2010, sec. 2.2). One stratum
# without a correction is the CR1 sandwich exactly: the scores sum to zero at
# the estimate, so ubar = 0 and the meat is G / (G - 1) sum_i u_i u_i'.

#' The sampling design of a fit, read from its data
#'
#' @param data The data frame the fit was made from.
#' @param fit The fit (its `group_index` maps rows to units).
#' @param strata Name of the stratum column, or `NULL`.
#' @param fpc Name of the finite population correction column, or `NULL`.
#' @return A list: `strata`, `fpc` (the column names), `stratum` (the stratum
#'   label of every unit, in the fit's unit order) and `fraction` (the
#'   sampling fraction of every stratum, named by stratum; zero without
#'   `fpc`).
#' @noRd
.latents_survey_design <- function(data, fit, strata = NULL, fpc = NULL) {
  stopifnot("one unit per row" = length(fit$group_index) == nrow(data))
  units <- fit$group_index
  bad <- function(message) {
    stop(errorCondition(message, class = "latents_bad_argument", call = NULL))
  }
  per_unit <- function(column, what) {
    values <- data[[column]]
    if (anyNA(values)) bad(sprintf("`%s` (`%s`) has missing values.", what, column))
    first <- match(seq_len(fit$n_groups), units)
    varies <- vapply(split(as.character(values), units),
                     \(value) length(unique(value)) > 1L, logical(1))
    if (any(varies)) {
      bad(sprintf(paste(
        "`%s` (`%s`) varies inside a unit: a stratum and its correction",
        "belong to the independent units (the `id` groups, or the rows of a",
        "single-level fit)."), what, column))
    }
    values[first]
  }
  stratum <- if (is.null(strata)) rep("1", fit$n_groups) else
    as.character(per_unit(strata, "strata"))
  # A blank label names no stratum the meat could find (review E11).
  if (!all(nzchar(trimws(stratum)))) {
    bad(sprintf("`strata` (`%s`) has an empty label; give every stratum a name.",
                strata))
  }
  # Every sampled unit of positive weight is in the sample whose variance the
  # meat estimates, whether or not it observed an indicator: a unit without
  # data has a zero score, but it counts in n_h and in its stratum's sampling
  # fraction, as in survey::svydesign()'s domain estimation (review E2). A
  # unit of zero weight is outside the sample under every convention (ZW-5).
  counted <- .latents_design_units(fit)
  sizes <- table(factor(stratum[counted], levels = unique(stratum)))
  fraction <- stats::setNames(rep(0, length(sizes)), names(sizes))
  if (!is.null(fpc)) {
    values <- per_unit(fpc, "fpc")
    if (!is.numeric(values) || any(!is.finite(values)) || any(values < 0)) {
      bad(sprintf("`fpc` (`%s`) must be finite and non-negative.", fpc))
    }
    by_stratum <- tapply(values, stratum, \(value) length(unique(value)))
    if (any(by_stratum > 1L)) {
      bad(sprintf("`fpc` (`%s`) varies inside a stratum.", fpc))
    }
    given <- values[match(names(sizes), stratum)]
    # The convention of survey::svydesign(): sampling fractions when every
    # value is at most one, otherwise the number of units in the population.
    fraction[] <- if (all(given <= 1)) given else {
      if (any(given < sizes)) {
        bad(sprintf(paste(
          "`fpc` (`%s`) holds population sizes, and a stratum has more units",
          "in the sample than in its population."), fpc))
      }
      as.vector(sizes) / given
    }
  }
  # A stratum sampled completely (fraction one) has no sampling variance,
  # whatever its number of units, so a single unit there is a certainty unit
  # rather than a lonely one (review E6).
  lonely <- sizes < 2L & fraction < 1
  if (any(lonely)) {
    bad(sprintf(paste(
      "Stratum %s has fewer than two sampled units and is not sampled",
      "completely, so its between-unit variance is not estimable; merge it",
      "with a neighbouring stratum."),
      paste(sprintf("`%s`", names(sizes)[lonely]), collapse = ", ")))
  }
  structure(list(strata = strata, fpc = fpc, stratum = stratum, fraction = fraction),
            class = "latents_survey_design")
}

#' The meat of the design-based sandwich
#'
#' @param scores Unit scores, one row per counted unit.
#' @param design The fit's `design`, already restricted to the counted units
#'   (`stratum` the same length as `nrow(scores)`).
#' @return The meat, with the within-stratum `n_h / (n_h - 1)` factor and the
#'   finite population correction `1 - f_h` included.
#' @noRd
.latents_design_meat <- function(scores, design) {
  stopifnot("one stratum per scored unit" = length(design$stratum) == nrow(scores))
  # Strata by position, so any label (one that is not a valid name included)
  # finds its fraction.
  code <- match(design$stratum, names(design$fraction))
  stopifnot("every unit's stratum has a fraction" = !anyNA(code))
  rows <- split(seq_len(nrow(scores)), factor(code, levels = seq_along(design$fraction)))
  Reduce(`+`, lapply(seq_along(rows), \(stratum) {
    fraction <- design$fraction[[stratum]]
    # A stratum sampled completely contributes no variance (survey's
    # certainty units); its n_h / (n_h - 1) may not exist (n_h = 1).
    if (fraction >= 1) return(matrix(0, ncol(scores), ncol(scores)))
    block <- scores[rows[[stratum]], , drop = FALSE]
    centred <- sweep(block, 2L, colMeans(block), "-")
    (1 - fraction) * .inference_cluster_factor(nrow(block)) *
      .multilpa_cross_product(centred)
  }))
}

#' The units of a fit's sampling design
#'
#' Every unit of positive sampling weight, with or without an observed
#' indicator; a unit without one has a zero score.
#' @param fit A fit with `n_groups` and optional `sampling_weights`.
#' @return A logical vector in the fit's unit order.
#' @noRd
.latents_design_units <- function(fit) {
  (fit$sampling_weights %||% rep(1, fit$n_groups)) > 0
}

#' Whether a fit carries a sampling design (`strata` or `fpc`)
#' @param fit Any fit of the package.
#' @return `TRUE` or `FALSE`.
#' @noRd
.latents_has_design <- function(fit) {
  # Classed: a transition fit with occasion-specific transitions carries an
  # unrelated `design` (its covariate design matrices).
  is.list(fit) && inherits(fit[["design"]], "latents_survey_design")
}

#' Refuse what a stratified or finite-population design does not support
#' @param what The option or verb, as the caller should read it.
#' @return Never returns; raises `latents_bad_argument`.
#' @noRd
.latents_refuse_design <- function(what) {
  stop(errorCondition(sprintf(paste(
    "`strata` and `fpc` define a design-based (sandwich) variance and are not",
    "supported with %s."), what), class = "latents_bad_argument", call = NULL))
}

#' The covariance type of a fit with a sampling design
#'
#' The design enters through the sandwich only, so a design fit defaults to
#' `"robust"` and refuses the model-based types.
#' @param fit The fit.
#' @param vcov_type The requested type, already matched.
#' @param defaulted Whether the caller left `vcov_type` at its default.
#' @return The type to use.
#' @noRd
.latents_design_vcov <- function(fit, vcov_type, defaulted) {
  if (!.latents_has_design(fit) || identical(vcov_type, "robust")) return(vcov_type)
  if (defaulted) return("robust")
  .latents_refuse_design(sprintf("`vcov_type = \"%s\"`; use `vcov_type = \"robust\"`",
                                 vcov_type))
}

#' Print the design line of a fit with strata or a finite population correction
#' @param x A fit.
#' @return `NULL`, invisibly; prints one line for a design fit.
#' @noRd
.latents_print_design <- function(x) {
  if (!.latents_has_design(x)) return(invisible(NULL))
  design <- x[["design"]]
  cat(sprintf("Sampling design: %s%s; design-based (sandwich) standard errors\n",
              if (is.null(design$strata)) "one stratum" else
                sprintf("%d strata (`%s`)", length(design$fraction), design$strata),
              if (is.null(design$fpc)) "" else
                sprintf(", finite population correction (`%s`)", design$fpc)))
  invisible(NULL)
}

#' Check `strata` and `fpc` before a fit is made
#'
#' A design is defined here for the single-level model and the model of
#' clustered rows with one group class (Mplus `TYPE = COMPLEX`), with
#' continuous, categorical, ordinal, count or censored indicators, missing
#' data and sampling weights. Every other option is refused.
#' @param strata,fpc The arguments as given.
#' @param data The data frame.
#' @param arguments The fit's other arguments, evaluated, by name (absent
#'   ones `NULL`); `n_group_classes` may hold several values (a grid).
#' @return `NULL`, invisibly; raises `latents_bad_argument`.
#' @noRd
.latents_check_design_call <- function(strata, fpc, data, arguments) {
  column <- function(value, what) {
    if (is.null(value)) return(invisible(NULL))
    if (!is.character(value) || length(value) != 1L || is.na(value) ||
        !value %in% names(data)) {
      stop(errorCondition(sprintf("`%s` must name one column of `data`.", what),
                          class = "latents_bad_argument", call = NULL))
    }
  }
  column(strata, "strata")
  column(fpc, "fpc")
  group_classes <- arguments$n_group_classes %||%
    (if (is.null(arguments$id)) 1L else 2L)
  conflicts <- c(
    "more than one group class (the design is that of `n_group_classes = 1`)" =
      any(as.numeric(group_classes) != 1),
    "`profile_covariates` or `group_covariates`" =
      length(arguments$profile_covariates) + length(arguments$group_covariates) > 0L,
    "a `family` other than \"profiles\"" =
      !is.null(arguments$family) && !identical(arguments$family[[1L]], "profiles"),
    "`centering` or `scaling`" =
      !identical((arguments$centering %||% "none")[[1L]], "none") ||
      !identical((arguments$scaling %||% "none")[[1L]], "none"),
    "`prior`" = !is.null(arguments$prior),
    "`noise = TRUE`" = isTRUE(arguments$noise),
    "`time`" = !is.null(arguments$time))
  if (any(conflicts)) .latents_refuse_design(names(conflicts)[conflicts][[1L]])
  invisible(NULL)
}

#' The arguments `.latents_check_design_call()` reads
#' @noRd
.latents_design_conflict_names <- c("id", "n_group_classes", "profile_covariates",
                                    "group_covariates", "family", "centering",
                                    "scaling", "prior", "noise", "time")
