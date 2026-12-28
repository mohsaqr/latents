# Comparing fitted models on the same data, in one call.

utils::globalVariables(c("model", "criterion", "value"))

#' Compare fitted models in one table
#'
#' @description
#' `compare_models()` gathers the fit, complexity, classification, and
#' convergence of several models fitted to the same data into one table. Use it
#' when you have separately fitted models or candidates from an enumeration
#' grid and want to inspect them side by side. Each row reports parameter
#' count, log likelihood, information criteria, entropy, average posterior
#' probabilities, and the smallest class share. Differences in BIC show each
#' model's distance from the lowest BIC in the set, and normalised Schwarz
#' weights (`exp(-delta_bic / 2)`) express relative support. The function does
#' not pick a model; a lower criterion favours a model within the comparison
#' and says nothing about absolute fit. A final choice also needs stable
#' estimation and classes that mean something.
#'
#' @details
#' Start by checking which models can be compared together. Two models must be
#' fitted to the same outcome and observations, and fits with known classes can
#' only be compared against other fits with the same known classes. For joint
#' models of a trajectory and time to an event, compare fits on
#' `get_results(fit, "fit")` within the same survival family rather than
#' calling `compare_models()`.
#'
#' ## Held measurement
#'
#' Fits that hold the same measurement ([fit_staged()], `fixed`) are compared
#' on the parameters they estimate. In any other comparison, such as a staged
#' fit against a jointly estimated one, every criterion and `n_parameters`
#' count the measurement parameters too, and the table's title says so. Such a
#' comparison is descriptive, since staged estimates do not maximise the joint
#' likelihood.
#'
#' ## Choosing candidates
#'
#' Candidates of a grid can be named through its `candidate` column
#' (`compare_models(grid, "profiles3_groups4", "profiles3_groups5")`), by class
#' counts (`compare_models(grid, c(3, 4), c(3, 5))`, where a single number
#' means one group class), or with `n_profiles` and `n_group_classes`
#' (`compare_models(grid, n_profiles = 3)` compares every candidate with three
#' profiles). Latent class grids follow the same pattern with `classes` in the
#' names.
#'
#' ## Likelihood-ratio tests
#'
#' With `test = "lrt"`, each model is tested against the row before it as in
#' `stats::anova()`: `lr_statistic` is twice the log-likelihood difference,
#' `lr_df` is the difference in free parameters, and `lr_p_value` is the upper
#' chi-square tail. List the models from most restricted to most general. Two
#' models are nested when they share indicators, coding, estimation settings,
#' and numbers of profiles and group classes, and the first only restricts the
#' second:
#'
#' * Covariance structure restricted letter by letter (`EEI` within `VVI` or
#'   `EEE`, both within `VVV`).
#' * `local_dependence` pairs within more pairs or a full covariance, or a pair
#'   dependent in fewer classes.
#' * Fewer direct effects or membership covariates, profile slopes shared
#'   across group classes, or count dispersions shared across profiles.
#' * For [lta()] fits, invariant within occasion-specific measurement,
#'   homogeneous within occasion-specific transitions, first within second
#'   order, or fewer transition or initial covariates.
#' * Covariates shared by both models must enter with the same values or an
#'   affine recoding.
#'
#' Nesting is not enough because the restriction must also be regular. A
#' spherical structure (`EII`, `VII`) within `EVE`, `VVE`, `EEV`, or `VEV` is
#' singular because the orientation those structures add has no value when
#' every profile is spherical; such pairs are refused, so compare them on the
#' criteria. A null whose constraints make its profiles identical is refused
#' for the same reason. Different numbers of profiles or group classes, or a
#' stayer class, place the null on the boundary of the parameter space, where
#' the chi-square reference does not hold. Those comparisons are refused; use
#' [bootstrap_lrt()] or, for class counts, `get_results(grid, "lmr")`. Weighted
#' fits, unconverged fits, factor mixtures ([fmm()]), fits with a prior, a
#' noise component or `fixed` blocks, fits with `strata` or `fpc`, and mixture
#' regressions are not accepted under `test = "lrt"`.
#'
#' ## Scaled tests
#'
#' The test above assumes independent groups and a correct model within them.
#' `test = "scaled_lrt"` drops the second assumption, as Mplus's MLR test does,
#' by dividing the statistic by `cd = (p0 c0 - p1 c1) / (p0 - p1)`, where `p0`
#' and `p1` are free parameters and `c0` and `c1` are the scaling corrections
#' of the restricted and larger models (Satorra and Bentler, 2001). Each
#' correction compares the robust sandwich over the groups with the observed
#' information. As in Mplus, it includes the small-sample factor `G / (G - 1)`
#' for clustered rows and omits it otherwise. Groups are the clusters: every
#' row for [lpa()] and [lca()], and `id` units for [multilpa()] and
#' [multilca()], so rows nested in clusters use
#' `multilpa(id = cluster, n_group_classes = 1)`. Weighted fits are accepted,
#' whereas known-class, covariate, and transition fits, and fits with different
#' sampling designs, are not. When the restricted model fits badly or the
#' sample is small, `cd` can be zero or negative, and that row is `NA`; fits
#' must also pass [parameter_inference()] with convergence, no boundary
#' estimates, and more groups than parameters.
#'
#' ## Vuong tests
#'
#' `test = "vuong"` compares each model against the row before it through the
#' differences `d_i` between their units' log-likelihood contributions, as
#' Latent GOLD's `Vuong` output does (Vuong, 1989). `vuong_lr` (`2 sum(d_i)`)
#' uses a weighted sum of chi-squares with weights from the eigenvalues of
#' Vuong's `W` (matching the Lo, Mendell, and Rubin test for nested class
#' counts), with upper tail `vuong_lr_p`. `omega2`, the variance of `d_i`,
#' tests distinguishability by referring `n * omega2` to the weighted sum of
#' chi-squares with the squared eigenvalues as weights (`omega2_p`). For
#' distinguishable, non-nested models,
#' `vuong_z = sqrt(n) mean(d_i) / sqrt(omega2)` is standard normal under equal
#' fit, with upper tail `vuong_p`, small when the model fits better than the
#' one before it.
#'
#' Vuong's sequential procedure sets `vuong_regime` and reports only its
#' matching p-values:
#'
#' * `"nested"` (same class counts, one restricting the other): `vuong_lr_p`
#'   alone, in either row order.
#' * `"class_count"` (different class counts, smaller measurement restricting
#'   larger): `vuong_lr_p` alone as a VLMR approximation, not an exact
#'   reference, because the null lies on the boundary.
#' * `"overlapping"` (neither of the above, and distinguishability not rejected
#'   at 5%): `vuong_lr_p` and `omega2_p`, with no `z` test.
#' * `"non_nested"` (neither of the above, and distinguishability rejected at
#'   5%): `vuong_lr_p`, `omega2_p`, and `vuong_p`.
#'
#' For a factor mixture ([fmm()]) the distinguishability test always decides,
#' so the regime is `"overlapping"` or `"non_nested"`.
#'
#' These tests require per-unit scores and observed information from profile or
#' class models without membership covariates; fits with known classes,
#' sampling weights, a prior, a noise component, boundary estimates, or
#' non-convergence are not accepted.
#'
#' @param ... The models to compare, supplied in one of three ways: an
#'   enumeration grid from [enumerate_classes()], [enumerate_lpa()], or
#'   [enumerate_lca()] followed by optional candidates (see Choosing candidates);
#'   two or more fits from [lpa()], [lca()], [multilpa()], [multilca()] (with or
#'   without membership covariates), [lta()], or [get_candidate()]; or two or
#'   more fits from [mixture_regression()] with or without `random`. You cannot
#'   mix these kinds in one call, and named fits use their names while unnamed
#'   fits use their expressions and grid candidates use their candidate names.
#'   Labels must be distinct. Additive, dispersion and cross-level fits of
#'   [multilpa()], [lpa()] fits with a `distribution` other than the normal,
#'   grids of group-class families or mixture regressions, and joint survival
#'   fits are not accepted.
#' @param n_profiles,n_group_classes Select candidates by class count when
#'   comparing an enumeration grid; the default `NULL` includes every count.
#'   Candidates whose fit failed are omitted with a message, and supplying either
#'   argument without a grid is not accepted.
#' @param cutoff Sets the average posterior probability threshold below which a
#'   class is counted in `avepp_below` and `group_avepp_below` for profile and
#'   class models. The default is `0.8`, and any number greater than `0` and at
#'   most `1` is accepted. It has no effect on mixture regressions.
#' @param test Chooses whether pairwise tests against the preceding row are
#'   added: `"none"` (default) returns only the comparison table; `"lrt"` adds a
#'   likelihood-ratio test (`lr_statistic`, `lr_df`, `lr_p_value`) for nested
#'   profile, class, and transition models; `"scaled_lrt"` adds the scaled
#'   difference test for profile and class models without covariates; and
#'   `"vuong"` adds Vuong's tests for profile and class models without membership
#'   covariates.
#' @return
#' A data frame (also formatted as a table on display) with one row per model
#' in the order supplied. `plot()` draws its information criteria, and
#' `get_candidate(comparison, "<model>")` returns the fitted model for a row.
#'
#' ## Profile, class, and transition models
#'
#' * `model`: The model label.
#' * `n_profiles`: Number of profiles, or classes for a class model.
#' * `n_group_classes`: Number of group-level classes.
#' * `structure`: Covariance structure, or `NA` without continuous indicators.
#' * `n_parameters`: Parameter count (see Held measurement).
#' * `log_likelihood`: Fitted log likelihood.
#' * `aic`, `kic`, `aic3`: Information criteria.
#' * `bic_groups`, `sabic_groups`, `caic_groups`, `awe_groups`, `icl_groups`,
#'   `clc_groups`: Criteria using the number of groups as the sample size.
#' * `bic_individual`, `sabic_individual`, `caic_individual`, `awe_individual`,
#'   `icl_individual`, `clc_individual`: Criteria using the number of rows as
#'   the sample size.
#' * `profile_entropy`, `group_entropy`: Classification entropy for profiles
#'   and group classes.
#' * `avepp_min`, `avepp_max`, `avepp_mean`, `avepp_below`: Smallest, largest,
#'   mean, and count below `cutoff` for average posterior profile
#'   probabilities.
#' * `group_avepp_min`, `group_avepp_max`, `group_avepp_mean`,
#'   `group_avepp_below`: The same four summaries for group classes.
#' * `smallest_share`: Smallest estimated profile share.
#' * `converged`: Whether the fit converged.
#' * `n_best_replicated`: Number of starts that reached the best log
#'   likelihood.
#' * `delta_bic`: Distance from the smallest `bic_groups` (or ordinary BIC for
#'   single-level models).
#' * `bic_weight`: Normalised Schwarz weight computed from `delta_bic`.
#' * `boundary`: Included at the end when a factor mixture ([fmm()]) is
#'   compared, indicating whether a parameter is at the edge of its range, such
#'   as a unique variance of zero.
#'
#' ## Mixture regressions
#'
#' * `model`, `n_classes`, `random` (the random-effects specification, `"none"`
#'   without one), `n_parameters`, `log_likelihood`, `aic`, `bic`, `sabic`,
#'   `icl`, `entropy`, `smallest_share`, `delta_bic`, `bic_weight`, and
#'   `converged`.
#'
#' ## Test columns
#'
#' * `test = "lrt"`: Adds `lr_statistic`, `lr_df`, and `lr_p_value` (`NA` in
#'   the first row).
#' * `test = "scaled_lrt"`: Replaces `lr_statistic` with the scaled statistic
#'   and adds `scaling_correction` (each model's scaling correction) and
#'   `lr_scaling` (the scaling of the difference).
#' * `test = "vuong"`: Adds `vuong_regime`, `vuong_lr`, `vuong_lr_p`, `omega2`,
#'   `omega2_p`, `vuong_z`, and `vuong_p`. They are `NA` in the first row, and
#'   a p-value is `NA` where its reference does not apply.
#' @references
#' Lo, Y., Mendell, N. R., & Rubin, D. B. (2001). Testing the number of
#' components in a normal mixture. _Biometrika_, 88(3), 767-778.
#' \doi{10.1093/biomet/88.3.767}
#'
#' Vuong, Q. H. (1989). Likelihood ratio tests for model selection and
#' non-nested hypotheses. _Econometrica_, 57(2), 307-333. \doi{10.2307/1912557}
#'
#' Satorra, A., & Bentler, P. M. (2001). A scaled difference chi-square test
#' statistic for moment structure analysis. _Psychometrika_, 66(4), 507-514.
#' \doi{10.1007/BF02296192}
#' @seealso
#' [enumerate_classes()] and [bootstrap_lrt()]; [plot_criteria()] draws the
#' criteria of a comparison.
#' @examples
#' # Compare trajectory and random-intercept growth models for 60 students.
#' few_students <- subset(growth_scores, student <= 60)
#' trajectories <- mixture_regression(score ~ wave, few_students, n_classes = 2,
#'                                    id = "student", class_level = "group",
#'                                    seed = 1)
#' growth <- mixture_regression(score ~ wave, few_students, n_classes = 2,
#'                              id = "student", class_level = "group",
#'                              random = "intercept", n_starts = 3, seed = 1)
#' compare_models(trajectories = trajectories, growth = growth)
#'
#' # Candidates of an enumeration grid, by name, by class counts, or selected
#' grid <- enumerate_classes(subset(course_engagement, student <= 30),
#'                           c("browse", "lectures"), "student",
#'                           n_profiles = 2:3, n_group_classes = 1:2,
#'                           model = "VVI", n_starts = 2, seed = 1)
#' compare_models(grid, "profiles2_groups2", "profiles3_groups2")
#' compare_models(grid, c(2, 2), c(3, 2))
#' compare_models(grid, n_group_classes = 2)
#'
#' # A likelihood-ratio test of a covariance structure that varies by
#' # profile against a shared one.
#' shared <- lpa(faithful, c("eruptions", "waiting"), n_profiles = 2,
#'               model = "EEI", n_starts = 2, seed = 1)
#' varying <- lpa(faithful, c("eruptions", "waiting"), n_profiles = 2,
#'                model = "VVI", n_starts = 2, seed = 1)
#' compare_models(shared = shared, varying = varying, test = "lrt")
#' # Vuong's tests of the same pair, nested or not.
#' compare_models(shared = shared, varying = varying, test = "vuong")
#' @export
compare_models <- function(..., n_profiles = NULL, n_group_classes = NULL,
                           cutoff = 0.8, test = c("none", "lrt", "scaled_lrt", "vuong")) {
  fits <- list(...)
  expressions <- vapply(as.list(substitute(list(...)))[-1L], deparse1, character(1))
  labels <- names(fits) %||% rep("", length(fits))
  labels[!nzchar(labels)] <- expressions[!nzchar(labels)]
  # Before candidate filters were added these names were ordinary model
  # labels in `...`. A fit-valued control keeps that released meaning.
  controls <- list(n_profiles = n_profiles, n_group_classes = n_group_classes,
                    cutoff = cutoff, test = test)
  model_controls <- vapply(controls, function(value) {
    .latents_comparison_measurement_fit(value) ||
      inherits(value, c("latents_mixture_regression", "latents_growth_mixture"))
  }, logical(1))
  if (any(model_controls)) {
    restored <- controls[model_controls]
    # Expand forwarded dots before counting positions. Match against a
    # dots-only signature so named controls retain the caller's order.
    supplied <- as.list(match.call(definition = function(...) NULL,
                                   call = sys.call(), envir = parent.frame()))[-1L]
    supplied_names <- names(supplied) %||% rep("", length(supplied))
    positions <- c(which(!supplied_names %in% names(controls)),
                    match(names(restored), supplied_names))
    fits <- c(fits, restored)[order(positions)]
    labels <- c(labels, names(restored))[order(positions)]
    if (model_controls[["n_profiles"]]) n_profiles <- NULL
    if (model_controls[["n_group_classes"]]) n_group_classes <- NULL
    if (model_controls[["cutoff"]]) cutoff <- 0.8
    if (model_controls[["test"]]) test <- "none"
  }
  test <- .latents_match_arg(test, c("none", "lrt", "scaled_lrt", "vuong"), "test")
  .latents_require("`cutoff` must be a single number in (0, 1]" =
                     is.numeric(cutoff) && length(cutoff) == 1L && is.finite(cutoff) &&
                     cutoff > 0 && cutoff <= 1)
  tested <- function(table) {
    if (identical(test, "none")) return(table)
    if (identical(test, "vuong")) return(.latents_comparison_vuong(table))
    .latents_comparison_lrt(table, scaled = identical(test, "scaled_lrt"))
  }
  known_fits <- vapply(fits, inherits, logical(1),
                       c("multilpa_known_class", "multilpa_known_transitions",
                         "latents_known_mixture"))
  if (identical(test, "vuong") && any(known_fits)) {
    stop(errorCondition(paste(
      "`test = \"vuong\"` is not available for fits with known classes;",
      "use test = \"lrt\"."), class = "latents_unsupported_inference", call = NULL))
  }
  if (length(fits) >= 1L && inherits(fits[[1L]], c("latents_family_enumeration",
                                                    "latents_regression_enumeration"))) {
    stop(errorCondition(paste(
      if (inherits(fits[[1L]], "latents_family_enumeration")) "Group-class family"
      else "Mixture-regression", "grids are compared in their own table:",
      "as.data.frame(grid)."), class = "latents_bad_argument", call = NULL))
  }
  # A group-class family fit is a multilpa() fit, so the general refusal below
  # (which lists multilpa() among the accepted sources) misled.
  if (any(vapply(fits, inherits, logical(1), "multilpa_additive"))) {
    stop(errorCondition(paste(
      "Group-class family fits (multilpa(family = ...)) are compared through",
      "enumerate_classes(family = ...) and its table, as.data.frame(grid), or",
      "two at a time with bootstrap_lrt()."),
      class = "latents_bad_argument", call = NULL))
  }
  # Three-level fits (multilpa(cluster = )) have their own table, with the
  # classes of the three levels (R/three-level-methods.R).
  three_level <- vapply(fits, inherits, logical(1), "multilpa_three_level")
  if (any(three_level)) {
    if (!all(three_level)) {
      stop(errorCondition(paste(
        "A three-level model (multilpa(cluster = )) is compared with other",
        "three-level models only. A model without cluster classes is",
        "`n_cluster_classes = 1`."), class = "latents_bad_argument", call = NULL))
    }
    return(.three_level_compare(fits, labels, test))
  }
  if (length(fits) >= 1L && .latents_is_grid(fits[[1L]])) {
    return(tested(.multilpa_compare_candidates(fits[[1L]], fits[-1L], labels[-1L],
                                               n_profiles, n_group_classes, cutoff)))
  }
  if (!is.null(n_profiles) || !is.null(n_group_classes)) {
    stop(errorCondition(paste(
      "`n_profiles` and `n_group_classes` select candidates of an enumeration",
      "grid; pass the grid first."), class = "latents_bad_argument", call = NULL))
  }
  # Known-class mixture regressions likewise compare only with each other.
  known_mixture <- vapply(fits, inherits, logical(1), "latents_known_mixture")
  if (any(known_mixture)) {
    if (!all(known_mixture)) {
      stop(errorCondition(paste(
        "A fit with known classes includes the known classes' own likelihood,",
        "so it is compared only with other fits with the same known classes."),
        class = "latents_bad_argument", call = NULL))
    }
    return(.mixture_known_compare(fits, labels, test))
  }
  # So do transition models with known classes (lta() with `known_class`);
  # their known classes are part of the data the comparison checks.
  known_transitions <- vapply(fits, inherits, logical(1), "multilpa_known_transitions")
  if (any(known_transitions) && !all(known_transitions)) {
    stop(errorCondition(paste(
      "A fit with known classes includes the known classes' own likelihood,",
      "so it is compared only with other fits with the same known classes."),
      class = "latents_bad_argument", call = NULL))
  }
  # Known-class fits (lpa() or lca() with `known_class`) carry the known
  # classes' own likelihood, so they are compared with each other only.
  known <- vapply(fits, inherits, logical(1), "multilpa_known_class")
  if (any(known)) {
    if (identical(test, "scaled_lrt")) {
      stop(errorCondition(paste(
        "`test = \"scaled_lrt\"` is not available for fits with known classes;",
        "use test = \"lrt\"."), class = "latents_unsupported_inference", call = NULL))
    }
    if (!all(known)) {
      stop(errorCondition(paste(
        "A fit with known classes includes the known classes' own likelihood,",
        "so it is compared only with other fits with the same known classes."),
        class = "latents_bad_argument", call = NULL))
    }
    return(.latents_known_compare(fits, labels, test))
  }
  # Transition models with their own number of profiles at each occasion.
  if (length(fits) >= 2L &&
      all(vapply(fits, inherits, logical(1), "latents_occasion_profiles"))) {
    return(.lop_compare(fits, labels, test))
  }
  # Mixtures with one class variable per outcome.
  if (length(fits) >= 2L &&
      all(vapply(fits, inherits, logical(1), "latents_sequential_growth"))) {
    return(.gsq_compare(fits, labels, test))
  }
  if (length(fits) >= 2L &&
      all(vapply(fits, inherits, logical(1), "latents_fmm_two_level"))) {
    return(.ftl_compare(fits, labels, test))
  }
  # Factor mixtures with covariates, and of categorical indicators.
  if (length(fits) >= 2L &&
      (all(vapply(fits, inherits, logical(1), "latents_fmm_structural")) ||
       all(vapply(fits, inherits, logical(1), "latents_fmm_categorical")))) {
    return(.fmm_compare(fits, labels, test))
  }
  if (length(fits) >= 1L && all(vapply(fits, .latents_comparison_measurement_fit, logical(1)))) {
    return(tested(.multilpa_compare_fits(fits, labels, cutoff)))
  }
  if (any(vapply(fits, inherits, logical(1), "latents_joint_survival"))) {
    stop(errorCondition(paste(
      "`compare_models()` does not take a joint model of a trajectory and a time to",
      "an event. Compare joint models fitted to the same persons, with the same",
      "survival family, on the criteria of get_results(fit, \"fit\"); a Cox fit's",
      "criteria are not comparable with a parametric fit's."),
      class = "latents_bad_argument", call = NULL))
  }
  supported <- vapply(fits, function(fit) {
    inherits(fit, "latents_mixture_regression") || inherits(fit, "latents_growth_mixture")
  }, logical(1))
  if (length(fits) < 2L || !all(supported)) {
    stop(errorCondition(paste(
      "`compare_models()` takes an enumeration grid and two or more candidate",
      "keys, or two or more fits of one kind: from multilpa(), lpa(), lca() or",
      "get_candidate(), or from mixture_regression()."),
      class = "latents_bad_argument", call = NULL))
  }
  if (!identical(test, "none")) {
    stop(errorCondition(paste(
      "Likelihood-ratio tests compare profile, class and transition models; compare",
      "mixture regressions on their information criteria."),
      class = "latents_bad_argument", call = NULL))
  }
  if (anyDuplicated(labels)) {
    stop(errorCondition("Every model needs a distinct name.",
                        class = "latents_bad_argument", call = NULL))
  }
  signature <- function(fit) {
    spec <- fit$spec
    # A transformed outcome is the same data as the outcome (R/growth-link.R).
    list(y = fit$link$outcome %||% spec$y, trials = spec$trials, family = spec$family,
         categories = spec$category_levels, groups = spec$group_index,
         group_levels = spec$group_levels, clusters = spec$cluster_index,
         cluster_levels = spec$cluster_levels,
         weights = spec$sampling_weights, rows = spec$kept_rows,
         response = spec$response_name)
  }
  reference <- signature(fits[[1L]])
  same <- vapply(fits, function(fit) .latents_same_comparison_data(signature(fit), reference),
                 logical(1))
  if (!all(same)) {
    stop(errorCondition(sprintf(paste(
      "%s %s fitted to different data from %s: information criteria compare",
      "models only on the same outcome and observations."),
      paste(labels[!same], collapse = ", "), if (sum(!same) > 1L) "are" else "is",
      labels[1L]), class = "latents_incomparable_models", call = NULL))
  }
  rows <- lapply(seq_along(fits), function(i) {
    fit_row <- get_results(fits[[i]], "fit")
    data.frame(model = labels[i], n_classes = as.integer(fit_row$n_classes),
               random = .growth_random_description(fits[[i]]$spec),
               n_parameters = as.integer(fit_row$n_parameters),
               log_likelihood = fit_row$log_likelihood, aic = fit_row$aic,
               bic = fit_row$bic, sabic = fit_row$sabic, icl = fit_row$icl,
               entropy = fit_row$entropy, smallest_share = fit_row$smallest_share,
               converged = isTRUE(fit_row$converged), stringsAsFactors = FALSE)
  })
  table <- do.call(rbind, rows)
  table$delta_bic <- table$bic - min(table$bic)
  relative <- exp(-table$delta_bic / 2)
  table$bic_weight <- relative / sum(relative)
  table <- table[c("model", "n_classes", "random", "n_parameters", "log_likelihood",
                   "aic", "bic", "sabic", "icl", "entropy", "smallest_share",
                   "delta_bic", "bic_weight", "converged")]
  column <- .latents_column
  table <- .latents_table(table, title = "Model comparison", display = list(
    column("Model", "model", "text"), column("Classes", "n_classes", "integer"),
    column("Random", "random", "text"), column("k", "n_parameters", "integer"),
    column("LogLik", "log_likelihood"), column("BIC", "bic"),
    column(if (isTRUE(l10n_info()$`UTF-8`)) "\u0394BIC" else "dBIC", "delta_bic"), column("Weight", "bic_weight", "share"),
    column("Entropy", "entropy")))
  # No row is marked: delta_bic and bic_weight carry the evidence, and the
  # choice stays with the reader.
  attr(table, "models") <- stats::setNames(fits, labels)
  class(table) <- c("latents_comparison", class(table))
  table
}

#' @noRd
#' @export
plot.latents_comparison <-function(x, main = NULL, subtitle = NULL, ...) {
  .latents_warn_unused_arguments(
    list(...), "plot()",
    "Style the returned plot with ggplot2, for example `+ ggplot2::theme()`.")
  .gg_require()
  table <- as.data.frame(x)
  # Profile and class models report each criterion under the groups
  # convention, mixture regressions under one name.
  criteria <- c(aic = "AIC", bic = "BIC", bic_groups = "BIC", sabic = "SABIC",
                sabic_groups = "SABIC")
  criteria <- criteria[names(criteria) %in% names(table)]
  long <- do.call(rbind, lapply(names(criteria), function(column) {
    data.frame(model = factor(table$model, levels = table$model),
               criterion = factor(criteria[[column]], levels = unname(criteria)),
               value = table[[column]], stringsAsFactors = FALSE)
  }))
  ggplot2::ggplot(long, ggplot2::aes(model, value, group = criterion,
                                     colour = criterion, shape = criterion)) +
    ggplot2::geom_line(linewidth = 0.6) +
    ggplot2::geom_point(size = 2.6) +
    ggplot2::scale_colour_manual(values = .gg_okabe_ito[c(1L, 4L, 3L)]) +
    ggplot2::scale_shape_manual(values = c(16L, 17L, 15L)) +
    ggplot2::labs(x = NULL, y = "Information criterion (lower is better)") +
    .gg_theme() + .gg_top_legend() +
    .gg_titles(main, subtitle, "Model comparison",
               "Each criterion across the compared models")
}

#' Compare candidates of an enumeration grid
#'
#' Candidates are named one by one (names or class counts), or chosen by
#' class counts with `n_profiles` and `n_group_classes`; naming none compares
#' every candidate. A named candidate whose fit failed is an error; one that
#' a selection takes in is left out, with a message saying so.
#'
#' @param grid A `multilpa_enumeration` or `latents_transition_enumeration`.
#' @param chosen The candidates as `compare_models()` received them.
#' @param labels Their names, where the caller named them.
#' @param n_profiles,n_group_classes Class counts to select, or `NULL`.
#' @param cutoff The AvePP cutoff.
#' @return The comparison table.
#' @noRd
.multilpa_compare_candidates <- function(grid, chosen, labels, n_profiles,
                                         n_group_classes, cutoff) {
  names <- .latents_candidate_names(grid)
  table <- .subset2(grid, "table")
  if (length(chosen) > 0L) {
    if (!is.null(n_profiles) || !is.null(n_group_classes)) {
      stop(errorCondition(paste(
        "Name the candidates, or select them with `n_profiles` and",
        "`n_group_classes`, not both."),
        class = "latents_bad_argument", call = NULL))
    }
    rows <- vapply(chosen, function(candidate) .latents_candidate_row(grid, candidate),
                   integer(1L))
    fits <- lapply(rows, function(at) .latents_candidate_at(grid, at))
    given <- nzchar(names(chosen) %||% rep("", length(chosen)))
    labels <- ifelse(given, labels, names[rows])
  } else {
    counts <- function(value) {
      is.null(value) || (is.numeric(value) && length(value) >= 1L &&
                           all(is.finite(value)) && all(value >= 1) &&
                           all(value == floor(value)))
    }
    if (!counts(n_profiles) || !counts(n_group_classes)) {
      stop(errorCondition(paste(
        "`n_profiles` and `n_group_classes` must be NULL or positive whole",
        "numbers."), class = "latents_bad_argument", call = NULL))
    }
    rows <- which((is.null(n_profiles) | table$n_profiles %in% n_profiles) &
                    (is.null(n_group_classes) |
                       table$n_group_classes %in% n_group_classes))
    if (length(rows) == 0L) {
      stop(errorCondition(sprintf(
        "No candidate matches that selection. The grid has %s.",
        paste(sprintf("\"%s\"", names), collapse = ", ")),
        class = "latents_unknown_candidate", call = NULL))
    }
    failed <- rows[vapply(rows, function(at) is.null(.subset2(grid, "fits")[[at]]),
                          logical(1L))]
    if (length(failed) > 0L) {
      message(sprintf("Left out %s, which could not be fitted.",
                      paste(sprintf("\"%s\"", names[failed]), collapse = ", ")))
    }
    rows <- setdiff(rows, failed)
    fits <- lapply(rows, function(at) .subset2(grid, "fits")[[at]])
    labels <- names[rows]
  }
  if (length(fits) < 2L) {
    stop(errorCondition(sprintf(paste(
      "A comparison needs two or more fitted candidates; this one has %d.",
      "The grid has %s."), length(fits),
      paste(sprintf("\"%s\"", names), collapse = ", ")),
      class = "latents_bad_argument", call = NULL))
  }
  .multilpa_compare_fits(fits, labels, cutoff)
}

#' Compare profile and class models fitted to the same data
#'
#' @param fits Fitted models of class `multilpa`.
#' @param labels Their row labels.
#' @param cutoff The AvePP cutoff.
#' @return The comparison table.
#' @noRd
.multilpa_compare_fits <- function(fits, labels, cutoff) {
  if (length(fits) < 2L) {
    stop(errorCondition("`compare_models()` needs two or more fits.",
                        class = "latents_bad_argument", call = NULL))
  }
  if (anyDuplicated(labels)) {
    stop(errorCondition("Every model needs a distinct name.",
                        class = "latents_bad_argument", call = NULL))
  }
  # The data a likelihood is computed on: the same units in the same groups
  # with the same indicator values.
  signature <- .latents_comparison_signature
  reference <- signature(fits[[1L]])
  same <- vapply(fits, function(fit) .latents_same_comparison_data(signature(fit), reference),
                 logical(1))
  if (!all(same)) {
    stop(errorCondition(sprintf(paste(
      "%s %s fitted to different data from %s: information criteria compare",
      "models only on the same indicators and observations."),
      paste(labels[!same], collapse = ", "), if (sum(!same) > 1L) "are" else "is",
      labels[1L]), class = "latents_incomparable_models", call = NULL))
  }
  statistics <- c("min", "max", "mean", "below")
  parameter_counts <- .latents_comparison_counts(fits)
  rows <- lapply(seq_along(fits), function(i) {
    fit <- fits[[i]]
    level_summary <- function(level, prefix) {
      values <- .multilpa_level_avepp(fit, level, cutoff)
      columns <- as.data.frame(as.list(stats::setNames(values,
                                                       paste0(prefix, statistics))))
      columns[[paste0(prefix, "below")]] <- as.integer(values[["below"]])
      columns
    }
    diagnostic <- .latents_comparison_diagnostic_view(fit)
    diagnostic$n_parameters <- parameter_counts[[i]]
    # Shares are of the rows the fit counts (see `drop_empty`), with the
    # weights of those rows.
    counted <- .multilpa_classified_posteriors(diagnostic)
    weights <- .multilpa_level_weights(diagnostic, "individuals", nrow(counted)) %||% 1
    counts <- fit$effective_profile_counts %||%
      colSums(counted[, seq_len(ncol(fit$subject_posteriors)), drop = FALSE] * weights)
    # Noise is outside the Gaussian profiles, but still occupies sample mass.
    # Profile shares are relative to all classified observations, not to the
    # Gaussian portion alone.
    total <- sum(counted * weights)
    shares <- counts / total
    cbind(
      data.frame(model = labels[i], n_profiles = as.integer(fit$n_profiles),
                 n_group_classes = as.integer(fit$n_group_classes %||% 1L),
                 structure = if (length(.multilpa_continuous_names(fit)) == 0L)
                   NA_character_ else .latents_comparison_structure(fit),
                 n_parameters = as.integer(parameter_counts[[i]]),
                 log_likelihood = fit$log_likelihood, stringsAsFactors = FALSE),
      .multilpa_enumeration_indices(diagnostic),
      data.frame(profile_entropy = .multilpa_level_relative_entropy(fit, "individuals"),
                 group_entropy = .multilpa_level_relative_entropy(fit, "groups")),
      level_summary("individuals", "avepp_"),
      level_summary("groups", "group_avepp_"),
      data.frame(smallest_share = if (length(shares) == 0L) NA_real_ else min(shares),
                 converged = isTRUE(fit$converged),
                 n_best_replicated = fit$n_best_replicated %||% NA_integer_))
  })
  table <- do.call(rbind, rows)
  table$delta_bic <- table$bic_groups - min(table$bic_groups)
  relative <- exp(-table$delta_bic / 2)
  table$bic_weight <- relative / sum(relative)
  table <- .latents_compare_boundary(table, fits)
  column <- .latents_column
  delta <- if (isTRUE(l10n_info()$`UTF-8`)) "\u0394BIC" else "dBIC"
  # The printed view names latent classes as classes, and leaves out the
  # group columns when no model compared has group classes; the table itself
  # keeps every column.
  latent_class <- all(vapply(fits, function(fit)
    length(.multilpa_continuous_names(fit)) == 0L, logical(1)))
  grouped <- any(table$n_group_classes > 1L)
  counted <- !isTRUE(all.equal(parameter_counts, vapply(fits, function(fit)
    as.numeric(fit$n_parameters), numeric(1))))
  title <- if (counted) "Model comparison, counting the held measurement parameters"
  else "Model comparison"
  table <- .latents_table(table, title = title, display = c(
    list(column("Model", "model", "text"),
         column(if (latent_class) "Classes" else "Profiles", "n_profiles",
                "integer")),
    if (grouped) list(column("Group classes", "n_group_classes", "integer")),
    list(column("k", "n_parameters", "integer"), column("LogLik", "log_likelihood"),
         column("BIC", "bic_groups"), column(delta, "delta_bic"),
         column("Weight", "bic_weight", "share"),
         column("ICL", "icl_individual"), column("Entropy", "profile_entropy"),
         column("Min AvePP", "avepp_min"),
         column(sprintf("< %g", cutoff), "avepp_below", "integer")),
    if (grouped) list(column("Group entropy", "group_entropy"),
                      column("Group min AvePP", "group_avepp_min"))))
  # No row is marked: delta_bic and bic_weight carry the evidence, and the
  # choice stays with the reader.
  attr(table, "models") <- stats::setNames(fits, labels)
  class(table) <- c("latents_comparison", class(table))
  table
}

#' The parameter count each fit is compared on
#'
#' A held measurement is a constant of the likelihood only among fits that all
#' hold the same one, which are compared on the parameters they estimate.
#' Against any other fit that measurement was estimated somewhere, so every
#' fit is charged for its measurement parameters. Without this a staged fit
#' pays for its second stage alone and wins any comparison with a joint fit.
#'
#' @param fits The fitted models compared.
#' @return A numeric vector of counts, one per fit.
#' @noRd
.latents_comparison_counts <- function(fits) {
  stored <- vapply(fits, function(fit) as.numeric(fit$n_parameters), numeric(1))
  held <- lapply(fits, function(fit) sort(fit$fixed %||% character()))
  if (all(lengths(held) == 0L)) return(stored)
  blocks <- list(means = "means", variances = c("variances", "covariances"),
                 response_probabilities = "response_probabilities")
  held_values <- function(fit) {
    fit[unlist(blocks[intersect(names(blocks), fit$fixed)], use.names = FALSE)]
  }
  reference <- held_values(fits[[1L]])
  same <- all(vapply(held, identical, logical(1), held[[1L]])) &&
    all(vapply(fits, function(fit) isTRUE(all.equal(held_values(fit), reference)),
               logical(1)))
  if (same) return(stored)
  vapply(fits, function(fit)
    as.numeric(fit$n_parameters_with_measurement %||% fit$n_parameters), numeric(1))
}

#' The model behind one row of a comparison
#'
#' @param x A `latents_comparison`.
#' @param label The row's `model` label.
#' @return The fitted model.
#' @noRd
.latents_compared_model <- function(x, label) {
  if (missing(label)) {
    stop(errorCondition(paste(
      "Name the row: get_candidate(comparison, \"<model>\"), as the",
      "comparison's `model` column shows it."),
      class = "latents_bad_argument", call = NULL))
  }
  models <- attr(x, "models")
  if (is.null(models)) {
    stop(errorCondition(paste(
      "This comparison carries no models: it was made by an earlier version,",
      "or rows were taken out of it. Compare the models again."),
      class = "latents_incomplete_fit", call = NULL))
  }
  # Rows taken out of the comparison take their models with them.
  present <- intersect(names(models), x$model)
  if (!is.character(label) || length(label) != 1L || is.na(label) ||
      !label %in% present) {
    stop(errorCondition(sprintf(
      "%s is not a model of this comparison. It has %s.", deparse1(label),
      paste(sprintf("\"%s\"", present), collapse = ", ")),
      class = "latents_unknown_candidate", call = NULL))
  }
  models[[label]]
}

#' Per-class classification quality of every compared model
#'
#' @param x A `latents_comparison` of profile or class models.
#' @return One row per model, level and class: `model`, then a fit's
#'   `"classification"` columns and that level's `relative_entropy`.
#' @noRd
.latents_comparison_classification <- function(x) {
  models <- attr(x, "models")
  if (is.null(models)) {
    stop(errorCondition(paste(
      "This comparison carries no models: it was made by an earlier version,",
      "or rows were taken out of it. Compare the models again."),
      class = "latents_incomplete_fit", call = NULL))
  }
  # Subsetting and reordering data frames keeps attributes. Read only the
  # models whose rows remain, in their current order.
  models <- models[x$model[x$model %in% names(models)]]
  supported <- vapply(models, .latents_comparison_measurement_fit, logical(1))
  if (!all(supported)) {
    stop(errorCondition(paste(
      "Per-class classification is reported for profile, class and transition",
      "models; a mixture regression reports its own:",
      "get_results(fit, \"classification\")."),
      class = "latents_bad_argument", call = NULL))
  }
  rows <- lapply(names(models), function(label) {
    quality <- .multilpa_informative_classification(
      .latents_comparison_diagnostic_view(models[[label]]))
    cbind(data.frame(model = rep(label, nrow(quality))), quality)
  })
  if (length(rows) == 0L) {
    empty <- .multilpa_enumeration_classification(
      structure(list(fits = list()), class = "multilpa_enumeration"))
    empty[c("candidate", "n_profiles", "n_group_classes", "model")] <- NULL
    return(cbind(data.frame(model = character()), empty))
  }
  result <- do.call(rbind, rows)
  row.names(result) <- NULL
  result
}

#' Measurement families that share a model-comparison table
#' @noRd
.latents_comparison_measurement_fit <- function(x) {
  inherits(x, c("multilpa", "multilpa_covariates", "multilpa_transitions", "multilpa_lta"))
}

#' Posterior and likelihood fields for the shared diagnostic formulas
#'
#' General transitions store these fields under the same meaning as the
#' homogeneous engine. This private read-only view contains only diagnostic
#' inputs; it is never returned as a fitted model or used for inference.
#' @noRd
.latents_comparison_diagnostic_view <- function(fit) {
  if (!inherits(fit, "multilpa_lta")) return(fit)
  fields <- c("n_parameters", "log_likelihood", "n_groups", "n_observations",
              "n_informative", "informative", "n_informative_groups", "drop_empty",
              "subject_posteriors", "group_posteriors",
              "sampling_weights", "weights", "group_index")
  structure(fit[intersect(fields, names(fit))], class = "multilpa_transitions")
}

#' Covariance code even for families that store only the older switches
#' @noRd
.latents_comparison_structure <- function(fit) {
  if (!is.null(fit$covariance_pattern)) return(.latents_pattern_label(fit))
  fit$covariance_structure %||% .multilpa_resolve_structure(
    fit$variance_model %||% "varying", fit$covariance_model %||% "diagonal")
}

#' Compare data signatures, allowing only weight-normalization roundoff
#' @param candidate,reference Lists with fitting data and normalized weights.
#' @return One logical value; outcomes and other data must agree exactly.
#' @noRd
.latents_same_comparison_data <- function(candidate, reference) {
  stopifnot(is.list(candidate), is.list(reference))
  weights <- isTRUE(all.equal(candidate$weights, reference$weights, tolerance = 1e-12))
  indicators <- isTRUE(all.equal(candidate$indicators, reference$indicators, tolerance = 0))
  forward_matches <- function(centered, raw) {
    !is.null(centered$indicator_centers) && is.matrix(raw$indicators) &&
      identical(dim(raw$indicators), dim(centered$centered_indicators)) &&
      ncol(raw$indicators) == length(centered$indicator_centers) &&
      isTRUE(all.equal(sweep(raw$indicators, 2L, centered$indicator_centers, "-"),
                         centered$centered_indicators, tolerance = 0))
  }
  if (!indicators) {
    # The general LTA engine stores centered rows; adding its centers back
    # may round. Prove identity by the exact original forward subtraction,
    # rather than granting a numeric tolerance to outcomes at large origins.
    indicators <- forward_matches(candidate, reference) || forward_matches(reference, candidate)
  }
  candidate$weights <- NULL
  reference$weights <- NULL
  candidate[c("indicators", "indicator_centers", "centered_indicators")] <- NULL
  reference[c("indicators", "indicator_centers", "centered_indicators")] <- NULL
  weights && indicators && isTRUE(all.equal(candidate, reference, tolerance = 0))
}

#' Original observations, their coding and the transformation the model used
#' @noRd
.latents_comparison_signature <- function(fit) {
  # A partial-invariance fit is fitted on one copy per occasion of the
  # indicators it measures afresh; its data are the indicators as supplied,
  # which it keeps exactly (`.lta_record_options()`).
  partial <- fit$partial_original
  general <- inherits(fit, "multilpa_lta") && is.null(partial)
  raw <- if (!is.null(partial)) partial$x else
    if (general) sweep(fit$x, 2L, fit$centers, "+") else
    .multilpa_uncentered_indicators(fit)
  # Engines use different storage types for an absent Gaussian block.
  if (!is.null(raw) && ncol(raw) == 0L) raw <- NULL
  # Row names label the caller's frame, not the data, and the engines keep
  # them on some stored matrices and not on others: an exact comparison of
  # the values must not fail on the labels alone.
  if (!is.null(raw)) rownames(raw) <- NULL
  centered <- if (general) fit$x else NULL
  if (!is.null(centered)) rownames(centered) <- NULL
  # Discrete responses as their labels, item by item, whatever model they
  # entered: a model that pairs two items jointly, or treats an item as
  # ordinal rather than nominal, is fitted to the same data as one that does
  # not. Counts stay apart, because a count model is not one of the discrete
  # response models these compare.
  responses <- .latents_comparison_responses(fit)
  list(vars = fit$original_vars %||% fit$vars,
       id = if (isTRUE(fit$single_level)) NULL else fit$id,
       groups = as.character(fit$group_values %||% fit$group_ids),
       group_index = fit$group_index, indicators = raw,
       indicator_centers = if (general) fit$centers else NULL,
       centered_indicators = centered,
       discrete = responses$discrete, count = responses$count,
       weights = unname(fit$sampling_weights), time = fit$time_values,
       centering = fit$centering %||% "none",
       scaling = fit$scaling %||% "none",
       drop_empty = fit$drop_empty %||% TRUE,
       known_class = if (inherits(fit, "multilpa_known_transitions"))
         fit$known_class[c("levels", "index")])
}

#' The discrete and count responses of a fit, as the comparison sees them
#'
#' Nominal (`categorical`) and ordinal items are the same observed responses
#' modelled two ways, so both are reduced to one character vector of labels
#' per item, in item-name order. Counts are kept as numbers in their own slot.
#'
#' @param fit A fitted profile, class or transition model.
#' @return A list with `discrete` (a named list of character vectors) and
#'   `count` (a named list of numeric vectors), each `NULL` when the fit has
#'   none.
#' @noRd
.latents_comparison_responses <- function(fit) {
  categorical <- if (!is.null(fit$partial_original)) fit$partial_original$labels else
    .latents_categorical_labels(fit)
  nominal <- if (is.null(categorical)) list() else
    stats::setNames(lapply(seq_len(ncol(categorical)), function(column) {
      unname(as.character(categorical[, column]))
    }), colnames(categorical))
  extra <- .latents_draw_extra_columns(fit$extra_data)
  ordinal <- lapply(Filter(is.factor, extra), as.character)
  count <- Filter(Negate(is.factor), extra)
  discrete <- c(nominal, ordinal)
  stopifnot("an item is either nominal or ordinal, not both" =
              !anyDuplicated(names(discrete)))
  list(discrete = if (length(discrete) == 0L) NULL else
         discrete[order(names(discrete), method = "radix")],
       count = if (length(count) == 0L) NULL else count)
}

#' Compare fits whose numbers of classes are several numbers
#'
#' Models with one class variable per occasion or outcome are compared on
#' their information criteria.
#' @param fits A list of fits of one kind.
#' @param labels Their names.
#' @param test The `test` argument of [compare_models()]; only `"none"`.
#' @param signatures For each fit, the data its likelihood was computed on.
#' @param heading The printed heading of the numbers of classes.
#' @param describe A function of a fit returning one row: the numbers of
#'   classes first, then `n_parameters`, `log_likelihood`, `aic`, `bic`,
#'   `entropy`, `smallest_share`, `converged` and `n_best_replicated`.
#' @return A `latents_comparison` table, one row per fit.
#' @noRd
.latents_compare_by_criteria <- function(fits, labels, test, signatures, heading, describe) {
  if (!identical(test, "none")) {
    stop(errorCondition(paste(
      "Likelihood-ratio tests are not available for models with several class",
      "variables; compare them on their information criteria (`test = \"none\"`)."),
      class = "latents_bad_argument", call = NULL))
  }
  if (anyDuplicated(labels)) {
    stop(errorCondition("Every model needs a distinct name.", class = "latents_bad_argument",
                        call = NULL))
  }
  same <- vapply(signatures, identical, logical(1), signatures[[1L]])
  if (!all(same)) {
    stop(errorCondition(sprintf(paste(
      "%s %s fitted to different data from %s: information criteria compare models only",
      "on the same indicators and observations."), paste(labels[!same], collapse = ", "),
      if (sum(!same) > 1L) "are" else "is", labels[[1L]]),
      class = "latents_incomparable_models", call = NULL))
  }
  table <- cbind(model = labels, do.call(rbind, unname(lapply(fits, describe))))
  table$delta_bic <- table$bic - min(table$bic)
  relative <- exp(-table$delta_bic / 2)
  table$bic_weight <- relative / sum(relative)
  table <- .latents_compare_boundary(table, fits)
  column <- .latents_column
  table <- .latents_table(table, title = "Model comparison", display = list(
    column("Model", "model", "text"), column(heading, names(table)[[2L]], "text"),
    column("k", "n_parameters", "integer"), column("LogLik", "log_likelihood"),
    column("BIC", "bic"),
    column(if (isTRUE(l10n_info()$`UTF-8`)) "\u0394BIC" else "dBIC", "delta_bic"),
    column("Weight", "bic_weight", "share"), column("Lowest entropy", "entropy")))
  attr(table, "models") <- stats::setNames(fits, labels)
  class(table) <- c("latents_comparison", class(table))
  table
}
