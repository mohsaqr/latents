# Comparing fitted models on the same data, in one call.

utils::globalVariables(c("model", "criterion", "value"))

#' Compare the fit, classification and convergence of several fitted models in
#' one table
#'
#' @description
#' `compare_models()` returns one table of the fit, complexity, classification
#' and convergence of several models fitted to the same data: separately fitted
#' models, or candidates of an enumeration grid. Each row holds one model's
#' number of parameters, log likelihood, information criteria, entropy, average
#' posterior probabilities and smallest class share. BIC differences give each
#' model's distance from the smallest BIC among those compared, and the Schwarz
#' weights `exp(-delta_bic / 2)`, normalised over them, give relative support.
#' The function does not select a model: a lower criterion favours a model among
#' those compared and says nothing about absolute fit.
#'
#' @param ... The models to compare, in one of three forms:
#'   * an enumeration grid from [enumerate_classes()], [enumerate_lpa()] or
#'     [enumerate_lca()], followed by the candidates to compare (none for
#'     all); see *Choosing candidates*;
#'   * two or more fits from [lpa()], [lca()], [multilpa()], [multilca()]
#'     (with or without membership covariates), [lta()] or
#'     [get_candidate()];
#'   * two or more fits from [mixture_regression()], with or without
#'     `random`.
#'
#'   The two kinds of fit cannot be mixed in one call. Named fits are
#'   labelled by their names, unnamed ones by their expression, candidates
#'   by their candidate name; labels must be distinct. Additive, dispersion
#'   and cross-level fits of [multilpa()] are refused
#'   (`latents_bad_argument`).
#' @param n_profiles,n_group_classes With a grid, the class counts of the
#'   candidates to compare; `NULL` (default) takes every count. Candidates
#'   whose fit failed are left out, with a message. Without a grid they
#'   raise `latents_bad_argument`.
#' @param cutoff For profile and class models, the average posterior
#'   probability below which a class is counted in `avepp_below` and
#'   `group_avepp_below` (default 0.8; a number above 0 and at most 1). Not
#'   used for mixture regressions.
#' @param test Whether the models are also tested against each other:
#'   * `"none"` (default): the comparison table alone;
#'   * `"lrt"`: adds a likelihood-ratio test of each model against the one
#'     in the row before it (`lr_statistic`, `lr_df`, `lr_p_value`), for
#'     nested profile, class and transition models. See *Likelihood-ratio
#'     tests*;
#'   * `"scaled_lrt"`: the same test scaled for clustered groups, sampling
#'     weights and misspecification, as Mplus's MLR difference test, for
#'     profile and class models without covariates. See *Scaled tests*.
#'   * `"vuong"`: Vuong's tests of each model against the one in the row
#'     before it, nested or not, for profile and class models without
#'     membership covariates. See *Vuong tests*.
#'
#' @return A data frame of class `latents_comparison` (also a
#'   `latents_table`, which prints as a formatted table), one row per model,
#'   in the order given. `plot()` draws its information criteria, and
#'   `get_candidate(comparison, "<model>")` returns the fitted model of a
#'   row.
#'
#'   For profile, class and transition models the columns are `model` (the
#'   label), `n_profiles` (classes, for a class model), `n_group_classes`,
#'   `structure` (the covariance structure, `NA` without continuous
#'   indicators), `n_parameters` (see *Held measurement*),
#'   `log_likelihood`; the information criteria `aic`, `kic`, `aic3`, and `bic`,
#'   `sabic`, `caic`, `awe`, `icl` and `clc`, each of these six in two
#'   columns, `_groups` (the number of groups as the sample size) and
#'   `_individual` (the number of rows); `profile_entropy`,
#'   `group_entropy`; `avepp_min`, `avepp_max`, `avepp_mean` (the smallest,
#'   largest and mean average posterior probability of the profiles) and
#'   `avepp_below` (the number of profiles below `cutoff`), and the same
#'   four prefixed `group_` for the group classes; `smallest_share` (the
#'   smallest estimated profile share), `converged`, `n_best_replicated`
#'   (the starts that reached the best log likelihood), `delta_bic` and
#'   `bic_weight` (on `bic_groups`, the BIC that counts groups as the
#'   independent units; the ordinary BIC for single-level models). A
#'   comparison with a factor mixture ([fmm()]) ends with `boundary`: whether
#'   a parameter of the model is at the edge of its range, such as a unique
#'   variance of zero.
#'
#'   For mixture regressions: `model`, `n_classes`, `random` (the
#'   random-effects specification, `"none"` without one), `n_parameters`,
#'   `log_likelihood`, `aic`, `bic`, `sabic`, `icl`, `entropy`,
#'   `smallest_share`, `delta_bic`, `bic_weight` and `converged`.
#'
#'   With `test = "lrt"`, also `lr_statistic`, `lr_df` and `lr_p_value`,
#'   `NA` in the first row. With `test = "scaled_lrt"`, `lr_statistic` is
#'   the scaled statistic, and `scaling_correction` (each model's MLR scaling
#'   correction) and `lr_scaling` (the difference scaling) are added. With
#'   `test = "vuong"`, also `vuong_regime` (which of Vuong's references
#'   applies: `"nested"`, `"class_count"`, `"overlapping"` or
#'   `"non_nested"`; see *Vuong tests*), `vuong_lr` (twice the
#'   log-likelihood difference of the model over the row before it),
#'   `vuong_lr_p`, `omega2` (the variance of the unit log-likelihood
#'   differences), `omega2_p`, `vuong_z` and `vuong_p`, `NA` in the first
#'   row; a p-value is `NA` where its reference does not apply.
#'
#'   Errors: `latents_bad_argument` for fewer than two models, models of
#'   mixed or unsupported kinds, duplicated labels, a group-class family fit
#'   or grid, a mixture-regression grid, or `test = "lrt"` on mixture
#'   regressions (the family and regression grids have their own tables,
#'   `as.data.frame(grid)`); `latents_incomparable_models` for fits to
#'   different data; under `test = "lrt"`, `latents_bad_nesting` for
#'   models that are not nested, `latents_singular_restriction` for a
#'   singular restriction (also a null whose constraints make its profiles
#'   identical) and `latents_bad_argument` for a fit with `strata` or `fpc`;
#'   and under `test = "scaled_lrt"` also
#'   `latents_unsupported_inference` for a model without a scaling
#'   correction (covariate, transition and known-class fits) and
#'   `latents_incomparable_models` for fits with different sampling
#'   designs; under
#'   `test = "vuong"`, `latents_unsupported_inference` for known-class,
#'   membership-covariate and transition fits,
#'   `latents_unsupported_weights`, `latents_unsupported_prior` and the
#'   noise refusal for fits Vuong's references do not cover,
#'   `latents_boundary_fit` for a fit with an estimate at the edge of its
#'   range,
#'   `latents_no_converge` for an unconverged fit and
#'   `latents_incomparable_models` for fits to different units.
#'   [latents-conditions] describes each class. The
#'   criteria compare the
#'   models with each other; a final choice also needs the estimation to be
#'   stable and the classes to mean something.
#'
#' @section Held measurement:
#' Fits that hold the same measurement ([fit_staged()], `fixed`) are compared
#' on the parameters they estimate. In any other comparison, such as a staged
#' fit against a jointly estimated one, every criterion and `n_parameters`
#' count the measurement parameters too, and the table's title says so. Such
#' a comparison is descriptive, since staged estimates do not maximise the
#' joint likelihood.
#'
#' @section Choosing candidates:
#' Candidates of a grid are named as its `candidate` column shows them
#' (`compare_models(grid, "profiles3_groups4", "profiles3_groups5")`), by
#' class counts (`compare_models(grid, c(3, 4), c(3, 5))`, a single number
#' meaning one group class), or through `n_profiles` and `n_group_classes`
#' (`compare_models(grid, n_profiles = 3)` compares every candidate with
#' three profiles). Latent class grids work the same way with `classes` in
#' the names.
#'
#' @section Likelihood-ratio tests:
#' With `test = "lrt"`, each model is tested against the model in the row
#' before it, as `stats::anova()` does: `lr_statistic` is twice the
#' difference in log likelihoods, `lr_df` the difference in free parameters
#' and `lr_p_value` the upper chi-square tail. List the models
#' from the most restricted to the most general. Two models are nested when
#' they share indicators, coding, estimation settings and numbers of
#' profiles and group classes, and the first only restricts the second: a
#' covariance structure restricted letter by letter (EEI within VVI or EEE,
#' both within VVV), `local_dependence` pairs within more pairs or a full
#' covariance, a pair dependent in fewer classes, fewer direct effects or membership covariates, profile
#' slopes shared across group classes, count dispersions shared across
#' profiles, and for [lta()] fits also invariant within occasion-specific
#' measurement, homogeneous within occasion-specific transitions, first
#' within second order, fewer transition or initial covariates. A covariate
#' both models use must enter both with the same values (or an affine
#' recoding).
#'
#' Nesting is not enough: the restriction must also be regular. A spherical
#' structure (EII, VII) within EVE, VVE, EEV or VEV is singular, because the
#' orientation those structures add has no value when every profile is
#' spherical; such pairs are refused, so compare them on the
#' criteria. A different number of profiles or group classes, or a stayer
#' class, puts the null on the boundary of the parameter space, where the
#' chi-square reference does not hold either: those comparisons are refused
#' and belong to [bootstrap_lrt()] (or, for class counts,
#' `get_results(grid, "lmr")`). Fits with sampling weights, a prior or a
#' noise component, and mixture regressions, are refused under
#' `test = "lrt"`.
#'
#' @section Scaled tests:
#' The test above assumes independent groups and a correct model within
#' them. `test = "scaled_lrt"` drops the second assumption, as Mplus's MLR
#' does: the statistic is divided by `cd = (p0 c0 - p1 c1) / (p0 - p1)`, where
#' `p0`, `p1` are the free parameters and `c0`, `c1` the scaling corrections
#' of the restricted and the larger model (Satorra and Bentler, 2001). Each
#' correction compares the robust sandwich over the groups with the observed
#' information, as Mplus prints it: with the small-sample factor `G / (G - 1)`
#' for clustered rows (its `TYPE = COMPLEX`), without it otherwise. The
#' groups are the clusters: every row for [lpa()] and [lca()], the `id` units
#' for [multilpa()] and [multilca()], so rows nested in clusters are tested
#' through `multilpa(id = cluster, n_group_classes = 1)`. Weighted fits are
#' accepted. When the restricted model fits the data badly or the sample is
#' small, `cd` can be zero or negative; that row is then `NA`
#' (`latents_negative_scaling`). The fits must also pass
#' [parameter_inference()]: converged, no parameter at a bound, and more
#' groups than parameters.
#'
#' @section Vuong tests:
#' `test = "vuong"` compares each model with the one in the row before it
#' through the unit contributions to their log likelihoods, `d_i`, as Latent
#' GOLD's `Vuong` output does, in three ways (Vuong, 1989). `vuong_lr`
#' (`2 sum(d_i)`) is referred to a weighted sum of chi-squares whose weights
#' are the eigenvalues of Vuong's `W` (the robust likelihood-ratio test, the
#' VLMR test of Lo, Mendell and Rubin (2001) for nested class counts):
#' `vuong_lr_p` is its upper tail. `omega2`, the variance of the `d_i`,
#' tests whether the models can be told apart at all: `n * omega2` is
#' referred to the weighted sum with the squared eigenvalues (`omega2_p`). For
#' models that are distinguishable and not nested, `vuong_z = sqrt(n)
#' mean(d_i) / sqrt(omega2)` is standard normal when both fit equally well;
#' `vuong_p` is its upper tail, small when the model fits better than the
#' one before it.
#'
#' Which of these references holds depends on how the two models relate,
#' named in `vuong_regime` (Vuong's sequential procedure), and only its
#' p-values are given: `"nested"` (the same class counts, one model a
#' restriction of the other, as for `test = "lrt"`): `vuong_lr_p` alone,
#' with `LR` taken from the restricted model to the general one in either
#' row order; `"class_count"` (different class counts, the smaller model's
#' measurement a restriction of the larger's): `vuong_lr_p` alone, the VLMR
#' approximation, not an exact reference, since the null lies on the
#' boundary; otherwise (and always for a factor mixture model) the
#' distinguishability test decides, at the 5%
#' level: `"overlapping"` when it does not reject (the data cannot tell the
#' models apart; `vuong_lr_p` and `omega2_p`, the two tests of that
#' hypothesis, and no z test), `"non_nested"` when it does (`vuong_p` as
#' well). The tests need per-unit scores and the observed
#' information of both fits (see [parameter_inference()]), which profile and
#' class models without membership covariates have; fits with
#' sampling weights, a prior or a noise component are refused.
#'
#' @references
#' Lo, Y., Mendell, N. R., & Rubin, D. B. (2001). Testing the number of
#' components in a normal mixture. *Biometrika*, 88(3), 767-778.
#' \doi{10.1093/biomet/88.3.767}
#'
#' Vuong, Q. H. (1989). Likelihood ratio tests for model selection and
#' non-nested hypotheses. *Econometrica*, 57(2), 307-333.
#' \doi{10.2307/1912557}
#'
#' Satorra, A., & Bentler, P. M. (2001). A scaled difference chi-square test
#' statistic for moment structure analysis. *Psychometrika*, 66(4), 507-514.
#' \doi{10.1007/BF02296192}
#'
#' @seealso [enumerate_classes()] and [bootstrap_lrt()]; [plot_criteria()]
#'   draws the criteria of a comparison.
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
