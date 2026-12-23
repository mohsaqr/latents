#' Posteriors and modal assignments at a chosen level
#'
#' Only the classified units: rows with at least one observed indicator, and
#' groups with at least one such row, as for entropy, the average posteriors
#' and the information criteria. A row with nothing observed has the class
#' prior for its posterior, so counting it in the classification error matrix
#' charges the larger class with errors no observation made, and carrying it
#' into a three-step model relates its outcome to a class it was never
#' assigned by its data. `drop_empty = FALSE` keeps every unit, as before.
#'
#' @param object A fitted model of this package.
#' @param level `"individuals"` or `"groups"`.
#' @return A list with `posteriors`, `modal`, `units` (row numbers or group
#'   identifiers), `group_index` (the clusters, numbered densely in order of
#'   first appearance), `n_classes` and `kept`, the positions of the kept
#'   units among all rows or all groups, which a caller uses to subset any
#'   per-unit data it pairs with them, and `weights`, the kept units' sampling
#'   weights (`NULL` for an unweighted fit).
#' @noRd
.multilpa_level_assignments <- function(object, level) {
  stopifnot("`object` must be a fitted model of this package" =
              .multilpa_any_fit(object))
  level <- match.arg(level, c("individuals", "groups"))
  if (identical(level, "individuals")) {
    kept <- which(.multilpa_informative_rows(object))
    clusters <- object$group_index[kept]
    list(posteriors = object$subject_posteriors[kept, , drop = FALSE],
         modal = object$subject_profiles[kept], units = kept,
         group_index = match(clusters, unique(clusters)),
         n_classes = object$n_profiles, kept = kept,
         weights = .multilpa_level_weights(object, "individuals", length(kept)))
  } else {
    kept <- which(.multilpa_informative_groups(object))
    list(posteriors = object$group_posteriors[kept, , drop = FALSE],
         modal = object$group_classes[kept], units = object$group_values[kept],
         group_index = seq_along(kept), n_classes = object$n_group_classes,
         kept = kept,
         weights = .multilpa_level_weights(object, "groups", length(kept)))
  }
}

#' Keep a subset of the units entering step three
#'
#' @param pieces A list as `.multilpa_level_assignments()` or
#'   `.trajectory_pieces()` builds.
#' @param keep A logical vector, one element per unit of `pieces`.
#' @return `pieces` restricted to the kept units, with `group_index`
#'   renumbered densely in order of first appearance; `kept` still gives
#'   each unit's position among all rows or groups of the fit.
#' @noRd
.multilpa_subset_pieces <- function(pieces, keep) {
  stopifnot(
    "`keep` must be one logical value per unit" =
      is.logical(keep) && !anyNA(keep) && length(keep) == length(pieces$modal)
  )
  pieces$posteriors <- pieces$posteriors[keep, , drop = FALSE]
  pieces$modal <- pieces$modal[keep]
  pieces$units <- pieces$units[keep]
  clusters <- pieces$group_index[keep]
  pieces$group_index <- match(clusters, unique(clusters))
  if (!is.null(pieces$kept)) pieces$kept <- pieces$kept[keep]
  if (!is.null(pieces$weights)) pieces$weights <- pieces$weights[keep]
  if (!is.null(pieces$known)) pieces$known <- pieces$known[keep]
  pieces
}

#' Require a first-stage fit whose classification error is not predictor-dependent
#'
#' The profile-level three-step verbs take a covariate-free [multilpa()] fit
#' (class `multilpa`) or an [lta()] fit with homogeneous first-order
#' transitions (class `multilpa_transitions`); trajectory models are checked
#' by `.trajectory_check_three_step()` before this is reached. Every other
#' fitted model of the package is named and refused with
#' `latents_unsupported_three_step`, so a fit of the package is never told it
#' is not one (review 2026-10-27, INF-2); anything else is not a fit and gets
#' `latents_not_a_fit`.
#'
#' @param object The `x` passed to [three_step()] or [r3step()].
#' @param covariates_allowed Whether a fit with membership covariates is
#'   accepted ([r3step()] with `dif`, whose errors condition on them).
#' @return `NULL`, invisibly, or `latents_unsupported_three_step`.
#' @noRd
.multilpa_check_three_step_fit <- function(object, covariates_allowed = FALSE) {
  unsupported <- function(...) {
    stop(errorCondition(paste(...), class = "latents_unsupported_three_step",
                        call = NULL))
  }
  if (inherits(object, "multilpa_covariates") && !covariates_allowed) {
    unsupported(
      "Three-step correction is unavailable for a fit that already uses",
      "membership covariates: this method has no classification-error",
      "adjustment conditional on those covariates. Fit the measurement model",
      "without membership covariates before using three_step() or r3step().")
  }
  if (inherits(object, "multilpa_lta")) {
    arguments <- object$arguments
    if (length(arguments$initial_covariates) > 0L ||
        length(arguments$transition_covariates) > 0L || isTRUE(object$mover_stayer)) {
      unsupported(
        "The step-one transition model has covariates (or a stayer class): its",
        "classification errors are conditional on them, which the fixed error",
        "matrix of the three-step correction does not allow. Fit the step-one",
        "model without them.")
    }
    unsupported(
      "three_step() and r3step(covariates = ) are implemented for the transition",
      "model lta() fits with its default homogeneous first-order transitions,",
      "invariant measurement and continuous or categorical indicators; this fit",
      "comes from the general transition engine (occasion-varying or",
      "second-order transitions, occasion-specific measurement, or ordinal or",
      "count indicators). Use r3step(initial_covariates = ,",
      "transition_covariates = ) for covariates of the initial profile and the",
      "transitions, or fit the default transition model for a profile-level",
      "analysis.")
  }
  if (inherits(object, "multilpa_additive")) {
    unsupported(
      "three_step() and r3step() are not implemented for a group-class family",
      "without individual profiles (multilpa(family = \"additive\"),",
      "\"dispersion\" or \"additive_dispersion\"). Fit the model with",
      "`family = \"profiles\"` for a three-step analysis.")
  }
  if (inherits(object, "multilpa_cross_level")) {
    unsupported(
      "three_step() and r3step() are not implemented for a cross-level model",
      "(multilpa(family = \"restricted_cross_level\") or",
      "\"full_cross_level\"). Fit the model with `family = \"profiles\"` for",
      "a three-step analysis.")
  }
  if (inherits(object, "latents_mixture_regression")) {
    unsupported(
      "three_step() and r3step() relate an outcome or covariates to person",
      "classes, and this mixture regression classifies observations. Fit it",
      "with `id` and `class_level = \"group\"` for a three-step analysis.")
  }
  .latents_require_fit(object, accepted = c("multilpa", "multilpa_transitions",
                                            if (covariates_allowed) "multilpa_covariates"),
                       expected = paste("a covariate-free fit from multilpa() or",
                                        "lta(), or a trajectory model from",
                                        "mixture_regression()"))
  invisible(NULL)
}

#' How often each true class is assigned to another
#'
#' Documented on `?get_results`, which is where a caller reaches this table from,
#' and consumed by [three_step()] and the BCH weights.
#'
#' @param x A fitted model of this package.
#' @param level `"individuals"`, `"groups"` or `"both"`.
#' @return A base `data.frame`, one row per level and ordered pair of classes,
#'   whose probabilities sum to one within each `true_class`.
#' @noRd
.multilpa_classification_errors <- function(x,
                                            level = c("individuals", "groups",
                                                      "both")) {
  level <- .latents_match_arg(level, c("individuals", "groups", "both"), "level")
  result <- do.call(rbind, lapply(.multilpa_classification_levels(x, level),
                                  .multilpa_error_frame, x = x))
  row.names(result) <- NULL
  result
}

#' The classification error table for one level
#' @param x A fitted model of this package.
#' @param level A single level name.
#' @return One row per ordered pair of classes at that level.
#' @noRd
.multilpa_error_frame <- function(x, level) {
  # A noise unit's modal class is 0 and its posteriors lack the noise column,
  # so the error matrix would not be a matrix of probabilities.
  .multilpa_refuse_noise(x, "The classification-error table")
  pieces <- .multilpa_level_assignments(x, level)
  matrix_form <- .multilpa_error_matrix(pieces)
  classes <- seq_len(pieces$n_classes)
  index <- expand.grid(assigned_class = classes, true_class = classes)
  data.frame(level = level, true_class = index$true_class,
             assigned_class = index$assigned_class,
             probability = matrix_form[cbind(index$true_class, index$assigned_class)],
             row.names = NULL)
}

#' The classification error matrix, rows indexed by the true class
#'
#' `D[t, s] = sum_i w_i p_it 1(W_i = s) / sum_i w_i p_it`, with
#' `w_i` the unit's sampling weight (1 without weights), so under weights it
#' is the population's error matrix (review 2026-10-26 round 2, S-4).
#'
#' The classification errors describe step one, so they are estimated from
#' every unit step one classified: when units have left step three for want of
#' the outcome (`pieces$step_one`, set by [three_step()]), they still count
#' here, as in Mplus's BCH, DU3STEP and DE3STEP.
#'
#' @param pieces The list from `.multilpa_level_assignments()`.
#' @return A square matrix whose rows sum to one.
#' @noRd
.multilpa_error_matrix <- function(pieces) {
  # A pair of occasions carries its own matrix, the Kronecker product of the
  # occasion matrix (R/three-step-transitions.R).
  if (!is.null(pieces$errors)) return(pieces$errors)
  classes <- seq_len(pieces$n_classes)
  source <- pieces$step_one %||% pieces
  weighted <- source$posteriors * (source$weights %||% 1)
  totals <- colSums(weighted)
  ## vapply() drops to a vector when there is only one class, so the shape is
  ## forced; a one-class model is degenerate but must not error here.
  result <- matrix(vapply(classes, function(assigned) {
    colSums(weighted * (source$modal == assigned)) / totals
  }, numeric(pieces$n_classes)), nrow = pieces$n_classes,
  dimnames = list(paste0("true_", classes), paste0("assigned_", classes)))
  result
}

#' The class sizes step three holds fixed: the average step-one posterior
#'
#' Like the classification errors, they describe step one and are taken over
#' every unit it classified, including units without the outcome.
#' @param pieces The list from `.multilpa_level_assignments()`.
#' @return One share per class.
#' @noRd
.multilpa_step_sizes <- function(pieces) {
  colMeans((pieces$step_one %||% pieces)$posteriors)
}

#' The BCH inverse-classification-error weights
#'
#' Documented on `?get_results`, which is where a caller reaches this table from.
#'
#' @param x A fitted model of this package.
#' @param level `"individuals"`, `"groups"` or `"both"`.
#' @return A base `data.frame`, one row per level, unit and class.
#' @noRd
.multilpa_bch_weights <- function(x, level = c("individuals", "groups",
                                               "both")) {
  level <- .latents_match_arg(level, c("individuals", "groups", "both"), "level")
  result <- do.call(rbind, lapply(.multilpa_classification_levels(x, level),
                                  .multilpa_weight_frame, x = x))
  row.names(result) <- NULL
  result
}

#' The BCH weights for one level
#' @param x A fitted model of this package.
#' @param level A single level name.
#' @return One row per unit and class at that level.
#' @noRd
.multilpa_weight_frame <- function(x, level) {
  .multilpa_refuse_noise(x, "The BCH weights table")
  pieces <- .multilpa_level_assignments(x, level)
  inverse <- .multilpa_invert_errors(.multilpa_error_matrix(pieces))
  weights <- inverse[pieces$modal, , drop = FALSE]
  classes <- seq_len(pieces$n_classes)
  ## t() first, so that transposing the matrix into a vector walks a unit's
  ## classes before moving to the next unit and the frame reads unit by unit.
  data.frame(level = level,
             unit = rep(pieces$units, each = pieces$n_classes),
             assigned_class = rep(pieces$modal, each = pieces$n_classes),
             class = rep(classes, times = length(pieces$modal)),
             weight = as.vector(t(weights)),
             row.names = NULL, stringsAsFactors = FALSE)
}

#' Invert a classification error matrix, refusing a singular one
#' @param errors The matrix from `.multilpa_error_matrix()`.
#' @return Its inverse.
#' @noRd
.multilpa_invert_errors <- function(errors) {
  inverse <- tryCatch(solve(errors), error = function(condition) {
    stop(errorCondition(
      paste("The classification error matrix cannot be inverted, so the classes",
            "are not separated well enough for a three-step correction.",
            "Inspect get_results(x, \"classification_errors\")."),
      class = "latents_inseparable_classes", call = NULL))
  })
  if (min(abs(eigen(as.matrix(errors), only.values = TRUE)$values)) < 1e-8) {
    stop(errorCondition(
      "The classification error matrix is numerically singular; the classes are not separable.",
      class = "latents_inseparable_classes", call = NULL))
  }
  inverse
}

#' Compare latent classes on an outcome not used to define them, correcting for
#' classification error
#'
#' @description
#' `three_step()` estimates how an outcome that was not used to define the
#' classes differs between them: the mean of a numeric outcome in each
#' class, or the probability of each category of a categorical one. The
#' measurement model is held fixed, so the classes keep their meaning.
#'
#' Comparing classes by modal assignment treats uncertain assignments as
#' certain and biases the differences. The three-step methods correct for
#' the classification error of the fitted model: step one is the fitted
#' model, step two assigns each unit to its most probable class and
#' measures how often each true class is assigned to another, and step
#' three relates the outcome to the classes with those error rates built
#' in. The default is the Bolck-Croon-Hagenaars (`"bch"`) weighting; the
#' maximum-likelihood (`"ml"`) method models the outcome given the true
#' class instead. Both assume that the outcome and the assigned class are
#' independent given the true class; the differences are associations, not
#' effects of class membership.
#'
#' @param x The fitted model whose classes are compared. It must have no
#'   membership covariates. Accepted:
#'   * a profile or class fit from [lpa()], [lca()], [multilpa()] or
#'     [multilca()] (the default `family = "profiles"`);
#'   * an [lta()] fit with its default homogeneous first-order transitions,
#'     invariant measurement and continuous or categorical indicators;
#'   * a trajectory model that classifies persons: [mixture_regression()]
#'     with `class_level = "group"`, with or without `random`, fitted
#'     without `membership` covariates and without `cluster`;
#'   * a fit with known classes ([lpa()] or [lca()] with `known_class`)
#'     whose profiles are shared, `invariance` `"full"`, `"measurement"` or
#'     `"means"`: see *Known classes*.
#'
#'   Refused with `latents_unsupported_three_step`: a fit with membership
#'   covariates; the other `multilpa()` families (additive, dispersion and
#'   cross-level); an `lta()` fit with occasion-specific, second-order or
#'   covariate transitions, initial covariates, occasion-specific
#'   measurement, a stayer class, or ordinal or count indicators; a mixture
#'   regression that classifies observations; a multilevel growth
#'   mixture (`cluster`); and a fit with known classes under
#'   `invariance = "none"`. A fit with sampling weights raises
#'   `latents_unsupported_weights`, and one with a noise component
#'   `latents_unsupported_noise`.
#'
#'   A fit with direct effects of a covariate on its indicators has
#'   classification errors that differ with the covariate, and one error
#'   matrix pooled over every unit reads that difference in measurement as a
#'   difference between the classes. Under `"bch"` and `"ml"` its class
#'   means and probabilities are given with a `latents_pooled_errors`
#'   warning, and `covariates`, `confounders` and a count `family` are
#'   refused for it (`latents_unsupported_three_step`). [r3step()]
#'   conditions on the direct effects with `dif`.
#' @param data The data frame carrying the outcome, in the fit's row order;
#'   columns shared with the fit are checked row by row, and a frame that
#'   does not match raises `latents_bad_inference_data`. For a trajectory
#'   model, the data the model was fitted to.
#' @param outcome Name of the outcome column. It must not be an indicator of
#'   `x`, must have no infinite values, and must have no missing values
#'   unless `missing = "exclude"`. A numeric column gives a mean in each
#'   class; a factor, character or logical column gives the probability of
#'   each category in each class. For `level = "groups"` the outcome must
#'   be constant within each group; for a trajectory model, within each
#'   person.
#' @param level Which classes the outcome is related to:
#'   * `"individuals"` (default): the profiles (classes) of the
#'     observations;
#'   * `"groups"`: the group classes of a two-level fit.
#'   * `"transitions"`: the pairs (profile at one occasion, profile at the
#'     next) of an [lta()] fit, `K^2` classes. Every pair of consecutive
#'     occasions of a person is a unit, its outcome is read at the later
#'     occasion, and persons are the clusters of the standard errors. Each
#'     occasion is classified from its own indicators, so the
#'     classification-error matrix of the pair is the Kronecker product of
#'     the occasion matrix with itself (Di Mari, Oberski and Vermunt 2016).
#'     The result has `from` and `to` in place of `class`. The fit may have
#'     occasion-specific or second-order transitions; it must have one group
#'     class, invariant measurement and no covariates. `covariates`,
#'     `confounders`, `event`, `method = "lanza"` and
#'     `step_one = "estimated"` raise `latents_unsupported_three_step`.
#'
#'   A trajectory model has person classes only: leave `level` at its
#'   default (the result reports `level = "persons"`); `"groups"` raises
#'   `latents_bad_argument`.
#' @param method How step three relates the outcome to the classes:
#'   * `"bch"` (default): Bolck-Croon-Hagenaars weights. Each unit gets one
#'     weight per class, taken from the inverse of the classification-error
#'     matrix, and the class means are weighted means;
#'   * `"ml"`: the maximum-likelihood step-three model. The assigned class
#'     is an indicator of the true class with the step-one error
#'     probabilities, and the outcome has a normal (numeric) or multinomial
#'     (categorical) distribution within each true class;
#'   * `"proportional"`: each unit is weighted by its posterior class
#'     probabilities, without correction for classification error;
#'   * `"modal"`: each unit counts fully in its most probable class,
#'     without correction;
#'   * `"lanza"`: the Lanza-Tran-Bray approach (Lanza, Tran and Bray 2013;
#'     Mplus's former DCON and DCAT). `x` must have the outcome among its
#'     `profile_covariates`, so the classes were estimated with it, and the
#'     class means are its posterior-weighted means in that fit (Latent
#'     GOLD's `profile = LTB`). Adding the outcome's square as a second
#'     covariate relaxes the equal-variance assumption (Bakk, Oberski and
#'     Vermunt 2016). At `level = "individuals"`, without `covariates`,
#'     `confounders` or `family`; the standard errors of the means are the
#'     sandwich of the weighted means and ignore that the step-one weights
#'     are estimated. For a categorical outcome (DCAT) the
#'     `profile_covariates` of `x` must be a full coding of its categories
#'     and nothing else, a 0/1 column for each category but one: Bayes'
#'     theorem then turns the class probabilities given the category and the
#'     sample shares of the categories into the probability of each category
#'     in each class, and the standard errors are the delta method on it with
#'     the sandwich covariance of the step-one coefficients (Asparouhov and
#'     Muthen 2014). The joint model of class and outcome is then saturated,
#'     so the estimates are those of the step-one model with the outcome as
#'     one more nominal indicator; the outcome must be observed for every
#'     unit;
#'   * `"pseudo_class"`: pseudo-class draws (Wang, Brown and Bandeen-Roche
#'     2005; Mplus's former `AUXILIARY (e)`). Each unit's class is drawn `draws`
#'     times from its posterior class probabilities, the uncorrected
#'     analysis of `"modal"` is run on the drawn classes, and the draws are
#'     pooled with Rubin's rules, as [pool_imputations()] pools imputed data
#'     sets: the estimate is the mean over the draws and its variance adds
#'     `(1 + 1/draws)` times the variance between the draws to the mean
#'     variance within them. The table gains `df` (Rubin's degrees of
#'     freedom, which the intervals and tests use), `within`, `between` and
#'     `fmi` (the fraction of missing information). Estimates are pooled on
#'     the reported scale, so the pooled interval of a probability is
#'     symmetric and can leave the unit interval. Like `"proportional"`,
#'     it does not correct for classification error. The draws use R's
#'     random number generator: call `set.seed()` first for a reproducible
#'     table. `contrast = "overall"` tests that a numeric outcome has the
#'     same mean in every class (Mplus's test of `AUXILIARY (e)`): the
#'     differences of the class means are averaged over the draws, their
#'     covariance is the mean covariance within the draws plus
#'     `(1 + 1/draws)` times the covariance between them, and the Wald
#'     statistic has a chi-square distribution with one degree of freedom
#'     per class but one. Without `event`, `confounders` or `step_one =
#'     "estimated"`, and not for known classes or trajectory fits.
#'   * `"two_stage"`: the two-stage joint estimator of a time to an event
#'     (`event`; Bakk and Kuha 2018; `lcmm::externVar(method =
#'     "twoStageJoint")`). The joint likelihood of the step-one model and the
#'     time is maximized over the survival model alone, with the step-one
#'     parameters held at their estimates: each unit's class has its
#'     step-one posterior probability as prior. `variance = "equal"` with
#'     the Weibull `family` gives the classes proportional hazards. The
#'     standard errors hold step one fixed.
#'
#'   `"proportional"` and `"modal"` are the uncorrected comparisons the
#'   correction is judged against. See *Methods*.
#' @param ci_level Confidence level of the intervals (default 0.95).
#' @param contrast What is reported:
#'   * `"none"` (default): the outcome mean of each class (for a
#'     categorical outcome, the probability of each category in each
#'     class), with a confidence interval and no test;
#'   * `"pairs"`: the difference between every pair of classes, each tested
#'     against zero;
#'   * `"overall"`: one Wald test that every class has the same mean (the
#'     same category distribution).
#' @param adjust Multiplicity correction of the p-values across the pairwise
#'   differences, giving `p_adjusted`. One of the [stats::p.adjust()]
#'   methods:
#'   * `"BH"` (default): Benjamini-Hochberg, controls the false discovery
#'     rate;
#'   * `"holm"`, `"hochberg"`, `"hommel"`, `"bonferroni"`: control the
#'     family-wise error rate;
#'   * `"BY"`: Benjamini-Yekutieli, controls the false discovery rate under
#'     any dependence;
#'   * `"none"`: no correction (`p_adjusted` equals `p_value`).
#'
#'   Used only with `contrast = "pairs"`. With a binary outcome, its two
#'   complementary category rows count as one test per class pair; with
#'   more categories, every reported category difference enters the family.
#' @param vcov_type The variance of the estimates. The first two are sandwich
#'   variances and differ in the units they treat as independent:
#'   * `"cluster"` (default): the fit's groups (the persons of a transition
#'     fit or a trajectory model), as the nesting requires. For a
#'     single-level fit every observation is its own group;
#'   * `"independent"`: every observation, ignoring the nesting;
#'   * `"observed"`: the inverse of the observed information of the step-three
#'     model, which also ignores the nesting. Only for `method = "ml"` with a
#'     numeric outcome; these are the errors Mplus reports for DU3STEP and
#'     DE3STEP under `ESTIMATOR = ML`.
#' @param variance The outcome variances of the `"ml"` model for a numeric
#'   outcome:
#'   * `"varying"` (default): one variance in each class;
#'   * `"equal"`: one variance shared by the classes.
#'
#'   Supplying it with another method or with a categorical outcome raises
#'   `latents_bad_argument`.
#' @param step_one Whether the standard errors include the uncertainty of
#'   the step-one estimates:
#'   * `"fixed"` (default): they condition on the step-one estimates;
#'   * `"estimated"`: the uncertainty of the classification-error
#'     probabilities (and, under `"ml"`, of the class sizes) is added to
#'     the step-three covariance. Available for [lpa()], [lca()],
#'     [multilpa()] and [multilca()] fits at either level, when their Wald
#'     inference is available and their measurement was estimated jointly.
#'     A transition fit, a trajectory model, a staged fit and a fit holding
#'     a measurement block fixed are refused.
#'
#'   See *Step-one uncertainty*.
#' @param missing What to do with units whose outcome is missing:
#'   * `"error"` (default): a missing outcome value raises
#'     `latents_bad_argument`;
#'   * `"exclude"`: the units without the outcome are left out of step
#'     three's class estimates. The step-one fit and its posteriors are
#'     unchanged. The classification errors, and the class sizes the ML model
#'     holds fixed, describe step one and are those of every classified unit,
#'     with or without the outcome, as in Mplus's BCH, DU3STEP and DE3STEP;
#'     the estimates and standard errors are of the units analysed. This
#'     assumes the outcome is missing at random given the classes. At
#'     `level = "groups"` a group's outcome must be missing on all its rows
#'     or on none.
#'
#'   An outcome missing for every unit is refused under either value.
#' @param covariates Numeric, complete columns of `data` that predict a
#'   numeric outcome within each class: step three is then a regression in
#'   every class (intercept and slopes class-specific) under the chosen
#'   correction, the distal-outcome model of Bakk and Vermunt (2016) and
#'   Mplus's manual BCH and ML three-step regressions. Under `"ml"` the
#'   covariates also predict class membership (a multinomial logit estimated
#'   jointly), as in Latent GOLD's `Cluster <- 1 + x`. Not for a
#'   categorical outcome or a fit with known classes (refused). Default:
#'   none.
#' @param family The distribution of a numeric outcome within a class:
#'   * `NULL` (default): `"gaussian"`;
#'   * `"gaussian"`: normal, identity link;
#'   * `"poisson"`: Poisson counts, log link;
#'   * `"negative_binomial"`: negative binomial counts (NB2: variance
#'     `mu + alpha mu^2`), log link, with a dispersion `alpha` in each class.
#'
#'   A count family needs non-negative whole numbers (`latents_bad_outcome`
#'   otherwise). Without covariates, `"bch"`, `"proportional"` and
#'   `"modal"` give the same class means under every family; `"ml"` uses the
#'   family's likelihood. `variance` does not apply to `"poisson"`.
#' @param confounders Numeric, complete columns of `data` that confound the
#'   effect of class membership, taken as the exposure, on the outcome.
#'   The propensity of each class is its probability given the
#'   confounders in [r3step()]'s bias-adjusted model, and the BCH class
#'   means are weighted by the inverse propensities (see `ipw`). The
#'   propensities are held fixed in the standard errors, as in Latent GOLD.
#'   Only with `method = "bch"` and a numeric outcome. Default: none.
#' @param ipw The inverse propensity weights, with `confounders`:
#'   * `"class"` (default): a unit's weight for class `k` is
#'     `1 / e_k(z)`, the inverse of its propensity for that class (Le,
#'     Clouth and Vermunt 2025; Latent GOLD's default). The weighted class
#'     means estimate the mean outcome had every unit been in each class,
#'     provided the confounders are all measured, every unit has a positive
#'     propensity for every class and the propensity model holds;
#'   * `"bray"`: one weight for every class,
#'     `1 / sum_k p_ik e_k(z_i)`, the inverse of the unit's propensities
#'     averaged over its posterior class probabilities `p_ik`: the weights
#'     of Latent GOLD's `bray` option, named for Bray et al. (2019), whose
#'     class means this reproduces. With certain classification it is the
#'     inverse propensity of the unit's own class. With uncertain
#'     classification the one weight mixes the classes' propensities and
#'     does not balance the confounders between the classes, so the means
#'     are not those had every unit been in each class: with two equally
#'     frequent values of a confounder, propensities 0.1 and 0.5, four in
#'     five units classified correctly and an outcome equal to the
#'     confounder in both classes, they are 0.634 and 0.505 where `"class"`
#'     gives 0.5 and 0.5.
#' @param draws The number of pseudo-class draws of `method =
#'   "pseudo_class"` (default 20, the number Mplus uses), a whole number of
#'   at least 2. Giving it with another method raises `latents_bad_argument`.
#' @param event `NULL`, or the column of an event indicator (1 or `TRUE` for
#'   an event, 0 or `FALSE` for a right-censored time): `outcome` is then a
#'   time to an event, and `family` its survival model in each class,
#'   `"weibull"` (default), `"exponential"`, `"lognormal"` or
#'   `"loglogistic"` (log time is a location plus a scale times an error,
#'   as in [survival-mixtures]). `"ml"` maximizes the step-three likelihood
#'   with the class sizes and classification errors fixed (`variance =
#'   "equal"` shares the scale; refused for `"exponential"`, which has
#'   none). `"bch"`, `"proportional"` and `"modal"` solve each class's
#'   weighted score; BCH weights can be negative, so a class whose weighted
#'   events are not positive or whose weighted log likelihood has no
#'   maximum is refused (`latents_inseparable_classes`). A class without an
#'   event of its own (its log likelihood flat as its location grows) has
#'   no survival model under any method: `latents_boundary_fit`. `event`
#'   cannot be a column that defined the classes.
#'   The table has one row per class and `parameter`: `"location"`,
#'   `"scale"` and `"median"` (the median time), with `events` (the
#'   weighted events of the class); `contrast` compares the locations
#'   (differences of log time). Not with `covariates`, `confounders`,
#'   `step_one = "estimated"`, `"lanza"`, known classes or a Cox model
#'   (`latents_unsupported_three_step`).
#'
#' @return A data frame of class `latents_table` (a `data.frame` that
#'   prints as a formatted table). Its rows depend on `contrast`:
#'   * `contrast = "none"`: one row per class, or per class and category
#'     for a categorical outcome. Columns: `level`, `method`, `class`,
#'     `category` (categorical outcomes only), `estimate` (the class mean,
#'     or the probability of the category in the class), `standard_error`,
#'     `conf_low`, `conf_high`, `variance` (the outcome variance in the
#'     class; `method = "ml"` with a numeric outcome only) and
#'     `effective_n` (Kish's effective number of units behind the class's
#'     weights; under `"ml"` the expected number of units in the class).
#'     Means are not tested, and a probability's interval is formed on the
#'     logit scale;
#'   * `contrast = "pairs"`: one row per pair of classes, or per pair and
#'     category. Columns: `level`, `method`, `class`, `reference_class`,
#'     `category` (categorical outcomes only), `estimate` (class minus
#'     reference), `standard_error`, `statistic` (the estimate over its
#'     standard error), `p_value`, `p_adjusted`, `conf_low` and
#'     `conf_high`;
#'   * `contrast = "overall"`: one row. Columns: `level`, `method`,
#'     `statistic` (the Wald chi-square), `df` (`K - 1` for a mean with `K`
#'     classes, `(K - 1)(C - 1)` for `C` categories) and `p_value`.
#'
#'   The attributes `vcov_type` and `step_one` record those choices;
#'   `adjust` is recorded on a pairs result and `variance` on a numeric ML
#'   result with `contrast = "none"`. `plot()` draws the means,
#'   probabilities or class differences as a forest plot with the numbers beside
#'   it, shading rows with a p-value below `1 - ci_level`; a table without one
#'   raises `latents_nothing_to_plot`.
#'
#'   With `covariates`, `contrast = "none"` gives one row per class and
#'   term (`term`: `(Intercept)` and each covariate, on the scale of the
#'   link), with `statistic`, `p_value` and `p_adjusted` (the slopes only),
#'   then a `residual_variance` (gaussian) or `dispersion` (negative
#'   binomial) row per class; `"pairs"` gives the class differences of each
#'   term; `"overall"` one Wald test per term that it is equal across
#'   classes, as Latent GOLD's `Wald(=)`. A count outcome without covariates
#'   under `"ml"` gives the class means (`exp` of the log mean, with a delta
#'   method error) and a `dispersion` column for the negative binomial. The
#'   attribute `family` records the family.
#'
#'   For a fit with known classes the table starts with a `known_class`
#'   column: `NA` on the rows over every unit, then the same rows for each
#'   known class (not under `"ml"`). See *Known classes*.
#'
#'   Errors: `latents_unsupported_three_step`,
#'   `latents_unsupported_weights` and `latents_unsupported_noise` for a
#'   fit the correction does not cover (see `x`); `latents_bad_outcome`
#'   for an outcome that is an indicator of `x` (also of class
#'   `multilpa_indicator_reused`), that varies within a group or person
#'   where one value is needed, that takes a single category (under
#'   `"ml"`, a single value), or that `missing = "exclude"` leaves on fewer
#'   than two units; `latents_bad_covariate` for `covariates` that are
#'   collinear, or constant on the units analysed; `latents_boundary_fit`
#'   and `latents_singular_information` for a regression or count model
#'   that is not at an interior maximum (see *Class regressions and count
#'   outcomes*);
#'   `latents_bad_data` when `data` has no column named by `outcome`;
#'   `latents_bad_inference_data` when `data` is not the fit's data;
#'   `latents_bad_argument` for any other invalid argument;
#'   `latents_inseparable_classes` when the classification-error matrix
#'   cannot be inverted or a single class is asked for a contrast; and
#'   `latents_too_few_groups` when there are no more independent units
#'   than classes. Warnings: `latents_bch_out_of_range`,
#'   `latents_boundary` and `latents_small_classes`, described under
#'   *Methods* and *Standard errors*, `latents_pooled_errors` (see `x`), and
#'   `latents_unconverged` when the `"ml"` model did not converge. [latents-conditions] describes each
#'   class.
#'
#' @section Methods:
#' BCH gives each observation one weight per class, the row of the inverse
#' classification-error matrix for its assigned class, and takes weighted
#' means. With `method = "ml"` the assigned
#' class is an
#' indicator of the true class with the step-one error probabilities, and
#' the outcome is normal within each true class (a multinomial distribution
#' for a categorical outcome), with the class sizes fixed at the average
#' posteriors, as in Latent GOLD's step-three model. The likelihood is
#' maximised from a fixed set of starts plus twenty seeded random ones, so
#' the result does not depend on the caller's seed; the global maximum is
#' not guaranteed.
#' ML depends on the within-class outcome distribution: skewness or a wrong
#' equal-variance constraint can bias the means, and BCH is less sensitive to
#' that.
#'
#' A categorical outcome is described by its probability in each class. BCH
#' weights can be negative, so with poorly separated classes a share can
#' fall outside 0 to 1; it is then reported without an interval or test,
#' with a `latents_bch_out_of_range` warning. The ML probabilities stay in
#' range; where the BCH shares do not, the ML maximum usually sits on the
#' bound and is reported without standard errors, with a
#' `latents_boundary` warning.
#'
#' On an [lta()] fit, `level = "individuals"` uses one row per occasion and
#' relates the outcome to the profile at that occasion, with the
#' group-clustered variance accounting for the repeated occasions. It is a
#' marginal profile-outcome analysis, not a model of outcome effects on
#' transitions.
#'
#' @section Class regressions and count outcomes:
#' With `covariates`, or a count `family` under `"ml"`, step three is a
#' generalized linear model in each class. The ML model is searched from the
#' proportional and the modal fit, and from the BCH fit when the error
#' matrix can be inverted; a start that does not exist (BCH weights with a
#' negative residual variance, a class whose modal units do not vary in a
#' covariate) is left out. Its result is reported only at an interior
#' maximum of the likelihood. A stationary point whose information is not
#' positive definite (a saddle, or coefficients the units do not identify)
#' raises `latents_singular_information`. A boundary raises
#' `latents_boundary_fit`: a normal class with no residual variance left, a
#' negative-binomial dispersion at zero (the Poisson limit; use
#' `family = "poisson"`), or a count class whose fitted mean is zero for
#' every unit (a class of zero counts), under any method.
#'
#' BCH weights can be negative, so the weighted mean of a count without
#' covariates can be negative too; it is then reported without a standard
#' error, an interval or a test, with a `latents_bch_out_of_range` warning.
#' With `confounders`, the BCH means of a normal outcome need no variance,
#' so a negative weighted variance does not stop them.
#'
#' A sandwich variance sums the scores of each independent unit. A term
#' whose scores sum to zero within every unit (a covariate that varies in
#' one group only) has no estimable variance: its standard error, and its
#' tests, are `NA`, with a `latents_small_classes` warning.
#'
#' @section Standard errors:
#' The variance is a sandwich over the `G` independent units (the groups,
#' or the observations under `vcov_type = "independent"`) with the
#' `G / (G - 1)` small-sample factor. It needs more units than classes;
#' with as many or fewer, the analysis is refused
#' (`latents_too_few_groups`). A class carried by one unit (Kish's
#' effective number of units carrying it below 1.5) has no standard error:
#' its interval and the contrasts involving it are `NA`, with a
#' `latents_small_classes` warning.
#'
#' @section Step-one uncertainty:
#' With `step_one = "fixed"` the intervals ignore the uncertainty of the
#' classification-error probabilities, which lowers their coverage when
#' classification is uncertain. `"estimated"` adds the first-order
#' contribution of the step-one covariance, with the data and modal
#' assignments held fixed; the estimates
#' are unchanged, the standard errors and intervals grow, and the tests use
#' the corrected covariance. The first-stage contribution uses its
#' model-based observed information, even when the step-three sandwich is
#' clustered; it does not add a robust first-stage covariance for residual
#' dependence outside the fitted model. The correction is a large-sample one: in a
#' small, poorly separated sample the intervals still cover less than the
#' nominal level. The modal method is unaffected, as it uses no posteriors.
#' A staged fit or a fit with a held measurement block does not carry the
#' measurement covariance needed by this correction; use `step_one = "fixed"`
#' to report inference conditional on that measurement.
#' Neither option includes the uncertainty of having selected the class
#' solution.
#'
#' @section Known classes:
#' On a fit with known classes the classification errors are pooled over
#' the known classes: one error matrix from every classified unit of every
#' known class, each unit's posteriors those under its own known class, and
#' for ML one set of class sizes, the average posteriors over every unit.
#' These are the errors whose inverse Mplus's BCH weights use under
#' `KNOWNCLASS` (`SAVEDATA: SAVE = BCHWEIGHTS`) and whose logits its manual
#' three-step model fixes (Asparouhov and Muthen 2014). When the known
#' classes are classified with different accuracy, weights conditioned on the
#' known class would differ from these; they are not offered.
#'
#' The first rows (`known_class` `NA`) relate the outcome to the profiles
#' over every unit. With `"bch"`, `"proportional"` and `"modal"`, the same
#' analysis follows on the units of each known class, with the pooled
#' errors, as a user of Mplus's BCH weights would run it in each known
#' class; contrasts and the `adjust` correction are within each set of rows.
#' The ML model gives the rows over every unit only: within a known class it
#' would also need that class's sizes, which it does not choose. A known
#' class has no group classes and no step-one correction:
#' `level = "groups"` raises `latents_bad_argument` and
#' `step_one = "estimated"` raises `latents_unsupported_three_step`. Under
#' `invariance = "none"` each known class numbers its own profiles, so
#' pooling their errors is meaningless, and the fit is refused.
#'
#' @references
#' Asparouhov, T., & Muthen, B. (2014). Auxiliary variables in mixture
#' modeling: Using the BCH method in Mplus to estimate a distal outcome model
#' and an arbitrary secondary model. *Mplus Web Notes*, 21.
#'
#' Bakk, Z., & Vermunt, J. K. (2016). Robustness of stepwise latent class
#' modeling with continuous distal outcomes. *Structural Equation Modeling*,
#' 23(1), 20-31.
#'
#' Bakk, Z., Oberski, D. L., & Vermunt, J. K. (2016). Relating latent class
#' membership to continuous distal outcomes: Improving the LTB approach and a
#' modified three-step implementation. *Structural Equation Modeling*, 23(2),
#' 278-289.
#'
#' Di Mari, R., Oberski, D. L., & Vermunt, J. K. (2016). Bias-adjusted
#' three-step latent Markov modeling with covariates. *Structural Equation
#' Modeling*, 23(5), 649-660.
#'
#' Wang, C.-P., Brown, C. H., & Bandeen-Roche, K. (2005). Residual
#' diagnostics for growth mixture models: Examining the impact of a
#' preventive intervention on multiple trajectories of aggressive behavior.
#' *Journal of the American Statistical Association*, 100(471), 1054-1076.
#'
#' Lanza, S. T., Tran, Y., & Bray, B. C. (2013). Inclusion of a distal
#' outcome in mixture models: A new approach. *Structural Equation
#' Modeling*, 20(1), 1-26.
#'
#' Bray, B. C., Dziak, J. J., Patrick, M. E., & Lanza, S. T. (2019). Inverse
#' propensity score weighting with a latent class exposure: Estimating the
#' causal effect of reported reasons for alcohol use on problem alcohol use
#' 16 years later. *Prevention Science*, 20, 394-406.
#'
#' Le, T. T., Clouth, F. J., & Vermunt, J. K. (2025). Causal latent class
#' analysis with distal outcomes: A modified three-step method using inverse
#' propensity weighting. *Multivariate Behavioral Research*.
#'
#' @seealso [r3step()] for covariates of class membership; [fit_staged()];
#'   `get_results(x, "classification_errors")` for the error matrix the
#'   correction uses.
#' @examples
#' set.seed(11)
#' group <- rep(seq_len(40), each = 10)
#' truth <- 1L + as.integer(runif(400) > 0.5)
#' example_data <- data.frame(
#'   g = group,
#'   a = rnorm(400, ifelse(truth == 2L, 1.1, -1.1)),
#'   b = rnorm(400, ifelse(truth == 2L, 1.1, -1.1)),
#'   y = rnorm(400, ifelse(truth == 2L, 10, 0))
#' )
#' fit <- multilpa(example_data, c("a", "b"), "g", n_profiles = 2,
#'                 n_group_classes = 1, n_starts = 4, seed = 1)
#' # The mean of `y` in each class, then the difference between the classes.
#' three_step(fit, example_data, "y")
#' three_step(fit, example_data, "y", contrast = "pairs")
#' # A categorical outcome: its probability in each class.
#' example_data <- transform(example_data, passed = y + rnorm(400, sd = 6) > 5)
#' three_step(fit, example_data, "passed")
#' three_step(fit, example_data, "passed", contrast = "overall")
#' # An outcome missing for some units: they are left out of step three.
#' example_data <- transform(example_data, y_seen = replace(y, seq_len(25), NA))
#' three_step(fit, example_data, "y_seen", missing = "exclude")
#' # A regression of `y` on `x` within each class, and a count outcome.
#' example_data <- transform(example_data, x = rnorm(400),
#'                           visits = rpois(400, exp(0.5 + 0.8 * (truth == 2L))))
#' three_step(fit, example_data, "y", covariates = "x")
#' three_step(fit, example_data, "visits", family = "poisson", method = "ml")
#' # Class membership as an exposure confounded by `x`.
#' three_step(fit, example_data, "y", confounders = "x")
#' # Known classes: over every unit, then in each half, errors pooled.
#' example_data <- transform(example_data, half = rep(c("first", "second"), each = 200))
#' known <- lpa(example_data, c("a", "b"), n_profiles = 2, known_class = "half",
#'              n_starts = 2, seed = 1)
#' three_step(known, example_data, "y")
#' @export
three_step <- function(x, data, outcome,
                       level = c("individuals", "groups", "transitions"),
                       method = c("bch", "proportional", "modal", "ml", "lanza",
                                  "pseudo_class", "two_stage"),
                       ci_level = 0.95, contrast = c("none", "pairs", "overall"),
                       adjust = c("BH", "holm", "hochberg", "hommel",
                                    "bonferroni", "BY", "none"),
                       vcov_type = c("cluster", "independent", "observed"),
                       variance = c("varying", "equal"),
                       step_one = c("fixed", "estimated"),
                       missing = c("error", "exclude"), covariates = character(),
                       family = NULL, confounders = character(),
                       ipw = c("class", "bray"), event = NULL, draws = 20) {
  .latents_known_unsupported(x, "three_step")
  known <- inherits(x, "multilpa_known_class")
  # Whether `variance` was given is read before it is matched: missing() is
  # FALSE once an argument has been reassigned.
  variance_given <- !missing(variance)
  step_one <- .latents_match_formal(step_one)
  missing <- .latents_match_formal(missing)
  labelled_fit <- x
  lanza <- FALSE
  finish <- function(result) {
    if (lanza && "method" %in% names(result)) result$method <- "lanza"
    if (identical(level, "transitions")) {
      result <- .step3_transitions_table(result, .lta_arguments(x)$n_profiles)
    }
    attr(result, "step_one") <- step_one
    # What plot() needs to know of the table, or why it has no plot of it.
    kind <- if (!is.null(event)) {
      "The table of a time to an event holds survival parameters, which have no plot."
    } else if (identical(contrast, "overall")) {
      "An overall test has no estimate to draw; use `contrast = \"pairs\"` or \"none\"."
    } else if ("term" %in% names(result)) {
      "The class-specific regression of three_step(covariates = ) has no plot."
    } else if (identical(contrast, "pairs")) "pairs" else "distal"
    .step3_mark(.latents_relabel(result, labelled_fit), labelled_fit, kind, level,
                if (transitions) .lta_arguments(x)$n_profiles else pieces$n_classes,
                outcome = outcome, categorical = categorical, ci_level = ci_level,
                method = as.character(result$method)[1L])
  }
  if (identical(step_one, "estimated") &&
      (.trajectory_is_fit(x) || inherits(x, c("multilpa_transitions", "multilpa_lta")))) {
    stop(errorCondition(paste(
      "`step_one = \"estimated\"` is unavailable for transition and trajectory fits;",
      "use `step_one = \"fixed\"`, which still works for supported three-step fits."),
      class = "latents_unsupported_three_step", call = NULL))
  }
  level <- .latents_match_formal(level)
  transitions <- identical(level, "transitions")
  if (transitions) {
    .step3_transitions_check(x, estimated = identical(step_one, "estimated"),
                             regression = length(covariates) > 0L,
                             causal = length(confounders) > 0L,
                             survival = !is.null(event))
  }
  if (known) .latents_known_three_step_check(level, step_one)
  # The released methods keep their abbreviations ("m" is "modal", as it was
  # before "ml" existed); anything else is matched against all four, so "ml"
  # is taken by its full name and an unknown method's error lists every one.
  methods <- eval(formals(three_step)$method)
  released <- pmatch(method[1L], c("bch", "proportional", "modal"))
  method <- if (identical(method, methods)) "bch" else
    if (length(method) == 1L && !is.na(released)) methods[released] else
      .latents_match_arg(method, methods, "method")
  # Pseudo-class draws (R/three-step-pseudo-class.R): the uncorrected analysis
  # of classes drawn from the posteriors, pooled over the draws.
  pseudo <- identical(method, "pseudo_class")
  if (pseudo) method <- "modal"
  variance <- .latents_match_formal(variance)
  # The two-stage joint estimator (R/three-step-survival.R) is a likelihood
  # too, and it is built for a time to an event only.
  two_stage <- identical(method, "two_stage")
  if (two_stage && is.null(event)) {
    stop(errorCondition(paste(
      "`method = \"two_stage\"` is the two-stage joint estimator of a time to an",
      "event: name the event indicator in `event`. For other outcomes use",
      "`method = \"ml\"` or `\"bch\"`."),
      class = "latents_unsupported_three_step", call = NULL))
  }
  if (variance_given && !identical(method, "ml") && !two_stage) {
    stop(errorCondition(paste(
      "`variance` sets the class variances of the outcome in the ML step-three",
      "model; the other methods weight the outcome and model no variance. Use",
      "`method = \"ml\"`."), class = "latents_bad_argument", call = NULL))
  }
  contrast <- .latents_match_formal(contrast)
  adjust <- .latents_match_formal(adjust)
  vcov_type <- .latents_match_formal(vcov_type)
  .step3_pseudo_check(pseudo, draws, missing(draws), step_one, known, event,
                      .trajectory_is_fit(x))
  if (identical(vcov_type, "observed") && !identical(method, "ml") && !two_stage) {
    stop(errorCondition(paste(
      "`vcov_type = \"observed\"` is the inverse information of the ML",
      "step-three model; the other methods weight the outcome and have no",
      "likelihood. Use `method = \"ml\"`."),
      class = "latents_bad_argument", call = NULL))
  }
  .multilpa_refuse_noise(x, "three_step()")
  if (.latents_is_weighted(x)) .latents_refuse_weights("`three_step()` yet")
  if (.latents_has_design(x)) .latents_refuse_design("`three_step()` yet")
  .latents_check_data_frame(data, substitute(data))
  if (is.character(outcome) && length(outcome) == 1L && !outcome %in% names(data)) {
    stop(errorCondition(sprintf("`outcome` names `%s`, which `data` does not have.%s",
                                outcome, .latents_did_you_mean(outcome, names(data))),
                        class = "latents_bad_data", call = NULL))
  }
  .latents_require(
    "`data` must be a data frame" = is.data.frame(data),
    "`outcome` must name a single column of `data`" =
      is.character(outcome) && length(outcome) == 1L && outcome %in% names(data),
    "`outcome` must be numeric, a factor, character or logical" =
      is.numeric(data[[outcome]]) || is.factor(data[[outcome]]) ||
      is.character(data[[outcome]]) || is.logical(data[[outcome]]),
    "`outcome` must not be missing; `missing = \"exclude\"` leaves the units without it out of step three" =
      identical(missing, "exclude") || !anyNA(data[[outcome]]),
    "`outcome` must have an observed value" = !all(is.na(data[[outcome]])),
    "`ci_level` must be a single number in (0, 1)" =
      is.numeric(ci_level) && length(ci_level) == 1L && ci_level > 0 && ci_level < 1
  )
  # A time to an event: `outcome` is the time, `event` its indicator, and
  # `family` the survival model of each class (R/three-step-survival.R).
  survival_family <- NULL
  if (!is.null(event)) {
    checked <- .step3_survival_check(
      data, outcome, event, family, method, covariates, confounders, step_one, known,
      missing, variance,
      measured = if (!.trajectory_is_fit(x) && !known) .multilpa_measured_items(x))
    data <- checked$data
    survival_family <- checked$family
    family <- NULL
  }
  categorical <- !is.numeric(data[[outcome]])
  # Lanza, Tran and Bray (2013): the outcome was a membership covariate of
  # step one, and its class means are its posterior-weighted means there.
  if (identical(method, "lanza")) {
    .step3_check_lanza(x, outcome, categorical, level, step_one, covariates, confounders,
                       family)
    lanza <- TRUE
    method <- "proportional"
  }
  ipw <- .latents_match_formal(ipw)
  regression <- .step3_check_regression(data, outcome, covariates, family, method,
                                        categorical, known, step_one, variance_given,
                                        variance, confounders)
  family <- regression$family
  if (categorical) {
    if (variance_given) {
      stop(errorCondition(paste(
        "`variance` sets the class variances of a numeric outcome; a categorical",
        "outcome has a probability for each category instead."),
        class = "latents_bad_argument", call = NULL))
    }
    # Categories in the factor's level order (unused levels dropped), or
    # sorted the same way in every locale. They code the outcome here; the
    # categories analysed are those of the units that enter step three.
    observed <- data[[outcome]]
    categories <- if (is.factor(observed)) levels(droplevels(observed)) else
      sort(unique(as.character(observed)), method = "radix")
    data[[outcome]] <- match(as.character(observed), categories)
  } else {
    categories <- NULL
    .latents_require("`outcome` must be finite" =
                       all(is.finite(data[[outcome]]) | is.na(data[[outcome]])))
  }
  design <- NULL
  confounding <- NULL
  if (transitions) {
    # The classes are the pairs of profiles at two consecutive occasions; a
    # pair's outcome is read at its later occasion.
    .step3_transitions_check(x, lanza = lanza, regression = regression$used,
                             survival = !is.null(event),
                             causal = length(confounders) > 0L)
    if (outcome %in% c(.lta_arguments(x)$vars, .multilpa_measured_items(x))) {
      stop(errorCondition(sprintf(
        "`%s` helped define the fitted classes, so it is not a distal outcome.",
        outcome), class = c("multilpa_indicator_reused", "latents_bad_outcome"),
        call = NULL))
    }
    pieces <- .lta_pair_pieces(x, data)
    values <- data[[outcome]][pieces$kept]
  } else if (.trajectory_is_fit(x)) {
    # Trajectory models classify persons: one outcome value per person.
    if (identical(level, "groups")) {
      stop(errorCondition(paste(
        "A trajectory model classifies persons and has no group classes, so",
        "`level = \"groups\"` does not apply; its outcome is related to the",
        "person classes."), class = "latents_bad_argument", call = NULL))
    }
    prepared <- .trajectory_three_step_inputs(x, data, outcome)
    pieces <- prepared$pieces
    values <- prepared$values
    status <- if (!is.null(event)) .trajectory_three_step_inputs(x, data, event)$values
    design <- if (regression$used) {
      .trajectory_r3step_inputs(x, data, covariates)$design
    }
    confounding <- if (length(confounders) > 0L) {
      .trajectory_r3step_inputs(x, data, confounders)$design
    }
    level <- "persons"
  } else if (known) {
    .latents_known_check_outcome(x, outcome)
    # Every classified unit of every known class, in the data's row order.
    pieces <- .latents_known_three_step_pieces(x)
    .latents_known_check_data(x, data)
    values <- data[[outcome]][pieces$kept]
  } else {
    .multilpa_check_three_step_fit(x, covariates_allowed = lanza)
    # The proportional and modal methods use no classification errors.
    if (!lanza && method %in% c("bch", "ml")) {
      .step3_check_direct_effects(x, refuse = regression$used)
    }
    if (outcome %in% .multilpa_measured_items(x)) {
      stop(errorCondition(sprintf(
        "`%s` helped define the fitted classes, so it is not a distal outcome.",
        outcome), class = c("multilpa_indicator_reused", "latents_bad_outcome"),
        call = NULL))
    }
    pieces <- .multilpa_level_assignments(x, level)
    .multilpa_check_row_count(x, data)
    .multilpa_check_alignment(x, data)
    # Only the classified units enter step three, as they do the error matrix.
    values <- .multilpa_outcome_values(x, data, outcome, level)[pieces$kept]
    status <- if (!is.null(event)) {
      .multilpa_outcome_values(x, data, event, level)[pieces$kept]
    }
    design <- if (regression$used) {
      .step3_check_covariates(x, c(covariates, confounders))
      .multilpa_r3step_design(x, data, covariates, level)[pieces$kept, , drop = FALSE]
    }
    confounding <- if (length(confounders) > 0L) {
      .multilpa_r3step_design(x, data, confounders, level)[pieces$kept, , drop = FALSE]
    }
  }
  # Inverse propensity weights of class membership as the exposure, from
  # every classified unit, before units without the outcome leave.
  unit_weights <- if (length(confounders) > 0L) {
    .step3_ipw_weights(pieces, confounding, ipw)
  }
  if (identical(missing, "exclude")) {
    # Units without the outcome leave the class estimates of step three; the
    # step-one posteriors they were classified by are untouched. The
    # classification errors and the class sizes describe step one, so they
    # stay those of every classified unit (`step_one`), as in Mplus.
    observed <- !is.na(values)
    if (!is.null(event)) observed <- observed & !is.na(status)
    if (!all(observed)) {
      pieces$step_one <- pieces[intersect(c("posteriors", "modal", "weights", "kept"),
                                          names(pieces))]
    }
    pieces <- .multilpa_subset_pieces(pieces, observed)
    values <- values[observed]
    if (!is.null(event)) status <- status[observed]
    if (sum(observed) < 2L) {
      stop(errorCondition(sprintf(paste(
        "`%s` is observed for %d of the units entering step three; its",
        "distribution by class needs at least two."), outcome, sum(observed)),
        class = "latents_bad_outcome", call = NULL))
    }
    # The covariates were checked on every unit; the units left must still
    # tell them apart.
    if (!is.null(design)) design <- .multilpa_r3step_check_rank(design[observed, , drop = FALSE])
    if (!is.null(unit_weights)) unit_weights <- unit_weights[observed, , drop = FALSE]
  }
  if (categorical) {
    analysed <- .multilpa_step_categories(values, categories, outcome)
    values <- analysed$values
    categories <- analysed$categories
  }
  if (lanza && categorical) {
    # Mplus's former DCAT: Bayes' theorem on the saturated membership model.
    return(finish(.multilpa_three_step_categorical(
      pieces, as.integer(values), categories, level, "lanza", ci_level, contrast, adjust,
      vcov_type, given = .step3_lanza_categorical(x, pieces, as.integer(values),
                                                  categories, outcome))))
  }
  if (pseudo) {
    # The test that every class has the same mean pools the draws' pairwise
    # differences (Mplus's former AUXILIARY (e)); a categorical outcome and a
    # regression report no covariance between their rows to pool.
    overall <- identical(contrast, "overall")
    if (overall && (categorical || regression$used)) {
      stop(errorCondition(paste(
        "`method = \"pseudo_class\"` with `contrast = \"overall\"` tests the",
        "equality of a numeric outcome's class means; for a categorical outcome",
        "or with `covariates` use `contrast = \"pairs\"`."),
        class = "latents_unsupported_three_step", call = NULL))
    }
    return(finish(.step3_pseudo_class(pieces, draws, ci_level, adjust, function(drawn) {
      if (regression$used) {
        fitted <- .step3_regression_fit(drawn, values, design, family, method, variance,
                                        vcov_type, unit_weights = unit_weights)
        return(.step3_regression_table(fitted, family, method, level, drawn$n_classes,
                                       ci_level, contrast, adjust, vcov_type, variance))
      }
      .multilpa_three_step_estimate(drawn, values, categories, level, method, ci_level,
                                    if (overall) "pairs" else contrast, adjust, vcov_type,
                                    variance, NULL, family)
    }, overall = overall)))
  }
  if (!is.null(event)) {
    return(finish(.step3_survival(pieces, values, status, survival_family, method, level,
                                  ci_level, contrast, adjust, vcov_type, variance)))
  }
  if (regression$used) {
    fitted <- .step3_regression_fit(pieces, values, design, family, method, variance,
                                    vcov_type, unit_weights = unit_weights)
    return(finish(.step3_regression_table(fitted, family, method, level, pieces$n_classes,
                                          ci_level, contrast, adjust, vcov_type,
                                          variance)))
  }
  correction <- if (identical(step_one, "estimated")) {
    .multilpa_step_one_correction(x, pieces, level, method)
  }
  estimate <- function(pieces, values, categories) {
    .multilpa_three_step_estimate(pieces, values, categories, level, method, ci_level,
                                  contrast, adjust, vcov_type, variance, correction,
                                  family)
  }
  if (known) {
    return(finish(.latents_known_three_step(x, pieces, values, categories, method,
                                            outcome, estimate)))
  }
  finish(estimate(pieces, values, categories))
}

#' A category code for every analysed unit, and the categories it carries
#'
#' A category carried only by units left out of step three (unclassified
#' rows, wholly excluded groups) is not part of the analysed outcome: kept,
#' it would be an empty column whose zero probability puts the ML model on
#' its bound and withholds every standard error. The codes follow the
#' category order, so sorting them keeps that order.
#' @param values The outcome's category codes, one per analysed unit.
#' @param categories The category labels, in code order.
#' @param outcome The outcome's name, for the message.
#' @param where Text naming the analysed units, for the message.
#' @return A list: `values` (the codes among the categories present) and
#'   `categories`; `latents_bad_outcome` when a single category is left.
#' @noRd
.multilpa_step_categories <- function(values, categories, outcome, where = "") {
  present <- sort(unique(values))
  if (length(present) < 2L) {
    stop(errorCondition(sprintf(paste(
      "`%s` takes one category among the units entering step three%s, so it",
      "has no distribution to compare across classes."), outcome, where),
      class = "latents_bad_outcome", call = NULL))
  }
  list(values = match(values, present), categories = categories[present])
}

#' Step three for the units entering it
#'
#' The estimation part of [three_step()], once the analysed units (`pieces`)
#' and their outcome are fixed.
#' @param pieces The units' assignments.
#' @param values The outcome, one value per unit (a category code for a
#'   categorical outcome).
#' @param categories The category labels of a categorical outcome; `NULL` for
#'   a numeric one.
#' @param level,method,ci_level,contrast,adjust,vcov_type,variance As in
#'   [three_step()], matched.
#' @param correction `NULL`, or the step-one covariance correction.
#' @param family `NULL`, or the family of a numeric outcome; a count family
#'   has no negative mean.
#' @return The table [three_step()] returns, before the class names go in.
#' @noRd
.multilpa_three_step_estimate <- function(pieces, values, categories, level, method,
                                          ci_level, contrast, adjust, vcov_type,
                                          variance, correction, family = NULL) {
  if (!is.null(categories)) {
    if (identical(vcov_type, "observed")) {
      stop(errorCondition(paste(
        "`vcov_type = \"observed\"` is available for a numeric outcome only.",
        "Use `\"cluster\"` or `\"independent\"` for a categorical outcome."),
        class = "latents_bad_argument", call = NULL))
    }
    return(.multilpa_three_step_categorical(
      pieces, as.integer(values), categories, level, method, ci_level, contrast,
      adjust, vcov_type, correction))
  }
  if (identical(method, "ml")) {
    return(.multilpa_three_step_ml(pieces, values, level, variance, ci_level,
                                   contrast, adjust, vcov_type, correction))
  }
  weights <- .multilpa_step_weights(pieces, method)
  classes <- seq_len(pieces$n_classes)
  quantile <- stats::qnorm(1 - (1 - ci_level) / 2)

  totals <- colSums(weights)
  if (any(!is.finite(totals)) || any(totals <= 0)) {
    stop(errorCondition("A class has no positive total outcome weight.",
                        class = "latents_inseparable_classes", call = NULL))
  }
  # BCH weights may be negative. Multiplying and summing a constant outcome
  # directly can then leave a few ulps of cancellation, which looks like a
  # nonzero class contrast with an equally tiny standard error and can produce
  # a false significant p-value. Work on differences from an observed value.
  baseline <- values[[1L]]
  centered <- values - baseline
  centered_estimates <- as.vector(crossprod(weights, centered)) / totals
  estimates <- baseline + centered_estimates
  ## Cluster-robust variance of a weighted mean: the per-unit influence
  ## contributions are summed within each independent group, then across
  ## groups. Holding them as a matrix lets a difference between two classes be
  ## given a standard error from the same quantities, rather than assuming the
  ## two means are independent when they share every unit.
  influence <- sweep(weights * outer(centered, centered_estimates, "-"),
                     2L, totals, "/")
  clustered <- .multilpa_step_clusters(influence, pieces, vcov_type)
  # A class whose weight sits in one independent unit has a summed influence
  # of zero in that unit by the definition of its mean, so its sandwich is 0
  # by construction, not an estimate; the ML path already says so (INF-1).
  clustered <- .multilpa_step_thin_classes(clustered, weights, pieces, vcov_type)
  # BCH weights can be negative, and a count's weighted mean with them can be
  # too: no Poisson or negative-binomial class has that mean, so it is shown
  # as computed, without an error, an interval or a test.
  negative <- isTRUE(family %in% c("poisson", "negative_binomial")) & estimates < 0
  if (any(negative)) {
    warning(warningCondition(sprintf(paste(
      "The BCH weights give class %s a negative mean count, which no count",
      "distribution has: the classes are too poorly separated for this",
      "correction. %s reported without a standard error, an interval or a",
      "test; `method = \"ml\"` keeps the means positive."),
      paste(which(negative), collapse = ", "),
      if (sum(negative) > 1L) "They are" else "It is"),
      class = "latents_bch_out_of_range", call = NULL))
    clustered[, negative] <- NA_real_
  }
  if (!is.null(correction)) {
    clustered <- correction(clustered, function(updated) {
      weights <- .multilpa_step_weights(updated, method)
      as.vector(crossprod(weights, centered)) / colSums(weights)
    })
  }

  if (identical(contrast, "overall")) {
    return(.multilpa_step_overall(centered_estimates, clustered, pieces$n_classes,
                                  level, method, vcov_type))
  }
  if (identical(contrast, "pairs")) {
    return(.multilpa_step_pairs(centered_estimates, clustered, level, method, quantile,
                                adjust, vcov_type))
  }
  errors <- sqrt(colSums(clustered^2))
  result <- data.frame(level = level, method = method, class = classes,
                       estimate = estimates, standard_error = errors,
                       conf_low = estimates - quantile * errors,
                       conf_high = estimates + quantile * errors,
                       effective_n = totals^2 / colSums(weights^2),
                       row.names = NULL, stringsAsFactors = FALSE)
  attr(result, "vcov_type") <- vcov_type
  column <- .latents_column
  .latents_table(result, ci_level,
                 sprintf("Distal outcome by class (%s, %s%% CI)", method,
                         format(100 * ci_level)),
                 list(column("Class", "class", "integer"),
                      column("Mean", "estimate"),
                      column(sprintf("%s%% CI", format(100 * ci_level)),
                             c("conf_low", "conf_high"), "ci", "estimate"),
                      column("SE", "standard_error"),
                      column("Effective n", "effective_n")))
}

#' Propagate step-one uncertainty through fixed modal assignments
#'
#' The step-one data are the fit's own, as for [vcov()]: the `data` of
#' [three_step()] need carry only the outcome.
#' @param x,pieces,level,method The fit and analysed units of [three_step()].
#' @return A function appending covariance pseudo-rows to scaled contributions.
#'   Its estimator returns step-three estimates, or scores with a supplied
#'   implicit derivative transform.
#' @noRd
.multilpa_step_one_correction <- function(x, pieces, level, method) {
  stopifnot("`x` must be a multilpa fit" = inherits(x, "multilpa"),
            "`pieces` must describe the analysed units" = is.list(pieces))
  if (isTRUE(x$staged) || length(x$fixed %||% character()) > 0L ||
      .latents_has_constraints(x)) {
    stop(errorCondition(paste(
      "`step_one = \"estimated\"` needs the covariance of the estimated",
      "measurement parameters; a staged fit, one holding measurement",
      "blocks fixed or one with `constraints` does not carry it in the",
      "coordinates this correction steps in. Use",
      "`step_one = \"fixed\"` for inference conditional on the measurement."),
      class = "latents_unsupported_three_step", call = NULL))
  }
  if (identical(method, "modal")) return(NULL)
  covariance <- tryCatch(stats::vcov(x, scale = "unconstrained"),
                         error = function(condition) {
    condition$message <- paste(conditionMessage(condition),
                                '`step_one = "fixed"` still works without step-one inference.')
    stop(condition)
  })
  root <- .multilpa_covariance_root(covariance)
  prepared <- .multilpa_inference_matrix(x, .multilpa_resolve_data(x, NULL))
  centered <- x
  centered$means <- sweep(x$means, 2L, prepared$centers, "-")
  full <- .multilpa_coefficients(centered, "unconstrained")
  free <- .multilpa_free_index(x, "unconstrained")
  restore <- .multilpa_restore_held(full, free)
  theta <- unname(full[free])
  # Each coordinate is stepped on its own scale, as the Wald information is,
  # so the correction does not depend on the units of the data.
  direct <- if (is.null(x$extra_data$direct)) NULL else .latents_center_direct(
    x$extra_data, prepared$x, x$sampling_weights[x$group_index])$direct
  steps <- 1e-5 * .multilpa_coordinate_scale(x, direct)[free]
  function(clustered, estimator, transform = NULL) {
    at <- function(point) {
      parameters <- .multilpa_decode(restore(point), x)
      posterior <- .multilpa_expectation(prepared$x, x$group_index, parameters,
                                         prepared$codes, unname(x$sampling_weights),
                                         x$extra_data)
      at_units <- function(units) if (identical(level, "individuals")) {
        posterior$subject_posteriors[units, , drop = FALSE]
      } else posterior$group_posteriors[units, , drop = FALSE]
      updated <- pieces
      updated$posteriors <- at_units(pieces$kept)
      # The units that give the classification errors move with step one too.
      if (!is.null(pieces$step_one)) {
        updated$step_one$posteriors <- at_units(pieces$step_one$kept)
      }
      estimator(updated)
    }
    size <- length(at(theta))
    derivative <- vapply(seq_along(theta), function(j) {
      up <- down <- theta
      up[j] <- up[j] + steps[j]
      down[j] <- down[j] - steps[j]
      (at(up) - at(down)) / (2 * steps[j])
    }, numeric(size))
    derivative <- matrix(derivative, nrow = size)
    if (!is.null(transform)) derivative <- transform %*% derivative
    # Appended after CR1 and thin-class masking: these rows are covariance
    # contributions, not additional observations or independent clusters.
    rbind(clustered, t(derivative %*% root))
  }
}

#' A square root of a step-one covariance, positive semidefinite allowed
#'
#' A sandwich or a constrained model (person centring makes the profile-
#' weighted means sum to zero within every unit) gives a covariance of
#' deficient rank, which a Cholesky factor refuses; its zero directions
#' carry no variance and contribute nothing.
#' @param covariance A symmetric covariance matrix.
#' @return `L` with `L %*% t(L)` equal to `covariance`, or
#'   `latents_singular_information` for a materially indefinite matrix.
#' @noRd
.multilpa_covariance_root <- function(covariance) {
  decomposition <- eigen((covariance + t(covariance)) / 2, symmetric = TRUE)
  values <- decomposition$values
  if (any(values < -sqrt(.Machine$double.eps) * max(abs(values), 1e-300))) {
    stop(errorCondition(paste(
      "The step-one covariance is not positive semidefinite, so its uncertainty",
      "cannot be added; `step_one = \"fixed\"` still works."),
      class = "latents_singular_information", call = NULL))
  }
  decomposition$vectors %*% diag(sqrt(pmax(values, 0)), length(values))
}

#' Sum influence contributions over the independent units, scaled by CR1
#'
#' Shared by every three-step method: the contributions are summed within
#' each group (`vcov_type = "cluster"`) or kept per observation, and scaled by
#' `sqrt(G / (G - 1))`, which scales every variance and covariance formed from
#' them, class means and differences alike.
#' @param influence Units-by-classes influence contributions.
#' @param pieces The list from `.multilpa_level_assignments()`.
#' @param vcov_type `"cluster"` or `"independent"`.
#' @return The scaled contributions, one row per independent unit.
#' @noRd
.multilpa_step_clusters <- function(influence, pieces, vcov_type) {
  units <- if (identical(vcov_type, "cluster")) {
    pieces$group_index
  } else seq_len(nrow(influence))
  clustered <- rowsum(influence, units, reorder = FALSE)
  .multilpa_require_clusters(
    nrow(clustered), pieces$n_classes,
    what = "A cluster-robust standard error for the class outcome means",
    unit = if (identical(vcov_type, "cluster")) "independent groups" else "observations",
    alternative = if (identical(vcov_type, "cluster")) {
      paste("`vcov_type = \"independent\"` treats every observation as its own",
            "unit instead, which ignores the nesting and must be reported as",
            "having done so.")
    })
  clustered * sqrt(.inference_cluster_factor(nrow(clustered)))
}

#' Withhold the standard error of a class carried by a single unit
#'
#' The sandwich of a class mean sums each independent unit's influence,
#' `sum_i w_ik (y_i - mu_k) / T_k` over the unit's observations. When every
#' observation with weight in class `k` lies in one unit, that unit's sum is
#' zero by the definition of `mu_k`, so the variance is zero by construction
#' rather than estimated, and a contrast with that class would borrow the
#' other class's variance alone. The units carrying a class are counted by
#' Kish's effective number, `(sum r)^2 / sum r^2` of the absolute weights
#' summed within each unit (absolute because BCH weights can be negative):
#' 1 for one unit, 2 for two equal ones. Below 1.5 the class's column is set
#' to `NA`, with a `latents_small_classes` warning, the rule the ML step-three
#' model applies to its responsibilities.
#'
#' @param clustered The scaled unit contributions from
#'   `.multilpa_step_clusters()`, one column per class.
#' @param carrying Units-by-classes weights saying how much of each class an
#'   observation carries: the method's weights, or the ML responsibilities.
#' @param pieces The list from `.multilpa_level_assignments()`.
#' @param vcov_type `"cluster"` or `"independent"`.
#' @return `clustered`, with the columns of thinly carried classes `NA`.
#' @noRd
.multilpa_step_thin_classes <- function(clustered, carrying, pieces, vcov_type) {
  clustered[, .multilpa_step_thin(carrying, pieces, vcov_type)] <- NA_real_
  clustered
}

#' Which classes are carried by a single independent unit
#'
#' The rule of `.multilpa_step_thin_classes()`, with its warning, for a
#' caller whose contributions have several columns per class.
#' @param carrying,pieces,vcov_type As in `.multilpa_step_thin_classes()`.
#' @return One logical per class, `TRUE` for a thinly carried class.
#' @noRd
.multilpa_step_thin <- function(carrying, pieces, vcov_type) {
  carried <- abs(carrying)
  if (identical(vcov_type, "cluster")) {
    carried <- rowsum(carried, pieces$group_index, reorder = FALSE)
  }
  carriers <- colSums(carried)^2 / colSums(carried^2)
  thin <- !(carriers >= 1.5)
  if (any(thin)) {
    several <- sum(thin) > 1L
    warning(warningCondition(sprintf(paste(
      "%s %s %s carried by a single %s, so %s standard error%s cannot be",
      "estimated and %s reported as NA."),
      if (several) "Classes" else "Class", paste(which(thin), collapse = ", "),
      if (several) "are each" else "is",
      if (identical(vcov_type, "cluster")) "group" else "observation",
      if (several) "their" else "its", if (several) "s" else "",
      if (several) "are" else "is"),
      class = "latents_small_classes", call = NULL))
  }
  thin
}

#' Pairwise differences between class outcome means
#'
#' @param estimates The per-class weighted means.
#' @param clustered Group-summed influence contributions, one column per class.
#' @param level,method The call's level and method, carried into the result.
#' @param quantile The normal quantile for the interval.
#' @param adjust A [stats::p.adjust()] method applied across the pairs.
#' @param vcov_type The variance requested, carried into the result's attribute.
#' @return One row per unordered pair of classes.
#' @noRd
.multilpa_step_pairs <- function(estimates, clustered, level, method, quantile,
                                 adjust, vcov_type) {
  n_classes <- length(estimates)
  if (n_classes < 2L) {
    stop(errorCondition(
      "A single class has no other class to be compared with.",
      class = "latents_inseparable_classes", call = NULL))
  }
  pairs <- utils::combn(n_classes, 2L)
  difference <- estimates[pairs[2L, ]] - estimates[pairs[1L, ]]
  errors <- sqrt(colSums((clustered[, pairs[2L, ], drop = FALSE] -
                            clustered[, pairs[1L, ], drop = FALSE])^2))
  statistic <- rep(NA_real_, length(errors))
  valid <- is.finite(errors) & errors > 0
  statistic[valid] <- difference[valid] / errors[valid]
  raw <- rep(NA_real_, length(errors))
  raw[valid] <- 2 * stats::pnorm(-abs(statistic[valid]))
  result <- data.frame(
    level = level, method = method, class = pairs[2L, ],
    reference_class = pairs[1L, ], estimate = difference,
    standard_error = errors, statistic = statistic, p_value = raw,
    p_adjusted = stats::p.adjust(raw, method = adjust),
    conf_low = difference - quantile * errors,
    conf_high = difference + quantile * errors,
    row.names = NULL, stringsAsFactors = FALSE)
  attr(result, "adjust") <- adjust
  attr(result, "vcov_type") <- vcov_type
  column <- .latents_column
  percent <- format(100 * (2 * stats::pnorm(quantile) - 1))
  .latents_table(result, NULL,
                 sprintf("Distal outcome: class differences (%s, %s%% CI)", method, percent),
                 list(column("Class", "class", "integer"),
                      column("vs", "reference_class", "integer"),
                      column("Difference", "estimate"),
                      column(sprintf("%s%% CI", percent), c("conf_low", "conf_high"), "ci",
                             "estimate"),
                      column("p", "p_value", "p"),
                      column(sprintf("p (%s)", adjust), "p_adjusted", "p")))
}

#' The outcome, at the level being analysed
#' @return A numeric vector, one value per unit at that level.
#' @noRd
.multilpa_outcome_values <- function(object, data, outcome, level) {
  values <- data[[outcome]]
  .multilpa_check_row_count(object, data)
  if (identical(level, "individuals")) return(values)
  by_group <- split(values, object$group_index)
  constant <- vapply(by_group, function(v) length(unique(v)) == 1L, logical(1))
  if (!all(constant)) {
    stop(errorCondition(
      "For `level = \"groups\"` the outcome must be constant within each group.",
      class = "latents_bad_outcome", call = NULL))
  }
  vapply(by_group, function(v) v[[1L]], numeric(1))
}

#' Weights for the requested three-step method
#' @return A matrix with one row per unit and one column per class.
#' @noRd
.multilpa_step_weights <- function(pieces, method) {
  classes <- seq_len(pieces$n_classes)
  switch(method,
    bch = {
      inverse <- .multilpa_invert_errors(.multilpa_error_matrix(pieces))
      inverse[pieces$modal, , drop = FALSE]
    },
    proportional = pieces$posteriors,
    modal = vapply(classes, function(class) as.numeric(pieces$modal == class),
                   numeric(length(pieces$modal))))
}

#' Class-membership priors from a multinomial logit
#' @param gamma Coefficient matrix, predictors by non-reference classes.
#' @param design The model matrix.
#' @return A matrix of class probabilities, one row per unit.
#' @noRd
.multilpa_logit_prior <- function(gamma, design) {
  eta <- cbind(design %*% gamma, 0)
  scaled <- exp(eta - apply(eta, 1L, max))
  scaled / rowSums(scaled)
}

#' Regress latent class membership on covariates not used to define the classes,
#' correcting for classification error
#'
#' @description
#' `r3step()` regresses membership in the classes of a fitted model on
#' covariates that were not used to define them, holding the measurement
#' model fixed. Treating the assigned classes as known outcomes distorts the
#' associations; the three-step approach instead treats each assignment as
#' an imperfect indicator of the true class, with the classification-error
#' probabilities of the fitted model built into a multinomial logit.
#' Coefficients are changes in the log odds of a class
#' against the reference class, the last one, holding the other covariates
#' constant; their exponentials are odds ratios. A transition fit can also
#' have its initial state and transitions regressed on covariates, a
#' separate specification. The correction assumes the classification-error
#' probabilities do not vary with the covariates within a class; the
#' standard errors treat them as fixed and ignore the choice of class
#' solution, so interval coverage can fall below the nominal level when the
#' classes are poorly separated; inspect the error matrix with
#' `get_results(x, "classification_errors")`. Associations are not causal
#' effects.
#'
#' @param x The fitted model whose class membership is regressed. It must
#'   have no membership covariates, unless they are among `dif`. Accepted:
#'   * a profile or class fit from [lpa()], [lca()], [multilpa()] or
#'     [multilca()] (the default `family = "profiles"`): takes `covariates`;
#'   * an [lta()] fit with its default homogeneous first-order transitions,
#'     invariant measurement and continuous or categorical indicators:
#'     takes `covariates`, or `initial_covariates` and
#'     `transition_covariates`;
#'   * an [lta()] fit with occasion-specific or second-order transitions,
#'     or ordinal or count indicators, and invariant measurement: takes
#'     `initial_covariates` and `transition_covariates` only;
#'   * a trajectory model that classifies persons: [mixture_regression()]
#'     with `class_level = "group"`, with or without `random`, fitted
#'     without `membership` covariates and without `cluster`: takes
#'     `covariates`;
#'   * a fit with known classes ([lpa()] or [lca()] with `known_class`)
#'     whose profiles are shared (`invariance` other than `"none"`): takes
#'     `covariates`. One regression over every unit, with the classification
#'     errors pooled over the known classes as in [three_step()] (see its
#'     *Known classes*) and Mplus's manual three-step; an indicator of the
#'     known class can be one of the `covariates`. `level = "groups"` and
#'     `by_group_class = TRUE` raise `latents_bad_argument`.
#'
#'   Refused with `latents_unsupported_three_step`: a fit with membership
#'   covariates; the other `multilpa()` families (additive, dispersion and
#'   cross-level); an `lta()` fit with initial or transition covariates, a
#'   stayer class or, for `initial_covariates` and `transition_covariates`,
#'   occasion-specific measurement or more than one group class; a mixture
#'   regression that classifies observations; a multilevel growth
#'   mixture (`cluster`); and a fit with known classes under
#'   `invariance = "none"`. A fit with sampling weights raises
#'   `latents_unsupported_weights`, and one with a noise component
#'   `latents_unsupported_noise`.
#' @param data The data frame carrying the covariates, in the fit's row
#'   order; columns shared with the fit are checked row by row, and a frame
#'   that does not match raises `latents_bad_inference_data`.
#' @param covariates Names of numeric columns, complete and finite, that
#'   are not indicators of `x`. For `level = "groups"` each must be
#'   constant within a group; for a trajectory model, constant within a
#'   person and not part of the trajectory regression.
#' @param level Which class membership is predicted:
#'   * `"individuals"` (default): membership of the observations in the
#'     profiles (classes);
#'   * `"groups"`: membership of the groups in the group classes of a
#'     two-level fit.
#'
#'   A trajectory model has person classes only: leave `level` at its
#'   default (the result reports `level = "persons"` and the outcomes
#'   `class_1`, `class_2` and so on); `"groups"` raises
#'   `latents_bad_argument`.
#' @param ci_level Confidence level of the intervals (default 0.95).
#' @param vcov_type Covariance estimator of the coefficients:
#'   * `"robust"` (default): the sandwich clustered on the independent
#'     units (the fit's groups; the persons of a trajectory model or a
#'     transition chain). It needs more units than the regression has
#'     coefficients, and raises `latents_too_few_groups` otherwise;
#'   * `"observed"`: the inverse of the observed information, which treats
#'     every observation as independent in the pooled regression; with
#'     `by_group_class = TRUE`, the model-based variance of the two-level
#'     likelihood.
#' @param adjust Multiplicity correction of the p-values across the
#'   covariate terms of every non-reference class (not the intercepts),
#'   giving `p_adjusted`. One of the [stats::p.adjust()] methods:
#'   * `"BH"` (default): Benjamini-Hochberg, controls the false discovery
#'     rate;
#'   * `"holm"`, `"hochberg"`, `"hommel"`, `"bonferroni"`: control the
#'     family-wise error rate;
#'   * `"BY"`: Benjamini-Yekutieli, controls the false discovery rate under
#'     any dependence;
#'   * `"none"`: no correction (`p_adjusted` equals `p_value`).
#' @param by_group_class Whether the profile intercepts differ between
#'   group classes:
#'   * `FALSE` (default): one pooled multinomial logit, with one intercept
#'     per non-reference profile;
#'   * `TRUE`: the two-level form of the one-step model, with profile
#'     intercepts per group class, slopes shared across group classes, and
#'     the group-class proportions estimated jointly; the group classes
#'     then capture between-group differences in membership the covariates
#'     do not explain. Only for `level = "individuals"` on a profile or
#'     class fit; a transition fit, a trajectory model and
#'     `level = "groups"` raise `latents_bad_argument`.
#' @param initial_covariates,transition_covariates For an [lta()] fit with
#'   one group class: covariates of the profile at the first occasion
#'   (constant within a person) and of every transition (read at the
#'   destination occasion, so they may vary over occasions). Either one fits
#'   the three-step latent Markov model (see *Transition fits*) instead of
#'   the occasion-by-occasion profile regression; `covariates`, `level` and
#'   `by_group_class` are refused then (`latents_bad_argument`).
#' @param draws `NULL` (default) for the correction for classification error,
#'   or the number of pseudo-class draws (Wang, Brown and Bandeen-Roche 2005;
#'   a whole number of at least 2, Mplus uses 20). Each unit's class is then
#'   drawn that many times from its posterior class probabilities, the
#'   multinomial regression of the drawn class on the covariates is fitted
#'   in every draw without a correction, and the draws are pooled with
#'   Rubin's rules as in [three_step()] with `method = "pseudo_class"`; the
#'   table gains `method`, `df`, `within`, `between` and `fmi`. The slopes
#'   are attenuated towards zero when classification is uncertain. Call
#'   `set.seed()` first for a reproducible table. Not with `by_group_class`,
#'   `dif`, `initial_covariates`, `transition_covariates`, known classes or
#'   trajectory fits (`latents_unsupported_three_step`).
#' @param dif Covariates among `covariates` with differential item
#'   functioning: the step-one fit has a direct effect of them on an
#'   indicator, or has them as membership covariates. The classification
#'   errors are then computed in each category of the `dif` covariates (at
#'   most 10 values each), and each unit's assigned class is weighed by the
#'   errors of its own category (Vermunt and Magidson 2021, Latent GOLD's
#'   `dif =`). Every step-one covariate must be in `dif`, and every `dif`
#'   covariate must enter step one: errors computed within the categories of
#'   a covariate step one never used would absorb part of its effect on
#'   class membership (`latents_bad_argument`). Fit step one as
#'   they prescribe, with the `dif` covariates both as `profile_covariates`
#'   and in `direct_effects`: with the direct effects alone, the classes'
#'   dependence on the covariate leaks into the direct effects and the
#'   adjustment removes only part of the bias. Only for a profile or class
#'   fit at `level = "individuals"` without `by_group_class`; other fits
#'   raise `latents_unsupported_three_step`. Default: none.
#'
#' @return A `data.frame`, one row per coefficient.
#'
#'   With `covariates`: one row per non-reference class and term (the
#'   intercept and each covariate), with the columns `level`, `outcome`
#'   (the class the logit is for: `profile_1`, `group_class_1` or
#'   `class_1`), `term`, `estimate` (log odds against the last class),
#'   `standard_error`, `statistic` (the estimate over its standard error),
#'   `p_value`, `p_adjusted` (`NA` on the intercept rows), `conf_low` and
#'   `conf_high`. The attribute `reference_class` holds the number of the
#'   reference class; `vcov_type` and `adjust` are attributes too. With
#'   `by_group_class = TRUE` each non-reference profile has one intercept
#'   row per group class (`term` is `group_class_1`, `group_class_2` and so
#'   on), then the shared slopes; rows with `level = "groups"` hold the
#'   group-class logits, and the attributes `by_group_class` and
#'   `log_likelihood` are added.
#'
#'   With `initial_covariates` or `transition_covariates`: one row per
#'   coefficient of the step-three chain, with the columns `block`
#'   (`"initial"` or `"transition"`), `from` (the origin profile, `NA` for
#'   an initial logit), `to`, `term` and the estimate columns above
#'   (`p_adjusted` on the covariate terms), and the attributes
#'   `log_likelihood`, `classification_errors` (the step-two error matrix,
#'   rows the true profile), `vcov_type` and `adjust`. Initial logits are
#'   against the last profile, transition logits against staying, as in
#'   `lta(initial_covariates =, transition_covariates =)`.
#'
#'   Errors: `latents_unsupported_three_step`,
#'   `latents_unsupported_weights` and `latents_unsupported_noise` for a
#'   fit the correction does not cover (see `x`); `latents_bad_covariate`
#'   for a covariate that is an indicator of `x` (also of class
#'   `multilpa_indicator_reused`), that varies within a group or person
#'   where one value is needed, or that makes the design rank deficient;
#'   `latents_bad_data` when `data` lacks a named column;
#'   `latents_bad_inference_data` when `data` is not the fit's data;
#'   `latents_bad_argument` for any other invalid argument, including a
#'   covariate that is not numeric, complete and finite;
#'   `latents_inseparable_classes` for a fit with a single class at the
#'   level; `latents_too_few_groups` (see `vcov_type`);
#'   `latents_no_converge` when the regression does not converge; and
#'   `latents_boundary_fit` for a separated regression (see *Boundary
#'   estimates*). [latents-conditions] describes each class.
#'
#' @section Plot:
#' `plot()` on the result of `covariates` returns a ggplot: a forest plot of
#' the odds ratios `exp(estimate)` of every covariate, class by class, against
#' the reference class, on a log axis with a line at 1. The odds ratios, their
#' intervals and p-values (adjusted as `adjust` says) stand beside the points;
#' the intercepts are left out. Rows with a p-value below `1 - ci_level` are
#' shaded, with a filled point. `main` and `subtitle` replace the titles, and
#' `subset()` keeps some of the rows. The classes have the names and colours
#' of [label_profiles()]. The regressions of `initial_covariates` and
#' `transition_covariates` have no plot (`latents_nothing_to_plot`).
#'
#' @section Transition fits:
#' With `covariates` and `level = "individuals"`, an [lta()] fit is treated
#' occasion by occasion: the covariates predict the marginal profile at each
#' occasion, with the scores clustered by group under `"robust"`. That is
#' not a model of the initial state or the transitions.
#'
#' With `initial_covariates` or `transition_covariates`, each occasion is
#' classified from its own indicators by the transition fit's measurement
#' model (with the profile shares pooled over occasions) and assigned to its
#' modal profile; step three is a hidden Markov model for those assignments
#' with the classification errors fixed and the initial and transition
#' logits regressed on the covariates.
#' The transition fit's own posteriors are not used, because they draw on a
#' person's other occasions and their errors would not be independent across
#' occasions as step three assumes. The step-one fit must have one group
#' class and no covariates.
#' The step-three chain is homogeneous and first order, even when the
#' step-one transition structure varies over occasions or has higher order.
#' It uses one classification-error matrix pooled over occasions. Step-one
#' occasion-specific measurement is refused because its error probabilities
#' can change over occasions.
#'
#' @section Boundary estimates:
#' A step-three logit with a coefficient exceeding 20 in centred, scaled
#' design coordinates, or an average class probability at or below 1e-6
#' over the contributing design rows, is treated as separated or on a boundary. Wald
#' inference is refused for that regression (`latents_boundary_fit`), under
#' both covariance types; changing the covariance estimator does not make
#' the boundary regular.
#'
#' @references
#' Vermunt, J. K., & Magidson, J. (2021). How to perform three-step latent
#' class analysis in the presence of measurement non-invariance or
#' differential item functioning. *Structural Equation Modeling*, 28(3),
#' 356-364.
#'
#' @seealso [three_step()] for a distal outcome;
#'   `multilpa(profile_covariates = )` for the one-step alternative.
#' @examples
#' set.seed(21)
#' g <- rep(seq_len(50), each = 12)
#' x <- rnorm(600)
#' truth <- 1L + as.integer(runif(600) < plogis(-0.3 + 1.2 * x))
#' example_data <- data.frame(
#'   g = g, x = x,
#'   a = rnorm(600, ifelse(truth == 2L, 1.2, -1.2)),
#'   b = rnorm(600, ifelse(truth == 2L, 1.2, -1.2))
#' )
#' fit <- multilpa(example_data, c("a", "b"), "g", n_profiles = 2,
#'                 n_group_classes = 1, n_starts = 4, seed = 1)
#' # The log odds of profile 1 against profile 2, by the covariate `x`.
#' predictors <- r3step(fit, example_data, "x")
#' predictors
#' # The odds ratios with their intervals, as a forest plot.
#' if (requireNamespace("ggplot2", quietly = TRUE)) plot(predictors)
#'
#' # Three-step regression of transition probabilities on covariates.
#' moves <- lta(course_engagement,
#'              vars = c("browse", "lectures", "forum_read", "forum_post", "attendance"),
#'              id = "student", n_profiles = 2, time = "sequence", n_starts = 2, seed = 1)
#' r3step(moves, course_engagement, transition_covariates = "sequence")
#' @export
r3step <- function(x, data, covariates = character(),
                   level = c("individuals", "groups"), ci_level = 0.95,
                   vcov_type = c("robust", "observed"),
                   adjust = c("BH", "holm", "hochberg", "hommel",
                                "bonferroni", "BY", "none"),
                   by_group_class = FALSE, initial_covariates = character(),
                   transition_covariates = character(), dif = character(),
                   draws = NULL) {
  .latents_known_unsupported(x, "r3step")
  level <- .latents_match_formal(level)
  vcov_type <- .latents_match_formal(vcov_type)
  adjust <- .latents_match_formal(adjust)
  .r3step_pseudo_check(draws, x, by_group_class, dif, initial_covariates,
                       transition_covariates)
  if (length(initial_covariates) > 0L || length(transition_covariates) > 0L) {
    if (length(dif) > 0L) {
      stop(errorCondition(paste(
        "`dif` adjusts the membership regression of `covariates`; it does not",
        "apply to `initial_covariates` or `transition_covariates`."),
        class = "latents_bad_argument", call = NULL))
    }
    chain <- .latents_relabel(
      .r3step_transitions(x, data, covariates, level, ci_level, vcov_type,
                          adjust, by_group_class, initial_covariates,
                          transition_covariates), x)
    return(.step3_mark(chain, x, paste(
      "The regression of an initial state and of transitions has no plot;",
      "`covariates` gives the regression of membership, which has one."),
      "individuals", .lta_arguments(x)$n_profiles))
  }
  # The table as it is returned: the classes named, ready for plot().
  finish <- function(result, method = "ml") {
    .step3_mark(.latents_relabel(result, x), x, "membership", level, pieces$n_classes,
                covariates = colnames(design)[-1L], ci_level = ci_level, method = method)
  }
  trajectory <- .trajectory_is_fit(x)
  if (!trajectory) .multilpa_refuse_noise(x, "r3step()")
  if (.latents_is_weighted(x)) .latents_refuse_weights("`r3step()` yet")
  if (.latents_has_design(x)) .latents_refuse_design("`r3step()` yet")
  # Classed as three_step() classes the same mistakes (review 2026-10-27, INF-6).
  .latents_check_data_frame(data, substitute(data))
  .latents_require(
    "`covariates` must be a character vector naming at least one column of `data`" =
      is.character(covariates) && length(covariates) >= 1L && !anyNA(covariates))
  .r3step_check_columns(data, covariates, "covariates")
  .step3_check_dif(x, data, dif, covariates, level, by_group_class)
  .latents_require(
    "`covariates` must be numeric" =
      all(vapply(data[covariates], is.numeric, logical(1))),
    "`covariates` must not be missing" = !anyNA(data[covariates]),
    "`covariates` must be finite" =
      all(vapply(data[covariates], function(value) all(is.finite(value)), logical(1))),
    "`ci_level` must be a single number in (0, 1)" =
      is.numeric(ci_level) && length(ci_level) == 1L && is.finite(ci_level) &&
      ci_level > 0 && ci_level < 1,
    "`by_group_class` must be TRUE or FALSE" =
      is.logical(by_group_class) && length(by_group_class) == 1L &&
      !is.na(by_group_class)
  )
  if (trajectory) {
    # Trajectory models classify persons: one covariate value per person.
    if (identical(level, "groups") || by_group_class) {
      stop(errorCondition(paste(
        "A trajectory model classifies persons and has no group classes, so",
        "`level = \"groups\"` and `by_group_class = TRUE` do not apply."),
        class = "latents_bad_argument", call = NULL))
    }
    prepared <- .trajectory_r3step_inputs(x, data, covariates)
    pieces <- prepared$pieces
    design <- prepared$design
    level <- "persons"
  } else if (inherits(x, "multilpa_known_class")) {
    .latents_known_three_step_check(level, "fixed", by_group_class)
    .latents_known_check_covariates(x, covariates)
    # One regression over every classified unit of every known class, with
    # the classification errors pooled over the known classes.
    pieces <- .latents_known_three_step_pieces(x)
    .latents_known_check_data(x, data)
    design <- .multilpa_r3step_design(x, data, covariates, level)[pieces$kept, ,
                                                                   drop = FALSE]
  } else {
    .multilpa_check_three_step_fit(x, covariates_allowed = length(dif) > 0L)
    if (by_group_class && !identical(level, "individuals")) {
      stop(errorCondition(paste(
        "`by_group_class = TRUE` gives each group class its own profile",
        "intercepts, so it applies to `level = \"individuals\"` only."),
        class = "latents_bad_argument", call = NULL))
    }
    if (by_group_class && inherits(x, "multilpa_transitions")) {
      stop(errorCondition(paste(
        "`by_group_class = TRUE` is not available for a transition fit, whose",
        "group classes govern transitions rather than a profile mix."),
        class = "latents_bad_argument", call = NULL))
    }
    reused <- intersect(covariates, .multilpa_measured_items(x))
    if (length(reused) > 0L) {
      stop(errorCondition(sprintf(
        "Measurement indicator(s) %s already helped define the fitted classes and cannot be used as external predictors.",
        paste(sprintf("`%s`", reused), collapse = ", ")),
        class = c("multilpa_indicator_reused", "latents_bad_covariate"),
        call = NULL))
    }
    pieces <- .multilpa_level_assignments(x, level)
    .multilpa_check_row_count(x, data)
    .multilpa_check_alignment(x, data)
    .r3step_require_classes(pieces)
    design <- .multilpa_r3step_design(x, data, covariates, level)[pieces$kept, ,
                                                                   drop = FALSE]
  }
  .r3step_require_classes(pieces)
  errors <- .multilpa_error_matrix(pieces)
  if (by_group_class) {
    if (identical(vcov_type, "robust")) {
      .multilpa_require_clusters(
        length(unique(pieces$group_index)),
        (x$n_group_classes + length(covariates)) * (pieces$n_classes - 1L) +
          x$n_group_classes - 1L,
        what = "A cluster-robust covariance for the membership regression",
        alternative = paste("`vcov_type = \"observed\"` uses the model-based",
                            "information instead."))
    }
    return(finish(.multilpa_r3step_by_group_class(
      x, design[, -1L, drop = FALSE], pieces, errors, ci_level, vcov_type,
      adjust)))
  }
  ## The likelihood of the assigned class, given the covariates and an error
  ## matrix fixed at its step-one value; with `dif`, the error matrix of the
  ## unit's category of the DIF covariates.
  by_assigned <- if (length(dif) > 0L) {
    .step3_dif_assigned(pieces, .step3_dif_groups(data[pieces$kept, , drop = FALSE],
                                                  dif))$by_assigned
  } else t(errors)[pieces$modal, , drop = FALSE]
  ## Refuse a sandwich the groups cannot support before paying for the fit.
  if (identical(vcov_type, "robust")) {
    .multilpa_require_clusters(
      length(unique(pieces$group_index)), ncol(design) * (pieces$n_classes - 1L),
      what = "A cluster-robust covariance for the membership regression",
      alternative = paste("`vcov_type = \"observed\"` uses the model-based",
                          "information instead, which does not allow for the",
                          "nesting."))
  }
  if (!is.null(draws)) {
    # Pseudo-class draws: the multinomial logit of each draw's classes, with
    # no classification error (each unit is its drawn class), pooled.
    return(finish(.step3_pseudo_class(pieces, draws, ci_level, adjust, function(drawn) {
      fitted <- .r3step_pooled(drawn, design, drawn$posteriors, vcov_type)
      .multilpa_r3step_frame(fitted$estimates, fitted$covariance, colnames(design),
                             pieces$n_classes - 1L, pieces$n_classes, level, ci_level,
                             vcov_type, adjust)
    }), "pseudo_class"))
  }
  fitted <- .r3step_pooled(pieces, design, by_assigned, vcov_type)
  finish(.multilpa_r3step_frame(fitted$estimates, fitted$covariance, colnames(design),
                                pieces$n_classes - 1L, pieces$n_classes, level, ci_level,
                                vcov_type, adjust))
}

#' The pooled R3STEP multinomial logit with the classification errors fixed
#'
#' @param pieces The analysed units.
#' @param design The model matrix, intercept first, in the covariates' units.
#' @param by_assigned Units by classes, `D[k, W_i]`.
#' @param vcov_type `"robust"` (clustered on `pieces$group_index`) or
#'   `"observed"`.
#' @return A list: `estimates` (the logit coefficients, term within
#'   non-reference class, against the last class), `covariance` and `prior`
#'   (units by classes, the fitted class probabilities).
#' @noRd
.r3step_pooled <- function(pieces, design, by_assigned, vcov_type) {
  ## The search runs on orthonormal coordinates of the design, which move with
  ## neither the units nor the origin of a covariate; a covariate held far from
  ## zero relative to its spread is otherwise nearly collinear with the
  ## intercept, and BFGS then stops far from the maximum or not at all.
  basis <- .r3step_design_basis(design) %||%
    diag(.multilpa_design_scale(design), ncol(design))
  design <- t(backsolve(basis, t(design), transpose = TRUE))
  n_free <- pieces$n_classes - 1L
  shape <- function(theta) matrix(theta, ncol(design), n_free)
  objective <- function(theta) {
    prior <- .multilpa_logit_prior(shape(theta), design)
    -sum(log(pmax(rowSums(prior * by_assigned), 1e-300)))
  }
  score_rows <- function(theta) {
    prior <- .multilpa_logit_prior(shape(theta), design)
    joint <- prior * by_assigned
    posterior <- joint / rowSums(joint)
    residual <- (posterior - prior)[, seq_len(n_free), drop = FALSE]
    do.call(cbind, lapply(seq_len(n_free), function(k) design * residual[, k]))
  }
  gradient <- function(theta) -colSums(score_rows(theta))

  ## The likelihood with the error matrix held fixed is not concave. When a
  ## covariate nearly separates the classes it can hold a ridge whose basin
  ## BFGS enters from zero and settles on, far from the finite maximum (Mplus
  ## UG ex7.3: -log L 81.7 on the ridge against 62.6 at the maximum). The
  ## proportional-assignment estimate, a multinomial logit weighted by the
  ## posteriors, is concave and finite and lies in the maximum's basin; the
  ## search runs from it and from zero and keeps the better converged end.
  proportional_objective <- function(theta) {
    prior <- .multilpa_logit_prior(shape(theta), design)
    -sum(pieces$posteriors * log(pmax(prior, 1e-300)))
  }
  proportional_gradient <- function(theta) {
    prior <- .multilpa_logit_prior(shape(theta), design)
    residual <- (pieces$posteriors - prior)[, seq_len(n_free), drop = FALSE]
    -colSums(do.call(cbind, lapply(seq_len(n_free), function(k) design * residual[, k])))
  }
  control <- list(maxit = 1000L, reltol = 1e-12)
  zero <- rep(0, ncol(design) * n_free)
  starts <- list(zero, stats::optim(zero, proportional_objective, proportional_gradient,
                                    method = "BFGS", control = control)$par)
  attempts <- lapply(starts, function(start)
    stats::optim(start, objective, gradient, method = "BFGS", control = control))
  converged <- vapply(attempts, function(attempt) identical(attempt$convergence, 0L),
                      logical(1))
  if (!any(converged)) {
    stop(errorCondition(
      sprintf("The membership regression did not converge (optim code %d).",
              attempts[[1L]]$convergence),
      class = "latents_no_converge", call = NULL))
  }
  attempts <- attempts[converged]
  fitted <- attempts[[which.min(vapply(attempts, `[[`, numeric(1), "value"))]]
  .r3step_require_interior(shape(fitted$par), design)
  information <- .multilpa_observed_hessian(
    function(step) objective(fitted$par + step),
    function(step) gradient(fitted$par + step),
    rep(1, length(fitted$par)), 1e-4)
  covariance <- information$inverse
  if (identical(vcov_type, "robust")) {
    scores <- rowsum(score_rows(fitted$par), pieces$group_index, reorder = FALSE)
    covariance <- .inference_sandwich(covariance, .multilpa_cross_product(scores),
                                      nrow(scores))
  }
  ## Back to the covariates' own units and origin, one logit column at a time.
  natural <- kronecker(diag(n_free), backsolve(basis, diag(ncol(design))))
  estimates <- as.vector(natural %*% fitted$par)
  list(estimates = estimates, covariance = natural %*% covariance %*% t(natural),
       prior = .multilpa_logit_prior(shape(fitted$par), design))
}

#' Refuse a membership regression on a single class
#' @param pieces The level's assignments.
#' @return `NULL`, invisibly, or `latents_inseparable_classes`.
#' @noRd
.r3step_require_classes <- function(pieces) {
  if (pieces$n_classes < 2L) {
    stop(errorCondition(
      "A single class has no membership to predict.",
      class = "latents_inseparable_classes", call = NULL))
  }
  invisible(NULL)
}

#' Refuse covariate names that `data` does not have
#' @param data A data frame.
#' @param columns The names given.
#' @param argument The argument's name, for the message.
#' @return `NULL`, invisibly, or `latents_bad_data`.
#' @noRd
.r3step_check_columns <- function(data, columns, argument) {
  absent <- setdiff(columns, names(data))
  if (length(absent) == 0L) return(invisible(NULL))
  stop(errorCondition(sprintf(
    "`%s` names %s, which `data` does not have.%s", argument,
    .latents_name_list(absent), .latents_did_you_mean(absent, names(data))),
    class = "latents_bad_data", call = NULL))
}

#' r3step() with covariates of the initial profile and of the transitions
#' @return The table of `.lta_three_step()`.
#' @noRd
.r3step_transitions <- function(x, data, covariates, level, ci_level, vcov_type,
                                adjust, by_group_class, initial_covariates,
                                transition_covariates) {
  bad_argument <- function(message) {
    stop(errorCondition(message, class = "latents_bad_argument", call = NULL))
  }
  if (!inherits(x, c("multilpa_transitions", "multilpa_lta"))) {
    bad_argument(paste(
      "`initial_covariates` and `transition_covariates` apply to a transition",
      "model fitted by lta(); for profile membership use `covariates`."))
  }
  if (length(covariates) > 0L || !identical(level, "individuals") || by_group_class) {
    bad_argument(paste(
      "A three-step transition model takes `initial_covariates` and",
      "`transition_covariates` only: not `covariates`, `level` or",
      "`by_group_class`."))
  }
  if (.latents_is_weighted(x)) .latents_refuse_weights("`r3step()` yet")
  named <- function(value) is.character(value) && !anyNA(value) && !anyDuplicated(value)
  .latents_check_data_frame(data)
  .latents_require(
    "`initial_covariates` must be distinct column names of `data`" =
      named(initial_covariates),
    "`transition_covariates` must be distinct column names of `data`" =
      named(transition_covariates),
    "`ci_level` must be a single number in (0, 1)" =
      is.numeric(ci_level) && length(ci_level) == 1L && is.finite(ci_level) &&
      ci_level > 0 && ci_level < 1)
  .r3step_check_columns(data, initial_covariates, "initial_covariates")
  .r3step_check_columns(data, transition_covariates, "transition_covariates")
  .lta_three_step(x, data, initial_covariates, transition_covariates, ci_level,
                  vcov_type, adjust)
}

#' The covariate design at the level being analysed
#' @return A model matrix with an intercept.
#' @noRd
.multilpa_r3step_design <- function(object, data, covariates, level) {
  .multilpa_check_row_count(object, data)
  values <- data[covariates]
  if (identical(level, "groups")) {
    constant <- vapply(values, function(column) {
      all(vapply(split(column, object$group_index),
                 function(v) length(unique(v)) == 1L, logical(1)))
    }, logical(1))
    if (!all(constant)) {
      stop(errorCondition(
        "For `level = \"groups\"` every covariate must be constant within a group.",
        class = "latents_bad_covariate", call = NULL))
    }
    values <- values[!duplicated(object$group_index), , drop = FALSE]
  }
  .multilpa_r3step_check_rank(cbind(`(Intercept)` = 1, as.matrix(values)))
}

#' Refuse a rank-deficient R3STEP design
#' @param design A model matrix with an intercept.
#' @return `design`, or `latents_bad_covariate`.
#' @noRd
.multilpa_r3step_check_rank <- function(design) {
  if (is.null(.r3step_design_basis(design))) {
    stop(errorCondition(
      "The covariate design is rank deficient; remove constant or collinear predictors.",
      class = "latents_bad_covariate", call = NULL))
  }
  design
}

#' Orthonormal logit coordinates without a covariate-origin rank artefact
#'
#' Factor the centred, standardized design first and map its upper-triangular
#' factor back to the original coordinates. Direct QR of an intercept and a
#' predictor near 1e8 can lose rank even when their centred design is regular.
#' @param design A numeric design matrix with a leading column of ones.
#' @return An upper-triangular coordinate basis, or `NULL` for a deficient design.
#' @noRd
.r3step_design_basis <- function(design) {
  stopifnot(is.matrix(design), is.numeric(design), ncol(design) >= 1L,
            all(is.finite(design)), all(design[, 1L] == 1))
  if (ncol(design) == 1L) return(.multilpa_design_basis(design))
  centre <- colMeans(design[, -1L, drop = FALSE])
  centered <- sweep(design[, -1L, drop = FALSE], 2L, centre, "-")
  spread <- sqrt(colMeans(centered^2))
  if (any(!is.finite(spread)) || any(spread <= 0)) return(NULL)
  standardized <- cbind(1, sweep(centered, 2L, spread, "/"))
  basis <- .multilpa_design_basis(standardized)
  if (is.null(basis)) return(NULL)
  restore <- diag(c(1, spread), ncol(design))
  restore[1L, -1L] <- centre
  basis %*% restore
}

#' Refuse Wald inference for separated or empty step-three logit classes
#'
#' Coefficients are checked in orthonormal design coordinates, independently
#' of the units and origin of the supplied covariates. A class that has
#' negligible average probability over the design is a boundary even when its
#' intercept has not reached the coefficient limit.
#' @param coefficients A matrix with one row per design term and one column
#'   per non-reference logit.
#' @param design The contributing rows of that logit's design.
#' @param limit Largest absolute coefficient in orthonormal coordinates.
#' @param min_probability Largest probability treated as zero.
#' @return `NULL`, invisibly, or `latents_boundary_fit`.
#' @noRd
.r3step_require_interior <- function(coefficients, design, limit = 20,
                                      min_probability = 1e-6) {
  stopifnot(is.matrix(coefficients), is.matrix(design),
            nrow(coefficients) == ncol(design), ncol(coefficients) >= 1L,
            nrow(design) >= 1L)
  basis <- .r3step_design_basis(design)
  scaled <- if (is.null(basis)) {
    coefficients * .multilpa_design_scale(design)
  } else basis %*% coefficients
  probabilities <- .multilpa_logit_prior(coefficients, design)
  if (any(!is.finite(scaled)) ||
      any(abs(scaled) > limit) ||
      any(colMeans(probabilities) <= min_probability)) {
    stop(errorCondition(paste(
      "The step-three regression has separated or boundary logits, so finite",
      "Wald standard errors and tests are unavailable. Check sparse classes",
      "and transitions or reduce the membership covariates."),
      class = "latents_boundary_fit", call = NULL))
  }
  invisible(NULL)
}

#' Wald standard errors of a membership regression, refusing negative variances
#'
#' A negative diagonal says the information is not positive definite there:
#' that coefficient has no Wald standard error, which used to be reported as
#' 0. It is `NA`, with a `latents_singular_information` warning. Shared by the
#' pooled regression and the one with group-class intercepts.
#'
#' @param covariance The coefficients' covariance matrix.
#' @return One standard error per coefficient, `NA` where the variance is
#'   negative or not finite.
#' @noRd
.multilpa_r3step_standard_errors <- function(covariance) {
  variances <- diag(covariance)
  if (any(is.finite(variances) & variances < 0)) {
    warning(warningCondition(paste(
      "The covariance of the membership regression is not positive definite:",
      "some coefficients are not identified at this estimate, and their",
      "standard errors are NA."), class = "latents_singular_information",
      call = NULL))
  }
  valid <- is.finite(variances) & variances >= 0
  errors <- rep(NA_real_, length(variances))
  errors[valid] <- sqrt(variances[valid])
  errors
}

#' Assemble the R3STEP coefficient table
#' @return One row per non-reference class and term.
#' @noRd
.multilpa_r3step_frame <- function(estimates, covariance, terms, n_free,
                                   n_classes, level, ci_level, vcov_type,
                                   adjust) {
  errors <- .multilpa_r3step_standard_errors(covariance)
  statistic <- rep(NA_real_, length(errors))
  valid <- is.finite(errors) & errors > 0
  statistic[valid] <- estimates[valid] / errors[valid]
  quantile <- .inference_critical(ci_level, "one_minus")
  # Named as parameter_inference() names the same classes.
  prefix <- switch(level, groups = "group_class_", persons = "class_", "profile_")
  labels <- expand.grid(term = terms, outcome = paste0(prefix, seq_len(n_free)),
                        stringsAsFactors = FALSE)
  raw <- rep(NA_real_, length(errors))
  raw[valid] <- 2 * stats::pnorm(-abs(statistic[valid]))
  ## The intercepts are estimated, not tested: correcting across them would
  ## enlarge the family with hypotheses nobody asked about and make every
  ## covariate look less significant than the data say.
  tested <- labels$term != "(Intercept)"
  adjusted <- rep(NA_real_, length(raw))
  adjusted[tested] <- stats::p.adjust(raw[tested], method = adjust)
  result <- data.frame(
    level = level, outcome = labels$outcome, term = labels$term,
    estimate = estimates, standard_error = errors, statistic = statistic,
    p_value = raw, p_adjusted = adjusted,
    conf_low = estimates - quantile * errors,
    conf_high = estimates + quantile * errors,
    row.names = NULL, stringsAsFactors = FALSE)
  attr(result, "reference_class") <- n_classes
  attr(result, "level") <- ci_level
  attr(result, "vcov_type") <- vcov_type
  attr(result, "adjust") <- adjust
  result
}

#' R3STEP with an intercept for every group class
#'
#' The membership regression of [r3step()] for profiles, with the two-level
#' structure the one-step model has: each group class has its own profile
#' intercepts, the covariate slopes are shared across group classes, and a
#' group's observations share one latent group class. With the step-one error
#' matrix `E` held fixed, a group's likelihood is
#' `sum_h eta_h prod_i sum_k pi_hk(z_i) E[k, a_i]`, where `a_i` is the assigned
#' profile. Its scores are posterior-weighted residuals, summed within group,
#' so the observed information and the group-clustered sandwich both come from
#' the same per-group rows.
#'
#' @param x The step-one fit.
#' @param z The covariate matrix, one row per observation, no intercept.
#' @param pieces The result of `.multilpa_level_assignments()` for individuals.
#' @param errors The step-one classification-error matrix.
#' @param ci_level,vcov_type,adjust As for [r3step()].
#' @return The tidy table [r3step()] returns, with group-class intercept rows
#'   and the group-class logits.
#' @noRd
.multilpa_r3step_by_group_class <- function(x, z, pieces, errors, ci_level,
                                            vcov_type, adjust) {
  model <- .multilpa_r3step_group_model(x, z, pieces, errors)
  n_classes <- pieces$n_classes
  n_free <- n_classes - 1L
  n_group_classes <- x$n_group_classes
  fitted <- stats::optim(model$start, model$objective, model$gradient,
                         method = "BFGS",
                         control = list(maxit = 1000L, reltol = 1e-12))
  if (!identical(fitted$convergence, 0L)) {
    stop(errorCondition(
      sprintf("The membership regression did not converge (optim code %d).",
              fitted$convergence),
      class = "latents_no_converge", call = NULL))
  }
  model$check_interior(fitted$par)
  information <- .multilpa_observed_hessian(
    function(step) model$objective(fitted$par + step),
    function(step) model$gradient(fitted$par + step),
    rep(1, length(fitted$par)), 1e-4)
  covariance <- information$inverse
  if (identical(vcov_type, "robust")) {
    scores <- model$group_scores(fitted$par)
    covariance <- .inference_sandwich(covariance, .multilpa_cross_product(scores),
                                      nrow(scores))
  }
  ## Back to the units and origin the covariates arrived in.
  estimates <- as.vector(model$transform %*% fitted$par)
  covariance <- model$transform %*% covariance %*% t(model$transform)
  .multilpa_r3step_group_frame(estimates, covariance, colnames(z), n_free,
                               n_group_classes, n_classes, ci_level, vcov_type,
                               adjust, -fitted$value)
}

#' The likelihood of R3STEP with group-class intercepts
#'
#' @param x The step-one fit.
#' @param z The covariate matrix, one row per observation, no intercept.
#' @param pieces The result of `.multilpa_level_assignments()` for individuals.
#' @param errors The step-one classification-error matrix.
#' @return A list with `objective` (negative log likelihood), `gradient`,
#'   `group_scores` (one row per group), `start`, and `transform`, the matrix
#'   that returns the search coordinates to the covariates' own units and
#'   origin.
#' @noRd
.multilpa_r3step_group_model <- function(x, z, pieces, errors) {
  n_classes <- pieces$n_classes
  n_free <- n_classes - 1L
  n_group_classes <- x$n_group_classes
  n_covariates <- ncol(z)
  group_index <- pieces$group_index
  n_groups <- max(group_index)
  by_assigned <- t(errors)[pieces$modal, , drop = FALSE]
  ## The search runs on the orthonormal coordinates of `cbind(1, z)` (see
  ## `.multilpa_design_basis()`), which move with neither the units nor the
  ## origin of a covariate. With `cbind(1, z) = Q R`, `z = r' + Q_z R_z`, so
  ## `alpha_h + z beta = (alpha_h + r' beta) + Q_z (R_z beta)`: the search
  ## estimates the bracketed intercepts and `R_z beta`, and `transform` maps
  ## them back to the covariates' own units and origin.
  basis <- .r3step_design_basis(cbind(1, z))
  shift <- if (is.null(basis)) rep(0, n_covariates) else basis[1L, -1L]
  slope_basis <- if (is.null(basis)) {
    diag(.multilpa_design_scale(z), n_covariates)
  } else basis[-1L, -1L, drop = FALSE]
  scaled_z <- t(backsolve(slope_basis, t(sweep(z, 2L, shift, "-")),
                          transpose = TRUE))
  n_alpha <- n_group_classes * n_free
  n_beta <- n_covariates * n_free
  slope_inverse <- backsolve(slope_basis, diag(n_covariates))
  ## beta = R_z^-1 beta'; alpha_h = alpha'_h - r' R_z^-1 beta'.
  transform <- diag(n_alpha + n_beta + n_group_classes - 1L)
  transform[n_alpha + seq_len(n_beta), n_alpha + seq_len(n_beta)] <-
    kronecker(diag(n_free), slope_inverse)
  transform[seq_len(n_alpha), n_alpha + seq_len(n_beta)] <-
    kronecker(diag(n_free), -matrix(1, n_group_classes, 1L) %*%
                (shift %*% slope_inverse))
  unpack <- function(theta) {
    list(alpha = matrix(theta[seq_len(n_alpha)], n_group_classes, n_free),
         beta = matrix(theta[n_alpha + seq_len(n_beta)], n_covariates, n_free),
         gamma = theta[n_alpha + n_beta + seq_len(n_group_classes - 1L)])
  }
  pieces_at <- function(theta) {
    parameters <- unpack(theta)
    slope_part <- scaled_z %*% parameters$beta
    per_class <- lapply(seq_len(n_group_classes), function(h) {
      linear <- cbind(sweep(slope_part, 2L, parameters$alpha[h, ], "+"), 0)
      prior <- exp(linear - apply(linear, 1L, max))
      prior <- prior / rowSums(prior)
      joint <- prior * by_assigned
      marginal <- pmax(rowSums(joint), 1e-300)
      list(prior = prior, posterior = joint / marginal,
           evidence = as.vector(rowsum(log(marginal), group_index, reorder = FALSE)))
    })
    log_eta <- c(parameters$gamma, 0)
    log_eta <- log_eta - .multilpa_log_sum_exp(matrix(log_eta, 1L))
    scores <- sweep(vapply(per_class, `[[`, numeric(n_groups), "evidence"),
                    2L, log_eta, "+")
    log_group <- .multilpa_log_sum_exp(scores)
    list(per_class = per_class, eta = exp(log_eta),
         group_posteriors = exp(sweep(scores, 1L, log_group, "-")),
         log_likelihood = sum(log_group))
  }
  group_scores <- function(theta) {
    state <- pieces_at(theta)
    residuals <- lapply(state$per_class, function(piece) {
      (piece$posterior - piece$prior)[, seq_len(n_free), drop = FALSE]
    })
    alpha_block <- do.call(cbind, lapply(seq_len(n_free), function(k) {
      vapply(seq_len(n_group_classes), function(h) {
        state$group_posteriors[, h] *
          as.vector(rowsum(residuals[[h]][, k], group_index, reorder = FALSE))
      }, numeric(n_groups))
    }))
    beta_block <- do.call(cbind, lapply(seq_len(n_free), function(k) {
      Reduce(`+`, lapply(seq_len(n_group_classes), function(h) {
        state$group_posteriors[, h] *
          rowsum(scaled_z * residuals[[h]][, k], group_index, reorder = FALSE)
      }))
    }))
    gamma_block <- sweep(state$group_posteriors[, seq_len(n_group_classes - 1L),
                                                drop = FALSE],
                         2L, state$eta[seq_len(n_group_classes - 1L)], "-")
    cbind(alpha_block, beta_block, gamma_block)
  }
  objective <- function(theta) -pieces_at(theta)$log_likelihood
  gradient <- function(theta) -colSums(group_scores(theta))

  ## Started from the step-one solution: the profile mix within each group
  ## class, no slopes, and the group-class proportions.
  mix <- pmax(x$profile_probabilities, 1e-8)
  start <- c(as.vector(log(mix[, seq_len(n_free), drop = FALSE] / mix[, n_classes])),
             rep(0, n_beta),
             log(pmax(x$group_probabilities[seq_len(n_group_classes - 1L)], 1e-8) /
                   max(x$group_probabilities[n_group_classes], 1e-8)))
  check_interior <- function(theta) {
    parameters <- unpack(theta)
    invisible(lapply(seq_len(n_group_classes), function(h) {
      .r3step_require_interior(rbind(parameters$alpha[h, ], parameters$beta),
                               cbind(1, scaled_z))
    }))
    if (length(parameters$gamma) > 0L) {
      .r3step_require_interior(matrix(parameters$gamma, 1L),
                               matrix(1, n_groups, 1L))
    }
    invisible(NULL)
  }
  list(objective = objective, gradient = gradient, group_scores = group_scores,
       start = start, transform = transform, check_interior = check_interior)
}

#' Assemble the table of R3STEP with group-class intercepts
#' @return One row per coefficient: profile intercepts for every group class,
#'   the shared slopes, then the group-class logits.
#' @noRd
.multilpa_r3step_group_frame <- function(estimates, covariance, terms, n_free,
                                         n_group_classes, n_classes, ci_level,
                                         vcov_type, adjust, log_likelihood) {
  errors_se <- .multilpa_r3step_standard_errors(covariance)
  ## Alpha is group classes by free classes and beta covariates by free
  ## classes, both stored column-major, so `expand.grid()` with the row index
  ## varying fastest labels them in the order they are packed.
  alpha_labels <- expand.grid(term = paste0("group_class_", seq_len(n_group_classes)),
                              outcome = paste0("profile_", seq_len(n_free)),
                              stringsAsFactors = FALSE)
  beta_labels <- expand.grid(term = terms,
                             outcome = paste0("profile_", seq_len(n_free)),
                             stringsAsFactors = FALSE)
  labels <- rbind(
    data.frame(level = "individuals", outcome = alpha_labels$outcome,
               term = alpha_labels$term, stringsAsFactors = FALSE),
    data.frame(level = "individuals", outcome = beta_labels$outcome,
               term = beta_labels$term, stringsAsFactors = FALSE),
    data.frame(level = rep("groups", n_group_classes - 1L),
               outcome = sprintf("group_class_%d", seq_len(n_group_classes - 1L)),
               term = rep("(Intercept)", n_group_classes - 1L),
               stringsAsFactors = FALSE))
  statistic <- rep(NA_real_, length(estimates))
  valid <- is.finite(errors_se) & errors_se > 0
  statistic[valid] <- estimates[valid] / errors_se[valid]
  raw <- rep(NA_real_, length(estimates))
  raw[valid] <- 2 * stats::pnorm(-abs(statistic[valid]))
  ## Only the covariate slopes are tested; intercepts and the group-class
  ## logits are estimated, not hypotheses, as in the pooled regression.
  tested <- labels$level == "individuals" & labels$term %in% terms
  adjusted <- rep(NA_real_, length(raw))
  adjusted[tested] <- stats::p.adjust(raw[tested], method = adjust)
  quantile <- .inference_critical(ci_level, "one_minus")
  result <- data.frame(
    labels, estimate = estimates, standard_error = errors_se,
    statistic = statistic, p_value = raw, p_adjusted = adjusted,
    conf_low = estimates - quantile * errors_se,
    conf_high = estimates + quantile * errors_se,
    row.names = NULL, stringsAsFactors = FALSE)
  attr(result, "reference_class") <- n_classes
  attr(result, "vcov_type") <- vcov_type
  attr(result, "adjust") <- adjust
  attr(result, "by_group_class") <- TRUE
  attr(result, "log_likelihood") <- log_likelihood
  result
}

#' Every item that entered a fit's measurement model
#'
#' The fit's indicators and, for a fit with `local_dependence`, the items each
#' joint indicator was made from: `"a:b"` stands in `vars`, and `"a"` and
#' `"b"` helped define the classes just as much.
#' @param x A fitted model.
#' @return A character vector of column names.
#' @noRd
.multilpa_measured_items <- function(x) {
  unique(c(x$vars, x$original_vars))
}
