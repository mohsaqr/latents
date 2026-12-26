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

#' Compare latent classes on an outcome not used to define them, correcting for classification error
#'
#' @description
#' `three_step()` estimates how an outcome that was not used to define the
#' latent classes differs across them. For a numeric outcome it estimates the
#' mean in each class, and for a categorical outcome it estimates the
#' probability of each category in each class. The measurement model stays
#' fixed during this step, so the classes keep their original meaning. For
#' example, a researcher might compare end-of-term test scores across
#' study-habit profiles after fitting the profiles from survey items alone.
#'
#' @section When to use it:
#' Use `three_step()` when you have already fit a latent class, profile,
#' transition, or trajectory model and want to compare classes on an external
#' outcome without refitting the classes. The outcome can be numeric,
#' categorical, a count, or a time to an event with censoring.
#'
#' Putting each unit in its single most likely class (modal assignment) treats
#' uncertain assignments as certain and biases the differences. Three-step
#' methods correct for classification error from the fitted model:
#'
#' 1. Step one fits the model.
#' 2. Step two assigns each unit to its most probable class and records the
#'    error rates.
#' 3. Step three relates the outcome to the classes using those error rates.
#'
#' The default `"bch"` method applies Bolck-Croon-Hagenaars weights, while
#' `"ml"` models the outcome given the true class. Both assume that the outcome
#' and the assigned class are independent given the true class, so the
#' differences are associations rather than effects of class membership.
#'
#' `three_step()` also differs from a joint latent class model with the outcome
#' included as an indicator, because here the outcome cannot shift class
#' definitions.
#'
#' @section How to ask for it:
#' Pass the fitted model `x`, `data`, and `outcome` to `three_step()`, adding
#' options such as `contrast = "pairs"` when needed:
#'
#' ```
#' three_step(fit, example_data, "y")
#' three_step(fit, example_data, "y", contrast = "pairs")
#' ```
#'
#' All options are described under Arguments.
#'
#' @section Reading the result:
#' The result is a data frame that prints as a formatted table. What one row is
#' depends on `contrast`:
#'
#' * `"none"`: One row is one class, or one category in a class. Read
#'   `estimate`, the mean or the probability, with its interval from `conf_low`
#'   to `conf_high`.
#' * `"pairs"`: One row is a pair of classes. `estimate` is `class` minus
#'   `reference_class`, and `p_adjusted` is its p-value after `adjust`.
#' * `"overall"`: One row holds the Wald test that every class has the same
#'   mean, or the same category distribution.
#'
#' @section Requirements:
#' `x` must be a supported fitted model without membership covariates, except
#' under `"lanza"`. `data` must match the row order of the fit, and trajectory
#' models expect the fitting data. `outcome` cannot be an indicator of `x`,
#' cannot contain infinite values, and must be constant within each group for
#' `level = "groups"` or within each person for trajectory models. Missing
#' outcomes require `missing = "exclude"` and cannot affect every unit.
#'
#' @section Technical details:
#' ## How the correction works
#'
#' Start with a small example of one outcome and two classes. If a learner has
#' posterior probabilities `0.90` for Class A and `0.10` for Class B, modal
#' assignment puts the learner in Class A with weight `1`, while proportional
#' weighting uses `0.90` and `0.10`. When classification errors are estimated
#' in step two, `"bch"` inverts the error matrix to correct for them.
#'
#' ## Accepted fits
#'
#' * A profile or class model from [lpa()], [lca()], [multilpa()], or
#'   [multilca()] with the default `"profiles"` family.
#' * An [lta()] fit with homogeneous first-order transitions, invariant
#'   measurement, and continuous or categorical indicators.
#' * A trajectory model from [mixture_regression()] with
#'   `class_level = "group"`, without `membership` covariates or `cluster`. A
#'   growth mixture (`random`) must be Gaussian.
#' * A known-class [lpa()] or [lca()] fit with shared profiles, that is,
#'   `invariance` set to `"full"`, `"measurement"`, or `"means"`.
#'
#' These fits are rejected:
#'
#' * Fits with membership covariates, sampling weights, a sampling design, or a
#'   noise component.
#' * [lta()] fits with a stayer class or ordinal or count indicators.
#' * Mixture regressions that classify observations.
#' * Known-class fits under `invariance = "none"`.
#'
#' When a covariate has direct effects on indicators, classification errors
#' vary with that covariate. One error matrix pooled over every unit then reads
#' that difference in measurement as a difference between the classes. Under
#' `"bch"` and `"ml"` such a fit gives its means and probabilities with a
#' warning, and `covariates`, `confounders`, and count families are rejected.
#' [r3step()] conditions on the direct effects with `dif`.
#'
#' ## Methods and boundary behavior
#'
#' `"bch"` and `"ml"` are the main bias-corrected estimators, whereas
#' `"proportional"` and `"modal"` serve as uncorrected baselines. Under `"ml"`,
#' the class sizes are fixed at the average posteriors, as in Latent GOLD's
#' step-three model. Because `"ml"` relies on within-class distributional
#' assumptions, skewness or a wrong variance constraint can bias means more
#' than `"bch"`.
#'
#' For categorical outcomes, negative BCH weights can push estimated
#' probabilities outside `[0, 1]`. Intervals and tests are then omitted with a
#' warning. Under `"ml"`, probabilities stay in range. Where the BCH shares do
#' not, however, the ML maximum usually sits on the bound, and boundary
#' solutions omit standard errors with a warning.
#'
#' On [lta()] fits, `level = "individuals"` analyzes occasion-level marginal
#' associations rather than outcome effects on transitions. It uses one row per
#' occasion, and the group-clustered variance accounts for the repeated
#' occasions.
#'
#' ## Transitions as classes
#'
#' With `level = "transitions"`, every pair of consecutive occasions at which a
#' person was observed is a unit. Each occasion is classified from its own
#' indicators. The classification-error matrix of the pair is therefore the
#' Kronecker product of the occasion matrix with itself (Di Mari, Oberski and
#' Vermunt 2016), a matrix that holds every product of two of its entries.
#'
#' The fit may have occasion-specific or second-order transitions. It must have
#' one group class, invariant measurement, no covariates, and no stayer class.
#' `covariates`, `confounders`, `event`, `"lanza"`, and
#' `step_one = "estimated"` are not available here.
#'
#' ## The Lanza-Tran-Bray method
#'
#' `"lanza"` is the approach of Lanza, Tran and Bray (2013), Mplus's former
#' DCON and DCAT and Latent GOLD's `profile = LTB`. The classes of `x` were
#' estimated with the outcome among its `profile_covariates`. The method takes
#' `level = "individuals"` without `covariates`, `confounders`, or `family`.
#'
#' For a numeric outcome, adding its square as a second covariate of `x`
#' relaxes the equal-variance assumption (Bakk, Oberski and Vermunt 2016). The
#' standard errors are the sandwich of the weighted means and ignore that the
#' step-one weights are estimated. The sandwich is a variance estimator that
#' does not rely on the model for the outcome being right.
#'
#' For a categorical outcome, the `profile_covariates` of `x` must be a full
#' coding of its categories and nothing else: a 0/1 column for each category
#' but one. The outcome must be observed for every unit, and `x` must have one
#' group class.
#'
#' Bayes' theorem then gives the probability of each category in each class. It
#' starts from the class probabilities given the category and from the sample
#' shares of the categories. The standard errors are the delta method on it, a
#' first-order approximation, with the sandwich covariance of the step-one
#' coefficients (Asparouhov and Muthen 2014). The joint model of class and
#' outcome is then saturated, so the estimates are those of the step-one model
#' with the outcome as one more nominal indicator.
#'
#' ## Pseudo-class draws
#'
#' `"pseudo_class"` is the method of Wang, Brown and Bandeen-Roche (2005),
#' Mplus's former `AUXILIARY (e)`. The estimate is the mean over the draws. Its
#' variance adds `(1 + 1/draws)` times the variance between the draws to the
#' mean variance within them, as [pool_imputations()] pools imputed data sets.
#'
#' The table gains these columns:
#'
#' * `df`: Rubin's degrees of freedom, which the intervals and tests use.
#' * `within` and `between`: The variance within and between the draws.
#' * `fmi`: The fraction of missing information.
#'
#' Estimates are pooled on the reported scale, so the interval of a probability
#' is symmetric and can leave the unit interval.
#'
#' `contrast = "overall"` tests that a numeric outcome has the same mean in
#' every class, and is not available for a categorical outcome or with
#' `covariates`. The class differences are averaged over the draws and their
#' covariances are pooled in the same way. The Wald statistic has a chi-square
#' distribution with one degree of freedom per class but one.
#'
#' The method is not available with `event`, `confounders`,
#' `step_one = "estimated"`, known classes, or trajectory fits.
#'
#' ## Class regressions and count outcomes
#'
#' With `covariates` or count families under `"ml"`, step three fits
#' class-specific generalized linear models. They are initialized from
#' proportional, modal, and (when invertible) BCH fits, and a start that does
#' not exist is left out.
#'
#' The result is reported only at an interior maximum of the likelihood. These
#' results are therefore refused:
#'
#' * A normal class with no residual variance left.
#' * A negative-binomial dispersion at zero; use `family = "poisson"`.
#' * A class of zero counts, under any method.
#' * A stationary point that the units do not identify.
#'
#' Negative BCH weights can make the weighted mean of a count without
#' covariates negative. It is then reported without a standard error, an
#' interval, or a test, with a warning. With `confounders`, BCH means for
#' normal outcomes do not require a variance estimate, so negative weighted
#' variances do not halt estimation.
#'
#' A term whose scores sum to zero within every independent unit, such as a
#' covariate that varies in one group only, has no estimable variance. Its
#' standard error and tests are `NA`, with a warning.
#'
#' ## Inverse propensity weights
#'
#' Under `ipw = "class"`, the weighted class means estimate the mean outcome
#' had every unit been in each class. This holds provided the confounders are
#' all measured, every unit has a positive propensity for every class, and the
#' propensity model holds.
#'
#' Under `ipw = "bray"`, one weight serves every class. With certain
#' classification it is the inverse propensity of the unit's own class. With
#' uncertain classification it mixes the classes' propensities and does not
#' balance the confounders between the classes.
#'
#' For example, take two equally frequent values of a confounder,
#' propensities 0.1 and 0.5, four in five units classified correctly, and an
#' outcome equal to the confounder in both classes. The means are then 0.634
#' and 0.505, where `"class"` gives 0.5 and 0.5.
#'
#' ## Time to an event
#'
#' With `event`, the logarithm of time in each class is a location plus a scale
#' times an error, as in survival-mixtures. The table has one row per class and
#' `parameter`, with `events`, the weighted events of the class. The values of
#' `parameter` are:
#'
#' * `"location"`.
#' * `"scale"`, which `"exponential"` does not have.
#' * `"median"`, the median time.
#'
#' `contrast` compares the locations, which are differences of log time. The
#' methods differ in what they maximize:
#'
#' * `"ml"` maximizes the step-three likelihood with the class sizes and
#'   classification errors fixed. `variance = "equal"` shares the scale, and is
#'   refused for `"exponential"`, which has none.
#' * `"bch"`, `"proportional"`, and `"modal"` solve each class's weighted
#'   score. BCH weights can be negative, so a class whose weighted events are
#'   not positive, or whose weighted log likelihood has no maximum, is refused.
#' * `"two_stage"` is the two-stage joint estimator (Bakk and Kuha 2018;
#'   `lcmm::externVar(method = "twoStageJoint")`). It maximizes the joint
#'   likelihood of the step-one model and the time over the survival model
#'   alone, with each unit's step-one posterior probabilities as the prior of
#'   its class. `variance = "equal"` with `"weibull"` gives the classes
#'   proportional hazards. The standard errors hold step one fixed.
#'
#' A class without an event of its own has no survival model under any method
#' and is refused. `event` cannot be a column that defined the classes. It
#' cannot be combined with `covariates`, `confounders`,
#' `step_one = "estimated"`, `"lanza"`, `"pseudo_class"`, known classes, or a
#' Cox model.
#'
#' ## Starting values
#'
#' Likelihoods under `"ml"` are maximized from fixed starts plus 20 seeded
#' random starts. Results therefore do not depend on the caller's seed, though
#' a global maximum is not guaranteed.
#'
#' ## Standard errors and step-one uncertainty
#'
#' Sandwich variances sum scores across `G` independent units with the
#' `G / (G - 1)` small-sample factor and require more units than classes. A
#' class carried by a single independent unit has no standard error. This is
#' the case when Kish's effective number of units carrying it is below `1.5`.
#' Its interval and the contrasts involving it are `NA`, with a warning.
#'
#' Under `step_one = "fixed"`, the intervals ignore the uncertainty of the
#' classification-error probabilities, which lowers their coverage when
#' classification is uncertain.
#'
#' Setting `step_one = "estimated"` adds first-order measurement covariance to
#' the step-three covariance while keeping point estimates unchanged, so
#' standard errors and intervals grow. It uses model-based observed information
#' for the first stage, even when the step-three sandwich is clustered. It is a
#' large-sample correction: in a small, poorly separated sample the intervals
#' still cover less than the nominal level. The modal method is unaffected, as
#' it uses no posteriors.
#'
#' Neither option includes the uncertainty of having selected the class
#' solution.
#'
#' ## Known classes
#'
#' For fits with known classes, classification errors are pooled across known
#' classes using each unit's posteriors under its own known class, and ML uses
#' overall average posteriors as class sizes. These are the errors whose
#' inverse Mplus's BCH weights use under `KNOWNCLASS` (Asparouhov and Muthen
#' 2014). Weights conditioned on the known class would differ from these when
#' the known classes are classified with different accuracy; they are not
#' offered.
#'
#' The table begins with overall rows, whose `known_class` is `NA`. For
#' `"bch"`, `"proportional"`, and `"modal"`, the same rows within each known
#' class follow. `"ml"` gives only the overall rows, because within a known
#' class it would also need that class's sizes. Contrasts and the `adjust`
#' correction are within each set of rows.
#'
#' A known class has no group classes, so `level = "groups"` is refused, as is
#' `step_one = "estimated"`. Under `invariance = "none"` each known class
#' numbers its own profiles, so pooling their errors would be meaningless.
#'
#' @param x The fitted model whose classes are compared, which must have no
#'   membership covariates (except under `"lanza"`). The supported fits are
#'   listed under Accepted fits.
#' @param data The data frame containing the outcome in the same row order as
#'   the fit. Shared columns are checked row by row against the fit, and
#'   trajectory models expect the data used to fit the model.
#' @param outcome Name of the outcome column in `data`, which cannot be an
#'   indicator of `x` or contain infinite values. Missing values need
#'   `missing = "exclude"`. Numeric columns yield class means, whereas factor,
#'   character, or logical columns yield category probabilities. For
#'   `level = "groups"` the outcome must be constant within each group, and for
#'   trajectory models it must be constant within each person.
#' @param level Which class level receives the outcome comparison, defaulting
#'   to `"individuals"`. A trajectory model has person classes only, so leave the
#'   default; the output then reports `"persons"`.
#'   * `"individuals"`: Relates the outcome to the observation-level profiles or
#'     classes.
#'   * `"groups"`: Relates the outcome to the group classes of a two-level fit.
#'   * `"transitions"`: Relates the outcome to pairs of consecutive [lta()]
#'     profiles (`K^2` classes, reported as `from` and `to`), reading the outcome
#'     at the later occasion and clustering standard errors by person. See
#'     Transitions as classes.
#' @param method How step three links the outcome to the classes, defaulting to
#'   `"bch"`.
#'   * `"bch"`: Applies Bolck-Croon-Hagenaars weights from the inverse
#'     classification-error matrix to compute weighted means. Each unit gets one
#'     weight per class.
#'   * `"proportional"`: Weights each unit by its posterior class probabilities
#'     without correcting for classification error.
#'   * `"modal"`: Assigns each unit fully to its most probable class without
#'     correcting for classification error.
#'   * `"ml"`: Fits a maximum-likelihood step-three model where assigned classes
#'     reflect true classes through step-one error rates. The outcome has a
#'     normal or multinomial distribution within each true class.
#'   * `"lanza"`: Uses posterior-weighted means from a fit that already included
#'     the outcome in `profile_covariates` (or Bayes' theorem on full dummy
#'     coding for categorical outcomes). See The Lanza-Tran-Bray method.
#'   * `"pseudo_class"`: Draws classes `draws` times from posterior
#'     probabilities, runs uncorrected modal analyses, and pools results with
#'     Rubin's rules. Like `"proportional"`, it does not correct for
#'     classification error. See Pseudo-class draws.
#'   * `"two_stage"`: Fits a two-stage joint survival model for a time-to-event
#'     outcome specified in `event`, holding step-one parameters fixed. See Time
#'     to an event.
#' @param ci_level Confidence level for intervals, defaulting to `0.95`.
#'   Changing it widens or narrows all reported intervals.
#' @param contrast What summary table is returned, defaulting to `"none"`.
#'   * `"none"`: Reports each class's mean or each category's probability with a
#'     confidence interval and no test.
#'   * `"pairs"`: Reports pairwise class differences, each tested against zero.
#'   * `"overall"`: Reports one Wald test that every class has the same mean, or
#'     the same category distribution.
#' @param adjust Multiplicity adjustment applied to pairwise p-values in
#'   `p_adjusted`, defaulting to `"BH"`. With a binary outcome, its two
#'   complementary category rows count as one test per class pair; with more
#'   categories, every reported category difference counts.
#'   * `"BH"`: Benjamini-Hochberg false discovery rate control.
#'   * `"holm"`: Holm family-wise error rate control.
#'   * `"hochberg"`: Hochberg family-wise error rate control.
#'   * `"hommel"`: Hommel family-wise error rate control.
#'   * `"bonferroni"`: Bonferroni family-wise error rate control.
#'   * `"BY"`: Benjamini-Yekutieli false discovery rate control under arbitrary
#'     dependence.
#'   * `"none"`: Leaves `p_adjusted` equal to `p_value`.
#' @param vcov_type How the covariance matrix of estimates is computed,
#'   defaulting to `"cluster"`.
#'   * `"cluster"`: Uses a cluster sandwich variance over the fit's groups
#'     (persons in transition and trajectory fits, observations in single-level
#'     fits).
#'   * `"independent"`: Uses a sandwich variance treating every observation as
#'     independent, which ignores the nesting.
#'   * `"observed"`: Uses the inverse observed information of the step-three
#'     model, available only for `"ml"` with a numeric outcome or `"two_stage"`.
#'     It also ignores the nesting. These are the errors Mplus reports for
#'     DU3STEP and DE3STEP under `ESTIMATOR = ML`.
#' @param variance Controls whether numeric outcome variances in `"ml"` are
#'   `"varying"` (default) across classes or `"equal"` across classes. The
#'   argument also applies to `method = "two_stage"`. It is rejected with the
#'   other methods, with a categorical outcome, and with `family = "poisson"`.
#' @param step_one Whether standard errors include the uncertainty of the
#'   step-one measurement parameters. See Standard errors and step-one
#'   uncertainty.
#'   * `"fixed"` (default): Treats the step-one parameters as known.
#'   * `"estimated"`: Adds their first-order uncertainty. It is available for
#'     supported [lpa()], [lca()], [multilpa()], and [multilca()] fits at either
#'     level, when their Wald inference is available and their measurement was
#'     estimated jointly. Transition fits, trajectory models, staged fits, fits
#'     with a held measurement block, and fits with `constraints` are refused. It
#'     is also not available with `covariates` or a count `family` under `"ml"`.
#' @param missing How missing outcome values are handled. An outcome missing
#'   for every unit is refused. At `level = "groups"`, missingness must be
#'   uniform within each group.
#'   * `"error"` (default): Stops when the outcome has a missing value.
#'   * `"exclude"`: Drops units lacking the outcome from step-three estimates.
#'     Step-one posteriors, error rates, and ML class sizes still come from all
#'     classified units, as in Mplus. This assumes the outcome is missing at
#'     random given the classes.
#' @param covariates Numeric, complete columns of `data` that predict a numeric
#'   outcome within each class, through class-specific regressions with an
#'   intercept and slopes under the chosen correction. This is the distal-outcome
#'   model of Bakk and Vermunt (2016) and of Mplus's manual BCH and ML three-step
#'   regressions. Under `"ml"`, they also predict class membership in a joint
#'   multinomial logit, as in Latent GOLD's `Cluster <- 1 + x`. They are refused
#'   for a categorical outcome or a fit with known classes. Defaults to
#'   `character()`.
#' @param family Distribution family for a numeric outcome within classes,
#'   defaulting to `NULL` (which uses `"gaussian"`). A count family needs
#'   non-negative whole numbers. Without covariates, `"bch"`, `"proportional"`,
#'   and `"modal"` give the same class means under every family, whereas `"ml"`
#'   uses the family's likelihood.
#'   * `"gaussian"`: Normal distribution with identity link.
#'   * `"poisson"`: Poisson counts with log link.
#'   * `"negative_binomial"`: Negative binomial counts (NB2 with variance
#'     `mu + alpha * mu^2`) with log link and class-specific dispersion `alpha`.
#' @param confounders Numeric, complete columns of `data` treated as
#'   confounders of class membership on a numeric outcome under `method = "bch"`.
#'   Class membership is taken as the exposure. The propensity of each class is
#'   its probability given the confounders in the bias-adjusted model of
#'   [r3step()], and propensities are held fixed in standard errors, as in Latent
#'   GOLD. See Inverse propensity weights. Defaults to `character()`.
#' @param ipw Inverse propensity weighting scheme used with `confounders`,
#'   defaulting to `"class"`.
#'   * `"class"`: Weights unit `i` for class `k` by `1 / e_k(z_i)` (Le, Clouth
#'     and Vermunt 2025; Latent GOLD's default).
#'   * `"bray"`: Uses one weight per unit, `1 / sum_k(p_ik * e_k(z_i))`, where
#'     `p_ik` is the unit's posterior class probability. These are the weights of
#'     Latent GOLD's `bray` option, named for Bray et al. (2019).
#' @param event Optional name of an event indicator column, `1` or `TRUE` for
#'   an event and `0` or `FALSE` for right-censoring. It turns `outcome` into the
#'   time to an event. `family` is then `"weibull"` (default), `"exponential"`,
#'   `"lognormal"`, or `"loglogistic"`. See Time to an event.
#' @param draws Number of posterior draws for `method = "pseudo_class"`,
#'   defaulting to `20` and requiring a whole number of at least `2`. Giving it
#'   with another method is refused. Call `set.seed()` beforehand for
#'   reproducibility.
#' @return
#' Returns a data frame that prints as a formatted table, whose rows and
#' columns depend on `contrast`.
#'
#' With `contrast = "none"`, there is one row per class, or per class and
#' category. The interval of a probability is formed on the logit scale. The
#' columns are:
#'
#' * `level`, `method`, `class`, and `category` for a categorical outcome.
#' * `estimate`, `standard_error`, `conf_low`, and `conf_high`.
#' * `variance`: The outcome variance in the class, for a numeric outcome under
#'   `"ml"`.
#' * `effective_n`: Kish's effective number of units behind the class's
#'   weights. Under `"ml"` it is the expected number of units in the class.
#'
#' With `contrast = "pairs"`, there is one row per class pair, or per pair and
#' category. The columns are:
#'
#' * `level`, `method`, `class`, `reference_class`, and `category` for a
#'   categorical outcome.
#' * `estimate` (class minus reference) and `standard_error`.
#' * `statistic`, `p_value`, `p_adjusted`, `conf_low`, and `conf_high`.
#'
#' With `contrast = "overall"`, there is one row, with these columns:
#'
#' * `level` and `method`.
#' * `statistic`: The Wald chi-square.
#' * `df`: `K - 1` for a mean with `K` classes, and `(K - 1)(C - 1)` for `C`
#'   categories.
#' * `p_value`.
#'
#' With `covariates`, the rows are different:
#'
#' * `"none"` gives one row per class and `term` on the scale of the link, with
#'   `statistic`, `p_value`, and `p_adjusted` (for slopes). A
#'   `residual_variance` or `dispersion` row per class follows.
#' * `"pairs"` gives the class differences of each term.
#' * `"overall"` gives one Wald test per term that it is equal across classes,
#'   as Latent GOLD's Wald(=).
#'
#' A count outcome without covariates under `"ml"` gives the class means with a
#' delta method error, and a `dispersion` column for the negative binomial.
#'
#' Attributes record `vcov_type`, `step_one`, and (where applicable) `adjust`,
#' `variance`, and `family`. Known-class tables begin with a `known_class`
#' column.
#'
#' `plot()` draws the means, probabilities, or class differences as a forest
#' plot with the numbers beside it. It shades rows with a p-value, adjusted by
#' `adjust`, below `1 - ci_level`. Overall tests, class regressions, and tables
#' of a time to an event have no plot.
#' @references
#' Asparouhov, T., & Muthen, B. (2014). Auxiliary variables in mixture
#' modeling: Using the BCH method in Mplus to estimate a distal outcome model
#' and an arbitrary secondary model. _Mplus Web Notes_, 21.
#'
#' Bakk, Z., & Kuha, J. (2018). Two-step estimation of models between latent
#' classes and external variables. _Psychometrika_, 83(4), 871-892.
#' \doi{10.1007/s11336-017-9592-7}
#'
#' Bakk, Z., & Vermunt, J. K. (2016). Robustness of stepwise latent class
#' modeling with continuous distal outcomes. _Structural Equation Modeling_,
#' 23(1), 20-31.
#'
#' Bakk, Z., Oberski, D. L., & Vermunt, J. K. (2016). Relating latent class
#' membership to continuous distal outcomes: Improving the LTB approach and a
#' modified three-step implementation. _Structural Equation Modeling_, 23(2),
#' 278-289.
#'
#' Di Mari, R., Oberski, D. L., & Vermunt, J. K. (2016). Bias-adjusted
#' three-step latent Markov modeling with covariates. _Structural Equation
#' Modeling_, 23(5), 649-660.
#'
#' Wang, C.-P., Brown, C. H., & Bandeen-Roche, K. (2005). Residual diagnostics
#' for growth mixture models: Examining the impact of a preventive intervention
#' on multiple trajectories of aggressive behavior. _Journal of the American
#' Statistical Association_, 100(471), 1054-1076.
#'
#' Lanza, S. T., Tran, Y., & Bray, B. C. (2013). Inclusion of a distal outcome
#' in mixture models: A new approach. _Structural Equation Modeling_, 20(1),
#' 1-26.
#'
#' Bray, B. C., Dziak, J. J., Patrick, M. E., & Lanza, S. T. (2019). Inverse
#' propensity score weighting with a latent class exposure: Estimating the
#' causal effect of reported reasons for alcohol use on problem alcohol use 16
#' years later. _Prevention Science_, 20, 394-406.
#'
#' Le, T. T., Clouth, F. J., & Vermunt, J. K. (2025). Causal latent class
#' analysis with distal outcomes: A modified three-step method using inverse
#' propensity weighting. _Multivariate Behavioral Research_.
#' @seealso
#' [r3step()] for covariates of class membership; [fit_staged()];
#' `get_results(x, "classification_errors")` for the error matrix the
#' correction uses.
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

#' Regress latent class membership on covariates not used to define the classes, correcting for classification error
#'
#' @description
#' `r3step()` regresses membership in the classes of a fitted model on
#' covariates that were not used to define them, while holding the measurement
#' model fixed. Treating assigned classes as known outcomes distorts the
#' associations. The three-step approach instead treats each assignment as an
#' imperfect indicator of the true class, building the classification-error
#' probabilities of the fitted model into a multinomial logit.
#'
#' Each coefficient gives the change in the log odds of a class relative to the
#' last class, which acts as the reference class, while holding the other
#' covariates constant. Taking the exponent of a coefficient gives an odds
#' ratio. For a transition fit, you can also regress the initial state and
#' transitions on covariates as a separate specification.
#'
#' The correction assumes that classification-error probabilities do not vary
#' with the covariates within a class. Standard errors treat those
#' probabilities as fixed and ignore the choice of class solution, so interval
#' coverage can fall below the nominal level when classes are poorly separated.
#' You can inspect the error matrix with
#' `get_results(x, "classification_errors")`. Associations are not causal
#' effects.
#'
#' @details
#' ## Transition fits
#'
#' With `covariates` and `level = "individuals"`, an [lta()] fit is analysed
#' occasion by occasion. Covariates predict the marginal profile at each
#' occasion, with scores clustered by group under `"robust"`, which does not
#' model initial states or transitions.
#'
#' With `initial_covariates` or `transition_covariates`, each occasion is
#' classified from its own indicators using the transition fit's measurement
#' model (with profile shares pooled over occasions) and assigned to its modal
#' profile. Step three then fits a hidden Markov model to those assignments
#' with classification errors fixed and initial and transition logits regressed
#' on the covariates. The fit's own posteriors are not used, because they draw
#' on a person's other occasions and their errors would not be independent
#' across occasions, as step three assumes.
#'
#' The step-one fit must have one group class and no covariates. The step-three
#' chain is homogeneous and first order, even if step one had occasion-specific
#' transitions or higher order, and it uses one pooled classification-error
#' matrix. Step-one occasion-specific measurement is not accepted because error
#' probabilities can change over occasions.
#'
#' ## Boundary estimates
#'
#' A step-three logit with a coefficient above 20 in absolute value in centred,
#' scaled design coordinates, or an average class probability at or below
#' `1e-6` over the contributing design rows, is treated as separated or on a
#' boundary. Wald inference is not performed for that regression under either
#' covariance estimator, and switching `vcov_type` does not remove the boundary
#' condition.
#'
#' @section Plot:
#' Calling `plot()` on a `covariates` result returns a ggplot forest plot of
#' odds ratios `exp(estimate)` for every covariate, class by class, against the
#' reference class on a log axis with a reference line at `1`. Odds ratios,
#' intervals, and p-values (adjusted as `adjust` says) appear beside the
#' points, while intercepts are omitted. Rows with a p-value below
#' `1 - ci_level` are shaded with a filled point. `main` and `subtitle` replace
#' the titles, `subset()` keeps some of the rows, and classes use the names and
#' colours from [label_profiles()]. Regressions of `initial_covariates` and
#' `transition_covariates` have no plot.
#'
#' @param x The fitted model whose class membership is regressed. It must have
#'   no membership covariates unless they appear in `dif`. Accepted models are:
#'   * a profile or class fit from [lpa()], [lca()], [multilpa()], or
#'     [multilca()] (the default `family = "profiles"`), which takes
#'     `covariates`;
#'   * an [lta()] fit with its default homogeneous first-order transitions,
#'     invariant measurement, and continuous or categorical indicators, which
#'     takes `covariates` or `initial_covariates` and `transition_covariates`;
#'   * an [lta()] fit with occasion-specific or second-order transitions, or
#'     ordinal or count indicators, with invariant measurement, which takes
#'     `initial_covariates` and `transition_covariates` only;
#'   * a trajectory model that classifies persons ([mixture_regression()] with
#'     `class_level = "group"`, with or without `random`, fitted without
#'     `membership` covariates and without `cluster`), which takes `covariates`;
#'   * a fit with known classes ([lpa()] or [lca()] with `known_class`) whose
#'     profiles are shared (`invariance` other than `"none"`), which takes
#'     `covariates` and runs one regression over every unit with classification
#'     errors pooled over the known classes as in [three_step()] (see its *Known
#'     classes*) and Mplus's manual three-step. An indicator of the known class
#'     can be one of the `covariates`, and `level = "groups"` and
#'     `by_group_class = TRUE` are not available.
#'
#'   Other fits are not accepted, including fits with membership covariates that
#'   are not in `dif`, the other [multilpa()] families (additive, dispersion, and
#'   cross-level), [lta()] fits with initial or transition covariates, a stayer
#'   class, occasion-specific measurement, or (for `initial_covariates` and
#'   `transition_covariates`) more than one group class, mixture regressions that
#'   classify observations, multilevel growth mixtures (`cluster`), known-class
#'   fits under `invariance = "none"`, fits with sampling weights, fits with a
#'   sampling design (`strata`, `fpc`, or replicate weights), and fits with a
#'   noise component.
#' @param data The data frame that supplies the covariates in the fit's row
#'   order. Columns shared with the fit are checked row by row against the fit's
#'   data.
#' @param covariates Names of numeric columns in `data` that are complete,
#'   finite, and not indicators of `x`. A constant column, or one that is a
#'   linear combination of the others, is refused. For `level = "groups"`, each
#'   column must be constant within a group. For a trajectory model, each column
#'   must be constant within a person and not part of the trajectory regression.
#' @param level Which class membership is predicted. The default
#'   `"individuals"` predicts membership of observations in the profiles or
#'   classes, while `"groups"` predicts membership of groups in the group classes
#'   of a two-level fit. The fit needs at least two classes at that level. A
#'   trajectory model has person classes only, so leave `level` at its default;
#'   the returned table then reports `level = "persons"` and outcomes named
#'   `class_1`, `class_2`, and so on.
#' @param ci_level Confidence level for the intervals. The default is `0.95`.
#'   Changing it scales the critical value used to form `conf_low` and
#'   `conf_high` and sets the threshold `1 - ci_level` used for shading in
#'   `plot()`.
#' @param vcov_type Covariance estimator for the coefficients. The default
#'   `"robust"` computes the sandwich covariance clustered on the independent
#'   units (the fit's groups, or the persons in a trajectory model or transition
#'   chain), and it requires more units than the regression has coefficients. The
#'   alternative `"observed"` uses the inverse of the observed information,
#'   treating every observation as independent in the pooled regression, or the
#'   model-based variance of the two-level likelihood when
#'   `by_group_class = TRUE`.
#' @param adjust Multiplicity correction applied to p-values across the
#'   covariate terms of every non-reference class (excluding intercepts),
#'   producing `p_adjusted`. Accepted values are `stats::p.adjust()` methods:
#'   * `"BH"` (default): Benjamini-Hochberg, controlling the false discovery
#'     rate.
#'   * `"holm"`, `"hochberg"`, `"hommel"`, `"bonferroni"`: methods controlling
#'     the family-wise error rate.
#'   * `"BY"`: Benjamini-Yekutieli, controlling the false discovery rate under
#'     any dependence.
#'   * `"none"`: no adjustment, so `p_adjusted` equals `p_value`.
#' @param by_group_class Controls whether profile intercepts differ between
#'   group classes. The default `FALSE` fits one pooled multinomial logit with
#'   one intercept per non-reference profile. Setting `TRUE` fits the two-level
#'   form of the one-step model with profile intercepts per group class, slopes
#'   shared across group classes, and jointly estimated group-class proportions
#'   so group classes capture unexplained between-group membership differences.
#'   It applies only to `level = "individuals"` on a profile or class fit, not to
#'   transition fits, trajectory models, or `level = "groups"`.
#' @param initial_covariates,transition_covariates For an [lta()] fit with one
#'   group class, these name covariates for the profile at the first occasion
#'   (constant within a person) and for every transition (read at the destination
#'   occasion, so they may vary over occasions). Supplying either one fits the
#'   three-step latent Markov model (see *Transition fits*) instead of
#'   occasion-by-occasion profile regression, and `covariates`, `level`,
#'   `by_group_class`, and `dif` cannot be used with it.
#' @param dif Covariates among `covariates` that have differential item
#'   functioning in step one, either through a direct effect on an indicator or
#'   as membership covariates. Classification errors are computed within each
#'   category of the `dif` covariates (at most 10 values each), and each unit's
#'   assigned class is weighted by its own category's error matrix (Vermunt and
#'   Magidson 2021, Latent GOLD's `dif =`). Every step-one covariate must be in
#'   `dif`, and every `dif` covariate must enter step one; errors computed within
#'   the categories of a covariate that step one never used would absorb part of
#'   its effect on class membership. Fit step one with the `dif` covariates both
#'   as `profile_covariates` and in `direct_effects`. With the direct effects
#'   alone, the dependence of the classes on the covariate leaks into the direct
#'   effects, and the adjustment removes only part of the bias. This option
#'   applies only to a profile or class fit at `level = "individuals"` without
#'   `by_group_class`, and the default is empty.
#' @param draws Default `NULL` uses the classification-error correction.
#'   Supplying a whole number of at least 2 (Mplus uses 20) runs pseudo-class
#'   draws (Wang, Brown and Bandeen-Roche 2005): each unit's class is drawn that
#'   many times from its posterior probabilities, multinomial regression is
#'   fitted without error correction in each draw, and results are pooled with
#'   Rubin's rules as in [three_step()] with `method = "pseudo_class"`, adding
#'   `method`, `df`, `within`, `between`, and `fmi`. Slopes attenuate toward zero
#'   under classification uncertainty, and calling `set.seed()` first makes the
#'   table reproducible. It cannot be combined with `by_group_class`, `dif`,
#'   `initial_covariates`, `transition_covariates`, known classes, or trajectory
#'   fits.
#' @return
#' A data frame with one row per coefficient.
#'
#' With `covariates`, each non-reference class and term (intercept and each
#' covariate) has one row containing `level`, `outcome` (the class the logit
#' targets, such as `profile_1`, `group_class_1`, or `class_1`), `term`,
#' `estimate` (log odds against the last class), `standard_error`, `statistic`
#' (`estimate / standard_error`), `p_value`, `p_adjusted` (`NA` on intercept
#' rows), `conf_low`, and `conf_high`. Attributes include `reference_class`
#' (the number of the reference class), `vcov_type`, and `adjust`. With
#' `by_group_class = TRUE`, each non-reference profile has an intercept row per
#' group class (`term` is `group_class_1`, `group_class_2`, and so on) followed
#' by shared slopes, rows with `level = "groups"` hold group-class logits
#' (`p_adjusted` is `NA` on these too), and `by_group_class` and
#' `log_likelihood` are added as attributes.
#'
#' With `initial_covariates` or `transition_covariates`, rows represent
#' coefficients of the step-three chain with `block` (`"initial"` or
#' `"transition"`), `from` (origin profile, `NA` for initial logits), `to`,
#' `term`, and the estimate columns above (`p_adjusted` on covariate terms),
#' plus attributes `log_likelihood`, `classification_errors` (step-two error
#' matrix with true profile in rows), `vcov_type`, and `adjust`. Initial logits
#' compare against the last profile, and transition logits compare against
#' staying, as in `lta(initial_covariates =, transition_covariates =)`.
#' @references
#' Vermunt, J. K., & Magidson, J. (2021). How to perform three-step latent
#' class analysis in the presence of measurement non-invariance or differential
#' item functioning. *Structural Equation Modeling*, 28(3), 356-364.
#'
#' Wang, C.-P., Brown, C. H., & Bandeen-Roche, K. (2005). Residual diagnostics
#' for growth mixture models: Examining the impact of a preventive intervention
#' on multiple trajectories of aggressive behavior. *Journal of the American
#' Statistical Association*, 100(471), 1054-1076.
#' \doi{10.1198/016214505000000501}
#' @seealso
#' [three_step()] for a distal outcome; `multilpa(profile_covariates = )` for
#' the one-step alternative.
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
