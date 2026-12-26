# Holding measurement parameters at supplied values.
#
# A staged analysis estimates the measurement model once and then asks what the
# membership structure looks like with that measurement treated as known. Until
# now `start` only chose where EM began, so a supplied measurement solution
# drifted away from the values it was given. `fixed` holds the named blocks at
# those values for the whole fit, which is a different model with fewer free
# parameters, not a different starting point for the same one.

#' Names of the measurement blocks a fit can hold fixed
#' @return Character vector of the accepted `fixed` values, excluding the
#'   `"measurement"` shorthand.
#' @noRd
.multilpa_fixed_blocks <- function() {
  c("means", "variances", "response_probabilities")
}

#' Validate a `fixed` specification against the supplied start
#'
#' @param fixed Character vector naming measurement blocks to hold, possibly
#'   containing the shorthand `"measurement"`, or `character()` for none.
#' @param start Validated start list, or `NULL`.
#' @param covariance_model Diagonal or full residual covariance.
#' @param n_continuous Number of continuous indicators.
#' @param n_categories Category counts per categorical indicator, or `NULL`.
#' @return The expanded character vector of held block names, in a fixed order.
#'   Raises `latents_bad_fixed` when the request cannot be met.
#' @noRd
.multilpa_validate_fixed <- function(fixed, start, covariance_model,
                                     n_continuous, n_categories) {
  if (length(fixed) == 0L) return(character(0))
  if (!is.character(fixed) || anyNA(fixed)) {
    stop(errorCondition(
      "`fixed` must be a character vector of measurement block names.",
      class = "latents_bad_fixed", call = NULL))
  }
  # The shorthand names every block the model actually has, so that a caller
  # holding "measurement" does not have to know which blocks a mixed-mode or
  # full-covariance fit carries.
  available <- c(if (n_continuous > 0L) c("means", "variances"),
                 if (!is.null(n_categories)) "response_probabilities")
  if ("measurement" %in% fixed) fixed <- c(setdiff(fixed, "measurement"), available)
  fixed <- unique(fixed)
  unknown <- setdiff(fixed, .multilpa_fixed_blocks())
  if (length(unknown) > 0L) {
    stop(errorCondition(sprintf(
      "`fixed` may name %s or \"measurement\"; received %s.",
      paste(sprintf("\"%s\"", .multilpa_fixed_blocks()), collapse = ", "),
      paste(sprintf("\"%s\"", unknown), collapse = ", ")),
      class = "latents_bad_fixed", call = NULL))
  }
  absent <- setdiff(fixed, available)
  if (length(absent) > 0L) {
    stop(errorCondition(sprintf(
      "This model has no %s to hold fixed.",
      paste(sprintf("`%s`", absent), collapse = " or ")),
      class = "latents_bad_fixed", call = NULL))
  }
  if (is.null(start)) {
    stop(errorCondition(
      "`fixed` needs `start` to supply the values to hold. Pass starting_values(fit).",
      class = "latents_bad_fixed", call = NULL))
  }
  supplied <- vapply(fixed, function(block) {
    if (identical(block, "variances") && identical(covariance_model, "full")) {
      !is.null(start$covariances)
    } else !is.null(start[[block]])
  }, logical(1))
  if (!all(supplied)) {
    stop(errorCondition(sprintf(
      "`start` carries no %s to hold fixed.",
      paste(sprintf("`%s`", fixed[!supplied]), collapse = " or ")),
      class = "latents_bad_fixed", call = NULL))
  }
  # Holding everything leaves no measurement parameter free, which is allowed
  # and is exactly the staged case; holding nothing is the ordinary fit.
  intersect(.multilpa_fixed_blocks(), fixed)
}

#' Extract the held values from a validated start
#'
#' @param start Validated start list.
#' @param fixed Expanded character vector of held block names.
#' @param covariance_model Diagonal or full residual covariance.
#' @return A list carrying only the held blocks, named as the maximization step
#'   reads them, or `NULL` when nothing is held.
#' @noRd
.multilpa_held_parameters <- function(start, fixed, covariance_model) {
  if (length(fixed) == 0L) return(NULL)
  held <- list()
  if ("means" %in% fixed) held$means <- start$means
  if ("variances" %in% fixed) {
    # Under a full covariance model the spread is the covariance array; under a
    # diagonal one it is the variance matrix. `fixed = "variances"` names the
    # spread either way, so the caller does not track which is in use.
    if (identical(covariance_model, "full")) {
      held$covariances <- start$covariances
    } else held$variances <- start$variances
  }
  if ("response_probabilities" %in% fixed) {
    held$response_probabilities <- start$response_probabilities
  }
  held
}

#' Apply the held values to a set of initial parameters
#'
#' Every restart must begin from the held values, otherwise a random start
#' would report a measurement solution that was never estimated and never
#' supplied.
#'
#' @param parameters Initial parameters from the initializer or the start.
#' @param held Held values from `.multilpa_held_parameters()`, or `NULL`.
#' @return The parameters with every held block replaced.
#' @noRd
.multilpa_apply_held <- function(parameters, held) {
  if (is.null(held)) return(parameters)
  parameters[names(held)] <- held
  # A held covariance array fixes the diagonal it implies, so the variance
  # matrix cannot be left at whatever the initializer produced.
  if (!is.null(held$covariances)) {
    dimension <- dim(held$covariances)[1L]
    parameters$variances <- t(matrix(vapply(
      seq_len(dim(held$covariances)[3L]), function(profile) {
        diag(matrix(held$covariances[, , profile], dimension, dimension))
      }, numeric(dimension)), dimension, dim(held$covariances)[3L]))
  }
  parameters
}

#' Count the measurement parameters a `fixed` specification removes
#'
#' @param fixed Expanded character vector of held block names.
#' @param n_profiles Number of individual profiles.
#' @param n_continuous Number of continuous indicators.
#' @param n_categories Category counts per categorical indicator, or `NULL`.
#' @param variance_model Varying or equal across profiles.
#' @param covariance_model Diagonal or full residual covariance.
#' @return Number of parameters that are no longer free.
#' @noRd
.multilpa_fixed_parameters <- function(fixed, n_profiles, n_continuous,
                                       n_categories, variance_model,
                                       covariance_model) {
  if (length(fixed) == 0L) return(0L)
  covariance_parameters <- if (identical(covariance_model, "full")) {
    n_continuous * (n_continuous + 1) / 2
  } else n_continuous
  as.integer(
    (if ("means" %in% fixed) n_profiles * n_continuous else 0L) +
    (if ("variances" %in% fixed) {
      if (identical(variance_model, "varying")) n_profiles * covariance_parameters
      else covariance_parameters
    } else 0L) +
    (if ("response_probabilities" %in% fixed && !is.null(n_categories)) {
      .multilpa_categorical_parameters(n_profiles, n_categories)
    } else 0L))
}

#' Complete a measurement-only start with free mixing values
#'
#' `starting_values(what = "measurement")` deliberately drops the mixing
#' blocks, because they are sized for the model that produced them and a staged
#' fit usually changes the number of group classes. They are free parameters
#' here, so only a starting point is needed, and a uniform one is used.
#'
#' @param start Start list, possibly without mixing blocks, or `NULL`.
#' @param n_profiles Number of individual profiles.
#' @param n_group_classes Number of latent group classes.
#' @return The start with `profile_probabilities` and `group_probabilities`
#'   present. Blocks the caller supplied are left exactly as given, so a
#'   mismatched one still fails validation rather than being silently replaced.
#' @noRd
.multilpa_complete_start <- function(start, n_profiles, n_group_classes) {
  if (is.null(start)) return(NULL)
  if (is.null(start$profile_probabilities)) {
    start$profile_probabilities <- matrix(1 / n_profiles, n_group_classes,
                                          n_profiles)
  }
  if (is.null(start$group_probabilities)) {
    start$group_probabilities <- rep(1 / n_group_classes, n_group_classes)
  }
  start
}

#' Fit a two-level profile model in two stages, holding the profiles fixed while the group classes are estimated
#'
#' @description
#' `fit_staged()` fits a two-level profile model in two stages. The first stage
#' estimates the profiles with one group class. The second stage holds those
#' measurement parameters fixed (means and covariances for continuous
#' indicators, response probabilities for categorical indicators) and estimates
#' the profile proportions within each group class along with the group-class
#' proportions.
#'
#' Use this function when you want individual profiles to keep one definition
#' while group classes differ in composition. You can supply an existing
#' measurement fit instead of running the first stage, so you can reuse
#' established profiles.
#'
#' Information criteria and likelihood-ratio tests condition on the held
#' measurement. Staged fits that hold the same measurement compare on
#' `n_parameters`. Comparing a staged fit with a jointly estimated fit uses
#' `n_parameters_with_measurement` and remains descriptive, because staged
#' estimates do not maximize the joint likelihood. Wald standard errors omit
#' first-stage uncertainty. Calling
#' `parameter_inference(fit, method = "bootstrap")` resamples groups and
#' re-estimates both stages, a supplied same-sample `measurement` with its own
#' options. The uncertainty of the first stage is then propagated, and the
#' measurement parameters get intervals too. The bootstrap refuses a
#' measurement fit from other observations or unknown provenance, because
#' resampling the current data cannot represent external measurement
#' uncertainty.
#'
#' @details
#' In the second stage, estimation starts from the first-stage measurement
#' parameters and holds them fixed. Each estimated stage resolves its default
#' `search` rule from its own covariance structure, and the first-stage data
#' copy is dropped from the saved first-stage object to avoid doubling file
#' size.
#'
#' @param data A data frame containing the indicators and the group identifier.
#' @param vars Names of the indicator columns. Columns not listed in
#'   `categorical` are treated as continuous.
#' @param id Name of the group identifier column (character, factor, or
#'   numeric, without missing values). This argument is required because a staged
#'   fit is a two-level model.
#' @param n_profiles Number of individual profiles.
#' @param n_group_classes Number of group classes estimated in the second
#'   stage. The default is `2`, and the value must be at least `2`.
#' @param measurement Source of the profile measurement parameters. The default
#'   `NULL` estimates the first stage from `data` with one group class; supplying
#'   a one-group-class fit from [multilpa()] skips the first stage and estimates
#'   only the second stage. A supplied fit must match the profiles, indicators,
#'   categories, and covariance structure of this call, use `EEI`, `VVI`, `EEE`,
#'   or `VVV`, have no noise component, and omit sampling weights, centering or
#'   scaling, ordinal or count indicators, direct effects, and local dependence.
#' @param variance_model,covariance_model Covariance structure for continuous
#'   indicators, matching [multilpa()]. `variance_model` is `"varying"` (default,
#'   variances per profile) or `"equal"` (shared across profiles), and
#'   `covariance_model` is `"diagonal"` (default, no within-profile covariances)
#'   or `"full"`. Together they allow only `VVI`, `EEI`, `VVV`, and `EEE`.
#' @param n_starts Number of EM starts in each estimated stage. The default is
#'   `10`; when `measurement` is supplied, only the second stage runs starts.
#' @param max_iter Maximum EM updates per start in each stage. The default is
#'   `1000`, and `0` evaluates starting values without updating them.
#' @param tol Convergence tolerance per observed indicator value, defaulting to
#'   `1e-8`. EM stops when a step changes the log likelihood by at most `tol`
#'   times the number of observed indicator values.
#' @param min_variance Lower bound on every variance, or on every covariance
#'   eigenvalue under full covariance, applied in both stages. The default is
#'   `NULL`, and a supplied `measurement` fit must already satisfy the bound.
#' @param seed Optional integer seed for reproducibility. The caller's
#'   random-number state is restored on exit.
#' @param missing Rule for missing indicator values in both stages. The default
#'   `"error"` stops and names affected indicators; `"fiml"` keeps every row and
#'   fits each row on its observed indicators under full-information maximum
#'   likelihood, valid when missingness depends only on observed values.
#' @param categorical Names of indicators modeled with profile-specific
#'   category response probabilities (latent class measurement). Binary, ordered,
#'   and unordered indicators share this parameterization, and a subset of `vars`
#'   fits a mixed-mode model.
#' @param min_probability Lower bound on every categorical response
#'   probability. The default is `1e-10`.
#' @param time Optional column giving each row's occasion within its group. It
#'   only orders rows for `get_results(x, "sequences")`, `"sequence_summary"`,
#'   and [plot_sequences()], and values must be unique within a group and sort in
#'   the intended order. Numbers sort numerically, factors by level, and text
#'   alphabetically, so `"T2"`, `"T10"` is refused; use a factor or zero-pad.
#' @param search Starting-value search strategy for each estimated stage.
#'   `"kmeans"` runs every start to convergence; `"emEM"` screens `n_screen`
#'   starts with short EM runs and converges the first start plus the best
#'   remaining starts up to `n_starts`; `NULL` (default) uses `"emEM"` for `EEI`
#'   or `EEE` and `"kmeans"` otherwise.
#' @param n_screen Screened pool size when `search = "emEM"`. The default is
#'   five times `n_starts`, it must be at least `n_starts`, and the second stage
#'   skips screening when `n_starts = 1`.
#' @param screen_iter EM iterations per screened start when `search = "emEM"`.
#'   The default is `20` (at most `max_iter`), corresponding, with `n_screen` and
#'   `n_starts`, to Mplus
#'   `STARTS = n_screen n_starts; STITERATIONS = screen_iter`. The one difference
#'   is that a start stops at the end of the accelerated EM cycle that reaches
#'   `screen_iter`, at most two iterations later. Latent GOLD's `sets` and
#'   `iterations` are close, but add a second stage for the best tenth.
#' @return
#' A fitted model representing the second stage, with measurement parameters
#' equal to the first-stage estimates. It also keeps the first-stage fit. All
#' standard [multilpa()] tables, plots, and diagnostics apply, plus these
#' staged additions:
#'
#' * `get_results(fit, what = "stages")`: Returns two rows, `measurement`
#'   (first stage) and `membership` (second stage), with group-class counts,
#'   held blocks (`"fixed"`), `log_likelihood`, `parameters`,
#'   `parameters_with_measurement`, and convergence status.
#' * `get_results(fit, what = "profile_probabilities")`: Returns the profile
#'   proportions within each group class from the second stage.
#' * `n_parameters`: Counts second-stage parameters only, as used by
#'   information criteria, while `n_parameters_with_measurement` adds the held
#'   measurement parameters.
#' @seealso
#' [multilpa()] for holding chosen blocks through `fixed`;
#' `starting_values(fit, what = "measurement")` to extract measurement
#' parameters for a later fit.
#' @examples
#' # Stage 1: profiles of course sessions. Stage 2: classes of students that
#' # differ in how often their sessions are in each profile.
#' staged <- fit_staged(course_engagement, c("browse", "lectures"),
#'                      id = "student", n_profiles = 2, n_group_classes = 2,
#'                      n_starts = 2, seed = 1)
#' get_results(staged, what = "stages")
#' get_results(staged, what = "profile_probabilities")
#' @export
fit_staged <- function(data, vars, id, n_profiles,
                       n_group_classes = 2L, measurement = NULL,
                       variance_model = c("varying", "equal"), n_starts = 10L,
                       max_iter = 1000L, tol = 1e-8, min_variance = NULL,
                       seed = NULL, missing = c("error", "fiml"),
                       covariance_model = c("diagonal", "full"),
                       categorical = character(), min_probability = 1e-10,
                       time = NULL, search = NULL, n_screen = NULL,
                       screen_iter = NULL) {
  # Classed, as multilpa() classes the same mistakes: base match.arg() and
  # stopifnot() raised unclassed errors here.
  variance_model <- .latents_match_formal(variance_model)
  covariance_model <- .latents_match_formal(covariance_model)
  missing <- .latents_match_formal(missing)
  search <- .latents_check_search(search)
  # The data contract itself is checked once, by multilpa(), which both stages
  # call; only what is specific to staging is checked here. `is.numeric` is
  # explicit because `"3" >= 2L` compares as strings and would pass silently.
  .latents_require(
    "`n_group_classes` must be at least two; staging one leaves nothing to estimate" =
      is.numeric(n_group_classes) && length(n_group_classes) == 1L &&
      is.finite(n_group_classes) && n_group_classes >= 2L &&
      n_group_classes == floor(n_group_classes),
    "`measurement` must be NULL or a fitted `multilpa` model" =
      is.null(measurement) || inherits(measurement, "multilpa"))
  ## A staged fit holds the whole measurement, and `multilpa()` refuses to hold
  ## the variances of a structure that is maximized across every profile at
  ## once. This stage cannot name those structures either -- it passes
  ## `variance_model` and `covariance_model`, which reach only four of the
  ## fourteen -- so a constrained measurement used to be fitted as the nearest
  ## structure those two can express: a VEI measurement came back recorded as
  ## VVI, holding the right numbers under the wrong model and counting one
  ## variance parameter too many. It is refused here instead, where the reason
  ## can name the structure the caller actually fitted.
  if (!is.null(measurement)) {
    if (!identical(as.integer(measurement$n_group_classes), 1L)) {
      stop(errorCondition(paste(
        "`measurement` must be a one-group-class measurement stage;",
        "a fit with group classes has already estimated membership structure."),
        class = "latents_bad_stage", call = NULL))
    }
    .multilpa_refuse_noise(measurement, "fit_staged(measurement = )")
    ## The second stage is fitted unweighted, to uncentred indicators, with
    ## every indicator continuous or categorical, without direct effects and
    ## with a diagonal or full covariance. A measurement estimated under
    ## sampling weights, on group-centred indicators, with ordinal or count
    ## indicators, with direct effects or with covariances for chosen pairs
    ## would be held under a likelihood it was never estimated on: centred
    ## means applied to raw scores, or intercepts at a covariate of zero
    ## applied to unadjusted scores, describe no profile at all.
    options_used <- c(
      "sampling weights" = .latents_is_weighted(measurement),
      "centred or scaled indicators" = .multilpa_is_transformed(measurement),
      "ordinal or count indicators" =
        length(c(measurement$ordinal, measurement$count)) > 0L,
      "direct effects" = !is.null(measurement$extra_data$direct) ||
        !is.null(measurement$extra_data$item_direct) ||
        !is.null(measurement$extra_data$location_direct),
      "covariances for chosen pairs" = !is.null(measurement$covariance_pattern))
    if (any(options_used)) {
      stop(errorCondition(sprintf(paste(
        "`measurement` was fitted with %s, which the staged second stage does",
        "not use, so its measurement cannot be held there. Fit both levels",
        "together with `multilpa()` instead."),
        paste(names(options_used)[options_used], collapse = " and ")),
        class = "latents_bad_stage", call = NULL))
    }
    held_structure <- measurement$covariance_structure %||% NA_character_
    if (!is.na(held_structure) &&
        !held_structure %in% .multilpa_separable_structures()) {
      stop(errorCondition(sprintf(paste(
        "`measurement` was fitted with the %s covariance structure, which is",
        "maximized across every profile at once, so holding it would not leave",
        "each profile at its maximum. Refit the measurement as EEI, VVI, EEE or",
        "VVV, or fit both levels together with `multilpa()`, which can estimate",
        "%s directly."), held_structure, held_structure),
        class = "latents_bad_stage", call = NULL))
    }
  }
  call <- match.call()
  shared <- list(data = data, vars = vars, id = id,
                 n_profiles = n_profiles, variance_model = variance_model,
                 n_starts = n_starts, max_iter = max_iter, tol = tol,
                 min_variance = min_variance, seed = seed, missing = missing,
                 covariance_model = covariance_model, categorical = categorical,
                 min_probability = min_probability, time = time)
  # Passed on only when given, so each stage resolves the default search
  # from its covariance structure as a direct multilpa() call would.
  if (!is.null(search)) shared$search <- search
  if (!is.null(n_screen)) shared$n_screen <- n_screen
  if (!is.null(screen_iter)) shared$screen_iter <- screen_iter
  if (is.null(measurement)) {
    measurement <- do.call(multilpa, c(shared, list(n_group_classes = 1L)))
  } else {
    .multilpa_check_measurement(measurement, n_profiles, vars, categorical,
                                covariance_model, variance_model,
                                .multilpa_requested_levels(data, categorical))
  }
  result <- do.call(multilpa, c(shared, list(
    n_group_classes = n_group_classes,
    start = .multilpa_stage_start(measurement),
    fixed = "measurement")))
  result$call <- call
  result$staged <- TRUE
  result$n_parameters_with_measurement <- result$n_parameters +
    .multilpa_fixed_parameters(result$fixed, n_profiles,
                               length(setdiff(vars, categorical)),
                               .multilpa_category_counts(measurement),
                               variance_model, covariance_model)
  # The staged fit keeps the data; a second copy would double a saved fit.
  measurement[["data"]] <- NULL
  result$stage_one <- measurement
  result
}

#' The measurement values a stage hands on, with their labels kept
#'
#' [starting_values()] drops dimension names, because [multilpa()] reads a start
#' by position. A staged fit cannot afford that for the categorical block: the
#' second stage may name `categorical` in a different order, or see the same
#' factor with its levels declared in a different order, and a positional hand
#' over would then attach a first-stage response distribution to the wrong item
#' or the wrong category and report a likelihood for a model nobody asked for.
#' The labelled blocks are handed over instead, so [multilpa()] aligns them by
#' indicator name and category label and refuses an encoding it cannot align.
#'
#' @param measurement The first-stage fitted `multilpa` model.
#' @return A `multilpa_start` carrying the measurement blocks, with the
#'   categorical blocks named by indicator and their columns named by category.
#' @noRd
.multilpa_stage_start <- function(measurement) {
  start <- starting_values(measurement, what = "measurement")
  if (!is.null(measurement$response_probabilities)) {
    start$response_probabilities <- measurement$response_probabilities
  }
  start
}

#' The category labels a requested stage will observe
#'
#' The second stage encodes its own categorical columns, so the labels it will
#' use come from the data it is about to be given, not from the first stage.
#'
#' @param data The data frame the stage will be fitted to.
#' @param categorical Requested categorical indicator names.
#' @return A named list of category labels per indicator, in code order, or
#'   `NULL` when the request names no categorical indicator or names a column
#'   `data` does not have, in which case [multilpa()] reports the broken data
#'   contract in its own words.
#' @noRd
.multilpa_requested_levels <- function(data, categorical) {
  if (length(categorical) == 0L || !is.data.frame(data) ||
      !all(categorical %in% names(data))) {
    return(NULL)
  }
  .multilpa_encode_categorical(data[, categorical, drop = FALSE])$levels
}

#' Category counts of a fitted model, or NULL when it has no categorical block
#' @param object A fitted `multilpa` model.
#' @return Integer vector of category counts, or `NULL`.
#' @noRd
.multilpa_category_counts <- function(object) {
  if (is.null(object$response_probabilities)) return(NULL)
  vapply(object$response_probabilities, ncol, integer(1))
}

#' Check that a supplied first stage matches the second stage being requested
#'
#' A measurement solution fitted to different indicators, a different number of
#' profiles or a different covariance structure cannot be held fixed here; the
#' mismatch is reported rather than reshaped.
#'
#' @param measurement Fitted `multilpa` model offered as the first stage.
#' @param n_profiles Requested number of profiles.
#' @param vars Requested indicator names.
#' @param categorical Requested categorical indicator names.
#' @param covariance_model Requested residual covariance structure.
#' @param variance_model Requested variance constraint.
#' @param levels Named list of the category labels the requested stage will
#'   observe, in code order, or `NULL` when there are no categorical
#'   indicators. The labels, not their order, are what must match: a stage that
#'   sees the same categories in a different order is aligned by label, while a
#'   stage that sees a different category cannot be aligned at all.
#' @return `NULL`, invisibly; raises `latents_bad_stage` on the first mismatch.
#' @noRd
.multilpa_check_measurement <- function(measurement, n_profiles, vars,
                                        categorical, covariance_model,
                                        variance_model, levels = NULL) {
  mismatch <- function(what, expected, received) {
    stop(errorCondition(sprintf(
      "`measurement` was fitted with %s %s, but %s was requested.",
      what, received, expected), class = "latents_bad_stage", call = NULL))
  }
  if (!identical(as.integer(measurement$n_profiles), as.integer(n_profiles))) {
    mismatch("n_profiles", n_profiles, measurement$n_profiles)
  }
  if (!identical(measurement$vars, vars)) {
    mismatch("vars", paste(vars, collapse = ", "),
             paste(measurement$vars, collapse = ", "))
  }
  if (!identical(sort(measurement$categorical %||% character()), sort(categorical))) {
    mismatch("categorical indicators",
             paste(categorical, collapse = ", ") ,
             paste(measurement$categorical %||% character(), collapse = ", "))
  }
  # The indicators are the same ones; the categories within them must be the
  # same values too, or the held distribution has no meaning on this scale.
  # Order is not part of the requirement, because the hand over is by label.
  if (!is.null(levels)) {
    invisible(lapply(categorical, function(indicator) {
      held <- measurement$categorical_levels[[indicator]]
      wanted <- levels[[indicator]]
      if (is.null(held) || !setequal(held, wanted)) {
        stop(errorCondition(sprintf(
          "`measurement` holds categories %s for `%s`, but this stage observes %s.",
          paste(sprintf("\"%s\"", held %||% character()), collapse = ", "),
          indicator,
          paste(sprintf("\"%s\"", wanted), collapse = ", ")),
          class = "latents_bad_stage", call = NULL))
      }
    }))
  }
  if (!identical(measurement$covariance_model %||% "diagonal", covariance_model)) {
    mismatch("covariance_model", covariance_model, measurement$covariance_model)
  }
  if (!identical(measurement$variance_model, variance_model)) {
    mismatch("variance_model", variance_model, measurement$variance_model)
  }
  invisible(NULL)
}
