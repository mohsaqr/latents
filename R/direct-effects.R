# Direct effects of covariates on continuous indicators.
#
# A direct effect moves an indicator's mean with a covariate within every
# class, by the same amount in each: y_ij = mu_kj + b_j' z_i + e_ij, e_ij with
# the class's variance. Latent GOLD fits it with `y <- 1 + Cluster + z;`. The
# covariate does not change who is in which class (that is
# `profile_covariates`); it removes from the indicator a shift that would
# otherwise be read as a difference between classes (differential item
# functioning; Bandeen-Roche et al. 1997).
#
# The effects ride with the ordinal and count indicators in the fit's `extra`
# carrier, so every evaluation of the likelihood sees the covariates: the
# Gaussian block measures x - Z B' instead of x (.latents_measurement_log_density),
# the effects are the last coordinates of the extra block, their natural and
# unconstrained values coincide, and the M-step updates them once per
# iteration given the new means and variances, an ECM step (Meng and Rubin
# 1993) that keeps the likelihood increasing. The covariates enter with their
# values as given, so `means` are the class means at a covariate value of 0.
#
# A class-varying effect (`direct_effects = list("y ~ z" = "varying")`) takes
# its own value in each class: y_ij = mu_kj + b_kj' z_i + e_ij, Mplus's `y ON z`
# inside `%c#k%`, Latent GOLD's `y <- 1 + Cluster + z Cluster`. With every
# continuous indicator regressed on the same covariates in every class it is
# the expert network of a mixture of experts (MoEClust's `expert = ~ z`;
# Murphy & Murphy 2020). Its rows in the effects table carry their class. The
# E-step measures each class on the indicators with that class's effects
# removed (`.latents_direct_class_moments()`), and the M-step regresses the
# indicators on the covariates class by class, by weighted least squares
# with the intercept, before the covariance structure's own M-step on the
# residuals (`.latents_direct_varying_maximize()`). With the same covariates
# for every indicator that regression is the generalized least squares
# solution under any covariance (Zellner 1962), so the M-step is exact for
# the fourteen structures; with different covariates per indicator it is
# exact under a diagonal covariance only, and other structures are refused.
#
# Murphy, K., & Murphy, T. B. (2020). Gaussian parsimonious clustering models
# with covariates and a noise component. Advances in Data Analysis and
# Classification, 14, 293-325.
# Zellner, A. (1962). An efficient method of estimating seemingly unrelated
# regressions and tests for aggregation bias. Journal of the American
# Statistical Association, 57, 348-368.

#' Parse direct-effect specifications
#'
#' @param direct_effects A character vector of `"indicator ~ covariate"`
#'   terms; several covariates are joined with `+`. Or a list named by such
#'   terms whose values are `"equal"` (the effect is the same in every class,
#'   as for a plain term) or `"varying"` (the effect takes its own value in
#'   each class: differential item functioning that differs by class, Mplus's
#'   `u ON x` inside `%c#k%`).
#' @return A data frame with `indicator`, `covariate` and `varying`, one row
#'   per effect, in the order given.
#' @noRd
.latents_parse_direct_effects <- function(direct_effects) {
  kinds <- NULL
  if (is.list(direct_effects)) {
    terms <- names(direct_effects)
    well_formed <- length(direct_effects) > 0L && !is.null(terms) && !anyNA(terms) &&
      all(nzchar(terms)) && all(vapply(direct_effects, function(value) {
        is.character(value) && length(value) == 1L && !is.na(value) &&
          value %in% c("equal", "varying")
      }, logical(1)))
    if (!well_formed) {
      stop(errorCondition(paste(
        "A list `direct_effects` is named by its terms, \"indicator ~ covariate\",",
        "and gives each \"equal\" (the same effect in every class) or \"varying\"",
        "(an effect in each class)."),
        class = "latents_bad_argument", call = NULL))
    }
    kinds <- unlist(direct_effects, use.names = FALSE)
    direct_effects <- terms
  }
  if (!is.character(direct_effects) || anyNA(direct_effects)) {
    stop(errorCondition("`direct_effects` must be a character vector without missing values.",
                        class = "latents_bad_argument", call = NULL))
  }
  kinds <- kinds %||% rep("equal", length(direct_effects))
  # strsplit() drops a trailing empty field ("y ~ z +" would read as "y ~ z"),
  # so a space is appended to keep it and have it refused as empty.
  split <- function(text, separator) strsplit(paste0(text, " "), separator, fixed = TRUE)
  pieces <- split(direct_effects, "~")
  malformed <- lengths(pieces) != 2L
  sides <- lapply(pieces[!malformed], trimws)
  indicators <- vapply(sides, `[[`, character(1), 1L)
  covariates <- lapply(sides, function(side) trimws(split(side[[2L]], "+")[[1L]]))
  malformed[!malformed] <- !nzchar(indicators) |
    vapply(covariates, function(names) length(names) == 0L || !all(nzchar(names)), logical(1))
  if (any(malformed)) {
    stop(errorCondition(sprintf(paste(
      "`direct_effects` terms are written \"indicator ~ covariate\", several",
      "covariates joined with `+`; %s is not."),
      paste(sprintf("\"%s\"", direct_effects[malformed]), collapse = ", ")),
      class = "latents_bad_argument", call = NULL))
  }
  effects <- data.frame(indicator = rep(indicators, lengths(covariates)),
                        covariate = unlist(covariates),
                        varying = rep(kinds == "varying", lengths(covariates)),
                        stringsAsFactors = FALSE)
  repeated <- duplicated(effects[c("indicator", "covariate")])
  if (any(repeated)) {
    stop(errorCondition(sprintf(
      "`direct_effects` names %s more than once.",
      paste(sprintf("\"%s ~ %s\"", effects$indicator[repeated], effects$covariate[repeated]),
            collapse = ", ")),
      class = "latents_bad_argument", call = NULL))
  }
  effects
}

#' Give each class its own copy of the class-varying effects
#'
#' A class-varying effect is one coefficient per class; it is expanded into
#' one row per class, with `class` its number. A class-invariant effect keeps
#' one row, `class` `NA`.
#' @param effects A table with a logical `varying` column (and any others).
#' @param n_profiles Number of classes.
#' @return The table with `class` (integer) in place of `varying`, the rows of
#'   each varying effect in class order where the effect was.
#' @noRd
.latents_expand_varying <- function(effects, n_profiles) {
  stopifnot("`effects` must carry `varying`" = is.data.frame(effects) &&
              is.logical(effects$varying),
            "`n_profiles` must be a positive count" = length(n_profiles) == 1L &&
              n_profiles >= 1L)
  copies <- ifelse(effects$varying, as.integer(n_profiles), 1L)
  expanded <- effects[rep(seq_len(nrow(effects)), copies), , drop = FALSE]
  expanded$class <- unlist(lapply(seq_len(nrow(effects)), function(row) {
    if (effects$varying[[row]]) seq_len(n_profiles) else NA_integer_
  }), use.names = FALSE)
  expanded$varying <- NULL
  row.names(expanded) <- NULL
  expanded
}

#' The rows of an effects table that act in one class
#' @param effects A carrier's effects table, with `class`.
#' @param profile A class number.
#' @return Logical, one per row: the shared effects and those of `profile`.
#' @noRd
.latents_effects_in_class <- function(effects, profile) {
  is.na(effects$class %||% rep(NA_integer_, nrow(effects))) |
    (effects$class %||% rep(NA_integer_, nrow(effects))) %in% profile
}

#' Whether any effect of a carrier differs by class
#' @param direct A carrier entry (`direct`, `item_direct`, `location_direct`),
#'   or `NULL`.
#' @return `TRUE` or `FALSE`.
#' @noRd
.latents_has_varying <- function(direct) {
  !is.null(direct) && any(!is.na(direct$effects$class %||% NA_integer_))
}

#' Refuse the settings direct effects are not fitted with
#' @param conflicts A named logical vector, `TRUE` where a setting is in use.
#' @return `NULL`, invisibly.
#' @noRd
.latents_check_direct_conflicts <- function(conflicts) {
  if (any(conflicts)) {
    stop(errorCondition(sprintf(paste(
      "Direct effects on continuous indicators are fitted in a profile model",
      "with a diagonal covariance (EEI or VVI), or, when every one varies by",
      "class, with any covariance structure but a factor-analytic one; they",
      "are not combined with %s."),
      paste(names(conflicts)[conflicts], collapse = ", ")),
      class = "latents_bad_argument", call = NULL))
  }
  invisible(NULL)
}

#' Refuse class-varying effects that do not form an expert network
#'
#' Under a covariance with free correlations the class-by-class regressions
#' of the M-step are exact only when every continuous indicator has the same
#' covariates (`.latents_direct_varying_maximize()`): MoEClust's expert
#' network, `expert = ~ z`.
#' @param effects The parsed effects on continuous indicators.
#' @param continuous The continuous indicators.
#' @param structure The covariance structure.
#' @return `NULL`, invisibly; `latents_bad_argument` otherwise.
#' @noRd
.latents_check_expert_effects <- function(effects, continuous, structure) {
  sets <- lapply(continuous, function(indicator) {
    sort(effects$covariate[effects$indicator == indicator])
  })
  same <- length(sets) > 0L && length(sets[[1L]]) > 0L &&
    all(vapply(sets, identical, logical(1), sets[[1L]]))
  if (!same) {
    stop(errorCondition(sprintf(paste(
      "Under the %s covariance structure, class-varying direct effects regress",
      "every continuous indicator on the same covariates (an expert network);",
      "give each of %s the same \"varying\" covariates, or use a diagonal",
      "structure."), structure,
      paste(sprintf("`%s`", continuous), collapse = ", ")),
      class = "latents_bad_argument", call = NULL))
  }
  invisible(NULL)
}

#' Put prepared direct effects into the extra carrier
#' @param extra The carrier of the ordinal and count indicators, or `NULL`.
#' @param direct From `.latents_prepare_direct()`.
#' @return The carrier with `direct`; a carrier without ordinal or count
#'   indicators when there were none.
#' @noRd
.latents_add_direct <- function(extra, direct) {
  extra <- extra %||% list(ordinal = NULL, ordinal_levels = list(),
                           ordinal_categories = integer(), count = NULL,
                           count_model = "poisson", count_dispersion = "varying")
  extra$direct <- direct
  extra
}

#' Centre the covariates of direct effects for fitting
#'
#' The model y = m + B z is the same model as y = (m + B c) + B (z - c), so
#' EM can run on centred covariates, where the intercepts and the effects are
#' nearly uncorrelated, and `.latents_uncenter_direct()` moves the means back.
#'
#' @param extra The extra carrier, or `NULL`.
#' @param x Continuous indicators, used to select the observations of each
#'   effect's target; `NULL` uses every row.
#' @param row_weights Optional sampling weights in observation order.
#' @return The carrier with one centred internal covariate column per effect,
#'   its target-specific `centers` and `scales`. The original carrier is kept
#'   on the reported fit, retaining the caller's covariate names and columns.
#' @noRd
.latents_center_direct <- function(extra, x = NULL, row_weights = NULL) {
  stopifnot(is.null(extra) || is.list(extra), is.null(x) || is.matrix(x),
            is.null(row_weights) || is.numeric(row_weights))
  if (is.null(extra$direct)) return(extra)
  effects <- extra$direct$effects
  values <- extra$direct$covariates[, effects$covariate_column, drop = FALSE]
  weights <- row_weights %||% rep(1, nrow(values))
  stopifnot(length(weights) == nrow(values),
            is.null(x) || nrow(x) == nrow(values))
  # A predictor value on a missing target or a zero-weight row supplies no
  # information about this effect. Including it in the centre can make a
  # regular intercept/slope pair arbitrarily collinear. Each target gets its
  # own chart, even when its predictor is shared with another target.
  observed <- if (is.null(x)) matrix(TRUE, nrow(values), ncol(values)) else
    !is.na(x[, effects$column, drop = FALSE])
  observed <- observed & weights > 0
  # Only those rows identify the effect. A covariate with one value there is
  # collinear with the class means: its centred column is rounding noise, and
  # solving on it returns an arbitrary effect and arbitrary uncentred means.
  constant <- vapply(seq_len(ncol(values)), function(column) {
    length(unique(values[observed[, column], column])) < 2L
  }, logical(1))
  if (any(constant)) {
    stop(errorCondition(sprintf(paste(
      "The direct effect%s %s cannot be told apart from the class means: the",
      "covariate takes one value only in the rows that observe the indicator",
      "(with a positive weight)."),
      if (sum(constant) > 1L) "s" else "",
      paste(sprintf("\"%s ~ %s\"", effects$indicator[constant],
                    effects$covariate[constant]), collapse = ", ")),
      class = "latents_bad_data", call = NULL))
  }
  # Several covariates of one indicator must not be collinear on those rows.
  .latents_check_direct_rank(extra$direct$covariates, effects, function(indicator) {
    observed[, match(indicator, effects$indicator)]
  })
  centers <- vapply(seq_len(ncol(values)), function(column) {
    rows <- observed[, column]
    stats::weighted.mean(values[rows, column], weights[rows])
  }, numeric(1))
  scales <- vapply(seq_len(ncol(values)), function(column) {
    stats::sd(values[observed[, column], column])
  }, numeric(1))
  extra$direct$covariates <- sweep(values, 2L, centers, "-")
  extra$direct$effects$covariate_column <- seq_len(nrow(effects))
  extra$direct$centers <- centers
  extra$direct$scales <- scales
  extra
}

#' Express means fitted on centred covariates at a covariate value of zero
#' @param parameters The fitted parameters, means at the covariates' centres.
#' @param extra The carrier the fit was made with, from `.latents_center_direct()`.
#' @return `parameters` with `means` at zero covariate values.
#' @noRd
.latents_uncenter_direct <- function(parameters, extra) {
  centers <- extra$direct$centers
  if (is.null(centers)) return(parameters)
  # Each class's means move by its own effects (the shared ones and its
  # class-varying ones) at the centres.
  shifts <- vapply(seq_len(nrow(parameters$means)), function(profile) {
    as.vector(.latents_direct_matrix(extra$direct, parameters$direct_effects,
                                     ncol(parameters$means), profile) %*% centers)
  }, numeric(ncol(parameters$means)))
  parameters$means <- parameters$means - t(matrix(shifts, ncol(parameters$means)))
  parameters
}

#' A fit's direct effects as a set, for comparing two fits
#'
#' Every carrier counts (continuous, ordinal and count, categorical), and so
#' does whether an effect is the same in every class: `u ~ z` and
#' `list("u ~ z" = "varying")` are different models (review M3, D5).
#' @param fit A fitted model.
#' @return The sorted `"indicator:covariate:equal"` (or `":varying"`) names;
#'   empty without effects.
#' @noRd
.latents_direct_key <- function(fit) {
  extra <- fit$extra_data
  tables <- Filter(Negate(is.null), list(extra$direct$effects,
                                         extra$location_direct$effects,
                                         extra$item_direct$effects))
  if (length(tables) == 0L) return(character())
  keys <- unlist(lapply(tables, function(effects) {
    varying <- !is.na(effects$class %||% rep(NA_integer_, nrow(effects)))
    paste(effects$indicator, effects$covariate, ifelse(varying, "varying", "equal"),
          sep = ":")
  }), use.names = FALSE)
  sort(unique(keys))
}

#' The `direct_effects` terms of a table of effects, for printing
#' @param effects From `.latents_parse_direct_effects()` or a carrier's
#'   effects table.
#' @return One `"indicator ~ covariate + ..."` term per indicator and kind; a
#'   class-varying term ends in `" (by class)"`.
#' @noRd
.latents_direct_terms <- function(effects) {
  argument <- .latents_direct_argument(effects)
  if (!is.list(argument)) return(argument)
  paste0(names(argument), ifelse(unlist(argument) == "varying", " (by class)", ""))
}

#' The `direct_effects` argument that fits a table of effects again
#'
#' @param effects From `.latents_parse_direct_effects()` (with `varying`) or
#'   a carrier's effects table (with `class`).
#' @return One `"indicator ~ covariate + ..."` term per indicator and kind: a
#'   character vector when every effect is the same in each class, otherwise a
#'   list naming each term with `"equal"` or `"varying"`.
#' @noRd
.latents_direct_argument <- function(effects) {
  varying <- if (!is.null(effects$varying)) effects$varying else
    if (!is.null(effects$class)) !is.na(effects$class) else rep(FALSE, nrow(effects))
  unique_effects <- unique(data.frame(indicator = effects$indicator,
                                      covariate = effects$covariate,
                                      varying = varying, stringsAsFactors = FALSE))
  if (nrow(unique_effects) == 0L) return(character())
  # One term per run of consecutive effects of one indicator and kind, so the
  # argument parses back to the effects in the order the table has them: a
  # refit's effects then sit where the fit's do. Gathering an indicator's
  # effects into one term reordered `"u ~ a", "v ~ b", "u ~ c"`, and the
  # bootstrap read the refit's `u ~ c` as `v ~ b` (review M3, D3).
  key <- paste(unique_effects$indicator, unique_effects$varying, sep = "\r")
  run <- cumsum(c(TRUE, key[-1L] != key[-length(key)]))
  first <- !duplicated(run)
  terms <- vapply(split(unique_effects$covariate, run), paste, character(1),
                  collapse = " + ")
  terms <- sprintf("%s ~ %s", unique_effects$indicator[first], unname(terms))
  kinds <- unique_effects$varying[first]
  if (!any(kinds)) return(terms)
  stats::setNames(as.list(ifelse(kinds, "varying", "equal")), terms)
}

#' Join two `direct_effects` arguments
#' @param first,second Arguments as `.latents_direct_argument()` returns them.
#' @return One argument: a character vector when both are, otherwise a list.
#' @noRd
.latents_join_direct_arguments <- function(first, second) {
  if (!is.list(first) && !is.list(second)) return(c(first, second))
  as_list <- function(argument) {
    if (is.list(argument)) argument else
      stats::setNames(as.list(rep("equal", length(argument))), argument)
  }
  c(as_list(first), as_list(second))
}

#' The `direct_effects` argument that refits a fit's effects
#' @param extra The fit's carrier, or `NULL`.
#' @return Every carrier's effects as one argument (`.latents_direct_argument()`):
#'   those on continuous indicators, then on ordinal and count ones, then on
#'   categorical ones; `character()` without any.
#' @noRd
.latents_fit_direct_argument <- function(extra) {
  tables <- Filter(Negate(is.null), list(extra$direct$effects,
                                         extra$location_direct$effects,
                                         extra$item_direct$effects))
  Reduce(.latents_join_direct_arguments, lapply(tables, .latents_direct_argument),
         character())
}

#' Validate direct effects against the data and prepare the covariates
#'
#' @param data The fitting data.
#' @param effects From `.latents_parse_direct_effects()`.
#' @param vars,continuous The fit's indicators and its continuous ones, in
#'   the order of the continuous matrix.
#' @param n_profiles Number of classes, for the class-varying effects.
#' @return A list with `covariates` (rows by covariates, numeric) and
#'   `effects`, which adds `column` (the indicator's column of the continuous
#'   matrix), `covariate_column` and `class` (one row per class for a
#'   class-varying effect, `NA` for a shared one).
#' @noRd
.latents_prepare_direct <- function(data, effects, vars, continuous, n_profiles = 1L) {
  not_continuous <- setdiff(effects$indicator, continuous)
  if (length(not_continuous) > 0L) {
    stop(errorCondition(sprintf(paste(
      "A direct effect moves the mean of a continuous indicator, the logits",
      "of a categorical one or the location or mean of an ordinal or count one;",
      "%s %s none of these among `vars` (censored indicators take no direct",
      "effects)."),
      paste(sprintf("`%s`", not_continuous), collapse = ", "),
      if (length(not_continuous) > 1L) "are" else "is"),
      class = "latents_bad_argument", call = NULL))
  }
  covariates <- unique(effects$covariate)
  indicators_as_covariates <- intersect(covariates, vars)
  if (length(indicators_as_covariates) > 0L) {
    stop(errorCondition(sprintf(
      "%s %s an indicator, so it cannot also be a covariate of a direct effect.",
      paste(sprintf("`%s`", indicators_as_covariates), collapse = ", "),
      if (length(indicators_as_covariates) > 1L) "are" else "is"),
      class = "latents_bad_argument", call = NULL))
  }
  absent <- setdiff(covariates, names(data))
  if (length(absent) > 0L) {
    stop(errorCondition(sprintf("`data` has no column %s for a direct effect.",
                                paste(sprintf("`%s`", absent), collapse = ", ")),
                        class = "latents_bad_data", call = NULL))
  }
  values <- .latents_direct_covariates(data, covariates)
  constant <- covariates[vapply(covariates, function(name) {
    length(unique(values[, name])) < 2L
  }, logical(1))]
  if (length(constant) > 0L) {
    stop(errorCondition(sprintf(paste(
      "Covariate %s takes one value only, so its effect cannot be told apart",
      "from the class means."), paste(sprintf("`%s`", constant), collapse = ", ")),
      class = "latents_bad_data", call = NULL))
  }
  effects$column <- match(effects$indicator, continuous)
  effects$covariate_column <- match(effects$covariate, covariates)
  if (is.null(effects$varying)) effects$varying <- FALSE
  list(covariates = values, effects = .latents_expand_varying(effects, n_profiles))
}

#' Refuse direct effects whose covariates are collinear
#'
#' An indicator's effects are identified apart from its class parameters only
#' when its covariates and a constant are linearly independent on the rows
#' that observe it (with a positive weight): with `z2 = 1 + z`, `u ~ z + z2`
#' has a line of effects and class parameters with one likelihood, which
#' inflated the parameter count and left the information singular, or broke
#' the continuous M-step (review M3, D4). Each covariate is standardized
#' before the rank is read, so its units do not decide it.
#' @param values Rows-by-covariates matrix holding the effects' covariates.
#' @param effects A table with `indicator` and `covariate`, one row per effect
#'   (class-varying rows may repeat).
#' @param observed_of A function of an indicator name returning the logical
#'   rows that observe it.
#' @return `NULL`, invisibly; raises `latents_not_identified`.
#' @noRd
.latents_check_direct_rank <- function(values, effects, observed_of) {
  indicators <- unique(effects$indicator)
  collinear <- vapply(indicators, function(indicator) {
    covariates <- unique(effects$covariate[effects$indicator == indicator])
    if (length(covariates) < 2L) return(FALSE)
    rows <- observed_of(indicator)
    block <- values[rows, covariates, drop = FALSE]
    spread <- apply(block, 2L, stats::sd)
    # A covariate constant on these rows is refused by name elsewhere.
    if (any(!is.finite(spread) | spread <= 0)) return(FALSE)
    design <- cbind(1, sweep(sweep(block, 2L, colMeans(block), "-"), 2L, spread, "/"))
    qr(design)$rank < ncol(design)
  }, logical(1))
  if (any(collinear)) {
    stop(errorCondition(sprintf(paste(
      "The direct effects on %s are not identified: their covariates and a",
      "constant are linearly dependent in the rows that observe the indicator",
      "(with a positive weight). Drop a covariate that the others determine."),
      paste(sprintf("`%s`", indicators[collinear]), collapse = ", ")),
      class = "latents_not_identified", call = NULL))
  }
  invisible(NULL)
}

#' The covariate columns of a direct effect, checked
#' @param data A data frame holding the covariates.
#' @param covariates Their names.
#' @return A rows-by-covariates numeric matrix.
#' @noRd
.latents_direct_covariates <- function(data, covariates) {
  absent <- setdiff(covariates, names(data))
  if (length(absent) > 0L) {
    stop(errorCondition(sprintf(
      "`data` lacks the direct-effect covariate%s %s.",
      if (length(absent) > 1L) "s" else "",
      paste(sprintf("`%s`", absent), collapse = ", ")),
      class = "latents_bad_data", call = NULL))
  }
  unusable <- covariates[!vapply(data[covariates], function(value) {
    is.numeric(value) && is.null(dim(value)) && all(is.finite(value))
  }, logical(1))]
  if (length(unusable) > 0L) {
    stop(errorCondition(sprintf(paste(
      "A direct-effect covariate must be numeric and observed in every row;",
      "%s %s not. Code a categorical covariate as indicator columns."),
      paste(sprintf("`%s`", unusable), collapse = ", "),
      if (length(unusable) > 1L) "are" else "is"),
      class = "latents_bad_data", call = NULL))
  }
  matrix(as.numeric(as.matrix(data[covariates])), nrow(data), length(covariates),
         dimnames = list(NULL, covariates))
}

#' The direct effects as an indicators-by-covariates coefficient matrix
#' @param direct The `direct` entry of the extra carrier.
#' @param values The effects, one per row of `direct$effects`.
#' @param n_indicators Columns of the continuous matrix.
#' @param profile `NULL` for the effects shared by the classes, or a class,
#'   whose class-varying effects join them.
#' @return An `n_indicators` by covariates matrix, zero where no effect is fitted.
#' @noRd
.latents_direct_matrix <- function(direct, values, n_indicators, profile = NULL) {
  coefficients <- matrix(0, n_indicators, ncol(direct$covariates))
  acting <- .latents_effects_in_class(direct$effects, profile)
  coefficients[cbind(direct$effects$column, direct$effects$covariate_column)[
    acting, , drop = FALSE]] <- values[acting]
  coefficients
}

#' Remove the direct effects from the continuous indicators
#'
#' @param x The continuous matrix, `NA` where unobserved.
#' @param extra The extra carrier, or `NULL`.
#' @param parameters A parameter list, possibly with `direct_effects`.
#' @param profile `NULL`, or the class whose class-varying effects are removed
#'   too. Without class-varying effects every class removes the same.
#' @return `x - Z B'`; `x` itself when there are no effects.
#' @noRd
.latents_direct_shift <- function(x, extra, parameters, profile = NULL) {
  direct <- extra$direct
  if (is.null(direct) || is.null(parameters$direct_effects)) return(x)
  x - tcrossprod(direct$covariates,
                 .latents_direct_matrix(direct, parameters$direct_effects, ncol(x),
                                        profile))
}

#' Update the direct effects given the class means and variances
#'
#' With the means and the diagonal variances held, the expected complete-data
#' log likelihood of indicator j is a weighted least squares in its effects:
#' sum_i sum_k r_ik (x_ij - mu_kj - b_j' z_i)^2 / s2_kj, whose minimum solves
#' (sum_i w_ij z_i z_i') b_j = sum_i z_i sum_k r_ik (x_ij - mu_kj) / s2_kj with
#' w_ij = sum_k r_ik / s2_kj. Rows where the indicator is unobserved carry no
#' information about it under a diagonal covariance. Only the effects shared
#' by the classes are updated here; with class-varying effects too, their
#' current values are held, and each class's residual is measured from its
#' mean plus its own varying effects.
#'
#' @param x The continuous matrix, unshifted.
#' @param extra The extra carrier.
#' @param posteriors Rows by profiles.
#' @param means,variances Profiles by indicators.
#' @param values The current effects (the class-varying ones are held), or
#'   `NULL` when every effect is shared.
#' @return The effects, one per row of `extra$direct$effects`.
#' @noRd
.latents_direct_maximize <- function(x, extra, posteriors, means, variances,
                                     values = NULL) {
  direct <- extra$direct
  effects <- direct$effects
  updated <- values %||% numeric(nrow(effects))
  shared <- is.na(effects$class %||% rep(NA_integer_, nrow(effects)))
  if (!any(shared)) return(updated)
  varying <- .latents_has_varying(direct)
  indicators <- unique(effects$column[shared])
  solved <- lapply(indicators, function(column) {
    rows <- which(effects$column == column & shared)
    observed <- !is.na(x[, column])
    precision <- sweep(posteriors[observed, , drop = FALSE], 2L, variances[, column], "/")
    weight <- rowSums(precision)
    centred <- if (!varying) outer(x[observed, column], means[, column], "-") else {
      matrix(vapply(seq_len(ncol(posteriors)), function(profile) {
        x[observed, column] - means[profile, column] -
          .latents_direct_varying_part(direct, updated, column, profile)[observed]
      }, numeric(sum(observed))), sum(observed))
    }
    residual <- rowSums(precision * centred)
    design <- direct$covariates[observed, effects$covariate_column[rows], drop = FALSE]
    # Solve on the weighted design: its cross-product squares the condition
    # number and can appear singular even when the covariates have full rank.
    positive <- weight > 0
    root_weight <- sqrt(weight[positive])
    as.vector(qr.solve(design[positive, , drop = FALSE] * root_weight,
                       residual[positive] / root_weight))
  })
  updated[unlist(lapply(indicators, function(column) {
    which(effects$column == column & shared)
  }))] <- unlist(solved)
  updated
}

#' What one class's class-varying effects add to one indicator
#' @param direct The carrier's `direct` entry.
#' @param values The effects.
#' @param column The indicator's column of the continuous matrix.
#' @param profile The class.
#' @return One value per row, `sum_c b_kjc z_ic` over the class-varying
#'   effects of class `profile` on the indicator; zero without any.
#' @noRd
.latents_direct_varying_part <- function(direct, values, column, profile) {
  rows <- which(direct$effects$column == column & direct$effects$class %in% profile)
  if (length(rows) == 0L) return(numeric(nrow(direct$covariates)))
  as.vector(direct$covariates[, direct$effects$covariate_column[rows], drop = FALSE] %*%
              values[rows])
}

#' Gaussian log densities and conditional moments, each class on its own
#' indicators
#'
#' With class-varying effects each class removes its own effects from the
#' indicators, so the Gaussian block is evaluated once per class, on that
#' class's shifted indicators, with `.multilpa_gaussian_moments()`.
#' @param x The continuous matrix, unshifted, `NA` where unobserved.
#' @param extra The carrier.
#' @param parameters The point.
#' @return A list with `log_density` (rows by classes) and `moments` (one
#'   entry per class, as `.multilpa_gaussian_moments()` gives them; their
#'   `expected` values are of the shifted indicators).
#' @noRd
.latents_direct_class_moments <- function(x, extra, parameters) {
  n_profiles <- nrow(parameters$means)
  pieces <- lapply(seq_len(n_profiles), function(profile) {
    one <- list(means = parameters$means[profile, , drop = FALSE],
                variances = parameters$variances[profile, , drop = FALSE])
    if (!is.null(parameters$covariances)) {
      one$covariances <- parameters$covariances[, , profile, drop = FALSE]
    }
    .multilpa_gaussian_moments(.latents_direct_shift(x, extra, parameters, profile), one)
  })
  list(log_density = matrix(vapply(pieces, function(piece) piece$log_density[, 1L],
                                   numeric(nrow(x))), nrow(x), n_profiles),
       moments = lapply(pieces, function(piece) piece$moments[[1L]]))
}

#' M-step of the Gaussian block with class-varying direct effects
#'
#' Class by class, each indicator with class-varying effects is regressed on
#' its covariates and an intercept by weighted least squares (weights the
#' posteriors), the indicator taken with the shared effects removed and, where
#' it is unobserved, at its conditional expectation from the E-step. The
#' residuals then go to `.multilpa_maximize_moments()`, whose means are the
#' regressions' intercepts and whose covariances follow the structure. With
#' identical covariates for every indicator the regression is the
#' generalized least squares solution under any covariance (Zellner 1962);
#' under a diagonal one each indicator is its own regression whatever its
#' covariates. The shared effects are updated afterwards
#' (`.latents_direct_maximize()`), an ECM step.
#'
#' @param x The continuous matrix, unshifted.
#' @param expectation The expectation, with `gaussian_moments` from
#'   `.latents_direct_class_moments()` at `current`.
#' @param extra The carrier.
#' @param current The current point.
#' @param ... Passed to `.multilpa_maximize_moments()`.
#' @return The Gaussian blocks of `.multilpa_maximize_moments()` and
#'   `direct_effects`, the class-varying ones updated and the shared ones
#'   at their current values.
#' @noRd
.latents_direct_varying_maximize <- function(x, expectation, extra, current, ...) {
  direct <- extra$direct
  effects <- direct$effects
  values <- current$direct_effects
  posteriors <- expectation$subject_posteriors
  updated <- values
  classes <- lapply(seq_len(ncol(posteriors)), function(profile) {
    moments <- expectation$gaussian_moments[[profile]]
    weight <- posteriors[, profile]
    columns <- unique(effects$column[effects$class %in% profile])
    # The indicators with this class's varying effects put back.
    restored <- moments$expected
    restored[, columns] <- restored[, columns, drop = FALSE] +
      vapply(columns, function(column) {
        .latents_direct_varying_part(direct, values, column, profile)
      }, numeric(nrow(x)))
    positive <- weight > 0
    root_weight <- sqrt(weight[positive])
    solved <- lapply(columns, function(column) {
      rows <- which(effects$column == column & effects$class %in% profile)
      design <- cbind(1, direct$covariates[, effects$covariate_column[rows], drop = FALSE])
      coefficients <- qr.solve(design[positive, , drop = FALSE] * root_weight,
                               restored[positive, column] * root_weight)
      list(rows = rows, values = coefficients[-1L])
    })
    list(rows = unlist(lapply(solved, `[[`, "rows")),
         values = unlist(lapply(solved, `[[`, "values")),
         moments = moments, restored = restored, columns = columns)
  })
  invisible(lapply(classes, function(class) updated[class$rows] <<- class$values))
  # The residuals of the new regressions, as the E-step's moments.
  expectation$gaussian_moments <- lapply(seq_along(classes), function(profile) {
    class <- classes[[profile]]
    moments <- class$moments
    moments$expected <- class$restored
    moments$expected[, class$columns] <- class$restored[, class$columns, drop = FALSE] -
      vapply(class$columns, function(column) {
        .latents_direct_varying_part(direct, updated, column, profile)
      }, numeric(nrow(x)))
    moments
  })
  gaussian <- .multilpa_maximize_moments(x, expectation, ...)
  gaussian$direct_effects <- updated
  gaussian
}

#' Scores of the direct effects
#'
#' The score of b_jc is sum_i z_ic sum_k r_ik (x~_ij - mu_kj) / s2_kj, where
#' x~ is the indicator with the effects removed: the mean score of indicator j
#' weighted by the covariate. A class-varying effect's score is its class's
#' term alone; with class-varying effects the residuals are each class's own,
#' at their conditional expectations where unobserved, and weighted by the
#' class's precision (inverse covariance) under a full covariance.
#'
#' @param x The continuous matrix, unshifted.
#' @param extra The extra carrier.
#' @param posteriors Rows by profiles (weighted, under sampling weights).
#' @param parameters The point, with `means`, `variances` and `direct_effects`.
#' @param group_index Group of each row, or `NULL` for the total.
#' @return Groups (or one row) by effects.
#' @noRd
.latents_direct_scores <- function(x, extra, posteriors, parameters, group_index = NULL) {
  direct <- extra$direct
  effects <- direct$effects
  contribution <- if (.latents_has_varying(direct)) {
    moments <- .latents_direct_class_moments(x, extra, parameters)$moments
    weighted <- lapply(seq_len(ncol(posteriors)), function(profile) {
      residual <- sweep(moments[[profile]]$expected, 2L, parameters$means[profile, ], "-")
      scaled <- if (is.null(parameters$covariances)) {
        sweep(residual, 2L, parameters$variances[profile, ], "/")
      } else residual %*% chol2inv(chol(matrix(parameters$covariances[, , profile],
                                               ncol(x), ncol(x))))
      scaled * posteriors[, profile]
    })
    vapply(seq_len(nrow(effects)), function(row) {
      class <- effects$class[[row]]
      column <- effects$column[[row]]
      score <- if (is.na(class)) {
        Reduce(`+`, lapply(weighted, function(block) block[, column]))
      } else weighted[[class]][, column]
      score * direct$covariates[, effects$covariate_column[[row]]]
    }, numeric(nrow(x)))
  } else {
    shifted <- .latents_direct_shift(x, extra, parameters)
    vapply(seq_len(nrow(effects)), function(row) {
      column <- effects$column[[row]]
      observed <- !is.na(shifted[, column])
      residual <- ifelse(observed, shifted[, column], 0)
      precision <- sweep(posteriors, 2L, parameters$variances[, column], "/")
      rowSums(precision * outer(residual, parameters$means[, column], "-")) * observed *
        direct$covariates[, effects$covariate_column[[row]]]
    }, numeric(nrow(x)))
  }
  contribution <- matrix(contribution, nrow(x), nrow(effects))
  if (is.null(group_index)) {
    matrix(colSums(contribution), 1L, ncol(contribution))
  } else rowsum(contribution, group_index, reorder = FALSE)
}

#' Rebuild a fit's direct-effect covariates from a data frame
#' @param direct The fit's `direct` entry.
#' @param data A data frame with the covariate columns.
#' @return The `direct` entry with the covariates read from `data`.
#' @noRd
.latents_direct_like <- function(direct, data) {
  direct$covariates <- .latents_direct_covariates(data, colnames(direct$covariates))
  direct
}

#' The direct effects of a fit, with their standard errors
#'
#' @param x A fit with direct effects.
#' @param data The fitting data, or `NULL` for the columns the fit carries.
#' @return One row per effect: `indicator`, `covariate`, `estimate`,
#'   `standard_error`, `statistic`, `p_value`, `conf_low` and `conf_high`;
#'   with effects on categorical indicators a `category` column, and with
#'   class-varying effects a first column `profile` (`NA` for an effect
#'   shared by the classes).
#' @noRd
.latents_direct_frame <- function(x, data = NULL) {
  carriers <- x$extra_data[c("direct", "location_direct", "item_direct")]
  if (all(vapply(carriers, is.null, logical(1)))) {
    stop(errorCondition("This fit has no direct effects; fit them with `direct_effects`.",
                        class = "latents_no_direct_effects", call = NULL))
  }
  errors <- .multilpa_table_errors(x, data, boundary = "fix")
  # Effects on continuous, ordinal and count indicators, then on categorical
  # ones, which add a `category` column: the category whose logit, against
  # the first, the effect moves. A fit with effects on continuous indicators
  # only has the table it always had.
  frames <- Filter(Negate(is.null), list(
    if (!is.null(carriers$direct)) .latents_continuous_direct_frame(x, errors),
    if (!is.null(carriers$location_direct)) .latents_location_direct_frame(x, errors),
    if (!is.null(carriers$item_direct)) .latents_categorical_direct_frame(x, errors)))
  if (length(frames) == 1L) return(frames[[1L]])
  columns <- unique(unlist(lapply(frames, names)))
  columns <- c(intersect("profile", columns), setdiff(columns, "profile"))
  filled <- lapply(frames, function(frame) {
    if (!"category" %in% names(frame)) frame$category <- NA_character_
    if (!"profile" %in% names(frame)) frame$profile <- NA_integer_
    frame[intersect(columns, names(frame))]
  })
  frame <- do.call(rbind, filled)
  # The category column sits after the covariate, as in a categorical fit.
  ordered <- c(intersect("profile", columns), "indicator", "covariate",
               intersect("category", columns),
               setdiff(columns, c("profile", "indicator", "covariate", "category")))
  frame <- frame[ordered]
  if (all(is.na(frame$category))) frame$category <- NULL
  row.names(frame) <- NULL
  frame
}

#' Put a class column before a table of direct effects
#' @param frame The table, one row per effect.
#' @param class Each row's class, `NA` for a shared effect; `NULL` for none.
#' @return `frame`, with a first column `profile` when an effect varies by
#'   class, unchanged otherwise.
#' @noRd
.latents_direct_profile_column <- function(frame, class) {
  if (is.null(class) || all(is.na(class))) return(frame)
  cbind(data.frame(profile = as.integer(class)), frame)
}

#' The inference outcome of each direct effect on a continuous, ordinal or
#' count indicator
#' @param effects A carrier's effects table.
#' @return `"shared"`, or `"profile_k"` for a class-varying effect.
#' @noRd
.latents_direct_outcome <- function(effects) {
  class <- effects$class %||% rep(NA_integer_, nrow(effects))
  ifelse(is.na(class), "shared", paste0("profile_", class))
}

#' The direct effects on continuous indicators as table rows
#' @param x A fit with such effects.
#' @param errors The fit's inference table, or `NULL`.
#' @return One row per effect: `indicator`, `covariate`, `estimate`,
#'   `standard_error`, `statistic`, `p_value`, `conf_low` and `conf_high`;
#'   `profile` first with class-varying effects.
#' @noRd
.latents_continuous_direct_frame <- function(x, errors) {
  .latents_effects_frame(x$extra_data$direct$effects, x$direct_effects, errors)
}

#' A carrier's direct effects as table rows
#' @param effects The carrier's effects table.
#' @param values The estimates, one per row.
#' @param errors The fit's inference table, or `NULL`.
#' @return As `.latents_continuous_direct_frame()`.
#' @noRd
.latents_effects_frame <- function(effects, values, errors) {
  # Spelled by the helper the inference table's producers use, so a colon in
  # an indicator or covariate name does not lose the match (review 2026-10-26).
  key <- paste(.latents_direct_outcome(effects),
               .latents_term(effects$indicator, effects$covariate), sep = "\r")
  wanted <- if (is.null(errors)) NULL else
    errors[errors$parameter == "direct_effect", , drop = FALSE]
  matched <- if (is.null(wanted)) rep(NA_integer_, length(key)) else
    match(key, paste(wanted$outcome, wanted$term, sep = "\r"))
  column <- function(name) if (is.null(wanted)) rep(NA_real_, length(key)) else wanted[[name]][matched]
  frame <- data.frame(indicator = effects$indicator, covariate = effects$covariate,
                      estimate = unname(values),
                      standard_error = column("standard_error"),
                      statistic = column("statistic"),
                      p_value = column("p_value"), conf_low = column("conf_low"),
                      conf_high = column("conf_high"), stringsAsFactors = FALSE)
  .latents_direct_profile_column(frame, effects$class)
}
