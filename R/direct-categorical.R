# Direct effects of covariates on categorical indicators.
#
# A direct effect on a categorical indicator u with categories 1..C moves the
# baseline-category logits of u with a covariate z, by the same amount in
# every class (differential item functioning; Bandeen-Roche et al. 1997):
#
#   log P(u = c | class k, z) / P(u = 1 | class k, z) = a_kc + b_c' z,
#
# c = 2..C, with the first category the reference (a_k1 = b_1 = 0). A binary
# indicator has one effect per covariate, on the log odds of its second
# category: the slope of `glm(u ~ z, family = binomial)` and of Mplus's
# `u ON z`. A nominal indicator has one per covariate and non-reference
# category, as `nnet::multinom()` reports them. The class parameters a_kc are
# reported as the response probabilities at z = 0 (the `responses` table),
# just as the means of a continuous indicator with a direct effect are its
# means at z = 0; Mplus's threshold of a binary indicator is tau_k = -a_k2,
# the `threshold` column of that table.
#
# The effects ride in the fit's `extra` carrier as `item_direct`, so
# every evaluation of the likelihood sees the covariates: the categorical
# block adds `.latents_categorical_direct_log_density()` to the plain one.
# The M-step of such an indicator is a weighted multinomial logistic
# regression across the classes, with class-specific intercepts and common
# slopes. It has no closed form; it is solved with the Newton iteration the
# membership logits use (`.multilpa_weighted_logits()`), which never lowers the
# expected complete-data log likelihood, so EM keeps its ascent property. The
# intercepts and slopes are solved together, so EM does not crawl along their
# correlation, and no centring of the covariates is needed for fitting.
#
# Bandeen-Roche, K., Miglioretti, D. L., Zeger, S. L., & Rathouz, P. J. (1997).
# Latent variable regression for multiple discrete outcomes. Journal of the
# American Statistical Association, 92, 1375-1386.

#' Validate categorical direct effects and prepare their carrier
#'
#' @param data The fitting data.
#' @param effects Rows of `.latents_parse_direct_effects()` whose indicator is
#'   categorical.
#' @param vars The fit's indicators.
#' @param codes The categorical code matrix, one column per categorical
#'   indicator, named.
#' @param levels The categories of each categorical indicator, named.
#' @param contributing Logical per row: `FALSE` for a row of sampling weight
#'   zero.
#' @return A list with `covariates` (rows by covariates), `effects` (one row
#'   per effect and non-reference category: `indicator`, `covariate`,
#'   `category`, `code_column`, `category_index`, `covariate_column`) and
#'   `scales` (the standard deviation of each effect's covariate on the rows
#'   that observe its indicator).
#' @noRd
.latents_prepare_categorical_direct <- function(data, effects, vars, codes, levels,
                                               contributing = NULL) {
  stopifnot("`codes` must be a named matrix" = is.matrix(codes) && !is.null(colnames(codes)),
            "`levels` must be a named list" = is.list(levels))
  covariates <- unique(effects$covariate)
  values <- .latents_check_direct_covariates(data, covariates, vars)
  contributing <- contributing %||% rep(TRUE, nrow(data))
  code_column <- match(effects$indicator, colnames(codes))
  # An effect is identified by the rows that observe its indicator; a
  # covariate with one value there cannot be told from the class intercepts.
  observed <- !is.na(codes[, code_column, drop = FALSE]) & contributing
  constant <- vapply(seq_len(nrow(effects)), function(row) {
    length(unique(values[observed[, row], effects$covariate[[row]]])) < 2L
  }, logical(1))
  if (any(constant)) {
    stop(errorCondition(sprintf(paste(
      "The direct effect%s %s cannot be told apart from the class response",
      "probabilities: the covariate takes one value only in the rows that",
      "observe the indicator (with a positive weight)."),
      if (sum(constant) > 1L) "s" else "",
      paste(sprintf("\"%s ~ %s\"", effects$indicator[constant],
                    effects$covariate[constant]), collapse = ", ")),
      class = "latents_bad_data", call = NULL))
  }
  # One coefficient per term and non-reference category.
  categories <- lapply(effects$indicator, function(indicator) levels[[indicator]][-1L])
  repeats <- lengths(categories)
  expanded <- data.frame(
    indicator = rep(effects$indicator, repeats),
    covariate = rep(effects$covariate, repeats),
    category = as.character(unlist(categories, use.names = FALSE)),
    code_column = rep(code_column, repeats),
    category_index = unlist(lapply(repeats, function(n) seq_len(n) + 1L),
                            use.names = FALSE),
    covariate_column = rep(match(effects$covariate, covariates), repeats),
    stringsAsFactors = FALSE)
  scales <- vapply(seq_len(nrow(expanded)), function(row) {
    rows <- !is.na(codes[, expanded$code_column[[row]]]) & contributing
    stats::sd(values[rows, expanded$covariate_column[[row]]])
  }, numeric(1))
  list(covariates = values, effects = expanded, scales = scales)
}

#' Check the covariates of direct effects against the data
#'
#' The checks every direct effect shares, continuous or categorical: a
#' covariate is not an indicator, is a column of `data`, is numeric and
#' observed in every row, and takes more than one value.
#'
#' @param data The fitting data.
#' @param covariates Covariate names.
#' @param vars The fit's indicators.
#' @return The rows-by-covariates numeric matrix.
#' @noRd
.latents_check_direct_covariates <- function(data, covariates, vars) {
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
      "from the class parameters."), paste(sprintf("`%s`", constant), collapse = ", ")),
      class = "latents_bad_data", call = NULL))
  }
  values
}

#' Put prepared categorical direct effects into the extra carrier
#' @param extra The carrier, or `NULL`.
#' @param direct From `.latents_prepare_categorical_direct()`.
#' @return The carrier with `item_direct`.
#' @noRd
.latents_add_categorical_direct <- function(extra, direct) {
  extra <- extra %||% list(ordinal = NULL, ordinal_levels = list(),
                           ordinal_categories = integer(), count = NULL,
                           count_model = "poisson", count_dispersion = "varying")
  extra$item_direct <- direct
  extra
}

#' The shift a categorical indicator's logits take from its direct effects
#'
#' @param direct The `item_direct` entry of the carrier.
#' @param values The effects, one per row of `direct$effects`.
#' @param column The indicator's column of the code matrix.
#' @param n_categories Its number of categories.
#' @return A rows-by-categories matrix: row i, category c holds `b_c' z_i`,
#'   zero in the first (reference) category.
#' @noRd
.latents_categorical_direct_shift <- function(direct, values, column, n_categories) {
  rows <- which(direct$effects$code_column == column)
  slopes <- direct$covariates[, direct$effects$covariate_column[rows], drop = FALSE]
  contributions <- sweep(slopes, 2L, values[rows], "*")
  membership <- outer(direct$effects$category_index[rows], seq_len(n_categories), "==") * 1
  contributions %*% membership
}

#' Row-specific log category probabilities of one indicator in one class
#'
#' @param probabilities The class's category probabilities at a covariate of
#'   zero.
#' @param shift From `.latents_categorical_direct_shift()`.
#' @return A rows-by-categories matrix of log probabilities.
#' @noRd
.latents_categorical_direct_log_probabilities <- function(probabilities, shift) {
  logits <- sweep(shift, 2L, log(probabilities), "+")
  sweep(logits, 1L, .multilpa_log_sum_exp(logits), "-")
}

#' The indicators that carry categorical direct effects
#' @param extra The carrier, or `NULL`.
#' @return Their columns of the code matrix, in order; empty without any.
#' @noRd
.latents_categorical_direct_columns <- function(extra) {
  effects <- extra$item_direct$effects
  if (is.null(effects)) return(integer())
  unique(effects$code_column)
}

#' Correction of the categorical log density for direct effects
#'
#' The plain categorical block measures each observed category with the
#' class's probability at a covariate of zero; this adds, row by row, the log
#' of the row's own probability minus that. Missing cells add nothing.
#'
#' @param codes The categorical code matrix.
#' @param parameters A parameter list with `response_probabilities` and
#'   `categorical_effects`.
#' @param extra The carrier.
#' @return A rows-by-classes matrix, zero without categorical direct effects.
#' @noRd
.latents_categorical_direct_log_density <- function(codes, parameters, extra) {
  direct <- extra$item_direct
  n_profiles <- nrow(parameters$response_probabilities[[1L]])
  total <- matrix(0, nrow(codes), n_profiles)
  columns <- .latents_categorical_direct_columns(extra)
  corrections <- lapply(columns, function(column) {
    probabilities <- parameters$response_probabilities[[column]]
    code <- codes[, column]
    observed <- which(!is.na(code))
    shift <- .latents_categorical_direct_shift(direct, parameters$categorical_effects,
                                               column, ncol(probabilities))
    correction <- matrix(0, nrow(codes), n_profiles)
    correction[observed, ] <- vapply(seq_len(n_profiles), function(profile) {
      own <- .latents_categorical_direct_log_probabilities(
        probabilities[profile, ], shift[observed, , drop = FALSE])
      own[cbind(seq_along(observed), code[observed])] -
        log(probabilities[profile, code[observed]])
    }, numeric(length(observed)))
    correction
  })
  Reduce(`+`, corrections, total)
}

#' Row-specific category probabilities of one indicator, every class
#'
#' @param direct The carrier's `item_direct` entry; its covariates give the
#'   rows.
#' @param probabilities Classes-by-categories probabilities at a covariate of
#'   zero.
#' @param values The effects.
#' @param column The indicator's code column.
#' @return A list with one rows-by-categories probability matrix per class.
#' @noRd
.latents_categorical_direct_row_probabilities <- function(direct, probabilities, values,
                                                          column) {
  shift <- .latents_categorical_direct_shift(direct, values, column, ncol(probabilities))
  lapply(seq_len(nrow(probabilities)), function(profile) {
    exp(.latents_categorical_direct_log_probabilities(probabilities[profile, ], shift))
  })
}

#' M-step of the indicators with categorical direct effects
#'
#' For one indicator, the expected complete-data log likelihood
#' `sum_i sum_k r_ik log P(u_i | k, z_i)` is a weighted baseline-category logit
#' over the rows stacked once per class, with design `[e_k, z_i]` (a class
#' indicator and the covariates) and weights `r_ik`. It is concave and solved
#' by `.multilpa_weighted_logits()`, from the current point, whose Newton steps
#' never lower it. That routine measures logits against its last category, so
#' the reference category is moved there and back.
#'
#' @param codes The categorical code matrix.
#' @param posteriors Rows-by-classes posteriors (weighted under sampling
#'   weights).
#' @param extra The carrier.
#' @param previous The current parameters (the Newton start).
#' @return A list with `response_probabilities` (one matrix per indicator with
#'   effects, in `.latents_categorical_direct_columns()` order), `effects`
#'   and `solved` (whether every Newton solve reached its tolerance).
#' @noRd
.latents_categorical_direct_maximize <- function(codes, posteriors, extra, previous) {
  direct <- extra$item_direct
  effects <- direct$effects
  n_profiles <- ncol(posteriors)
  values <- previous$categorical_effects %||% numeric(nrow(effects))
  columns <- .latents_categorical_direct_columns(extra)
  solved <- lapply(columns, function(column) {
    rows <- which(effects$code_column == column)
    start <- previous$response_probabilities[[column]]
    n_categories <- ncol(start)
    used <- unique(effects$covariate_column[rows])
    code <- codes[, column]
    observed <- which(!is.na(code))
    membership <- outer(code[observed], seq_len(n_categories), "==") * 1
    # The reference (first) category goes last, where the solver keeps it.
    reordered <- c(seq_len(n_categories)[-1L], 1L)
    design <- do.call(rbind, lapply(seq_len(n_profiles), function(profile) {
      cbind(matrix(as.numeric(seq_len(n_profiles) == profile), length(observed),
                   n_profiles, byrow = TRUE),
            direct$covariates[observed, used, drop = FALSE])
    }))
    counts <- do.call(rbind, lapply(seq_len(n_profiles), function(profile) {
      membership[, reordered, drop = FALSE] * posteriors[observed, profile]
    }))
    intercepts <- log(start[, -1L, drop = FALSE]) - log(start[, 1L])
    slopes <- matrix(0, length(used), n_categories - 1L)
    slopes[cbind(match(effects$covariate_column[rows], used),
                 effects$category_index[rows] - 1L)] <- values[rows]
    fit <- .multilpa_weighted_logits(design, counts, rbind(intercepts, slopes))
    coefficients <- fit$coefficients
    logits <- cbind(0, coefficients[seq_len(n_profiles), , drop = FALSE])
    # The probabilities are kept at a covariate of zero; a zero far outside
    # the data puts them beyond what a double can hold.
    if (any(abs(logits) > 700)) {
      stop(errorCondition(paste(
        "A categorical indicator's probabilities at a covariate value of zero",
        "underflow, because zero lies far outside the covariate's values;",
        "centre the covariate of its direct effect."),
        class = "latents_bad_data", call = NULL))
    }
    probabilities <- exp(sweep(logits, 1L, .multilpa_log_sum_exp(logits), "-"))
    list(probabilities = probabilities,
         effects = coefficients[cbind(n_profiles + match(effects$covariate_column[rows], used),
                                      effects$category_index[rows] - 1L)],
         rows = rows, converged = fit$converged)
  })
  updated <- values
  updated[unlist(lapply(solved, `[[`, "rows"))] <- unlist(lapply(solved, `[[`, "effects"))
  list(response_probabilities = lapply(solved, `[[`, "probabilities"),
       effects = updated,
       solved = all(vapply(solved, `[[`, logical(1), "converged")))
}

#' Starting values of the categorical direct effects
#' @param extra The carrier.
#' @return Zeros, one per effect, or `NULL` without categorical effects; the
#'   first M-step fits them to the start's classes.
#' @noRd
.latents_categorical_direct_initialize <- function(extra) {
  effects <- extra$item_direct$effects
  if (is.null(effects)) NULL else numeric(nrow(effects))
}

#' Scores of the categorical direct effects
#'
#' By Fisher's identity, the score of the effect of covariate q on category c
#' is `sum_i z_iq sum_k r_ik (1[u_i = c] - P(c | k, z_i))` over the rows that
#' observe the indicator.
#'
#' @param codes The categorical code matrix.
#' @param extra The carrier.
#' @param posteriors Rows-by-classes posteriors (weighted under sampling
#'   weights).
#' @param parameters The point, with `response_probabilities` and
#'   `categorical_effects`.
#' @param group_index Group of each row, or `NULL` for the total.
#' @return Groups (or one row) by effects.
#' @noRd
.latents_categorical_direct_scores <- function(codes, extra, posteriors, parameters,
                                               group_index = NULL) {
  direct <- extra$item_direct
  effects <- direct$effects
  n_rows <- nrow(posteriors)
  residuals <- lapply(.latents_categorical_direct_columns(extra), function(column) {
    row_probabilities <- .latents_categorical_direct_row_probabilities(
      direct, parameters$response_probabilities[[column]],
      parameters$categorical_effects, column)
    code <- codes[, column]
    observed <- !is.na(code)
    n_categories <- ncol(parameters$response_probabilities[[column]])
    # Rows by categories: sum_k r_ik (1[u_i = c] - P(c | k, z_i)).
    indicator <- outer(ifelse(observed, code, 0L), seq_len(n_categories), "==") * 1
    Reduce(`+`, lapply(seq_along(row_probabilities), function(profile) {
      (indicator - row_probabilities[[profile]]) * posteriors[, profile] * observed
    }))
  })
  columns <- .latents_categorical_direct_columns(extra)
  contribution <- vapply(seq_len(nrow(effects)), function(row) {
    residual <- residuals[[match(effects$code_column[[row]], columns)]]
    residual[, effects$category_index[[row]]] *
      direct$covariates[, effects$covariate_column[[row]]]
  }, numeric(n_rows))
  contribution <- matrix(contribution, n_rows, nrow(effects))
  if (is.null(group_index)) {
    matrix(colSums(contribution), 1L, ncol(contribution))
  } else rowsum(contribution, group_index, reorder = FALSE)
}

#' Whether a fit's categorical direct effects are near separation
#'
#' Each effect is measured per standard deviation of its covariate, and each
#' class logit at the covariates' means, so the verdict depends neither on the
#' units of a covariate nor on where its zero lies. An effect beyond `limit`
#' (an odds ratio above `exp(20)` per standard deviation) is drifting to
#' infinity: the covariate separates the categories. A class logit beyond
#' `class_limit` (15, the bound Mplus holds logit thresholds at) is a class
#' whose response is all but certain, at a bound of the parameter space.
#' Either way the standard errors are meaningless.
#'
#' @param parameters A parameter list or fit with `response_probabilities`
#'   and `categorical_effects`.
#' @param extra The carrier.
#' @param limit,class_limit Largest unit-free effect and class logit treated as
#'   finite.
#' @return `TRUE` or `FALSE`; `FALSE` without categorical direct effects.
#' @noRd
.latents_categorical_direct_extreme <- function(parameters, extra, limit = 20,
                                                class_limit = 15) {
  direct <- extra$item_direct
  if (is.null(direct)) return(FALSE)
  values <- unname(parameters$categorical_effects)
  if (any(abs(values * direct$scales) > limit)) return(TRUE)
  centres <- colMeans(direct$covariates)
  centred <- list(covariates = matrix(centres, 1L), effects = direct$effects)
  any(vapply(.latents_categorical_direct_columns(extra), function(column) {
    probabilities <- unname(as.matrix(parameters$response_probabilities[[column]]))
    shift <- .latents_categorical_direct_shift(centred, values, column, ncol(probabilities))
    logits <- sweep(log(probabilities), 2L, as.vector(shift), "+")
    any(abs(logits[, -1L, drop = FALSE] - logits[, 1L]) > class_limit)
  }, logical(1)))
}

#' Cumulative-logit thresholds formed on the log scale
#'
#' `log P(y <= c) - log P(y > c)` from each side's own sum, so a threshold of
#' 40 is not lost to `1 - 1e-18` rounding to one, as it is in
#' `.multilpa_categorical_thresholds()`.
#' @param probabilities A classes-by-categories probability matrix.
#' @return A classes-by-(categories minus one) threshold matrix.
#' @noRd
.latents_categorical_direct_thresholds <- function(probabilities) {
  stopifnot("`probabilities` must be a numeric matrix" =
              is.matrix(probabilities) && is.numeric(probabilities))
  n_categories <- ncol(probabilities)
  thresholds <- vapply(seq_len(n_categories - 1L), function(category) {
    below <- rowSums(probabilities[, seq_len(category), drop = FALSE])
    above <- rowSums(probabilities[, -seq_len(category), drop = FALSE])
    log(below) - log(above)
  }, numeric(nrow(probabilities)))
  matrix(thresholds, nrow(probabilities), n_categories - 1L)
}

#' Warn when a fit's categorical direct effects are near separation
#' @param fit A fitted model, or its parameter list.
#' @param extra The carrier.
#' @return `NULL`, invisibly; a `latents_extreme_coefficients` warning when
#'   `.latents_categorical_direct_extreme()` is `TRUE`.
#' @noRd
.latents_warn_categorical_direct_extreme <- function(fit, extra) {
  if (.latents_categorical_direct_extreme(fit, extra)) {
    warning(warningCondition(paste(
      "A direct effect on a categorical indicator, or a class's logit on such an",
      "indicator, is extreme (separation, or a response that is certain in a",
      "class); its standard error is not available."),
      class = "latents_extreme_coefficients", call = NULL))
  }
  invisible(NULL)
}

#' Rebuild a fit's categorical direct-effect covariates from a data frame
#' @param direct The fit's `item_direct` entry.
#' @param data A data frame with the covariate columns.
#' @return The entry with the covariates read from `data`.
#' @noRd
.latents_categorical_direct_like <- function(direct, data) {
  direct$covariates <- .latents_direct_covariates(data, colnames(direct$covariates))
  direct
}

#' Correct the response scores of the indicators with direct effects
#'
#' The plain response score of class k and category c is
#' `sum_i r_ik (1[u_i = c] - p_kc)`; with direct effects the probability is the
#' row's own, so `sum_i r_ik (p_kc - P(c | k, z_i))` is added.
#'
#' @param codes The categorical code matrix.
#' @param posteriors Rows-by-classes posteriors.
#' @param blocks The response probabilities, one matrix per indicator.
#' @param extra The carrier.
#' @param values The `categorical_effects`.
#' @return A list, per categorical indicator, of the rows-by-coordinates
#'   correction (classes by the free categories, class-major, as
#'   `.multilpa_response_scores()` lays them out), `NULL` for an indicator
#'   without effects.
#' @noRd
.latents_categorical_direct_response_correction <- function(codes, posteriors, blocks,
                                                            extra, values) {
  direct <- extra$item_direct
  columns <- .latents_categorical_direct_columns(extra)
  lapply(seq_along(blocks), function(indicator) {
    if (!indicator %in% columns) return(NULL)
    block <- blocks[[indicator]]
    observed <- !is.na(codes[, indicator])
    row_probabilities <- .latents_categorical_direct_row_probabilities(
      direct, block, values, indicator)
    free <- seq_len(ncol(block) - 1L)
    do.call(cbind, lapply(seq_len(nrow(block)), function(profile) {
      difference <- -sweep(row_probabilities[[profile]][, free, drop = FALSE], 2L,
                           block[profile, free], "-")
      difference * posteriors[, profile] * observed
    }))
  })
}

#' The categorical direct effects as table rows
#'
#' @param x A fit with categorical direct effects.
#' @param errors The fit's inference table (`.multilpa_table_errors()`), or
#'   `NULL`.
#' @return One row per effect: `indicator`, `covariate`, `category`,
#'   `estimate` and the inference columns.
#' @noRd
.latents_categorical_direct_frame <- function(x, errors) {
  effects <- x$extra_data$item_direct$effects
  wanted <- if (is.null(errors)) NULL else
    errors[errors$parameter == "direct_effect", , drop = FALSE]
  key <- paste(effects$category, .latents_term(effects$indicator, effects$covariate),
               sep = "\r")
  matched <- if (is.null(wanted)) rep(NA_integer_, length(key)) else
    match(key, paste(wanted$outcome, wanted$term, sep = "\r"))
  column <- function(name) {
    if (is.null(wanted)) rep(NA_real_, length(key)) else wanted[[name]][matched]
  }
  data.frame(indicator = effects$indicator, covariate = effects$covariate,
             category = effects$category,
             estimate = unname(x$categorical_effects),
             standard_error = column("standard_error"), statistic = column("statistic"),
             p_value = column("p_value"), conf_low = column("conf_low"),
             conf_high = column("conf_high"), stringsAsFactors = FALSE)
}

#' The covariates of a fit's direct effects as data columns
#'
#' The covariates of the effects on continuous indicators, then those only
#' the effects on categorical indicators use.
#' @param extra The carrier, or `NULL`.
#' @return A data frame with one column per covariate, or `NULL` without
#'   direct effects.
#' @noRd
.latents_direct_covariate_frame <- function(extra) {
  continuous <- extra$direct$covariates
  categorical <- extra$item_direct$covariates
  frame <- if (is.null(continuous)) NULL else as.data.frame(continuous)
  if (is.null(categorical)) return(frame)
  added <- as.data.frame(categorical[, setdiff(colnames(categorical), names(frame)),
                                     drop = FALSE])
  if (is.null(frame)) added else cbind(frame, added)
}

#' Refuse the settings categorical direct effects are not fitted with
#' @param conflicts A named logical vector, `TRUE` where a setting is in use.
#' @return `NULL`, invisibly.
#' @noRd
.latents_check_categorical_direct_conflicts <- function(conflicts) {
  if (any(conflicts)) {
    stop(errorCondition(sprintf(
      "Direct effects on categorical indicators are not combined with %s.",
      paste(names(conflicts)[conflicts], collapse = ", ")),
      class = "latents_bad_argument", call = NULL))
  }
  invisible(NULL)
}

#' The `direct_effects` terms of the categorical effects
#' @param effects The carrier's effects table.
#' @return One `"indicator ~ covariate + ..."` term per indicator.
#' @noRd
.latents_categorical_direct_terms <- function(effects) {
  terms <- unique(effects[c("indicator", "covariate")])
  .latents_direct_terms(terms)
}
