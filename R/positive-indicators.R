# Skewed positive and proportion indicators.
#
# Both are conditionally independent of the other indicators given the
# profile and enter the E-step as one more n x K block of log densities, as
# the ordinal, count and censored indicators do (R/extra-indicators.R); they
# live in the same "extra" carrier.
#
#   positive    gamma, lognormal or Weibull (`positive_model`), each profile
#               with its own shape and scale. All three are scale families,
#               so one pair of blocks serves them:
#                 gamma      shape a,      scale s,            mean a s
#                 lognormal  shape sdlog,  scale exp(meanlog), mean s exp(a^2 / 2)
#                 weibull    shape k,      scale lambda,       mean s gamma(1 + 1 / a)
#   proportion  beta in the mean-precision parametrisation of Ferrari and
#               Cribari-Neto (2004): y ~ Beta(mu phi, (1 - mu) phi), the mean
#               estimated on the logit scale and the precision on the log scale.
#
# Parameter blocks, each profiles x indicators: `positive_shape`,
# `positive_scale`, `proportion_mean`, `proportion_precision`. Missing values
# are integrated out (they contribute nothing), as for the other indicators.
#
# Ferrari, S., & Cribari-Neto, F. (2004). Beta regression for modelling rates
# and proportions. Journal of Applied Statistics, 31, 799-815.

#' The positive families
#' @return A character vector; the first is the default.
#' @noRd
.latents_positive_models <- function() c("gamma", "lognormal", "weibull")

#' Validate the `positive` and `proportion` arguments
#'
#' @param vars The indicators of the fit.
#' @param positive,proportion Names of the positive and proportion indicators.
#' @param typed The indicators that already have another type (categorical,
#'   ordinal, count, censored).
#' @param unsupported Named logicals: options these indicators do not take
#'   yet; a `TRUE` one is refused.
#' @return `NULL`, invisibly. Raises `latents_bad_argument` for a bad name or
#'   an indicator with two types and `latents_unsupported_indicator` for an
#'   unsupported pairing.
#' @noRd
.latents_check_positive_arguments <- function(vars, positive, proportion,
                                              typed = character(),
                                              unsupported = list()) {
  .latents_require(
    "`positive` must be a character vector of indicator names" =
      is.character(positive) && !anyNA(positive),
    "`proportion` must be a character vector of indicator names" =
      is.character(proportion) && !anyNA(proportion))
  named <- c(positive, proportion)
  if (length(named) == 0L) return(invisible(NULL))
  if (!all(named %in% vars) || anyDuplicated(c(typed, named))) {
    stop(errorCondition(paste(
      "`positive` and `proportion` must name indicators in `vars`, and each",
      "indicator can have one type only."),
      class = "latents_bad_argument", call = NULL))
  }
  refused <- names(unsupported)[vapply(unsupported, isTRUE, logical(1))]
  if (length(refused) > 0L) {
    stop(errorCondition(sprintf(
      "Positive and proportion indicators are not supported with %s yet.",
      paste(refused, collapse = ", ")),
      class = "latents_unsupported_indicator", call = NULL))
  }
  invisible(NULL)
}

#' One block of positive or proportion indicators as a checked matrix
#'
#' @param data A data frame.
#' @param names Indicator names.
#' @param inside A function of the observed values: `TRUE` where a value is
#'   inside the family's support.
#' @param message A `sprintf()` format with one `%s` for the indicator name.
#' @return An n x J numeric matrix, or `NULL` without names. A value outside
#'   the support raises `latents_bad_data`.
#' @noRd
.latents_support_matrix <- function(data, names, inside, message) {
  if (length(names) == 0L) return(NULL)
  matrix(vapply(names, function(name) {
    value <- data[[name]]
    observed <- value[!is.na(value)]
    if (!is.numeric(value) || !is.null(dim(value)) || any(!is.finite(observed)) ||
        !all(inside(observed))) {
      stop(errorCondition(sprintf(message, name), class = "latents_bad_data",
                          call = NULL))
    }
    as.numeric(value)
  }, numeric(nrow(data))), nrow(data), length(names), dimnames = list(NULL, names))
}

#' The positive and proportion blocks of a data frame
#' @param data A data frame.
#' @param positive,proportion Indicator names.
#' @return A list with `positive` and `proportion`, each a matrix or `NULL`.
#' @noRd
.latents_positive_matrices <- function(data, positive, proportion) {
  list(
    positive = .latents_support_matrix(
      data, positive, function(value) value > 0,
      "Positive indicator `%s` must hold finite numbers greater than zero."),
    proportion = .latents_support_matrix(
      data, proportion, function(value) value > 0 & value < 1, paste(
        "Proportion indicator `%s` must hold numbers strictly between 0 and 1;",
        "a beta density has no mass at 0 or 1.")))
}

#' Add positive and proportion indicators to the prepared extra indicators
#'
#' @param extra Result of `.latents_prepare_extra()`, or `NULL`.
#' @param data The data frame of the fit.
#' @param positive,proportion Indicator names.
#' @param positive_model `"gamma"`, `"lognormal"` or `"weibull"`.
#' @param missing `"error"` or `"fiml"`.
#' @param contributing `NULL`, or one logical per row: `FALSE` for a row of
#'   sampling weight zero.
#' @return `extra` unchanged when neither is given; otherwise `extra` with
#'   `positive`, `positive_model` and `proportion`.
#' @noRd
.latents_add_positive <- function(extra, data, positive = character(),
                                  proportion = character(), positive_model = "gamma",
                                  missing = "error", contributing = NULL) {
  if (length(positive) == 0L && length(proportion) == 0L) return(extra)
  contributing <- contributing %||% rep(TRUE, nrow(data))
  blocks <- .latents_positive_matrices(data, positive, proportion)
  carried <- cbind(blocks$positive, blocks$proportion)[contributing, , drop = FALSE]
  .latents_refuse_missing_values(carried, missing)
  if (any(colSums(!is.na(carried)) == 0L)) {
    stop(errorCondition("Every indicator must have observed values.",
                        class = "latents_bad_data", call = NULL))
  }
  # A constant indicator has no shape: the likelihood is unbounded there.
  constant <- vapply(seq_len(ncol(carried)), function(j) {
    length(unique(carried[!is.na(carried[, j]), j])) < 2L
  }, logical(1))
  if (any(constant)) {
    stop(errorCondition(sprintf(
      "Indicator %s is constant; its shape is not identified.",
      paste(sprintf("`%s`", colnames(carried)[constant]), collapse = ", ")),
      class = "latents_bad_data", call = NULL))
  }
  extra <- extra %||% list(ordinal = NULL, ordinal_levels = list(),
                           ordinal_categories = integer(), count = NULL)
  extra$positive <- blocks$positive
  if (!is.null(blocks$positive)) extra$positive_model <- positive_model
  extra$proportion <- blocks$proportion
  extra
}

#' New rows' positive and proportion indicators, as a fit prepared its own
#' @param extra The fit's prepared indicators.
#' @param newdata A data frame with the fit's indicator columns.
#' @return A list with `positive`, `positive_model` and `proportion`, the
#'   absent ones dropped.
#' @noRd
.latents_positive_like <- function(extra, newdata) {
  blocks <- .latents_positive_matrices(newdata, colnames(extra$positive) %||% character(),
                                       colnames(extra$proportion) %||% character())
  blocks$positive_model <- extra$positive_model
  blocks[!vapply(blocks, is.null, logical(1))]
}

#' The rows of the positive and proportion blocks
#' @param extra Prepared indicators.
#' @param rows Row indices to keep.
#' @return `extra` with both blocks on those rows.
#' @noRd
.latents_positive_rows <- function(extra, rows) {
  if (!is.null(extra$positive)) extra$positive <- extra$positive[rows, , drop = FALSE]
  if (!is.null(extra$proportion)) {
    extra$proportion <- extra$proportion[rows, , drop = FALSE]
  }
  extra
}

#' Log density of a positive or proportion family, rows by profiles
#'
#' @param y Observed values (no `NA`).
#' @param model `"gamma"`, `"lognormal"`, `"weibull"` or `"beta"`.
#' @param first,second One value per profile: shape and scale, or for the
#'   beta family mean and precision.
#' @return A `length(y)` x profiles matrix of log densities.
#' @noRd
.latents_positive_density <- function(y, model, first, second) {
  log_y <- matrix(log(y), length(y), length(first))
  shape <- matrix(first, length(y), length(first), byrow = TRUE)
  scale <- matrix(second, length(y), length(first), byrow = TRUE)
  switch(model,
    gamma = (shape - 1) * log_y - y / scale - shape * log(scale) - lgamma(shape),
    lognormal = -log_y - log(shape) - 0.5 * log(2 * pi) -
      0.5 * ((log_y - log(scale)) / shape)^2,
    weibull = log(shape) - log(scale) + (shape - 1) * (log_y - log(scale)) -
      exp(shape * (log_y - log(scale))),
    beta = lgamma(scale) - lgamma(shape * scale) - lgamma((1 - shape) * scale) +
      (shape * scale - 1) * log_y + ((1 - shape) * scale - 1) * log1p(-y))
}

#' Scores of a positive or proportion family in its unconstrained coordinates
#'
#' The derivatives of `.latents_positive_density()` with respect to the log
#' shape and log scale, or for the beta family the logit mean and log
#' precision.
#'
#' @inheritParams .latents_positive_density
#' @return A list with `first` and `second`, each `length(y)` x profiles.
#' @noRd
.latents_positive_density_scores <- function(y, model, first, second) {
  log_y <- matrix(log(y), length(y), length(first))
  shape <- matrix(first, length(y), length(first), byrow = TRUE)
  scale <- matrix(second, length(y), length(first), byrow = TRUE)
  switch(model,
    gamma = list(first = shape * (log_y - log(scale) - digamma(shape)),
                 second = y / scale - shape),
    lognormal = {
      z <- (log_y - log(scale)) / shape
      list(first = z^2 - 1, second = z / shape)
    },
    weibull = {
      centred <- log_y - log(scale)
      power <- exp(shape * centred)
      list(first = 1 + shape * centred * (1 - power), second = shape * (power - 1))
    },
    beta = {
      log_other <- log1p(-y)
      a <- shape * scale
      b <- (1 - shape) * scale
      list(first = shape * (1 - shape) * scale *
             (log_y - log_other - digamma(a) + digamma(b)),
           second = scale * (digamma(scale) - shape * digamma(a) -
                               (1 - shape) * digamma(b) + shape * log_y +
                               (1 - shape) * log_other))
    })
}

#' The indicators of both blocks, one entry each
#' @param extra Prepared indicators.
#' @return A list of entries with `block` (`"positive"` or `"proportion"`),
#'   `column`, `name`, `model` and the names of its two parameter blocks.
#' @noRd
.latents_positive_entries <- function(extra) {
  entry <- function(block, model, blocks) {
    lapply(seq_len(ncol(extra[[block]]) %||% 0L), function(j) {
      list(block = block, column = j, name = colnames(extra[[block]])[[j]],
           model = model, first = blocks[[1L]], second = blocks[[2L]])
    })
  }
  c(entry("positive", extra$positive_model %||% "gamma",
          c("positive_shape", "positive_scale")),
    entry("proportion", "beta", c("proportion_mean", "proportion_precision")))
}

#' Row-by-profile log densities of the positive and proportion indicators
#' @param extra Prepared indicators.
#' @param parameters A parameter list carrying the four blocks.
#' @param n_rows,n_profiles Dimensions of each result.
#' @return A list of n x C matrices, one per indicator (empty without any).
#' @noRd
.latents_positive_log_density <- function(extra, parameters, n_rows, n_profiles) {
  lapply(.latents_positive_entries(extra), function(entry) {
    value <- extra[[entry$block]][, entry$column]
    observed <- !is.na(value)
    contribution <- matrix(0, n_rows, n_profiles)
    contribution[observed, ] <- .latents_positive_density(
      value[observed], entry$model, parameters[[entry$first]][, entry$column],
      parameters[[entry$second]][, entry$column])
    contribution
  })
}

#' Weighted maximum-likelihood shape of a gamma sample
#'
#' The shape solves `log(a) - digamma(a) = log(mean(y)) - mean(log(y))`; the
#' update is Minka's (2002) generalized Newton step, which keeps the shape
#' positive and converges in a handful of steps.
#' @param gap The right-hand side, positive for a non-constant sample.
#' @return The shape.
#' @references Minka, T. P. (2002). Estimating a gamma distribution.
#' @noRd
.latents_gamma_shape <- function(gap) {
  gap <- max(gap, 1e-12)
  shape <- (3 - gap + sqrt((gap - 3)^2 + 24 * gap)) / (12 * gap)
  iteration <- 0L
  # Newton steps refine one estimate in sequence; nothing to vectorize.
  while (iteration < 100L) {
    updated <- 1 / (1 / shape + (log(shape) - digamma(shape) - gap) /
                      (shape^2 * (1 / shape - trigamma(shape))))
    settled <- abs(updated - shape) <= 1e-13 * shape
    shape <- updated
    if (settled) break
    iteration <- iteration + 1L
  }
  shape
}

#' Weighted maximum-likelihood shape of a Weibull sample
#'
#' The profile score in the shape,
#' `sum(w y^k log y) / sum(w y^k) - 1 / k - mean(log y)`, increases in `k`
#' from minus infinity to a positive limit, so it has one root. Newton steps
#' on the log shape from the moment start, each kept inside the bracket the
#' sign of the score maintains.
#' @param log_y Log values.
#' @param weight Their weights.
#' @return The shape.
#' @noRd
.latents_weibull_shape <- function(log_y, weight) {
  total <- sum(weight)
  # Shifted so that exp(k * centred) never overflows; the score is invariant.
  centred <- log_y - max(log_y)
  mean_log <- sum(weight * centred) / total
  spread <- sqrt(sum(weight * (centred - mean_log)^2) / total)
  score <- function(shape) {
    power <- weight * exp(shape * centred)
    tilted <- sum(power * centred) / sum(power)
    list(value = tilted - 1 / shape - mean_log,
         slope = sum(power * (centred - tilted)^2) / sum(power) + 1 / shape^2)
  }
  shape <- (pi / sqrt(6)) / max(spread, 1e-8)
  lower <- 0
  upper <- Inf
  iteration <- 0L
  # Safeguarded Newton refines one estimate in sequence; nothing to vectorize.
  while (iteration < 200L) {
    at <- score(shape)
    if (at$value > 0) upper <- min(upper, shape) else lower <- max(lower, shape)
    updated <- shape - at$value / at$slope
    if (!is.finite(updated) || updated <= lower || updated >= upper) {
      updated <- if (is.finite(upper)) (lower + upper) / 2 else 2 * shape
    }
    settled <- abs(updated - shape) <= 1e-13 * shape
    shape <- updated
    if (settled) break
    iteration <- iteration + 1L
  }
  shape
}

#' Weighted maximum-likelihood mean and precision of a beta sample
#'
#' The log-likelihood is concave in the two shape parameters (the natural
#' parameters of the exponential family), so Newton-Raphson with the exact
#' Hessian and step halving climbs it monotonically.
#' @param mean_log,mean_log_other Weighted means of `log(y)` and `log(1 - y)`.
#' @param start The starting `c(mean, precision)`.
#' @return `c(mean, precision)`.
#' @noRd
.latents_beta_solve <- function(mean_log, mean_log_other, start) {
  objective <- function(point) {
    lgamma(sum(point)) - sum(lgamma(point)) +
      (point[[1L]] - 1) * mean_log + (point[[2L]] - 1) * mean_log_other
  }
  point <- c(start[[1L]], 1 - start[[1L]]) * start[[2L]]
  value <- objective(point)
  iteration <- 0L
  # Newton steps refine one estimate in sequence; nothing to vectorize.
  while (iteration < 200L) {
    gradient <- digamma(sum(point)) - digamma(point) + c(mean_log, mean_log_other)
    if (max(abs(gradient)) <= 1e-12) break
    information <- diag(trigamma(point)) - trigamma(sum(point))
    direction <- solve(information, gradient)
    step <- 1
    accepted <- FALSE
    while (step > 1e-12 && !accepted) {
      candidate <- point + step * direction
      candidate_value <- if (all(candidate > 0)) objective(candidate) else -Inf
      accepted <- is.finite(candidate_value) &&
        candidate_value >= value - 1e-14 * (1 + abs(value))
      if (!accepted) step <- step / 2
    }
    if (!accepted) break
    point <- candidate
    value <- candidate_value
    iteration <- iteration + 1L
  }
  c(point[[1L]] / sum(point), sum(point))
}

#' Weighted maximum likelihood of one profile's positive or proportion family
#'
#' @param y Observed values (no `NA`).
#' @param weight Their posterior weights.
#' @param model `"gamma"`, `"lognormal"`, `"weibull"` or `"beta"`.
#' @param previous The profile's current pair, kept when the profile carries
#'   no weight; `NULL` at a start.
#' @return The pair: shape and scale, or mean and precision.
#' @noRd
.latents_positive_solve <- function(y, weight, model, previous = NULL) {
  total <- sum(weight)
  if (!(total > 0)) {
    return(previous %||% if (identical(model, "beta")) c(0.5, 2) else c(1, mean(y)))
  }
  log_y <- log(y)
  mean_log <- sum(weight * log_y) / total
  switch(model,
    gamma = {
      mean_y <- sum(weight * y) / total
      shape <- .latents_gamma_shape(log(mean_y) - mean_log)
      c(shape, mean_y / shape)
    },
    lognormal = {
      spread <- sqrt(sum(weight * (log_y - mean_log)^2) / total)
      c(max(spread, 1e-8), exp(mean_log))
    },
    weibull = {
      shape <- .latents_weibull_shape(log_y, weight)
      shift <- max(log_y)
      c(shape, exp(shift + log(sum(weight * exp(shape * (log_y - shift))) / total) / shape))
    },
    beta = {
      mean_y <- sum(weight * y) / total
      variance <- sum(weight * (y - mean_y)^2) / total
      moment <- mean_y * (1 - mean_y) / max(variance, 1e-12) - 1
      .latents_beta_solve(mean_log, sum(weight * log1p(-y)) / total,
                          previous %||% c(mean_y, if (moment > 0) moment else 1))
    })
}

#' M-step of the positive and proportion indicators
#'
#' Each profile's pair is its posterior-weighted maximum-likelihood estimate:
#' closed form for the lognormal family, a one-dimensional Newton solve for
#' the gamma and Weibull shapes, a two-dimensional one for the beta family.
#'
#' @param extra Prepared indicators.
#' @param posteriors n x C posterior weights.
#' @param previous The current parameters, or a list without the blocks at a
#'   start.
#' @return A list with the blocks present among `positive_shape`,
#'   `positive_scale`, `proportion_mean` and `proportion_precision`.
#' @noRd
.latents_positive_maximize <- function(extra, posteriors, previous) {
  n_profiles <- ncol(posteriors)
  entries <- .latents_positive_entries(extra)
  solved <- lapply(entries, function(entry) {
    value <- extra[[entry$block]][, entry$column]
    observed <- !is.na(value)
    vapply(seq_len(n_profiles), function(profile) {
      current <- if (is.null(previous[[entry$first]])) NULL else
        c(previous[[entry$first]][profile, entry$column],
          previous[[entry$second]][profile, entry$column])
      .latents_positive_solve(value[observed], posteriors[observed, profile],
                              entry$model, current)
    }, numeric(2))
  })
  block_of <- function(block, row) {
    chosen <- vapply(entries, function(entry) identical(entry$block, block), logical(1))
    if (!any(chosen)) return(NULL)
    matrix(vapply(solved[chosen], function(pair) pair[row, ], numeric(n_profiles)),
           n_profiles, dimnames = list(NULL, colnames(extra[[block]])))
  }
  blocks <- list(positive_shape = block_of("positive", 1L),
                 positive_scale = block_of("positive", 2L),
                 proportion_mean = block_of("proportion", 1L),
                 proportion_precision = block_of("proportion", 2L))
  blocks[!vapply(blocks, is.null, logical(1))]
}

#' The names of the positive and proportion parameter blocks
#' @return A character vector.
#' @noRd
.latents_positive_blocks <- function() {
  c("positive_shape", "positive_scale", "proportion_mean", "proportion_precision")
}

#' Free parameters of the positive and proportion indicators
#' @noRd
.latents_positive_n_parameters <- function(extra, n_profiles) {
  2L * n_profiles * ((ncol(extra$positive) %||% 0L) + (ncol(extra$proportion) %||% 0L))
}

#' Columns of both blocks for the initial clustering
#' @return An n x J matrix (log values and logits), or `NULL`.
#' @noRd
.latents_positive_clustering <- function(extra) {
  cbind(if (!is.null(extra$positive)) log(extra$positive),
        if (!is.null(extra$proportion)) stats::qlogis(extra$proportion))
}

#' Name the positive and proportion blocks of a fit by profile
#' @noRd
.latents_label_positive <- function(parameters, profile_names) {
  present <- intersect(.latents_positive_blocks(), names(parameters))
  parameters[present] <- lapply(parameters[present], function(block) {
    rownames(block) <- profile_names
    block
  })
  parameters
}

#' Reorder the positive and proportion blocks of a fit by profile
#' @param x A fit.
#' @param order The new order of its profiles.
#' @param labels Their labels.
#' @return The fit.
#' @noRd
.latents_reorder_positive <- function(x, order, labels) {
  present <- intersect(.latents_positive_blocks(), names(x))
  x[present] <- lapply(x[present], function(block) {
    block <- block[order, , drop = FALSE]
    rownames(block) <- labels
    block
  })
  x
}

#' Can the E-step be evaluated at these positive and proportion blocks?
#' @noRd
.latents_positive_valid <- function(parameters) {
  values <- unlist(parameters[intersect(.latents_positive_blocks(), names(parameters))],
                   use.names = FALSE)
  all(is.finite(values) & values > 0) &&
    all(parameters$proportion_mean < 1)
}

#' Inference coordinates of the positive and proportion indicators
#'
#' Per indicator its C first parameters then its C second ones: shapes then
#' scales, both estimated on the log scale; means (logit scale) then
#' precisions (log scale).
#' @param parameters A parameter list or fit carrying the blocks.
#' @param extra Prepared indicators.
#' @param n_profiles Number of profiles.
#' @param scale `"natural"` or `"unconstrained"`.
#' @return A list of named numeric vectors, one per indicator, in the
#'   package's `kind[...]` label grammar.
#' @noRd
.latents_positive_coordinates <- function(parameters, extra, n_profiles, scale) {
  natural <- identical(scale, "natural")
  lapply(.latents_positive_entries(extra), function(entry) {
    indicator <- .latents_parameter_component(entry$name)
    first <- unname(parameters[[entry$first]][, entry$column])
    second <- unname(parameters[[entry$second]][, entry$column])
    beta <- identical(entry$model, "beta")
    label <- function(block, link) {
      sprintf("%s%s[%d,%s]", if (natural) "" else paste0(link, "_"), block,
              seq_len(n_profiles), indicator)
    }
    c(stats::setNames(if (natural) first else if (beta) stats::qlogis(first) else
                        log(first), label(entry$first, if (beta) "logit" else "log")),
      stats::setNames(if (natural) second else log(second), label(entry$second, "log")))
  })
}

#' Rebuild the positive and proportion blocks from unconstrained coordinates
#' @param take A function of `n` returning the next `n` coordinates.
#' @param extra Prepared indicators.
#' @param n_profiles Number of profiles.
#' @return The blocks present, unnamed matrices.
#' @noRd
.latents_positive_decode <- function(take, extra, n_profiles) {
  entries <- .latents_positive_entries(extra)
  pairs <- lapply(entries, function(entry) {
    first <- take(n_profiles)
    list(first = if (identical(entry$model, "beta")) stats::plogis(first) else exp(first),
         second = exp(take(n_profiles)))
  })
  block_of <- function(block, field) {
    chosen <- vapply(entries, function(entry) identical(entry$block, block), logical(1))
    if (!any(chosen)) return(NULL)
    matrix(vapply(pairs[chosen], `[[`, numeric(n_profiles), field), n_profiles)
  }
  blocks <- list(positive_shape = block_of("positive", "first"),
                 positive_scale = block_of("positive", "second"),
                 proportion_mean = block_of("proportion", "first"),
                 proportion_precision = block_of("proportion", "second"))
  blocks[!vapply(blocks, is.null, logical(1))]
}

#' Row scores of the positive and proportion coordinates
#'
#' By Fisher's identity each row's score is its posterior-weighted
#' complete-data score (`.latents_positive_density_scores()`). Missing values
#' contribute nothing.
#' @param extra Prepared indicators.
#' @param posteriors n x C posteriors.
#' @param parameters The blocks at which to evaluate.
#' @return A list of n x 2C matrices, one per indicator.
#' @noRd
.latents_positive_scores <- function(extra, posteriors, parameters) {
  n_rows <- nrow(posteriors)
  n_profiles <- ncol(posteriors)
  lapply(.latents_positive_entries(extra), function(entry) {
    value <- extra[[entry$block]][, entry$column]
    observed <- !is.na(value)
    pieces <- .latents_positive_density_scores(
      value[observed], entry$model, parameters[[entry$first]][, entry$column],
      parameters[[entry$second]][, entry$column])
    scores <- matrix(0, n_rows, 2L * n_profiles)
    scores[observed, ] <- cbind(posteriors[observed, , drop = FALSE] * pieces$first,
                                posteriors[observed, , drop = FALSE] * pieces$second)
    scores
  })
}

#' Tidy labels of the positive and proportion coordinates
#' @param extra Prepared indicators.
#' @param profiles Profile labels.
#' @param free `TRUE` names the parameters on the scale they are estimated on.
#' @return A list of data frames in `.latents_positive_coordinates()` order.
#' @noRd
.latents_positive_labels <- function(extra, profiles, free = FALSE) {
  lapply(.latents_positive_entries(extra), function(entry) {
    beta <- identical(entry$model, "beta")
    data.frame(level = "measurement", outcome = rep(profiles, times = 2L),
               term = entry$name,
               parameter = rep(c(
                 paste0(if (free) if (beta) "logit_" else "log_", entry$first),
                 paste0(if (free) "log_", entry$second)), each = length(profiles)),
               stringsAsFactors = FALSE)
  })
}

#' The mean a positive family's shape and scale imply
#' @param model `"gamma"`, `"lognormal"` or `"weibull"`.
#' @param shape,scale The parameters.
#' @return The means.
#' @noRd
.latents_positive_mean <- function(model, shape, scale) {
  switch(model, gamma = shape * scale, lognormal = scale * exp(shape^2 / 2),
         weibull = scale * gamma(1 + 1 / shape))
}

#' The positive indicators as a tidy table
#' @param x A fit carrying positive indicators.
#' @param data Optional fitting data.
#' @param standard_errors Whether to add the standard errors.
#' @return One row per profile and positive indicator: `profile`,
#'   `indicator`, `family`, `shape`, `scale` and the implied `mean`; with
#'   `standard_errors`, also `shape_standard_error` and
#'   `scale_standard_error`. For the lognormal family `shape` is the standard
#'   deviation of the logarithm and `scale` the exponential of its mean.
#' @noRd
.latents_positive_frame <- function(x, data = NULL, standard_errors = TRUE) {
  shape <- x$positive_shape
  model <- x$extra_data$positive_model
  frame <- data.frame(profile = rep(seq_len(nrow(shape)), times = ncol(shape)),
                      indicator = rep(colnames(shape), each = nrow(shape)),
                      family = model, shape = as.vector(shape),
                      scale = as.vector(x$positive_scale), stringsAsFactors = FALSE)
  frame$mean <- .latents_positive_mean(model, frame$shape, frame$scale)
  if (!isTRUE(standard_errors)) return(frame)
  errors <- .multilpa_table_errors(x, data, boundary = "fix")
  error_of <- function(parameter) {
    if (is.null(errors)) NA_real_ else
      .multilpa_match_error(errors, parameter, frame$profile, frame$indicator)
  }
  frame$shape_standard_error <- error_of("positive_shape")
  frame$scale_standard_error <- error_of("positive_scale")
  frame
}

#' The proportion indicators as a tidy table
#' @param x A fit carrying proportion indicators.
#' @param data Optional fitting data.
#' @param standard_errors Whether to add the standard errors.
#' @return One row per profile and proportion indicator: `profile`,
#'   `indicator`, `mean`, `precision`; with `standard_errors`, also
#'   `standard_error` (of the mean) and `precision_standard_error`.
#' @noRd
.latents_proportion_frame <- function(x, data = NULL, standard_errors = TRUE) {
  means <- x$proportion_mean
  frame <- data.frame(profile = rep(seq_len(nrow(means)), times = ncol(means)),
                      indicator = rep(colnames(means), each = nrow(means)),
                      mean = as.vector(means),
                      precision = as.vector(x$proportion_precision),
                      stringsAsFactors = FALSE)
  if (!isTRUE(standard_errors)) return(frame)
  errors <- .multilpa_table_errors(x, data, boundary = "fix")
  error_of <- function(parameter) {
    if (is.null(errors)) NA_real_ else
      .multilpa_match_error(errors, parameter, frame$profile, frame$indicator)
  }
  frame$standard_error <- error_of("proportion_mean")
  frame$precision_standard_error <- error_of("proportion_precision")
  frame
}

#' The `get_results()` tables a fit with positive or proportion indicators adds
#' @noRd
.latents_positive_catalogue <- function(x) {
  c(if (!is.null(x$extra_data$positive))
      list(positive = .multilpa_table(function(x, data = NULL)
        .latents_positive_frame(x, data = data), "data")),
    if (!is.null(x$extra_data$proportion))
      list(proportion = .multilpa_table(function(x, data = NULL)
        .latents_proportion_frame(x, data = data), "data")))
}

#' Draw positive and proportion indicators from a fit, given each row's profile
#' @param object A fit.
#' @param profile Profile of each row.
#' @return A named list of numeric columns.
#' @noRd
.latents_draw_positive <- function(object, profile) {
  entries <- .latents_positive_entries(object$extra_data)
  drawn <- lapply(entries, function(entry) {
    first <- object[[entry$first]][profile, entry$column]
    second <- object[[entry$second]][profile, entry$column]
    n <- length(profile)
    switch(entry$model,
      gamma = stats::rgamma(n, shape = first, scale = second),
      lognormal = stats::rlnorm(n, meanlog = log(second), sdlog = first),
      weibull = stats::rweibull(n, shape = first, scale = second),
      beta = stats::rbeta(n, first * second, (1 - first) * second))
  })
  stats::setNames(drawn, vapply(entries, `[[`, character(1), "name"))
}

#' The print pieces of the positive and proportion indicators
#' @param x A fit.
#' @return A character vector, empty without either.
#' @noRd
.latents_print_positive <- function(x) {
  extra <- x$extra_data
  c(if (!is.null(extra$positive)) sprintf(
      "positive %s (%s; get_results(x, \"positive\"))",
      paste(colnames(extra$positive), collapse = ", "), extra$positive_model),
    if (!is.null(extra$proportion)) sprintf(
      "proportion %s (beta; get_results(x, \"proportion\"))",
      paste(colnames(extra$proportion), collapse = ", ")))
}
