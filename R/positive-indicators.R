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
#               `positive_model = "truncated_normal"` is the zero-truncated
#               normal (Latent GOLD's `continuous truncated`): a normal with
#               location m and scale s observed only when positive, density
#               dnorm(y, m, s) / pnorm(m / s) for y > 0. It is a location-scale
#               family: its pair is the location (any real number, block
#               `positive_location`) and the scale s (block `positive_scale`).
#   proportion  beta in the mean-precision parametrisation of Ferrari and
#               Cribari-Neto (2004): y ~ Beta(mu phi, (1 - mu) phi), the mean
#               estimated on the logit scale and the precision on the log scale.
#               A profile that sits on one repeated value has no maximum (its
#               precision runs to infinity and the likelihood with it), so the
#               precision is held at a ceiling (`.latents_proportion_ceiling()`)
#               and a fit that reaches it is a boundary fit.
#
# Parameter blocks, each profiles x indicators: `positive_shape`,
# `positive_scale`, `positive_location` (truncated normal, in place of the
# shape), `proportion_mean`, `proportion_precision`. Missing values
# are integrated out (they contribute nothing), as for the other indicators.
#
# Ferrari, S., & Cribari-Neto, F. (2004). Beta regression for modelling rates
# and proportions. Journal of Applied Statistics, 31, 799-815.

#' The positive families
#' @return A character vector; the first is the default.
#' @noRd
.latents_positive_models <- function() {
  c("gamma", "lognormal", "weibull", "truncated_normal")
}

#' Inverse Mills ratio of the lower tail: `dnorm(a) / pnorm(a)`
#'
#' Formed in log space, so it stays finite far in the lower tail, where it
#' tends to `-a`.
#' @param a A numeric vector or matrix.
#' @return The ratio, of the shape of `a`.
#' @noRd
.latents_lower_mills <- function(a) {
  exp(stats::dnorm(a, log = TRUE) - stats::pnorm(a, log.p = TRUE))
}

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
    extra$proportion_ceiling <- .latents_proportion_ceiling(extra)
    extra$proportion <- extra$proportion[rows, , drop = FALSE]
  }
  extra
}

#' How much more concentrated than the sample a beta profile may be
#' @noRd
.latents_max_concentration <- 1e6

#' The largest precision of a beta sample's classes
#'
#' A class that holds one repeated value of a proportion (tied data: 83 of
#' the 166 anxiety scores of `betareg::StressAnxiety` are 0.01) has a
#' likelihood that rises without bound as its precision grows, as a normal
#' class on one point has as its variance shrinks; `min_variance` stops the
#' second, this ceiling the first. A beta variable with mean `m` and
#' precision `p` has variance `m (1 - m) / (1 + p)`. The ceiling is the
#' precision at which that variance, at the sample's mean, is
#' `1 / .latents_max_concentration` (1e-6) of the sample's variance:
#' `1 + p = 1e6 m (1 - m) / v`, the rule of the default `min_variance` of the
#' continuous indicators (`.latents_resolve_min_variance()`: a millionth of
#' the sample variance). A class a thousand times narrower than the sample
#' is a class on tied values, not a profile, so a fit that does not reach
#' the ceiling is the fit it was without it.
#' @param y Values in (0, 1); `NA` allowed.
#' @return One positive number.
#' @noRd
.latents_beta_precision_ceiling <- function(y) {
  y <- y[!is.na(y)]
  centre <- mean(y)
  spread <- mean((y - centre)^2)
  .latents_max_concentration * centre * (1 - centre) / spread - 1
}

#' The precision ceiling of each proportion indicator
#'
#' That of every row the indicators were prepared on: a subset of the rows
#' (`.latents_positive_rows()`) carries the ceiling of the whole data in
#' `proportion_ceiling`, as the censored floor is carried.
#' @param extra Prepared indicators.
#' @return One number per proportion indicator (none without any).
#' @noRd
.latents_proportion_ceiling <- function(extra) {
  if (is.null(extra$proportion)) return(numeric())
  if (!is.null(extra$proportion_ceiling)) return(extra$proportion_ceiling)
  vapply(seq_len(ncol(extra$proportion)), function(j) {
    .latents_beta_precision_ceiling(extra$proportion[, j])
  }, numeric(1))
}

#' Is a beta precision at its ceiling?
#'
#' A boundary of the fit, as a normal variance at `min_variance` is: the
#' profile sits on one value and its likelihood has no maximum.
#' @param parameters Carrying `proportion_precision` (C x J), or `NULL`.
#' @param extra Prepared indicators.
#' @return A single logical.
#' @noRd
.latents_proportion_at_ceiling <- function(parameters, extra) {
  precision <- parameters$proportion_precision
  if (is.null(extra$proportion) || is.null(precision)) return(FALSE)
  ceilings <- matrix(.latents_proportion_ceiling(extra), nrow(precision),
                     ncol(precision), byrow = TRUE)
  any(precision >= ceilings * (1 - 1e-6))
}

#' The `latents_boundary` message of a beta precision at its ceiling
#' @noRd
.latents_proportion_ceiling_message <- paste(
  "A profile's beta precision reached its ceiling: the profile sits on one",
  "repeated value of a proportion indicator, where the beta likelihood has no",
  "maximum (it rises without bound); this is a bound-active fit.")

#' Log density of a positive or proportion family, rows by profiles
#'
#' @param y Observed values (no `NA`).
#' @param model `"gamma"`, `"lognormal"`, `"weibull"`, `"truncated_normal"`
#'   or `"beta"`.
#' @param first,second One value per profile: shape and scale, for the
#'   truncated normal location and scale, or for the beta family mean and
#'   precision.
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
    # `shape` holds the location here: a normal observed only when positive.
    truncated_normal = stats::dnorm(matrix(y, length(y), length(first)), shape, scale,
                                    log = TRUE) -
      stats::pnorm(shape / scale, log.p = TRUE),
    beta = {
      out <- lgamma(scale) - lgamma(shape * scale) - lgamma((1 - shape) * scale) +
        (shape * scale - 1) * log_y + ((1 - shape) * scale - 1) * log1p(-y)
      # The three log gammas of a large precision cancel to a number of
      # ordinary size and lose its last digits (about 1e-16 times the
      # precision times its logarithm, per value); `stats::dbeta()` evaluates
      # the same density from the binomial deviance, without the
      # cancellation. Below this precision the two agree to rounding and the
      # density is the one it has always been.
      large <- scale > .latents_large_precision
      if (any(large)) {
        out[large] <- stats::dbeta(matrix(y, length(y), length(first))[large],
                                   (shape * scale)[large], ((1 - shape) * scale)[large],
                                   log = TRUE)
      }
      out
    })
}

#' The beta precision above which the log density is `stats::dbeta()`'s
#' @noRd
.latents_large_precision <- 1e5

#' Scores of a positive or proportion family in its unconstrained coordinates
#'
#' The derivatives of `.latents_positive_density()` with respect to the log
#' shape and log scale, for the truncated normal the location and log scale,
#' or for the beta family the logit mean and log precision.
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
    truncated_normal = {
      # log f = log dnorm(z) - log s - log pnorm(a), z = (y - m) / s, a = m / s.
      z <- (y - shape) / scale
      ratio <- shape / scale
      mills <- .latents_lower_mills(ratio)
      list(first = (z - mills) / scale, second = z^2 - 1 + mills * ratio)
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
  positive_model <- extra$positive_model %||% "gamma"
  c(entry("positive", positive_model,
          c(if (identical(positive_model, "truncated_normal")) "positive_location" else
            "positive_shape", "positive_scale")),
    entry("proportion", "beta", c("proportion_mean", "proportion_precision")))
}

#' The link of an entry's first parameter in the unconstrained coordinates
#'
#' The second parameter of every family is estimated on the log scale.
#' @param entry An entry of `.latents_positive_entries()`.
#' @return `"log"`, `"logit"` (beta mean) or `"identity"` (the location of a
#'   truncated normal).
#' @noRd
.latents_positive_first_link <- function(entry) {
  switch(entry$model, beta = "logit", truncated_normal = "identity", "log")
}

#' The parameter blocks of the entries, one matrix per block name
#' @param entries `.latents_positive_entries()`.
#' @param values One list per entry, with the numeric vectors `first` and
#'   `second` (a value per profile).
#' @param extra Prepared indicators, for the column names; `NULL` leaves the
#'   matrices unnamed.
#' @return A named list of profiles x indicators matrices: the blocks present.
#' @noRd
.latents_positive_assemble <- function(entries, values, extra = NULL) {
  first <- vapply(entries, `[[`, character(1), "first")
  second <- vapply(entries, `[[`, character(1), "second")
  block_of <- function(name) {
    field <- if (name %in% first) "first" else "second"
    chosen <- (if (identical(field, "first")) first else second) == name
    columns <- lapply(values[chosen], function(pair) unname(pair[[field]]))
    matrix(unlist(columns, use.names = FALSE), ncol = length(columns),
           dimnames = if (!is.null(extra)) {
             list(NULL, vapply(entries[chosen], `[[`, character(1), "name"))
           })
  }
  present <- intersect(.latents_positive_blocks(), c(first, second))
  stats::setNames(lapply(present, block_of), present)
}

#' Weighted maximum likelihood of a zero-truncated normal sample
#'
#' With `a = m / s` and `u = 1 / s` the log likelihood per unit of weight is
#' `log(u) - M2 u^2 / 2 + a M1 u - a^2 / 2 - log(pnorm(a))`, `M1` and `M2` the
#' weighted means of `y` and `y^2`. Given `a` it is maximized by the positive
#' root `u(a)` of `M2 u^2 - a M1 u - 1 = 0`, and the derivative of the profile
#' is `M1 u(a) - a - dnorm(a) / pnorm(a)`. The family is a regular exponential
#' family (its log likelihood is strictly concave in the natural parameters),
#' so the profile has at most one stationary point, which Brent's method
#' brackets and finds. A sample whose second moment is twice its squared mean
#' or more (a coefficient of variation of one or more) has none: the location
#' runs to minus infinity as the density tends to an exponential. The
#' location is therefore kept no lower than eight scales below zero, where
#' the density is that exponential to about two parts in a hundred.
#' @param mean_y,mean_square Weighted means of `y` and `y^2`.
#' @return `c(location, scale)`.
#' @noRd
.latents_truncated_normal_solve <- function(mean_y, mean_square) {
  inverse_scale <- function(ratio) {
    (ratio * mean_y + sqrt(ratio^2 * mean_y^2 + 4 * mean_square)) / (2 * mean_square)
  }
  slope <- function(ratio) {
    mean_y * inverse_scale(ratio) - ratio - .latents_lower_mills(ratio)
  }
  bound <- -8
  spread <- sqrt(max(mean_square - mean_y^2, 1e-12 * mean_y^2))
  ratio <- if (slope(bound) <= 0) bound else {
    # The slope is negative far to the right: a (M1^2 / M2 - 1) for large a.
    upper <- max(10, 2 * mean_y / spread)
    # Doubling until the root is bracketed; sequential by nature.
    while (slope(upper) > 0) upper <- 2 * upper
    stats::uniroot(slope, c(bound, upper), tol = 1e-13 * max(1, upper),
                   maxiter = 1000L)$root
  }
  scale <- 1 / inverse_scale(ratio)
  c(ratio * scale, scale)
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
#' Hessian and step halving climbs it monotonically. A sample of one repeated
#' value has no maximum: the precision (the sum of the shapes) grows at every
#' step. Newton stops once it passes `ceiling`, and the estimate is then the
#' maximum on `precision = ceiling` (`.latents_beta_mean_at()`), which is the
#' constrained maximum of a concave function whenever the derivative in the
#' precision there is not negative; were it negative (Newton overshot a
#' maximum below the ceiling) Newton goes on from that point without the stop.
#' @param mean_log,mean_log_other Weighted means of `log(y)` and `log(1 - y)`.
#' @param start The starting `c(mean, precision)`.
#' @param ceiling The largest precision; `Inf` for none.
#' @return `c(mean, precision)`.
#' @noRd
.latents_beta_solve <- function(mean_log, mean_log_other, start, ceiling = Inf) {
  objective <- function(point) {
    lgamma(sum(point)) - sum(lgamma(point)) +
      (point[[1L]] - 1) * mean_log + (point[[2L]] - 1) * mean_log_other
  }
  point <- c(start[[1L]], 1 - start[[1L]]) * start[[2L]]
  value <- objective(point)
  iteration <- 0L
  # Newton steps refine one estimate in sequence; nothing to vectorize.
  while (iteration < 200L && sum(point) <= ceiling) {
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
  if (sum(point) <= ceiling) return(c(point[[1L]] / sum(point), sum(point)))
  bounded <- c(.latents_beta_mean_at(mean_log, mean_log_other, ceiling), ceiling)
  shapes <- c(bounded[[1L]], 1 - bounded[[1L]]) * ceiling
  outward <- digamma(ceiling) - sum(shapes / ceiling * digamma(shapes)) +
    bounded[[1L]] * mean_log + (1 - bounded[[1L]]) * mean_log_other
  if (outward >= 0) return(bounded)
  inside <- .latents_beta_solve(mean_log, mean_log_other, bounded, ceiling = Inf)
  if (inside[[2L]] <= ceiling) inside else bounded
}

#' The maximum-likelihood mean of a beta sample at a given precision
#'
#' With the precision `p` held, the log likelihood per unit of weight is
#' concave in the mean `m`, and its derivative, `p (digamma((1 - m) p) -
#' digamma(m p) + mean_log - mean_log_other)`, falls from plus to minus
#' infinity over (0, 1): one root, which Brent's method finds.
#' @inheritParams .latents_beta_solve
#' @param precision The precision held.
#' @return The mean.
#' @noRd
.latents_beta_mean_at <- function(mean_log, mean_log_other, precision) {
  slope <- function(centre) {
    digamma((1 - centre) * precision) - digamma(centre * precision) +
      mean_log - mean_log_other
  }
  edge <- 1e-12
  if (slope(edge) <= 0) return(edge)
  if (slope(1 - edge) >= 0) return(1 - edge)
  stats::uniroot(slope, c(edge, 1 - edge), tol = 1e-15, maxiter = 1000L)$root
}

#' Weighted maximum likelihood of one profile's positive or proportion family
#'
#' @param y Observed values (no `NA`).
#' @param weight Their posterior weights.
#' @param model `"gamma"`, `"lognormal"`, `"weibull"`, `"truncated_normal"`
#'   or `"beta"`.
#' @param previous The profile's current pair, kept when the profile carries
#'   no weight; `NULL` at a start.
#' @param ceiling The largest precision of the beta family; `Inf` for none.
#' @return The pair: shape and scale, location and scale, or mean and
#'   precision.
#' @noRd
.latents_positive_solve <- function(y, weight, model, previous = NULL,
                                    ceiling = Inf) {
  total <- sum(weight)
  if (!(total > 0)) {
    return(previous %||% switch(model, beta = c(0.5, 2),
                                truncated_normal = c(mean(y), stats::sd(y)),
                                c(1, mean(y))))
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
    truncated_normal = {
      .latents_truncated_normal_solve(sum(weight * y) / total, sum(weight * y^2) / total)
    },
    beta = {
      mean_y <- sum(weight * y) / total
      variance <- sum(weight * (y - mean_y)^2) / total
      moment <- mean_y * (1 - mean_y) / max(variance, 1e-12) - 1
      .latents_beta_solve(mean_log, sum(weight * log1p(-y)) / total,
                          previous %||% c(mean_y, if (moment > 0) moment else 1),
                          ceiling)
    })
}

#' M-step of the positive and proportion indicators
#'
#' Each profile's pair is its posterior-weighted maximum-likelihood estimate:
#' closed form for the lognormal family, a one-dimensional Newton solve for
#' the gamma and Weibull shapes, a two-dimensional one for the beta and the
#' truncated normal families. A beta precision is held at or below its
#' ceiling (`.latents_proportion_ceiling()`).
#'
#' @param extra Prepared indicators.
#' @param posteriors n x C posterior weights.
#' @param previous The current parameters, or a list without the blocks at a
#'   start.
#' @return A list with the blocks present among `positive_shape`,
#'   `positive_scale`, `positive_location`, `proportion_mean` and
#'   `proportion_precision`.
#' @noRd
.latents_positive_maximize <- function(extra, posteriors, previous) {
  n_profiles <- ncol(posteriors)
  entries <- .latents_positive_entries(extra)
  ceilings <- .latents_proportion_ceiling(extra)
  solved <- lapply(entries, function(entry) {
    value <- extra[[entry$block]][, entry$column]
    observed <- !is.na(value)
    ceiling <- if (identical(entry$block, "proportion")) ceilings[[entry$column]] else Inf
    vapply(seq_len(n_profiles), function(profile) {
      current <- if (is.null(previous[[entry$first]])) NULL else
        c(previous[[entry$first]][profile, entry$column],
          previous[[entry$second]][profile, entry$column])
      .latents_positive_solve(value[observed], posteriors[observed, profile],
                              entry$model, current, ceiling)
    }, numeric(2))
  })
  .latents_positive_assemble(entries, lapply(solved, function(pair) {
    list(first = pair[1L, ], second = pair[2L, ])
  }), extra)
}

#' The names of the positive and proportion parameter blocks
#' @return A character vector.
#' @noRd
.latents_positive_blocks <- function() {
  c("positive_shape", "positive_scale", "positive_location", "proportion_mean",
    "proportion_precision")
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
  # The location of a truncated normal is any real number.
  values <- unlist(parameters[intersect(setdiff(.latents_positive_blocks(),
                                                "positive_location"),
                                        names(parameters))], use.names = FALSE)
  all(is.finite(values) & values > 0) &&
    all(parameters$proportion_mean < 1) &&
    all(is.finite(parameters$positive_location))
}

#' Inference coordinates of the positive and proportion indicators
#'
#' Per indicator its C first parameters then its C second ones: shapes then
#' scales, both estimated on the log scale; the locations of a truncated
#' normal (as they are) then its scales (log scale); means (logit scale) then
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
    link <- .latents_positive_first_link(entry)
    label <- function(block, link) {
      sprintf("%s%s[%d,%s]",
              if (natural || identical(link, "identity")) "" else paste0(link, "_"),
              block, seq_len(n_profiles), indicator)
    }
    c(stats::setNames(if (natural) first else
                        switch(link, logit = stats::qlogis(first), identity = first,
                               log(first)), label(entry$first, link)),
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
    list(first = switch(.latents_positive_first_link(entry),
                        logit = stats::plogis(first), identity = first, exp(first)),
         second = exp(take(n_profiles)))
  })
  .latents_positive_assemble(entries, pairs)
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
    link <- .latents_positive_first_link(entry)
    data.frame(level = "measurement", outcome = rep(profiles, times = 2L),
               term = entry$name,
               parameter = rep(c(
                 paste0(if (free && !identical(link, "identity")) paste0(link, "_"),
                        entry$first),
                 paste0(if (free) "log_", entry$second)), each = length(profiles)),
               stringsAsFactors = FALSE)
  })
}

#' The mean a positive family's shape and scale imply
#' @param model `"gamma"`, `"lognormal"`, `"weibull"` or `"truncated_normal"`.
#' @param shape,scale The parameters; for the truncated normal `shape` is the
#'   location, and the mean is that of the values observed (the positive ones).
#' @return The means.
#' @noRd
.latents_positive_mean <- function(model, shape, scale) {
  switch(model, gamma = shape * scale, lognormal = scale * exp(shape^2 / 2),
         weibull = scale * gamma(1 + 1 / shape),
         truncated_normal = shape + scale * .latents_lower_mills(shape / scale))
}

#' The positive indicators as a tidy table
#' @param x A fit carrying positive indicators.
#' @param data Optional fitting data.
#' @param standard_errors Whether to add the standard errors.
#' @return One row per profile and positive indicator: `profile`,
#'   `indicator`, `family`, `shape`, `scale` and the implied `mean`; with
#'   `standard_errors`, also `shape_standard_error` and
#'   `scale_standard_error`. For the lognormal family `shape` is the standard
#'   deviation of the logarithm and `scale` the exponential of its mean. For
#'   the truncated normal the columns are `location` and `scale` (the mean
#'   and standard deviation of the normal before truncation), `mean` (of the
#'   positive values, which is what is observed), `location_standard_error`
#'   and `scale_standard_error`.
#' @noRd
.latents_positive_frame <- function(x, data = NULL, standard_errors = TRUE) {
  model <- x$extra_data$positive_model
  first <- if (identical(model, "truncated_normal")) "location" else "shape"
  shape <- x[[paste0("positive_", first)]]
  frame <- data.frame(profile = rep(seq_len(nrow(shape)), times = ncol(shape)),
                      indicator = rep(colnames(shape), each = nrow(shape)),
                      family = model, shape = as.vector(shape),
                      scale = as.vector(x$positive_scale), stringsAsFactors = FALSE)
  frame$mean <- .latents_positive_mean(model, frame$shape, frame$scale)
  names(frame)[names(frame) == "shape"] <- first
  if (!isTRUE(standard_errors)) return(frame)
  errors <- .multilpa_table_errors(x, data, boundary = "fix")
  error_of <- function(parameter) {
    if (is.null(errors)) NA_real_ else
      .multilpa_match_error(errors, parameter, frame$profile, frame$indicator)
  }
  frame[[paste0(first, "_standard_error")]] <- error_of(paste0("positive_", first))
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
      # Inversion on the part of the normal above zero.
      truncated_normal = stats::qnorm(
        stats::runif(n, stats::pnorm(0, first, second), 1), first, second),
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
