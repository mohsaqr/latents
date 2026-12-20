# Ordinal and count indicators.
#
# Both are conditionally independent of the other indicators given the profile,
# like the categorical ones, and enter the E-step as one more n x K block of
# log densities. They are kept in one "extra" object so that every engine sees
# a single data argument and a single set of parameters:
#
#   ordinal   adjacent-category logit with category intercepts shared by every
#             profile and one location per profile (Latent GOLD's default
#             ordinal model): log P(k) / P(k - 1) = a_k - a_(k-1) + eta_c, so
#             log P(k | c) = a_k + eta_c (k - 1) - normaliser, with a_1 = 0
#             and the last profile's location fixed at 0. (K - 1) + (C - 1)
#             parameters per indicator, against C (K - 1) for an unrestricted
#             categorical indicator.
#   count     Poisson, one mean per profile; or (count_model =
#             "negative_binomial") NB2 with mean mu and variance mu + alpha mu^2,
#             the dispersion alpha per profile or shared (Latent GOLD's
#             `poisson overdispersed`).
#
# Missing values are integrated out (they contribute nothing), as for the
# other indicators under `missing = "fiml"`.

#' Prepare ordinal and count indicators
#'
#' The checks that ask whether an indicator carries information -- its
#' categories, how many are observed, whether a count is ever non-zero,
#' whether it is observed at all -- are made on the rows of positive sampling
#' weight only, as `.multilpa_prepare_indicators()` makes them for the other
#' indicators. A row of weight zero is absent from the fit, so dropping it and
#' keeping it give the same categories, the same parameters and the same
#' refusals (review 2026-10-27, CORE-2). The checks that protect the
#' arithmetic (whole, finite, non-negative values) still see every row.
#'
#' @param data The data frame of the fit.
#' @param ordinal,count Names of the ordinal and count indicators.
#' @param missing `"error"` or `"fiml"`. Under `"error"`, a missing ordinal or
#'   count value is refused on a contributing row only, as a missing
#'   categorical value is.
#' @param contributing `NULL`, or one logical per row of `data`: `FALSE` for a
#'   row of sampling weight zero (see `.multilpa_contributing_rows()`). The
#'   categories of a numeric ordinal indicator are the values seen on
#'   contributing rows; a value seen only on rows of weight zero has no fitted
#'   probability and is coded `NA` there, as an excluded-only categorical value
#'   is. The categories of a factor are its declared levels either way.
#' @return `NULL` when neither is given; otherwise a list with `ordinal` (an
#'   integer code matrix, codes 1..K), `ordinal_levels` (the category labels
#'   per indicator), `ordinal_categories` (K per indicator) and `count` (a
#'   numeric matrix of non-negative integers); with censored indicators also
#'   `censored`, `censored_bounds` and `censoring`
#'   (`.latents_prepare_censored()`).
#' @param censored Names of the censored indicators.
#' @param censoring Their censoring sides, as `.latents_resolve_censoring()`
#'   returns them.
#' @noRd
.latents_prepare_extra <- function(data, ordinal = character(),
                                   count = character(), missing = "error",
                                   contributing = NULL, censored = character(),
                                   censoring = NULL) {
  if (length(ordinal) == 0L && length(count) == 0L && length(censored) == 0L) {
    return(NULL)
  }
  contributing <- contributing %||% rep(TRUE, nrow(data))
  stopifnot("`contributing` must hold one logical per row" =
              is.logical(contributing) && !anyNA(contributing) &&
              length(contributing) == nrow(data))
  excluded <- !all(contributing)
  # The native values whose labels are the categories of a numeric indicator:
  # those of the rows that enter the likelihood.
  native_values <- function(value) sort(unique(value[contributing & !is.na(value)]))
  ordinal_levels <- stats::setNames(lapply(ordinal, function(name) {
    value <- data[[name]]
    observed <- value[!is.na(value)]
    if (!is.null(dim(value)) || !(is.factor(value) || is.numeric(value)) ||
        (is.numeric(value) && (any(!is.finite(observed)) ||
                               any(observed != round(observed))))) {
      stop(errorCondition(sprintf(paste(
        "Ordinal indicator `%s` must be an (ordered) factor or whole numbers;",
        "its categories are ordered by factor level or by value."), name),
        class = "latents_bad_data", call = NULL))
    }
    if (is.factor(value)) levels(value) else .latents_ordinal_labels(native_values(value))
  }), ordinal)
  ordinal_codes <- if (length(ordinal) == 0L) NULL else
    matrix(vapply(ordinal, function(name) {
      value <- data[[name]]
      as.integer(if (is.numeric(value)) match(value, native_values(value)) else
        match(as.character(value), ordinal_levels[[name]]))
    }, integer(nrow(data))), nrow(data), length(ordinal),
    dimnames = list(NULL, ordinal))
  carried_codes <- if (is.null(ordinal_codes)) NULL else
    ordinal_codes[contributing, , drop = FALSE]
  categories <- lengths(ordinal_levels)
  # A factor can carry levels nobody chose, so identification is checked on
  # the categories actually observed, not on the levels.
  observed_categories <- vapply(ordinal, function(name) {
    length(unique(carried_codes[!is.na(carried_codes[, name]), name]))
  }, integer(1))
  if (any(observed_categories < 2L)) {
    stop(errorCondition(sprintf(
      "Ordinal indicator %s has fewer than two observed categories%s.",
      paste(sprintf("`%s`", ordinal[observed_categories < 2L]), collapse = ", "),
      if (excluded) " in the rows of positive weight" else ""),
      class = "latents_bad_data", call = NULL))
  }
  # A declared category nobody chose has no data for its intercept, which
  # then diverges and leaves the whole fit without standard errors. It is a
  # warning, not a refusal: bootstrap refits keep the fit's categories on
  # purpose (a resample or a parametric draw can miss a rare one), and the
  # refit must still be the same model.
  unused <- ordinal[observed_categories < categories]
  if (length(unused) > 0L) {
    warning(warningCondition(sprintf(paste(
      "Ordinal indicator %s declares categories that are never observed (%s);",
      "their intercepts diverge and Wald inference will be refused. Drop them",
      "first, for example with droplevels()."),
      paste(sprintf("`%s`", unused), collapse = ", "),
      paste(vapply(unused, function(name) {
        seen <- unique(carried_codes[!is.na(carried_codes[, name]), name])
        paste(sprintf("`%s`", ordinal_levels[[name]][-seen]), collapse = ", ")
      }, character(1)), collapse = "; ")),
      class = "latents_unused_category", call = NULL))
  }
  counts <- if (length(count) == 0L) NULL else
    matrix(vapply(count, function(name) {
      value <- data[[name]]
      observed <- value[!is.na(value)]
      if (!is.numeric(value) || !is.null(dim(value)) ||
          any(!is.finite(observed)) || any(observed < 0) ||
          any(observed != round(observed))) {
        stop(errorCondition(sprintf(
          "Count indicator `%s` must hold non-negative whole numbers.", name),
          class = "latents_bad_data", call = NULL))
      }
      carried <- value[contributing & !is.na(value)]
      if (length(carried) > 0L && all(carried == 0)) {
        stop(errorCondition(sprintf(paste(
          "Count indicator `%s` is zero throughout%s; a Poisson mean is not",
          "identified."), name, if (excluded) " the rows of positive weight" else ""),
          class = "latents_bad_data", call = NULL))
      }
      as.numeric(value)
    }, numeric(nrow(data))), nrow(data), length(count),
    dimnames = list(NULL, count))
  # An excluded-only ordinal value is NA by construction, not a missing
  # response, so the missing-value contract judges the rows that carry weight,
  # as it does for categorical codes; counts follow the same rule, so a row of
  # weight zero is absent for every indicator type alike.
  if (!is.null(ordinal_codes)) .latents_refuse_missing_values(carried_codes, missing)
  if (!is.null(counts)) {
    .latents_refuse_missing_values(counts[contributing, , drop = FALSE], missing)
  }
  censored_block <- .latents_prepare_censored(
    data, censored, censoring %||% .latents_resolve_censoring(censored, "below"),
    contributing)
  if (!is.null(censored_block)) {
    .latents_refuse_missing_values(
      censored_block$censored[contributing, , drop = FALSE], missing)
  }
  observed <- c(if (is.null(ordinal_codes)) NULL else colSums(!is.na(carried_codes)),
                if (is.null(counts)) NULL else
                  colSums(!is.na(counts[contributing, , drop = FALSE])),
                if (is.null(censored_block)) NULL else
                  colSums(!is.na(censored_block$censored[contributing, , drop = FALSE])))
  if (any(observed == 0L)) {
    stop(errorCondition(if (excluded)
      "Every indicator needs an observed row with positive sampling weight." else
      "Every indicator must have observed values.",
      class = "latents_bad_data", call = NULL))
  }
  result <- c(list(ordinal = ordinal_codes, ordinal_levels = ordinal_levels,
                   ordinal_categories = as.integer(categories), count = counts),
              censored_block)
  # The indicators the warning above names; inference refuses them
  # (`.latents_refuse_unobserved_categories()`), whatever the ordinal model.
  if (length(unused) > 0L) result$ordinal_unobserved <- unused
  # Only ambiguous numeric displays need an additional native-value map.
  # Ordinary category labels and ordinary fitted-object shapes stay unchanged.
  native <- stats::setNames(lapply(ordinal, function(name) {
    value <- data[[name]]
    if (!is.numeric(value)) return(NULL)
    values <- native_values(value)
    if (anyDuplicated(as.character(values))) values else NULL
  }), ordinal)
  if (any(!vapply(native, is.null, logical(1)))) result$ordinal_values <- native
  result
}

#' Category labels of a numeric ordinal indicator's sorted native values
#'
#' The usual text of each value, or, when two values print alike (whole
#' numbers beyond 1e15), seventeen significant digits, which tell any two
#' doubles apart.
#' @param native Sorted distinct values.
#' @return A character vector, one distinct label per value.
#' @noRd
.latents_ordinal_labels <- function(native) {
  labels <- as.character(native)
  if (anyDuplicated(labels)) {
    labels <- format(native, digits = 17, scientific = FALSE, trim = TRUE)
  }
  labels
}

#' The names of a fit's ordinal and count indicators
#' @noRd
.latents_extra_names <- function(extra) {
  list(ordinal = colnames(extra$ordinal) %||% character(),
       count = colnames(extra$count) %||% character(),
       censored = colnames(extra$censored) %||% character())
}

#' Log category probabilities of one ordinal indicator, profiles x categories
#'
#' @param intercepts The K - 1 intercepts a_2..a_K (a_1 = 0), or under the
#'   cumulative model the K - 1 thresholds.
#' @param locations The C profile locations (the last is 0).
#' @param extra Prepared indicators, whose `ordinal_model` and
#'   `ordinal_link` choose the model; `NULL` is the adjacent-category one.
#' @return A C x K matrix of log probabilities.
#' @noRd
.latents_ordinal_log_probabilities <- function(intercepts, locations, extra = NULL) {
  if (.latents_cumulative(extra)) {
    return(.latents_cumulative_log_probabilities(intercepts, locations,
                                                 extra$ordinal_link %||% "logit"))
  }
  scores <- seq_along(c(0, intercepts)) - 1
  logits <- outer(locations, scores) + matrix(c(0, intercepts), length(locations),
                                              length(scores), byrow = TRUE)
  sweep(logits, 1L, .multilpa_log_sum_exp(logits), "-")
}

#' Row-by-profile log densities of the ordinal and count indicators
#'
#' @param extra Result of `.latents_prepare_extra()`, or `NULL`.
#' @param parameters A parameter list carrying `ordinal_intercepts` (a list of
#'   intercept vectors), `ordinal_locations` (C x J matrix), `count_means`
#'   (C x J matrix) and, for negative-binomial counts, `count_dispersion`
#'   (C x J matrix).
#' @param n_rows,n_profiles Dimensions of the result.
#' @param offset Whether to return centered indicator contributions and their
#'   per-row offsets instead of the uncentered density matrix.
#' @return An n x C matrix, or with `offset`, a list containing that centered
#'   matrix and the removed per-row offsets; zero when there is nothing to add.
#' @noRd
.latents_extra_log_density <- function(extra, parameters, n_rows, n_profiles,
                                       offset = FALSE) {
  total <- matrix(0, n_rows, n_profiles)
  if (is.null(extra)) {
    return(if (offset) list(log_density = total, offset = rep(0, n_rows)) else total)
  }
  # An indicator with direct effects has each row's own probabilities or
  # mean (R/direct-location.R).
  located <- function(family, j) length(.latents_location_rows(extra, family, j)) > 0L
  ordinal <- lapply(seq_len(ncol(extra$ordinal) %||% 0L), function(j) {
    if (located("ordinal", j)) {
      return(.latents_location_pieces(extra, parameters, "ordinal", j)$log_density)
    }
    log_probability <- .latents_ordinal_log_probabilities(
      parameters$ordinal_intercepts[[j]], parameters$ordinal_locations[, j], extra)
    code <- extra$ordinal[, j]
    contribution <- matrix(0, n_rows, n_profiles)
    observed <- !is.na(code)
    contribution[observed, ] <- t(log_probability[, code[observed], drop = FALSE])
    contribution
  })
  count <- lapply(seq_len(ncol(extra$count) %||% 0L), function(j) {
    if (located("count", j)) {
      contribution <- .latents_location_pieces(extra, parameters, "count", j)$log_density
      return(if (offset) list(log_density = contribution, offset = rep(0, n_rows)) else
        contribution)
    }
    if (.latents_count_family(extra)) {
      # Binomial and zero-truncated counts (R/count-families.R).
      contribution <- .latents_count_family_block(extra, parameters, j)
      return(if (offset) list(log_density = contribution, offset = rep(0, n_rows)) else
        contribution)
    }
    value <- extra$count[, j]
    observed <- !is.na(value)
    contribution <- matrix(0, n_rows, n_profiles)
    means <- parameters$count_means[, j]
    contribution[observed, ] <- if (.latents_negative_binomial(extra) ||
                                    .latents_zero_inflated(extra)) {
      .latents_count_log_density(value[observed], extra, means,
                                 parameters$count_dispersion[, j],
                                 parameters$count_inflation[, j])
    } else {
      vapply(means, function(mean) {
        stats::dpois(value[observed], lambda = mean, log = TRUE)
      }, numeric(sum(observed)))
    }
    if (!offset) return(contribution)
    row_offset <- rep(0, n_rows)
    if (any(observed) && !.latents_negative_binomial(extra) &&
        !.latents_zero_inflated(extra)) {
      # In Poisson log ratios the log-factorial cancels. Form the ratio
      # directly, rather than subtracting two log pmfs of size 1e17 whose
      # difference can still contain meaningful class evidence.
      reference <- max.col(contribution[observed, , drop = FALSE],
                            ties.method = "first")
      reference_mean <- means[reference]
      row_offset[observed] <- contribution[cbind(which(observed), reference)]
      difference <- sweep(matrix(means, sum(observed), n_profiles, byrow = TRUE),
                            1L, reference_mean, "-")
      relative <- difference / reference_mean
      log_ratio <- matrix(log(means), sum(observed), n_profiles, byrow = TRUE) -
        log(reference_mean)
      close <- abs(relative) <= .5
      log_ratio[close] <- log1p(relative[close])
      contribution[observed, ] <- value[observed] * log_ratio - difference
    }
    list(log_density = contribution, offset = row_offset)
  })
  censored <- lapply(seq_len(ncol(extra$censored) %||% 0L), function(j) {
    pieces <- .latents_censored_pieces(extra, parameters, j)
    contribution <- matrix(0, n_rows, n_profiles)
    contribution[pieces$observed, ] <- pieces$log_density
    contribution
  })
  positive <- .latents_positive_log_density(extra, parameters, n_rows, n_profiles)
  if (!offset) return(Reduce(`+`, c(ordinal, count, censored, positive), total))
  blocks <- c(lapply(c(ordinal, censored, positive), function(block) {
    list(log_density = block, offset = rep(0, n_rows))
  }), count)
  # Remove each indicator's common contribution before summing: a huge
  # Poisson log density must not round away another indicator's information.
  shifts <- lapply(blocks, function(block) .multilpa_row_max(block$log_density))
  offsets <- Map(function(block, shift) block$offset + shift, blocks, shifts)
  if (any(!is.finite(unlist(offsets)))) {
    stop(errorCondition("All component densities vanished, or a density overflowed.",
                        class = "latents_vanished_density", call = NULL))
  }
  centered <- Map(function(block, shift) sweep(block$log_density, 1L, shift, "-"),
                  blocks, shifts)
  list(log_density = Reduce(`+`, centered, total),
       offset = Reduce(`+`, offsets, rep(0, n_rows)))
}

#' Posterior-weighted category counts of one ordinal indicator, C x K
#' @noRd
.latents_ordinal_counts <- function(code, posteriors, n_categories) {
  observed <- !is.na(code)
  indicator <- vapply(seq_len(n_categories), function(k) {
    as.numeric(observed & code == k)
  }, numeric(length(code)))
  crossprod(posteriors, matrix(indicator, length(code), n_categories))
}

#' Maximize one ordinal indicator's expected log likelihood
#'
#' The objective `sum_ck N_ck log P(k | c)` is concave in the intercepts and
#' locations (a multinomial logit), so Newton-Raphson with the exact Hessian
#' and step halving climbs it monotonically. The free coordinates are the
#' K - 1 intercepts then the first C - 1 locations.
#'
#' @param counts C x K posterior-weighted category counts.
#' @param intercepts,locations The current point.
#' @param max_newton Most Newton steps.
#' @return A list with `intercepts` and `locations`.
#' @noRd
.latents_ordinal_maximize <- function(counts, intercepts, locations,
                                      max_newton = 100L) {
  n_profiles <- nrow(counts)
  n_categories <- ncol(counts)
  scores <- seq_len(n_categories) - 1
  # Features of category k in profile c: intercept dummies for k >= 2, then
  # the score k - 1 in the location column of c (none for the last profile).
  features <- lapply(seq_len(n_profiles), function(profile) {
    location <- matrix(0, n_categories, n_profiles - 1L)
    if (profile < n_profiles) location[, profile] <- scores
    cbind(diag(n_categories)[, -1L, drop = FALSE], location)
  })
  totals <- rowSums(counts)
  pack <- function(a, eta) c(a, eta[-n_profiles])
  unpack <- function(theta) {
    list(intercepts = theta[seq_len(n_categories - 1L)],
         locations = c(theta[n_categories - 1L + seq_len(n_profiles - 1L)], 0))
  }
  objective <- function(theta) {
    point <- unpack(theta)
    sum(counts * .latents_ordinal_log_probabilities(point$intercepts, point$locations))
  }
  derivatives <- function(theta) {
    point <- unpack(theta)
    probability <- exp(.latents_ordinal_log_probabilities(point$intercepts,
                                                          point$locations))
    pieces <- lapply(seq_len(n_profiles), function(profile) {
      feature <- features[[profile]]
      expected <- drop(crossprod(feature, probability[profile, ]))
      list(gradient = drop(crossprod(feature, counts[profile, ])) -
             totals[profile] * expected,
           information = totals[profile] *
             (crossprod(feature, feature * probability[profile, ]) -
                tcrossprod(expected)))
    })
    list(gradient = Reduce(`+`, lapply(pieces, `[[`, "gradient")),
         information = Reduce(`+`, lapply(pieces, `[[`, "information")))
  }
  theta <- pack(intercepts, locations)
  value <- objective(theta)
  iteration <- 0L
  # Newton steps refine one estimate in sequence; nothing to vectorize. A ridge
  # far below the data scale keeps an unobserved category solvable.
  while (iteration < max_newton) {
    step_parts <- derivatives(theta)
    if (max(abs(step_parts$gradient)) <= 1e-10 * (1 + sum(totals))) break
    information <- step_parts$information
    ridge <- 1e-10 * (1 + max(abs(diag(information))))
    factor <- chol(information + diag(ridge, nrow(information)))
    direction <- backsolve(factor, forwardsolve(t(factor), step_parts$gradient))
    step <- 1
    accepted <- FALSE
    while (step > 1e-10 && !accepted) {
      candidate <- theta + step * direction
      candidate_value <- objective(candidate)
      # Rounding alone can lower the objective by a hair at the maximum; such
      # a step is accepted rather than halved forty times.
      accepted <- is.finite(candidate_value) &&
        candidate_value >= value - 1e-12 * (1 + abs(value))
      if (!accepted) step <- step / 2
    }
    if (!accepted) break
    theta <- candidate
    value <- candidate_value
    iteration <- iteration + 1L
  }
  unpack(theta)
}

#' M-step of the ordinal and count indicators
#'
#' @param extra Prepared indicators.
#' @param posteriors n x C posterior weights (weighted, under sampling weights).
#' @param previous The current parameters, the Newton start for ordinal ones.
#' @return A list with `ordinal_intercepts`, `ordinal_locations`,
#'   `count_means` and `count_dispersion` (negative-binomial counts only), each
#'   `NULL` when absent.
#' @noRd
.latents_extra_maximize <- function(extra, posteriors, previous) {
  n_profiles <- ncol(posteriors)
  ordinal <- lapply(seq_len(ncol(extra$ordinal) %||% 0L), function(j) {
    counts <- .latents_ordinal_counts(extra$ordinal[, j], posteriors,
                                      extra$ordinal_categories[[j]])
    if (.latents_cumulative(extra)) {
      return(.latents_cumulative_maximize(counts, previous$ordinal_intercepts[[j]],
                                          previous$ordinal_locations[, j],
                                          extra$ordinal_link))
    }
    .latents_ordinal_maximize(counts, previous$ordinal_intercepts[[j]],
                              previous$ordinal_locations[, j])
  })
  count_means <- if (is.null(extra$count)) NULL else {
    observed <- !is.na(extra$count)
    values <- extra$count
    values[!observed] <- 0
    # A Poisson mean is the posterior-weighted mean count; a profile with no
    # observed count keeps a tiny positive mean rather than an undefined one.
    crossprod(posteriors, values) / pmax(crossprod(posteriors, observed * 1),
                                         .Machine$double.xmin)
  }
  if (!is.null(count_means)) {
    count_means <- pmax(count_means, 1e-10)
    dimnames(count_means) <- list(NULL, colnames(extra$count))
  }
  count_dispersion <- NULL
  count_inflation <- NULL
  family_solved <- TRUE
  if (.latents_count_family(extra)) {
    # Binomial and zero-truncated counts (R/count-families.R).
    solved <- .latents_count_family_maximize_all(extra, posteriors, previous, count_means)
    count_means <- solved$count_means
    count_dispersion <- solved$count_dispersion
    family_solved <- solved$solved
  } else if (.latents_zero_inflated(extra)) {
    # Zero-inflated: an inner EM over the structural zeros, from the current
    # point or, at the start, the Poisson means, a moment dispersion and the
    # excess share of zeros.
    negative_binomial <- .latents_negative_binomial(extra)
    solved <- lapply(seq_len(ncol(extra$count)), function(j) {
      value <- extra$count[, j]
      start_means <- previous$count_means[, j] %||% count_means[, j]
      start_dispersion <- if (negative_binomial) previous$count_dispersion[, j] %||%
        .latents_moment_dispersion(value, posteriors, count_means[, j])
      start_inflation <- previous$count_inflation[, j] %||%
        .latents_moment_inflation(value, posteriors, count_means[, j])
      .latents_zero_inflated_maximize(value, posteriors, extra, start_means,
                                      start_dispersion, start_inflation)
    })
    blocks_of <- function(field) {
      matrix(vapply(solved, `[[`, numeric(n_profiles), field), n_profiles,
             dimnames = list(NULL, colnames(extra$count)))
    }
    count_means <- blocks_of("means")
    count_inflation <- blocks_of("inflation")
    if (negative_binomial) count_dispersion <- blocks_of("dispersion")
  } else if (.latents_negative_binomial(extra)) {
    # Negative binomial: the mean and the dispersion are solved together, from
    # the current point (or, at the start, the Poisson means and a moment
    # dispersion).
    solved <- lapply(seq_len(ncol(extra$count)), function(j) {
      start_means <- previous$count_means[, j] %||% count_means[, j]
      start_dispersion <- previous$count_dispersion[, j] %||%
        .latents_moment_dispersion(extra$count[, j], posteriors, count_means[, j])
      .latents_negative_binomial_maximize(extra$count[, j], posteriors, start_means,
                                          start_dispersion,
                                          identical(extra$count_dispersion, "equal"))
    })
    count_means <- matrix(vapply(solved, `[[`, numeric(n_profiles), "means"),
                          n_profiles, dimnames = list(NULL, colnames(extra$count)))
    count_dispersion <- matrix(vapply(solved, `[[`, numeric(n_profiles), "dispersion"),
                               n_profiles, dimnames = list(NULL, colnames(extra$count)))
  }
  blocks <- c(list(ordinal_intercepts = if (length(ordinal) == 0L) NULL else
         stats::setNames(lapply(ordinal, `[[`, "intercepts"), colnames(extra$ordinal)),
       ordinal_locations = if (length(ordinal) == 0L) NULL else
         matrix(vapply(ordinal, `[[`, numeric(n_profiles), "locations"),
                n_profiles, length(ordinal),
                dimnames = list(NULL, colnames(extra$ordinal))),
       count_means = count_means, count_dispersion = count_dispersion,
       count_inflation = count_inflation),
    .latents_censored_maximize_all(extra, posteriors, previous),
    .latents_positive_maximize(extra, posteriors, previous))
  if (!family_solved) attr(blocks, "solved") <- FALSE
  # The indicators with direct effects are solved with them
  # (R/direct-location.R), from the closed form above at a start.
  if (is.null(extra$location_direct)) return(blocks)
  .latents_location_maximize(extra, posteriors, blocks, previous)
}

#' Starting values from a hard assignment of the rows
#' @param extra Prepared indicators.
#' @param assignments Profile of each row.
#' @param n_profiles Number of profiles.
#' @return The parameter blocks, as `.latents_extra_maximize()` returns them.
#' @noRd
.latents_extra_initialize <- function(extra, assignments, n_profiles) {
  # Soften the partition so no profile starts with an empty category or a
  # zero mean.
  posteriors <- 0.9 * outer(assignments, seq_len(n_profiles), "==") + 0.1 / n_profiles
  start <- list(
    ordinal_intercepts = lapply(extra$ordinal_categories, function(k) numeric(k - 1L)),
    ordinal_locations = matrix(0, n_profiles, length(extra$ordinal_categories)))
  blocks <- .latents_extra_maximize(extra, posteriors, start)
  # A start is a start: whether its Newton solve settled is EM's question.
  attr(blocks, "solved") <- NULL
  # Direct effects start at zero; the first M-step fits them to the start's
  # classes.
  if (!is.null(extra$direct)) blocks$direct_effects <- numeric(nrow(extra$direct$effects))
  blocks$categorical_effects <- .latents_categorical_direct_initialize(extra)
  blocks
}

#' Standardized columns for the initial clustering
#' @return An n x J matrix (ordinal codes and log counts, mean-imputed and
#'   standardized), or `NULL`.
#' @noRd
.latents_extra_clustering <- function(extra) {
  if (is.null(extra)) return(NULL)
  columns <- cbind(extra$ordinal, if (!is.null(extra$count)) log1p(extra$count),
                   extra$censored, .latents_positive_clustering(extra))
  if (is.null(columns) || ncol(columns) == 0L) return(NULL)
  matrix(vapply(seq_len(ncol(columns)), function(j) {
    value <- columns[, j]
    value[is.na(value)] <- mean(value, na.rm = TRUE)
    spread <- stats::sd(value)
    if (!is.finite(spread) || spread <= 0) spread <- 1
    (value - mean(value)) / spread
  }, numeric(nrow(columns))), nrow(columns))
}

#' Free parameters of the ordinal and count indicators
#' @noRd
.latents_extra_n_parameters <- function(extra, n_profiles) {
  if (is.null(extra)) return(0L)
  as.integer(sum(extra$ordinal_categories - 1L) +
               length(extra$ordinal_categories) * (n_profiles - 1L) +
               (ncol(extra$count) %||% 0L) * n_profiles +
               (ncol(extra$count) %||% 0L) * .latents_dispersion_rows(extra, n_profiles) +
               (ncol(extra$count) %||% 0L) * .latents_zero_inflated(extra) * n_profiles +
               (ncol(extra$censored) %||% 0L) *
                 (n_profiles + .latents_censored_variance_rows(extra, n_profiles)) +
               .latents_positive_n_parameters(extra, n_profiles) +
               NROW(extra$direct$effects) + NROW(extra$item_direct$effects) +
               NROW(extra$location_direct$effects))
}

#' Distinct observed rows of the ordinal and count indicators, for the
#' identification check
#' @noRd
.latents_extra_matrix <- function(extra) {
  if (is.null(extra)) return(NULL)
  cbind(extra$ordinal, extra$count, extra$censored, extra$positive, extra$proportion)
}

#' Validate the ordinal and count indicator names and their pairings
#'
#' @param vars,categorical,ordinal,count,censored The indicator arguments of
#'   the fit.
#' @param unsupported Named logicals: options the new indicators do not take
#'   yet; a `TRUE` one is refused.
#' @return `NULL`, invisibly. A non-character or `NA` name raises
#'   `latents_bad_argument`.
#' @noRd
.latents_check_extra_arguments <- function(vars, categorical, ordinal, count,
                                           unsupported = list(),
                                           censored = character()) {
  # Classed, as every other argument contract of the fitting verbs: a bare
  # stopifnot() raised an unclassed error here (audit 2026-11-01).
  .latents_require(
    "`ordinal` must be a character vector of indicator names" =
      is.character(ordinal) && !anyNA(ordinal),
    "`count` must be a character vector of indicator names" =
      is.character(count) && !anyNA(count),
    "`censored` must be a character vector of indicator names" =
      is.character(censored) && !anyNA(censored))
  if (length(c(ordinal, count, censored)) == 0L) return(invisible(NULL))
  typed <- c(categorical, ordinal, count, censored)
  if (!all(c(ordinal, count, censored) %in% vars) || anyDuplicated(typed)) {
    stop(errorCondition(paste(
      "`ordinal`, `count` and `censored` must name indicators in `vars`, and each",
      "indicator can have one type only (categorical, ordinal, count or censored)."),
      class = "latents_bad_argument", call = NULL))
  }
  refused <- names(unsupported)[vapply(unsupported, isTRUE, logical(1))]
  if (length(refused) > 0L) {
    stop(errorCondition(sprintf(
      "Ordinal, count and censored indicators are not supported with %s yet.",
      paste(refused, collapse = ", ")),
      class = "latents_unsupported_indicator", call = NULL))
  }
  invisible(NULL)
}

#' Name the ordinal and count parameter blocks of a fit
#' @noRd
.latents_label_extra <- function(parameters, extra, profile_names) {
  if (is.null(extra)) return(parameters)
  if (!is.null(parameters$ordinal_intercepts)) {
    parameters$ordinal_intercepts <- stats::setNames(
      lapply(seq_along(parameters$ordinal_intercepts), function(j) {
        stats::setNames(unname(parameters$ordinal_intercepts[[j]]),
                        extra$ordinal_levels[[j]][-1L])
      }), colnames(extra$ordinal))
    dimnames(parameters$ordinal_locations) <- list(profile_names,
                                                   colnames(extra$ordinal))
  }
  if (!is.null(parameters$count_means)) {
    dimnames(parameters$count_means) <- list(profile_names, colnames(extra$count))
  }
  if (!is.null(parameters$count_dispersion)) {
    dimnames(parameters$count_dispersion) <- list(profile_names, colnames(extra$count))
  }
  if (!is.null(parameters$count_inflation)) {
    dimnames(parameters$count_inflation) <- list(profile_names, colnames(extra$count))
  }
  if (!is.null(parameters$censored_means)) {
    dimnames(parameters$censored_means) <- list(profile_names, colnames(extra$censored))
    dimnames(parameters$censored_variances) <- list(profile_names,
                                                    colnames(extra$censored))
  }
  parameters <- .latents_label_positive(parameters, profile_names)
  # A class-varying effect's name starts with its class.
  class_prefix <- function(effects) {
    class <- effects$class %||% rep(NA_integer_, nrow(effects))
    ifelse(is.na(class), "", paste0(profile_names[pmax(class, 1L)], ":"))
  }
  if (!is.null(parameters$direct_effects)) {
    effects <- extra$direct$effects
    names(parameters$direct_effects) <- paste0(
      class_prefix(effects), paste(effects$indicator, effects$covariate, sep = ":"))
  }
  if (!is.null(parameters$location_effects)) {
    effects <- extra$location_direct$effects
    names(parameters$location_effects) <- paste0(
      class_prefix(effects), paste(effects$indicator, effects$covariate, sep = ":"))
  }
  if (!is.null(parameters$categorical_effects)) {
    effects <- extra$item_direct$effects
    names(parameters$categorical_effects) <- paste0(
      class_prefix(effects), paste(effects$indicator, effects$category,
                                   effects$covariate, sep = ":"))
  }
  parameters
}

#' The measurement model a fit's indicator types make up
#' @noRd
.latents_measurement_model <- function(gaussian, categorical, ordinal, count,
                                       censored = character()) {
  present <- c(gaussian = gaussian, categorical = categorical,
               ordinal = length(ordinal) > 0L, count = length(count) > 0L,
               censored = length(censored) > 0L)
  if (sum(present) == 1L) names(present)[present] else "mixed"
}

#' Inference coordinates of the ordinal and count indicators
#'
#' Per ordinal indicator: its K - 1 intercepts (shared by every profile), then
#' the first C - 1 profile locations (the last is the reference, zero); then
#' per count indicator its C means, then (negative binomial) its dispersions,
#' one shared or one per profile. Ordinal coordinates are already on the
#' logit scale, so the natural and unconstrained values coincide; count means
#' and dispersions are estimated on the log scale.
#'
#' @param parameters A parameter list or fit carrying the blocks.
#' @param extra Prepared indicators (for names and levels).
#' @param n_profiles Number of profiles.
#' @param scale `"natural"` or `"unconstrained"`.
#' @return A named numeric vector in the package's `kind[...]` label grammar.
#' @noRd
.latents_extra_coordinates <- function(parameters, extra, n_profiles, scale) {
  if (is.null(extra)) return(stats::setNames(numeric(0), character(0)))
  ## Every label is escaped for the `kind[...]` grammar, as the categorical
  ## responses are, so a comma or colon in an indicator name or an ordinal
  ## level cannot split it (review 2026-10-26, INF-4).
  escape <- .latents_parameter_component
  names_of <- lapply(.latents_extra_names(extra), escape)
  # A cumulative model's intercepts are its thresholds.
  intercept_kind <- if (.latents_cumulative(extra)) "ordinal_threshold" else
    "ordinal_intercept"
  ordinal <- lapply(seq_along(names_of$ordinal), function(j) {
    indicator <- names_of$ordinal[[j]]
    intercepts <- unname(parameters$ordinal_intercepts[[j]])
    locations <- unname(parameters$ordinal_locations[, j])[seq_len(n_profiles - 1L)]
    c(stats::setNames(intercepts, sprintf("%s[shared,%s,%s]", intercept_kind, indicator,
                                          escape(as.character(
                                            extra$ordinal_levels[[j]][-1L])))),
      stats::setNames(locations, sprintf("ordinal_location[%d,%s]",
                                         seq_len(n_profiles - 1L), indicator)))
  })
  natural <- identical(scale, "natural")
  count <- lapply(seq_along(names_of$count), function(j) {
    indicator <- names_of$count[[j]]
    means <- unname(parameters$count_means[, j])
    mean_values <- stats::setNames(
      if (natural) means else log(means),
      sprintf(if (natural) "count_mean[%d,%s]" else "log_count_mean[%d,%s]",
              seq_len(n_profiles), indicator))
    rows <- .latents_dispersion_rows(extra, n_profiles)
    dispersion <- if (rows > 0L) {
      values <- unname(parameters$count_dispersion[seq_len(rows), j])
      outcome <- if (identical(extra$count_dispersion, "equal")) "shared" else
        as.character(seq_len(rows))
      stats::setNames(
        if (natural) values else log(values),
        sprintf(if (natural) "count_dispersion[%s,%s]" else "log_count_dispersion[%s,%s]",
                outcome, indicator))
    }
    # A structural-zero probability is estimated on the logit scale.
    inflation <- if (.latents_zero_inflated(extra)) {
      values <- unname(parameters$count_inflation[, j])
      stats::setNames(
        if (natural) values else stats::qlogis(values),
        sprintf(if (natural) "count_inflation[%d,%s]" else "logit_count_inflation[%d,%s]",
                seq_len(n_profiles), indicator))
    }
    c(mean_values, dispersion, inflation)
  })
  censored <- lapply(seq_along(names_of$censored), function(j) {
    indicator <- names_of$censored[[j]]
    rows <- .latents_censored_variance_rows(extra, n_profiles)
    variances <- unname(parameters$censored_variances[seq_len(rows), j])
    outcome <- if (rows == 1L) "shared" else as.character(seq_len(rows))
    c(stats::setNames(unname(parameters$censored_means[, j]),
                      sprintf("censored_mean[%d,%s]", seq_len(n_profiles), indicator)),
      stats::setNames(
        if (natural) variances else log(variances),
        sprintf(if (natural) "censored_variance[%s,%s]" else
          "log_censored_variance[%s,%s]", outcome, indicator)))
  })
  # Direct effects are regression coefficients, the same on both scales; a
  # class-varying one names its class where a shared one says "shared".
  effect_outcome <- function(effects) {
    class <- effects$class %||% rep(NA_integer_, nrow(effects))
    ifelse(is.na(class), "shared", as.character(class))
  }
  effects <- extra$direct$effects
  direct <- if (is.null(effects)) NULL else
    stats::setNames(unname(parameters$direct_effects),
                    sprintf("direct_effect[%s,%s,%s]", effect_outcome(effects),
                            escape(effects$indicator), escape(effects$covariate)))
  location_effects <- extra$location_direct$effects
  location_direct <- if (is.null(location_effects)) NULL else
    stats::setNames(unname(parameters$location_effects),
                    sprintf("direct_effect[%s,%s,%s]", effect_outcome(location_effects),
                            escape(location_effects$indicator),
                            escape(location_effects$covariate)))
  # Categorical direct effects come before the continuous ones, which stay
  # the block's last coordinates; their outcome is the category whose logit
  # (against the first category) they move.
  # A class-varying effect names its class in a fourth component.
  item_effects <- extra$item_direct$effects
  categorical_direct <- if (is.null(item_effects)) NULL else {
    item_class <- item_effects$class %||% rep(NA_integer_, nrow(item_effects))
    stats::setNames(unname(parameters$categorical_effects),
                    sprintf("category_effect[%s,%s,%s%s]", escape(item_effects$category),
                            escape(item_effects$indicator), escape(item_effects$covariate),
                            ifelse(is.na(item_class), "", paste0(",", item_class))))
  }
  unlist(c(ordinal, count, censored,
           .latents_positive_coordinates(parameters, extra, n_profiles, scale),
           list(location_direct), list(categorical_direct), list(direct)))
}

#' Number of ordinal and count coordinates (the same on both scales)
#' @noRd
.latents_extra_width <- function(extra, n_profiles) {
  .latents_extra_n_parameters(extra, n_profiles)
}

#' Rebuild the ordinal and count blocks from unconstrained coordinates
#' @return A list with `ordinal_intercepts`, `ordinal_locations`,
#'   `count_means` and `count_dispersion` (`NULL` for Poisson counts).
#' @noRd
.latents_extra_decode <- function(theta, extra, n_profiles) {
  at <- 0L
  take <- function(n) {
    values <- theta[at + seq_len(n)]
    at <<- at + n
    values
  }
  ordinal <- lapply(extra$ordinal_categories, function(k) {
    list(intercepts = take(k - 1L), locations = c(take(n_profiles - 1L), 0))
  })
  negative_binomial <- .latents_negative_binomial(extra)
  zero_inflated <- .latents_zero_inflated(extra)
  rows <- .latents_dispersion_rows(extra, n_profiles)
  count <- lapply(seq_len(ncol(extra$count) %||% 0L), function(j) {
    list(means = exp(take(n_profiles)),
         dispersion = if (negative_binomial) rep_len(exp(take(rows)), n_profiles),
         inflation = if (zero_inflated) stats::plogis(take(n_profiles)))
  })
  variance_rows <- .latents_censored_variance_rows(extra, n_profiles)
  censored <- lapply(seq_len(ncol(extra$censored) %||% 0L), function(j) {
    list(means = take(n_profiles),
         variances = rep_len(exp(take(variance_rows)), n_profiles))
  })
  positive <- .latents_positive_decode(take, extra, n_profiles)
  location_direct <- take(NROW(extra$location_direct$effects))
  categorical_direct <- take(NROW(extra$item_direct$effects))
  direct <- take(NROW(extra$direct$effects))
  stopifnot("the extra coordinates must be used exactly" = at == length(theta))
  c(positive, list(ordinal_intercepts = if (length(ordinal) == 0L) NULL else
         lapply(ordinal, `[[`, "intercepts"),
       ordinal_locations = if (length(ordinal) == 0L) NULL else
         matrix(vapply(ordinal, `[[`, numeric(n_profiles), "locations"), n_profiles),
       count_means = if (length(count) == 0L) NULL else
         matrix(vapply(count, `[[`, numeric(n_profiles), "means"), n_profiles),
       count_dispersion = if (length(count) == 0L || !negative_binomial) NULL else
         matrix(vapply(count, `[[`, numeric(n_profiles), "dispersion"), n_profiles),
       count_inflation = if (length(count) == 0L || !zero_inflated) NULL else
         matrix(vapply(count, `[[`, numeric(n_profiles), "inflation"), n_profiles),
       censored_means = if (length(censored) == 0L) NULL else
         matrix(vapply(censored, `[[`, numeric(n_profiles), "means"), n_profiles),
       censored_variances = if (length(censored) == 0L) NULL else
         matrix(vapply(censored, `[[`, numeric(n_profiles), "variances"), n_profiles),
       direct_effects = if (length(direct) == 0L) NULL else direct,
       location_effects = if (length(location_direct) == 0L) NULL else location_direct,
       categorical_effects = if (length(categorical_direct) == 0L) NULL else
         categorical_direct))
}

#' Scores of the ordinal and count coordinates
#'
#' By Fisher's identity each row's score is its posterior-weighted
#' complete-data score: for an ordinal indicator the observed feature minus
#' its expectation in each profile, for a Poisson count `y - lambda` on the
#' log mean; negative-binomial counts use
#' `.latents_negative_binomial_scores()` on the log mean and log dispersion.
#' Missing values contribute nothing.
#'
#' @param extra Prepared indicators.
#' @param posteriors n x C posteriors (weighted, under sampling weights).
#' @param parameters The blocks at which to evaluate.
#' @param group_index Group of each row, or `NULL` for the total.
#' @param x The continuous matrix, unshifted; needed for direct effects, whose
#'   scores are `.latents_direct_scores()`.
#' @param codes The categorical code matrix; needed for direct effects on
#'   categorical indicators (`.latents_categorical_direct_scores()`).
#' @return Groups (or one row) by `.latents_extra_width()` columns.
#' @noRd
.latents_extra_scores <- function(extra, posteriors, parameters, group_index = NULL,
                                  x = NULL, codes = NULL) {
  n_rows <- nrow(posteriors)
  n_profiles <- ncol(posteriors)
  if (is.null(extra)) {
    return(matrix(numeric(0), if (is.null(group_index)) 1L else max(group_index), 0L))
  }
  located <- function(family, j) length(.latents_location_rows(extra, family, j)) > 0L
  ordinal <- lapply(seq_len(ncol(extra$ordinal) %||% 0L), function(j) {
    if (located("ordinal", j)) {
      return(.latents_location_pieces(extra, parameters, "ordinal", j, posteriors)$scores)
    }
    code <- extra$ordinal[, j]
    observed <- !is.na(code)
    n_categories <- extra$ordinal_categories[[j]]
    if (.latents_cumulative(extra)) {
      return(.latents_cumulative_scores(code, posteriors, parameters$ordinal_intercepts[[j]],
                                        parameters$ordinal_locations[, j],
                                        extra$ordinal_link))
    }
    probability <- exp(.latents_ordinal_log_probabilities(
      parameters$ordinal_intercepts[[j]], parameters$ordinal_locations[, j]))
    weight <- posteriors * observed
    intercepts <- vapply(seq_len(n_categories)[-1L], function(k) {
      # `code == k & observed` is FALSE, not NA, on a missing cell, so no NA
      # arises here; an NA would be a real fault and must not be summed away.
      rowSums(weight * (outer(code == k & observed, rep(1, n_profiles)) -
                          matrix(probability[, k], n_rows, n_profiles, byrow = TRUE)))
    }, numeric(n_rows))
    expected_score <- drop(probability %*% (seq_len(n_categories) - 1))
    locations <- vapply(seq_len(n_profiles - 1L), function(profile) {
      value <- ifelse(observed, (code - 1) - expected_score[profile], 0)
      weight[, profile] * value
    }, numeric(n_rows))
    cbind(matrix(intercepts, n_rows), matrix(locations, n_rows))
  })
  count <- lapply(seq_len(ncol(extra$count) %||% 0L), function(j) {
    if (located("count", j)) {
      return(.latents_location_pieces(extra, parameters, "count", j, posteriors)$scores)
    }
    if (.latents_count_family(extra)) {
      return(.latents_count_family_score_columns(extra, posteriors, parameters, j))
    }
    value <- extra$count[, j]
    observed <- !is.na(value)
    means <- parameters$count_means[, j]
    if (.latents_zero_inflated(extra)) {
      return(.latents_zero_inflated_scores(extra, value, posteriors, parameters, j))
    }
    if (!.latents_negative_binomial(extra)) {
      residual <- outer(ifelse(observed, value, 0), rep(1, n_profiles)) -
        outer(observed * 1, means)
      return(posteriors * residual)
    }
    parts <- .latents_negative_binomial_scores(ifelse(observed, value, 0), means,
                                               parameters$count_dispersion[, j])
    mean_scores <- posteriors * observed * parts$log_mean
    dispersion_scores <- posteriors * observed * parts$log_dispersion
    if (identical(extra$count_dispersion, "equal")) {
      dispersion_scores <- matrix(rowSums(dispersion_scores), n_rows)
    }
    cbind(mean_scores, dispersion_scores)
  })
  censored <- if (is.null(extra$censored)) NULL else
    list(.latents_censored_scores(extra, posteriors, parameters))
  # The direct effects on ordinal and count indicators follow the censored
  # block (R/direct-location.R).
  location <- if (is.null(extra$location_direct)) NULL else
    list(.latents_location_effect_scores(extra, posteriors, parameters))
  rows <- do.call(cbind, c(ordinal, count, censored,
                           .latents_positive_scores(extra, posteriors, parameters),
                           location))
  n_out <- if (is.null(group_index)) 1L else max(group_index)
  indicator_scores <- if (is.null(rows)) matrix(numeric(0), n_out, 0L) else
    if (is.null(group_index)) matrix(colSums(rows), 1L) else
      rowsum(rows, group_index, reorder = FALSE)
  if (!is.null(extra$item_direct)) {
    stopifnot("categorical direct-effect scores need the codes" = is.matrix(codes))
    indicator_scores <- cbind(indicator_scores, .latents_categorical_direct_scores(
      codes, extra, posteriors, parameters, group_index))
  }
  if (is.null(extra$direct)) return(indicator_scores)
  stopifnot("direct-effect scores need the continuous indicators" = is.matrix(x))
  cbind(indicator_scores,
        .latents_direct_scores(x, extra, posteriors, parameters, group_index))
}

#' Natural-by-unconstrained Jacobian of the ordinal and count block
#' @return A square diagonal matrix: one for ordinal coordinates, the value
#'   itself for count means and dispersions (estimated on the log scale).
#' @noRd
.latents_extra_jacobian <- function(parameters, extra, n_profiles) {
  natural <- .latents_extra_coordinates(parameters, extra, n_profiles, "natural")
  # Log-scale coordinates map by the value itself, logit-scale ones by
  # p (1 - p).
  is_log <- startsWith(names(natural), "count_mean") |
    startsWith(names(natural), "count_dispersion") |
    startsWith(names(natural), "censored_variance") |
    # The location of a truncated normal is estimated as it is.
    (startsWith(names(natural), "positive_") &
       !startsWith(names(natural), "positive_location")) |
    startsWith(names(natural), "proportion_precision")
  is_logit <- startsWith(names(natural), "count_inflation") |
    startsWith(names(natural), "proportion_mean")
  diag(ifelse(is_log, natural, ifelse(is_logit, natural * (1 - natural), 1)),
       nrow = length(natural))
}

#' The ordinal indicators as a tidy table
#'
#' @param x A fit carrying ordinal indicators.
#' @param data Optional fitting data, as for the other measurement tables.
#' @return One row per profile, ordinal indicator and category: `profile`,
#'   `indicator`, `category`, `probability`, the profile's `location` on that
#'   indicator (zero for the last, reference profile), under the cumulative
#'   model the profile's `threshold` (`NA` for the last category), and
#'   `location_standard_error`.
#' @noRd
.latents_ordinal_frame <- function(x, data = NULL, standard_errors = TRUE) {
  extra <- x$extra_data
  empty <- data.frame(profile = integer(), indicator = character(),
                      category = character(), probability = numeric(),
                      location = numeric(), location_standard_error = numeric())
  if (is.null(extra$ordinal)) return(empty)
  n_profiles <- x$n_profiles
  frame <- do.call(rbind, lapply(seq_len(ncol(extra$ordinal)), function(j) {
    levels_for <- extra$ordinal_levels[[j]]
    probability <- exp(.latents_ordinal_log_probabilities(
      x$ordinal_intercepts[[j]], x$ordinal_locations[, j], extra))
    data.frame(profile = rep(seq_len(n_profiles), times = length(levels_for)),
               indicator = colnames(extra$ordinal)[[j]],
               category = rep(levels_for, each = n_profiles),
               probability = as.vector(probability),
               location = rep(unname(x$ordinal_locations[, j]), times = length(levels_for)),
               stringsAsFactors = FALSE)
  }))
  if (.latents_cumulative(extra)) {
    # Each profile's own thresholds, tau_k - eta_c, on the link scale: Mplus's
    # class thresholds. The last category has none.
    frame$threshold <- unlist(lapply(seq_len(ncol(extra$ordinal)), function(j) {
      thresholds <- c(unname(x$ordinal_intercepts[[j]]), NA_real_)
      as.vector(outer(-unname(x$ordinal_locations[, j]), thresholds, "+"))
    }))
  }
  if (isTRUE(standard_errors)) {
    errors <- .multilpa_table_errors(x, data, boundary = "fix")
    frame$location_standard_error <- if (is.null(errors)) NA_real_ else
      .multilpa_match_error(errors, "ordinal_location", frame$profile, frame$indicator)
  }
  # Indicators in the order the fit was given, then profile, then category.
  category_rank <- unlist(lapply(seq_len(ncol(extra$ordinal)), function(j) {
    rep(seq_along(extra$ordinal_levels[[j]]), each = n_profiles)
  }))
  frame <- frame[order(match(frame$indicator, colnames(extra$ordinal)),
                       frame$profile, category_rank), ]
  row.names(frame) <- NULL
  frame
}

#' The count indicators as a tidy table
#' @param x A fit carrying count indicators.
#' @param data Optional fitting data.
#' @return One row per profile and count indicator: `profile`, `indicator`,
#'   `mean`, for negative-binomial counts `dispersion` and for zero-inflated
#'   ones `inflation` (the structural-zero probability); with
#'   `standard_errors`, also `standard_error`, `dispersion_standard_error`
#'   and `inflation_standard_error` for the blocks present.
#' @noRd
.latents_count_frame <- function(x, data = NULL, standard_errors = TRUE) {
  means <- x$count_means
  if (is.null(means)) {
    return(data.frame(profile = integer(), indicator = character(),
                      mean = numeric(), standard_error = numeric()))
  }
  frame <- data.frame(profile = rep(seq_len(nrow(means)), times = ncol(means)),
                      indicator = rep(colnames(means), each = nrow(means)),
                      mean = as.vector(means), stringsAsFactors = FALSE)
  negative_binomial <- !is.null(x$count_dispersion)
  if (negative_binomial) frame$dispersion <- as.vector(x$count_dispersion)
  zero_inflated <- !is.null(x$count_inflation)
  if (zero_inflated) frame$inflation <- as.vector(x$count_inflation)
  if (!isTRUE(standard_errors)) return(frame)
  errors <- .multilpa_table_errors(x, data, boundary = "fix")
  frame$standard_error <- if (is.null(errors)) NA_real_ else
    .multilpa_match_error(errors, "count_mean", frame$profile, frame$indicator)
  if (negative_binomial) {
    # A shared dispersion is reported once, under outcome `shared`.
    shared <- identical(x$extra_data$count_dispersion, "equal")
    frame$dispersion_standard_error <- if (is.null(errors)) NA_real_ else
      .multilpa_match_error(errors, "count_dispersion",
                            if (shared) rep("shared", nrow(frame)) else frame$profile,
                            frame$indicator)
  }
  if (zero_inflated) {
    frame$inflation_standard_error <- if (is.null(errors)) NA_real_ else
      .multilpa_match_error(errors, "count_inflation", frame$profile, frame$indicator)
  }
  frame
}

#' The `get_results()` tables a fit with ordinal or count indicators adds
#' @noRd
.latents_extra_catalogue <- function(x) {
  if (is.null(x$extra_data)) return(list())
  c(if (!is.null(x$extra_data$ordinal))
      list(ordinal = .multilpa_table(function(x, data = NULL)
        .latents_ordinal_frame(x, data = data), "data")),
    if (!is.null(x$extra_data$count))
      list(count_means = .multilpa_table(function(x, data = NULL)
        .latents_count_frame(x, data = data), "data")),
    if (!is.null(x$extra_data$censored))
      list(censored = .multilpa_table(function(x, data = NULL)
        .latents_censored_frame(x, data = data), "data")),
    .latents_positive_catalogue(x))
}

#' Draw ordinal and count indicators from a fit, given each row's profile
#'
#' Ordinal indicators come back as ordered factors with the fit's levels, so a
#' refit re-encodes the same categories even when one is not drawn.
#'
#' @param object A fit carrying the blocks and `extra_data`.
#' @param profile Profile of each row.
#' @return A named list of columns, empty when the fit has none.
#' @noRd
.latents_draw_extra <- function(object, profile) {
  extra <- object$extra_data
  if (is.null(extra)) return(list())
  # A direct effect moves each row's class predictor by its covariates
  # (R/direct-location.R); zero without one.
  shift_of <- function(family, j) {
    rows <- if (is.null(extra$location_direct)) integer() else
      .latents_location_rows(extra, family, j)
    if (length(rows) == 0L) return(0)
    shift <- .latents_location_shift(extra$location_direct, object$location_effects, rows,
                                     object$n_profiles)
    shift[cbind(seq_along(profile), profile)]
  }
  ordinal <- lapply(seq_len(ncol(extra$ordinal) %||% 0L), function(j) {
    levels_for <- extra$ordinal_levels[[j]]
    probability <- exp(.latents_ordinal_log_probabilities(
      object$ordinal_intercepts[[j]],
      object$ordinal_locations[profile, j] + shift_of("ordinal", j), extra))
    factor(levels_for[.latents_draw_rows(probability)], levels = levels_for, ordered = TRUE)
  })
  names(ordinal) <- colnames(extra$ordinal)
  count <- lapply(seq_len(ncol(extra$count) %||% 0L), function(j) {
    if (.latents_count_family(extra)) {
      return(.latents_count_family_draw(
        extra, object$count_means[profile, j], object$count_dispersion[profile, j],
        if (is.null(extra$count_trials)) NULL else
          rep_len(extra$count_trials[, j], length(profile))))
    }
    means <- object$count_means[profile, j] * exp(shift_of("count", j))
    drawn <- as.numeric(if (.latents_negative_binomial(extra)) {
      stats::rnbinom(length(profile), size = 1 / object$count_dispersion[profile, j],
                     mu = means)
    } else stats::rpois(length(profile), means))
    if (!.latents_zero_inflated(extra)) return(drawn)
    # A structural zero replaces the count with its profile's probability.
    structural <- stats::runif(length(profile)) < object$count_inflation[profile, j]
    drawn[structural] <- 0
    drawn
  })
  names(count) <- colnames(extra$count)
  c(ordinal, count, .latents_draw_censored(object, profile),
    .latents_draw_positive(object, profile))
}

#' Encode new rows' ordinal and count indicators as a fit encoded its own
#'
#' @param object A fit carrying `extra_data`.
#' @param newdata A data frame with the fit's indicator columns.
#' @param contributing `NULL`, or one logical per row of `newdata`, `FALSE`
#'   for a training row of sampling weight zero. Such a row may hold an
#'   ordinal value outside the fit's categories (see
#'   `.latents_prepare_extra()`); it is coded `NA` there. New data leave it
#'   `NULL`, so every row is checked.
#' @return Prepared indicators on the fit's categories, or `NULL`. A category
#'   the fit never saw on a checked row, or an invalid count, raises
#'   `latents_bad_data`.
#' @noRd
.latents_prepare_extra_like <- function(object, newdata, contributing = NULL) {
  extra <- object$extra_data
  if (is.null(extra)) return(NULL)
  n <- nrow(newdata)
  checked <- contributing %||% rep(TRUE, n)
  stopifnot("`contributing` must hold one logical per row" =
              is.logical(checked) && !anyNA(checked) && length(checked) == n)
  ordinal <- if (is.null(extra$ordinal)) NULL else
    matrix(vapply(colnames(extra$ordinal), function(name) {
      value <- newdata[[name]]
      if (!is.null(dim(value))) {
        stop(errorCondition(sprintf(
          "Ordinal indicator `%s` must be a vector of categories.", name),
          class = "latents_bad_data", call = NULL))
      }
      native <- extra$ordinal_values[[name]]
      code <- if (is.numeric(value) && !is.null(native)) match(value, native) else
        match(as.character(value), extra$ordinal_levels[[name]])
      unseen <- !is.na(value) & is.na(code) & checked
      if (any(unseen)) {
        stop(errorCondition(sprintf(
          "`%s` has the categor%s %s, which the fit never saw.", name,
          if (length(unique(value[unseen])) > 1L) "ies" else "y",
          paste(sprintf("`%s`", unique(as.character(value[unseen]))), collapse = ", ")),
          class = "latents_bad_data", call = NULL))
      }
      as.integer(code)
    }, integer(n)), n, dimnames = list(NULL, colnames(extra$ordinal)))
  count <- if (is.null(extra$count)) NULL else
    matrix(vapply(colnames(extra$count), function(name) {
      value <- newdata[[name]]
      observed <- value[!is.na(value)]
      if (!is.numeric(value) || !is.null(dim(value)) ||
          any(!is.finite(observed)) || any(observed < 0) ||
          any(observed != round(observed))) {
        stop(errorCondition(sprintf(
          "Count indicator `%s` must hold non-negative whole numbers.", name),
          class = "latents_bad_data", call = NULL))
      }
      as.numeric(value)
    }, numeric(n)), n, dimnames = list(NULL, colnames(extra$count)))
  result <- list(ordinal = ordinal, ordinal_levels = extra$ordinal_levels,
       ordinal_categories = extra$ordinal_categories, count = count,
       count_model = extra$count_model, count_dispersion = extra$count_dispersion,
       direct = if (!is.null(extra$direct)) .latents_direct_like(extra$direct, newdata))
  if (!is.null(extra$censored)) {
    result$censored <- .latents_censored_like(extra, newdata, checked)
    result[c("censored_bounds", "censoring", "censored_variance")] <-
      extra[c("censored_bounds", "censoring", "censored_variance")]
  }
  if (!is.null(extra$item_direct)) {
    result$item_direct <- .latents_categorical_direct_like(extra$item_direct,
                                                                  newdata)
  }
  if (!is.null(extra$location_direct)) {
    result$location_direct <- .latents_location_direct_like(extra$location_direct,
                                                            newdata)
  }
  if (!is.null(extra$ordinal_values)) result$ordinal_values <- extra$ordinal_values
  if (.latents_cumulative(extra)) {
    result[c("ordinal_model", "ordinal_link")] <- extra[c("ordinal_model", "ordinal_link")]
  }
  c(result, .latents_positive_like(extra, newdata))
}

#' Print the ordinal and count indicators of a fit
#' @return `NULL`, invisibly; one line naming them and their tables.
#' @noRd
.latents_print_extra <- function(x) {
  pieces <- c(
    if (length(x$ordinal) > 0L) sprintf(
      "ordinal %s (%s; get_results(x, \"ordinal\"))",
      paste(x$ordinal, collapse = ", "),
      if (.latents_cumulative(x$extra_data)) sprintf("cumulative %s",
                                                     x$extra_data$ordinal_link) else
        "adjacent-category logit"),
    if (length(x$count) > 0L) sprintf(
      "count %s (%s; get_results(x, \"count_means\"))",
      paste(x$count, collapse = ", "),
      if (.latents_count_family(x$extra_data))
        .latents_count_family_label(x$extra_data) else
      paste0(if (.latents_zero_inflated(x$extra_data)) "zero-inflated ",
             if (.latents_negative_binomial(x$extra_data)) sprintf(
               "negative binomial, %s dispersion", x$extra_data$count_dispersion) else
                 "Poisson")),
    if (length(x$extra_data$censored) > 0L) sprintf(
      "censored %s (censored normal; get_results(x, \"censored\"))",
      paste(sprintf("%s (%s)", colnames(x$extra_data$censored), x$extra_data$censoring),
            collapse = ", ")),
    .latents_print_positive(x),
    if (!is.null(x$extra_data$direct)) sprintf(
      "direct effects %s (get_results(x, \"direct_effects\"))",
      paste(.latents_direct_terms(x$extra_data$direct$effects), collapse = ", ")),
    if (!is.null(x$extra_data$location_direct)) sprintf(
      "direct effects on ordinal and count indicators %s (get_results(x, \"direct_effects\"))",
      paste(.latents_direct_terms(x$extra_data$location_direct$effects), collapse = ", ")),
    if (!is.null(x$extra_data$item_direct)) sprintf(
      "direct effects on categorical indicators %s (get_results(x, \"direct_effects\"))",
      paste(.latents_categorical_direct_terms(x$extra_data$item_direct$effects),
            collapse = ", ")))
  if (length(pieces) > 0L) cat(sprintf("Also %s\n", paste(pieces, collapse = "; ")))
  invisible(NULL)
}

#' The stored ordinal and count indicators as data columns
#' @param extra Prepared indicators, or `NULL`.
#' @return A named list of columns: ordered factors with the fit's levels for
#'   ordinal indicators, numbers for counts.
#' @noRd
.latents_draw_extra_columns <- function(extra) {
  if (is.null(extra)) return(list())
  ordinal <- lapply(seq_len(ncol(extra$ordinal) %||% 0L), function(j) {
    levels_for <- extra$ordinal_levels[[j]]
    factor(levels_for[extra$ordinal[, j]], levels = levels_for, ordered = TRUE)
  })
  names(ordinal) <- colnames(extra$ordinal)
  count <- lapply(seq_len(ncol(extra$count) %||% 0L), function(j) extra$count[, j])
  names(count) <- colnames(extra$count)
  censored <- lapply(seq_len(ncol(extra$censored) %||% 0L), function(j) {
    extra$censored[, j]
  })
  names(censored) <- colnames(extra$censored)
  c(ordinal, count, censored, as.data.frame(extra$positive),
    as.data.frame(extra$proportion))
}

#' Tidy labels of the ordinal and count coordinates
#'
#' One row per coordinate, in `.latents_extra_coordinates()` order, with the
#' level, outcome, term and parameter columns every inference table uses.
#'
#' @param object A fit carrying `extra_data`.
#' @param profiles Profile labels.
#' @param free `TRUE` names count means on the log scale they are estimated on.
#' @return A data frame, with no rows when the fit has neither type.
#' @noRd
.latents_extra_labels <- function(object, profiles, free = FALSE) {
  extra <- object$extra_data
  row <- function(outcome, term, parameter) {
    data.frame(level = rep("measurement", length(term)), outcome = outcome,
               term = term, parameter = rep(parameter, length(term)),
               stringsAsFactors = FALSE)
  }
  empty <- row(character(), character(), character())
  if (is.null(extra)) return(empty)
  ordinal <- lapply(seq_len(ncol(extra$ordinal) %||% 0L), function(j) {
    indicator <- colnames(extra$ordinal)[[j]]
    categories <- extra$ordinal_levels[[j]][-1L]
    located <- profiles[-length(profiles)]
    rbind(row(rep("shared", length(categories)),
              .latents_term(rep(indicator, length(categories)), categories),
              if (.latents_cumulative(extra)) "ordinal_threshold" else "ordinal_intercept"),
          row(located, rep(indicator, length(located)), "ordinal_location"))
  })
  dispersion_outcomes <- if (identical(extra$count_dispersion, "equal")) "shared" else
    profiles
  count <- lapply(colnames(extra$count) %||% character(), function(indicator) {
    rbind(row(profiles, rep(indicator, length(profiles)),
              if (free) "log_count_mean" else "count_mean"),
          if (.latents_negative_binomial(extra))
            row(dispersion_outcomes, rep(indicator, length(dispersion_outcomes)),
                if (free) "log_count_dispersion" else "count_dispersion"),
          if (.latents_zero_inflated(extra))
            row(profiles, rep(indicator, length(profiles)),
                if (free) "logit_count_inflation" else "count_inflation"))
  })
  variance_outcomes <- if (identical(extra$censored_variance, "equal")) "shared" else
    profiles
  censored <- lapply(colnames(extra$censored) %||% character(), function(indicator) {
    rbind(row(profiles, rep(indicator, length(profiles)), "censored_mean"),
          row(variance_outcomes, rep(indicator, length(variance_outcomes)),
              if (free) "log_censored_variance" else "censored_variance"))
  })
  effect_outcome <- function(effects) {
    class <- effects$class %||% rep(NA_integer_, nrow(effects))
    ifelse(is.na(class), "shared", profiles[pmax(class, 1L)])
  }
  effects <- extra$direct$effects
  direct <- if (!is.null(effects)) {
    row(effect_outcome(effects), .latents_term(effects$indicator, effects$covariate),
        "direct_effect")
  }
  location_effects <- extra$location_direct$effects
  location_direct <- if (!is.null(location_effects)) {
    row(effect_outcome(location_effects),
        .latents_term(location_effects$indicator, location_effects$covariate),
        "direct_effect")
  }
  item_effects <- extra$item_direct$effects
  categorical_direct <- if (!is.null(item_effects)) {
    item_class <- item_effects$class %||% rep(NA_integer_, nrow(item_effects))
    row(ifelse(is.na(item_class), item_effects$category,
               paste0(profiles[pmax(item_class, 1L)], ":", item_effects$category)),
        .latents_term(item_effects$indicator, item_effects$covariate), "direct_effect")
  }
  do.call(rbind, c(list(empty), ordinal, count, censored,
                   .latents_positive_labels(extra, profiles, free),
                   list(location_direct),
                   list(categorical_direct), list(direct)))
}

#' Refuse Wald inference when an ordinal indicator has an unobserved category
#'
#' A declared category nobody chose sends its intercept (adjacent-category
#' model) or the gap between two thresholds (cumulative model) to the
#' boundary of the parameter space, where the Wald approximation does not
#' hold. The adjacent model's information was singular there; the cumulative
#' model's could be inverted and gave finite standard errors (review
#' 2026-12-11). Both are refused alike.
#' @param extra Prepared indicators, or `NULL`.
#' @return `NULL`, invisibly; `latents_boundary_fit` when a category is
#'   unobserved.
#' @noRd
.latents_refuse_unobserved_categories <- function(extra) {
  unobserved <- extra$ordinal_unobserved
  if (length(unobserved) == 0L) return(invisible(NULL))
  stop(errorCondition(sprintf(paste(
    "Wald inference is unavailable: ordinal indicator %s declares categories",
    "that are never observed, whose parameters sit on the boundary. Drop them",
    "first, for example with droplevels(), and refit."),
    paste(sprintf("`%s`", unobserved), collapse = ", ")),
    class = "latents_boundary_fit", call = NULL))
}

#' The rows of prepared ordinal and count indicators
#' @param extra Prepared indicators, or `NULL`.
#' @param rows Row indices to keep.
#' @return The same structure on those rows only.
#' @noRd
.latents_extra_rows <- function(extra, rows) {
  if (is.null(extra)) return(NULL)
  if (!is.null(extra$ordinal)) extra$ordinal <- extra$ordinal[rows, , drop = FALSE]
  if (!is.null(extra$count)) extra$count <- extra$count[rows, , drop = FALSE]
  if (!is.null(extra$count_trials)) {
    extra$count_trials <- extra$count_trials[rows, , drop = FALSE]
  }
  if (!is.null(extra$censored)) {
    extra$censored_floor <- .latents_censored_floor(extra)
    extra$censored <- extra$censored[rows, , drop = FALSE]
  }
  extra <- .latents_positive_rows(extra, rows)
  if (!is.null(extra$direct)) {
    extra$direct$covariates <- extra$direct$covariates[rows, , drop = FALSE]
  }
  if (!is.null(extra$item_direct)) {
    extra$item_direct$covariates <-
      extra$item_direct$covariates[rows, , drop = FALSE]
  }
  if (!is.null(extra$location_direct)) {
    extra$location_direct$covariates <-
      extra$location_direct$covariates[rows, , drop = FALSE]
    if (!is.null(extra$location_direct$contributing)) {
      extra$location_direct$contributing <- extra$location_direct$contributing[rows]
    }
  }
  extra
}

#' Ordinal or count table of a transition fit, one block per measurement
#'
#' As the transition `profiles` table: estimates by profile, with an
#' `occasion` column that is `NA` when measurement is invariant.
#'
#' @param fit A `multilpa_lta` fit.
#' @param what `"ordinal"`, `"count_means"` or `"censored"`.
#' @return A data frame.
#' @noRd
.lta_extra_table <- function(fit, what) {
  build <- switch(what, ordinal = .latents_ordinal_frame,
                  censored = .latents_censored_frame, .latents_count_frame)
  do.call(rbind, lapply(seq_along(fit$measurement), function(b) {
    block <- c(fit$measurement[[b]],
               list(n_profiles = fit$n_profiles, extra_data = fit$extra_data))
    frame <- build(block, standard_errors = FALSE)
    cbind(occasion = rep(if (length(fit$measurement) == 1L) NA_integer_ else b,
                         nrow(frame)), frame)
  }))
}

#' Put drawn values into the type of the column they replace
#'
#' An ordinal draw is an ordered factor on the fit's levels; a column held as
#' numbers gets the numbers back, a factor column the labels.
#'
#' @param drawn Drawn values.
#' @param column The original column.
#' @return `drawn` in `column`'s type.
#' @noRd
.latents_as_column_type <- function(drawn, column) {
  if (is.factor(drawn) && is.numeric(column)) {
    # A seventeen-digit label of a huge whole number need not parse back to
    # the value it labels (R's text-to-number conversion is not exact there),
    # so each label maps back through the column's own values.
    native <- sort(unique(column))
    at <- match(as.character(drawn), .latents_ordinal_labels(native))
    if (anyNA(at[!is.na(drawn)])) return(as.numeric(as.character(drawn)))
    return(as.numeric(native[at]))
  }
  if (is.factor(drawn) && is.factor(column)) {
    return(factor(as.character(drawn), levels = levels(column),
                  ordered = is.ordered(column)))
  }
  drawn
}

#' Does a fit model its counts as negative binomial (zero-inflated or not)?
#' @noRd
.latents_negative_binomial <- function(extra) {
  # Also the beta-binomial and the truncated negative binomial
  # (R/count-families.R), which keep their dispersion in the same block.
  .mixture_overdispersed(extra$count_model %||% "poisson") ||
    .latents_count_family_dispersed(extra$count_model %||% "poisson")
}

#' How many dispersion rows each negative-binomial count indicator has
#' @return `0` for Poisson, `1` when shared, the number of profiles otherwise.
#' @noRd
.latents_dispersion_rows <- function(extra, n_profiles) {
  if (!.latents_negative_binomial(extra)) return(0L)
  if (identical(extra$count_dispersion, "equal")) 1L else as.integer(n_profiles)
}

#' Warn about count arguments that change nothing
#'
#' `count_model` governs only `count` indicators and `count_dispersion` only
#' a negative-binomial model, so a non-default value given without them was
#' dropped in silence: a caller asking for `count_dispersion = "equal"` and
#' forgetting `count_model = "negative_binomial"` got a Poisson fit with no
#' hint. Defaults are never reported.
#' @param count The count indicators.
#' @param count_model,count_dispersion The matched values.
#' @return `NULL`, invisibly; warns `latents_unused_argument`.
#' @noRd
.latents_warn_unused_count_arguments <- function(count, count_model, count_dispersion) {
  unused <- c(
    if (length(count) == 0L && !identical(count_model, "poisson"))
      list(count_model = count_model),
    if (identical(count_dispersion, "equal") &&
        (length(count) == 0L || !(.mixture_overdispersed(count_model) ||
                                    .latents_count_family_dispersed(count_model))))
      list(count_dispersion = count_dispersion))
  # Reached through lpa(), lca(), multilca() and the enumerations too, so the
  # message names the model rather than one verb.
  .latents_warn_unused_arguments(
    unused, "This model",
    paste("`count_model` applies to the indicators named in `count`, and",
          "`count_dispersion` to a negative-binomial `count_model`."))
}

#' Attach the count model to prepared indicators
#' @param extra Prepared indicators, or `NULL`.
#' @param count_model One of `.latents_count_models`.
#' @param count_dispersion `"varying"` or `"equal"`.
#' @return `extra` with the two fields set; unchanged when it has no count
#'   indicators, whose count model the caller was warned is unused
#'   (`.latents_warn_unused_count_arguments()`). Set there, it made the
#'   M-step of an ordinal or censored carrier look for zero-inflated or
#'   negative-binomial counts that do not exist (review 2026-12-11).
#' @noRd
.latents_set_count_model <- function(extra, count_model = "poisson",
                                     count_dispersion = "varying") {
  if (is.null(extra)) return(NULL)
  if (is.null(extra$count)) return(extra)
  extra$count_model <- count_model
  extra$count_dispersion <- count_dispersion
  extra
}

#' The negative-binomial dispersion floor; reaching it is the Poisson limit
#' @noRd
.latents_min_dispersion <- 1e-8

#' Per-row scores of a negative-binomial count on its log mean and log
#' dispersion, one column per profile
#'
#' With size r = 1 / alpha: d log f / d log mu = r (y - mu) / (r + mu), and
#' d log f / d log alpha = -r [digamma(y + r) - digamma(r) + log(r / (r + mu))
#' + (mu - y) / (r + mu)].
#'
#' @param value Counts (unobserved ones set to anything; they are masked by
#'   the caller).
#' @param means,dispersion One value per profile.
#' @return A list of two n x C matrices.
#' @noRd
.latents_negative_binomial_scores <- function(value, means, dispersion) {
  size <- 1 / dispersion
  n_profiles <- length(means)
  y <- matrix(value, length(value), n_profiles)
  mu <- matrix(means, length(value), n_profiles, byrow = TRUE)
  r <- matrix(size, length(value), n_profiles, byrow = TRUE)
  list(log_mean = r * (y - mu) / (r + mu),
       log_dispersion = .latents_negative_binomial_dispersion_derivatives(
         value, means, dispersion)$score)
}

#' Stable negative-binomial log-dispersion derivatives
#'
#' `means` is one value per profile, or a rows-by-classes matrix of means.
#' Near the Poisson limit, differences of digamma/trigamma terms lose the
#' small dispersion score to cancellation. Expand the NB log density relative
#' to Poisson in alpha through order four when alpha times the count or mean
#' is below 0.001. The coefficients follow from expanding
#' sum_j log(1 + j alpha) - (y + 1/alpha) log(1 + mu alpha).
#' Both expansion variables (alpha y and alpha mu) are then below 0.001.
#' Above that switch, large size parameters use the digamma asymptotic
#' expansion, combining its logarithm with the likelihood terms before
#' scaling. Subtracting two digamma/trigamma values there loses precision.
#' @noRd
.latents_negative_binomial_dispersion_derivatives <- function(value, means, dispersion) {
  # One mean per profile, or (for a regression) a rows-by-classes matrix.
  n_profiles <- if (is.matrix(means)) ncol(means) else length(means)
  y <- matrix(value, length(value), n_profiles)
  mu <- if (is.matrix(means)) means else
    matrix(means, length(value), n_profiles, byrow = TRUE)
  alpha <- matrix(dispersion, length(value), n_profiles, byrow = TRUE)
  r <- 1 / alpha
  d <- digamma(y + r) - digamma(r) - log1p(mu / r) + (mu - y) / (r + mu)
  d_prime <- trigamma(y + r) - trigamma(r) + mu / (r * (r + mu)) -
    (mu - y) / (r + mu)^2
  score <- -r * d
  curvature <- r * d + r^2 * d_prime
  small <- alpha * pmax(y, mu) < 1e-3
  if (any(small)) {
    count <- y[small]
    mean <- mu[small]
    a <- alpha[small]
    sums <- list(count * (count - 1) / 2,
                 count * (count - 1) * (2 * count - 1) / 6,
                 (count * (count - 1) / 2)^2,
                 count * (count - 1) * (2 * count - 1) *
                   (3 * count^2 - 3 * count - 1) / 30)
    terms <- lapply(seq_len(4L), function(order) {
      (-1)^(order + 1) * a^order *
        ((sums[[order]] - count * mean^order) / order + mean^(order + 1) / (order + 1))
    })
    score[small] <- Reduce(`+`, Map(`*`, terms, seq_len(4L)))
    curvature[small] <- Reduce(`+`, Map(`*`, terms, seq_len(4L)^2))
  }
  large <- r >= 1000 & !small
  if (any(large)) {
    size <- r[large]
    count <- y[large]
    mean <- mu[large]
    difference <- (count - mean) / (size + mean)
    log_remainder <- log1p(count / size) - log1p(mean / size) - difference
    near <- abs(difference) < 0.01
    if (any(near)) {
      # log(1 + z) - z without cancellation around zero.
      z <- difference[near]
      log_remainder[near] <- Reduce(`+`, lapply(2:12, function(order) {
        (-1)^(order + 1L) * z^order / order
      }))
    }
    score_large <- -size * log_remainder
    curvature_large <- size * (log_remainder +
      ((size / (size + count)) * difference) * difference)
    log_ratio <- log1p(count / size)
    fraction <- count / (size + count)
    powers <- c(1L, 2L, 4L, 6L, 8L)
    coefficients <- c(0.5, 1 / 12, -1 / 120, 1 / 252, -1 / 240)
    # The asymptotic terms are added in order, lowest power first.
    totals <- Reduce(function(total, index) {
      power <- powers[index]
      gap <- -expm1(-power * log_ratio)
      coefficient <- coefficients[index] * size^(1L - power)
      list(score = total$score - coefficient * gap,
           curvature = total$curvature + coefficient *
             ((1L - power) * gap - power * fraction * exp(-power * log_ratio)))
    }, seq_along(powers), list(score = score_large, curvature = curvature_large))
    score[large] <- totals$score
    curvature[large] <- totals$curvature
  }
  list(score = score, curvature = curvature)
}

#' A moment start for the negative-binomial dispersion, per profile
#' @noRd
.latents_moment_dispersion <- function(value, posteriors, means) {
  observed <- !is.na(value)
  y <- ifelse(observed, value, 0)
  weight <- posteriors * observed
  variance <- colSums(weight * outer(y, means, "-")^2) /
    pmax(colSums(weight), .Machine$double.xmin)
  pmin(pmax((variance - means) / means^2, 0.05), 10)
}

#' Maximize one negative-binomial count indicator's expected log likelihood
#'
#' Modified Newton-Raphson on the log means and log dispersions: the analytic
#' Hessian with its eigenvalues reflected, so every direction ascends, and step
#' halving so every accepted step raises the objective (to rounding). A
#' dispersion is held at or above `.latents_min_dispersion`, the Poisson limit.
#'
#' @param value The indicator's counts (`NA` where unobserved).
#' @param posteriors n x C posterior weights.
#' @param means,dispersion The current point, one value per profile.
#' @param shared Whether one dispersion is shared by every profile.
#' @param max_newton Most Newton steps.
#' @return A list with `means` and `dispersion` (one value per profile).
#' @noRd
.latents_negative_binomial_maximize <- function(value, posteriors, means, dispersion,
                                                shared = FALSE, max_newton = 100L) {
  observed <- !is.na(value)
  y <- value[observed]
  weight <- posteriors[observed, , drop = FALSE]
  n_profiles <- ncol(posteriors)
  n_dispersion <- if (shared) 1L else n_profiles
  floor <- log(.latents_min_dispersion)
  unpack <- function(theta) {
    list(means = exp(theta[seq_len(n_profiles)]),
         dispersion = rep_len(exp(theta[n_profiles + seq_len(n_dispersion)]), n_profiles))
  }
  objective <- function(theta) {
    point <- unpack(theta)
    sum(weight * vapply(seq_len(n_profiles), function(profile) {
      stats::dnbinom(y, size = 1 / point$dispersion[profile], mu = point$means[profile],
                     log = TRUE)
    }, numeric(length(y))))
  }
  gradient <- function(theta) {
    point <- unpack(theta)
    parts <- .latents_negative_binomial_scores(y, point$means, point$dispersion)
    dispersion_gradient <- colSums(weight * parts$log_dispersion)
    c(colSums(weight * parts$log_mean),
      if (shared) sum(dispersion_gradient) else dispersion_gradient)
  }
  theta <- c(log(means), log(pmax(dispersion[seq_len(n_dispersion)],
                                  .latents_min_dispersion)))
  value_now <- objective(theta)
  iteration <- 0L
  # Newton steps refine one estimate in sequence; nothing to vectorize.
  while (iteration < max_newton) {
    slope <- gradient(theta)
    at_floor <- n_profiles + which(theta[n_profiles + seq_len(n_dispersion)] <= floor + 1e-12)
    # A dispersion on its floor whose slope points below it stays there.
    held <- at_floor[slope[at_floor] < 0]
    free <- setdiff(seq_along(theta), held)
    if (max(abs(slope[free])) <= 1e-10 * (1 + sum(weight))) break
    curvature <- -.latents_negative_binomial_hessian(unpack(theta), y, weight,
                                                     shared)[free, free, drop = FALSE]
    # Near the Poisson limit the objective is convex in a log dispersion, so
    # the curvature is indefinite there. A plain Newton step then descends in
    # that coordinate while still ascending overall through the means, and
    # stalls short of the maximum. Reflecting the curvature's eigenvalues
    # (modified Newton) ascends along every eigen-direction; the step is
    # capped because a nearly flat direction would otherwise be enormous.
    spectrum <- eigen((curvature + t(curvature)) / 2, symmetric = TRUE)
    eigenvalues <- pmax(abs(spectrum$values), 1e-10 * (1 + max(abs(spectrum$values))))
    direction <- drop(spectrum$vectors %*%
                        (crossprod(spectrum$vectors, slope[free]) / eigenvalues))
    direction <- direction * min(1, 5 / max(abs(direction)))
    step <- 1
    accepted <- FALSE
    while (step > 1e-12 && !accepted) {
      candidate <- theta
      candidate[free] <- theta[free] + step * direction
      candidate[n_profiles + seq_len(n_dispersion)] <-
        pmax(candidate[n_profiles + seq_len(n_dispersion)], floor)
      candidate_value <- objective(candidate)
      # Rounding alone can lower the objective by a hair at the maximum; such
      # a step is accepted rather than halved forty times.
      accepted <- is.finite(candidate_value) &&
        candidate_value >= value_now - 1e-12 * (1 + abs(value_now))
      if (!accepted) step <- step / 2
    }
    if (!accepted) break
    theta <- candidate
    value_now <- candidate_value
    iteration <- iteration + 1L
  }
  .latents_poisson_limit(unpack(theta), y, weight, shared)
}

#' Put a negative-binomial dispersion on its boundary when the data ask for it
#'
#' The likelihood flattens as the dispersion goes to zero, so Newton steps
#' stop short of the boundary rather than reaching it. At alpha = 0 the score
#' of the dispersion is `sum w [(y - mu)^2 - y] / 2` (the overdispersion score
#' test); when it is not positive the maximum is on the boundary (the Poisson
#' limit, Karush-Kuhn-Tucker), so the dispersion is set to the floor and the
#' mean to its Poisson maximum, the weighted mean count.
#'
#' A non-positive score at zero makes the boundary a local maximum only. For
#' one profile's own dispersion it is also the global one (the weighted
#' Anscombe condition), but a dispersion shared by several profiles sums
#' their profile likelihoods, which can be bimodal: an overdispersed profile
#' and an under-dispersed one leave the floor a local maximum below an
#' interior one. So, as in the mixture-regression M-step (review 2026-10-26,
#' MR-F4), a dispersion moves to the floor only when that does not lower its
#' objective -- the profile's own, or the sum over profiles when shared
#' (review 2026-10-26 round 2, C2-1).
#'
#' @param point A list with `means` and `dispersion`, one value per profile.
#' @param y Observed counts; `weight` their n x C posterior weights.
#' @param shared Whether one dispersion is shared by every profile.
#' @return `point`, with boundary dispersions on the floor.
#' @noRd
.latents_poisson_limit <- function(point, y, weight, shared) {
  poisson_means <- colSums(weight * y) / pmax(colSums(weight), .Machine$double.xmin)
  score_at_zero <- colSums(weight * (outer(y, poisson_means, "-")^2 - y)) / 2
  boundary <- if (shared) rep(sum(score_at_zero) <= 0, length(poisson_means)) else
    score_at_zero <= 0
  if (!any(boundary)) return(point)
  candidate <- point
  candidate$dispersion[boundary] <- .latents_min_dispersion
  candidate$means[boundary] <- pmax(poisson_means[boundary], 1e-10)
  objective <- function(at) {
    by_profile <- colSums(weight * vapply(seq_along(at$means), function(profile) {
      stats::dnbinom(y, size = 1 / at$dispersion[profile], mu = at$means[profile],
                     log = TRUE)
    }, numeric(length(y))))
    if (shared) rep(sum(by_profile), length(by_profile)) else by_profile
  }
  reached <- objective(point)
  keep <- boundary & objective(candidate) - reached >= -1e-12 * (1 + abs(reached))
  point$dispersion[keep] <- candidate$dispersion[keep]
  point$means[keep] <- candidate$means[keep]
  point
}

#' Warn when a negative-binomial dispersion is on its boundary
#' @param dispersion The fitted dispersion matrix, or `NULL`.
#' @return `NULL`, invisibly; a `latents_boundary` warning when any
#'   dispersion is at the floor.
#' @noRd
.latents_warn_poisson_limit <- function(dispersion) {
  if (length(dispersion) == 0L ||
      !any(dispersion <= .latents_min_dispersion * (1 + 1e-6))) {
    return(invisible(NULL))
  }
  warning(warningCondition(paste(
    "A negative-binomial dispersion is estimated at zero: those counts show no",
    "overdispersion within the profile, which is the Poisson limit. This is a",
    "boundary fit; consider `count_model = \"poisson\"`."),
    class = "latents_boundary", call = NULL))
  invisible(NULL)
}

#' Hessian of a negative-binomial indicator's expected log likelihood
#'
#' On the log means and log dispersions, from the closed-form second
#' derivatives of the NB2 log density (r = 1 / alpha):
#' d2/dlog mu2 = -r mu (r + y) / (r + mu)^2,
#' d2/dlog mu dlog alpha = -r mu (y - mu) / (r + mu)^2,
#' d2/dlog alpha2 = r D + r^2 dD/dr, with
#' D = digamma(y + r) - digamma(r) + log(r / (r + mu)) + (mu - y) / (r + mu) and
#' dD/dr = trigamma(y + r) - trigamma(r) + 1 / r - 1 / (r + mu) -
#' (mu - y) / (r + mu)^2.
#'
#' @param point A list with `means` and `dispersion`, one value per profile.
#' @param y Observed counts; `weight` their n x C posterior weights.
#' @param shared Whether one dispersion is shared by every profile.
#' @return A square matrix over the log means, then the log dispersion(s).
#' @noRd
.latents_negative_binomial_hessian <- function(point, y, weight, shared) {
  n_profiles <- ncol(weight)
  dispersion_derivatives <- .latents_negative_binomial_dispersion_derivatives(
    y, point$means, point$dispersion)
  terms <- lapply(seq_len(n_profiles), function(profile) {
    mu <- point$means[profile]
    r <- 1 / point$dispersion[profile]
    w <- weight[, profile]
    spread <- (r + mu)^2
    c(mean_mean = sum(w * -r * mu * (r + y) / spread),
      mean_dispersion = sum(w * -r * mu * (y - mu) / spread),
      dispersion_dispersion = sum(w * dispersion_derivatives$curvature[, profile]))
  })
  n_dispersion <- if (shared) 1L else n_profiles
  hessian <- matrix(0, n_profiles + n_dispersion, n_profiles + n_dispersion)
  invisible(lapply(seq_len(n_profiles), function(profile) {
    dispersion_at <- n_profiles + if (shared) 1L else profile
    part <- terms[[profile]]
    hessian[profile, profile] <<- part[["mean_mean"]]
    hessian[profile, dispersion_at] <<- part[["mean_dispersion"]]
    hessian[dispersion_at, profile] <<- part[["mean_dispersion"]]
    hessian[dispersion_at, dispersion_at] <<- hessian[dispersion_at, dispersion_at] +
      part[["dispersion_dispersion"]]
  }))
  hessian
}
