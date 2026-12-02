# Occasion-specific residual variances in growth mixture models:
# mixture_regression(random =, variance = "occasion" | "occasion_by_class").
# Within class k, person i's outcomes have covariance
#   V_ik = Z_i G_k Z_i' + D_ik,   D_ik = diag(sigma^2_{t(ij), k}),
# with t(ij) the occasion of observation j: a distinct value of the time
# column. Under "occasion" the variances are shared by the classes (Mplus's
# default for a growth mixture, Muthen and Shedden 1999); under
# "occasion_by_class" each class has its own. D is diagonal but not a
# multiple of the identity, so the per-person cross-products of the
# uncorrelated engine do not apply: the likelihood is evaluated on the dense
# path (growth-mixture-correlated.R), one factorization per pattern of
# occasions and random design, and EM's M-step reads the rows directly.

#' Whether a growth specification has occasion-specific residual variances
#' @noRd
.growth_is_occasion <- function(spec) {
  isTRUE(spec$variance %in% c("occasion", "occasion_by_class"))
}

#' Whether a growth specification is evaluated on the dense path
#'
#' Correlated residuals and occasion-specific residual variances both make
#' the residual covariance something other than a multiple of the identity.
#' @noRd
.growth_is_dense <- function(spec) {
  .growth_is_correlated(spec) || .growth_is_occasion(spec)
}

#' Resolve and check the time column whose values are the occasions
#'
#' By default the first numeric variable of `random`, or else of the
#' formula's predictors, as for a residual process.
#'
#' @param variance `"occasion"` or `"occasion_by_class"`.
#' @param residual_correlation The residual process, which must be `"none"`.
#' @param residual_time The caller's time column, or `NULL`.
#' @param random,formula,data As given to [mixture_regression()].
#' @return The column name; raises `latents_bad_argument`.
#' @noRd
.growth_occasion_time <- function(variance, residual_correlation, residual_time,
                                  random, formula, data) {
  bad <- function(message) {
    stop(errorCondition(message, class = "latents_bad_argument", call = NULL))
  }
  if (is.null(random)) {
    bad(sprintf(paste(
      "`variance = \"%s\"` gives each occasion its own residual variance in a",
      "growth mixture: give `random` as well (with `id` and",
      "`class_level = \"group\"`)."), variance))
  }
  if (!identical(residual_correlation, "none")) {
    bad(sprintf(paste(
      "`variance = \"%s\"` is not combined with `residual_correlation`: occasion",
      "variances beside a residual process are not supported."), variance))
  }
  if (is.null(residual_time)) {
    candidates <- unique(c(all.vars(random), all.vars(formula[[3L]])))
    candidates <- intersect(candidates, names(data))
    numeric_ones <- candidates[vapply(candidates, function(v) is.numeric(data[[v]]),
                                      logical(1))]
    if (length(numeric_ones) == 0L) {
      bad(sprintf(paste(
        "`variance = \"%s\"` needs the time of each observation, whose values are",
        "the occasions: name it with `residual_time`."), variance))
    }
    residual_time <- numeric_ones[1L]
  }
  if (!is.character(residual_time) || length(residual_time) != 1L ||
      !residual_time %in% names(data) || !is.numeric(data[[residual_time]])) {
    bad("`residual_time` must name a numeric column of `data`.")
  }
  residual_time
}

#' Attach the occasions to a growth specification
#'
#' The occasions are the distinct values of the time column on the fitted
#' rows, in increasing order. Each must be observed on at least a tenth of
#' the persons of positive weight, and on at least two (Mplus's default
#' minimum coverage, `COVERAGE = .10`): a time measured almost continuously
#' has occasions seen on one person each, whose variances the data cannot
#' estimate, and is refused.
#'
#' @param spec The growth specification (before standardization).
#' @param data The data frame given to the fit.
#' @param occasion_time The time column.
#' @return `spec` with `occasion_time`, `occasion_levels`, `occasion_index`
#'   (one per row) and the time column in `model_data`; raises
#'   `latents_bad_data`.
#' @noRd
.growth_occasion_spec <- function(spec, data, occasion_time) {
  times <- data[[occasion_time]][spec$kept_rows]
  if (anyNA(times) || any(!is.finite(times))) {
    stop(errorCondition(sprintf(
      "The occasion column `%s` must be finite on every fitted row.", occasion_time),
      class = "latents_bad_data", call = NULL))
  }
  levels <- sort(unique(times))
  index <- match(times, levels)
  carrying <- (spec$row_weights %||% rep(1, spec$n)) > 0
  n_persons <- sum((spec$sampling_weights %||% rep(1, spec$n_groups)) > 0)
  # Persons observed at each occasion, counting a person once.
  seen <- unique(data.frame(person = spec$group_index[carrying],
                            occasion = index[carrying]))
  coverage <- tabulate(seen$occasion, length(levels))
  needed <- max(2, 0.1 * n_persons)
  if (any(coverage < needed)) {
    sparse <- levels[coverage < needed]
    stop(errorCondition(sprintf(paste(
      "Occasion-specific residual variances need each occasion (a distinct",
      "value of `%s`) observed on at least a tenth of the persons and on at",
      "least two; %d of the %d values %s fewer (for example %s). Round the",
      "times to their occasions, or use `variance = \"varying\"` or",
      "`\"equal\"`."), occasion_time, length(sparse), length(levels),
      if (length(sparse) == 1L) "has" else "have",
      paste(format(utils::head(sparse, 3L)), collapse = ", ")),
      class = "latents_bad_data", call = NULL))
  }
  spec$occasion_time <- occasion_time
  spec$occasion_levels <- levels
  spec$occasion_index <- index
  spec$model_data[[occasion_time]] <- times
  spec
}

#' Number of occasions of a growth specification
#' @noRd
.growth_n_occasions <- function(spec) length(spec$occasion_levels)

#' Labels of the occasions: the time column and its value, `"wave=2"`
#' @noRd
.growth_occasion_labels <- function(spec) {
  sprintf("%s=%s", spec$occasion_time, format(spec$occasion_levels, trim = TRUE))
}

#' Names of the residual-variance coordinates of the estimation vector
#'
#' Log residual standard deviations: one shared, one per class, one per
#' occasion (`"log_sigma.occasion_2"`), or one per class and occasion
#' (`"log_sigma.class_1.occasion_2"`, occasions within classes).
#' @noRd
.growth_residual_names <- function(spec) {
  classes <- paste0("class_", seq_len(spec$n_classes))
  occasions <- seq_len(.growth_n_occasions(spec))
  switch(spec$variance,
         equal = "log_sigma.shared",
         varying = sprintf("log_sigma.%s", classes),
         occasion = sprintf("log_sigma.occasion_%d", occasions),
         occasion_by_class = as.vector(outer(occasions, classes, function(t, k) {
           sprintf("log_sigma.%s.occasion_%d", k, t)
         })))
}

#' The residual-variance coordinates of a parameter list
#' @noRd
.growth_pack_residual <- function(spec, params) {
  if (!.growth_is_occasion(spec)) {
    sigma <- 0.5 * log(params$sigma2)
    return(if (identical(spec$variance, "equal")) sigma[1L] else sigma)
  }
  sigma <- 0.5 * log(params$occasion_variance)
  if (identical(spec$variance, "occasion")) sigma[, 1L] else as.vector(sigma)
}

#' Set the residual variances of a parameter list from their coordinates
#' @param values The log standard deviations, as `.growth_pack_residual()`.
#' @noRd
.growth_unpack_residual <- function(spec, params, values) {
  if (!.growth_is_occasion(spec)) {
    params$sigma2 <- rep_len(exp(2 * values), spec$n_classes)
    return(params)
  }
  params$occasion_variance <- matrix(exp(2 * values), .growth_n_occasions(spec),
                                     spec$n_classes)
  params
}

#' The residual variance in words, for print()
#' @noRd
.growth_residual_description <- function(spec) {
  switch(spec$variance,
         equal = "shared",
         varying = "by class",
         occasion = sprintf("by occasion of `%s` (%d), shared by the classes",
                            spec$occasion_time, .growth_n_occasions(spec)),
         occasion_by_class = sprintf("by occasion of `%s` (%d) and class",
                                     spec$occasion_time, .growth_n_occasions(spec)))
}

#' Number of residual-variance coordinates
#' @noRd
.growth_n_residual <- function(spec) length(.growth_residual_names(spec))

#' Every residual variance of a parameter list, for floor checks
#' @noRd
.growth_residual_values <- function(params) {
  as.vector(params$occasion_variance %||% params$sigma2)
}

#' The residual covariance of one class on one dense pattern
#'
#' The class's residual variance times the identity, or the diagonal of its
#' occasion variances at the pattern's occasions.
#' @param spec The growth specification.
#' @param params The parameter list.
#' @param pattern A dense pattern (`.growth_dense_patterns()`).
#' @param k The class.
#' @return A square diagonal matrix.
#' @noRd
.growth_residual_block <- function(spec, params, pattern, k) {
  if (.growth_is_occasion(spec)) {
    values <- params$occasion_variance[pattern$occasions, k]
    return(diag(values, length(values)))
  }
  diag(params$sigma2[k], nrow(pattern$random))
}

#' Starting occasion variances from a start's class residual variances
#'
#' Every occasion starts at its class's (halved) residual variance, or at
#' their mean when the classes share the occasion variances.
#' @param spec The growth specification.
#' @param params A start with class residual variances `sigma2`.
#' @return `params` with `occasion_variance` and without `sigma2`.
#' @noRd
.growth_occasion_start <- function(spec, params) {
  values <- params$sigma2
  if (identical(spec$variance, "occasion")) values <- rep(mean(values), spec$n_classes)
  params$occasion_variance <- matrix(rep(values, each = .growth_n_occasions(spec)),
                                     .growth_n_occasions(spec), spec$n_classes)
  params$sigma2 <- NULL
  params
}

#' The specification the starts of an occasion-variance fit are built on
#'
#' The starts come from the model without random effects (a regression
#' mixture), which has no occasion variances: they are built with one
#' variance shared by the classes (`"occasion"`) or one per class
#' (`"occasion_by_class"`). Any other specification is returned unchanged.
#' @noRd
.growth_seed_spec <- function(spec) {
  if (!.growth_is_occasion(spec)) return(spec)
  spec$variance <- if (identical(spec$variance, "occasion")) "equal" else "varying"
  spec
}

#' M-step of the growth mixture with occasion-specific residual variances
#'
#' One conditional maximization each, as `.growth_maximization()`: the
#' regression coefficients given the variances (weighted least squares, each
#' row weighted by its person's posterior over its occasion variance), then
#' each occasion's variance from the expected squared residuals of its rows,
#' `E(y - X beta - Z b)^2 = (y - X beta - Z m)^2 + z' S z`, then the
#' random-effect covariances and class shares. Rows are read directly, so no
#' cross-product is differenced.
#'
#' @param spec,stats,params,expectation As `.growth_maximization()`; the
#'   expectation is the dense one.
#' @return The updated parameter list.
#' @noRd
.growth_occasion_maximization <- function(spec, stats, params, expectation) {
  n_classes <- spec$n_classes
  n_random <- ncol(spec$random_design)
  raw <- stats$raw
  design <- raw$design
  random <- raw$random
  person <- spec$group_index
  occasion <- spec$occasion_index
  n_occasions <- .growth_n_occasions(spec)
  tau <- expectation$tau
  row_tau <- tau[person, , drop = FALSE]
  random_part <- function(k) {
    rowSums(random * expectation$means[[k]][person, , drop = FALSE])
  }
  blocks <- lapply(seq_len(n_classes), function(k) {
    weight <- row_tau[, k] / params$occasion_variance[occasion, k]
    target <- raw$y - random_part(k)
    list(gram = crossprod(design * weight, design),
         right = as.vector(crossprod(design, weight * target)))
  })
  params <- .growth_solve_coefficients(spec, params, blocks)
  patterns <- .growth_person_patterns(spec, stats)
  # Each row's z z', flattened like the posterior covariances (column-major).
  row_outer <- random[, rep(seq_len(n_random), n_random), drop = FALSE] *
    random[, rep(seq_len(n_random), each = n_random), drop = FALSE]
  expected <- vapply(seq_len(n_classes), function(k) {
    residual <- raw$y - as.vector(design %*% .growth_coefficients(params, k)) -
      random_part(k)
    covariance_flat <- matrix(expectation$covariances[[k]], n_random^2)
    trace <- rowSums(row_outer * t(covariance_flat[, patterns[person], drop = FALSE]))
    residual^2 + trace
  }, numeric(length(raw$y))) |> matrix(length(raw$y), n_classes)
  numerator <- rowsum(expected * row_tau, occasion, reorder = TRUE)
  denominator <- rowsum(row_tau, occasion, reorder = TRUE)
  stopifnot("every occasion has fitted rows" = nrow(numerator) == n_occasions)
  variance <- if (identical(spec$variance, "occasion")) {
    matrix(rowSums(numerator) / rowSums(denominator), n_occasions, n_classes)
  } else numerator / pmax(denominator, .Machine$double.xmin)
  params$occasion_variance <- matrix(pmax(variance, spec$min_variance),
                                     n_occasions, n_classes)
  .growth_update_random(spec, params, expectation, tau, patterns)
}

#' Check that random-effect and occasion variances can be separated
#'
#' As `.growth_check_covariance_design()`: every free random covariance entry
#' multiplies the symmetric product of two random design columns, and each
#' occasion's residual variance the indicator of that occasion's diagonal
#' entries. Persons with the same occasions and random design share a block.
#' Two occasions with a random intercept and slope, for example, give three
#' distinct entries for five components and are refused.
#'
#' @param spec A growth specification in standardized coordinates.
#' @return `NULL`, invisibly; raises `latents_not_identified`.
#' @noRd
.growth_check_occasion_design <- function(spec) {
  carrying <- (spec$row_weights %||% rep(1, spec$n)) > 0
  rows <- split(which(carrying), spec$group_index[carrying])
  keys <- vapply(rows, function(i) {
    paste(c(spec$occasion_index[i], sprintf("%a", spec$random_design[i, ])),
          collapse = ":")
  }, character(1))
  rows <- rows[!duplicated(keys)]
  q <- ncol(spec$random_design)
  n_occasions <- .growth_n_occasions(spec)
  free <- which(if (isTRUE(spec$random_diagonal)) diag(TRUE, q) else
    upper.tri(matrix(FALSE, q, q), diag = TRUE), arr.ind = TRUE)
  blocks <- lapply(rows, function(i) {
    z <- spec$random_design[i, , drop = FALSE]
    occasion <- spec$occasion_index[i]
    pairs <- which(upper.tri(matrix(FALSE, nrow(z), nrow(z)), diag = TRUE),
                   arr.ind = TRUE)
    random <- vapply(seq_len(nrow(free)), function(j) {
      a <- free[j, 1L]
      b <- free[j, 2L]
      product <- z[pairs[, 1L], a] * z[pairs[, 2L], b]
      if (a != b) product <- product + z[pairs[, 1L], b] * z[pairs[, 2L], a]
      product
    }, numeric(nrow(pairs))) |> matrix(nrow(pairs), nrow(free))
    residual <- vapply(seq_len(n_occasions), function(t) {
      as.numeric(pairs[, 1L] == pairs[, 2L] & occasion[pairs[, 1L]] == t)
    }, numeric(nrow(pairs))) |> matrix(nrow(pairs), n_occasions)
    cbind(random, residual)
  })
  design <- do.call(rbind, blocks)
  scales <- sqrt(colSums(design^2))
  rank <- qr(sweep(design, 2L, pmax(scales, .Machine$double.xmin), "/"),
             tol = 1e-10)$rank
  if (rank < ncol(design)) {
    stop(errorCondition(sprintf(paste(
      "The observed occasions and random-effects designs identify only %d of %d",
      "covariance components. Random-effect variances and the %d occasion",
      "variances cannot be separated; simplify `random` or its covariance, or",
      "use `variance = \"equal\"`."),
      rank, ncol(design), n_occasions), class = "latents_not_identified", call = NULL))
  }
  invisible(NULL)
}

#' Residual variances of a growth fit by occasion, one row per occasion
#'
#' (and class, when each class has its own): the variance with its
#' delta-method standard error and an interval formed on the log scale.
#' @param x A `latents_growth_mixture` fit with occasion-specific variances.
#' @param level Confidence level.
#' @param inference The resolved inference.
#' @return A data frame: `class` (`"all"` when shared), `occasion`, the time
#'   column, `n_observations`, `estimate`, `std_error`, `conf_low`,
#'   `conf_high` and `boundary`.
#' @noRd
.growth_residual_variance_table <- function(x, level, inference) {
  spec <- x$spec
  template <- x$params
  n_occasions <- .growth_n_occasions(spec)
  shared <- identical(spec$variance, "occasion")
  classes <- if (shared) 1L else seq_len(spec$n_classes)
  carrying <- (spec$row_weights %||% rep(1, spec$n)) > 0
  counts <- tabulate(spec$occasion_index[carrying], n_occasions)
  names_theta <- .growth_residual_names(spec)
  rows <- do.call(rbind, lapply(classes, function(k) {
    estimates <- do.call(rbind, lapply(seq_len(n_occasions), function(t) {
      .growth_delta_table(inference, function(v) {
        .growth_unpack(spec, v, template)$occasion_variance[t, k]
      }, "log", level)
    }))
    out <- data.frame(class = if (shared) "all" else sprintf("class_%d", k),
                      occasion = seq_len(n_occasions), time = spec$occasion_levels,
                      n_observations = counts, estimates, stringsAsFactors = FALSE)
    out$boundary <- names_theta[(k - 1L) * n_occasions + seq_len(n_occasions)] %in%
      (x$residual_boundary %||% character())
    out
  }))
  rows[rows$boundary, c("std_error", "conf_low", "conf_high")] <- NA_real_
  names(rows)[names(rows) == "time"] <- spec$occasion_time
  rownames(rows) <- NULL
  rows
}

#' The occasions of new rows, by the fitted occasions
#' @param spec The fitted growth specification.
#' @param newdata The new rows.
#' @return The occasion index of every row; raises `latents_bad_data` for a
#'   missing column or a time that is not a fitted occasion.
#' @noRd
.growth_occasion_newdata <- function(spec, newdata) {
  times <- newdata[[spec$occasion_time]]
  index <- if (is.null(times)) NULL else match(times, spec$occasion_levels)
  if (is.null(index) || anyNA(index)) {
    stop(errorCondition(sprintf(paste(
      "`newdata` needs the occasion column `%s`, with every value one of the",
      "fitted occasions (%s)."), spec$occasion_time,
      paste(format(spec$occasion_levels, trim = TRUE), collapse = ", ")),
      class = "latents_bad_data", call = NULL))
  }
  index
}
