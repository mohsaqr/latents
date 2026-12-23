# Non-normal within-profile distributions for lpa(): mixtures of multivariate t
# distributions (Peel & McLachlan 2000) and of multivariate skew-normal
# distributions (Cabral, Lachos & Prates 2012), and of multivariate skew-t
# distributions (the same, with a gamma scale variable), reached through
# `distribution`.
# The normal engine is not touched: `distribution = "normal"` never enters this
# file.

#' The distributions `lpa()` names, and the ones it fits
#' @return A character vector.
#' @noRd
.lpa_distribution_choices <- function() c("normal", "t", "skew_normal", "skew_t")

#' Log density of a multivariate t distribution
#'
#' @param y Numeric matrix, one row per observation.
#' @param mean Location vector.
#' @param scale Positive definite scale matrix.
#' @param df Degrees of freedom, positive; `Inf` gives the normal density, the
#'   limit of the t density.
#' @return A list with `log_density` and the squared Mahalanobis distances
#'   `distance`, one value per row of `y`.
#' @noRd
.lpa_t_log_density <- function(y, mean, scale, df) {
  stopifnot("`y` must be a numeric matrix" = is.matrix(y) && is.numeric(y),
            "`mean` must have one value per column of `y`" = length(mean) == ncol(y),
            "`df` must be a single positive number" =
              length(df) == 1L && !is.na(df) && df > 0)
  root <- chol(scale)
  centred <- t(y) - mean
  distance <- colSums(backsolve(root, centred, transpose = TRUE)^2)
  list(log_density = .lpa_t_kernel(distance, sum(log(diag(root))), df, ncol(y)),
       distance = distance)
}

#' Log density of a multivariate t distribution from its distances
#'
#' @param distance Squared Mahalanobis distances.
#' @param log_root Half the log determinant of the scale matrix.
#' @param df Degrees of freedom; `Inf` gives the normal density.
#' @param p Number of indicators.
#' @return The log densities.
#' @noRd
.lpa_t_kernel <- function(distance, log_root, df, p) {
  if (is.infinite(df)) return(-(p / 2) * log(2 * pi) - log_root - distance / 2)
  lgamma((df + p) / 2) - lgamma(df / 2) - (p / 2) * log(df * pi) - log_root -
    ((df + p) / 2) * log1p(distance / df)
}

#' E step of a t mixture
#'
#' @param y Data matrix.
#' @param parameters List with `proportions`, `means` (profiles in rows),
#'   `scales` (list of matrices) and `df` (one per profile).
#' @return A list with the posteriors, the scale-mixture weights
#'   `u = (df + p) / (df + distance)` (1 for a profile with infinite degrees
#'   of freedom) and the log likelihood.
#' @noRd
.lpa_t_e_step <- function(y, parameters) {
  p <- ncol(y)
  profiles <- seq_along(parameters$proportions)
  parts <- lapply(profiles, function(k) {
    .lpa_t_log_density(y, parameters$means[k, ], parameters$scales[[k]],
                       parameters$df[[k]])
  })
  joint <- vapply(profiles, function(k) {
    log(parameters$proportions[[k]]) + parts[[k]]$log_density
  }, numeric(nrow(y)))
  dim(joint) <- c(nrow(y), length(profiles))
  # log-sum-exp across profiles
  top <- apply(joint, 1L, max)
  row_log <- top + log(rowSums(exp(joint - top)))
  weights <- vapply(profiles, function(k) {
    if (is.infinite(parameters$df[[k]])) return(rep(1, nrow(y)))
    (parameters$df[[k]] + p) / (parameters$df[[k]] + parts[[k]]$distance)
  }, numeric(nrow(y)))
  dim(weights) <- dim(joint)
  list(posteriors = exp(joint - row_log), weights = weights,
       log_likelihood = sum(row_log))
}

#' Degrees-of-freedom update of a t mixture
#'
#' The root of Peel & McLachlan's (2000) equation
#' `log(v/2) - digamma(v/2) + 1 + mean(log u - u) + digamma((v0+p)/2) -
#' log((v0+p)/2) = 0`, whose left side decreases in `v`, so a sign at a bound
#' puts the estimate on that bound.
#'
#' @param constant The posterior-weighted mean of `log u - u`, plus the
#'   correction `digamma((v0 + p) / 2) - log((v0 + p) / 2)`.
#' @param bounds Lower and upper bound of the degrees of freedom.
#' @return The updated degrees of freedom.
#' @noRd
.lpa_t_update_df <- function(constant, bounds) {
  equation <- function(df) log(df / 2) - digamma(df / 2) + 1 + constant
  if (equation(bounds[[2L]]) >= 0) return(bounds[[2L]])
  if (equation(bounds[[1L]]) <= 0) return(bounds[[1L]])
  stats::uniroot(equation, bounds, tol = 1e-12)$root
}

#' Degrees of freedom of a t mixture that maximise its log likelihood
#'
#' The ECME step of Liu and Rubin (1994), taken after the EM update of
#' `.lpa_t_m_step()`: the EM update of the degrees of freedom moves slowly
#' where the likelihood is flat in them (a profile without heavy tails takes
#' thousands of iterations to reach the upper bound).
#'
#' @param y Data matrix.
#' @param parameters The parameters after the M step.
#' @param design The model design.
#' @return The degrees of freedom, one per profile.
#' @noRd
.lpa_t_ecme_df <- function(y, parameters, design) {
  p <- ncol(y)
  parts <- lapply(seq_along(parameters$proportions), function(k) {
    root <- chol(parameters$scales[[k]])
    list(distance = colSums(backsolve(root, t(y) - parameters$means[k, ], transpose = TRUE)^2),
         log_root = sum(log(diag(root))))
  })
  .lpa_df_search(function(k, df) .lpa_t_kernel(parts[[k]]$distance, parts[[k]]$log_root, df, p),
                 parameters, design, nrow(y))
}

#' A squared extrapolation of three successive EM iterates
#'
#' SQUAREM (Varadhan and Roland 2008, scheme S3): with `r = second - first` and
#' `v = (third - second) - r`, the point `first - 2 a r + a^2 v` at the step
#' length `a = -|r| / |v|`. The caller keeps it only when it is a valid
#' parameter set with a higher log likelihood than `third`, so the likelihood
#' rises at every iteration as in plain EM. Infinite degrees of freedom stay;
#' finite ones are kept inside their bounds.
#'
#' @param first,second,third Parameter lists of three successive iterates.
#' @param design The model design.
#' @return A parameter list, or `NULL` when there is no step to lengthen.
#' @noRd
.lpa_squarem <- function(first, second, third, design) {
  free_df <- is.null(design$df_fixed) && !is.null(third$df) && all(is.finite(third$df)) &&
    all(is.finite(first$df))
  names_used <- intersect(c("proportions", "means", "skews", "scales", if (free_df) "df"),
                          names(third))
  flat <- function(parameters) unlist(parameters[names_used], use.names = FALSE)
  r <- flat(second) - flat(first)
  v <- flat(third) - flat(second) - r
  size <- sqrt(sum(v^2))
  if (!is.finite(size) || size <= 0) return(NULL)
  a <- -sqrt(sum(r^2)) / size
  # A step of -1 is the third iterate itself.
  if (!is.finite(a) || a >= -1) return(NULL)
  ahead <- function(x0, x1, x2) x0 - 2 * a * (x1 - x0) + a^2 * (x2 - 2 * x1 + x0)
  candidate <- third
  candidate[setdiff(names_used, "scales")] <- Map(ahead, first[setdiff(names_used, "scales")],
                                                  second[setdiff(names_used, "scales")],
                                                  third[setdiff(names_used, "scales")])
  candidate$scales <- Map(ahead, first$scales, second$scales, third$scales)
  if (free_df) {
    candidate$df <- pmin(pmax(candidate$df, design$df_bounds[[1L]]), design$df_bounds[[2L]])
  }
  if (!all(is.finite(unlist(candidate[names_used]))) || any(candidate$proportions <= 0)) {
    return(NULL)
  }
  candidate
}

#' M step of a t mixture
#'
#' @param y Data matrix.
#' @param e The E step.
#' @param df_old Degrees of freedom the E step used.
#' @param design List with `variance_model`, `covariance_model`, `df_model`,
#'   `df_bounds`, and `df_fixed` (`NULL` when estimated).
#' @return The updated parameter list.
#' @noRd
.lpa_t_m_step <- function(y, e, df_old, design) {
  n <- nrow(y)
  p <- ncol(y)
  profiles <- seq_len(ncol(e$posteriors))
  sizes <- colSums(e$posteriors)
  joint_weights <- e$posteriors * e$weights
  means <- t(vapply(profiles, function(k) {
    colSums(joint_weights[, k] * y) / sum(joint_weights[, k])
  }, numeric(p)))
  dim(means) <- c(length(profiles), p)
  scatter <- lapply(profiles, function(k) {
    crossprod(sqrt(joint_weights[, k]) * t(t(y) - means[k, ]))
  })
  scales <- if (identical(design$variance_model, "equal")) {
    rep(list(Reduce(`+`, scatter) / n), length(profiles))
  } else {
    Map(function(matrix, size) matrix / size, scatter, sizes)
  }
  if (identical(design$covariance_model, "diagonal")) {
    scales <- lapply(scales, function(matrix) diag(diag(matrix), p))
  }
  # A profile at the normal limit (infinite degrees of freedom) stays there.
  df <- design$df_fixed %||% if (all(is.infinite(df_old))) df_old else {
    # E[log U | y] = log u + digamma((v0 + p) / 2) - log((v0 + p) / 2)
    correction <- digamma((df_old + p) / 2) - log((df_old + p) / 2)
    weighted <- colSums(e$posteriors * (log(e$weights) - e$weights))
    if (identical(design$df_model, "equal")) {
      rep(.lpa_t_update_df(sum(weighted + sizes * correction) / n, design$df_bounds),
          length(profiles))
    } else {
      vapply(profiles, function(k) {
        if (is.infinite(df_old[[k]])) return(Inf)
        .lpa_t_update_df(weighted[[k]] / sizes[[k]] + correction[[k]], design$df_bounds)
      }, numeric(1))
    }
  }
  list(proportions = sizes / n, means = means, scales = scales, df = df)
}

#' Scale matrices of skewed profiles held at their lower bound
#'
#' The scale matrix of a skew-normal or skew-t profile can run to a singular
#' one: the profile then ends on a hard edge, the half-normal limit of an
#' infinite shape parameter (Azzalini and Capitanio 2014). The
#' likelihood stays finite there and has no maximum short of it, and the
#' steps of EM shrink with the scale, so the limit is approached without
#' being reached. The variances of a diagonal scale matrix, or the
#' eigenvalues of a full one, are kept at or above `design$min_variance`,
#' which is the exact conditional M step under that bound, as for the
#' covariance matrices of normal profiles; `.lpa_t_em()` ends a run whose
#' scale is on the bound and reports it as a boundary fit. A matrix inside the
#' bound is returned as it is.
#'
#' @param scales List of scale matrices, one per profile.
#' @param design The model design; without `min_variance` nothing is bounded.
#' @return The list of bounded scale matrices.
#' @noRd
.lpa_bound_scales <- function(scales, design) {
  bound <- design$min_variance
  if (is.null(bound)) return(scales)
  lapply(scales, function(scale) {
    if (!all(is.finite(scale))) return(scale)
    if (identical(design$covariance_model, "diagonal")) {
      if (all(diag(scale) >= bound)) return(scale)
      return(diag(pmax(diag(scale), bound), nrow(scale)))
    }
    if (min(eigen(scale, symmetric = TRUE, only.values = TRUE)$values) >= bound) return(scale)
    .multilpa_bound_covariance(scale, bound)
  })
}

#' Whether a scale matrix of a skewed profile is at its lower bound
#'
#' @param scales List of scale matrices.
#' @param min_variance The lower bound of their eigenvalues.
#' @return `TRUE` or `FALSE`.
#' @noRd
.lpa_scales_at_bound <- function(scales, min_variance) {
  any(vapply(scales, function(scale) {
    min(eigen(scale, symmetric = TRUE, only.values = TRUE)$values) <=
      min_variance * (1 + 1e-8)
  }, logical(1)))
}

#' EM for a t mixture from one starting partition
#'
#' @param y Data matrix.
#' @param partition Integer starting assignment, one value per row.
#' @param design The model design (see `.lpa_t_m_step()`), with `max_iter`,
#'   `tol` and `min_variance`.
#' @param reversed Skew-normal only: the profiles whose starting skew is
#'   reversed (see `.lpa_sn_start()`).
#' @param start A parameter list to start from in place of `partition`.
#' @return A list with the parameters, posteriors, log likelihood, iteration
#'   count, `converged`, `boundary` (a scale matrix of a skewed profile at
#'   `min_variance`), and `failed` with a reason when the start was dropped.
#' @noRd
.lpa_t_em <- function(y, partition, design, reversed = rep(FALSE, design$n_profiles),
                      start = NULL) {
  n_profiles <- design$n_profiles
  failed <- function(reason) list(failed = reason, log_likelihood = -Inf,
                                  converged = FALSE, boundary = NA, iterations = 0L)
  # The scale matrices of skewed profiles are held at `min_variance` by their
  # M steps (`.lpa_bound_scales()`), so one on the bound is a valid value; a t
  # profile has no such bound and a start that runs to a singular scale is
  # dropped.
  skewed <- design$distribution %in% c("skew_normal", "skew_t")
  usable <- function(parameters) {
    all(parameters$proportions * nrow(y) > 1) &&
      all(vapply(parameters$scales, function(scale) {
        if (!all(is.finite(scale))) return(FALSE)
        values <- eigen(scale, symmetric = TRUE, only.values = TRUE)$values
        if (skewed) return(all(values >= design$min_variance * (1 - 1e-8)))
        all(diag(scale) > design$min_variance) && all(values > design$min_variance * 1e-4)
      }, logical(1)))
  }
  hard <- outer(partition, seq_len(n_profiles), `==`) + 0
  start_df <- design$df_fixed %||% rep(design$df_start, n_profiles)
  engine <- switch(design$distribution,
    skew_normal = list(e_step = .lpa_sn_e_step, m_step = .lpa_sn_m_step,
                       start = function() .lpa_sn_start(y, hard, design, reversed)),
    skew_t = list(e_step = .lpa_st_e_step, m_step = .lpa_st_m_step,
                  start = function() c(.lpa_sn_start(y, hard, design, reversed),
                                       list(df = start_df))),
    list(e_step = .lpa_t_e_step,
         # The EM update, then the degrees of freedom that maximise the log
         # likelihood itself given the rest (ECME).
         m_step = function(y, e, parameters, design) {
           updated <- .lpa_t_m_step(y, e, parameters$df, design)
           if (is.null(design$df_fixed) && usable(updated)) {
             updated$df <- .lpa_t_ecme_df(y, updated, design)
           }
           updated
         },
         start = function() .lpa_t_m_step(
           y, list(posteriors = hard, weights = matrix(1, nrow(y), n_profiles)),
           start_df, utils::modifyList(design, list(df_fixed = start_df)))))
  e_step <- engine$e_step
  m_step <- engine$m_step
  parameters <- start %||% engine$start()
  if (!usable(parameters)) return(failed("an empty profile or a singular scale at the start"))
  iterations <- 0L
  converged <- FALSE
  # The skew-t EM is slow along the ridge between the skews and the degrees of
  # freedom, so its steps are lengthened where that raises the likelihood. The
  # t and skew-normal fits take a squared extrapolation of every three
  # iterates (`.lpa_squarem()`), kept only when it raises the likelihood.
  accelerated <- identical(design$distribution, "skew_t")
  stride <- 1
  trail <- list()
  e <- e_step(y, parameters)
  if (!is.finite(e$log_likelihood)) return(failed("a non-finite log likelihood"))
  # A genuine loop: EM is a recursion whose length is not known in advance.
  repeat {
    # A skewed profile whose scale reached its bound: the run ends there, as a
    # boundary fit (see `.lpa_bound_scales()`).
    if (skewed && .lpa_scales_at_bound(parameters$scales, design$min_variance)) {
      converged <- TRUE
      break
    }
    if (iterations >= design$max_iter) break
    updated <- m_step(y, e, parameters, design)
    if (!usable(updated)) return(failed("an empty profile or a singular scale"))
    if (accelerated) {
      further <- .lpa_st_extrapolate(y, parameters, updated, stride, design, usable)
      updated <- further$parameters
      stride <- further$stride
    }
    reached <- e_step(y, updated)
    if (!is.finite(reached$log_likelihood)) return(failed("a non-finite log likelihood"))
    gain <- reached$log_likelihood - e$log_likelihood
    trail <- c(trail, list(parameters))
    parameters <- updated
    e <- reached
    iterations <- iterations + 1L
    if (abs(gain) < design$tol) {
      converged <- TRUE
      break
    }
    if (!accelerated && length(trail) == 2L) {
      candidate <- .lpa_squarem(trail[[1L]], trail[[2L]], parameters, design)
      # An extrapolated scale of a skewed profile is put back on its bound.
      if (skewed && !is.null(candidate)) {
        candidate$scales <- .lpa_bound_scales(candidate$scales, design)
      }
      if (!is.null(candidate) && usable(candidate)) {
        ahead <- tryCatch(e_step(y, candidate), error = function(condition) NULL)
        if (!is.null(ahead) && is.finite(ahead$log_likelihood) &&
            ahead$log_likelihood > e$log_likelihood) {
          parameters <- candidate
          e <- ahead
        }
      }
    }
    if (accelerated || length(trail) == 2L) trail <- list()
  }
  list(failed = NA_character_, parameters = parameters, posteriors = e$posteriors,
       log_likelihood = e$log_likelihood,
       iterations = iterations, converged = converged,
       boundary = skewed && .lpa_scales_at_bound(parameters$scales, design$min_variance))
}

#' Log density of a multivariate skew-normal distribution
#'
#' The distribution of `location + skew * |u| + e`, with `u` standard normal
#' and `e` normal with covariance `scale` (Azzalini & Dalla Valle 1996 in the
#' parameters of Cabral, Lachos & Prates 2012, which are also those of
#' Asparouhov & Muthen 2016): `2 * dnorm_p(y; location, scale + skew skew') *
#' pnorm(a)`, where `a = m * skew' scale^-1 (y - location)` and
#' `m^2 = 1 / (1 + skew' scale^-1 skew)`.
#'
#' @param y Numeric matrix, one row per observation.
#' @param location,skew Vectors, one value per column of `y`.
#' @param scale Positive definite matrix.
#' @return A list with `log_density`, the conditional mean `truncated_mean` of
#'   `u` before truncation and its standard deviation `m`.
#' @noRd
.lpa_sn_log_density <- function(y, location, skew, scale) {
  stopifnot("`y` must be a numeric matrix" = is.matrix(y) && is.numeric(y),
            "`location` and `skew` must have one value per column of `y`" =
              length(location) == ncol(y) && length(skew) == ncol(y))
  p <- ncol(y)
  centred <- t(y) - location
  solved_skew <- chol2inv(chol(scale)) %*% skew
  m <- 1 / sqrt(1 + sum(skew * solved_skew))
  truncated_mean <- m^2 * drop(crossprod(centred, solved_skew))
  root <- chol(scale + tcrossprod(skew))
  distance <- colSums(backsolve(root, centred, transpose = TRUE)^2)
  log_density <- log(2) - (p / 2) * log(2 * pi) - sum(log(diag(root))) - distance / 2 +
    stats::pnorm(truncated_mean / m, log.p = TRUE)
  list(log_density = log_density, truncated_mean = truncated_mean, m = m)
}

#' E step of a skew-normal mixture
#'
#' @param y Data matrix.
#' @param parameters List with `proportions`, `means` (the locations, profiles
#'   in rows), `skews` (profiles in rows) and `scales`.
#' @return A list with the posteriors, the first and second conditional
#'   moments of the truncated variable (`first`, `second`, one column per
#'   profile, not yet multiplied by the posteriors) and the log likelihood.
#' @noRd
.lpa_sn_e_step <- function(y, parameters) {
  profiles <- seq_along(parameters$proportions)
  parts <- lapply(profiles, function(k) {
    .lpa_sn_log_density(y, parameters$means[k, ], parameters$skews[k, ],
                        parameters$scales[[k]])
  })
  joint <- vapply(profiles, function(k) {
    log(parameters$proportions[[k]]) + parts[[k]]$log_density
  }, numeric(nrow(y)))
  dim(joint) <- c(nrow(y), length(profiles))
  top <- apply(joint, 1L, max)
  row_log <- top + log(rowSums(exp(joint - top)))
  # Moments of a normal(truncated_mean, m^2) truncated to the positive half line.
  moments <- lapply(parts, function(part) {
    ratio <- part$truncated_mean / part$m
    hazard <- exp(stats::dnorm(ratio, log = TRUE) - stats::pnorm(ratio, log.p = TRUE))
    list(first = part$truncated_mean + part$m * hazard,
         second = part$truncated_mean^2 + part$m^2 +
           part$m * part$truncated_mean * hazard)
  })
  collect <- function(name) {
    values <- vapply(moments, function(moment) moment[[name]], numeric(nrow(y)))
    dim(values) <- dim(joint)
    values
  }
  list(posteriors = exp(joint - row_log), first = collect("first"),
       second = collect("second"), log_likelihood = sum(row_log))
}

#' Conditional M steps of a skew-normal mixture
#'
#' Locations given the skews, skews given the new locations, scale matrices
#' given both (Cabral, Lachos & Prates 2012), so the likelihood does not fall.
#' The scale matrices stay at or above `design$min_variance`
#' (`.lpa_bound_scales()`).
#'
#' @param y Data matrix.
#' @param e The E step.
#' @param parameters The parameters the E step used.
#' @param design The model design.
#' @return The updated parameter list.
#' @noRd
.lpa_sn_m_step <- function(y, e, parameters, design) {
  n <- nrow(y)
  p <- ncol(y)
  profiles <- seq_len(ncol(e$posteriors))
  sizes <- colSums(e$posteriors)
  first <- e$posteriors * e$first
  second <- e$posteriors * e$second
  means <- t(vapply(profiles, function(k) {
    (colSums(e$posteriors[, k] * y) - parameters$skews[k, ] * sum(first[, k])) / sizes[[k]]
  }, numeric(p)))
  dim(means) <- c(length(profiles), p)
  skews <- t(vapply(profiles, function(k) {
    colSums(first[, k] * t(t(y) - means[k, ])) / sum(second[, k])
  }, numeric(p)))
  dim(skews) <- dim(means)
  scatter <- lapply(profiles, function(k) {
    centred <- t(t(y) - means[k, ])
    cross <- tcrossprod(colSums(first[, k] * centred), skews[k, ])
    crossprod(sqrt(e$posteriors[, k]) * centred) - cross - t(cross) +
      sum(second[, k]) * tcrossprod(skews[k, ])
  })
  scales <- if (identical(design$variance_model, "equal")) {
    rep(list(Reduce(`+`, scatter) / n), length(profiles))
  } else {
    Map(function(matrix, size) matrix / size, scatter, sizes)
  }
  if (identical(design$covariance_model, "diagonal")) {
    scales <- lapply(scales, function(matrix) diag(diag(matrix), p))
  }
  list(proportions = sizes / n, means = means, skews = skews,
       scales = .lpa_bound_scales(scales, design))
}

#' Starting values of a skew-normal mixture from a partition
#'
#' The model has one skewing variable per profile, shared by the indicators,
#' so a profile's skew is a direction in the space of the indicators. It is
#' started along the leading axis of the profile's covariance matrix, towards
#' the side on which the projection on that axis has its longer tail, and
#' takes half of that axis's variance: the variance of
#' `skew * |u|` is `(1 - 2 / pi) * skew skew'`. The scale matrix is what is
#' left of the covariance and the location is moved so that the mean is the
#' profile's mean. A hard partition cuts the tail of a profile that leans
#' towards its neighbour, so the longer tail can be on the wrong side; the
#' likelihood then has a second maximum with that profile's skew reversed.
#' `reversed` starts a profile from the opposite direction.
#'
#' @param y Data matrix.
#' @param hard 0/1 membership matrix.
#' @param design The model design.
#' @param reversed One `TRUE` or `FALSE` per profile: start its skew towards
#'   the shorter tail.
#' @return A parameter list.
#' @noRd
.lpa_sn_start <- function(y, hard, design, reversed = rep(FALSE, ncol(hard))) {
  stopifnot("`reversed` must have one TRUE or FALSE per profile" =
              is.logical(reversed) && length(reversed) == ncol(hard) && !anyNA(reversed))
  p <- ncol(y)
  profiles <- seq_len(ncol(hard))
  sizes <- colSums(hard)
  half_normal_variance <- 1 - 2 / pi
  parts <- lapply(profiles, function(k) {
    centre <- colSums(hard[, k] * y) / sizes[[k]]
    centred <- t(t(y) - centre)
    covariance <- crossprod(hard[, k] * centred) / sizes[[k]]
    axes <- eigen(covariance, symmetric = TRUE)
    axis <- axes$vectors[, 1L]
    third <- sum(hard[, k] * drop(centred %*% axis)^3)
    direction <- if (xor(third < 0, reversed[[k]])) -1 else 1
    skew <- direction * sqrt(0.5 * max(axes$values[[1L]], 0) / half_normal_variance) * axis
    list(centre = centre, skew = skew,
         scale = covariance - half_normal_variance * tcrossprod(skew))
  })
  collect <- function(name) {
    values <- t(vapply(parts, function(part) part[[name]], numeric(p)))
    dim(values) <- c(length(profiles), p)
    values
  }
  skews <- collect("skew")
  scales <- if (identical(design$variance_model, "equal")) {
    pooled <- Reduce(`+`, Map(function(part, size) part$scale * size, parts, sizes)) / nrow(y)
    rep(list(pooled), length(profiles))
  } else {
    lapply(parts, function(part) part$scale)
  }
  if (identical(design$covariance_model, "diagonal")) {
    scales <- lapply(scales, function(matrix) diag(diag(matrix), p))
  }
  list(proportions = sizes / nrow(y), means = collect("centre") - skews * sqrt(2 / pi),
       skews = skews, scales = scales)
}

#' The parts of a skew-t log density that do not depend on its degrees of freedom
#'
#' @param y Numeric matrix, one row per observation.
#' @param location,skew Vectors, one value per column of `y`.
#' @param scale Positive definite matrix.
#' @return A list with the squared Mahalanobis distances `distance` of `y` from
#'   `location` under `scale + skew skew'`, half the log determinant of that
#'   matrix `log_root`, the mean `truncated_mean` and standard deviation `m` of
#'   the skewing variable given `y` before truncation and scaling, and their
#'   ratio `ratio`.
#' @noRd
.lpa_st_parts <- function(y, location, skew, scale) {
  stopifnot("`y` must be a numeric matrix" = is.matrix(y) && is.numeric(y),
            "`location` and `skew` must have one value per column of `y`" =
              length(location) == ncol(y) && length(skew) == ncol(y))
  centred <- t(y) - location
  solved_skew <- chol2inv(chol(scale)) %*% skew
  m <- 1 / sqrt(1 + sum(skew * solved_skew))
  truncated_mean <- m^2 * drop(crossprod(centred, solved_skew))
  root <- chol(scale + tcrossprod(skew))
  list(distance = colSums(backsolve(root, centred, transpose = TRUE)^2),
       log_root = sum(log(diag(root))), truncated_mean = truncated_mean, m = m,
       ratio = truncated_mean / m)
}

#' Log density of a multivariate skew-t distribution from its parts
#'
#' The distribution of `location + (skew * |u| + e) / sqrt(w)`, with `u`
#' standard normal, `e` normal with covariance `scale` and `w` gamma with shape
#' and rate `df / 2` (Azzalini & Capitanio 2003 in the parameters of Cabral,
#' Lachos & Prates 2012; the restricted skew-t of Lee & McLachlan 2013 and of
#' Asparouhov & Muthen 2016): `2 * dt_p(y; location, scale + skew skew', df) *
#' pt(a * sqrt((df + p) / (df + distance)), df + p)`, with `a` the `ratio` of
#' `.lpa_st_parts()`.
#'
#' @param parts The result of `.lpa_st_parts()`.
#' @param df Degrees of freedom, positive.
#' @param p Number of indicators.
#' @return The log densities, one value per observation.
#' @noRd
.lpa_st_log_density <- function(parts, df, p) {
  stopifnot("`df` must be a single positive number" =
              length(df) == 1L && is.finite(df) && df > 0)
  log(2) + lgamma((df + p) / 2) - lgamma(df / 2) - (p / 2) * log(df * pi) -
    parts$log_root - ((df + p) / 2) * log1p(parts$distance / df) +
    stats::pt(parts$ratio * sqrt((df + p) / (df + parts$distance)), df + p, log.p = TRUE)
}

#' Log likelihood and posteriors of a mixture from its profiles' log densities
#'
#' @param log_density Matrix, rows by profiles.
#' @param proportions Profile probabilities.
#' @return A list with `row_log`, the log density of each row, `posteriors`
#'   and `log_likelihood`.
#' @noRd
.lpa_mixture_rows <- function(log_density, proportions) {
  joint <- log_density + rep(log(proportions), each = nrow(log_density))
  # The largest term of each row (max.col() finds it without a loop in R).
  top <- joint[cbind(seq_len(nrow(joint)), max.col(joint, ties.method = "first"))]
  row_log <- top + log(rowSums(exp(joint - top)))
  list(row_log = row_log, posteriors = exp(joint - row_log), log_likelihood = sum(row_log))
}

#' E step of a skew-t mixture
#'
#' Given `y` and the scale variable `w`, the skewing variable `t = |u| /
#' sqrt(w)` is normal with mean `truncated_mean` and variance `m^2 / w`,
#' truncated to the positive half line. Integrating `w` out gives
#' `E[w | y] = (df + p) / (df + distance) * pt(a * sqrt((df + p + 2) / (df +
#' distance)), df + p + 2) / pt(a * sqrt((df + p) / (df + distance)), df + p)`
#' and `tau = E[sqrt(w) * dnorm(sqrt(w) a) / pnorm(sqrt(w) a) | y]`, a gamma
#' integral in closed form; then `E[w t | y] = E[w | y] * truncated_mean + m *
#' tau` and `E[w t^2 | y] = E[w | y] * truncated_mean^2 + m^2 + m *
#' truncated_mean * tau`.
#'
#' @param y Data matrix.
#' @param parameters List with `proportions`, `means` (the locations, profiles
#'   in rows), `skews`, `scales` and `df`.
#' @return A list with the posteriors, `weights` (`E[w | y]`), `first`
#'   (`E[w t | y]`) and `second` (`E[w t^2 | y]`), one column per profile and
#'   not yet multiplied by the posteriors, and the log likelihood.
#' @noRd
.lpa_st_e_step <- function(y, parameters) {
  p <- ncol(y)
  n <- nrow(y)
  profiles <- seq_along(parameters$proportions)
  parts <- lapply(profiles, function(k) {
    .lpa_st_parts(y, parameters$means[k, ], parameters$skews[k, ], parameters$scales[[k]])
  })
  log_density <- vapply(profiles, function(k) {
    .lpa_st_log_density(parts[[k]], parameters$df[[k]], p)
  }, numeric(n))
  dim(log_density) <- c(n, length(profiles))
  mixture <- .lpa_mixture_rows(log_density, parameters$proportions)
  moments <- lapply(profiles, function(k) {
    part <- parts[[k]]
    df <- parameters$df[[k]]
    reach <- df + part$distance
    weight <- (df + p) / reach * exp(
      stats::pt(part$ratio * sqrt((df + p + 2) / reach), df + p + 2, log.p = TRUE) -
        stats::pt(part$ratio * sqrt((df + p) / reach), df + p, log.p = TRUE))
    tau <- exp(log(2) - log_density[, k] - ((p + 1) / 2) * log(2 * pi) - part$log_root +
                 (df / 2) * log(df / 2) - lgamma(df / 2) + lgamma((df + p + 1) / 2) -
                 ((df + p + 1) / 2) * log((reach + part$ratio^2) / 2))
    list(weights = weight,
         first = weight * part$truncated_mean + part$m * tau,
         second = weight * part$truncated_mean^2 + part$m^2 +
           part$m * part$truncated_mean * tau)
  })
  collect <- function(name) {
    values <- vapply(moments, function(moment) moment[[name]], numeric(n))
    dim(values) <- c(n, length(profiles))
    values
  }
  list(posteriors = mixture$posteriors, weights = collect("weights"),
       first = collect("first"), second = collect("second"),
       log_likelihood = mixture$log_likelihood)
}

#' Degrees of freedom of a skew-t mixture that maximise its log likelihood
#'
#' The expected log of the scale variable has no closed form under a skew-t
#' distribution, so the degrees of freedom are not updated from the E step.
#' They maximise the log likelihood of the data itself, the other parameters
#' held fixed (the ECME step of Liu & Rubin 1994): one value for all profiles,
#' or the profiles' values one after the other. A value is kept only when the
#' log likelihood does not fall.
#'
#' @param y Data matrix.
#' @param parameters The parameters after the other conditional M steps, with
#'   the degrees of freedom of the E step in `df`.
#' @param design The model design.
#' @return The degrees of freedom, one per profile.
#' @noRd
.lpa_st_update_df <- function(y, parameters, design) {
  p <- ncol(y)
  profiles <- seq_along(parameters$proportions)
  parts <- lapply(profiles, function(k) {
    .lpa_st_parts(y, parameters$means[k, ], parameters$skews[k, ], parameters$scales[[k]])
  })
  .lpa_df_search(function(k, df) .lpa_st_log_density(parts[[k]], df, p), parameters,
                 design, nrow(y))
}

#' Degrees of freedom that maximise the log likelihood, the rest held fixed
#'
#' @param log_density_of Function of a profile and its degrees of freedom: the
#'   log densities of the rows.
#' @param parameters The parameters, with the current degrees of freedom.
#' @param design The model design.
#' @param n Number of rows.
#' @return The degrees of freedom, one per profile. A profile with infinite
#'   degrees of freedom keeps them.
#' @noRd
.lpa_df_search <- function(log_density_of, parameters, design, n) {
  profiles <- seq_along(parameters$proportions)
  densities <- function(df, which) {
    columns <- vapply(which, function(k) log_density_of(k, df[[k]]), numeric(n))
    dim(columns) <- c(n, length(which))
    columns
  }
  # `changed`: the profiles that take the candidate value.
  improve <- function(df, changed) {
    # Searched around the current value (a third below to a half above, inside
    # the bounds): the steps of successive iterations reach any maximum, and a
    # narrow bracket costs few evaluations of the likelihood.
    current <- df[[changed[[1L]]]]
    if (is.infinite(current)) return(df)
    bracket <- c(max(design$df_bounds[[1L]], current / 1.5),
                 min(design$df_bounds[[2L]], current * 1.5))
    if (bracket[[2L]] <= bracket[[1L]]) return(df)
    # Only the densities of the changed profiles depend on the candidate value.
    log_density <- densities(df, profiles)
    log_likelihood <- function(value) {
      log_density[, changed] <- densities(replace(df, changed, value), changed)
      .lpa_mixture_rows(log_density, parameters$proportions)$log_likelihood
    }
    at_current <- log_likelihood(current)
    # At the upper bound with the likelihood still rising towards it (a profile
    # without heavy tails): the value stays, and the search is not run.
    upper <- design$df_bounds[[2L]]
    if (current >= upper && is.finite(at_current) && at_current >= log_likelihood(0.95 * upper)) {
      return(df)
    }
    found <- stats::optimize(log_likelihood, bracket, maximum = TRUE, tol = 1e-6)
    # optimize() stops a tolerance short of the end of its bracket: the upper
    # bound itself is taken when the likelihood there is no lower.
    if (bracket[[2L]] >= upper && upper - found$maximum < 1e-4) {
      at_upper <- log_likelihood(upper)
      if (is.finite(at_upper) && at_upper >= found$objective) {
        found <- list(maximum = upper, objective = at_upper)
      }
    }
    if (is.finite(found$objective) && found$objective >= at_current) {
      replace(df, changed, found$maximum)
    } else df
  }
  if (identical(design$df_model, "equal")) return(improve(parameters$df, profiles))
  Reduce(improve, profiles, parameters$df)
}

#' Conditional M steps of a skew-t mixture
#'
#' Locations given the skews, skews given the new locations, scale matrices
#' given both (the skew-normal steps with the scale variable's conditional
#' moments as weights, Cabral, Lachos & Prates 2012), then the degrees of
#' freedom (`.lpa_st_update_df()`), so the likelihood does not fall.
#'
#' @param y Data matrix.
#' @param e The E step.
#' @param parameters The parameters the E step used.
#' @param design The model design.
#' @return The updated parameter list.
#' @noRd
.lpa_st_m_step <- function(y, e, parameters, design) {
  n <- nrow(y)
  p <- ncol(y)
  profiles <- seq_len(ncol(e$posteriors))
  sizes <- colSums(e$posteriors)
  weights <- e$posteriors * e$weights
  first <- e$posteriors * e$first
  second <- e$posteriors * e$second
  means <- t(vapply(profiles, function(k) {
    (colSums(weights[, k] * y) - parameters$skews[k, ] * sum(first[, k])) / sum(weights[, k])
  }, numeric(p)))
  dim(means) <- c(length(profiles), p)
  skews <- t(vapply(profiles, function(k) {
    colSums(first[, k] * t(t(y) - means[k, ])) / sum(second[, k])
  }, numeric(p)))
  dim(skews) <- dim(means)
  scatter <- lapply(profiles, function(k) {
    centred <- t(t(y) - means[k, ])
    cross <- tcrossprod(colSums(first[, k] * centred), skews[k, ])
    crossprod(sqrt(weights[, k]) * centred) - cross - t(cross) +
      sum(second[, k]) * tcrossprod(skews[k, ])
  })
  scales <- if (identical(design$variance_model, "equal")) {
    rep(list(Reduce(`+`, scatter) / n), length(profiles))
  } else {
    Map(function(matrix, size) matrix / size, scatter, sizes)
  }
  if (identical(design$covariance_model, "diagonal")) {
    scales <- lapply(scales, function(matrix) diag(diag(matrix), p))
  }
  scales <- .lpa_bound_scales(scales, design)
  updated <- list(proportions = sizes / n, means = means, skews = skews, scales = scales,
                  df = parameters$df)
  usable <- all(is.finite(unlist(scales))) && all(vapply(scales, function(scale) {
    all(eigen(scale, symmetric = TRUE, only.values = TRUE)$values > 0)
  }, logical(1))) && all(sizes > 0)
  # A singular scale is left to the caller's check; it has no likelihood to maximise.
  if (usable && is.null(design$df_fixed)) updated$df <- .lpa_st_update_df(y, updated, design)
  updated
}

#' A longer step of the skew-t EM, taken only when it raises the likelihood
#'
#' The point `updated + stride * (updated - parameters)`, on the line through
#' the last two iterates. It replaces `updated` when it is a valid parameter
#' set (positive proportions, scales put back on their lower bound, degrees of
#' freedom inside their bounds) with a higher log likelihood, and the stride doubles
#' (up to 64); otherwise `updated` is kept and the stride halves (down to 1).
#' The likelihood therefore rises at every iteration as in plain EM.
#'
#' @param y Data matrix.
#' @param parameters,updated The parameters before and after the M step.
#' @param stride The current multiple of the step.
#' @param design The model design.
#' @param usable The caller's check of a parameter set.
#' @return A list with `parameters` and the next `stride`.
#' @noRd
.lpa_st_extrapolate <- function(y, parameters, updated, stride, design, usable) {
  ahead <- function(new, old) new + stride * (new - old)
  candidate <- list(
    proportions = ahead(updated$proportions, parameters$proportions),
    means = ahead(updated$means, parameters$means),
    skews = ahead(updated$skews, parameters$skews),
    scales = .lpa_bound_scales(Map(ahead, updated$scales, parameters$scales), design),
    df = ahead(updated$df, parameters$df))
  kept <- list(parameters = updated, stride = max(1, stride / 2))
  valid <- all(candidate$proportions > 0) &&
    (!is.null(design$df_fixed) ||
       all(candidate$df >= design$df_bounds[[1L]] & candidate$df <= design$df_bounds[[2L]])) &&
    usable(candidate)
  if (!valid) return(kept)
  reached <- .lpa_st_e_step(y, candidate)$log_likelihood
  if (is.finite(reached) && reached > .lpa_st_e_step(y, updated)$log_likelihood) {
    return(list(parameters = candidate, stride = min(64, stride * 2)))
  }
  kept
}

#' The normal limit of a t fit with degrees of freedom on their upper bound
#'
#' A t profile tends to a normal one as its degrees of freedom grow, so the
#' upper bound keeps a profile without heavy tails a little short of the
#' likelihood it would reach. The profiles on the bound are given infinite
#' degrees of freedom (normal profiles) and the fit is continued from there,
#' the other degrees of freedom still estimated; the result replaces the
#' bounded fit when its log likelihood is no lower.
#'
#' @param run A result of `.lpa_t_em()`.
#' @param y Data matrix.
#' @param design The model design.
#' @return `run`, or the fit at the normal limit.
#' @noRd
.lpa_t_normal_limit <- function(run, y, design) {
  if (!is.na(run$failed)) return(run)
  on_bound <- run$parameters$df >= design$df_bounds[[2L]]
  if (!any(on_bound)) return(run)
  start <- run$parameters
  start$df[on_bound] <- Inf
  limit <- .lpa_t_em(y, NULL, utils::modifyList(
    design, list(max_iter = max(design$max_iter - run$iterations, 1L))), start = start)
  if (!is.na(limit$failed) || !(limit$log_likelihood >= run$log_likelihood)) return(run)
  limit$iterations <- limit$iterations + run$iterations
  limit
}

#' Number of free parameters of a t mixture
#'
#' @param n_profiles,p Profiles and indicators.
#' @param design The model design.
#' @return An integer.
#' @noRd
.lpa_t_n_parameters <- function(n_profiles, p, design) {
  per_scale <- if (identical(design$covariance_model, "full")) p * (p + 1L) / 2L else p
  n_scales <- if (identical(design$variance_model, "equal")) 1L else n_profiles
  if (identical(design$distribution, "skew_normal")) {
    # A skew parameter per profile and indicator in place of degrees of freedom.
    return(as.integer((n_profiles - 1L) + 2L * n_profiles * p + n_scales * per_scale))
  }
  n_df <- if (!is.null(design$df_fixed)) 0L else
    if (identical(design$df_model, "equal")) 1L else n_profiles
  # A skew-t profile has both the skews and the degrees of freedom.
  n_skews <- if (identical(design$distribution, "skew_t")) n_profiles * p else 0L
  as.integer((n_profiles - 1L) + n_profiles * p + n_skews + n_scales * per_scale + n_df)
}

#' Read the arguments a non-normal `lpa()` fit accepts from `...`
#'
#' @param dots The caller's `...`.
#' @param distribution The distribution asked for.
#' @return The design list.
#' @noRd
.lpa_distribution_design <- function(dots, distribution) {
  accepted <- c("variance_model", "covariance_model", "n_starts", "max_iter", "tol",
                "seed", "df", "min_variance", "boundary")
  unknown <- setdiff(names(dots), accepted)
  if (length(dots) > 0L && (is.null(names(dots)) || length(unknown) > 0L)) {
    stop(errorCondition(sprintf(paste0(
      "`distribution = \"%s\"` is fitted with %s only; it does not take %s yet."),
      distribution, paste(sprintf("`%s`", accepted), collapse = ", "),
      paste(sprintf("`%s`", if (is.null(names(dots))) "unnamed arguments" else unknown),
            collapse = ", ")),
      class = c("latents_unsupported_distribution", "latents_bad_argument"), call = NULL))
  }
  df <- dots$df %||% "varying"
  n_starts <- dots$n_starts %||% 10L
  max_iter <- dots$max_iter %||% 1000L
  tol <- dots$tol %||% 1e-8
  .latents_require(
    "`df` must be \"varying\", \"equal\" or a single number above 0" =
      (is.character(df) && length(df) == 1L && df %in% c("varying", "equal")) ||
        (is.numeric(df) && length(df) == 1L && is.finite(df) && df > 0),
    "`n_starts` must be a single positive whole number" =
      is.numeric(n_starts) && length(n_starts) == 1L && is.finite(n_starts) &&
        n_starts >= 1 && n_starts == round(n_starts),
    "`max_iter` must be a single positive whole number" =
      is.numeric(max_iter) && length(max_iter) == 1L && is.finite(max_iter) &&
        max_iter >= 1 && max_iter == round(max_iter),
    "`tol` must be a single positive number" =
      is.numeric(tol) && length(tol) == 1L && is.finite(tol) && tol > 0,
    "`seed` must be NULL or a single whole number" =
      is.null(dots$seed) || (is.numeric(dots$seed) && length(dots$seed) == 1L &&
                               is.finite(dots$seed)),
    "`min_variance` must be NULL or a single positive number" =
      is.null(dots$min_variance) ||
        (is.numeric(dots$min_variance) && length(dots$min_variance) == 1L &&
           is.finite(dots$min_variance) && dots$min_variance > 0))
  list(distribution = distribution,
       variance_model = .latents_match_arg(dots$variance_model, c("varying", "equal"),
                                           "variance_model"),
       covariance_model = .latents_match_arg(dots$covariance_model, c("diagonal", "full"),
                                             "covariance_model"),
       df_model = if (is.character(df)) df else "fixed",
       df_fixed_value = if (is.numeric(df)) df else NULL,
       df_bounds = c(2, 200), df_start = 30,
       n_starts = as.integer(n_starts), max_iter = as.integer(max_iter), tol = tol,
       seed = dots$seed, min_variance = dots$min_variance,
       boundary = .latents_match_arg(dots$boundary, c("allow", "exclude"), "boundary"))
}

#' A starting partition with two profiles around one centre
#'
#' k-means partitions separate profiles by their place. A skewed group with
#' heavy tails is also fitted by two skewed profiles that share their origin
#' and differ in spread and in the length of their skew, a maximum that starts
#' from separated groups do not reach. This partition has such a pair: the
#' largest group of a k-means partition into one group fewer (the whole
#' sample when there are two profiles) is cut at the median of its squared
#' Mahalanobis distances into an inner and an outer shell.
#'
#' @param y Data matrix.
#' @param n_profiles Number of profiles, two or more.
#' @return An integer assignment, one value per row, or `NULL` when the
#'   largest group has no invertible covariance matrix or a shell is empty.
#' @noRd
.lpa_shell_partition <- function(y, n_profiles) {
  stopifnot("`y` must be a numeric matrix" = is.matrix(y) && is.numeric(y),
            "`n_profiles` must be at least two" = n_profiles >= 2L)
  groups <- if (n_profiles == 2L) rep(1L, nrow(y)) else {
    tryCatch(stats::kmeans(y, centers = n_profiles - 1L, nstart = 5L, iter.max = 50L)$cluster,
             error = function(condition) NULL)
  }
  if (is.null(groups)) return(NULL)
  largest <- which(groups == which.max(tabulate(groups, n_profiles - 1L)))
  inside <- y[largest, , drop = FALSE]
  distance <- tryCatch(stats::mahalanobis(inside, colMeans(inside), stats::cov(inside)),
                       error = function(condition) NULL)
  if (is.null(distance) || !all(is.finite(distance))) return(NULL)
  outer <- largest[distance > stats::median(distance)]
  if (length(outer) == 0L || length(outer) == length(largest)) return(NULL)
  groups[outer] <- n_profiles
  groups
}

#' Fit a latent profile model with non-normal profiles
#'
#' @param data,vars,n_profiles As in [lpa()].
#' @param distribution `"t"`, `"skew_normal"` or `"skew_t"`.
#' @param dots The caller's `...`.
#' @param call The caller's call.
#' @return An object of class `latents_lpa_distribution`.
#' @noRd
.lpa_distribution_fit <- function(data, vars, n_profiles, distribution, dots, call) {
  stopifnot("`distribution` must be \"t\", \"skew_normal\" or \"skew_t\"" =
              distribution %in% c("t", "skew_normal", "skew_t"))
  design <- .lpa_distribution_design(dots, distribution)
  .latents_require("`df` belongs to `distribution = \"t\"` and `\"skew_t\"`" =
                     distribution %in% c("t", "skew_t") || is.null(dots$df))
  .latents_require(
    "`vars` must name at least one column of `data`" =
      is.character(vars) && length(vars) >= 1L && !anyNA(vars) &&
        !anyDuplicated(vars) && all(vars %in% names(data)),
    "`n_profiles` must be a single positive whole number" =
      is.numeric(n_profiles) && length(n_profiles) == 1L && is.finite(n_profiles) &&
        n_profiles >= 1 && n_profiles == round(n_profiles))
  .latents_require(
    "every indicator of a non-normal profile model must be numeric" =
      all(vapply(data[vars], is.numeric, logical(1))))
  y <- as.matrix(data[vars])
  storage.mode(y) <- "double"
  if (anyNA(y) || !all(is.finite(y))) {
    stop(errorCondition(paste0(
      "A non-normal `distribution` needs complete, finite indicators: ",
      "`missing = \"fiml\"` is not available for it yet."),
      class = c("latents_unsupported_distribution", "latents_bad_argument"), call = NULL))
  }
  n_profiles <- as.integer(n_profiles)
  .latents_require("there must be more observations than profiles" = nrow(y) > n_profiles)
  design$n_profiles <- n_profiles
  design$df_fixed <- if (!is.null(design$df_fixed_value)) rep(design$df_fixed_value, n_profiles)
  # Skewed profiles: the lower bound of the scale variances (eigenvalues),
  # 1e-5 of the smallest variance among the indicators (ten times the bound of
  # a normal profile's variance: EM nears a singular scale as the inverse
  # square of the iteration count, and reaches this bound in some hundreds of
  # iterations). t profiles: the size below which a start's scale counts as
  # singular and the start is dropped.
  design$min_variance <- design$min_variance %||%
    if (distribution %in% c("skew_normal", "skew_t")) {
      10 * .latents_resolve_min_variance(NULL, y)
    } else 1e-8 * max(apply(y, 2L, stats::var), .Machine$double.eps)

  .latents_local_seed(design$seed)
  # Start 1 is k-means from its best of five; the others are random partitions
  # refined by one k-means run each.
  # One skewed profile has a maximum for each direction of its skew, and is
  # started from both when `n_starts` allows (one t profile has one maximum
  # to find, and one start).
  single <- rep(list(rep(1L, nrow(y))),
                if (identical(distribution, "t")) 1L else min(design$n_starts, 2L))
  partitions <- if (n_profiles == 1L) single else {
    lapply(seq_len(design$n_starts), function(start) {
      stats::kmeans(y, centers = n_profiles, nstart = if (start == 1L) 5L else 1L,
                    iter.max = 50L)$cluster
    })
  }
  # Skew-normal starts walk through the directions of the profiles' skews:
  # start 1 follows the sample skewness of every profile, start 2 reverses
  # profile 1, start 3 profile 2, start 4 both, and so on.
  runs <- lapply(seq_along(partitions), function(start) {
    reversed <- ((start - 1L) %/% 2^(seq_len(n_profiles) - 1L)) %% 2 == 1
    .lpa_t_em(y, partitions[[start]], design, reversed)
  })
  # One more start of skewed profiles, from an inner and an outer shell
  # (`.lpa_shell_partition()`), which no k-means partition resembles.
  if (distribution %in% c("skew_normal", "skew_t") && n_profiles >= 2L && design$n_starts >= 2L) {
    shells <- .lpa_shell_partition(y, n_profiles)
    if (!is.null(shells)) runs <- c(runs, list(.lpa_t_em(y, shells, design)))
  }
  if (identical(distribution, "t") && is.null(design$df_fixed)) {
    runs <- lapply(runs, .lpa_t_normal_limit, y = y, design = design)
  }
  log_likelihoods <- vapply(runs, function(run) run$log_likelihood, numeric(1))
  if (!any(is.finite(log_likelihoods))) {
    stop(errorCondition(sprintf(
      "No start of the %d-profile model could be fitted (%s). Fewer profiles or `variance_model = \"equal\"` may be estimable.",
      n_profiles, paste(unique(vapply(runs, function(run) run$failed, character(1))),
                        collapse = "; ")),
      class = "latents_no_converge", call = NULL))
  }
  # `boundary = "exclude"`: the best start among those with no scale on its
  # bound, when there is one.
  at_bound <- vapply(runs, function(run) isTRUE(run$boundary), logical(1))
  interior <- is.finite(log_likelihoods) & !at_bound
  eligible <- if (identical(design$boundary, "exclude") && any(interior)) interior else
    rep(TRUE, length(runs))
  if (identical(design$boundary, "exclude") && any(at_bound) && !any(interior)) {
    warning(warningCondition(paste(
      "Every start ended with a scale variance at min_variance, so none was set",
      "aside; the start with the highest log likelihood is reported."),
      class = "latents_all_starts_boundary", call = NULL))
  }
  best <- runs[[which.max(ifelse(eligible, log_likelihoods, -Inf))]]
  if (!best$converged) {
    warning(warningCondition(sprintf(
      "The model did not converge in %d iterations; raise `max_iter`.", design$max_iter),
      class = "latents_no_converge", call = NULL))
  }
  if (isTRUE(best$boundary)) {
    warning(warningCondition(if (identical(design$covariance_model, "full"))
      "A scale eigenvalue reached min_variance; this is a bound-active constrained fit." else
      "A scale variance reached min_variance; this is a bound-active constrained fit.",
      class = "latents_boundary", call = NULL))
  }
  # Profiles in the order of their first indicator's mean, so labels do not
  # depend on the start.
  order_profiles <- order(best$parameters$means[, 1L], seq_len(n_profiles))
  parameters <- list(
    proportions = best$parameters$proportions[order_profiles],
    means = best$parameters$means[order_profiles, , drop = FALSE],
    scales = best$parameters$scales[order_profiles],
    df = best$parameters$df[order_profiles])
  if (identical(distribution, "skew_normal")) parameters$df <- NULL
  if (distribution %in% c("skew_normal", "skew_t")) {
    parameters$skews <- best$parameters$skews[order_profiles, , drop = FALSE]
    colnames(parameters$skews) <- vars
  }
  colnames(parameters$means) <- vars
  parameters$scales <- lapply(parameters$scales, function(scale) {
    dimnames(scale) <- list(vars, vars)
    scale
  })
  n_parameters <- .lpa_t_n_parameters(n_profiles, ncol(y), design)
  fit <- list(
    distribution = distribution, vars = vars, n_profiles = n_profiles,
    n_observations = nrow(y), parameters = parameters,
    posteriors = best$posteriors[, order_profiles, drop = FALSE],
    log_likelihood = best$log_likelihood, n_parameters = n_parameters,
    converged = best$converged, boundary = isTRUE(best$boundary),
    iterations = best$iterations, design = design,
    starts = data.frame(
      start = seq_along(runs), log_likelihood = log_likelihoods,
      converged = vapply(runs, function(run) run$converged, logical(1)),
      boundary = vapply(runs, function(run) run$boundary %||% NA, logical(1)),
      iterations = vapply(runs, function(run) run$iterations, integer(1)),
      dropped = vapply(runs, function(run) run$failed, character(1))),
    call = call, data = data)
  class(fit) <- "latents_lpa_distribution"
  fit
}

#' Mardia's multivariate skewness and kurtosis within each profile
#'
#' Posterior-weighted versions of Mardia's (1970) `b1p` and `b2p`: within a
#' profile the mean and covariance are the posterior-weighted moments, the
#' effective size is the sum of the posteriors, and the tests are Mardia's
#' asymptotic ones (`n b1p / 6` on `p(p+1)(p+2)/6` degrees of freedom;
#' `(b2p - p(p+2)) / sqrt(8p(p+2)/n)` standard normal).
#'
#' @param y Data matrix of complete rows.
#' @param posteriors Posterior matrix, one column per profile.
#' @return A data frame, one row per profile and statistic.
#' @noRd
.latents_mardia_table <- function(y, posteriors) {
  stopifnot("`y` must be a numeric matrix without missing values" =
              is.matrix(y) && is.numeric(y) && !anyNA(y),
            "`posteriors` must have one row per row of `y`" =
              is.matrix(posteriors) && nrow(posteriors) == nrow(y))
  p <- ncol(y)
  rows <- lapply(seq_len(ncol(posteriors)), function(k) {
    weight <- posteriors[, k]
    size <- sum(weight)
    centred <- t(t(y) - colSums(weight * y) / size)
    covariance <- crossprod(sqrt(weight) * centred) / size
    root <- tryCatch(chol(covariance), error = function(condition) NULL)
    if (is.null(root) || size <= p + 1) {
      # A profile too small for its covariance to be inverted has no statistic.
      return(data.frame(profile = k, n = size, statistic = c("skewness", "kurtosis"),
                        value = NA_real_, expected = c(0, p * (p + 2)),
                        test = NA_real_, df = NA_real_, p_value = NA_real_))
    }
    half <- backsolve(root, t(centred), transpose = TRUE)
    products <- crossprod(half)
    skewness <- sum(outer(weight, weight) * products^3) / size^2
    kurtosis <- sum(weight * diag(products)^2) / size
    skew_df <- p * (p + 1) * (p + 2) / 6
    skew_test <- size * skewness / 6
    kurtosis_test <- (kurtosis - p * (p + 2)) / sqrt(8 * p * (p + 2) / size)
    data.frame(
      profile = k, n = size, statistic = c("skewness", "kurtosis"),
      value = c(skewness, kurtosis), expected = c(0, p * (p + 2)),
      test = c(skew_test, kurtosis_test), df = c(skew_df, NA_real_),
      p_value = c(stats::pchisq(skew_test, skew_df, lower.tail = FALSE),
                  2 * stats::pnorm(abs(kurtosis_test), lower.tail = FALSE)))
  })
  do.call(rbind, rows)
}

#' The normality table of a fitted profile model
#'
#' @param x A fit of [lpa()] that holds its data.
#' @return A `latents_table`, one row per profile and statistic.
#' @noRd
.latents_normality_table <- function(x) {
  if (inherits(x, "latents_lpa_distribution")) {
    y <- as.matrix(x$data[x$vars])
    posteriors <- x$posteriors
  } else {
    vars <- .multilpa_continuous_names(x)
    posteriors <- .multilpa_reported_posteriors(x)
    usable <- isTRUE(x$single_level) && !isTRUE(x$noise) && is.data.frame(x$data) && length(vars) > 0L &&
      all(vars %in% names(x$data)) && is.matrix(posteriors) &&
      nrow(posteriors) == nrow(x$data) && !anyNA(x$data[vars])
    if (!usable) {
      stop(errorCondition(paste0(
        "The skewness and kurtosis tests need a single-level profile model with ",
        "complete continuous indicators and its data."),
        class = c("latents_unsupported_view", "latents_bad_argument"), call = NULL))
    }
    y <- as.matrix(x$data[vars])
  }
  storage.mode(y) <- "double"
  .latents_table(.latents_mardia_table(y, posteriors),
                 title = "Within-profile multivariate skewness and kurtosis (Mardia)")
}

#' The tables of a non-normal profile fit
#' @param x The fit.
#' @return A named list of functions of the fit.
#' @noRd
.lpa_distribution_catalogue <- function(x) {
  profiles <- seq_len(x$n_profiles)
  common <- .lpa_distribution_common_catalogue(x)
  # 1 at the normal limit (infinite degrees of freedom).
  variance_factor <- function(df) ifelse(is.infinite(df), 1,
                                         ifelse(df > 2, df / (df - 2), NA_real_))
  if (identical(x$distribution, "skew_normal")) return(.lpa_sn_catalogue(x, common))
  degrees_of_freedom <- function(x) data.frame(
    profile = profiles, df = x$parameters$df,
    estimated = is.null(x$design$df_fixed),
    at_bound = is.null(x$design$df_fixed) &
      (x$parameters$df <= x$design$df_bounds[[1L]] |
         x$parameters$df >= x$design$df_bounds[[2L]]))
  if (identical(x$distribution, "skew_t")) {
    return(c(.lpa_st_catalogue(x), list(degrees_of_freedom = degrees_of_freedom), common))
  }
  c(list(
    profiles = function(x) do.call(rbind, lapply(profiles, function(k) {
      scale <- diag(x$parameters$scales[[k]])
      data.frame(profile = k, variable = x$vars, mean = x$parameters$means[k, ],
                 scale = scale, variance = scale * variance_factor(x$parameters$df[[k]]),
                 df = x$parameters$df[[k]])
    })),
    covariances = function(x) do.call(rbind, lapply(profiles, function(k) {
      scale <- x$parameters$scales[[k]]
      lower <- which(lower.tri(scale, diag = TRUE), arr.ind = TRUE)
      data.frame(profile = k, variable_1 = x$vars[lower[, "col"]],
                 variable_2 = x$vars[lower[, "row"]], scale = scale[lower],
                 covariance = scale[lower] * variance_factor(x$parameters$df[[k]]))
    })),
    degrees_of_freedom = degrees_of_freedom), common)
}

#' The tables every non-normal profile fit has
#' @param x The fit.
#' @return A named list of functions of the fit.
#' @noRd
.lpa_distribution_common_catalogue <- function(x) {
  profiles <- seq_len(x$n_profiles)
  list(
    profile_probabilities = function(x) data.frame(
      profile = profiles, probability = x$parameters$proportions,
      n = colSums(x$posteriors),
      n_assigned = tabulate(max.col(x$posteriors, ties.method = "first"), x$n_profiles)),
    fit = function(x) {
      n <- x$n_observations
      entropy <- if (x$n_profiles == 1L) NA_real_ else {
        terms <- x$posteriors * log(pmax(x$posteriors, .Machine$double.xmin))
        1 + sum(terms) / (n * log(x$n_profiles))
      }
      data.frame(
        distribution = x$distribution, n_profiles = x$n_profiles, n_observations = n,
        log_likelihood = x$log_likelihood, n_parameters = x$n_parameters,
        aic = -2 * x$log_likelihood + 2 * x$n_parameters,
        bic = -2 * x$log_likelihood + log(n) * x$n_parameters,
        sabic = -2 * x$log_likelihood + log((n + 2) / 24) * x$n_parameters,
        entropy = entropy, converged = x$converged, boundary = isTRUE(x$boundary),
        iterations = x$iterations)
    },
    # The columns of a normal fit's long posterior table, without its group.
    posteriors = function(x) data.frame(
      row = rep(seq_len(x$n_observations), times = x$n_profiles),
      profile = rep(profiles, each = x$n_observations),
      posterior = as.vector(x$posteriors),
      modal = rep(profiles, each = x$n_observations) ==
        rep(max.col(x$posteriors, ties.method = "first"), times = x$n_profiles)),
    normality = .latents_normality_table,
    starts = function(x) x$starts)
}

#' The parameter tables of a skew-normal profile fit
#'
#' The mean of a profile is `location + skew * sqrt(2 / pi)` and its
#' covariance `scale + (1 - 2 / pi) * skew skew'`.
#'
#' @param x The fit.
#' @param common The tables shared with the t fit.
#' @return A named list of functions of the fit.
#' @noRd
.lpa_sn_catalogue <- function(x, common) {
  profiles <- seq_len(x$n_profiles)
  c(list(
    profiles = function(x) do.call(rbind, lapply(profiles, function(k) {
      skew <- x$parameters$skews[k, ]
      scale <- diag(x$parameters$scales[[k]])
      data.frame(profile = k, variable = x$vars,
                 mean = x$parameters$means[k, ] + skew * sqrt(2 / pi),
                 location = x$parameters$means[k, ], skew = skew, scale = scale,
                 variance = scale + (1 - 2 / pi) * skew^2)
    })),
    covariances = function(x) do.call(rbind, lapply(profiles, function(k) {
      scale <- x$parameters$scales[[k]]
      implied <- scale + (1 - 2 / pi) * tcrossprod(x$parameters$skews[k, ])
      lower <- which(lower.tri(scale, diag = TRUE), arr.ind = TRUE)
      data.frame(profile = k, variable_1 = x$vars[lower[, "col"]],
                 variable_2 = x$vars[lower[, "row"]], scale = scale[lower],
                 covariance = implied[lower])
    }))), common)
}

#' The parameter tables of a skew-t profile fit
#'
#' With `b = sqrt(df / pi) * gamma((df - 1) / 2) / gamma(df / 2)`, the mean of
#' a profile is `location + b * skew` (degrees of freedom above 1) and its
#' covariance `df / (df - 2) * (scale + skew skew') - b^2 * skew skew'` (above
#' 2); they are `NA` where they do not exist.
#'
#' @param x The fit.
#' @return A named list of functions of the fit.
#' @noRd
.lpa_st_catalogue <- function(x) {
  profiles <- seq_len(x$n_profiles)
  shift <- function(df) if (df > 1) sqrt(df / pi) * exp(lgamma((df - 1) / 2) - lgamma(df / 2)) else NA_real_
  implied <- function(k) {
    df <- x$parameters$df[[k]]
    skew <- x$parameters$skews[k, ]
    if (df <= 2) return(matrix(NA_real_, length(skew), length(skew)))
    df / (df - 2) * (x$parameters$scales[[k]] + tcrossprod(skew)) - shift(df)^2 * tcrossprod(skew)
  }
  list(
    profiles = function(x) do.call(rbind, lapply(profiles, function(k) {
      skew <- x$parameters$skews[k, ]
      df <- x$parameters$df[[k]]
      data.frame(profile = k, variable = x$vars,
                 mean = x$parameters$means[k, ] + skew * shift(df),
                 location = x$parameters$means[k, ], skew = skew,
                 scale = diag(x$parameters$scales[[k]]), variance = diag(implied(k)), df = df)
    })),
    covariances = function(x) do.call(rbind, lapply(profiles, function(k) {
      scale <- x$parameters$scales[[k]]
      lower <- which(lower.tri(scale, diag = TRUE), arr.ind = TRUE)
      data.frame(profile = k, variable_1 = x$vars[lower[, "col"]],
                 variable_2 = x$vars[lower[, "row"]], scale = scale[lower],
                 covariance = implied(k)[lower])
    })))
}

#' @noRd
#' @export
get_results.latents_lpa_distribution <- function(x, what = NULL, ...) {
  catalogue <- .lpa_distribution_catalogue(x)
  .latents_require("this fit's tables take no further arguments" = ...length() == 0L)
  what <- .multilpa_match_table(what, names(catalogue))
  titles <- c(profiles = "Profile means and scales", covariances = "Scale matrices",
              degrees_of_freedom = "Degrees of freedom",
              profile_probabilities = "Profile sizes", fit = "Model fit",
              posteriors = "Posterior probabilities", normality = "", starts = "Starts")
  build <- function(name) {
    table <- catalogue[[name]](x)
    row.names(table) <- NULL
    if (inherits(table, "latents_table")) table else
      .latents_table(table, title = titles[[name]])
  }
  if (identical(what, "all")) return(lapply(stats::setNames(nm = names(catalogue)), build))
  build(what)
}

#' @noRd
#' @export
as.data.frame.latents_lpa_distribution <- function(x, row.names = NULL, optional = FALSE,
                                                   what = NULL, ...) {
  as.data.frame(.latents_plain_table(get_results(x, what = what)), row.names = row.names,
                optional = optional)
}

#' A results table as a plain data frame
#' @param table A `latents_table`.
#' @return The data frame without the table class and display attributes.
#' @noRd
.latents_plain_table <- function(table) {
  stopifnot("`table` must be a data frame" = is.data.frame(table))
  class(table) <- "data.frame"
  attr(table, "title") <- NULL
  attr(table, "display") <- NULL
  attr(table, "level") <- NULL
  table
}

#' @noRd
#' @export
print.latents_lpa_distribution <- function(x, ...) {
  fit <- .latents_plain_table(get_results(x, "fit"))
  cat(sprintf("Latent profile analysis with multivariate %s profiles: %d profile%s\n",
              c(t = "t", skew_normal = "skew-normal", skew_t = "skew-t")[[x$distribution]],
              x$n_profiles, if (x$n_profiles == 1L) "" else "s"))
  cat(sprintf("%d observations, %d indicators; %s scale matrices, %s across profiles\n",
              x$n_observations, length(x$vars), x$design$covariance_model,
              x$design$variance_model))
  if (x$distribution %in% c("t", "skew_t")) {
    cat(sprintf("Degrees of freedom: %s (%s)\n",
                paste(formatC(x$parameters$df, format = "f", digits = 2), collapse = ", "),
                if (is.null(x$design$df_fixed)) x$design$df_model else "fixed"))
  }
  cat(sprintf("Log likelihood %.3f, %d parameters, AIC %.2f, BIC %.2f%s\n",
              fit$log_likelihood, fit$n_parameters, fit$aic, fit$bic,
              if (isTRUE(x$converged)) "" else " (not converged)"))
  if (isTRUE(x$boundary)) cat("Boundary fit: a scale variance is at min_variance.\n")
  cat("\n")
  print(get_results(x, "profiles"))
  cat(sprintf("\nFurther tables: get_results(fit, what = ) with %s.\n",
              paste(sprintf("\"%s\"", setdiff(names(.lpa_distribution_catalogue(x)),
                                                "profiles")), collapse = ", ")))
  invisible(x)
}

#' @noRd
#' @export
summary.latents_lpa_distribution <- function(object, ...) {
  get_results(object, what = "all")
}

#' @noRd
#' @export
logLik.latents_lpa_distribution <- function(object, ...) {
  structure(object$log_likelihood, df = object$n_parameters,
            nobs = object$n_observations, class = "logLik")
}
