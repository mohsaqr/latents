# Rotation of the exploratory factor mixtures beyond the mixture of factor
# analysers of rows (R/factor-rotation.R): the exploratory models of Clark et
# al. (2013), and the factor mixtures with covariates
# (R/factor-mixture-structural.R).
#
# In profile k the indicators are y = nu_k + K_k x + Lambda_k eta + e with
# eta = alpha_k + Gamma_k x + zeta, Var(zeta) = Psi_k and Var(e) = Theta_k.
# An exploratory model is estimated in one identified form (canonical loadings
# and Psi = I for a mixture of factor analysers, reference indicators and a
# free Psi_k for a model of Clark et al.), and it is the same model under any
# nonsingular transformation of its factors: eta* = W eta has loadings
# Lambda W^-1, covariance W Psi W', means W alpha and regressions W Gamma.
#
# A rotation chooses W in two steps.
#
# * The scale. The factors of a reference profile get the covariance I:
#   Psi_r = S S' with S the lower Cholesky factor, and A = Lambda_r S are the
#   unrotated loadings of factors of variance one.
# * The rotation. T minimizes the criterion of L = A T^-T over the orthogonal
#   or the oblique rotations, as for a mixture of factor analysers, and P
#   orders and signs the factors. W = (T P)' S^-1.
#
# Loadings that vary across profiles are rotated profile by profile, each
# profile its own reference: every profile's factors have variance one (Mplus
# TYPE = MIXTURE EFA). Loadings equal across profiles have one rotation, and
# the reference is the first profile as fitted: its factors have variance one
# and correlations T'T, and every other profile's factors the covariance
# W Psi_k W', free (the first group of a multiple-group exploratory structural
# equation model in Mplus; a class whose factor variances are fixed at one in
# Latent GOLD). When the factor covariances are equal across profiles every
# profile is the reference.
#
# The standard errors are the delta method's. The rotated values are
# functions of the model's coordinates through S, through the rows' scales
# and through T, which the stationarity conditions of the criterion define
# implicitly: T moves with the standardized loadings by the exact derivative
# of that implicit function (`.rotation_derivative()`), and the values are
# differentiated with T moving so.
#
# Asparouhov, T., & Muthen, B. (2009). Exploratory structural equation
# modeling. Structural Equation Modeling, 16, 397-438.
# Clark, S. L., Muthen, B., Kaprio, J., D'Onofrio, B. M., Viken, R., & Rose,
# R. J. (2013). Models and strategies for factor mixture analysis: An example
# concerning the structure underlying psychological disorders. Structural
# Equation Modeling, 20, 681-703.
# De Roover, K., & Vermunt, J. K. (2019). On the exploratory road to
# unraveling factor loading non-invariance: A new multigroup rotation
# approach. Structural Equation Modeling, 26, 905-923.

#' Whether a fit's rotation is that of this file
#' @param x A fitted model.
#' @return `TRUE` for a factor mixture with covariates, for one of
#'   categorical indicators and for a model of Clark et al.; `FALSE` for a
#'   mixture of factor analysers of rows, whose rotation is
#'   R/factor-rotation.R's.
#' @noRd
.rotation_is_model <- function(x) {
  inherits(x, c("latents_fmm_structural", "latents_fmm_categorical",
                "latents_fmm_two_level")) ||
    .latents_is_clark_structure(x$covariance_structure)
}

#' The profiles' matrices of a Clark fit from its chart coordinates
#' @param phi The chart coordinates (`.latents_clark_chart_encode()`).
#' @param chart From `.latents_clark_chart()`.
#' @return One list per profile: `lambda` (d by q), `psi` (q by q), `alpha`
#'   (q), `gamma` (q by 0), `kappa` (d by 0) and `unique` (d).
#' @noRd
.rotation_clark_parts <- function(phi, chart) {
  stopifnot("`phi` must carry one value per chart coordinate" =
              is.numeric(phi) && length(phi) == chart$width,
            "a rotated model has factor variances" = chart$phi_rows > 0L)
  phi <- unname(phi)
  d <- chart$d
  q <- chart$q
  k <- chart$k
  at <- function(block, row, size) chart$offsets[[block]] + (row - 1L) * size + seq_len(size)
  loadings <- lapply(seq_len(chart$loading_rows), function(row) {
    block <- chart$fixed_loadings
    block[chart$positions] <- phi[at("loadings", row, chart$per_loadings)]
    block
  })
  on_diagonal <- chart$phi_positions[, 1L] == chart$phi_positions[, 2L]
  covariances <- lapply(seq_len(chart$phi_rows), function(row) {
    values <- phi[at("factor_covariances", row, chart$per_phi)]
    values[on_diagonal] <- exp(values[on_diagonal])
    block <- matrix(0, q, q)
    block[chart$phi_positions] <- values
    block[chart$phi_positions[, c(2L, 1L), drop = FALSE]] <- values
    block
  })
  uniquenesses <- lapply(seq_len(chart$uniqueness_rows), function(row) {
    exp(phi[at("uniquenesses", row, d)])
  })
  means <- if (chart$intercepts_shared) {
    rbind(numeric(q), matrix(phi[chart$offsets[["factor_means"]] +
                                   seq_len(chart$widths[["factor_means"]])],
                             k - 1L, q, byrow = TRUE))
  } else matrix(0, k, q)
  lapply(seq_len(k), function(profile) {
    list(lambda = loadings[[chart$loadings_of[profile]]],
         psi = covariances[[chart$phi_of[profile]]], alpha = means[profile, ],
         gamma = matrix(0, q, 0L), kappa = matrix(0, d, 0L),
         unique = uniquenesses[[chart$uniqueness_of[profile]]])
  })
}

#' A fit as the rotation reads it
#'
#' The model's coordinates, the matrices of every profile as a function of
#' them, and the covariance of the coordinates.
#' @param x A model of Clark et al. (`multilpa`), a `latents_fmm_structural`
#'   fit or a `latents_fmm_categorical` fit of several factors
#'   (R/factor-rotation-categorical.R).
#' @return A list with the sizes `k`, `d`, `q`, `vars`, `factors` (the names
#'   the tables show), `covariates`, `loadings_shared`, `has_means` (factor
#'   means are estimated), `covariances_shared` (the factor covariances are
#'   equal across profiles),
#'   `theta` (the coordinates, named as the covariance names them), `parts`
#'   (a function of the coordinates: one list per profile of `lambda`, `psi`,
#'   `alpha`, `gamma`, `kappa` and `unique`), `moments` (the covariance of the
#'   covariates in each profile) and `covariance` (a function of `data` and
#'   `vcov_type`: the covariance of the coordinates followed by the lower
#'   triangles of the profiles' covariate covariances, or `NULL`).
#' @noRd
.rotation_model <- function(x) {
  if (inherits(x, "latents_fmm_categorical")) return(.rotation_categorical_model(x))
  if (inherits(x, "latents_fmm_two_level")) return(.rotation_two_level_model(x))
  if (inherits(x, "latents_fmm_structural")) {
    spec <- x$spec
    return(list(
      k = spec$k, d = spec$d, q = spec$q, vars = spec$vars, factors = spec$factor_names,
      covariates = spec$covariates, loadings_shared = spec$factor$loadings_shared,
      has_means = isTRUE(spec$factor$intercepts_shared),
      covariances_shared = !identical(spec$factor$factor_variances, "varying"),
      theta = x$coefficients,
      parts = function(theta) {
        lapply(.fms_unpack(theta, spec)$profiles, function(part) {
          list(lambda = part$lambda, psi = part$psi, alpha = part$alpha,
               gamma = part$gamma, kappa = part$kappa, unique = part$theta)
        })
      },
      moments = x$covariate_moments$profiles,
      # The covariates' covariances are estimates too: normal theory's and
      # independent of the coordinates, as the standardized table takes them
      # and as Mplus computes them under ML and MLR
      # (`.fms_standardized_table()`).
      covariance = function(data = NULL, vcov_type = NULL) {
        covariance <- .fms_covariance(x, vcov_type %||% "observed")
        if (is.null(covariance)) return(NULL)
        .fms_standardizer(x, covariance)$covariance
      }))
  }
  encoded <- .latents_clark_chart_encode(x)
  chart <- encoded$chart
  names <- .multilpa_parameter_names(.multilpa_tidy_labels(names(encoded$values), x))
  list(
    k = chart$k, d = chart$d, q = chart$q, vars = .multilpa_continuous_names(x),
    factors = .latents_fit_factor_names(x), covariates = character(),
    loadings_shared = chart$loadings_shared, has_means = chart$intercepts_shared,
    covariances_shared = chart$phi_rows == 1L,
    theta = stats::setNames(unname(encoded$values), names),
    parts = function(theta) .rotation_clark_parts(theta, chart),
    moments = rep(list(matrix(0, 0L, 0L)), chart$k),
    covariance = function(data = NULL, vcov_type = NULL) {
      covariance <- .latents_factor_covariance(x, data, vcov_type)
      if (is.null(covariance)) return(NULL)
      stopifnot("the covariance must name the model's coordinates" =
                  all(names %in% rownames(covariance)))
      covariance[names, names, drop = FALSE]
    })
}

#' The loading matrices of a model that are rotated, with their scales
#'
#' One block for loadings equal across profiles and one per profile
#' otherwise. A block's unrotated loadings are those of factors with the
#' covariance I in its reference profile.
#' @param model From `.rotation_model()`.
#' @param parts The profiles' matrices (`model$parts()`).
#' @param reference The reference profile of a block of several profiles.
#' @return A list of blocks: `profiles`, `reference`, `scale` (S, the lower
#'   Cholesky factor of the reference profile's factor covariance),
#'   `loadings` (`Lambda S`) and `uniquenesses` (the unique variances of the
#'   block's profiles, one row per profile).
#' @noRd
.rotation_model_blocks <- function(model, parts, reference = 1L) {
  groups <- if (model$loadings_shared) list(seq_len(model$k)) else as.list(seq_len(model$k))
  lapply(groups, function(profiles) {
    anchor <- if (length(profiles) == 1L) profiles else reference
    scale <- t(chol(parts[[anchor]]$psi))
    list(profiles = profiles, reference = anchor, scale = scale,
         loadings = parts[[anchor]]$lambda %*% scale,
         uniquenesses = do.call(rbind, lapply(parts[profiles], `[[`, "unique")))
  })
}

#' The standardized loadings a block's criterion is minimized over
#'
#' The rows are scaled as `.latents_rotation_scale()` scales them, with the
#' communality of the reference profile's factors: under `"correlation"` by
#' the indicator's model variance given the covariates, the unique variance
#' being the mean of the block's profiles'.
#' @param block One block of `.rotation_model_blocks()`.
#' @param standardize The rule.
#' @return The d by q matrix handed to the criterion.
#' @noRd
.rotation_model_standardized <- function(block, standardize) {
  block$loadings / sqrt(.latents_rotation_scale(block$loadings, block$uniquenesses,
                                                standardize))
}

#' Refuse a rotation a model with covariates does not have
#'
#' A rotation mixes the factors, so a covariate that predicts one factor
#' predicts every rotated factor: the regressions must give every factor the
#' same covariates.
#' @param spec From `.fms_spec()`.
#' @return `NULL`, invisibly; raises `latents_bad_argument`.
#' @noRd
.rotation_check_regressions <- function(spec) {
  free <- lapply(spec$gamma, function(index) index > 0L)
  whole <- all(vapply(free, function(cells) {
    all(colSums(cells) %in% c(0L, nrow(cells)))
  }, logical(1)))
  reason <- if (length(spec$endogenous) > 0L) {
    paste("a regression of one factor on another orders the factors, and a",
          "rotation mixes them. Leave the factors out of the right-hand sides of",
          "`factor_regressions`.")
  } else if (!whole) {
    paste("a rotation mixes the factors, so a covariate that predicts one factor",
          "predicts every rotated factor. Regress every factor on the same",
          "covariates in `factor_regressions`.")
  }
  if (is.null(reason)) return(invisible(NULL))
  stop(errorCondition(sprintf("`rotation` cannot be applied: %s", reason),
                      class = "latents_bad_argument", call = NULL))
}

#' Rotate the loadings of a model of Clark et al. or one with covariates
#'
#' Each block (`.rotation_model_blocks()`) is rotated on its own, as
#' `.latents_rotate_fit()` rotates a mixture of factor analysers.
#' @param fit The fitted model.
#' @param spec From `.latents_rotation_spec()`, or `NULL`.
#' @return The fit with `rotation`: the specification, `blocks` (one
#'   `.rotation_search()` result per block), `block_of` (each profile's
#'   block) and `reference` (the reference profile of loadings equal across
#'   profiles). Warns as `.latents_rotate_fit()` does.
#' @noRd
.latents_rotate_model <- function(fit, spec) {
  if (is.null(spec)) return(fit)
  fit$rotation <- .rotation_model_solve(.rotation_model(fit), spec)
  .latents_rotation_warn(fit$rotation)
  fit
}

#' Find the rotation of a model
#' @param model From `.rotation_model()`.
#' @param spec From `.latents_rotation_spec()`.
#' @return The fit's `rotation` (see `.latents_rotate_model()`).
#' @noRd
.rotation_model_solve <- function(model, spec) {
  .latents_local_seed(spec$seed)
  reference <- spec$reference %||% 1L
  blocks <- .rotation_model_blocks(model, model$parts(model$theta), reference)
  solved <- lapply(blocks, function(block) {
    standardized <- .rotation_model_standardized(block, spec$standardize)
    found <- .rotation_search(standardized, spec)
    # A minimum whose stationarity conditions cannot be differentiated has no
    # delta method either.
    found$identified <- found$identified &&
      !is.null(.rotation_derivative(standardized, found$rotation, spec))
    found
  })
  spec$reference <- NULL
  c(spec, list(
    blocks = solved,
    block_of = if (model$loadings_shared) rep(1L, model$k) else seq_len(model$k),
    reference = reference))
}

#' How a rotation moves with the model's coordinates
#'
#' At the estimate, for each block: the standardized loadings and the
#' derivative of the rotation with respect to them.
#' @param model From `.rotation_model()`.
#' @param rotation The fit's `rotation`.
#' @return One list per block, `standardized` and `by_loadings`; `NULL` when
#'   a block's rotation is not a converged, identified minimum.
#' @noRd
.rotation_model_tangent <- function(model, rotation) {
  blocks <- .rotation_model_blocks(model, model$parts(model$theta), rotation$reference)
  found <- lapply(seq_along(blocks), function(block) {
    solved <- rotation$blocks[[block]]
    if (!isTRUE(solved$converged) || !isTRUE(solved$identified)) return(NULL)
    standardized <- .rotation_model_standardized(blocks[[block]], rotation$standardize)
    by_loadings <- .rotation_derivative(standardized, solved$rotation, rotation)
    if (is.null(by_loadings)) NULL else
      list(standardized = standardized, by_loadings = by_loadings)
  })
  if (any(vapply(found, is.null, logical(1)))) NULL else found
}

#' The rotated matrices of every profile
#'
#' @param model From `.rotation_model()`.
#' @param parts The profiles' matrices (`model$parts()`).
#' @param rotation The fit's `rotation`.
#' @param tangent `NULL` for the rotation as it was found, or
#'   `.rotation_model_tangent()`: the rotation then moves with the
#'   standardized loadings, to first order, as the minimum of the criterion
#'   does.
#' @return One list per profile: `loadings` (d by q), `covariance` (q by q,
#'   of the rotated factors given the covariates), `means` (q),
#'   `regressions` (q by covariates), `transform` (`W`: the rotated factors
#'   are `W eta`) and the profile's own `lambda`, `psi`, `gamma`, `kappa` and
#'   `unique`.
#' @noRd
.rotation_model_rotated <- function(model, parts, rotation, tangent = NULL) {
  q <- model$q
  blocks <- .rotation_model_blocks(model, parts, rotation$reference)
  turned <- lapply(seq_along(blocks), function(index) {
    block <- blocks[[index]]
    solved <- rotation$blocks[[index]]
    turn <- solved$rotation
    if (!is.null(tangent)) {
      change <- .rotation_model_standardized(block, rotation$standardize) -
        tangent[[index]]$standardized
      turn <- turn + matrix(tangent[[index]]$by_loadings %*% as.vector(change), q, q)
    }
    move <- turn %*% solved$arrange
    list(loadings = block$loadings %*% t(solve(move)),
         transform = crossprod(move, solve(block$scale)))
  })
  lapply(seq_len(model$k), function(profile) {
    block <- turned[[rotation$block_of[profile]]]
    part <- parts[[profile]]
    transform <- block$transform
    c(list(loadings = block$loadings,
           covariance = transform %*% part$psi %*% t(transform),
           means = drop(transform %*% part$alpha),
           regressions = transform %*% part$gamma, transform = transform),
      part[c("lambda", "psi", "gamma", "kappa", "unique")])
  })
}

#' The standardized rotated values of one profile
#'
#' Mplus's three standardizations of the rotated solution, as
#' `.fms_standardize()` gives them for the form the model is estimated in: a
#' loading is `L sd(eta*) / sd(y)` (`stdyx`, `stdy`) or `L sd(eta*)` (`std`),
#' a factor mean `alpha* / sd(eta*)`, a covariance of two factors (given the
#' covariates) over their standard deviations, a regression of a factor on a
#' covariate `gamma* sd(x) / sd(eta*)` (`stdyx`) or `gamma* / sd(eta*)`. The
#' variances are the model's in the profile: `Var(eta*) = W (Gamma S Gamma' +
#' Psi) W'` and `Var(y)`, which does not depend on the rotation.
#' @param rotated One profile of `.rotation_model_rotated()`.
#' @param moment The covariance of the covariates in the profile.
#' @return A list of `stdyx`, `stdy` and `std`, each a list of `loadings` (d
#'   by q), `means` (q), `covariance` (q by q) and `regressions` (q by
#'   covariates), and `r_squared` (q: the share of each rotated factor's
#'   variance that the covariates explain).
#' @noRd
.rotation_model_standardize <- function(rotated, moment) {
  transform <- rotated$transform
  explained <- rotated$gamma %*% moment %*% t(rotated$gamma)
  total <- diag(transform %*% (explained + rotated$psi) %*% t(transform))
  slopes <- rotated$kappa + rotated$lambda %*% rotated$gamma
  variance <- diag(slopes %*% moment %*% t(slopes)) +
    rowSums((rotated$lambda %*% rotated$psi) * rotated$lambda) + rotated$unique
  sd_factor <- sqrt(total)
  sd_x <- sqrt(diag(moment))
  by_factor <- sweep(rotated$loadings, 2L, sd_factor, "*")
  kind <- function(indicators, covariates) {
    list(loadings = if (indicators) by_factor / sqrt(variance) else by_factor,
         means = rotated$means / sd_factor,
         covariance = rotated$covariance / tcrossprod(sd_factor),
         regressions = if (covariates) {
           sweep(rotated$regressions / sd_factor, 2L, sd_x, "*")
         } else rotated$regressions / sd_factor)
  }
  list(stdyx = kind(TRUE, TRUE), stdy = kind(TRUE, FALSE), std = kind(FALSE, FALSE),
       r_squared = 1 - diag(rotated$covariance) / total)
}

#' Every rotated value of a model as one vector, and where each sits
#'
#' @param model From `.rotation_model()`.
#' @param rotation The fit's `rotation`.
#' @return A list with `layout`, one row per value (`table`: `"loadings"`,
#'   `"factor_covariances"`, `"factor_correlations"`, `"factor_means"`,
#'   `"factor_regressions"`, the same with the suffix `.stdyx`, `.stdy` or
#'   `.std`, and `"r_squared"`; `profile`, `first`, `second`), and `values`,
#'   a function of the coordinates followed by the lower triangles of the
#'   profiles' covariate covariances, and of the tangent.
#' @noRd
.rotation_model_values <- function(model, rotation) {
  d <- model$d
  q <- model$q
  k <- model$k
  px <- length(model$covariates)
  pairs <- which(lower.tri(diag(q), diag = TRUE), arr.ind = TRUE)
  lower <- which(lower.tri(diag(px), diag = TRUE))
  n_theta <- length(model$theta)
  cells <- function(table, first, second) {
    data.frame(table = rep(table, length(first)), first = first,
               second = rep_len(second, length(first)), stringsAsFactors = FALSE)
  }
  one <- rbind(
    cells("loadings", rep(model$vars, times = q), rep(model$factors, each = d)),
    cells("factor_covariances", model$factors[pairs[, 2L]], model$factors[pairs[, 1L]]),
    cells("factor_correlations", model$factors[pairs[, 2L]], model$factors[pairs[, 1L]]),
    cells("factor_means", model$factors, NA_character_),
    cells("factor_regressions", rep(model$factors, times = px),
          rep(model$covariates, each = q)))
  kinds <- c("stdyx", "stdy", "std")
  standardized <- do.call(rbind, lapply(kinds, function(kind) {
    part <- one[one$table != "factor_correlations", , drop = FALSE]
    part$table <- paste(part$table, kind, sep = ".")
    part
  }))
  per_profile <- rbind(one, standardized, cells("r_squared", model$factors, NA_character_))
  layout <- data.frame(profile = rep(seq_len(k), each = nrow(per_profile)),
                       per_profile[rep(seq_len(nrow(per_profile)), times = k), ],
                       row.names = NULL, stringsAsFactors = FALSE)
  values <- function(point, tangent = NULL) {
    moments <- lapply(seq_len(k), function(profile) {
      moment <- matrix(0, px, px)
      moment[lower] <- point[n_theta + (profile - 1L) * length(lower) + seq_along(lower)]
      moment + t(moment) - diag(diag(moment), px)
    })
    rotated <- .rotation_model_rotated(model, model$parts(point[seq_len(n_theta)]),
                                       rotation, tangent)
    unlist(lapply(seq_len(k), function(profile) {
      found <- rotated[[profile]]
      scaled <- .rotation_model_standardize(found, moments[[profile]])
      deviation <- sqrt(diag(found$covariance))
      c(as.vector(found$loadings), found$covariance[pairs],
        (found$covariance / tcrossprod(deviation))[pairs], found$means,
        as.vector(found$regressions),
        unlist(lapply(scaled[kinds], function(kind) {
          c(as.vector(kind$loadings), kind$covariance[pairs], kind$means,
            as.vector(kind$regressions))
        }), use.names = FALSE),
        scaled$r_squared)
    }), use.names = FALSE)
  }
  list(layout = layout, values = values,
       point = c(unname(model$theta),
                 unlist(lapply(model$moments, function(moment) moment[lower]),
                        use.names = FALSE)))
}

#' The rotated values of a fit with their delta-method standard errors
#'
#' The covariance is that of the model's coordinates and of the covariates'
#' covariances in each profile (`.rotation_model()`): the standardized
#' loadings and regressions depend on the latter.
#' @param x A rotated fit of this file's models.
#' @param data,vcov_type As the tables take them.
#' @return The layout of `.rotation_model_values()` with `estimate` and
#'   `standard_error` (`NA` without a covariance or a converged and
#'   identified rotation, and for a value the rotation or the model holds
#'   fixed).
#' @noRd
.rotation_model_table <- function(x, data = NULL, vcov_type = NULL) {
  model <- .rotation_model(x)
  rotation <- x$rotation
  mapped <- .rotation_model_values(model, rotation)
  result <- mapped$layout
  result$estimate <- mapped$values(mapped$point)
  result$standard_error <- NA_real_
  covariance <- model$covariance(data, vcov_type)
  tangent <- .rotation_model_tangent(model, rotation)
  if (!is.null(covariance) && !is.null(tangent)) {
    joint <- unname(covariance)
    stopifnot("the covariance must be that of the rotated values' arguments" =
                nrow(joint) == length(mapped$point))
    jacobian <- .inference_numeric_jacobian(
      function(point) mapped$values(point, tangent), mapped$point,
      scale = sqrt(pmax(diag(joint), 0)))
    errors <- .inference_delta_se(jacobian, joint, form = "rowsums")
    # A value the rotation or the model holds (a factor variance of one in
    # the reference profile, a loading a target pins, the first profile's
    # factor means) moves with no coordinate: it is not an estimate and has
    # no error. Judged against the largest error, each in units of its own
    # (`.rotation_held()`): an indicator's standard deviation for its
    # loadings, one over a covariate's for its regressions.
    part <- model$parts(model$theta)[[1L]]
    spread <- stats::setNames(sqrt(rowSums((part$lambda %*% part$psi) * part$lambda) +
                                     part$unique), model$vars)
    spread_x <- stats::setNames(sqrt(diag(model$moments[[1L]])), model$covariates)
    table <- result$table
    unit <- rep(1, length(errors))
    of_indicator <- table %in% c("loadings", "loadings.std")
    unit[of_indicator] <- spread[result$first[of_indicator]]
    of_covariate <- table %in% paste0("factor_regressions", c("", ".stdy", ".std"))
    unit[of_covariate] <- 1 / spread_x[result$second[of_covariate]]
    errors[.rotation_held(errors, unit)] <- NA_real_
    result$standard_error <- errors
  }
  # Orthogonal factors correlate zero in their reference profile by
  # construction, exactly.
  if (rotation$orthogonal) {
    references <- !model$loadings_shared | model$covariances_shared |
      seq_len(model$k) == rotation$reference
    held <- references[result$profile] &
      result$table %in% c("factor_covariances", "factor_correlations") &
      !is.na(result$second) & result$first != result$second
    result$estimate[held] <- 0
    result$standard_error[held] <- NA_real_
  }
  result
}

#' The rotated loadings and transformations of a fit of this file's models
#' @param x A rotated fit.
#' @return As `.latents_rotated()`: one list per profile of `loadings`,
#'   `correlations`, `standardized` and `transform` (the rotated factors as
#'   combinations of the factors the model is estimated in).
#' @noRd
.rotation_model_summary <- function(x) {
  model <- .rotation_model(x)
  rotated <- .rotation_model_rotated(model, model$parts(model$theta), x$rotation)
  lapply(seq_len(model$k), function(profile) {
    found <- rotated[[profile]]
    deviation <- sqrt(diag(found$covariance))
    scaled <- .rotation_model_standardize(found, model$moments[[profile]])
    list(loadings = found$loadings,
         correlations = found$covariance / tcrossprod(deviation),
         covariance = found$covariance, means = found$means,
         standardized = scaled$stdyx$loadings, transform = found$transform)
  })
}

#' Pick one table of the rotated values
#' @param table From `.rotation_model_table()`.
#' @param name The table.
#' @return Its rows.
#' @noRd
.rotation_model_rows <- function(table, name) {
  data.frame(table[table$table == name, , drop = FALSE], row.names = NULL)
}

#' The rotated loadings table of a model of Clark et al.
#' @param x A rotated fit.
#' @param data,vcov_type As `.latents_loadings_frame()`.
#' @return One row per profile, indicator and factor.
#' @noRd
.rotation_model_loadings_frame <- function(x, data = NULL, vcov_type = NULL) {
  rows <- .rotation_model_rows(.rotation_model_table(x, data, vcov_type), "loadings")
  data.frame(profile = rows$profile, indicator = rows$first, factor = rows$second,
             loading = rows$estimate, standard_error = rows$standard_error, boundary = FALSE,
             stringsAsFactors = FALSE)
}

#' The factor correlations of a rotated model of Clark et al.
#' @inheritParams .rotation_model_loadings_frame
#' @return One row per profile and pair of factors.
#' @noRd
.rotation_model_correlation_frame <- function(x, data = NULL, vcov_type = NULL) {
  rows <- .rotation_model_rows(.rotation_model_table(x, data, vcov_type),
                               "factor_correlations")
  rows <- rows[rows$first != rows$second, , drop = FALSE]
  data.frame(profile = rows$profile, factor = rows$first, with = rows$second,
             correlation = rows$estimate, standard_error = rows$standard_error,
             row.names = NULL, stringsAsFactors = FALSE)
}

#' The factor means of a rotated model of Clark et al.
#' @inheritParams .rotation_model_loadings_frame
#' @return One row per profile and factor, as `.latents_factor_mean_frame()`.
#' @noRd
.rotation_model_mean_frame <- function(x, data = NULL, vcov_type = NULL) {
  rows <- .rotation_model_rows(.rotation_model_table(x, data, vcov_type), "factor_means")
  data.frame(profile = rows$profile, factor = rows$first, mean = rows$estimate,
             standard_error = rows$standard_error, boundary = FALSE, stringsAsFactors = FALSE)
}

#' The factor covariances of a rotated model of Clark et al.
#' @inheritParams .rotation_model_loadings_frame
#' @return One row per profile and pair of factors, as
#'   `.latents_factor_covariance_frame()`.
#' @noRd
.rotation_model_covariance_frame <- function(x, data = NULL, vcov_type = NULL) {
  rows <- .rotation_model_rows(.rotation_model_table(x, data, vcov_type),
                               "factor_covariances")
  data.frame(profile = rows$profile, factor = rows$first, with = rows$second,
             covariance = rows$estimate, standard_error = rows$standard_error,
             boundary = FALSE, stringsAsFactors = FALSE)
}

#' Wald columns of the rotated rows
#' @param rows Rows with `estimate` and `standard_error`.
#' @param level The level of the interval.
#' @return A data frame: `estimate`, `standard_error`, `statistic`, `p_value`,
#'   `conf_low`, `conf_high`, `boundary` (`FALSE`).
#' @noRd
.rotation_model_wald <- function(rows, level) {
  found <- .inference_wald(rows$estimate, rows$standard_error, level)
  data.frame(estimate = found$estimate, standard_error = found$std_error,
             statistic = found$statistic, p_value = found$p_value,
             conf_low = found$conf_low, conf_high = found$conf_high,
             # A rotated value is a function of several estimates.
             boundary = FALSE)
}

#' The rotated rows of a standardized table
#'
#' @param table From `.rotation_model_table()`.
#' @param kinds The standardizations wanted.
#' @param level The level of the interval.
#' @param model From `.rotation_model()`.
#' @return The rows of the loadings, factor means, factor covariances and
#'   factor regressions in the columns of the standardized table.
#' @noRd
.rotation_model_standardized_rows <- function(table, kinds, level, model) {
  parameter <- c(loadings = "loading", factor_means = "factor_mean",
                 factor_covariances = "factor_covariance",
                 factor_regressions = "factor_regression")
  kept <- names(parameter)[c(TRUE, model$has_means, TRUE, length(model$covariates) > 0L)]
  do.call(rbind, lapply(kinds, function(kind) {
    do.call(rbind, lapply(kept, function(name) {
      plain <- .rotation_model_rows(table, name)
      scaled <- .rotation_model_rows(table, paste(name, kind, sep = "."))
      data.frame(profile = plain$profile, parameter = parameter[[name]],
                 outcome = plain$first, term = plain$second, standardization = kind,
                 unstandardized = plain$estimate, .rotation_model_wald(scaled, level),
                 row.names = NULL, stringsAsFactors = FALSE)
    }))
  }))
}

#' The standardized table of a rotated model
#'
#' The table of the form the model is estimated in, its loadings, factor
#' means, factor covariances and factor regressions replaced by the rotated
#' ones. Intercepts, unique variances and direct effects do not depend on the
#' rotation.
#' @param x A rotated fit of this file's models.
#' @param canonical The standardized table of the estimated form.
#' @param data,level,vcov_type As the standardized table's.
#' @return The standardized table.
#' @noRd
.rotation_model_standardized_table <- function(x, canonical, data, level, vcov_type) {
  model <- .rotation_model(x)
  kinds <- unique(canonical$standardization)
  rotated <- .rotation_model_standardized_rows(
    .rotation_model_table(x, data, vcov_type), kinds, level, model)
  kept <- canonical[!canonical$parameter %in% unique(rotated$parameter) &
                      !canonical$parameter %in% c("factor_mean", "factor_covariance"), ,
                    drop = FALSE]
  result <- rbind(kept, rotated[names(kept)])
  parameters <- c("intercept", "loading", "unique_variance", "factor_mean",
                  "factor_covariance", "factor_regression", "direct_effect")
  data.frame(result[order(match(result$standardization, kinds), result$profile,
                          match(result$parameter, parameters)), , drop = FALSE],
             row.names = NULL)
}

#' The standardized table of a rotated model of Clark et al.
#'
#' The rotated rows take the covariance of the `"loadings"` table, as those
#' of a rotated mixture of factor analysers do
#' (`.latents_rotated_standardized()`).
#' @param x A rotated `multilpa` fit of a model of Clark et al.
#' @param data,level,vcov_type As the standardized table's.
#' @return The standardized table.
#' @noRd
.rotation_clark_standardized <- function(x, data, level, vcov_type) {
  withheld <- NULL
  canonical <- withCallingHandlers(
    .fms_view_table(x, "standardized", data, level, vcov_type),
    latents_no_standard_errors = function(notice) {
      withheld <<- conditionMessage(notice)
      invokeRestart("muffleMessage")
    })
  chosen <- vcov_type %||% if (!.latents_is_weighted(x) && !.latents_has_design(x)) "observed"
  result <- .rotation_model_standardized_table(x, canonical, data, level, chosen)
  if (!is.null(withheld) && any(!is.na(result$standard_error))) {
    .multilpa_notice(sub("No standard errors in this table",
                         "No standard errors for the intercepts and unique variances in this table",
                         trimws(withheld), fixed = TRUE),
                     class = "latents_no_standard_errors")
  }
  result
}

#' One rotated table of a factor mixture with covariates
#' @param fit A rotated `latents_fmm_structural` fit.
#' @param what The table.
#' @param level,vcov_type The interval's level and the covariance.
#' @return A data frame, or `NULL` for a table the rotation does not change.
#' @noRd
.rotation_structural_table <- function(fit, what, level, vcov_type) {
  changed <- c("loadings", "factor_means", "factor_covariances", "factor_regressions",
               "factor_correlations", "rotation", "standardized", "r_squared")
  if (!what %in% changed) return(NULL)
  if (identical(what, "rotation")) return(.latents_rotation_frame(fit))
  table <- .rotation_model_table(fit, NULL, vcov_type)
  model <- .rotation_model(fit)
  measured <- c("standard_error", "conf_low", "conf_high", "boundary")
  pick <- function(name, columns, value) {
    rows <- .rotation_model_rows(table, name)
    frame <- data.frame(profile = rows$profile, rows[c("first", "second")[seq_along(columns)]],
                        rows$estimate, .rotation_model_wald(rows, level)[measured],
                        row.names = NULL, stringsAsFactors = FALSE)
    names(frame)[1L + seq_along(columns)] <- columns
    names(frame)[2L + length(columns)] <- value
    frame
  }
  switch(what,
    loadings = pick("loadings", c("indicator", "factor"), "loading"),
    factor_means = pick("factor_means", "factor", "mean"),
    factor_covariances = pick("factor_covariances", c("factor", "with"), "covariance"),
    factor_regressions = pick("factor_regressions", c("factor", "predictor"), "estimate"),
    factor_correlations = {
      rows <- .rotation_model_rows(table, "factor_correlations")
      rows <- rows[rows$first != rows$second, , drop = FALSE]
      data.frame(profile = rows$profile, factor = rows$first, with = rows$second,
                 correlation = rows$estimate, standard_error = rows$standard_error,
                 row.names = NULL, stringsAsFactors = FALSE)
    },
    standardized = .rotation_model_standardized_table(
      fit, .fms_standardized_table(fit, level, vcov_type), NULL, level, vcov_type),
    r_squared = {
      canonical <- .fms_standardized_table(fit, level, vcov_type, r_squared = TRUE)
      rows <- .rotation_model_rows(table, "r_squared")
      wald <- .rotation_model_wald(rows, level)
      at <- match(paste(canonical$profile, canonical$variable),
                  paste(rows$profile, rows$first))
      factors <- canonical$kind == "factor"
      canonical$r_squared[factors] <- wald$estimate[at[factors]]
      canonical$standard_error[factors] <- wald$standard_error[at[factors]]
      canonical$conf_low[factors] <- wald$conf_low[at[factors]]
      canonical$conf_high[factors] <- wald$conf_high[at[factors]]
      canonical
    })
}
