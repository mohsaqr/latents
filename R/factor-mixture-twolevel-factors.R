# Two-level factor mixtures of continuous indicators with several factors of
# the person, with direct effects of covariates on the indicators, and their
# rotation (R/factor-mixture-twolevel.R holds the model and its search).
#
# Several factors. Person i of cluster j in profile c:
#
#   y_ij = nu_c + K_c x_ij + lambda_b (alpha_c + b_j) + Lambda eta_ij + e_ij,
#   eta_ij ~ N(0, Psi_c),  e_ij ~ N(0, Theta_c diagonal).
#
# Lambda is d by q and exploratory. It is estimated with reference indicators:
# the first q rows are the identity, the others free, and Psi_c is a free
# covariance matrix, the same in every profile or one per profile. Psi_c =
# L_c L_c' with L_c lower triangular, its diagonal held as logarithms. The
# model is the same under any nonsingular transformation of the factors,
# which `fmm(rotation = )` chooses (R/factor-rotation-models.R).
#
# The person's factors are integrated in closed form: given the cluster
# effect the indicators are normal with covariance Sigma_c = Lambda Psi_c
# Lambda' + Theta_c, and the log density is a quadratic in the cluster effect
# as with one factor (`.ftl_gaussian()`).
#
# Direct effects. K_c is zero but for the effects named in `direct_effects`,
# each the same in every profile or one per profile. The covariates are
# scaled and not centred: with intercepts equal across profiles and effects
# that differ, a centred covariate would be another model.

#' Where the loadings and factor covariances of several factors sit
#' @param vars Indicator names.
#' @param n_factors The number of factors of the person, two or more.
#' @param n_profiles The number of profiles.
#' @param varying Whether every profile has its own factor covariances.
#' @param take The function of `.ftl_spec()` that gives names their positions.
#' @return A list with `within` (indicators by factors, `NA` in the rows of
#'   the reference indicators) and `chol` (profiles by the entries of the
#'   lower triangle, column by column).
#' @noRd
.ftl_wide_index <- function(vars, n_factors, n_profiles, varying, take) {
  d <- length(vars)
  q <- n_factors
  factors <- sprintf("factor_%d", seq_len(q))
  within <- matrix(NA_integer_, d, q)
  within[-seq_len(q), ] <- take(sprintf("loading.within.%s.%s", rep(factors, each = d - q),
                                        rep(vars[-seq_len(q)], q)))
  pairs <- .ftl_wide_pairs(q)
  entry <- sprintf("%d.%d", pairs[, 1L], pairs[, 2L])
  chol <- if (varying && n_profiles > 1L) {
    matrix(take(sprintf("factor_cholesky.within.profile_%d.%s",
                        rep(seq_len(n_profiles), each = nrow(pairs)), entry)),
           n_profiles, byrow = TRUE)
  } else matrix(take(sprintf("factor_cholesky.within.%s", entry)), n_profiles, nrow(pairs),
                byrow = TRUE)
  list(within = within, chol = chol)
}

#' The rows and columns of a lower triangle, column by column
#' @param q The number of factors.
#' @return A two-column matrix.
#' @noRd
.ftl_wide_pairs <- function(q) {
  unname(which(lower.tri(diag(q), diag = TRUE), arr.ind = TRUE))
}

#' The number of factors of the person in a model
#' @param spec Result of `.ftl_spec()`.
#' @return A count; one for a model whose loadings are a vector.
#' @noRd
.ftl_n_factors <- function(spec) {
  if (is.matrix(spec$index$within)) ncol(spec$index$within) else 1L
}

#' The loadings of several factors, the reference rows filled in
#' @param theta The packed vector.
#' @param index Indicators by factors, `NA` where fixed.
#' @return The matrix of loadings.
#' @noRd
.ftl_wide_fill <- function(theta, index) {
  values <- .ftl_fill(theta, index)
  q <- ncol(index)
  values[seq_len(q), ] <- diag(q)
  values
}

#' The factor covariance of one profile from its packed triangle
#' @param values The entries of the lower triangle, the diagonal as logarithms.
#' @param q The number of factors.
#' @return A list with `chol` (L) and `psi` (L L').
#' @noRd
.ftl_wide_factor <- function(values, q) {
  pairs <- .ftl_wide_pairs(q)
  on_diagonal <- pairs[, 1L] == pairs[, 2L]
  values[on_diagonal] <- exp(values[on_diagonal])
  chol <- matrix(0, q, q)
  chol[pairs] <- values
  list(chol = chol, psi = tcrossprod(chol))
}

#' What the direct effects take from the residuals of one profile
#' @param residual Persons by indicators.
#' @param parts,data The parameters and the data.
#' @param profile The profile.
#' @return `residual` less the covariates' direct effects.
#' @noRd
.ftl_direct_residual <- function(residual, parts, data, profile) {
  block <- data$covariates$direct
  if (is.null(block)) return(residual)
  effects <- matrix(parts$direct[profile, , ], ncol(residual), ncol(block$values))
  residual - tcrossprod(block$values, effects)
}

#' The scores of the direct effects of one cell
#' @param spec,data The model and its data.
#' @param profile The profile.
#' @param shift Persons by indicators: the scores of the indicators' means.
#' @return `list(index, values)`, or `NULL` without direct effects.
#' @noRd
.ftl_direct_scores <- function(spec, data, profile, shift) {
  block <- data$covariates$direct
  if (is.null(block)) return(NULL)
  index <- spec$index$direct
  list(as.vector(index[profile, , ]),
       do.call(cbind, lapply(seq_len(ncol(block$values)), function(one) {
         shift * block$values[, one]
       })))
}

#' The covariates of the direct effects as the likelihood reads them
#' @param values Persons by covariates.
#' @return A list as the other blocks of `.ftl_data()`: `values` (scaled, not
#'   centred), `centre` (zero), `scale` and `mean`.
#' @noRd
.ftl_direct_block <- function(values) {
  scale <- unname(apply(values, 2L, stats::sd))
  list(values = unname(sweep(values, 2L, scale, "/")), centre = numeric(ncol(values)),
       scale = scale, mean = unname(colMeans(values)))
}

#' Where the direct effects sit
#' @param terms The parsed `direct_effects`: `outcome`, `predictor`, `varying`.
#' @param vars,covariates Indicators and the covariates of the effects.
#' @param n_profiles The number of profiles.
#' @param take The function of `.ftl_spec()` that gives names their positions.
#' @return Profiles by indicators by covariates, `NA` for no effect.
#' @noRd
.ftl_direct_index <- function(terms, vars, covariates, n_profiles, take) {
  index <- array(NA_integer_, c(n_profiles, length(vars), length(covariates)))
  invisible(lapply(seq_len(nrow(terms)), function(term) {
    outcome <- terms$outcome[[term]]
    predictor <- terms$predictor[[term]]
    index[, match(outcome, vars), match(predictor, covariates)] <<-
      if (terms$varying[[term]] && n_profiles > 1L) {
        take(sprintf("direct_effect.profile_%d.%s.%s", seq_len(n_profiles), outcome, predictor))
      } else take(sprintf("direct_effect.%s.%s", outcome, predictor))
  }))
  index
}

#' Read and check the direct effects of a two-level factor mixture
#' @param data The rows of the caller's data that are fitted.
#' @param vars The indicators.
#' @param direct_effects The caller's `direct_effects`.
#' @param regressed The covariates the factors are regressed on.
#' @return `NULL` without direct effects, or a list with `terms` and `values`
#'   (persons by covariates); raises `latents_bad_argument`,
#'   `latents_unidentified` and the conditions of `.fms_check_covariates()`.
#' @noRd
.ftl_direct_terms <- function(data, vars, direct_effects, regressed) {
  terms <- .fms_parse_terms(direct_effects, "direct_effects")
  if (nrow(terms) == 0L) return(NULL)
  bad <- function(class, ...) stop(errorCondition(sprintf(...), class = class, call = NULL))
  unknown <- setdiff(terms$outcome, vars)
  if (length(unknown) > 0L) {
    bad("latents_bad_argument",
        "The outcome of a term in `direct_effects` must be an indicator; received %s.",
        paste(sprintf("`%s`", unknown), collapse = ", "))
  }
  covariates <- unique(terms$predictor)
  .fms_check_covariates(data, covariates, vars, "direct_effects")
  # A covariate that predicts a factor moves every indicator along the
  # loadings; with a direct effect on every indicator too, one of them is free.
  on_all <- vapply(covariates, function(name) {
    setequal(terms$outcome[terms$predictor == name], vars)
  }, logical(1))
  both <- intersect(covariates[on_all], regressed)
  if (length(both) > 0L) {
    bad("latents_unidentified", paste(
      "`%s` predicts a factor (`factor_regressions`) and has a direct effect on every",
      "indicator: the two cannot be told apart. Leave one indicator without a direct effect."),
      both[[1L]])
  }
  list(terms = terms, values = as.matrix(data[covariates]) + 0)
}

#' The log density of every person in one profile, several factors
#'
#' As `.ftl_gaussian()`: `a + b x - c x^2 / 2` in the cluster effect `x`.
#' @param parts,data,profile,group As for `.ftl_gaussian()`.
#' @return A list with the coefficients and the pieces of the scores: `z` and
#'   `h` (the residuals and the loadings of the cluster factor over the
#'   covariance), `s` and `t` (the same along the loadings), and by pattern of
#'   observed indicators `loading`, `total` and `diagonal`.
#' @noRd
.ftl_wide <- function(parts, data, profile, group) {
  row <- data$pattern
  lambda <- parts$within
  q <- ncol(lambda)
  unique <- parts$theta[profile, ]
  factor <- .ftl_wide_factor(parts$chol[profile, ], q)
  centre <- parts$nu[profile, group, ] + parts$between * parts$alpha[[profile]]
  residual <- sweep(data$y, 2L, centre)
  cluster <- if (length(parts$kappa) > 0L) drop(data$covariates$between$values %*% parts$kappa)
  if (!is.null(cluster)) residual <- residual - outer(cluster, parts$between)
  residual <- .ftl_direct_residual(residual, parts, data, profile)
  # By pattern: the inverse covariance of the observed indicators, zero in the
  # rows and columns of the missing ones.
  patterns <- lapply(seq_len(nrow(data$masks)), function(pattern) {
    inverse <- data$masks[pattern, ] / unique
    scaled <- inverse * lambda
    turned <- scaled %*% factor$chol
    inner <- diag(q) + crossprod(turned, lambda %*% factor$chol)
    precision <- diag(inverse, length(inverse)) - turned %*% solve(inner, t(turned))
    list(precision = precision, h = drop(precision %*% parts$between),
         loading = precision %*% lambda %*% factor$psi,
         total = crossprod(lambda, precision %*% lambda) %*% factor$chol,
         diagonal = diag(precision),
         constant = sum(data$masks[pattern, ]) * log(2 * pi) +
           sum(data$masks[pattern, ] * log(unique)) +
           as.numeric(determinant(inner, logarithm = TRUE)$modulus))
  })
  z <- residual
  invisible(lapply(seq_along(patterns), function(pattern) {
    rows <- which(row == pattern)
    z[rows, ] <<- residual[rows, , drop = FALSE] %*% patterns[[pattern]]$precision
  }))
  by_pattern <- function(name) do.call(rbind, lapply(patterns, `[[`, name))
  h <- by_pattern("h")
  list(
    a = -0.5 * (vapply(patterns, `[[`, numeric(1), "constant")[row] + rowSums(residual * z)),
    b = drop(z %*% parts$between), c = drop(h %*% parts$between)[row],
    z = z, h = h[row, , drop = FALSE], s = z %*% lambda, t = (h %*% lambda)[row, , drop = FALSE],
    diagonal = by_pattern("diagonal")[row, , drop = FALSE], patterns = patterns,
    factor = factor, person = NULL, cluster = cluster)
}

#' Scores of one cell, several factors
#' @param spec,parts,data,cell,profile,group,moments As for
#'   `.ftl_gaussian_scores()`, `cell` from `.ftl_wide()`.
#' @return A list of `list(index, values)`, `values` persons by parameters.
#' @noRd
.ftl_wide_scores <- function(spec, parts, data, cell, profile, group, moments) {
  at <- spec$index
  row <- data$pattern
  p0 <- moments$zero
  p1 <- moments$one * parts$sd
  p2 <- moments$two * parts$sd^2
  shift <- p0 * cell$z - p1 * cell$h
  along <- p1 * cell$z - p2 * cell$h
  cluster <- drop(shift %*% parts$between)
  q <- ncol(parts$within)
  # The derivative by the indicators' covariance is half of
  # M = p0 z z' - p1 (z h' + h z') + p2 h h' - p0 Sigma^-1; by the loadings
  # M Lambda Psi, and by L of Psi = L L', Lambda' M Lambda L.
  first <- p0 * cell$s - p1 * cell$t
  second <- p1 * cell$s - p2 * cell$t
  by_psi <- list(first %*% cell$factor$psi, second %*% cell$factor$psi)
  of_pattern <- function(name, i, j) {
    vapply(cell$patterns, function(pattern) pattern[[name]][i, j], numeric(1))[row]
  }
  loadings <- do.call(cbind, lapply(seq_len(q), function(f) {
    cell$z * by_psi[[1L]][, f] - cell$h * by_psi[[2L]][, f] -
      p0 * do.call(rbind, lapply(cell$patterns, function(pattern) pattern$loading[, f]))[
        row, , drop = FALSE]
  }))
  turned <- list(first %*% cell$factor$chol, second %*% cell$factor$chol)
  pairs <- .ftl_wide_pairs(q)
  triangle <- vapply(seq_len(nrow(pairs)), function(pair) {
    i <- pairs[[pair, 1L]]
    j <- pairs[[pair, 2L]]
    value <- cell$s[, i] * turned[[1L]][, j] - cell$t[, i] * turned[[2L]][, j] -
      p0 * of_pattern("total", i, j)
    if (i == j) value * cell$factor$chol[i, i] else value
  }, numeric(nrow(cell$z)))
  list(
    list(at$nu[profile, group, ], shift),
    list(at$alpha[[profile]], as.matrix(cluster)),
    list(at$between, (parts$alpha[[profile]] + (cell$cluster %||% 0)) * shift + along),
    list(as.vector(at$within), loadings),
    list(at$chol[profile, ], triangle),
    list(at$theta[profile, ], sweep(0.5 * (p0 * cell$z^2 - 2 * p1 * cell$z * cell$h +
                                             p2 * cell$h^2 - p0 * cell$diagonal), 2L,
                                    parts$theta[profile, ], "*")),
    list(at$sd, as.matrix(moments$one * cell$b - parts$sd * moments$two * cell$c)),
    if (!is.null(cell$cluster)) list(at$kappa, cluster * data$covariates$between$values),
    .ftl_direct_scores(spec, data, profile, shift))
}

#' Starting values of the loadings and covariances of several factors
#'
#' The first principal components of the residual covariance, turned so that
#' the reference indicators have the identity as their loadings.
#' @param spec The model.
#' @param parts The starting values so far.
#' @param covariance The covariance of the residuals within profiles and
#'   clusters.
#' @return `parts` with `within`, `chol`, `psi` and `theta`.
#' @noRd
.ftl_wide_start <- function(spec, parts, covariance) {
  q <- ncol(spec$index$within)
  d <- spec$d
  k <- spec$n_profiles
  found <- eigen(covariance, symmetric = TRUE)
  component <- found$vectors[, seq_len(q), drop = FALSE] %*%
    diag(sqrt(pmax(found$values[seq_len(q)], 0.05)), q)
  top <- component[seq_len(q), , drop = FALSE]
  # Reference indicators that the components do not tell apart: factors of
  # their own, the other loadings small.
  usable <- rcond(top) > 0.05
  within <- if (usable) component %*% solve(top) else {
    rbind(diag(q), matrix(stats::runif((d - q) * q, 0.2, 0.6), d - q, q))
  }
  psi <- if (usable) 0.8 * tcrossprod(top) else {
    diag(0.5 * diag(covariance)[seq_len(q)], q)
  }
  within[seq_len(q), ] <- diag(q)
  chol <- t(chol(psi))
  pairs <- .ftl_wide_pairs(q)
  values <- chol[pairs]
  on_diagonal <- pairs[, 1L] == pairs[, 2L]
  values[on_diagonal] <- log(values[on_diagonal])
  parts$within <- within
  parts$chol <- matrix(values, k, nrow(pairs), byrow = TRUE)
  parts$psi <- rep(1, k)
  parts$theta <- matrix(pmax(diag(covariance) - rowSums((within %*% psi) * within),
                             0.1 * diag(covariance), 0.01), k, d, byrow = TRUE)
  parts
}

#' From the standardized variables to their own units, several factors and
#' direct effects
#' @param spec,data The model and its data.
#' @return A list of `list(index, shift, factor)`, one per block.
#' @noRd
.ftl_wide_units <- function(spec, data) {
  at <- spec$index
  found <- list()
  if (is.matrix(at$within)) {
    q <- ncol(at$within)
    reference <- data$scale[seq_len(q)]
    pairs <- .ftl_wide_pairs(q)
    on_diagonal <- pairs[, 1L] == pairs[, 2L]
    found <- list(
      list(as.vector(at$within), 0, as.vector(outer(data$scale, 1 / reference))),
      # L in the units of the reference indicators is diag(scale) L.
      list(as.vector(at$chol),
           rep(ifelse(on_diagonal, log(reference[pairs[, 1L]]), 0), each = nrow(at$chol)),
           rep(ifelse(on_diagonal, 1, reference[pairs[, 1L]]), each = nrow(at$chol))))
  }
  if (length(at$direct) > 0L) {
    by_cell <- outer(data$scale, 1 / data$covariates$direct$scale)
    found <- c(found, list(list(as.vector(at$direct), 0,
                                rep(as.vector(by_cell), each = dim(at$direct)[[1L]]))))
  }
  found
}

#' The rows of `.ftl_natural()` for several factors and direct effects
#' @param spec The model.
#' @param parts The parameters in the indicators' units.
#' @param block The function of `.ftl_natural()` that builds rows.
#' @return A list with `loadings`, `variances` (with the covariances) and
#'   `direct`, each rows or `NULL`.
#' @noRd
.ftl_wide_natural <- function(spec, parts, block) {
  at <- spec$index
  k <- spec$n_profiles
  found <- list()
  if (is.matrix(at$within)) {
    q <- ncol(at$within)
    factors <- sprintf("factor_%d", seq_len(q))
    found$loadings <- block("loading", parts$within, "within",
                            indicator = rep(spec$vars, q), free = as.vector(!is.na(at$within)),
                            factor = rep(factors, each = spec$d))
    one <- length(unique(at$chol[, 1L])) == 1L
    pairs <- .ftl_wide_pairs(q)
    on_diagonal <- pairs[, 1L] == pairs[, 2L]
    found$variances <- do.call(rbind, lapply(if (one) 1L else seq_len(k), function(profile) {
      psi <- .ftl_wide_factor(parts$chol[profile, ], q)$psi
      shown <- if (one) NA_integer_ else profile
      rbind(block("factor_variance", diag(psi), "within", profile = shown, kind = "positive",
                  factor = factors),
            block("factor_covariance", psi[pairs[!on_diagonal, , drop = FALSE]], "within",
                  profile = shown, factor = factors[pairs[!on_diagonal, 2L]],
                  with = factors[pairs[!on_diagonal, 1L]]))
    }))
  }
  if (length(at$direct) > 0L) {
    shared_of <- apply(at$direct, c(2L, 3L), function(index) length(unique(index)) == 1L)
    cells <- which(!is.na(at$direct), arr.ind = TRUE)
    cells <- cells[!shared_of[cells[, 2:3, drop = FALSE]] | cells[, 1L] == 1L, , drop = FALSE]
    cells <- cells[order(cells[, 3L], cells[, 2L], cells[, 1L]), , drop = FALSE]
    shared <- shared_of[cells[, 2:3, drop = FALSE]]
    found$direct <- block("direct_effect", parts$direct[cells],
                          profile = ifelse(shared, NA_integer_, cells[, 1L]),
                          indicator = spec$vars[cells[, 2L]],
                          predictor = spec$covariates$direct[cells[, 3L]])
  }
  found
}

#' The mean the direct effects add to every indicator at the average covariates
#' @param spec,data The model and its data.
#' @param parts The parameters in the indicators' units.
#' @return Profiles by indicators; zero without direct effects.
#' @noRd
.ftl_direct_mean <- function(spec, data, parts) {
  block <- data$covariates$direct
  if (is.null(block)) return(matrix(0, spec$n_profiles, spec$d))
  t(vapply(seq_len(spec$n_profiles), function(profile) {
    drop(matrix(parts$direct[profile, , ], spec$d, length(block$mean)) %*% block$mean)
  }, numeric(spec$d)))
}

#' What several factors or direct effects do not go with
#' @param n_factors The caller's `n_factors`, a count.
#' @param n_vars The number of indicators.
#' @param gaussian Whether every indicator is continuous.
#' @param terms The caller's covariate arguments.
#' @return A named logical vector, as `refused` of `.ftl_entry()`.
#' @noRd
.ftl_wide_refused <- function(n_factors, n_vars, gaussian, terms) {
  several <- n_factors > 1
  c("several factors (`n_factors`) with `categorical`, `ordinal` or `count` indicators" =
      several && !gaussian,
    "several factors (`n_factors`) with `factor_regressions`" =
      several && length(terms$factor_regressions) > 0L,
    "that many factors (`n_factors`) for this number of indicators" =
      several && gaussian && (n_vars - n_factors)^2 < n_vars + n_factors,
    "`direct_effects` with `categorical`, `ordinal` or `count` indicators" =
      !gaussian && length(terms$direct_effects) > 0L)
}

# ---------------------------------------------------------------------------
# Rotation (R/factor-rotation-models.R).

#' Read a rotation request for a two-level factor mixture
#' @param rotation `fmm()`'s `rotation`.
#' @param vars The indicators.
#' @param n_factors The number of factors of the person.
#' @param factor_variances `"equal"` or `"varying"`.
#' @param n_profiles The number of profiles.
#' @param seed The fit's `seed` control.
#' @return `NULL` for no rotation, or the specification of
#'   `.latents_rotation_spec()`; raises `latents_bad_argument`.
#' @noRd
.ftl_rotation_spec <- function(rotation, vars, n_factors, factor_variances, n_profiles,
                               seed = NULL) {
  if (!.latents_rotation_requested(rotation)) return(NULL)
  refuse <- function(text) {
    stop(errorCondition(text, class = "latents_bad_argument", call = NULL))
  }
  if (n_factors < 2) refuse("`rotation` cannot be applied: one factor has no rotation.")
  spec <- .latents_rotation_spec(rotation, vars, as.integer(n_factors), seed)
  if (is.null(spec$reference)) return(spec)
  if (!identical(factor_variances, "varying") || n_profiles == 1) {
    refuse(paste("`rotation$reference` belongs to a model with `factor_variances =",
                 "\"varying\"`; in this model the factors of every profile have variance one."))
  }
  if (spec$reference > n_profiles) {
    refuse(sprintf("`rotation$reference` must be one of the %d profiles.",
                   as.integer(n_profiles)))
  }
  spec
}

#' A two-level factor mixture as the rotation reads it
#'
#' The factors of the person, at the within level: their loadings, shared by
#' the profiles, their covariances and the unique variances. The cluster
#' factor is one factor and is not rotated.
#' @param x A `latents_fmm_two_level` fit of several factors.
#' @return The list of `.rotation_model()`.
#' @noRd
.rotation_two_level_model <- function(x) {
  spec <- x$spec
  d <- spec$d
  q <- .ftl_n_factors(spec)
  k <- spec$n_profiles
  list(
    k = k, d = d, q = q, vars = spec$vars, factors = sprintf("factor_%d", seq_len(q)),
    covariates = character(), loadings_shared = TRUE, has_means = FALSE,
    covariances_shared = length(unique(spec$index$chol[, 1L])) == 1L,
    theta = x$coefficients,
    parts = function(theta) {
      parts <- .ftl_unpack(spec, theta, natural = TRUE)
      lapply(seq_len(k), function(profile) {
        list(lambda = parts$within, psi = .ftl_wide_factor(parts$chol[profile, ], q)$psi,
             alpha = numeric(q), gamma = matrix(0, q, 0L), kappa = matrix(0, d, 0L),
             unique = parts$theta[profile, ])
      })
    },
    moments = rep(list(matrix(0, 0L, 0L)), k),
    covariance = function(data = NULL, vcov_type = NULL) {
      if (isTRUE(x$converged) && !isTRUE(x$singular_information)) {
        .ftl_vcov(x, vcov_type %||% "observed", held = FALSE)
      }
    })
}

#' One table of a rotated two-level factor mixture
#'
#' The loadings, variances, covariances and correlations of the rotated
#' factors of the person, with delta-method standard errors
#' (`.rotation_model_table()`) and Wald intervals. The loadings are the same
#' in every profile; the factors have variance one in the reference profile.
#' @param fit A rotated `latents_fmm_two_level` fit.
#' @param what The table.
#' @param level,vcov_type The interval's level and the covariance.
#' @param plain A function of a table's name: the table of the estimated form.
#' @return A data frame, or `NULL` for a table the rotation does not change.
#' @noRd
.ftl_rotated_table <- function(fit, what, level, vcov_type, plain) {
  changed <- c("loadings", "factor_variances", "factor_covariances", "factor_correlations",
               "rotation")
  if (!what %in% changed) return(NULL)
  if (identical(what, "rotation")) return(.latents_rotation_frame(fit))
  table <- .rotation_model_table(fit, NULL, vcov_type)
  model <- .rotation_model(fit)
  shown <- if (model$covariances_shared) 1L else seq_len(model$k)
  rows_of <- function(name, profiles, keep = function(rows) rep(TRUE, nrow(rows))) {
    rows <- .rotation_model_rows(table, name)
    rows <- rows[rows$profile %in% profiles & keep(rows), , drop = FALSE]
    wald <- .rotation_model_wald(rows, level)
    list(rows = rows, measured = data.frame(
      std_error = wald$standard_error, conf_low = wald$conf_low, conf_high = wald$conf_high,
      boundary = FALSE))
  }
  profile_of <- function(rows) if (model$covariances_shared) NA_integer_ else rows$profile
  switch(what,
    loadings = {
      found <- rows_of("loadings", 1L)
      between <- plain("loadings")
      rbind(data.frame(level = "within", factor = found$rows$second,
                       indicator = found$rows$first, loading = found$rows$estimate,
                       found$measured, stringsAsFactors = FALSE),
            between[between$level == "between", , drop = FALSE])
    },
    factor_variances = {
      found <- rows_of("factor_covariances", shown, function(rows) rows$first == rows$second)
      between <- plain("factor_variances")
      rbind(data.frame(level = "within", profile = profile_of(found$rows),
                       factor = found$rows$first, variance = found$rows$estimate,
                       found$measured, stringsAsFactors = FALSE),
            between[between$level == "between", , drop = FALSE])
    },
    factor_covariances = {
      found <- rows_of("factor_covariances", shown, function(rows) rows$first != rows$second)
      data.frame(level = "within", profile = profile_of(found$rows), factor = found$rows$first,
                 with = found$rows$second, covariance = found$rows$estimate, found$measured,
                 stringsAsFactors = FALSE)
    },
    factor_correlations = {
      found <- rows_of("factor_correlations", shown, function(rows) rows$first != rows$second)
      .ftl_error_name(data.frame(
        level = "within", profile = profile_of(found$rows), factor = found$rows$first,
        with = found$rows$second, correlation = found$rows$estimate, found$measured,
        stringsAsFactors = FALSE))
    })
}

#' One draw of the persons' part of every indicator, several factors
#' @param parts The parameters in the indicators' units.
#' @param profile Each person's profile.
#' @return Persons by indicators: `Lambda eta`.
#' @noRd
.ftl_wide_draw <- function(parts, profile) {
  q <- ncol(parts$within)
  eta <- matrix(stats::rnorm(length(profile) * q), length(profile), q)
  invisible(lapply(unique(profile), function(one) {
    rows <- profile == one
    eta[rows, ] <<- eta[rows, , drop = FALSE] %*%
      t(.ftl_wide_factor(parts$chol[one, ], q)$chol)
  }))
  tcrossprod(eta, parts$within)
}
