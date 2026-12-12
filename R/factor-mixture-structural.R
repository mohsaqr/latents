# Structural factor mixtures: the engine.
#
# Within profile k the indicators y follow a linear structural equation model
# given the covariates x (Joreskog & Goldberger, 1975; Muthen, 1989), and the
# profile is drawn from a multinomial logit in the covariates z (Lubke &
# Muthen, 2005; Arminger, Stein & Wittenberg, 1999; Jedidi, Jagpal & DeSarbo,
# 1997):
#
#   y   = nu_k + Lambda_k eta + K_k x + epsilon,     epsilon ~ N(0, Theta_k)
#   eta = alpha_k + B_k eta + Gamma_k x + zeta,      zeta    ~ N(0, Psi_k)
#   P(c = k | z) = exp(a_k + b_k' z) / sum_j exp(a_j + b_j' z),  a_K = b_K = 0
#
# so that, with A_k = (I - B_k)^-1 and G_k = Lambda_k A_k,
#
#   E(y | x, k)   = nu_k + G_k alpha_k + (K_k + G_k Gamma_k) x
#   Var(y | x, k) = G_k Psi_k G_k' + Theta_k.
#
# Gamma holds the regressions of the factors on covariates (a MIMIC model),
# K the direct effects of covariates on indicators, B the regressions among
# the factors (a structural equation mixture) and b the membership
# covariates. The measurement part (nu, Lambda, Theta, Psi, alpha) is that of
# fmm()'s structure code (R/factor-mixture.R, R/factor-mixture-clark.R).
#
# The log likelihood of the rows is maximized directly: from the factor
# mixture without the structural parts (fmm()'s own search) and from
# perturbations of it, by a bounded quasi-Newton search (L-BFGS-B) with the
# analytic gradient, then by Newton steps on the best start with the
# differenced gradient as curvature. Unique variances and factor (residual)
# variances are searched as logarithms, a free factor covariance through its
# Cholesky factor with a logarithmic diagonal, each bounded below by
# `min_variance`. The observed information is the differenced gradient at the
# maximum; the sandwich uses the row scores.
#
# Arminger, G., Stein, P., & Wittenberg, J. (1999). Mixtures of conditional
# mean- and covariance-structure models. Psychometrika, 64, 475-494.
# Jedidi, K., Jagpal, H. S., & DeSarbo, W. S. (1997). Finite-mixture
# structural equation models for response-based segmentation and unobserved
# heterogeneity. Marketing Science, 16, 39-59.
# Joreskog, K. G., & Goldberger, A. S. (1975). Estimation of a model with
# multiple indicators and multiple causes of a single latent variable.
# Journal of the American Statistical Association, 70, 631-639.
# Lubke, G. H., & Muthen, B. (2005). Investigating population heterogeneity
# with factor mixture models. Psychological Methods, 10, 21-39.
# Muthen, B. O. (1989). Latent variable modeling in heterogeneous
# populations. Psychometrika, 54, 557-585.

#' Parse regression terms written `"outcome ~ predictor + predictor"`
#'
#' The convention of `direct_effects`: a character vector of terms, each the
#' same in every profile, or a list named by the terms whose values are
#' `"equal"` or `"varying"`.
#' @param terms The argument's value.
#' @param argument The argument's name, for the messages.
#' @return A data frame with `outcome`, `predictor` and `varying`, one row
#'   per effect; raises `latents_bad_argument`.
#' @noRd
.fms_parse_terms <- function(terms, argument) {
  bad <- function(text) {
    stop(errorCondition(sprintf(text, argument), class = "latents_bad_argument",
                        call = NULL))
  }
  empty <- data.frame(outcome = character(), predictor = character(),
                      varying = logical(), stringsAsFactors = FALSE)
  if (length(terms) == 0L) return(empty)
  listed <- is.list(terms)
  formulas <- if (listed) names(terms) else terms
  modes <- if (listed) terms else as.list(rep("equal", length(terms)))
  if (!is.character(formulas) || anyNA(formulas) || !all(nzchar(formulas))) {
    bad(paste("`%s` must be a character vector of terms such as \"outcome ~",
              "predictor\", or a list named by such terms."))
  }
  valid_mode <- vapply(modes, function(mode) {
    is.character(mode) && length(mode) == 1L && mode %in% c("equal", "varying")
  }, logical(1))
  if (!all(valid_mode)) {
    bad("Each value of a list in `%s` must be \"equal\" or \"varying\".")
  }
  pieces <- strsplit(formulas, "~", fixed = TRUE)
  if (any(lengths(pieces) != 2L)) {
    bad("Each term of `%s` must be written \"outcome ~ predictor\", with one `~`.")
  }
  rows <- do.call(rbind, Map(function(piece, mode) {
    outcome <- trimws(piece[1L])
    predictors <- trimws(strsplit(piece[2L], "+", fixed = TRUE)[[1L]])
    if (!nzchar(outcome) || length(predictors) == 0L || any(!nzchar(predictors))) {
      bad("Each term of `%s` must name an outcome and at least one predictor.")
    }
    data.frame(outcome = outcome, predictor = predictors,
               varying = identical(mode, "varying"), stringsAsFactors = FALSE)
  }, pieces, modes))
  row.names(rows) <- NULL
  if (anyDuplicated(rows[c("outcome", "predictor")])) {
    bad("`%s` names an effect twice.")
  }
  rows
}

#' The specification of a structural factor mixture
#'
#' Where every parameter of every profile sits in the packed vector: one
#' integer matrix per block and profile, zero for a value that is not free,
#' beside the fixed values.
#' @param factor From `.latents_factor_structure()`.
#' @param vars,factor_names Indicator and factor names.
#' @param n_profiles The number of profiles.
#' @param covariates The columns of x, in order.
#' @param membership The columns of z, in order.
#' @param regressions,direct Parsed terms (`.fms_parse_terms()`), checked.
#' @param min_variance The lower bound of the variances.
#' @return A list: the sizes, the index matrices (`nu`, `alpha`, `theta`,
#'   `logit` as matrices with one row per profile; `lambda`, `gamma`, `beta`,
#'   `kappa`, `chol` as lists of matrices), `lambda_fixed`, `psi` (`"one"`,
#'   `"zero"` or `"free"`), `exogenous`, `endogenous`, `residual` (an index
#'   matrix, profiles by endogenous factors), `names`, `lower` and `n`.
#' @noRd
.fms_spec <- function(factor, vars, factor_names, n_profiles, covariates, membership,
                      regressions, direct, min_variance) {
  d <- length(vars)
  q <- factor$n_factors
  k <- as.integer(n_profiles)
  px <- length(covariates)
  counter <- 0L
  labels <- character()
  bounds <- numeric()
  # `count` new coordinates, named and bounded below.
  take <- function(count, names, lower = -Inf) {
    index <- counter + seq_len(count)
    counter <<- counter + count
    labels <<- c(labels, names)
    bounds <<- c(bounds, rep(lower, length.out = count))
    index
  }
  tag <- function(shared, profile) if (shared) "shared" else paste0("profile_", profile)
  # One block of `count` coordinates per profile, or one shared by all.
  per_profile <- function(shared, count, name, lower = -Inf) {
    if (count == 0L) return(matrix(0L, k, 0L))
    blocks <- if (shared) {
      rep(list(take(count, name(tag(TRUE, 1L)), lower)), k)
    } else lapply(seq_len(k), function(profile) take(count, name(tag(FALSE, profile)), lower))
    matrix(unlist(blocks, use.names = FALSE), k, count, byrow = TRUE)
  }
  log_bound <- log(min_variance)
  nu <- per_profile(factor$intercepts_shared, d,
                    function(tag) sprintf("intercept[%s,%s]", tag, vars))
  alpha <- matrix(0L, k, q)
  if (factor$intercepts_shared && k > 1L) {
    alpha[-1L, ] <- matrix(unlist(lapply(seq_len(k)[-1L], function(profile) {
      take(q, sprintf("factor_mean[profile_%d,%s]", profile, factor_names))
    }), use.names = FALSE), k - 1L, q, byrow = TRUE)
  }
  layout <- .latents_factor_layout(factor, d) %||%
    list(free = lower.tri(matrix(0, d, q), diag = TRUE), fixed = matrix(0, d, q))
  positions <- which(layout$free, arr.ind = TRUE)
  loading_rows <- per_profile(factor$loadings_shared, nrow(positions), function(tag) {
    sprintf("loading[%s,%s,%s]", tag, vars[positions[, 1L]], factor_names[positions[, 2L]])
  })
  lambda <- lapply(seq_len(k), function(profile) {
    block <- matrix(0L, d, q)
    block[positions] <- loading_rows[profile, ]
    block
  })
  theta <- per_profile(factor$uniqueness_shared, d, function(tag) {
    sprintf("log_uniqueness[%s,%s]", tag, vars)
  }, log_bound)
  # Factors regressed on other factors have a residual variance; the others
  # covary freely.
  endogenous <- which(factor_names %in% regressions$outcome[
    regressions$predictor %in% factor_names])
  exogenous <- setdiff(seq_len(q), endogenous)
  psi <- switch(factor$factor_variances, one = "one", zero = "zero", "free")
  pairs <- which(lower.tri(diag(length(exogenous)), diag = TRUE), arr.ind = TRUE)
  on_diagonal <- pairs[, 1L] == pairs[, 2L]
  psi_shared <- identical(factor$factor_variances, "equal")
  chol_rows <- if (identical(psi, "free")) per_profile(psi_shared, nrow(pairs), function(tag) {
    first <- factor_names[exogenous[pairs[, 1L]]]
    second <- factor_names[exogenous[pairs[, 2L]]]
    ifelse(on_diagonal, sprintf("log_factor_scale[%s,%s]", tag, first),
           sprintf("factor_cholesky[%s,%s,%s]", tag, first, second))
  }, ifelse(on_diagonal, log_bound / 2, -Inf)) else matrix(0L, k, 0L)
  chol <- lapply(seq_len(k), function(profile) {
    block <- matrix(0L, length(exogenous), length(exogenous))
    if (identical(psi, "free")) block[pairs] <- chol_rows[profile, ]
    block
  })
  residual <- if (identical(psi, "free")) per_profile(psi_shared, length(endogenous), function(tag) {
    sprintf("log_factor_residual[%s,%s]", tag, factor_names[endogenous])
  }, log_bound) else matrix(0L, k, 0L)
  # An effect is one coordinate, or one per profile.
  effects <- function(terms, rows, columns, name) {
    blocks <- replicate(k, matrix(0L, length(rows), length(columns)), simplify = FALSE)
    Reduce(function(blocks, term) {
      at <- c(match(terms$outcome[term], rows), match(terms$predictor[term], columns))
      index <- if (terms$varying[term]) {
        vapply(seq_len(k), function(profile) {
          take(1L, sprintf("%s[profile_%d,%s,%s]", name, profile, terms$outcome[term],
                           terms$predictor[term]))
        }, integer(1))
      } else rep(take(1L, sprintf("%s[shared,%s,%s]", name, terms$outcome[term],
                                  terms$predictor[term])), k)
      Map(function(block, value) {
        block[at[1L], at[2L]] <- value
        block
      }, blocks, index)
    }, seq_len(nrow(terms)), blocks)
  }
  on_factor <- regressions$predictor %in% factor_names
  gamma <- effects(regressions[!on_factor, , drop = FALSE], factor_names, covariates,
                   "factor_regression")
  beta <- effects(regressions[on_factor, , drop = FALSE], factor_names, factor_names,
                  "factor_regression")
  kappa <- effects(direct, vars, covariates, "direct_effect")
  terms <- c("(Intercept)", membership)
  logit <- matrix(0L, k, length(terms))
  if (k > 1L) {
    logit[-k, ] <- matrix(unlist(lapply(seq_len(k - 1L), function(profile) {
      take(length(terms), sprintf("logit[profile_%d,%s]", profile, terms))
    }), use.names = FALSE), k - 1L, length(terms), byrow = TRUE)
  }
  list(d = d, q = q, k = k, px = px, vars = vars, factor_names = factor_names,
       covariates = covariates, membership = membership, factor = factor,
       nu = nu, alpha = alpha, lambda = lambda, lambda_fixed = layout$fixed,
       theta = theta, psi = psi, exogenous = exogenous, endogenous = endogenous,
       chol = chol, residual = residual, gamma = gamma, beta = beta, kappa = kappa,
       logit = logit, regressions = regressions, direct = direct,
       names = labels, lower = bounds, n = counter, min_variance = min_variance)
}

#' Fill a block from the packed vector
#' @param index An integer matrix, zero where the value is fixed.
#' @param theta The packed vector.
#' @param fixed The fixed values (a matrix of the same shape, or zero).
#' @return A numeric matrix.
#' @noRd
.fms_fill <- function(index, theta, fixed = 0) {
  block <- matrix(fixed, nrow(index), ncol(index))
  free <- index > 0L
  block[free] <- unname(theta[index[free]])
  block
}

#' The matrices of every profile
#' @param theta The packed vector.
#' @param spec From `.fms_spec()`.
#' @return A list with `profiles`, one list per profile (`nu`, `alpha`,
#'   `lambda`, `gamma`, `beta`, `kappa`, `psi`, `chol`, `theta`, the unique
#'   variances, and the derived `a`, `g`, `mu`, `slopes` and `sigma`), and
#'   `logit`, the membership coefficients with one row per profile.
#' @noRd
.fms_unpack <- function(theta, spec) {
  q <- spec$q
  profiles <- lapply(seq_len(spec$k), function(profile) {
    lambda <- .fms_fill(spec$lambda[[profile]], theta, spec$lambda_fixed)
    beta <- .fms_fill(spec$beta[[profile]], theta)
    gamma <- .fms_fill(spec$gamma[[profile]], theta)
    kappa <- .fms_fill(spec$kappa[[profile]], theta)
    alpha <- .fms_fill(spec$alpha[profile, , drop = FALSE], theta)[1L, ]
    nu <- unname(theta[spec$nu[profile, ]])
    unique <- exp(unname(theta[spec$theta[profile, ]]))
    psi <- matrix(0, q, q)
    factor_chol <- NULL
    if (identical(spec$psi, "one")) psi <- diag(q)
    if (identical(spec$psi, "free")) {
      factor_chol <- .fms_fill(spec$chol[[profile]], theta)
      diag(factor_chol) <- exp(diag(factor_chol))
      psi[spec$exogenous, spec$exogenous] <- tcrossprod(factor_chol)
      psi[cbind(spec$endogenous, spec$endogenous)] <-
        exp(unname(theta[spec$residual[profile, ]]))
    }
    a <- if (any(spec$beta[[profile]] > 0L)) solve(diag(q) - beta) else diag(q)
    g <- lambda %*% a
    list(nu = nu, alpha = alpha, lambda = lambda, gamma = gamma, beta = beta,
         kappa = kappa, psi = psi, chol = factor_chol, theta = unique, a = a, g = g,
         mu = nu + drop(g %*% alpha), slopes = kappa + g %*% gamma,
         sigma = g %*% psi %*% t(g) + diag(unique, spec$d))
  })
  list(profiles = profiles, logit = .fms_fill(spec$logit, theta))
}

#' Carry the derivatives of the moments to the packed coordinates
#'
#' With `dL = gmu' dmu + tr(gc' dC) + tr(gs dSigma)` for one profile's mean
#' `mu`, slopes `C` and covariance `Sigma` (`gs` symmetric), the chain rule
#' through `mu = nu + G alpha`, `C = K + G Gamma`, `Sigma = G Psi G' + Theta`
#' and `G = Lambda (I - B)^-1`.
#' @param part One profile of `.fms_unpack()`.
#' @param spec,profile The specification and the profile.
#' @param gmu,gc,gs The derivatives: a vector, a d by px matrix and a
#'   symmetric d by d matrix.
#' @return A vector with one value per packed coordinate.
#' @noRd
.fms_chain <- function(part, spec, profile, gmu, gc, gs) {
  out <- numeric(spec$n)
  add <- function(out, index, value) {
    free <- index > 0L
    out[index[free]] <- out[index[free]] + value[free]
    out
  }
  g <- part$g
  gg <- tcrossprod(gmu, part$alpha) + gc %*% t(part$gamma) + 2 * gs %*% g %*% part$psi
  out <- add(out, spec$nu[profile, ], gmu)
  out <- add(out, spec$alpha[profile, ], drop(crossprod(g, gmu)))
  out <- add(out, spec$kappa[[profile]], gc)
  out <- add(out, spec$gamma[[profile]], crossprod(g, gc))
  out <- add(out, spec$lambda[[profile]], gg %*% t(part$a))
  out <- add(out, spec$beta[[profile]], crossprod(g, gg) %*% t(part$a))
  out <- add(out, spec$theta[profile, ], diag(gs) * part$theta)
  if (identical(spec$psi, "free")) {
    gpsi <- crossprod(g, gs %*% g)
    exogenous <- spec$exogenous
    endogenous <- spec$endogenous
    if (length(exogenous) > 0L) {
      gl <- 2 * gpsi[exogenous, exogenous, drop = FALSE] %*% part$chol
      diag(gl) <- diag(gl) * diag(part$chol)
      out <- add(out, spec$chol[[profile]], gl)
    }
    out <- add(out, spec$residual[profile, ],
               diag(gpsi)[endogenous] * diag(part$psi)[endogenous])
  }
  out
}

#' The data of a structural factor mixture, by missing-data pattern
#' @param y The indicators, rows by indicators, `NA` where missing.
#' @param x,z The structural and membership covariates (complete matrices).
#' @return A list with `y`, `x`, `z1` (z with a leading column of ones), `n`
#'   and `patterns`, each a list of `rows` and `observed`.
#' @noRd
.fms_data <- function(y, x, z) {
  present <- !is.na(y)
  key <- apply(present, 1L, function(row) paste(which(row), collapse = ","))
  patterns <- lapply(split(seq_len(nrow(y)), factor(key, levels = unique(key))),
                     function(rows) list(rows = rows, observed = which(present[rows[1L], ])))
  list(y = y, x = x, z1 = cbind(1, z), n = nrow(y), patterns = unname(patterns),
       n_values = sum(present))
}

#' Membership probabilities given the covariates
#' @param logit Coefficients, one row per profile (the last zero).
#' @param z1 The membership design with its column of ones.
#' @return A list with `log_prior`, rows by profiles.
#' @noRd
.fms_log_prior <- function(logit, z1) {
  linear <- z1 %*% t(logit)
  top <- apply(linear, 1L, max)
  linear - (top + log(rowSums(exp(linear - top))))
}

#' Log likelihood, gradient, posteriors and row scores
#'
#' @param theta The packed vector.
#' @param spec From `.fms_spec()`.
#' @param data From `.fms_data()`.
#' @param gradient Whether to return the gradient.
#' @param scores Whether to return the row scores (rows by coordinates).
#' @return A list with `log_likelihood`, `row_log_likelihood`, `posterior`
#'   and, when asked, `gradient` and `scores`.
#' @noRd
.fms_evaluate <- function(theta, spec, data, gradient = TRUE, scores = FALSE) {
  parts <- .fms_unpack(theta, spec)
  k <- spec$k
  d <- spec$d
  px <- spec$px
  log_prior <- .fms_log_prior(parts$logit, data$z1)
  # Per pattern and profile: the residuals times the precision, and the
  # precision itself.
  cells <- lapply(data$patterns, function(pattern) {
    observed <- pattern$observed
    rows <- pattern$rows
    values <- data$y[rows, observed, drop = FALSE]
    covariates <- data$x[rows, , drop = FALSE]
    lapply(parts$profiles, function(part) {
      root <- .fms_chol(part$sigma[observed, observed, drop = FALSE])
      mean <- matrix(part$mu[observed], length(rows), length(observed), byrow = TRUE) +
        covariates %*% t(part$slopes[observed, , drop = FALSE])
      half <- backsolve(root, t(values - mean), transpose = TRUE)
      list(log_density = -0.5 * (length(observed) * log(2 * pi) + colSums(half^2)) -
             sum(log(diag(root))),
           weighted = t(backsolve(root, half)), precision = chol2inv(root))
    })
  })
  log_joint <- matrix(0, data$n, k)
  log_joint[unlist(lapply(data$patterns, `[[`, "rows")), ] <- do.call(rbind, lapply(cells, function(cell) {
    vapply(cell, `[[`, numeric(length(cell[[1L]]$log_density)), "log_density") |>
      matrix(ncol = k)
  }))
  log_joint <- log_joint + log_prior
  top <- apply(log_joint, 1L, max)
  row_log_likelihood <- top + log(rowSums(exp(log_joint - top)))
  posterior <- exp(log_joint - row_log_likelihood)
  result <- list(log_likelihood = sum(row_log_likelihood),
                 row_log_likelihood = row_log_likelihood, posterior = posterior)
  if (!gradient && !scores) return(result)
  membership <- posterior - exp(log_prior)
  logit_index <- spec$logit
  if (gradient) {
    measured <- Reduce(`+`, lapply(seq_len(k), function(profile) {
      sums <- Reduce(function(total, at) {
        pattern <- data$patterns[[at]]
        cell <- cells[[at]][[profile]]
        observed <- pattern$observed
        weight <- posterior[pattern$rows, profile]
        scaled <- cell$weighted * weight
        total$gmu[observed] <- total$gmu[observed] + colSums(scaled)
        total$gc[observed, ] <- total$gc[observed, ] +
          crossprod(scaled, data$x[pattern$rows, , drop = FALSE])
        total$gs[observed, observed] <- total$gs[observed, observed] +
          0.5 * (crossprod(scaled, cell$weighted) - sum(weight) * cell$precision)
        total
      }, seq_along(data$patterns),
      list(gmu = numeric(d), gc = matrix(0, d, px), gs = matrix(0, d, d)))
      .fms_chain(parts$profiles[[profile]], spec, profile, sums$gmu, sums$gc, sums$gs)
    }))
    free <- logit_index > 0L
    logit_gradient <- crossprod(membership, data$z1)
    measured[logit_index[free]] <- measured[logit_index[free]] + logit_gradient[free]
    result$gradient <- measured
  }
  if (scores) {
    width <- d + d * px + d * d
    basis <- diag(width)
    rows_score <- matrix(0, data$n, spec$n)
    # The chain rule is linear in the derivatives of the moments, so its
    # matrix is the chain applied to each unit derivative; a derivative in
    # one entry of Sigma is symmetrized.
    jacobians <- lapply(seq_len(k), function(profile) {
      vapply(seq_len(width), function(column) {
        unit <- basis[, column]
        gs <- matrix(unit[d + d * px + seq_len(d * d)], d, d)
        .fms_chain(parts$profiles[[profile]], spec, profile, unit[seq_len(d)],
                   matrix(unit[d + seq_len(d * px)], d, px), (gs + t(gs)) / 2)
      }, numeric(spec$n))
    })
    pieces <- lapply(seq_along(data$patterns), function(at) {
      pattern <- data$patterns[[at]]
      observed <- pattern$observed
      covariates <- data$x[pattern$rows, , drop = FALSE]
      Reduce(`+`, lapply(seq_len(k), function(profile) {
        cell <- cells[[at]][[profile]]
        weight <- posterior[pattern$rows, profile]
        embed <- function(block) {
          full <- matrix(0, length(pattern$rows), d)
          full[, observed] <- block
          full
        }
        precision <- matrix(0, d, d)
        precision[observed, observed] <- cell$precision
        v <- embed(cell$weighted)
        w <- v * weight
        on_slopes <- do.call(cbind, c(list(matrix(0, nrow(w), 0L)),
                                      lapply(seq_len(px), function(column) w * covariates[, column])))
        on_sigma <- do.call(cbind, lapply(seq_len(d), function(column) {
          0.5 * (w * v[, column] - tcrossprod(weight, precision[, column]))
        }))
        cbind(w, on_slopes, on_sigma) %*% t(jacobians[[profile]])
      }))
    })
    rows_score[unlist(lapply(data$patterns, `[[`, "rows")), ] <- do.call(rbind, pieces)
    logit_rows <- which(rowSums(logit_index > 0L) > 0L)
    rows_score <- Reduce(function(total, profile) {
      total[, logit_index[profile, ]] <- total[, logit_index[profile, ]] +
        membership[, profile] * data$z1
      total
    }, logit_rows, rows_score)
    result$scores <- rows_score
  }
  result
}

#' Pack profile matrices into the coordinates of a specification
#'
#' The inverse of `.fms_unpack()` for values inside the model; a block shared
#' by the profiles takes the first profile's.
#' @param parts A list with one element per profile, each a list with `nu`,
#'   `alpha`, `lambda`, `gamma`, `beta`, `kappa`, `psi` and `theta`.
#' @param logit Membership coefficients, one row per profile.
#' @param spec From `.fms_spec()`.
#' @param clip Whether to hold the vector inside its lower bounds (a start);
#'   `FALSE` keeps a fitted model's values as they are.
#' @return The packed vector.
#' @noRd
.fms_pack <- function(parts, logit, spec, clip = TRUE) {
  theta <- numeric(spec$n)
  put <- function(theta, index, value) {
    free <- index > 0L & !duplicated(as.vector(index))
    theta[index[free]] <- value[free]
    theta
  }
  # Profiles in reverse, so that a shared block ends with the first profile's.
  theta <- Reduce(function(theta, profile) {
    part <- parts[[profile]]
    theta <- put(theta, spec$nu[profile, ], part$nu)
    theta <- put(theta, spec$alpha[profile, ], part$alpha)
    theta <- put(theta, spec$lambda[[profile]], part$lambda)
    theta <- put(theta, spec$gamma[[profile]], part$gamma)
    theta <- put(theta, spec$beta[[profile]], part$beta)
    theta <- put(theta, spec$kappa[[profile]], part$kappa)
    theta <- put(theta, spec$theta[profile, ], log(part$theta))
    if (identical(spec$psi, "free")) {
      exogenous <- spec$exogenous
      if (length(exogenous) > 0L) {
        root <- t(chol(part$psi[exogenous, exogenous, drop = FALSE]))
        diag(root) <- log(diag(root))
        theta <- put(theta, spec$chol[[profile]], root)
      }
      theta <- put(theta, spec$residual[profile, ],
                   log(diag(part$psi)[spec$endogenous]))
    }
    theta
  }, rev(seq_len(spec$k)), theta)
  theta <- put(theta, spec$logit, logit)
  names(theta) <- spec$names
  if (clip) pmax(theta, spec$lower) else theta
}

#' The matrices of a fitted factor mixture, as the structural engine reads them
#'
#' @param fit A `multilpa` fit with a factor-analyser structure.
#' @return A list with one element per profile (`nu`, `alpha`, `lambda`,
#'   `psi`, `theta`).
#' @noRd
.fms_base_parts <- function(fit) {
  factor <- .latents_factor_structure(fit$covariance_structure)
  k <- fit$n_profiles
  d <- length(.multilpa_continuous_names(fit))
  q <- factor$n_factors
  if (identical(factor$family, "clark")) {
    parts <- .latents_clark_parts(fit)
    return(lapply(seq_len(k), function(profile) {
      list(nu = parts$intercepts[profile, ], alpha = parts$factor_means[profile, ],
           lambda = parts$loadings[[profile]], psi = parts$factor_covariances[[profile]],
           theta = parts$uniquenesses[profile, ])
    }))
  }
  loadings <- .latents_factor_loadings(fit)
  uniquenesses <- .latents_factor_uniquenesses(
    array(unlist(.multilpa_fitted_blocks(fit), use.names = FALSE), c(d, d, k)),
    array(unlist(loadings, use.names = FALSE), c(d, q, k)))
  means <- unname(as.matrix(fit$means))
  lapply(seq_len(k), function(profile) {
    list(nu = means[profile, ], alpha = numeric(q), lambda = loadings[[profile]],
         psi = diag(q), theta = uniquenesses[profile, ])
  })
}

#' Starting matrices for the structural parts
#'
#' The measurement part is the factor mixture's; the regressions on
#' covariates and the direct effects start at zero, and a regression among
#' factors at the regression its factor covariance implies, with the residual
#' variance that leaves.
#' @param base_parts From `.fms_base_parts()`.
#' @param spec From `.fms_spec()`.
#' @return The profile matrices `.fms_pack()` takes.
#' @noRd
.fms_start_parts <- function(base_parts, spec) {
  q <- spec$q
  lapply(seq_len(spec$k), function(profile) {
    part <- base_parts[[profile]]
    beta <- matrix(0, q, q)
    psi <- part$psi
    if (identical(spec$psi, "free") && length(spec$endogenous) > 0L) {
      total <- part$psi
      solved <- lapply(spec$endogenous, function(outcome) {
        predictors <- which(spec$beta[[profile]][outcome, ] > 0L)
        slopes <- solve(total[predictors, predictors, drop = FALSE],
                        total[predictors, outcome])
        list(outcome = outcome, predictors = predictors, slopes = slopes,
             residual = total[outcome, outcome] - sum(slopes * total[predictors, outcome]))
      })
      psi <- matrix(0, q, q)
      psi[spec$exogenous, spec$exogenous] <- total[spec$exogenous, spec$exogenous]
      # Each outcome's own row and diagonal cell; a short bounded sweep.
      for (item in solved) {
        beta[item$outcome, item$predictors] <- item$slopes
        psi[item$outcome, item$outcome] <- max(item$residual, 0.05 * total[item$outcome, item$outcome])
      }
    }
    list(nu = part$nu, alpha = part$alpha, lambda = part$lambda,
         gamma = matrix(0, q, spec$px), beta = beta, kappa = matrix(0, spec$d, spec$px),
         psi = psi, theta = pmax(part$theta, spec$min_variance))
  })
}

#' Perturb a packed start
#'
#' Locations move by a fraction of the indicators' standard deviations, the
#' membership intercepts by a standard normal, scales by a factor between
#' `exp(-0.5)` and `exp(0.5)`, and the slopes by a small normal draw.
#' @param theta A packed start.
#' @param spec From `.fms_spec()`.
#' @param spread The indicators' standard deviations.
#' @return A packed vector inside the bounds.
#' @noRd
.fms_perturb <- function(theta, spec, spread) {
  block <- sub("\\[.*$", "", spec$names)
  location <- block %in% c("intercept", "factor_mean")
  scale <- startsWith(block, "log_")
  noise <- stats::rnorm(spec$n, sd = ifelse(location, 0.4 * mean(spread),
                                            ifelse(block == "logit", 1, 0.2)))
  noise[scale] <- stats::runif(sum(scale), -0.5, 0.5)
  noise[block == "loading"] <- noise[block == "loading"] * 0.5
  pmax(theta + noise, spec$lower)
}

#' The Cholesky factor of a profile's covariance, or a classed refusal
#'
#' The covariance is positive definite at every finite parameter (unique
#' variances above the floor, a factor covariance from its own factor); a
#' trial point of a line search can overflow, and the search then refuses
#' that point (`fms_no_likelihood`, caught in `.fms_search()` and
#' `.fms_newton()`; it does not reach a caller).
#' @param covariance A symmetric matrix.
#' @return Its upper Cholesky factor.
#' @noRd
.fms_chol <- function(covariance) {
  tryCatch(chol(covariance), error = function(condition) {
    stop(errorCondition(
      sprintf("A profile's covariance has no Cholesky factor: %s",
              conditionMessage(condition)),
      class = "fms_no_likelihood", call = NULL))
  })
}

#' Maximize the log likelihood from one start
#'
#' @param start A packed start.
#' @param spec,data The specification and data.
#' @param max_iter The quasi-Newton iterations allowed.
#' @return A list with `theta`, `log_likelihood`, `converged` (the search
#'   stopped by its own criterion), `iterations`, `boundary` and `error`.
#' @noRd
.fms_search <- function(start, spec, data, max_iter) {
  # optim() asks for the value and the gradient of a point separately; one
  # evaluation serves both.
  last <- new.env(parent = emptyenv())
  at <- function(theta) {
    if (!identical(last$theta, theta)) {
      last$theta <- theta
      last$value <- tryCatch(.fms_evaluate(theta, spec, data),
                             fms_no_likelihood = function(condition) NULL)
    }
    last$value
  }
  objective <- function(theta) {
    value <- at(theta)$log_likelihood
    # A point with no likelihood (a covariance without a Cholesky factor) is
    # refused to the line search as a large finite value.
    if (length(value) == 1L && is.finite(value)) -value else 1e300
  }
  slope <- function(theta) -(at(theta)$gradient %||% numeric(spec$n))
  found <- tryCatch(
    stats::optim(start, objective, slope, method = "L-BFGS-B", lower = spec$lower,
                 control = list(maxit = max_iter, factr = 10, pgtol = 0, lmm = 17)),
    error = function(condition) condition)
  if (inherits(found, "condition")) {
    return(list(theta = start, log_likelihood = -Inf, converged = FALSE, iterations = 0L,
                boundary = FALSE, error = conditionMessage(found)))
  }
  # A search that never left a point without a likelihood has found nothing.
  if (is.null(at(found$par)) || !is.finite(at(found$par)$log_likelihood)) {
    return(list(theta = start, log_likelihood = -Inf, converged = FALSE,
                iterations = unname(found$counts[["function"]]), boundary = FALSE,
                error = "no finite log likelihood at the end of the search"))
  }
  list(theta = stats::setNames(found$par, spec$names), log_likelihood = -found$value,
       converged = found$convergence == 0L, iterations = unname(found$counts[["function"]]),
       boundary = .fms_at_bound(found$par, spec), error = NA_character_)
}

#' Whether a packed vector has a variance on its lower bound
#' @param theta The packed vector.
#' @param spec From `.fms_spec()`.
#' @return A single logical.
#' @noRd
.fms_at_bound <- function(theta, spec) {
  bounded <- is.finite(spec$lower)
  any(theta[bounded] <= spec$lower[bounded] + 1e-8)
}

#' The differenced gradient: minus the observed information
#' @param theta The packed vector.
#' @param spec,data The specification and data.
#' @return The symmetrized Hessian of the log likelihood.
#' @noRd
.fms_hessian <- function(theta, spec, data) {
  hessian <- .inference_numeric_jacobian(
    function(point) .fms_evaluate(point, spec, data)$gradient, theta, step = 1e-5)
  (hessian + t(hessian)) / 2
}

#' Newton steps from the end of the quasi-Newton search
#'
#' Each step solves the differenced Hessian and is halved until the log
#' likelihood does not fall. The search has converged when the largest score
#' per observed value is below `tol` at a point whose Hessian is negative
#' definite.
#' @param theta The packed vector.
#' @param spec,data The specification and data.
#' @param tol The largest score per observed value at a maximum.
#' @param max_steps The Newton steps allowed.
#' @return A list with `theta`, `log_likelihood`, `gradient`, `hessian`
#'   (`NULL` when it is not negative definite), `converged` and `steps`.
#' @noRd
.fms_newton <- function(theta, spec, data, tol, max_steps = 30L) {
  state <- list(theta = theta, steps = 0L, done = FALSE)
  definite <- function(hessian) {
    all(is.finite(hessian)) &&
      max(eigen(hessian, symmetric = TRUE, only.values = TRUE)$values) < 0
  }
  # A fixed-point iteration, each step from the last; bounded by `max_steps`.
  for (step in seq_len(max_steps)) {
    current <- .fms_evaluate(state$theta, spec, data)
    if (max(abs(current$gradient)) / data$n_values <= tol) break
    hessian <- .fms_hessian(state$theta, spec, data)
    if (!definite(hessian)) break
    direction <- -solve(hessian, current$gradient)
    lengths <- 2^-(0:20)
    accepted <- NA_real_
    # Halving: the first length whose log likelihood does not fall.
    for (length in lengths) {
      candidate <- state$theta + length * direction
      value <- if (any(candidate < spec$lower)) NA_real_ else
        tryCatch(.fms_evaluate(candidate, spec, data, gradient = FALSE)$log_likelihood,
                 fms_no_likelihood = function(condition) NA_real_)
      if (is.finite(value) && value >= current$log_likelihood - 1e-10) {
        accepted <- length
        break
      }
    }
    if (is.na(accepted)) break
    state$theta <- state$theta + accepted * direction
    state$steps <- step
  }
  final <- .fms_evaluate(state$theta, spec, data)
  hessian <- .fms_hessian(state$theta, spec, data)
  list(theta = state$theta, log_likelihood = final$log_likelihood,
       gradient = final$gradient, hessian = if (definite(hessian)) hessian,
       converged = max(abs(final$gradient)) / data$n_values <= tol && definite(hessian),
       steps = state$steps)
}

# ---------------------------------------------------------------------------
# The entry point.

#' The fitting controls a structural factor mixture takes
#' @return A character vector of argument names.
#' @noRd
.fms_controls <- function() {
  c("n_starts", "seed", "max_iter", "tol", "min_variance", "missing", "search",
    "n_screen", "screen_iter", "select_start", "boundary", "acceleration", "cores")
}

#' Check the covariates of a structural factor mixture
#' @param data The data.
#' @param columns The covariate columns.
#' @param vars The indicators.
#' @param argument The argument that names them.
#' @return `NULL`, invisibly; raises `latents_bad_argument` or
#'   `latents_bad_data`.
#' @noRd
.fms_check_covariates <- function(data, columns, vars, argument) {
  if (length(columns) == 0L) return(invisible(NULL))
  stop_with <- function(class, text, names) {
    stop(errorCondition(sprintf(text, argument,
                                paste(sprintf("`%s`", names), collapse = ", ")),
                        class = class, call = NULL))
  }
  absent <- setdiff(columns, names(data))
  if (length(absent) > 0L) {
    stop_with("latents_bad_data", "`%s` names columns that are not in `data`: %s.", absent)
  }
  indicator <- intersect(columns, vars)
  if (length(indicator) > 0L) {
    stop_with("latents_bad_argument",
              "`%s` names indicators of the model as covariates: %s.", indicator)
  }
  numeric <- vapply(data[columns], is.numeric, logical(1))
  if (!all(numeric)) {
    stop_with("latents_bad_data", paste(
      "`%s` needs numeric covariates; code a categorical one as indicator",
      "columns. Not numeric: %s."), columns[!numeric])
  }
  incomplete <- vapply(data[columns], function(column) any(!is.finite(column)), logical(1))
  if (any(incomplete)) {
    stop_with("latents_bad_data", paste(
      "`%s` needs complete covariates; these have missing or non-finite",
      "values: %s."), columns[incomplete])
  }
  constant <- vapply(data[columns], function(column) {
    isTRUE(all.equal(min(column), max(column)))
  }, logical(1))
  if (any(constant)) {
    stop_with("latents_bad_data", "`%s` names covariates that do not vary: %s.",
              columns[constant])
  }
  invisible(NULL)
}

#' Check the regressions and direct effects against the model
#' @param regressions,direct Parsed terms.
#' @param factor The parsed structure.
#' @param vars,factor_names Indicators and factors.
#' @param named Whether the factors were named by their indicators.
#' @return `NULL`, invisibly; raises `latents_bad_argument` or
#'   `latents_unidentified`.
#' @noRd
.fms_check_terms <- function(regressions, direct, factor, vars, factor_names, named) {
  bad <- function(text, class = "latents_bad_argument") {
    stop(errorCondition(text, class = class, call = NULL))
  }
  unknown <- setdiff(regressions$outcome, factor_names)
  if (length(unknown) > 0L) {
    bad(sprintf(paste(
      "The outcome of a term in `factor_regressions` must be a factor (%s);",
      "received %s. Effects on indicators go in `direct_effects`."),
      paste(sprintf("`%s`", factor_names), collapse = ", "),
      paste(sprintf("`%s`", unknown), collapse = ", ")))
  }
  unknown <- setdiff(direct$outcome, vars)
  if (length(unknown) > 0L) {
    bad(sprintf("The outcome of a term in `direct_effects` must be an indicator; received %s.",
                paste(sprintf("`%s`", unknown), collapse = ", ")))
  }
  if (any(direct$predictor %in% factor_names)) {
    bad(paste("`direct_effects` regresses indicators on covariates; an indicator's",
              "regression on a factor is its loading (`n_factors`)."))
  }
  among <- regressions[regressions$predictor %in% factor_names, , drop = FALSE]
  if (nrow(among) > 0L) {
    if (!named) {
      bad(paste(
        "Regressions among factors need factors defined by their indicators:",
        "give `n_factors` as a list naming each factor's indicators. Without it",
        "the factors are identified only up to a rotation, which the regression",
        "would fix arbitrarily."), "latents_unidentified")
    }
    if (any(among$outcome == among$predictor)) {
      bad("`factor_regressions` regresses a factor on itself.")
    }
    q <- length(factor_names)
    path <- matrix(0, q, q)
    path[cbind(match(among$outcome, factor_names), match(among$predictor, factor_names))] <- 1
    # A recursive model has a nilpotent path matrix.
    reach <- Reduce(function(power, step) power %*% path, seq_len(q), diag(q))
    if (any(reach != 0)) {
      bad(paste("`factor_regressions` must be recursive: no factor may be regressed,",
                "directly or through others, on itself."), "latents_unidentified")
    }
  }
  # A covariate's effect on a factor and its direct effects on every
  # indicator of that factor move the same means.
  layout <- .latents_factor_layout(factor, length(vars))
  loads <- if (is.null(layout)) matrix(TRUE, length(vars), length(factor_names)) else
    layout$free | layout$fixed != 0
  on_covariate <- regressions[!regressions$predictor %in% factor_names, , drop = FALSE]
  confounded <- vapply(seq_len(nrow(on_covariate)), function(row) {
    indicators <- vars[loads[, match(on_covariate$outcome[row], factor_names)]]
    all(indicators %in% direct$outcome[direct$predictor == on_covariate$predictor[row]])
  }, logical(1))
  if (any(confounded)) {
    bad(sprintf(paste(
      "The effect of `%s` on `%s` is not identified beside its direct effects on",
      "every indicator of that factor: leave at least one indicator without a",
      "direct effect."), on_covariate$predictor[which(confounded)[1L]],
      on_covariate$outcome[which(confounded)[1L]]), "latents_unidentified")
  }
  invisible(NULL)
}

#' Fit a structural factor mixture
#'
#' @param data,vars,n_profiles,n_factors As in [fmm()].
#' @param switches `loadings`, `variance_model`, `intercepts` and
#'   `factor_variances`, matched.
#' @param profile_covariates,factor_regressions,direct_effects As in [fmm()].
#' @param controls The fitting controls given in `...`.
#' @param call The caller's call.
#' @return A `latents_fmm_structural` fit.
#' @noRd
.fms_entry <- function(data, vars, n_profiles, n_factors, switches, profile_covariates,
                       factor_regressions, direct_effects, controls, call) {
  allowed <- .fms_controls()
  if (length(controls) > 0L &&
      (is.null(names(controls)) || any(!nzchar(names(controls))))) {
    stop(errorCondition("Every argument in `...` must be named.",
                        class = "latents_bad_argument", call = NULL))
  }
  refused <- setdiff(names(controls), allowed)
  if (length(refused) > 0L) {
    stop(errorCondition(sprintf(paste(
      "`fmm()` with `profile_covariates`, `factor_regressions` or",
      "`direct_effects` does not take %s. Its controls are %s."),
      paste(sprintf("`%s`", refused), collapse = ", "),
      paste(sprintf("`%s`", allowed), collapse = ", ")),
      class = "latents_bad_argument", call = NULL))
  }
  .latents_require(
    "`profile_covariates` must be a character vector of column names" =
      is.character(profile_covariates) && !anyNA(profile_covariates),
    "`profile_covariates` must name each column once" = !anyDuplicated(profile_covariates))
  if (n_profiles == 1L && length(profile_covariates) > 0L) {
    stop(errorCondition("`profile_covariates` need at least two profiles.",
                        class = "latents_bad_argument", call = NULL))
  }
  tol <- controls$tol %||% 1e-8
  max_iter <- controls$max_iter %||% 2000L
  n_starts <- controls$n_starts %||% 30L
  .latents_require(
    "`tol` must be a single positive number" =
      is.numeric(tol) && length(tol) == 1L && is.finite(tol) && tol > 0,
    "`max_iter` must be a single positive whole number" =
      is.numeric(max_iter) && length(max_iter) == 1L && is.finite(max_iter) &&
      max_iter >= 1 && max_iter == floor(max_iter),
    "`n_starts` must be a single positive whole number" =
      is.numeric(n_starts) && length(n_starts) == 1L && is.finite(n_starts) &&
      n_starts >= 1 && n_starts == floor(n_starts))
  model <- .latents_fmm_structure(data, vars, n_profiles, n_factors, switches)
  factor <- .latents_factor_structure(model$structure)
  regressions <- .fms_parse_terms(factor_regressions, "factor_regressions")
  direct <- .fms_parse_terms(direct_effects, "direct_effects")
  .fms_check_terms(regressions, direct, factor, vars, model$names, is.list(n_factors))
  covariates <- unique(c(regressions$predictor[!regressions$predictor %in% model$names],
                         direct$predictor))
  .fms_check_covariates(data, covariates, vars, "factor_regressions` or `direct_effects")
  .fms_check_covariates(data, profile_covariates, vars, "profile_covariates")
  .multilpa_check_seed(controls$seed)
  .latents_local_seed(controls$seed)
  # The factor mixture without the structural parts: fmm()'s own search. Its
  # estimation warnings describe that model, not the one returned, which is
  # checked for each of them below.
  base_estimation <- c("latents_unidentified", "latents_boundary", "latents_unconverged",
                       "latents_failed_starts", "latents_all_starts_boundary",
                       "latents_small_classes", "latents_thin_profiles",
                       "latents_collinear_references")
  base <- withCallingHandlers(
    do.call(fmm, c(list(data = data, vars = vars, n_profiles = n_profiles,
                        n_factors = n_factors), switches,
                   controls[setdiff(names(controls), c("tol", "max_iter"))])),
    warning = function(condition) {
      if (inherits(condition, base_estimation)) invokeRestart("muffleWarning")
    })
  y <- as.matrix(data[vars])
  storage.mode(y) <- "double"
  if (any(rowSums(!is.na(y)) == 0L)) {
    stop(errorCondition(paste(
      "Some rows have no observed indicator; remove them before fitting a factor",
      "mixture with covariates."), class = "latents_bad_data", call = NULL))
  }
  frame <- .fms_data(y, as.matrix(data[covariates]), as.matrix(data[profile_covariates]))
  spec <- .fms_spec(factor, vars, model$names, n_profiles, covariates, profile_covariates,
                    regressions, direct, base$min_variance)
  shares <- colMeans(matrix(base$profile_probabilities, ncol = spec$k))
  logit <- matrix(0, spec$k, 1L + length(profile_covariates))
  logit[, 1L] <- log(pmax(shares, 1e-8)) - log(max(shares[spec$k], 1e-8))
  first <- .fms_pack(.fms_start_parts(.fms_base_parts(base), spec), logit, spec)
  n_structural <- as.integer(ceiling(n_starts / 3))
  spread <- apply(y, 2L, stats::sd, na.rm = TRUE)
  starts <- c(list(first), lapply(seq_len(n_structural - 1L), function(start) {
    .fms_perturb(first, spec, spread)
  }))
  attempts <- lapply(starts, .fms_search, spec = spec, data = frame, max_iter = max_iter)
  .fms_assemble(attempts, spec, frame, data, base, call, list(
    tol = tol, max_iter = as.integer(max_iter), n_starts = as.integer(n_starts),
    select_start = controls$select_start %||% "converged",
    boundary = controls$boundary %||% "exclude", missing = controls$missing %||% "error",
    switches = switches, n_factors = n_factors))
}

#' Choose the reported start and build the fit
#' @param attempts The searches, one per start (`.fms_search()`).
#' @param spec,frame The specification and the model's data.
#' @param data The caller's data.
#' @param base The factor mixture without the structural parts.
#' @param call The caller's call.
#' @param settings The controls to record.
#' @return A `latents_fmm_structural` fit.
#' @noRd
.fms_assemble <- function(attempts, spec, frame, data, base, call, settings) {
  scores <- vapply(attempts, `[[`, numeric(1), "log_likelihood")
  if (!any(is.finite(scores))) {
    stop(errorCondition(sprintf("Every start failed: %s", paste(unique(
      vapply(attempts, function(attempt) attempt$error %||% NA_character_, character(1))),
      collapse = "; ")), class = "latents_all_starts_failed", call = NULL))
  }
  converged <- vapply(attempts, `[[`, logical(1), "converged")
  at_bound <- vapply(attempts, `[[`, logical(1), "boundary")
  # The reported start: the highest log likelihood among the starts the
  # policy admits (converged, and inside the bounds), else among all.
  admitted <- is.finite(scores) &
    (!identical(settings$select_start, "converged") | converged) &
    (!identical(settings$boundary, "exclude") | !at_bound)
  pool <- if (any(admitted)) admitted else is.finite(scores)
  best <- which(pool)[which.max(scores[pool])]
  tie <- settings$tol * max(1, frame$n_values)
  polished <- if (at_bound[best]) {
    final <- .fms_evaluate(attempts[[best]]$theta, spec, frame)
    list(theta = attempts[[best]]$theta, log_likelihood = final$log_likelihood,
         gradient = final$gradient, hessian = NULL, converged = FALSE, steps = 0L)
  } else .fms_newton(attempts[[best]]$theta, spec, frame, settings$tol)
  theta <- .fms_orient(polished$theta, spec)
  evaluated <- .fms_evaluate(theta, spec, frame, scores = TRUE)
  posterior <- evaluated$posterior
  k <- spec$k
  n <- frame$n
  classified <- posterior[posterior > 0]
  entropy_sum <- -sum(classified * log(classified))
  log_likelihood <- evaluated$log_likelihood
  deviance <- -2 * log_likelihood
  start_table <- data.frame(
    start = seq_along(attempts), log_likelihood = scores, converged = converged,
    boundary = at_bound,
    iterations = vapply(attempts, `[[`, numeric(1), "iterations"),
    kind = c("fmm", rep("perturbed", length(attempts) - 1L)),
    error = vapply(attempts, function(attempt) attempt$error %||% NA_character_,
                   character(1)), stringsAsFactors = FALSE)
  boundary <- at_bound[best] || .fms_at_bound(theta, spec)
  fit <- structure(list(
    call = call, spec = spec, coefficients = theta, log_likelihood = log_likelihood,
    n_parameters = spec$n, n_observations = n, n_informative = n,
    aic = deviance + 2 * spec$n, bic = deviance + spec$n * log(n),
    sabic = deviance + spec$n * log((n + 2) / 24),
    converged = isTRUE(polished$converged), boundary = boundary,
    score = max(abs(evaluated$gradient)) / frame$n_values,
    information = if (!is.null(polished$hessian) && !boundary) -polished$hessian,
    row_scores = evaluated$scores, posteriors = posterior,
    profiles = max.col(posterior, ties.method = "first"),
    profile_probabilities = colMeans(posterior),
    entropy_sum = entropy_sum,
    relative_entropy = if (k > 1L) 1 - entropy_sum / (n * log(k)) else NA_real_,
    starts = start_table, best_start = best,
    n_best_replicated = sum(is.finite(scores) & scores >= max(scores[pool]) - tie),
    n_profiles = k, vars = spec$vars, factor_names = spec$factor_names,
    profile_covariates = spec$membership, covariates = spec$covariates,
    covariance_structure = base$covariance_structure, frame = frame,
    covariate_moments = .fms_covariate_moments(frame, posterior),
    base_log_likelihood = base$log_likelihood, min_variance = spec$min_variance,
    tol = settings$tol, max_iter = settings$max_iter, n_starts = settings$n_starts,
    select_start = settings$select_start, boundary_policy = settings$boundary,
    missing = settings$missing, switches = settings$switches,
    n_factors = settings$n_factors), class = "latents_fmm_structural")
  .fms_warn(fit)
  .latents_keep_data(fit, data)
}

#' Give the factors of unit variance their sign
#'
#' Factors whose variance is fixed at one are identified up to their sign,
#' the same in every profile once a slope or a loading is shared: each
#' factor's loadings, summed over the profiles, are made positive, and its
#' means and regressions follow.
#' @param theta The packed vector.
#' @param spec From `.fms_spec()`.
#' @return The packed vector, signs fixed.
#' @noRd
.fms_orient <- function(theta, spec) {
  if (!identical(spec$psi, "one")) return(theta)
  parts <- .fms_unpack(theta, spec)
  signs <- ifelse(colSums(Reduce(`+`, lapply(parts$profiles, `[[`, "lambda"))) < 0, -1, 1)
  if (all(signs > 0)) return(theta)
  flipped <- lapply(parts$profiles, function(part) {
    part$lambda <- sweep(part$lambda, 2L, signs, "*")
    part$alpha <- part$alpha * signs
    part$gamma <- part$gamma * signs
    part$beta <- part$beta * tcrossprod(signs)
    part
  })
  .fms_pack(flipped, parts$logit, spec)
}

#' The covariance of the structural covariates in each profile
#'
#' The posterior-weighted covariance of the covariates within each profile,
#' and over all rows: the variances the standardized estimates use.
#' @param frame The model's data.
#' @param posterior Rows by profiles.
#' @return A list with `profiles` (one px by px matrix per profile) and
#'   `overall`.
#' @noRd
.fms_covariate_moments <- function(frame, posterior) {
  x <- frame$x
  within <- lapply(seq_len(ncol(posterior)), function(profile) {
    weight <- posterior[, profile] / sum(posterior[, profile])
    centred <- sweep(x, 2L, colSums(x * weight))
    crossprod(centred, centred * weight)
  })
  overall <- crossprod(sweep(x, 2L, colMeans(x))) / nrow(x)
  list(profiles = within, overall = overall)
}

#' Report a structural fit that is not a regular maximum
#' @param fit A `latents_fmm_structural` fit.
#' @return `NULL`, invisibly; raises `latents_boundary` and
#'   `latents_unconverged` warnings.
#' @noRd
.fms_warn <- function(fit) {
  if (isTRUE(fit$boundary)) {
    warning(warningCondition(paste(
      "A unique variance or a factor variance is on its lower bound",
      "(`min_variance`): the estimate is at the edge of the parameter space and",
      "has no Wald standard errors."), class = "latents_boundary", call = NULL))
  } else if (is.null(fit$information)) {
    warning(warningCondition(paste(
      "The observed information is not positive definite at the estimate: the",
      "model is not identified there, or the search stopped at a saddle. No",
      "standard errors are given."), class = "latents_boundary", call = NULL))
  }
  if (!isTRUE(fit$converged) && !isTRUE(fit$boundary)) {
    warning(warningCondition(sprintf(paste(
      "The fit did not converge: the largest score per observed value is %.3g,",
      "above `tol`. Raise `max_iter` or `n_starts`."), fit$score),
      class = "latents_unconverged", call = NULL))
  }
  invisible(NULL)
}

#' The same fit with its profiles in another order
#'
#' The model is the same under any numbering of the profiles, but its
#' coordinates are not: the first profile's factor means are zero and the
#' last profile's membership logits are. With `shift = A_r alpha_r` of the new
#' first profile `r`, the intercepts become `nu + Lambda shift`, each
#' profile's factor means `alpha_k - (I - B_k) shift` and the logits their
#' differences from the new last profile's, which leaves every profile's
#' mean, slopes, covariance and membership probability as they were. The
#' information and the row scores follow by the Jacobian of that map.
#' @param fit A `latents_fmm_structural` fit.
#' @param order The current number of each new profile: `order[1]` becomes
#'   profile 1.
#' @return The fit, renumbered.
#' @noRd
.fms_relabel <- function(fit, order) {
  spec <- fit$spec
  stopifnot("`order` must be a permutation of the profiles" =
              identical(sort(as.integer(order)), seq_len(spec$k)))
  map <- function(theta) {
    parts <- .fms_unpack(theta, spec)
    reference <- parts$profiles[[order[1L]]]
    shift <- drop(reference$a %*% reference$alpha)
    moved <- lapply(order, function(profile) {
      part <- parts$profiles[[profile]]
      part$nu <- part$nu + drop(part$lambda %*% shift)
      part$alpha <- part$alpha - drop((diag(spec$q) - part$beta) %*% shift)
      part
    })
    logit <- parts$logit[order, , drop = FALSE]
    .fms_pack(moved, sweep(logit, 2L, logit[spec$k, ]), spec, clip = FALSE)
  }
  jacobian <- .inference_numeric_jacobian(map, fit$coefficients)
  inverse <- solve(jacobian)
  fit$coefficients <- map(fit$coefficients)
  if (!is.null(fit$information)) {
    information <- crossprod(inverse, fit$information %*% inverse)
    fit$information <- (information + t(information)) / 2
  }
  if (!is.null(fit$row_scores)) fit$row_scores <- fit$row_scores %*% inverse
  # A view of a factor mixture (`.fms_view()`) holds no classification.
  if (!is.null(fit$posteriors)) {
    fit$posteriors <- fit$posteriors[, order, drop = FALSE]
    fit$profiles <- match(fit$profiles, order)
    fit$profile_probabilities <- fit$profile_probabilities[order]
  }
  fit$covariate_moments$profiles <- fit$covariate_moments$profiles[order]
  fit
}
