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
# The log likelihood of the rows is maximized directly, in coordinates that
# do not depend on the units of a covariate, nor on its origin where the
# model does not (`.fms_problem()`): the same specification on centred and
# scaled covariates and an orthonormal membership design. The starts are the factor mixture without the structural parts
# (fmm()'s own search) with slopes at zero, the same with the slopes its
# factor scores give, a partition of the rows by a mixture of regressions of
# the pooled factor scores, random slopes of either sign, and perturbations;
# each is searched by a bounded quasi-Newton method (L-BFGS-B) with the
# analytic gradient, and the best candidates are finished by Newton steps
# with the differenced gradient as curvature. Unique variances and factor
# (residual) variances are searched as logarithms, a free factor covariance
# through its Cholesky factor with a logarithmic diagonal, each bounded below
# by `min_variance`; the correlation matrix of unit-variance factors
# (R/factor-mixture-correlated.R) is searched as a lower triangular matrix of
# unit diagonal whose rows are scaled to length one, which reaches every
# correlation matrix without a bound. The observed information is the differenced gradient at
# the maximum; the sandwich uses the row scores.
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
  # A name on a value does not change it.
  modes <- lapply(modes, unname)
  if (!all(valid_mode)) {
    bad("Each value of a list in `%s` must be \"equal\" or \"varying\".")
  }
  # strsplit() drops an empty last piece, which would read "f ~ x~" and
  # "f ~ x+" as "f ~ x": a trailing blank keeps it.
  pieces <- strsplit(paste0(formulas, " "), "~", fixed = TRUE)
  if (any(lengths(pieces) != 2L)) {
    bad("Each term of `%s` must be written \"outcome ~ predictor\", with one `~`.")
  }
  rows <- do.call(rbind, Map(function(piece, mode) {
    outcome <- trimws(piece[1L])
    predictors <- trimws(strsplit(paste0(piece[2L], " "), "+", fixed = TRUE)[[1L]])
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
#'   `"zero"`, `"free"` or `"correlation"`: unit variances, the exogenous
#'   factors correlated), `exogenous`, `endogenous`, `residual` (an index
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
  with_mean <- if (factor$intercepts_shared) seq_len(k)[-1L]
  if (length(with_mean) > 0L) {
    alpha[with_mean, ] <- matrix(unlist(lapply(with_mean, function(profile) {
      take(q, sprintf("factor_mean[profile_%d,%s]", profile, factor_names))
    }), use.names = FALSE), length(with_mean), q, byrow = TRUE)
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
  psi <- if (isTRUE(factor$correlated) && length(exogenous) > 1L) "correlation" else
    switch(factor$factor_variances, one = "one", zero = "zero", "free")
  pairs <- which(lower.tri(diag(length(exogenous)), diag = !identical(psi, "correlation")),
                 arr.ind = TRUE)
  on_diagonal <- pairs[, 1L] == pairs[, 2L]
  psi_shared <- identical(factor$factor_variances, "equal")
  chol_rows <- if (identical(psi, "correlation")) per_profile(TRUE, nrow(pairs), function(tag) {
    sprintf("factor_correlation_root[%s,%s,%s]", tag, factor_names[exogenous[pairs[, 1L]]],
            factor_names[exogenous[pairs[, 2L]]])
  }) else if (identical(psi, "free")) per_profile(psi_shared, nrow(pairs), function(tag) {
    first <- factor_names[exogenous[pairs[, 1L]]]
    second <- factor_names[exogenous[pairs[, 2L]]]
    ifelse(on_diagonal, sprintf("log_factor_scale[%s,%s]", tag, first),
           sprintf("factor_cholesky[%s,%s,%s]", tag, first, second))
  }, ifelse(on_diagonal, log_bound / 2, -Inf)) else matrix(0L, k, 0L)
  chol <- lapply(seq_len(k), function(profile) {
    block <- matrix(0L, length(exogenous), length(exogenous))
    if (psi %in% c("free", "correlation")) block[pairs] <- chol_rows[profile, ]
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
    if (spec$psi %in% c("one", "correlation")) psi <- diag(q)
    spread <- NULL
    if (identical(spec$psi, "correlation")) {
      root <- .fms_fill(spec$chol[[profile]], theta, diag(length(spec$exogenous)))
      spread <- sqrt(rowSums(root^2))
      factor_chol <- root / spread
      psi[spec$exogenous, spec$exogenous] <- tcrossprod(factor_chol)
      diag(psi) <- 1
    }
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
         kappa = kappa, psi = psi, chol = factor_chol, spread = spread, theta = unique,
         a = a, g = g,
         mu = nu + drop(g %*% alpha), slopes = kappa + g %*% gamma,
         sigma = g %*% psi %*% t(g) + diag(unique, spec$d))
  })
  # The skews and degrees of freedom of fmm(distribution = )
  # (R/factor-mixture-distribution.R).
  if (!is.null(spec$distribution)) profiles <- .fmd_unpack(profiles, theta, spec)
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
  if (identical(spec$psi, "correlation")) {
    exogenous <- spec$exogenous
    gpsi <- crossprod(g, gs %*% g)[exogenous, exogenous, drop = FALSE]
    gl <- 2 * gpsi %*% part$chol
    # A row l = r / |r| of the root moves by (I - l l') dr / |r|.
    out <- add(out, spec$chol[[profile]],
               (gl - part$chol * rowSums(gl * part$chol)) / part$spread)
  }
  out
}

#' The scores of the rows of one profile and pattern
#'
#' `.fms_chain()` applied to every row at once. A row with standardized
#' residual `v = Sigma^-1 (y - E y)` and posterior weight `p` has `gmu = p v`,
#' `gc = p v x'` and `gs = (p v v' - p Sigma^-1) / 2`, each of rank one beside
#' a constant, so every coordinate's column is a product of two columns of
#' `v`, `v G`, `x` and `alpha + Gamma x + Psi G' v`: the scores take the
#' memory of their own matrix (rows by coordinates) and of rows by indicators,
#' and no matrix in the squared number of indicators per row.
#' @param part One profile of `.fms_unpack()`.
#' @param spec,profile The specification and the profile.
#' @param v The standardized residuals, rows by indicators, zero where an
#'   indicator is missing.
#' @param x The rows' covariates.
#' @param weight The rows' posterior probabilities of the profile.
#' @param precision The inverse covariance, zero in the rows and columns of a
#'   missing indicator.
#' @return A matrix, rows by packed coordinates.
#' @noRd
.fms_row_chain <- function(part, spec, profile, v, x, weight, precision) {
  out <- matrix(0, nrow(v), spec$n)
  # `value(cells)` gives one column per free cell of an index matrix.
  add <- function(out, index, value) {
    cells <- which(index > 0L, arr.ind = TRUE)
    if (nrow(cells) == 0L) return(out)
    at <- index[cells]
    out[, at] <- out[, at] + value(cells)
    out
  }
  constant <- function(values) tcrossprod(weight, values)
  g <- part$g
  w <- v * weight
  wg <- w %*% g
  vg <- v %*% g
  # alpha + Gamma x + Psi G' v, then carried through (I - B)^-1.
  through <- (matrix(part$alpha, nrow(v), spec$q, byrow = TRUE) + x %*% t(part$gamma) +
                vg %*% part$psi) %*% t(part$a)
  weighted_loading <- precision %*% g %*% part$psi %*% t(part$a)
  weighted_path <- crossprod(g, weighted_loading)
  row_index <- function(index) matrix(index, 1L)
  out <- add(out, row_index(spec$nu[profile, ]), function(cells) w[, cells[, 2L], drop = FALSE])
  out <- add(out, row_index(spec$alpha[profile, ]),
             function(cells) wg[, cells[, 2L], drop = FALSE])
  out <- add(out, spec$kappa[[profile]], function(cells) {
    w[, cells[, 1L], drop = FALSE] * x[, cells[, 2L], drop = FALSE]
  })
  out <- add(out, spec$gamma[[profile]], function(cells) {
    wg[, cells[, 1L], drop = FALSE] * x[, cells[, 2L], drop = FALSE]
  })
  out <- add(out, spec$lambda[[profile]], function(cells) {
    w[, cells[, 1L], drop = FALSE] * through[, cells[, 2L], drop = FALSE] -
      constant(weighted_loading[cells])
  })
  out <- add(out, spec$beta[[profile]], function(cells) {
    wg[, cells[, 1L], drop = FALSE] * through[, cells[, 2L], drop = FALSE] -
      constant(weighted_path[cells])
  })
  out <- add(out, row_index(spec$theta[profile, ]), function(cells) {
    at <- cells[, 2L]
    sweep(w[, at, drop = FALSE] * v[, at, drop = FALSE] - constant(diag(precision)[at]),
          2L, part$theta[at] / 2, "*")
  })
  if (identical(spec$psi, "free")) {
    factor_precision <- crossprod(g, precision %*% g)
    exogenous <- spec$exogenous
    endogenous <- spec$endogenous
    if (length(exogenous) > 0L) {
      vg_root <- vg[, exogenous, drop = FALSE] %*% part$chol
      precision_root <- factor_precision[exogenous, exogenous, drop = FALSE] %*% part$chol
      out <- add(out, spec$chol[[profile]], function(cells) {
        columns <- wg[, exogenous[cells[, 1L]], drop = FALSE] *
          vg_root[, cells[, 2L], drop = FALSE] - constant(precision_root[cells])
        on_diagonal <- cells[, 1L] == cells[, 2L]
        sweep(columns, 2L, ifelse(on_diagonal, diag(part$chol)[cells[, 1L]], 1), "*")
      })
    }
    out <- add(out, row_index(spec$residual[profile, ]), function(cells) {
      at <- endogenous[cells[, 2L]]
      sweep(wg[, at, drop = FALSE] * vg[, at, drop = FALSE] -
              constant(diag(factor_precision)[at]), 2L, diag(part$psi)[at] / 2, "*")
    })
  }
  if (identical(spec$psi, "correlation")) {
    exogenous <- spec$exogenous
    root <- part$chol
    vg_root <- vg[, exogenous, drop = FALSE] %*% root
    precision_root <- crossprod(g, precision %*% g)[exogenous, exogenous, drop = FALSE] %*% root
    # `.fms_chain()`'s projection of each row of the root, for every row of
    # the data: the part along the root's own row is taken out.
    along <- vg_root %*% t(root)
    precision_along <- rowSums(precision_root * root)
    out <- add(out, spec$chol[[profile]], function(cells) {
      scores <- wg[, exogenous[cells[, 1L]], drop = FALSE]
      columns <- scores * vg_root[, cells[, 2L], drop = FALSE] - constant(precision_root[cells])
      own <- scores * along[, cells[, 1L], drop = FALSE] -
        constant(precision_along[cells[, 1L]])
      sweep(columns - sweep(own, 2L, root[cells], "*"), 2L, part$spread[cells[, 1L]], "/")
    })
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
  if (!is.null(spec$distribution)) {
    return(.fmd_evaluate(theta, spec, data, gradient = gradient, scores = scores))
  }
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
    rows_score <- matrix(0, data$n, spec$n)
    pieces <- lapply(seq_along(data$patterns), function(at) {
      pattern <- data$patterns[[at]]
      observed <- pattern$observed
      covariates <- data$x[pattern$rows, , drop = FALSE]
      Reduce(`+`, lapply(seq_len(k), function(profile) {
        cell <- cells[[at]][[profile]]
        embedded <- matrix(0, length(pattern$rows), d)
        embedded[, observed] <- cell$weighted
        precision <- matrix(0, d, d)
        precision[observed, observed] <- cell$precision
        .fms_row_chain(parts$profiles[[profile]], spec, profile, embedded, covariates,
                       posterior[pattern$rows, profile], precision)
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
    if (identical(spec$psi, "correlation")) {
      root <- t(chol(part$psi[spec$exogenous, spec$exogenous, drop = FALSE]))
      theta <- put(theta, spec$chol[[profile]], root / diag(root))
    }
    theta
  }, rev(seq_len(spec$k)), theta)
  theta <- put(theta, spec$logit, logit)
  if (!is.null(spec$distribution)) theta <- .fmd_pack(theta, parts, spec)
  names(theta) <- spec$names
  if (!clip) return(theta)
  theta <- pmax(theta, spec$lower)
  if (is.null(spec$upper)) theta else pmin(theta, spec$upper)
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
    array(unlist(loadings, use.names = FALSE), c(d, q, k)), fit$factor_covariances)
  psi <- if (factor$correlated) unname(matrix(fit$factor_covariances[, , 1L], q, q)) else
    diag(q)
  means <- unname(as.matrix(fit$means))
  lapply(seq_len(k), function(profile) {
    list(nu = means[profile, ], alpha = numeric(q), lambda = loadings[[profile]],
         psi = psi, theta = uniquenesses[profile, ])
  })
}

#' Starting matrices for the structural parts
#'
#' The measurement part is the factor mixture's; the regressions on
#' covariates and the direct effects start at zero, and a regression among
#' factors at the regression its factor covariance implies, with the residual
#' variance that leaves. Factors of unit variance have a residual variance of
#' one instead, so their scale moves into their loadings.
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
    unit <- isTRUE(spec$factor$correlated)
    if ((identical(spec$psi, "free") || unit) && length(spec$endogenous) > 0L) {
      total <- part$psi
      solved <- lapply(spec$endogenous, function(outcome) {
        predictors <- which(spec$beta[[profile]][outcome, ] > 0L)
        # The factor covariance of a fitted factor mixture is positive
        # definite; one that is not gives a start without this regression.
        slopes <- tryCatch(
          drop(chol2inv(chol(total[predictors, predictors, drop = FALSE])) %*%
                 total[predictors, outcome]),
          error = function(condition) numeric(length(predictors)))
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
      if (unit) {
        spread <- sqrt(diag(psi))
        part$lambda <- sweep(part$lambda, 2L, spread, "*")
        part$alpha <- part$alpha / spread
        beta <- beta * outer(1 / spread, spread)
        psi <- psi / tcrossprod(spread)
      }
    }
    list(nu = part$nu, alpha = part$alpha, lambda = part$lambda,
         gamma = matrix(0, q, spec$px), beta = beta, kappa = matrix(0, spec$d, spec$px),
         psi = psi, theta = pmax(part$theta, spec$min_variance))
  })
}

#' Solve the intercepts and factor means for the profiles' means
#'
#' The mean of profile `k` at covariate zero is `nu_k + G_k alpha_k`, linear
#' in the free intercepts and factor means given the loadings and the
#' regressions among factors: they are solved by least squares for the given
#' means, exactly where the model can have those means.
#' @param theta The packed vector, whose other coordinates are kept.
#' @param spec From `.fms_spec()`.
#' @param targets One mean vector per profile.
#' @return The packed vector with its intercepts and factor means solved; a
#'   coordinate the system does not determine keeps its value.
#' @noRd
.fms_intercepts <- function(theta, spec, targets) {
  parts <- .fms_unpack(theta, spec)$profiles
  free <- sort(unique(c(spec$nu[spec$nu > 0L], spec$alpha[spec$alpha > 0L])))
  if (length(free) == 0L) return(theta)
  blocks <- lapply(seq_len(spec$k), function(profile) {
    block <- matrix(0, spec$d, length(free))
    block[cbind(seq_len(spec$d), match(spec$nu[profile, ], free))] <- 1
    with_mean <- which(spec$alpha[profile, ] > 0L)
    block[, match(spec$alpha[profile, with_mean], free)] <-
      parts[[profile]]$g[, with_mean, drop = FALSE]
    block
  })
  found <- qr.coef(qr(do.call(rbind, blocks)), unlist(targets, use.names = FALSE))
  theta[free] <- ifelse(is.finite(found), found, theta[free])
  theta
}

#' The same model after an affine change of its covariates
#'
#' With `x = centre + scale * u` the model of `y` given `x` is the model of
#' `y` given `u` whose slopes are `K scale` and `Gamma scale` and whose
#' profile means at `u = 0` are those at `x = centre`,
#' `nu_k + G_k alpha_k + (K_k + G_k Gamma_k) centre`; the intercepts and factor
#' means are solved for them (`.fms_intercepts()`). The membership
#' coefficients are carried by `logit_map`. The change is exact where the
#' model can hold the moved means (`.fms_origin_free()`), and always for
#' `centre = 0`.
#' @param theta The packed vector.
#' @param spec From `.fms_spec()`.
#' @param centre,scale One value per structural covariate.
#' @param logit_map The matrix that carries a profile's membership
#'   coefficients.
#' @return The packed vector of the model in `u`.
#' @noRd
.fms_move <- function(theta, spec, centre, scale, logit_map) {
  parts <- .fms_unpack(theta, spec)$profiles
  moved <- theta
  scaled <- function(moved, blocks) {
    index <- unlist(blocks, use.names = FALSE)
    column <- unlist(lapply(blocks, col), use.names = FALSE)
    keep <- index > 0L & !duplicated(index)
    moved[index[keep]] <- theta[index[keep]] * scale[column[keep]]
    moved
  }
  moved <- scaled(scaled(moved, spec$kappa), spec$gamma)
  moved <- Reduce(function(moved, profile) {
    at <- spec$logit[profile, ]
    moved[at] <- drop(logit_map %*% theta[at])
    moved
  }, seq_len(spec$k - 1L), moved)
  if (any(centre != 0)) {
    moved <- .fms_intercepts(moved, spec, lapply(parts, function(part) {
      part$mu + drop(part$slopes %*% centre)
    }))
  }
  moved
}

#' A fixed point of the parameter space with unequal values in every block
#' @param spec From `.fms_spec()`.
#' @param at A number that sets the point.
#' @return A packed vector.
#' @noRd
.fms_generic_point <- function(spec, at = 1.3) {
  0.35 * sin(at * seq_len(spec$n)) + 0.1 * cos(seq_len(spec$n))
}

#' Which covariates' origins the model does not depend on
#'
#' Moving the origin of a covariate changes the profiles' means at covariate
#' zero by its slopes. Where the intercepts and factor means can take the
#' moved means in every profile the model is the same for any origin; they
#' cannot when the intercepts are equal across profiles and the covariate's
#' direct effect, or its effect on a factor whose loadings differ, is not: the
#' equality then holds at covariate zero and nowhere else. Decided at a
#' generic point (`.fms_generic_point()`), one covariate at a time.
#' @param spec From `.fms_spec()`.
#' @return One logical per structural covariate.
#' @noRd
.fms_origin_free <- function(spec) {
  theta <- .fms_generic_point(spec)
  before <- .fms_unpack(theta, spec)$profiles
  vapply(seq_len(spec$px), function(covariate) {
    centre <- as.numeric(seq_len(spec$px) == covariate)
    after <- .fms_unpack(.fms_move(theta, spec, centre, rep(1, spec$px), diag(ncol(spec$logit))),
                         spec)$profiles
    gap <- unlist(Map(function(old, new) new$mu - old$mu - old$slopes[, covariate],
                      before, after), use.names = FALSE)
    max(abs(gap)) <= 1e-8
  }, logical(1))
}

#' The search coordinates of a structural factor mixture
#'
#' The likelihood is the same function of the model whatever the units and
#' the origin of a covariate, but its packed coordinates are not: a slope is
#' per unit of the covariate, and an intercept, a factor mean and a membership
#' intercept are values at covariate zero. A covariate in units of 1e-8, or
#' with a mean of 1e10, then leaves scores and curvatures that differ by many
#' orders of magnitude between coordinates, which stops a search early and
#' makes the information numerically singular.
#'
#' The model is therefore searched as the same specification on standardized
#' data (`.fms_move()`): each structural covariate divided by its standard
#' deviation and, where the model does not depend on its origin
#' (`.fms_origin_free()`), centred at its mean; and the membership design made
#' orthonormal (`.multilpa_design_basis()`), so that a membership coefficient
#' is a logit at the covariates' means or its change per standard deviation,
#' as [lpa()] measures it. A membership coordinate is held within `limit`: a
#' search that reaches it is at a separated or empty profile. A covariate
#' whose origin the model depends on is scaled and not centred; such a model
#' is in the units of that covariate's distance from zero by its own
#' definition.
#' @param spec From `.fms_spec()`.
#' @param frame From `.fms_data()`.
#' @param limit The bound of a membership coordinate.
#' @return A list: `spec`, `frame` (the standardized data), `centre`, `scale`
#'   and `basis` (the change of the covariates and of the membership design),
#'   `lower`, `upper`, `variance` (the coordinates bounded below by
#'   `min_variance`) and `logit` (the membership coordinates).
#' @noRd
.fms_problem <- function(spec, frame, limit = 25) {
  mean <- colMeans(frame$x)
  scale <- sqrt(colMeans(sweep(frame$x, 2L, mean)^2))
  basis <- .multilpa_design_basis(frame$z1)
  stopifnot("the covariates vary and the membership design has full rank" =
              all(scale > 0) && !is.null(basis))
  centre <- ifelse(.fms_origin_free(spec), mean, 0)
  logit <- sort(unique(spec$logit[spec$logit > 0L]))
  lower <- spec$lower
  upper <- spec$upper %||% rep(Inf, spec$n)
  lower[logit] <- -limit
  upper[logit] <- limit
  frame$x <- sweep(sweep(frame$x, 2L, centre), 2L, scale, "/")
  frame$z1 <- t(backsolve(basis, t(frame$z1), transpose = TRUE))
  list(spec = spec, frame = frame, centre = centre, scale = scale, basis = basis,
       lower = lower, upper = upper,
       # The degrees of freedom of fmm(distribution = ) are bounded too, and
       # are not variances: a profile without heavy tails has them on their
       # upper bound.
       variance = setdiff(which(is.finite(spec$lower)), spec$df), logit = logit)
}

#' The packed vector of a point in the search coordinates
#' @param phi The search coordinates.
#' @param problem From `.fms_problem()`.
#' @return The packed vector in the covariates' own units, named.
#' @noRd
.fms_theta <- function(phi, problem) {
  stats::setNames(.fms_move(unname(phi), problem$spec, -problem$centre / problem$scale,
                            1 / problem$scale,
                            backsolve(problem$basis, diag(ncol(problem$basis)))),
                  problem$spec$names)
}

#' The search coordinates of a packed vector
#' @param theta The packed vector.
#' @param problem From `.fms_problem()`.
#' @return The search coordinates, named as the packed vector.
#' @noRd
.fms_phi <- function(theta, problem) {
  stats::setNames(.fms_move(unname(theta), problem$spec, problem$centre, problem$scale,
                            problem$basis), problem$spec$names)
}

#' Log likelihood, gradient and row scores in the search coordinates
#' @param phi The search coordinates.
#' @param problem From `.fms_problem()`.
#' @param gradient,scores As in `.fms_evaluate()`.
#' @return `.fms_evaluate()`'s list, the gradient and the scores with respect
#'   to `phi`.
#' @noRd
.fms_at <- function(phi, problem, gradient = TRUE, scores = FALSE) {
  .fms_evaluate(phi, problem$spec, problem$frame, gradient = gradient, scores = scores)
}

#' Perturb a start
#'
#' Locations move by a fraction of the indicators' standard deviations, the
#' membership coordinates by a standard normal, scales by a factor between
#' `exp(-0.5)` and `exp(0.5)`, and the slopes by a small normal draw.
#' @param phi A start, in the search coordinates.
#' @param problem From `.fms_problem()`.
#' @param spread The indicators' standard deviations.
#' @return A vector inside the bounds.
#' @noRd
.fms_perturb <- function(phi, problem, spread) {
  spec <- problem$spec
  block <- sub("\\[.*$", "", spec$names)
  location <- block %in% c("intercept", "factor_mean")
  scale <- startsWith(block, "log_")
  noise <- stats::rnorm(spec$n, sd = ifelse(location, 0.4 * mean(spread),
                                            ifelse(block == "logit", 1, 0.2)))
  noise[scale] <- stats::runif(sum(scale), -0.5, 0.5)
  noise[block == "loading"] <- noise[block == "loading"] * 0.5
  pmin(pmax(phi + noise, problem$lower), problem$upper)
}

#' A weighted regression for a start
#' @param outcome,design,weight The outcome, its predictors (without the
#'   constant) and the rows' weights; rows with a missing outcome are left
#'   out.
#' @return A list with `intercept`, `slopes` (zero where the regression has
#'   no value) and `sigma`, the residual standard deviation.
#' @noRd
.fms_start_regression <- function(outcome, design, weight) {
  rows <- which(is.finite(outcome) & weight > 0)
  none <- list(intercept = 0, slopes = numeric(ncol(design)), sigma = 1)
  if (length(rows) <= ncol(design) + 1L) return(none)
  found <- stats::lm.wfit(cbind(1, design[rows, , drop = FALSE]), outcome[rows], weight[rows])
  value <- unname(found$coefficients)
  value[!is.finite(value)] <- 0
  sigma <- sqrt(sum(weight[rows] * found$residuals^2) / sum(weight[rows]))
  list(intercept = value[1L], slopes = value[-1L],
       sigma = if (is.finite(sigma) && sigma > 0) sigma else 1)
}

#' The regressions a start of the structural parts estimates
#'
#' One target per factor regressed on covariates (its score) and per
#' indicator with a direct effect (its residual from the factors), with the
#' covariates of its terms.
#' @param spec From `.fms_spec()`.
#' @param part One profile's matrices, of which `nu` and `lambda` define the
#'   indicators' residuals.
#' @param scores The factor scores, rows by factors.
#' @param frame The searched data.
#' @return A list of targets: `kind` (`"factor"` or `"indicator"`), `at` (its
#'   number), `columns` (the covariates) and `values`.
#' @noRd
.fms_start_targets <- function(spec, part, scores, frame) {
  used <- function(blocks, row) {
    which(Reduce(`+`, lapply(blocks, function(block) block[row, ] > 0L)) > 0L)
  }
  with_terms <- function(targets) Filter(function(target) length(target$columns) > 0L, targets)
  fitted <- sweep(scores %*% t(part$lambda), 2L, part$nu, "+")
  c(with_terms(lapply(seq_len(spec$q), function(at) {
    list(kind = "factor", at = at, columns = used(spec$gamma, at), values = scores[, at])
  })), with_terms(lapply(seq_len(spec$d), function(at) {
    list(kind = "indicator", at = at, columns = used(spec$kappa, at),
         values = frame$y[, at] - fitted[, at])
  })))
}

#' Give one profile's start the slopes of its targets' regressions
#'
#' The slopes become the profile's effects, and its factor means and
#' intercepts move by `shift` (a function of a target and its regression).
#' @param part One profile's start.
#' @param targets From `.fms_start_targets()`.
#' @param fits One regression per target (`.fms_start_regression()`), or
#'   random slopes in the same form.
#' @param shift A function of a target and its fit: the change of the
#'   target's location.
#' @return The profile's start.
#' @noRd
.fms_start_apply <- function(part, targets, fits, shift) {
  Reduce(function(part, at) {
    target <- targets[[at]]
    fit <- fits[[at]]
    if (identical(target$kind, "factor")) {
      part$gamma[target$at, target$columns] <- fit$slopes
      part$alpha[target$at] <- part$alpha[target$at] + shift(target, fit)
    } else {
      part$kappa[target$at, target$columns] <- fit$slopes
      part$nu[target$at] <- part$nu[target$at] + shift(target, fit)
    }
    part
  }, seq_along(targets), part)
}

#' A partition of the rows by a mixture of regressions
#'
#' A `k`-component mixture of the targets' regressions on their covariates
#' (independent normal targets), from random slopes of either sign in the
#' targets' own units, by a bounded number of EM iterations: the
#' heterogeneity in effects that a factor mixture without covariates cannot
#' show.
#' @param targets From `.fms_start_targets()`.
#' @param x The scaled covariates.
#' @param k The number of profiles.
#' @param iterations The EM iterations.
#' @return A list with `fits` (per profile, one regression per target) and
#'   `shares`.
#' @noRd
.fms_start_partition <- function(targets, x, k, iterations = 40L) {
  n <- nrow(x)
  spread <- vapply(targets, function(target) stats::sd(target$values, na.rm = TRUE), numeric(1))
  spread[!is.finite(spread) | spread <= 0] <- 1
  centre <- vapply(targets, function(target) mean(target$values, na.rm = TRUE), numeric(1))
  fits <- lapply(seq_len(k), function(profile) {
    lapply(seq_along(targets), function(at) {
      list(intercept = centre[at], sigma = spread[at],
           slopes = stats::rnorm(length(targets[[at]]$columns), sd = spread[at]))
    })
  })
  state <- list(fits = fits, shares = rep(1 / k, k))
  responsibilities <- function(state) {
    log_joint <- vapply(seq_len(k), function(profile) {
      log(state$shares[profile]) + Reduce(`+`, lapply(seq_along(targets), function(at) {
        fit <- state$fits[[profile]][[at]]
        target <- targets[[at]]
        density <- stats::dnorm(target$values, fit$intercept +
                                  drop(x[, target$columns, drop = FALSE] %*% fit$slopes),
                                fit$sigma, log = TRUE)
        # A missing indicator says nothing of the row's profile.
        ifelse(is.na(target$values), 0, density)
      }))
    }, numeric(n))
    log_joint <- matrix(log_joint, n, k)
    weight <- exp(log_joint - apply(log_joint, 1L, max))
    weight / rowSums(weight)
  }
  # Each EM iteration starts from the last; bounded by `iterations`.
  for (iteration in seq_len(iterations)) {
    weight <- responsibilities(state)
    state$shares <- pmax(colMeans(weight), 1e-6)
    state$fits <- lapply(seq_len(k), function(profile) {
      lapply(targets, function(target) {
        .fms_start_regression(target$values, x[, target$columns, drop = FALSE],
                              weight[, profile])
      })
    })
  }
  state
}

#' The starts of the structural search
#'
#' In the search coordinates (`.fms_problem()`):
#'
#' * `"fmm"`: the factor mixture without the structural parts, slopes zero;
#' * `"posterior"`: that solution with, in each profile, the slopes of the
#'   regressions of its factor scores (and of the indicators' residuals) on
#'   the covariates, weighted by the rows' posterior probabilities;
#' * `"partition"`: the pooled measurement model in every profile, and the
#'   profiles a mixture of regressions of the pooled factor scores finds from
#'   random slopes (`.fms_start_partition()`);
#' * `"draws"`: the factor mixture's solution with random slopes of either
#'   sign, in the units of the factor scores;
#' * `"perturbed"`: a random perturbation of the first (`.fms_perturb()`).
#'
#' A model without an effect of a covariate on a factor or an indicator has
#' the first and perturbations of it. A start's profile means are given
#' profile by profile, and the model's intercepts and factor means are
#' solved for them (`.fms_intercepts()`).
#' @param base_parts,shares The factor mixture's matrices and proportions.
#' @param problem From `.fms_problem()`.
#' @param n_starts How many.
#' @param spread The indicators' standard deviations.
#' @return A list with `starts` (search coordinates) and `kinds`.
#' @noRd
.fms_starts <- function(base_parts, shares, problem, n_starts, spread) {
  spec <- problem$spec
  frame <- problem$frame
  k <- spec$k
  shares <- pmax(shares, 1e-8)
  inside <- function(phi) {
    pmin(pmax(stats::setNames(phi, spec$names), problem$lower), problem$upper)
  }
  # Membership coordinates of proportions without covariates: the intercept
  # alone, in the orthonormal design's coordinates.
  logit_of <- function(shares) {
    intercepts <- log(shares) - log(shares[k])
    matrix(vapply(intercepts, function(value) {
      drop(problem$basis %*% c(value, numeric(ncol(problem$basis) - 1L)))
    }, numeric(ncol(problem$basis))), k, byrow = TRUE)
  }
  path <- function(part) {
    if (any(part$beta != 0)) solve(diag(spec$q) - part$beta) else diag(spec$q)
  }
  # Profiles given by their own intercepts and factor means: the model's are
  # solved for the profiles' means.
  pack <- function(parts, shares) {
    packed <- .fms_pack(parts, logit_of(shares), spec)
    inside(.fms_intercepts(packed, spec, lapply(parts, function(part) {
      part$nu + drop(part$lambda %*% path(part) %*% part$alpha)
    })))
  }
  parts <- .fms_start_parts(base_parts, spec)
  first <- inside(.fms_pack(parts, logit_of(shares), spec))
  with_slopes <- any(unlist(spec$gamma) > 0L) || any(unlist(spec$kappa) > 0L)
  cycle <- if (!with_slopes) "perturbed" else if (k > 1L) {
    c("partition", "draws", "perturbed")
  } else c("draws", "perturbed")
  kinds <- c("fmm", if (with_slopes) "posterior", rep_len(cycle, n_starts))[seq_len(n_starts)]
  if (n_starts == 1L) return(list(starts = list(first), kinds = kinds))
  found <- .fms_factor_scores(first, spec, frame)
  weighted_mean <- function(target, weight) {
    colSums(frame$x[, target$columns, drop = FALSE] * weight) / sum(weight)
  }
  # A profile of the factor mixture with slopes from `slopes_of(target,
  # weight)`, its location kept at its own mean of the covariates.
  sloped <- function(slopes_of) {
    pack(lapply(seq_len(k), function(profile) {
      targets <- .fms_start_targets(spec, parts[[profile]],
                                    matrix(found$scores[, , profile], frame$n), frame)
      weight <- found$posterior[, profile]
      fits <- lapply(targets, slopes_of, weight = weight)
      .fms_start_apply(parts[[profile]], targets, fits, function(target, fit) {
        -sum(fit$slopes * weighted_mean(target, weight))
      })
    }), shares)
  }
  regressed <- function(target, weight) {
    .fms_start_regression(target$values, frame$x[, target$columns, drop = FALSE], weight)
  }
  drawn <- function(target, weight) {
    scale <- stats::sd(target$values, na.rm = TRUE)
    list(slopes = stats::rnorm(length(target$columns),
                               sd = if (is.finite(scale) && scale > 0) scale else 1))
  }
  # The measurement model of all rows as one profile: the profiles' matrices
  # averaged by their proportions, at the mean of the profiles' means.
  pooled <- local({
    mix <- function(name) {
      Reduce(`+`, Map(function(part, share) part[[name]] * share, parts, shares))
    }
    centre <- Reduce(`+`, Map(function(part, share) {
      (part$nu + drop(part$lambda %*% path(part) %*% part$alpha)) * share
    }, parts, shares))
    list(nu = centre, alpha = numeric(spec$q), lambda = mix("lambda"),
         gamma = matrix(0, spec$q, spec$px), beta = mix("beta"),
         kappa = matrix(0, spec$d, spec$px), psi = mix("psi"), theta = mix("theta"))
  })
  pooled_targets <- if ("partition" %in% kinds) {
    one <- .fms_factor_scores(pack(rep(list(pooled), k), rep(1 / k, k)), spec, frame)
    .fms_start_targets(spec, pooled, matrix(one$scores[, , 1L], frame$n), frame)
  }
  partitioned <- function() {
    partition <- .fms_start_partition(pooled_targets, frame$x, k)
    pack(lapply(seq_len(k), function(profile) {
      .fms_start_apply(pooled, pooled_targets, partition$fits[[profile]],
                       function(target, fit) fit$intercept)
    }), partition$shares)
  }
  starts <- c(list(first), lapply(kinds[-1L], function(kind) {
    switch(kind, posterior = sloped(regressed), draws = sloped(drawn),
           partition = partitioned(), perturbed = .fms_perturb(first, problem, spread))
  }))
  list(starts = starts, kinds = kinds)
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
#' @param start A start, in the search coordinates.
#' @param problem From `.fms_problem()`.
#' @param max_iter The quasi-Newton iterations allowed.
#' @return A list with `phi`, `log_likelihood`, `converged` (the search
#'   stopped by its own criterion), `iterations`, `boundary` (a variance on
#'   its bound), `extreme` (a membership coefficient beyond the limit of
#'   `.fms_extreme()`) and `error`.
#' @noRd
.fms_search <- function(start, problem, max_iter) {
  n <- problem$spec$n
  failed <- function(iterations, error) {
    list(phi = start, log_likelihood = -Inf, converged = FALSE, iterations = iterations,
         boundary = FALSE, extreme = FALSE, error = error)
  }
  # optim() asks for the value and the gradient of a point separately; one
  # evaluation serves both.
  last <- new.env(parent = emptyenv())
  at <- function(phi) {
    if (!identical(last$phi, phi)) {
      last$phi <- phi
      last$value <- tryCatch(.fms_at(phi, problem),
                             fms_no_likelihood = function(condition) NULL)
    }
    last$value
  }
  objective <- function(phi) {
    value <- at(phi)$log_likelihood
    # A point with no likelihood (a covariance without a Cholesky factor) is
    # refused to the line search as a large finite value.
    if (length(value) == 1L && is.finite(value)) -value else 1e300
  }
  slope <- function(phi) {
    gradient <- at(phi)$gradient
    if (is.null(gradient) || !all(is.finite(gradient))) numeric(n) else -gradient
  }
  found <- tryCatch(
    stats::optim(start, objective, slope, method = "L-BFGS-B", lower = problem$lower,
                 upper = problem$upper,
                 control = list(maxit = max_iter, factr = 10, pgtol = 0, lmm = 17)),
    error = function(condition) condition)
  if (inherits(found, "condition")) return(failed(0L, conditionMessage(found)))
  # A search that never left a point without a likelihood has found nothing.
  if (is.null(at(found$par)) || !is.finite(at(found$par)$log_likelihood)) {
    return(failed(unname(found$counts[["function"]]),
                  "no finite log likelihood at the end of the search"))
  }
  list(phi = stats::setNames(found$par, problem$spec$names), log_likelihood = -found$value,
       converged = found$convergence == 0L, iterations = unname(found$counts[["function"]]),
       boundary = .fms_at_bound(found$par, problem), extreme = .fms_extreme(found$par, problem),
       error = NA_character_)
}

#' Whether a search point has a variance on its lower bound
#'
#' Or, with correlated factors of unit variance, a factor of which the others
#' leave less than a millionth of its variance.
#' @param phi The search coordinates.
#' @param problem From `.fms_problem()`.
#' @return A single logical.
#' @noRd
.fms_at_bound <- function(phi, problem) {
  bounded <- problem$variance
  if (any(phi[bounded] <= problem$lower[bounded] + 1e-8)) return(TRUE)
  if (!identical(problem$spec$psi, "correlation")) return(FALSE)
  # Two factors of unit variance that have become one: the correlation
  # matrix's search has no bound to stop at.
  spread <- .fms_unpack(phi, problem$spec)$profiles[[1L]]$spread
  max(spread) >= 1e3
}

#' Whether the degrees of freedom of a profile are on a bound
#'
#' Only a fit of `fmm(distribution = )` has them
#' (R/factor-mixture-distribution.R). They are held there as a variance on
#' its bound is, but a start that ends there is not set aside: a profile
#' without heavy tails has them on their upper bound.
#' @param phi The search coordinates.
#' @param problem From `.fms_problem()`.
#' @return A single logical.
#' @noRd
.fms_df_bound <- function(phi, problem) {
  !is.null(problem$spec$distribution) && any(.fmd_df_edge(phi, problem))
}

#' Whether a membership coefficient is heading to infinity
#'
#' The rule of [lpa()]'s covariates (`.multilpa_cov_extreme()`): in the
#' coordinates in which the membership design is orthonormal, a logit beyond
#' `limit` at the covariates' means, or changing by more than `limit` over
#' one standard deviation, is a profile separated by the covariate or empty.
#' @param phi The search coordinates.
#' @param problem From `.fms_problem()`.
#' @param limit The largest unit-free coefficient treated as finite.
#' @return A single logical.
#' @noRd
.fms_extreme <- function(phi, problem, limit = 20) {
  any(abs(phi[problem$logit]) > limit)
}

#' The differenced gradient: minus the observed information
#' @param phi The search coordinates.
#' @param problem From `.fms_problem()`.
#' @return The symmetrized Hessian of the log likelihood in `phi`.
#' @noRd
.fms_hessian <- function(phi, problem) {
  hessian <- .inference_numeric_jacobian(
    function(point) .fms_at(point, problem)$gradient, phi, step = 1e-5)
  (hessian + t(hessian)) / 2
}

#' Whether an observed information identifies its parameters, and its inverse
#'
#' The information is scaled to a unit diagonal, which makes the verdict the
#' same in any units of the coordinates. The parameters are locally
#' identified at the estimate when the smallest eigenvalue of that matrix is
#' above `tolerance`: an eigenvalue of zero is a direction along which the
#' likelihood does not change, and the differenced gradient leaves such an
#' eigenvalue within about 1e-7 of zero.
#' @param information Minus the Hessian of the log likelihood.
#' @param tolerance The smallest eigenvalue of the scaled information of an
#'   identified model.
#' @return A list with `identified`, `smallest` (that eigenvalue, `NA`
#'   without a positive finite diagonal), `scale` (the square roots of the
#'   diagonal) and `inverse` (of the information, `NULL` when not
#'   identified).
#' @noRd
.fms_information_state <- function(information, tolerance = 1e-6) {
  none <- list(identified = FALSE, smallest = NA_real_, scale = NULL, inverse = NULL)
  if (length(information) == 0L) {
    return(list(identified = TRUE, smallest = 1, scale = numeric(), inverse = information))
  }
  if (!all(is.finite(information)) || any(diag(information) <= 0)) return(none)
  scale <- sqrt(diag(information))
  scaled <- information / tcrossprod(scale)
  smallest <- min(eigen(scaled, symmetric = TRUE, only.values = TRUE)$values)
  if (!is.finite(smallest) || smallest <= tolerance) {
    return(list(identified = FALSE, smallest = smallest, scale = scale, inverse = NULL))
  }
  list(identified = TRUE, smallest = smallest, scale = scale,
       inverse = chol2inv(chol(scaled)) / tcrossprod(scale))
}

#' Newton steps from the end of the quasi-Newton search
#'
#' Each step solves the differenced Hessian and is halved until the log
#' likelihood does not fall. The search has converged when the scaled score,
#' `sqrt(g' I^-1 g / N)` for the gradient `g`, the observed information `I`
#' and `N` observed values (the Newton decrement), is at most `tol`: the
#' score in the metric of its own curvature, which has no units, and with a
#' curvature that grows as `N` is of the size of the score per observed
#' value. Where the information does not identify the parameters
#' (`.fms_information_state()`) no step is taken, and the score is scaled by
#' the information's diagonal alone.
#' @param phi The search coordinates.
#' @param problem From `.fms_problem()`.
#' @param tol The largest scaled score at a maximum.
#' @param max_steps The Newton steps allowed.
#' @param held Which coordinates are at the edge and stay where they are
#'   (`.fms_edge()`): the steps, the score and the information are those of
#'   the others.
#' @return A list with `phi`, `log_likelihood`, `gradient`, `information`
#'   (`NULL` when it does not identify the parameters), `identified`,
#'   `smallest` (the smallest eigenvalue of the scaled information), `score`,
#'   `converged` and `steps`.
#' @noRd
.fms_newton <- function(phi, problem, tol, max_steps = 30L,
                        held = logical(problem$spec$n)) {
  n_values <- problem$frame$n_values
  inside <- function(point) all(point >= problem$lower) && all(point <= problem$upper)
  look <- function(phi) {
    current <- .fms_at(phi, problem)
    information <- -.fms_hessian(phi, problem)
    state <- .fms_held_state(information, held)
    gradient <- replace(current$gradient, held, 0)
    direction <- if (state$identified) drop(state$inverse %*% gradient)
    curvature <- if (is.null(state$scale)) rep(1, length(gradient)) else state$scale^2
    score <- if (state$identified) sqrt(max(sum(gradient * direction), 0) / n_values) else
      sqrt(sum((gradient^2 / curvature)[!held]) / n_values)
    list(phi = phi, log_likelihood = current$log_likelihood, gradient = gradient,
         information = if (state$identified) information, identified = state$identified,
         smallest = state$smallest, direction = direction, score = score)
  }
  here <- look(phi)
  steps <- 0L
  # A fixed-point iteration, each step from the last; bounded by `max_steps`.
  for (step in seq_len(max_steps)) {
    if (!here$identified || !is.finite(here$score) || here$score <= tol) break
    accepted <- NA_real_
    # Halving: the first length whose log likelihood does not fall.
    for (length in 2^-(0:20)) {
      candidate <- here$phi + length * here$direction
      value <- if (!inside(candidate)) NA_real_ else
        tryCatch(.fms_at(candidate, problem, gradient = FALSE)$log_likelihood,
                 fms_no_likelihood = function(condition) NA_real_)
      if (is.finite(value) && value >= here$log_likelihood - 1e-10) {
        accepted <- length
        break
      }
    }
    if (is.na(accepted)) break
    here <- look(here$phi + accepted * here$direction)
    steps <- step
  }
  c(here[c("phi", "log_likelihood", "gradient", "information", "identified", "smallest",
           "score")],
    list(converged = is.finite(here$score) && here$score <= tol, steps = steps))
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
#'
#' A covariate is constant when its range is within rounding of its own
#' size, whatever its units and origin; the covariates of one design are
#' collinear when their centred and scaled columns have less than full rank.
#' @param data The data.
#' @param columns The covariate columns.
#' @param vars The indicators.
#' @param argument The argument that names them.
#' @return `NULL`, invisibly; raises `latents_bad_argument`,
#'   `latents_bad_data` or `latents_bad_covariate`.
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
    max(column) - min(column) <= 8 * .Machine$double.eps * max(abs(column))
  }, logical(1))
  if (any(constant)) {
    stop_with("latents_bad_data", "`%s` names covariates that do not vary: %s.",
              columns[constant])
  }
  values <- as.matrix(data[columns])
  storage.mode(values) <- "double"
  centred <- sweep(values, 2L, colMeans(values))
  scaled <- sweep(centred, 2L, sqrt(colSums(centred^2)), "/")
  if (nrow(scaled) <= ncol(scaled) || qr(scaled, tol = 1e-8)$rank < ncol(scaled)) {
    stop_with("latents_bad_covariate", paste(
      "The covariates of `%s` are collinear (or as many as the rows), so their",
      "effects are not separately identified: remove one of %s."), columns)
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
  invisible(NULL)
}

#' The profiles' moments as a function of the packed vector
#' @param theta The packed vector.
#' @param spec From `.fms_spec()`.
#' @return The means, the slopes on the covariates and the distinct
#'   covariances of every profile, then the membership coefficients.
#' @noRd
.fms_moments <- function(theta, spec) {
  parts <- .fms_unpack(theta, spec)
  lower <- lower.tri(diag(spec$d), diag = TRUE)
  c(unlist(lapply(parts$profiles, function(part) {
    c(part$mu, part$slopes, part$sigma[lower],
      # A profile that is not normal also has its skew and degrees of freedom.
      if (!is.null(spec$distribution)) c(part$skew, if (is.finite(part$df)) log(part$df)))
  }), use.names = FALSE), parts$logit[spec$logit > 0L])
}

#' Refuse a structural factor mixture that no data identify
#'
#' The likelihood depends on the parameters only through each profile's mean,
#' slopes on the covariates and covariance, and the membership coefficients.
#' Where the Jacobian of those moments has less than full column rank there
#' are directions of the parameters that change no moment, hence no
#' likelihood, whatever the data; and its rank at a generic point is its
#' rank almost everywhere (as for categorical indicators,
#' `.fmc_check_identified()`). It is computed at two fixed points with
#' unequal values in every block, from the differenced moments with their
#' columns scaled to unit length, a singular value below `1e-6` of the
#' largest counting as zero.
#'
#' This is the rule of the direct effects: a covariate's effects on a factor
#' and on every indicator that measures it, directly or through the factors
#' the factor is regressed on, move the same slopes. It also refuses a
#' regression among factors that the factor means absorb.
#' @param spec From `.fms_spec()`.
#' @return `NULL`, invisibly; raises `latents_unidentified`.
#' @noRd
.fms_check_identified <- function(spec) {
  if (spec$n == 0L) return(invisible(NULL))
  rank_at <- function(point) {
    theta <- 0.35 * sin(point * seq_len(spec$n)) + 0.1 * cos(seq_len(spec$n))
    jacobian <- .inference_numeric_jacobian(function(value) .fms_moments(value, spec), theta)
    length <- sqrt(colSums(jacobian^2))
    # A coordinate that moves no moment adds nothing to the rank.
    moving <- length > 0
    if (!any(moving)) return(0)
    values <- svd(sweep(jacobian[, moving, drop = FALSE], 2L, length[moving], "/"),
                  nu = 0L, nv = 0L)$d
    sum(values > 1e-6 * max(values))
  }
  rank <- max(vapply(c(1.3, 2.9), rank_at, numeric(1)))
  if (rank >= spec$n) return(invisible(NULL))
  # The commonest cause, named.
  on_covariate <- spec$regressions[!spec$regressions$predictor %in% spec$factor_names, ,
                                   drop = FALSE]
  both <- intersect(on_covariate$predictor, spec$direct$predictor)
  stop(errorCondition(sprintf(paste(
    "This model is not identified by any data: its %d parameters move the",
    "profiles' means, slopes, covariances and membership logits in only %d",
    "directions, so different values give the same likelihood.%s"), spec$n, rank,
    if (length(both) > 0L) sprintf(paste(
      " The effect of `%s` on a factor is not identified beside its direct effects",
      "on the indicators that measure the factor: leave an indicator without a",
      "direct effect."), both[1L]) else
        " Remove a regression, or restrict the factor means or variances."),
    class = "latents_unidentified", call = NULL))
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
                       factor_regressions, direct_effects, controls, call,
                       rotation = "none", distribution = "normal") {
  # A data.table or a tibble selects columns by its own rules; the model reads
  # the columns of a plain data frame.
  data <- as.data.frame(data)
  # A distribution that is not normal (R/factor-mixture-distribution.R) has
  # two controls of its own.
  normal <- identical(distribution, "normal")
  allowed <- c(.fms_controls(), if (!normal) c("df", "skew"))
  refuse <- function(text) {
    stop(errorCondition(text, class = "latents_bad_argument", call = NULL))
  }
  if (length(controls) > 0L &&
      (is.null(names(controls)) || any(!nzchar(names(controls))))) {
    refuse("Every argument in `...` must be named.")
  }
  refused <- setdiff(names(controls), allowed)
  if (length(refused) > 0L) {
    refuse(sprintf(paste(
      "`fmm()` with %s does not take %s. Its controls are %s."),
      if (normal) "`profile_covariates`, `factor_regressions` or `direct_effects`" else
        sprintf("`distribution = \"%s\"`", distribution),
      paste(sprintf("`%s`", refused), collapse = ", "),
      paste(sprintf("`%s`", allowed), collapse = ", ")))
  }
  twice <- unique(names(controls)[duplicated(names(controls))])
  if (length(twice) > 0L) {
    refuse(sprintf("An argument in `...` is given twice: %s.",
                   paste(sprintf("`%s`", twice), collapse = ", ")))
  }
  .latents_require(
    "`profile_covariates` must be a character vector of column names" =
      is.character(profile_covariates) && !anyNA(profile_covariates),
    "`profile_covariates` must name each column once" = !anyDuplicated(profile_covariates),
    "`profile_covariates` cannot name a column `(Intercept)`, the name of the constant" =
      !"(Intercept)" %in% profile_covariates)
  if (n_profiles == 1L && length(profile_covariates) > 0L) {
    refuse("`profile_covariates` need at least two profiles.")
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
  # The values the factor mixture's own search takes them as, so that an
  # abbreviation means here what it means there.
  select_start <- .latents_match_arg(controls$select_start %||% "converged",
                                     c("converged", "likelihood"), "select_start")
  boundary <- .latents_match_arg(controls$boundary %||% "exclude", c("exclude", "allow"),
                                 "boundary")
  design <- if (!normal) .fmd_design(distribution, controls)
  model <- .latents_fmm_structure(data, vars, n_profiles, n_factors, switches)
  factor <- .latents_factor_structure(model$structure)
  if (identical(design$skew, "factor") && identical(factor$factor_variances, "zero")) {
    refuse(paste(
      "With `factor_variances = \"zero\"` the factors do not vary within a profile, so",
      "they have no skew; give `skew = \"indicators\"` for skewed residuals."))
  }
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
                       "latents_collinear_references", "latents_few_observations")
  base <- withCallingHandlers(
    do.call(fmm, c(list(data = data, vars = vars, n_profiles = n_profiles,
                        n_factors = n_factors), switches,
                   controls[setdiff(names(controls), c("tol", "max_iter", "df", "skew"))])),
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
  if (!normal) spec <- .fmd_spec(spec, design)
  .fms_check_identified(spec)
  # The rotation of an exploratory model (R/factor-rotation-models.R), read
  # before the search so that a request the model does not have fails first.
  rotation <- if (.latents_rotation_requested(rotation)) {
    .latents_rotation_check_model(model$structure)
    .rotation_check_regressions(spec)
    .latents_rotation_spec(rotation, vars, length(model$names), controls$seed)
  }
  .latents_rotation_check_reference(rotation, model$structure, spec$k)
  problem <- .fms_problem(spec, frame)
  shares <- colMeans(matrix(base$profile_probabilities, ncol = spec$k))
  n_structural <- as.integer(ceiling(n_starts / 3))
  spread <- apply(y, 2L, stats::sd, na.rm = TRUE)
  # A replicate of a fit (replicate weights, a bootstrap sample, a Monte
  # Carlo draw) has one start, the fit's estimates (R/replicate-weights.R);
  # its profiles keep the numbers of the fit's.
  warm <- .fms_replicate_start(problem, max_iter)
  begun <- if (!is.null(warm)) list(kinds = "estimates") else if (!normal) {
    .fmd_starts(.fms_base_parts(base), shares, problem, n_structural, spread)
  } else .fms_starts(.fms_base_parts(base), shares, problem, n_structural, spread)
  attempts <- if (!is.null(warm)) list(warm) else
    lapply(begun$starts, .fms_search, problem = problem, max_iter = max_iter)
  fit <- .fms_assemble(attempts, begun$kinds, problem, frame, data, base, call, list(
    tol = tol, max_iter = as.integer(max_iter), n_starts = as.integer(n_starts),
    select_start = select_start, boundary = boundary,
    missing = controls$missing %||% "error", switches = switches, n_factors = n_factors,
    distribution = if (!normal) distribution))
  .latents_rotate_model(fit, rotation)
}

#' A structural factor mixture's replicate start: the full-sample estimates
#'
#' The fit's estimates, in the covariates' own units, are carried to the
#' replicate's search coordinates (its own centres and scales of the
#' covariates, its own basis of the membership design), moved inside the
#' replicate's own bounds and searched from.
#' @param problem The replicate's problem (`.fms_problem()`).
#' @param max_iter The bound of the search.
#' @return The search from the estimates (`.fms_search()`), or `NULL`:
#'   outside a replicate's fit, for a model that is not the fit's, and where
#'   the search from the estimates has no finite likelihood; the replicate
#'   then has the starts of the fit.
#' @noRd
.fms_replicate_start <- function(problem, max_iter) {
  fit <- .latents_replicate_warm("latents_fmm_structural")
  if (is.null(fit) || is.null(fit$coefficients)) return(NULL)
  spec <- problem$spec
  attempt <- tryCatch({
    # The bounds themselves follow the data (the smallest variance is a
    # share of each indicator's own), so a replicate on other rows has the
    # fit's bounded coordinates, not its bounds.
    stopifnot(identical(spec$names, fit$spec$names), identical(spec$psi, fit$spec$psi),
              identical(is.finite(spec$lower), is.finite(fit$spec$lower)))
    phi <- .fms_phi(fit$coefficients, problem)
    stopifnot(all(is.finite(phi)))
    .fms_search(pmin(pmax(phi, problem$lower), problem$upper), problem, max_iter)
  }, error = \(condition) NULL)
  if (is.null(attempt) || !is.finite(attempt$log_likelihood)) return(NULL)
  .latents_replicate_taken()
  attempt
}

#' Finish one candidate of the search
#'
#' A candidate inside the parameter space is oriented (`.fms_orient()`) and
#' finished by Newton steps, so that its information is the curvature at the
#' reported estimate; one with a variance on its bound or a membership
#' coefficient heading to infinity is finished in the other coordinates
#' (`.fms_polish_edge()`).
#' @param attempt One search (`.fms_search()`).
#' @param problem From `.fms_problem()`.
#' @param tol The largest scaled score at a maximum.
#' @return `.fms_newton()`'s list, with `edge` (whether the candidate is at
#'   the edge of the parameter space).
#' @noRd
.fms_polish <- function(attempt, problem, tol) {
  if (attempt$boundary || attempt$extreme) return(.fms_polish_edge(attempt, problem, tol))
  oriented <- .fms_phi(.fms_orient(.fms_theta(attempt$phi, problem), problem$spec), problem)
  if (.fms_df_bound(oriented, problem)) {
    return(.fms_polish_edge(list(phi = oriented), problem, tol))
  }
  polished <- .fms_newton(oriented, problem, tol)
  polished$edge <- .fms_at_bound(polished$phi, problem) ||
    .fms_extreme(polished$phi, problem) || .fms_df_bound(polished$phi, problem)
  # Newton's steps can end on a bound the search had not reached.
  if (polished$edge) .fms_polish_edge(polished, problem, tol) else polished
}

#' Finish a candidate at the edge of the parameter space
#'
#' The parameters at the edge are held and the others taken to their maximum
#' by Newton steps. A step that reaches a further bound adds it to those
#' held. The candidate is a maximum of the bounded problem when the score of
#' the free coordinates vanishes and no held variance would raise the log
#' likelihood by moving off its bound.
#' @inheritParams .fms_polish
#' @param rounds The most times the held set grows.
#' @return As `.fms_polish()`.
#' @noRd
.fms_polish_edge <- function(attempt, problem, tol, rounds = 5L) {
  phi <- attempt$phi
  # Each round starts from the last one's point; bounded by `rounds`.
  for (round in seq_len(rounds)) {
    held <- .fms_edge(phi, problem)$held
    polished <- .fms_newton(phi, problem, tol, held = held)
    phi <- polished$phi
    if (!any(.fms_edge(phi, problem)$held & !held)) break
  }
  bounded <- intersect(which(held), c(problem$variance, problem$spec$df))
  # Degrees of freedom on their upper bound move inward by falling.
  inward <- if (length(bounded) == 0L) FALSE else
    any(ifelse(phi[bounded] >= problem$upper[bounded] - 1e-8, -1, 1) *
          .fms_at(phi, problem)$gradient[bounded] > 1e-3)
  polished$converged <- polished$converged && !inward
  polished$edge <- TRUE
  polished
}

#' Choose the reported start and build the fit
#'
#' The candidates are the starts with a likelihood that the `boundary` policy
#' admits (every start with a likelihood when it admits none), in the order
#' of their log likelihoods. Whether one is at a maximum is decided by
#' finishing it (`.fms_polish()`), not by the quasi-Newton search's own stop,
#' which ends at the limit of its line search as often as by its criterion.
#' Under `select_start = "converged"` each distinct candidate is finished in
#' turn until one is at a maximum (of the bounded problem, for one with a
#' parameter at the edge), which is reported; when none of the first `n_polish` is, or under
#' `select_start = "likelihood"`, the finished candidate with the highest
#' log likelihood is reported, converged or not. `n_best_replicated` counts
#' the admitted candidates whose search ended within the tie of the reported
#' one.
#' @param attempts The searches, one per start (`.fms_search()`).
#' @param kinds The starts' kinds.
#' @param problem From `.fms_problem()`.
#' @param raw The model's data in the covariates' own units (`.fms_data()`).
#' @param data The caller's data.
#' @param base The factor mixture without the structural parts.
#' @param call The caller's call.
#' @param settings The controls to record.
#' @param n_polish The most candidates finished.
#' @return A `latents_fmm_structural` fit.
#' @noRd
.fms_assemble <- function(attempts, kinds, problem, raw, data, base, call, settings,
                          n_polish = 5L) {
  spec <- problem$spec
  frame <- problem$frame
  scores <- vapply(attempts, `[[`, numeric(1), "log_likelihood")
  if (!any(is.finite(scores))) {
    stop(errorCondition(sprintf("Every start failed: %s", paste(unique(
      vapply(attempts, function(attempt) attempt$error %||% NA_character_, character(1))),
      collapse = "; ")), class = "latents_all_starts_failed", call = NULL))
  }
  converged <- vapply(attempts, `[[`, logical(1), "converged")
  at_bound <- vapply(attempts, `[[`, logical(1), "boundary") |
    vapply(attempts, `[[`, logical(1), "extreme")
  admitted <- is.finite(scores) & (!identical(settings$boundary, "exclude") | !at_bound)
  pool <- if (any(admitted)) admitted else is.finite(scores)
  first_only <- identical(settings$select_start, "likelihood")
  ranked <- which(pool)[order(-scores[pool], which(pool))]
  tie <- settings$tol * max(1, frame$n_values)
  finished <- list()
  # In the order of the log likelihoods, until one is a maximum; bounded by
  # `n_polish` distinct candidates.
  for (candidate in ranked) {
    seen <- vapply(finished, function(item) item$start, integer(1))
    if (any(abs(scores[candidate] - scores[seen]) <= tie)) next
    polished <- .fms_polish(attempts[[candidate]], problem, settings$tol)
    finished <- c(finished, list(c(polished, list(start = candidate))))
    if (first_only || polished$converged || length(finished) >= n_polish) break
  }
  accepted <- vapply(finished, `[[`, logical(1), "converged")
  values <- vapply(finished, `[[`, numeric(1), "log_likelihood")
  among <- if (any(accepted)) which(accepted) else seq_along(finished)
  polished <- finished[[among[which.max(values[among])]]]
  best <- polished$start
  phi <- polished$phi
  theta <- .fms_theta(phi, problem)
  evaluated <- .fms_at(phi, problem)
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
    kind = kinds,
    error = vapply(attempts, function(attempt) attempt$error %||% NA_character_,
                   character(1)), stringsAsFactors = FALSE)
  extreme <- .fms_extreme(phi, problem)
  boundary <- .fms_at_bound(phi, problem) || extreme || .fms_df_bound(phi, problem)
  identified <- isTRUE(polished$identified)
  # A candidate finished higher without converging is passed over.
  settings$passed <- values[!accepted]
  fit <- structure(list(
    call = call, spec = spec, coefficients = theta, phi = phi,
    log_likelihood = log_likelihood,
    n_parameters = spec$n, n_observations = n, n_informative = n,
    aic = deviance + 2 * spec$n, bic = deviance + spec$n * log(n),
    sabic = deviance + spec$n * log((n + 2) / 24),
    converged = isTRUE(polished$converged), boundary = boundary,
    identified = identified, extreme_logits = extreme,
    score = polished$score, smallest_eigenvalue = polished$smallest,
    information = if (identified) polished$information,
    posteriors = posterior,
    profiles = max.col(posterior, ties.method = "first"),
    profile_probabilities = colMeans(posterior),
    entropy_sum = entropy_sum,
    relative_entropy = if (k > 1L) 1 - entropy_sum / (n * log(k)) else NA_real_,
    starts = start_table, best_start = best,
    n_best_replicated = sum(pool & abs(scores - scores[best]) <= tie, na.rm = TRUE),
    n_profiles = k, vars = spec$vars, factor_names = spec$factor_names,
    profile_covariates = spec$membership, covariates = spec$covariates,
    covariance_structure = base$covariance_structure, frame = raw,
    covariate_moments = .fms_covariate_moments(raw, posterior),
    base_log_likelihood = base$log_likelihood, min_variance = spec$min_variance,
    tol = settings$tol, max_iter = settings$max_iter, n_starts = settings$n_starts,
    select_start = settings$select_start, boundary_policy = settings$boundary,
    missing = settings$missing, switches = settings$switches,
    n_factors = settings$n_factors), class = "latents_fmm_structural")
  # Named only for a fit that is not normal, as in the specification.
  fit$distribution <- settings$distribution
  .fms_warn(fit)
  fit$passed_over <- .latents_passed_over(
    settings$passed, rep(FALSE, length(settings$passed)),
    rep(isTRUE(fit$converged), length(settings$passed)), log_likelihood, tie)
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
  if (!spec$psi %in% c("one", "correlation")) return(theta)
  parts <- .fms_unpack(theta, spec)
  signs <- ifelse(colSums(Reduce(`+`, lapply(parts$profiles, `[[`, "lambda"))) < 0, -1, 1)
  if (all(signs > 0)) return(theta)
  flipped <- lapply(parts$profiles, function(part) {
    part$lambda <- sweep(part$lambda, 2L, signs, "*")
    part$alpha <- part$alpha * signs
    part$gamma <- part$gamma * signs
    part$beta <- part$beta * tcrossprod(signs)
    part$psi <- part$psi * tcrossprod(signs)
    if (!is.null(part$skew_factor)) part$skew_factor <- part$skew_factor * signs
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
#' @return `NULL`, invisibly; raises `latents_extreme_coefficients`,
#'   `latents_boundary`, `latents_unidentified` and `latents_unconverged`
#'   warnings.
#' @noRd
.fms_warn <- function(fit) {
  .fmm_warn_few_observations(fit$n_parameters, fit$n_informative)
  if (isTRUE(fit$boundary)) {
    .latents_bound_warning(
      .fms_bounds(fit), isTRUE(fit$converged) && isTRUE(fit$identified),
      class = if (isTRUE(fit$extreme_logits)) "latents_extreme_coefficients",
      advice = if (isTRUE(fit$extreme_logits)) paste(
        "A membership logit runs to infinity where a covariate separates a profile",
        "or a profile is empty: inspect the covariate's scaling and the profile sizes."))
  }
  if (isFALSE(fit$identified)) {
    warning(warningCondition(sprintf(paste(
      "The observed information does not identify the parameters at the estimate",
      "(the smallest eigenvalue of the scaled information is %.3g): some values",
      "can change together at the same likelihood, or the search stopped at a",
      "saddle. No standard errors are given."), fit$smallest_eigenvalue),
      class = "latents_unidentified", call = NULL))
  }
  if (!isTRUE(fit$converged)) {
    warning(warningCondition(sprintf(paste(
      "The fit did not converge: the scaled score is %.3g, above `tol` (%.3g).",
      "Raise `max_iter` or `n_starts`."), fit$score, fit$tol),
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
#' renumbered estimate is a maximum of the same likelihood, and the
#' information is its curvature there.
#' @param fit A `latents_fmm_structural` fit, or a view.
#' @param order The current number of each new profile: `order[1]` becomes
#'   profile 1.
#' @return The fit, renumbered.
#' @noRd
.fms_relabel <- function(fit, order) {
  spec <- fit$spec
  stopifnot("`order` must be a permutation of the profiles" =
              identical(sort(as.integer(order)), seq_len(spec$k)))
  parts <- .fms_unpack(fit$coefficients, spec)
  reference <- parts$profiles[[order[1L]]]
  shift <- drop(reference$a %*% reference$alpha)
  moved <- lapply(order, function(profile) {
    part <- parts$profiles[[profile]]
    part$nu <- part$nu + drop(part$lambda %*% shift)
    part$alpha <- part$alpha - drop((diag(spec$q) - part$beta) %*% shift)
    part
  })
  logit <- parts$logit[order, , drop = FALSE]
  fit$coefficients <- .fms_pack(moved, sweep(logit, 2L, logit[spec$k, ]), spec, clip = FALSE)
  problem <- .fms_problem(spec, fit$frame)
  fit$phi <- .fms_phi(fit$coefficients, problem)
  if (!is.null(fit$information)) {
    information <- -.fms_hessian(fit$phi, problem)
    held <- .fms_fit_edge(fit)$held
    fit$information <- if (.fms_held_state(information, held)$identified) information
  }
  if (!is.null(fit$posteriors)) {
    fit$posteriors <- fit$posteriors[, order, drop = FALSE]
    fit$profile_probabilities <- fit$profile_probabilities[order]
  }
  if (!is.null(fit$profiles)) fit$profiles <- match(fit$profiles, order)
  fit$covariate_moments$profiles <- fit$covariate_moments$profiles[order]
  fit
}

#' Covariates and structural regressions in a factor mixture model
#'
#' @description
#' [fmm()] incorporates covariates in three roles: `profile_covariates` predict
#' profile membership; `factor_regressions` regress factors on observed
#' covariates (a MIMIC specification; Jöreskog & Goldberger, 1975) or on other
#' factors (within-profile structural regressions; Jedidi et al., 1997; Arminger
#' et al., 1999); and `direct_effects` specify direct covariate paths to
#' indicators alongside factor-mediated paths. Measurement parameters, governed
#' by `loadings`, `intercepts`, `variance_model`, and `factor_variances`, retain
#' their unconditional definitions. Regressing a factor reparameterizes its
#' factor means as structural intercepts.
#'
#' @return
#' Fitted covariate models support the same verbs and result tables documented
#' under the return value of [fmm()].
#'
#' @section Regressions among factors:
#' Regressing one factor on another introduces a structural residual
#' uncorrelated with other factors. Its residual variance is freely estimated in
#' the parameterization of Clark et al., and fixed to 1 under the default
#' `intercepts` and `factor_variances` settings where loadings carry the factor
#' scale. Exogenous factors covary freely (matching Mplus) unless
#' `factor_variances = "uncorrelated"`. Mplus defaults to profile-equal
#' intercepts when covariates are present; its User's Guide Example 7.20
#' corresponds to `n_factors = list(f1 = ..., f2 = ...)` with
#' `factor_regressions = list("f2 ~ f1" = "varying")`.
#'
#' @section What the data must identify:
#' Factor-on-factor regressions require named indicator-to-factor mappings
#' (`n_factors` supplied as a list) and must be acyclic. Structurally
#' unidentified specifications, such as regressing a factor on a covariate while
#' simultaneously allowing direct effects from that covariate to all of the
#' factor's indicators, are rejected. Covariates must have no missing values and
#' must not be collinear. Because intercepts and factor means are evaluated at
#' covariate zero, combining `intercepts = "equal"` with profile-varying direct
#' effects enforces intercept equality only at zero, making the model sensitive
#' to covariate scaling; center covariates to impose equality at the sample
#' mean. Missing indicator values are accommodated via `missing = "fiml"`;
#' `weights` are not supported.
#'
#' @section Estimation:
#' Estimation begins by fitting the unconditional model across `n_starts` starts
#' (default 30). The full covariate model is then initialized from
#' `ceiling(n_starts / 3)` starts, optimized via quasi-Newton iterations
#' (`max_iter`, default 2000), and polished on the best solution using Newton
#' steps (`tol`, default `1e-8`). Variances reaching `min_variance` and
#' membership logits diverging toward infinity are fixed at their bounds (see
#' [fmm-boundary]). A singular or non-identifying information matrix triggers a
#' warning and suppresses standard errors. Standard errors come from the
#' observed information matrix or, under `vcov_type = "robust"`, the row-level
#' sandwich estimator. For covariate models, this sandwich estimator matches
#' Mplus's MLR exactly, whereas other model types scale it by `n / (n - 1)`.
#'
#' @references
#' Arminger, G., Stein, P., & Wittenberg, J. (1999). Mixtures of conditional
#' mean- and covariance-structure models. *Psychometrika, 64*, 475-494.
#'
#' Jedidi, K., Jagpal, H. S., & DeSarbo, W. S. (1997). Finite-mixture structural
#' equation models for response-based segmentation and unobserved heterogeneity.
#' *Marketing Science, 16*, 39-59.
#'
#' Jöreskog, K. G., & Goldberger, A. S. (1975). Estimation of a model with
#' multiple indicators and multiple causes of a single latent variable. *Journal
#' of the American Statistical Association, 70*, 631-639.
#' @seealso [fmm()] for general model specification and arguments;
#'   [fmm-boundary] for boundary constraints on parameter estimates.
#' @examples
#' \donttest{
#' # Membership predicted by a covariate, and the factor regressed on another
#' # covariate (simulated data). Six starts keep the example short.
#' set.seed(2)
#' rows <- 500
#' age <- rnorm(rows)
#' support <- rnorm(rows)
#' high <- rbinom(rows, 1, plogis(0.8 * age))
#' ability <- 2 * high + 0.5 * support + rnorm(rows)
#' scales <- data.frame(
#'   s1 = ability + rnorm(rows, sd = 0.7), s2 = 0.8 * ability + rnorm(rows, sd = 0.7),
#'   s3 = 0.7 * ability + rnorm(rows, sd = 0.7), s4 = 0.9 * ability + rnorm(rows, sd = 0.7),
#'   age = age, support = support)
#' mimic <- fmm(scales, c("s1", "s2", "s3", "s4"), n_profiles = 2,
#'              intercepts = "equal", profile_covariates = "age",
#'              factor_regressions = "factor_1 ~ support", n_starts = 6, seed = 1)
#' get_results(mimic, "factor_regressions")
#' }
#' @name fmm-covariates
#' @aliases fmm_covariates
NULL
