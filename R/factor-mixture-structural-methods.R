# Tables and methods of a structural factor mixture (R/factor-mixture-structural.R),
# and the factor scores and standardized estimates of every Gaussian factor
# mixture.

#' Names of the tables a structural factor mixture offers
#' @param fit A `latents_fmm_structural` fit, or `NULL`.
#' @return A character vector; the first is the primary table.
#' @noRd
.fms_tables <- function(fit = NULL) {
  # A fit of fmm(distribution = ) has its skews and degrees of freedom. Its
  # factors are not normal given the indicators, and their variances are not
  # the scale parameters, so it has no factor scores and no standardized
  # estimates.
  if (!is.null(fit[["distribution"]])) {
    return(c("coefficients", "loadings", "intercepts", "unique_variances", "factor_means",
             "factor_covariances",
             if (!identical(fit$spec$skew_on, "none")) "skews",
             if (is.finite(fit$spec$df_value) || any(fit$spec$df > 0L)) "degrees_of_freedom",
             "profile_probabilities", "assignments", "posteriors", "entropy",
             "information_criteria", "fit", "starts", if (!is.null(fit[["data"]])) "data"))
  }
  c("coefficients", "loadings", "intercepts", "unique_variances", "factor_means",
    "factor_covariances", "factor_regressions", "direct_effects", "standardized",
    "r_squared", "profile_probabilities", "assignments", "posteriors", "factor_scores",
    "class_factor_scores", "entropy", "information_criteria", "fit", "starts",
    # A rotated exploratory fit (fmm(rotation = )) has the correlations of its
    # rotated factors and the record of the rotation.
    if (!is.null(fit[["rotation"]])) c("factor_correlations", "rotation"),
    if (!is.null(fit[["data"]])) "data")
}

#' Every reported value of a structural factor mixture, and where it sits
#'
#' One row per profile and cell of each block, fixed values included, then
#' the membership coefficients.
#' @param spec From `.fms_spec()`.
#' @return A data frame: `table`, `profile`, `first`, `second` (the cell's
#'   labels), `free` and `shared`.
#' @noRd
.fms_layout <- function(spec) {
  d <- spec$d
  q <- spec$q
  vars <- spec$vars
  factors <- spec$factor_names
  factor <- spec$factor
  pairs <- which(lower.tri(diag(q), diag = TRUE), arr.ind = TRUE)
  # The labelled cells of a block of effects, and whether each is one
  # coordinate for every profile.
  cells <- function(name, rows, columns) {
    at <- which(spec[[name]][[1L]] > 0L, arr.ind = TRUE)
    list(first = rows[at[, 1L]], second = columns[at[, 2L]],
         shared = spec$k > 1L & spec[[name]][[1L]][at] == spec[[name]][[spec$k]][at])
  }
  block <- function(table, profile, first, second, free, shared) {
    data.frame(table = rep(table, length(first)), profile = rep(profile, length(first)),
               first = first, second = rep_len(second, length(first)),
               free = rep_len(free, length(first)),
               shared = rep_len(shared, length(first)), stringsAsFactors = FALSE)
  }
  per_profile <- lapply(seq_len(spec$k), function(profile) {
    gamma <- cells("gamma", factors, spec$covariates)
    beta <- cells("beta", factors, factors)
    kappa <- cells("kappa", vars, spec$covariates)
    among <- pairs[, 1L] %in% spec$exogenous & pairs[, 2L] %in% spec$exogenous
    psi_free <- switch(spec$psi, free = among | pairs[, 1L] == pairs[, 2L],
                       correlation = among & pairs[, 1L] != pairs[, 2L], FALSE)
    rbind(
      block("intercepts", profile, vars, NA_character_, TRUE, factor$intercepts_shared),
      block("loadings", profile, rep(vars, times = q), rep(factors, each = d),
            as.vector(spec$lambda[[profile]] > 0L), factor$loadings_shared),
      block("unique_variances", profile, vars, NA_character_, TRUE,
            factor$uniqueness_shared),
      block("factor_means", profile, factors, NA_character_, spec$alpha[profile, ] > 0L,
            FALSE),
      block("factor_covariances", profile, factors[pairs[, 2L]], factors[pairs[, 1L]],
            psi_free, identical(factor$factor_variances, "equal") ||
              isTRUE(factor$correlated)),
      block("factor_regressions", profile, c(gamma$first, beta$first),
            c(gamma$second, beta$second), TRUE, c(gamma$shared, beta$shared)),
      block("direct_effects", profile, kappa$first, kappa$second, TRUE, kappa$shared),
      # The skews and degrees of freedom of fmm(distribution = ).
      if (identical(spec$skew_on, "factor")) {
        block("skews", profile, factors, NA_character_, TRUE, FALSE)
      },
      if (identical(spec$skew_on, "indicators")) {
        block("skews", profile, vars, NA_character_, TRUE, FALSE)
      },
      if (!is.null(spec$distribution) && (spec$df[[profile]] > 0L || is.finite(spec$df_value))) {
        block("degrees_of_freedom", profile, "df", NA_character_, spec$df[[profile]] > 0L,
              spec$k > 1L && length(unique(spec$df)) == 1L && spec$df[[1L]] > 0L)
      })
  })
  terms <- c("(Intercept)", spec$membership)
  logits <- do.call(rbind, lapply(seq_len(spec$k - 1L), function(profile) {
    block("membership", profile, rep(paste0("profile_", profile), length(terms)), terms,
          TRUE, FALSE)
  }))
  result <- rbind(do.call(rbind, per_profile), logits)
  row.names(result) <- NULL
  result
}

#' The reported values, in the order of `.fms_layout()`
#' @param theta The packed vector.
#' @param spec From `.fms_spec()`.
#' @return A numeric vector.
#' @noRd
.fms_values <- function(theta, spec) {
  parts <- .fms_unpack(theta, spec)
  q <- spec$q
  pairs <- which(lower.tri(diag(q), diag = TRUE), arr.ind = TRUE)
  per_profile <- lapply(seq_len(spec$k), function(profile) {
    part <- parts$profiles[[profile]]
    c(part$nu, as.vector(part$lambda), part$theta, part$alpha, part$psi[pairs],
      part$gamma[spec$gamma[[profile]] > 0L], part$beta[spec$beta[[profile]] > 0L],
      part$kappa[spec$kappa[[profile]] > 0L],
      if (identical(spec$skew_on, "factor")) part$skew_factor,
      if (identical(spec$skew_on, "indicators")) part$skew_indicator,
      if (!is.null(spec$distribution) && is.finite(part$df)) part$df)
  })
  c(unlist(per_profile, use.names = FALSE),
    as.vector(t(parts$logit[seq_len(spec$k - 1L), , drop = FALSE])))
}

#' The standardized estimates and the explained variances
#'
#' Mplus's three standardizations (Muthen & Muthen, 2017, ch. 18), profile by
#' profile. `std` scales by the factors' standard deviations, `stdy` by those
#' of the factors and the indicators, `stdyx` also by the covariates'. A
#' loading is `lambda sd(eta) / sd(y)`, a regression of a factor on a
#' covariate `gamma sd(x) / sd(eta)` (`stdyx`) or `gamma / sd(eta)`, a
#' variance its share of the variable's total variance, a covariance of
#' factors their correlation. The variances are the model's: `Var(eta) = A
#' (Gamma S Gamma' + Psi) A'` and `Var(y) = C S C' + G Psi G' + Theta`, with
#' `S` the covariance of the covariates in the profile.
#'
#' The standard errors are the delta method's in the model's parameters and,
#' as Mplus computes them, in `S`: the posterior-weighted covariance of the
#' covariates in a profile is taken as a sample covariance of all `n` rows,
#' independent of the parameters, with the normal-theory sampling covariance
#' `Cov(s_ij, s_kl) = (s_ik s_jl + s_il s_jk) / n` (`.fms_moment_covariance()`).
#' @param theta The packed vector.
#' @param spec From `.fms_spec()`.
#' @param moments One covariance matrix of the covariates per profile.
#' @return A list of `std`, `stdy`, `stdyx` (each in the order of the
#'   measurement and structural rows of `.fms_layout()`) and `r_squared` (the
#'   indicators, then the factors, profile by profile).
#' @noRd
.fms_standardize <- function(theta, spec, moments) {
  parts <- .fms_unpack(theta, spec)
  q <- spec$q
  d <- spec$d
  pairs <- which(lower.tri(diag(q), diag = TRUE), arr.ind = TRUE)
  per_profile <- lapply(seq_len(spec$k), function(profile) {
    part <- parts$profiles[[profile]]
    s <- moments[[profile]]
    factor_variance <- diag(part$a %*% (part$gamma %*% s %*% t(part$gamma) + part$psi) %*%
                              t(part$a))
    variance <- diag(part$slopes %*% s %*% t(part$slopes)) + diag(part$sigma)
    # A factor without variance has no standardized scale.
    sd_factor <- ifelse(factor_variance > 0, sqrt(factor_variance), NA_real_)
    sd_y <- sqrt(variance)
    sd_x <- sqrt(diag(s))
    gamma_at <- which(spec$gamma[[profile]] > 0L, arr.ind = TRUE)
    beta_at <- which(spec$beta[[profile]] > 0L, arr.ind = TRUE)
    kappa_at <- which(spec$kappa[[profile]] > 0L, arr.ind = TRUE)
    gamma <- part$gamma[gamma_at]
    beta <- part$beta[beta_at]
    kappa <- part$kappa[kappa_at]
    loading_scale <- rep(sd_factor, each = d)
    correlation <- part$psi[pairs] / (sd_factor[pairs[, 1L]] * sd_factor[pairs[, 2L]])
    means <- part$alpha / sd_factor
    among <- beta * sd_factor[beta_at[, 2L]] / sd_factor[beta_at[, 1L]]
    std <- c(part$nu, as.vector(part$lambda) * loading_scale, part$theta, means,
             correlation, gamma / sd_factor[gamma_at[, 1L]], among, kappa)
    stdy <- c(part$nu / sd_y, as.vector(part$lambda) * loading_scale / rep(sd_y, times = q),
              part$theta / variance, means, correlation, gamma / sd_factor[gamma_at[, 1L]],
              among, kappa / sd_y[kappa_at[, 1L]])
    stdyx <- c(part$nu / sd_y, as.vector(part$lambda) * loading_scale / rep(sd_y, times = q),
               part$theta / variance, means, correlation,
               gamma * sd_x[gamma_at[, 2L]] / sd_factor[gamma_at[, 1L]], among,
               kappa * sd_x[kappa_at[, 2L]] / sd_y[kappa_at[, 1L]])
    list(std = std, stdy = stdy, stdyx = stdyx,
         r_squared = c(1 - part$theta / variance, 1 - diag(part$psi) / factor_variance))
  })
  collect <- function(name) unlist(lapply(per_profile, `[[`, name), use.names = FALSE)
  list(std = collect("std"), stdy = collect("stdy"), stdyx = collect("stdyx"),
       r_squared = collect("r_squared"))
}

#' The sampling covariance of a covariance matrix's distinct entries
#'
#' Normal theory: `Cov(s_ij, s_kl) = (s_ik s_jl + s_il s_jk) / n`.
#' @param moment A covariance matrix.
#' @param n The number of rows.
#' @return The covariance of its lower triangle, column by column.
#' @noRd
.fms_moment_covariance <- function(moment, n) {
  at <- which(lower.tri(moment, diag = TRUE), arr.ind = TRUE)
  first <- rep(seq_len(nrow(at)), times = nrow(at))
  second <- rep(seq_len(nrow(at)), each = nrow(at))
  matrix((moment[cbind(at[first, 1L], at[second, 1L])] *
            moment[cbind(at[first, 2L], at[second, 2L])] +
            moment[cbind(at[first, 1L], at[second, 2L])] *
            moment[cbind(at[first, 2L], at[second, 1L])]) / n, nrow(at), nrow(at))
}

#' The robust covariance of the parameters and the covariates' covariances
#'
#' The posterior-weighted covariance `S_k` of the covariates in profile `k`
#' solves `sum_i p_ik(theta) (vech((x_i - m_k)(x_i - m_k)') - vech(S_k)) = 0`,
#' estimating equations beside the scores of the rows. Stacked with them they
#' give one sandwich (Huber, 1967; White, 1982): a row's influence on the
#' parameters is `I^-1 s_i`, and on `S_k` it is
#' `(p_ik r_ik + C_k I^-1 s_i) / n_k`, with `r_ik` the row's deviation of the
#' moment, `n_k = sum_i p_ik` and `C_k = sum_i r_ik d p_ik / d theta'` the
#' dependence of the posterior weights on the parameters. The covariance is
#' the sum over the rows of the outer products of their influences: the
#' covariates' fourth moments as they are in the data, and the covariance of
#' the moments with the parameters. Normal theory
#' (`.fms_moment_covariance()`) gives a covariate that is not normal the
#' fourth moment of a normal one: the variance of a binary covariate of
#' prevalence 0.1 has sampling variance 0.0576 / n, and 0.0162 / n by normal
#' theory.
#' @param fit A `latents_fmm_structural` fit.
#' @return The covariance of the packed vector followed by the lower
#'   triangles of the profiles' covariate covariances.
#' @references Huber, P. J. (1967). The behavior of maximum likelihood
#'   estimates under nonstandard conditions. Proceedings of the Fifth Berkeley
#'   Symposium on Mathematical Statistics and Probability, 1, 221-233.
#'
#'   White, H. (1982). Maximum likelihood estimation of misspecified models.
#'   Econometrica, 50, 1-25.
#' @noRd
.fms_joint_sandwich <- function(fit) {
  spec <- fit$spec
  problem <- .fms_problem(spec, fit$frame)
  bread <- .fms_held_state(fit$information, .fms_fit_edge(fit)$held)$inverse
  found <- .fms_at(fit$phi, problem, gradient = FALSE, scores = TRUE)
  x <- fit$frame$x
  lower <- which(lower.tri(diag(spec$px), diag = TRUE), arr.ind = TRUE)
  deviations <- lapply(seq_len(spec$k), function(profile) {
    weight <- found$posterior[, profile] / sum(found$posterior[, profile])
    centred <- sweep(x, 2L, colSums(x * weight))
    products <- centred[, lower[, 1L], drop = FALSE] * centred[, lower[, 2L], drop = FALSE]
    sweep(products, 2L, colSums(products * weight))
  })
  equations <- function(phi) {
    posterior <- .fms_at(phi, problem, gradient = FALSE)$posterior
    unlist(lapply(seq_len(spec$k), function(profile) {
      colSums(deviations[[profile]] * posterior[, profile])
    }), use.names = FALSE)
  }
  dependence <- .inference_numeric_jacobian(equations, fit$phi, scale = sqrt(diag(bread)))
  on_phi <- found$scores %*% bread
  per_profile <- nrow(lower)
  on_moments <- do.call(cbind, lapply(seq_len(spec$k), function(profile) {
    rows <- (profile - 1L) * per_profile + seq_len(per_profile)
    (deviations[[profile]] * found$posterior[, profile] +
       on_phi %*% t(dependence[rows, , drop = FALSE])) / sum(found$posterior[, profile])
  }))
  to_theta <- .inference_numeric_jacobian(function(phi) .fms_theta(phi, problem), fit$phi,
                                          scale = sqrt(diag(bread)))
  influence <- cbind(on_phi %*% t(to_theta), on_moments)
  # Under a sampling design the rows' influences are summed as its meat sums
  # their scores (R/survey-design.R).
  if (.latents_has_design(fit)) {
    return(.latents_design_sandwich(.latents_fit_design(fit), diag(ncol(influence)),
                                    influence))
  }
  crossprod(influence)
}

#' Standardized values as a function of the parameters and covariate moments
#'
#' @param fit A `latents_fmm_structural` fit or a view.
#' @param covariance The covariance of the packed parameters, or `NULL`.
#' @param joint `NULL`, or the covariance of the parameters and the
#'   covariates' covariances together (`.fms_joint_sandwich()`); without it
#'   the two are taken as independent and the covariances' as normal theory's.
#' @return A list with `fit` (its coefficients followed by the lower
#'   triangles of the profiles' covariate covariances), `covariance` (of that
#'   vector) and `standardize`, a function of that vector returning
#'   `.fms_standardize()`'s list.
#' @noRd
.fms_standardizer <- function(fit, covariance, joint = NULL) {
  spec <- fit$spec
  moments <- fit$covariate_moments$profiles
  px <- spec$px
  lower <- which(lower.tri(diag(px), diag = TRUE))
  per_profile <- length(lower)
  n_theta <- length(fit$coefficients)
  extended <- c(fit$coefficients,
                unlist(lapply(moments, function(moment) moment[lower]), use.names = FALSE))
  standardize <- function(point) {
    rebuilt <- lapply(seq_len(spec$k), function(profile) {
      moment <- matrix(0, px, px)
      moment[lower] <- point[n_theta + (profile - 1L) * per_profile + seq_len(per_profile)]
      moment + t(moment) - diag(diag(moment), px)
    })
    .fms_standardize(point[seq_len(n_theta)], spec, rebuilt)
  }
  joint <- joint %||% if (!is.null(covariance)) {
    blocks <- c(list(covariance), lapply(moments, .fms_moment_covariance, n = fit$frame$n))
    sizes <- vapply(blocks, nrow, integer(1))
    ends <- cumsum(sizes)
    Reduce(function(total, block) {
      at <- ends[block] - sizes[block] + seq_len(sizes[block])
      total[at, at] <- blocks[[block]]
      total
    }, seq_along(blocks), matrix(0, sum(sizes), sum(sizes)))
  }
  list(fit = list(coefficients = extended), covariance = joint, standardize = standardize)
}

#' Factor scores by profile
#'
#' The regression method (Thomson, 1951) within each profile: the mean of the
#' factors given a row's observed indicators and covariates,
#' `E(eta | x, k) + Cov(eta, y | k) Sigma_k^-1 (y - E(y | x, k))`, with
#' `Cov(eta, y | k) = A Psi G'`, and the conditional covariance `A Psi A' -
#' Cov(eta, y) Sigma^-1 Cov(y, eta)` (a row's missing indicators left out).
#' @param theta The packed vector.
#' @param spec,frame The specification and the model's data.
#' @param transforms `NULL`, or one q by q matrix per profile: the factors
#'   scored are `transform %*% eta`, the rotated factors of
#'   `fmm(rotation = )` (R/factor-rotation.R).
#' @return A list with `scores` and `variances` (rows by factors by profiles)
#'   and `posterior`.
#' @noRd
.fms_factor_scores <- function(theta, spec, frame, transforms = NULL) {
  parts <- .fms_unpack(theta, spec)
  q <- spec$q
  n <- frame$n
  posterior <- .fms_evaluate(theta, spec, frame, gradient = FALSE)$posterior
  rows <- unlist(lapply(frame$patterns, `[[`, "rows"))
  per_profile <- lapply(seq_along(parts$profiles), function(profile) {
    part <- parts$profiles[[profile]]
    # The factors' own combinations, or the rotated ones.
    part$a <- (transforms[[profile]] %||% diag(q)) %*% part$a
    total <- part$a %*% part$psi %*% t(part$a)
    cross <- part$a %*% part$psi %*% t(part$g)
    pieces <- lapply(frame$patterns, function(pattern) {
      observed <- pattern$observed
      covariates <- frame$x[pattern$rows, , drop = FALSE]
      weights <- cross[, observed, drop = FALSE] %*%
        chol2inv(chol(part$sigma[observed, observed, drop = FALSE]))
      expected <- matrix(part$mu[observed], length(pattern$rows), length(observed),
                         byrow = TRUE) +
        covariates %*% t(part$slopes[observed, , drop = FALSE])
      prior <- matrix(drop(part$a %*% part$alpha), length(pattern$rows), q, byrow = TRUE) +
        covariates %*% t(part$a %*% part$gamma)
      conditional <- total - weights %*% t(cross[, observed, drop = FALSE])
      list(scores = prior + (frame$y[pattern$rows, observed, drop = FALSE] - expected) %*%
             t(weights),
           variances = matrix(pmax(diag(conditional), 0), length(pattern$rows), q,
                              byrow = TRUE))
    })
    ordered <- function(name) {
      block <- matrix(0, n, q)
      block[rows, ] <- do.call(rbind, lapply(pieces, `[[`, name))
      block
    }
    list(scores = ordered("scores"), variances = ordered("variances"))
  })
  list(scores = array(unlist(lapply(per_profile, `[[`, "scores"), use.names = FALSE),
                      c(n, q, spec$k)),
       variances = array(unlist(lapply(per_profile, `[[`, "variances"), use.names = FALSE),
                         c(n, q, spec$k)),
       posterior = posterior)
}

#' The two factor-score tables
#'
#' One row per row of the data the model was fitted to, in its order: a row
#' without an observed indicator, which a fit with `missing = "fiml"` keeps
#' and does not classify, has no score. The most likely profile is the fit's
#' own assignment, so that the scores and the assignment table name the same
#' profile for a row whose posterior probabilities tie. The standard
#' deviation of the posterior-weighted score is that of the mixture of the
#' profiles' conditional distributions, `sum_k p_k (v_k + (s_k - s)^2)`: a sum
#' of squared deviations, which a score far from zero does not cancel.
#' @param fit A `latents_fmm_structural` fit, or a view of a factor mixture
#'   (`.fms_view()`).
#' @param combined Whether to return the posterior-weighted scores (one row
#'   per row of the data and factor) or the scores in each profile.
#' @return A data frame.
#' @noRd
.fms_score_table <- function(fit, combined) {
  spec <- fit$spec
  # The rotated factors of a view (a `multilpa` fit) or of a rotated fit.
  transforms <- fit$score_transforms %||% if (!is.null(fit$rotation)) {
    lapply(.rotation_model_summary(fit), `[[`, "transform")
  }
  found <- .fms_factor_scores(fit$coefficients, spec, fit$frame, transforms)
  q <- spec$q
  k <- spec$k
  scored <- fit$frame$row %||% seq_len(fit$frame$n)
  n <- fit$n_rows %||% fit$frame$n
  # Rows of the data by columns, `NA` in the rows that were not scored.
  spread_rows <- function(block) {
    full <- matrix(NA_real_, n, NCOL(block))
    full[scored, ] <- block
    full
  }
  posterior <- spread_rows(found$posterior)
  scores <- spread_rows(matrix(found$scores, length(scored), q * k))
  variances <- spread_rows(matrix(found$variances, length(scored), q * k))
  rows <- seq_len(n)
  if (!combined) {
    return(data.frame(
      row = rep(rows, times = q * k),
      profile = rep(seq_len(k), each = n * q),
      factor = rep(rep(spec$factor_names, each = n), times = k),
      posterior = as.vector(posterior[, rep(seq_len(k), each = q)]),
      score = as.vector(scores),
      standard_error = sqrt(as.vector(variances)), stringsAsFactors = FALSE))
  }
  weight <- posterior[, rep(seq_len(k), each = q), drop = FALSE]
  fold <- function(block) {
    vapply(seq_len(q), function(factor) {
      rowSums(block[, factor + q * (seq_len(k) - 1L), drop = FALSE])
    }, numeric(n))
  }
  mean_score <- matrix(fold(weight * scores), n, q)
  deviation <- scores - mean_score[, rep(seq_len(q), times = k), drop = FALSE]
  spread <- sqrt(fold(weight * (variances + deviation^2)))
  modal <- rep(NA_integer_, n)
  modal[scored] <- fit$profiles %||% max.col(found$posterior, ties.method = "first")
  assigned <- vapply(seq_len(q), function(factor) {
    scores[cbind(rows, factor + q * (modal - 1L))]
  }, numeric(n))
  data.frame(row = rep(rows, times = q), factor = rep(spec$factor_names, each = n),
             score = as.vector(mean_score), standard_deviation = as.vector(spread),
             profile = rep(modal, times = q), profile_score = as.vector(assigned),
             stringsAsFactors = FALSE)
}

#' Covariance of the packed parameters of a structural factor mixture
#'
#' The information is that of the search coordinates (`.fms_problem()`), in
#' which it is inverted after scaling to a unit diagonal; the covariance is
#' carried to the packed vector by the Jacobian of the map between the two. The row
#' scores of the sandwich are computed here, when a robust covariance is
#' asked for. The sandwich of a structural fit is Mplus's MLR; that of a
#' view of a factor mixture (`.fms_view()`) carries the factor `n / (n - 1)`
#' of that fit's own inference (`.inference_sandwich()`).
#' @param fit A `latents_fmm_structural` fit, or a view.
#' @param type `"observed"` (the inverse observed information) or `"robust"`
#'   (the sandwich with the rows as units).
#' @param held What the rows and columns of the parameters at the edge hold:
#'   `NA`, or 0 for the covariance conditional on them that the delta method
#'   takes.
#' @return A named covariance matrix; raises `latents_boundary_fit` or
#'   `latents_no_converge`.
#' @noRd
.fms_vcov <- function(fit, type = c("observed", "robust"), held = NA_real_) {
  type <- match.arg(type)
  if (!isTRUE(fit$converged) && !is.null(fit$information)) {
    stop(errorCondition(paste(
      "This fit did not converge: its estimates are not at a maximum, so the",
      "information there is not the covariance of an estimator. Refit with more",
      "iterations or starts."), class = "latents_no_converge", call = NULL))
  }
  at_edge <- .fms_fit_edge(fit)$held
  state <- if (!is.null(fit$information)) .fms_held_state(fit$information, at_edge)
  if (!isTRUE(state$identified)) {
    stop(errorCondition(paste(
      "The observed information of this fit does not identify its parameters, so",
      "it has no Wald covariance."),
      class = "latents_boundary_fit", call = NULL))
  }
  problem <- .fms_problem(fit$spec, fit$frame)
  inner <- if (identical(type, "observed")) state$inverse else {
    scores <- .fms_at(fit$phi, problem, gradient = FALSE, scores = TRUE)$scores
    scores[, at_edge] <- 0
    .inference_require_rank(scores[, !at_edge, drop = FALSE], paste(
      "%d rows give scores of rank %d for %d parameters; the robust covariance",
      "needs at least as many rows as parameters. Use the observed information."),
      formatted = TRUE)
    if (.latents_has_design(fit)) {
      # Strata, the finite population correction and a subpopulation
      # (R/survey-design.R), the rows the units.
      .latents_design_sandwich(.latents_fit_design(fit), state$inverse, scores)
    } else if (isTRUE(fit$finite_sample)) {
      .inference_sandwich(state$inverse, crossprod(scores), nrow(scores))
    } else state$inverse %*% crossprod(scores) %*% state$inverse
  }
  # The packed vector is a smooth function of the search coordinates (linear
  # but for the intercepts that a centred covariate moves): the delta method,
  # which is exact for a reparameterization at a maximum.
  jacobian <- .inference_numeric_jacobian(function(phi) .fms_theta(phi, problem), fit$phi,
                                          scale = sqrt(diag(inner)))
  covariance <- jacobian %*% inner %*% t(jacobian)
  covariance <- (covariance + t(covariance)) / 2
  covariance[at_edge, ] <- held
  covariance[, at_edge] <- held
  dimnames(covariance) <- list(names(fit$coefficients), names(fit$coefficients))
  covariance
}

#' The covariance of the packed parameters, or `NULL` with the reason
#' @param fit A `latents_fmm_structural` fit or a view.
#' @param vcov_type `"observed"` or `"robust"`.
#' @return A covariance matrix, or `NULL` when the fit has none.
#' @noRd
.fms_covariance <- function(fit, vcov_type) {
  if (!is.null(fit$no_inference)) {
    .multilpa_notice(sprintf("No standard errors in this table: %s", fit$no_inference),
                     class = "latents_no_standard_errors")
    return(NULL)
  }
  available <- !is.null(fit$information) && isTRUE(fit$converged) &&
    !isFALSE(fit$identified)
  if (available) .fms_vcov(fit, vcov_type, held = 0)
}

#' Wald columns of estimates with delta-method errors
#' @param transform A function of the packed vector.
#' @param fit A `latents_fmm_structural` fit or a view.
#' @param covariance From `.fms_covariance()`, or `NULL`.
#' @param level Confidence level.
#' @param free Which values are estimated; the others have no error.
#' @param at_edge Which values are held at the edge of their range; they have
#'   no error either.
#' @return A data frame: `estimate`, `standard_error`, `statistic`,
#'   `p_value`, `conf_low`, `conf_high`.
#' @noRd
.fms_wald <- function(transform, fit, covariance, level, free = TRUE, at_edge = FALSE) {
  theta <- fit$coefficients
  estimate <- transform(theta)
  error <- if (is.null(covariance)) rep(NA_real_, length(estimate)) else {
    .inference_delta_se(
      .inference_numeric_jacobian(transform, theta, scale = sqrt(diag(covariance))),
      covariance)
  }
  error[!rep_len(free, length(estimate)) | rep_len(at_edge, length(estimate))] <- NA_real_
  # A value the model fixes (a standardized variance of one) moves with no
  # coordinate: it is not an estimate and has no error.
  error[!is.na(error) & error < 1e-12] <- NA_real_
  table <- .inference_wald(unname(estimate), unname(error), level)
  data.frame(estimate = table$estimate, standard_error = table$std_error,
             statistic = table$statistic, p_value = table$p_value,
             conf_low = table$conf_low, conf_high = table$conf_high)
}

#' The standardized and R-squared tables
#' @param fit A `latents_fmm_structural` fit or a view.
#' @param level,vcov_type The interval's level and the covariance.
#' @param r_squared Whether to return the explained variances.
#' @param moments How the sampling covariance of the covariates' covariances
#'   enters the errors: `"normal"` (normal theory, independent of the
#'   parameters, as Mplus computes them under ML and MLR) or `"empirical"`
#'   (the stacked sandwich of `.fms_joint_sandwich()`, for a robust
#'   covariance).
#' @return A data frame.
#' @noRd
.fms_standardized_table <- function(fit, level, vcov_type, r_squared = FALSE,
                                    moments = c("normal", "empirical")) {
  moments <- match.arg(moments)
  spec <- fit$spec
  layout <- .fms_layout(spec)
  at_edge <- .fms_held_rows(fit, layout)[layout$table != "membership"]
  layout <- layout[layout$table != "membership", , drop = FALSE]
  covariance <- .fms_covariance(fit, vcov_type)
  stacked <- identical(moments, "empirical") && identical(vcov_type, "robust") &&
    !is.null(covariance) && spec$px > 0L
  standardizer <- .fms_standardizer(fit, covariance,
                                    joint = if (stacked) .fms_joint_sandwich(fit))
  if (r_squared) {
    # One less the unique variance's share: at the edge with that variance.
    whole <- as.vector(vapply(seq_len(spec$k), function(profile) {
      own <- layout$profile == profile
      c(at_edge[own & layout$table == "unique_variances"],
        at_edge[own & layout$table == "factor_covariances" & layout$first == layout$second])
    }, logical(spec$d + spec$q)))
    wald <- .fms_wald(function(point) standardizer$standardize(point)$r_squared,
                      standardizer$fit, standardizer$covariance, level, at_edge = whole)
    kind <- rep(c("indicator", "factor"), times = c(spec$d, spec$q))
    frame <- data.frame(profile = rep(seq_len(spec$k), each = spec$d + spec$q),
                        variable = rep(c(spec$vars, spec$factor_names), times = spec$k),
                        kind = rep(kind, times = spec$k),
                        r_squared = wald$estimate, wald[c("standard_error", "conf_low",
                                                         "conf_high")],
                        boundary = whole, stringsAsFactors = FALSE)
    # A factor without predictors explains nothing of itself: no row.
    predicted <- unique(spec$regressions$outcome)
    return(data.frame(frame[frame$kind == "indicator" | frame$variable %in% predicted, ,
                            drop = FALSE], row.names = NULL))
  }
  parameter <- c(intercepts = "intercept", loadings = "loading",
                 unique_variances = "unique_variance", factor_means = "factor_mean",
                 factor_covariances = "factor_covariance",
                 factor_regressions = "factor_regression",
                 direct_effects = "direct_effect")[layout$table]
  estimate <- .fms_values(fit$coefficients, spec)[seq_len(nrow(layout))]
  kinds <- c(stdyx = "stdyx", stdy = "stdy", std = "std")
  frames <- lapply(kinds, function(kind) {
    wald <- .fms_wald(function(point) standardizer$standardize(point)[[kind]],
                      standardizer$fit, standardizer$covariance, level, at_edge = at_edge)
    data.frame(profile = layout$profile, parameter = unname(parameter),
               outcome = layout$first, term = layout$second, standardization = kind,
               unstandardized = estimate,
               wald, boundary = at_edge, stringsAsFactors = FALSE)
  })
  result <- do.call(rbind, frames)
  # A fixed zero (a loading outside the pattern) is no estimate.
  keep <- rep(layout$free | estimate != 0, times = length(kinds))
  data.frame(result[keep, , drop = FALSE], row.names = NULL)
}

#' One table of a structural factor mixture
#' @param fit A `latents_fmm_structural` fit.
#' @param what The table.
#' @param level,vcov_type The interval's level and the covariance.
#' @return A data frame.
#' @noRd
.fms_table <- function(fit, what, level = 0.95, vcov_type = "observed") {
  # The tables a rotation changes (R/factor-rotation-models.R).
  rotated <- if (!is.null(fit$rotation)) .rotation_structural_table(fit, what, level, vcov_type)
  if (!is.null(rotated)) return(rotated)
  spec <- fit$spec
  k <- spec$k
  n <- fit$n_observations
  parameter_tables <- c("coefficients", "loadings", "intercepts", "unique_variances",
                        "factor_means", "factor_covariances", "factor_regressions",
                        "direct_effects", "skews", "degrees_of_freedom")
  if (what %in% parameter_tables) {
    layout <- .fms_layout(spec)
    at_edge <- .fms_held_rows(fit, layout)
    wald <- .fms_wald(function(theta) .fms_values(theta, spec), fit,
                      .fms_covariance(fit, vcov_type), level, layout$free, at_edge)
    cells <- cbind(layout, wald, boundary = at_edge)
    measured <- c("standard_error", "conf_low", "conf_high", "boundary")
    pick <- function(table, columns, value) {
      rows <- cells[cells$table == table, , drop = FALSE]
      frame <- data.frame(profile = rows$profile, rows[c("first", "second")[seq_along(columns)]],
                          rows$estimate, rows[measured], row.names = NULL,
                          stringsAsFactors = FALSE)
      names(frame)[1L + seq_along(columns)] <- columns
      names(frame)[2L + length(columns)] <- value
      frame
    }
    return(switch(what,
      coefficients = {
        rows <- cells[cells$free & (!cells$shared | cells$profile == 1L), , drop = FALSE]
        membership <- rows$table == "membership"
        data.frame(
          level = ifelse(membership, "profile",
                         ifelse(rows$table %in% c("intercepts", "loadings", "unique_variances"),
                                "measurement",
                                ifelse(rows$table %in% c("skews", "degrees_of_freedom"),
                                       "distribution", "structural"))),
          outcome = ifelse(membership, rows$first,
                           ifelse(rows$shared, "shared", paste0("profile_", rows$profile))),
          term = ifelse(membership, rows$second,
                        ifelse(is.na(rows$second), rows$first,
                               paste(rows$first, rows$second, sep = ":"))),
          parameter = c(membership = "logit", intercepts = "intercept", loadings = "loading",
                        unique_variances = "unique_variance", factor_means = "factor_mean",
                        factor_covariances = "factor_covariance",
                        factor_regressions = "factor_regression",
                        direct_effects = "direct_effect", skews = "skew",
                        degrees_of_freedom = "df")[rows$table],
          rows[c("estimate", "standard_error", "statistic", "p_value", "conf_low",
                 "conf_high", "boundary")], row.names = NULL, stringsAsFactors = FALSE)
      },
      loadings = pick("loadings", c("indicator", "factor"), "loading"),
      intercepts = pick("intercepts", "indicator", "intercept"),
      unique_variances = pick("unique_variances", "indicator", "unique_variance"),
      factor_means = pick("factor_means", "factor", "mean"),
      factor_covariances = pick("factor_covariances", c("factor", "with"), "covariance"),
      factor_regressions = pick("factor_regressions", c("factor", "predictor"), "estimate"),
      direct_effects = pick("direct_effects", c("indicator", "covariate"), "estimate"),
      # The columns of lpa(distribution = )'s tables: `skew`, `df`, `estimated`
      # and `at_bound`.
      skews = pick("skews", "variable", "skew"),
      degrees_of_freedom = {
        rows <- cells[cells$table == "degrees_of_freedom", , drop = FALSE]
        data.frame(profile = rows$profile, df = rows$estimate,
                   rows[c("standard_error", "conf_low", "conf_high")],
                   estimated = rows$free, at_bound = rows$boundary, row.names = NULL)
      }))
  }
  profiles <- seq_len(k)
  switch(what,
    standardized = .fms_standardized_table(fit, level, vcov_type),
    r_squared = .fms_standardized_table(fit, level, vcov_type, r_squared = TRUE),
    profile_probabilities = data.frame(profile = profiles,
                                       probability = fit$profile_probabilities,
                                       count = fit$profile_probabilities * n,
                                       assigned = tabulate(fit$profiles, k)),
    assignments = {
      added <- stats::setNames(
        data.frame(fit$profiles, 1 - fit$posteriors[cbind(seq_len(n), fit$profiles)],
                   unname(fit$posteriors), row.names = NULL),
        c("profile", "uncertainty", paste0("posterior_profile_", profiles)))
      frame <- .latents_joinable_data(fit, names(added)) %||% data.frame(row = seq_len(n))
      .latents_unmark_data(cbind(frame, added))
    },
    posteriors = data.frame(row = rep(seq_len(n), times = k),
                            profile = rep(profiles, each = n),
                            posterior = as.vector(fit$posteriors),
                            modal = rep(fit$profiles, times = k) == rep(profiles, each = n)),
    factor_scores = .fms_score_table(fit, combined = TRUE),
    class_factor_scores = .fms_score_table(fit, combined = FALSE),
    entropy = data.frame(n_classes = k, n_units = n, entropy_sum = fit$entropy_sum,
                         relative_entropy = fit$relative_entropy),
    information_criteria = .fmc_criteria(fit),
    fit = data.frame(log_likelihood = fit$log_likelihood, n_parameters = fit$n_parameters,
                     n_observations = n, converged = fit$converged, boundary = fit$boundary,
                     identified = fit$identified, score = fit$score, base_log_likelihood = fit$base_log_likelihood,
                     n_best_replicated = fit$n_best_replicated),
    starts = fit$starts,
    data = fit[["data"]])
}

#' @noRd
#' @export
get_results.latents_fmm_structural <- function(x, what = "coefficients", level = 0.95,
                                               vcov_type = c("observed", "robust"), ...) {
  .latents_require("`level` must be a single finite number in (0, 1)" =
    is.numeric(level) && length(level) == 1L && is.finite(level) && level > 0 && level < 1)
  what <- .multilpa_match_table(what, .fms_tables(x))
  .multilpa_check_table_arguments(what, character(), list(...))
  vcov_type <- .latents_design_vcov(
    x, .latents_match_arg(vcov_type, c("observed", "robust"), "vcov_type"),
    missing(vcov_type))
  if (identical(what, "all")) {
    return(stats::setNames(lapply(.fms_tables(x), function(name) {
      .fms_table(x, name, level, vcov_type)
    }), .fms_tables(x)))
  }
  .fms_table(x, what, level, vcov_type)
}

#' @noRd
#' @param row.names The row names of the result, as in the generic.
#' @param optional Unused; part of the generic.
#' @export
as.data.frame.latents_fmm_structural <- function(x, row.names = NULL, optional = FALSE,
                                                 what = "coefficients", ...) {
  if (identical(what, "all")) {
    stop(errorCondition(paste(
      "`as.data.frame()` returns one table; `get_results(x, \"all\")`",
      "returns them all."), class = "latents_bad_argument", call = NULL))
  }
  result <- .latents_unrounded(get_results.latents_fmm_structural(x, what = what, ...))
  row.names(result) <- row.names
  result
}

#' A structural factor mixture's name in words
#' @param x A `latents_fmm_structural` fit or its summary.
#' @return A single string.
#' @noRd
.fms_model_name <- function(x) {
  parts <- c(if (!is.null(x$distribution)) switch(
               x$skew_on %||% "none",
               factor = sprintf("%s factors", .fmd_title(x$distribution)),
               indicators = sprintf("%s residuals", .fmd_title(x$distribution)),
               sprintf("%s factors and residuals", .fmd_title(x$distribution))),
             if (length(x$profile_covariates) > 0L) "membership covariates",
             if (nrow(x$regressions) > 0L) "factor regressions",
             if (nrow(x$direct) > 0L) "direct effects")
  sprintf("Factor mixture model (%s) with %s: %d profile%s, %d factor%s",
          x$covariance_structure, paste(parts, collapse = ", "), x$n_profiles,
          if (x$n_profiles == 1L) "" else "s", length(x$factor_names),
          if (length(x$factor_names) == 1L) "" else "s")
}

#' @noRd
#' @export
print.latents_fmm_structural <- function(x, ...) {
  cat(.fms_model_name(c(unclass(x), x$spec[c("regressions", "direct", "skew_on")])), "\n",
      sep = "")
  cat(sprintf(paste0(
    "%d observations; log-likelihood %.3f, %d parameters, BIC %.3f\n",
    "converged: %s; at a boundary: %s%s\n"),
    x$n_observations, x$log_likelihood, x$n_parameters, x$bic,
    if (x$converged) "yes" else "no", if (x$boundary) "yes" else "no",
    if (isFALSE(x$identified)) "; not identified at the estimate" else ""))
  .latents_bound_print(.fms_bounds(x), isTRUE(x$converged) && isTRUE(x$identified))
  .latents_print_design(x)
  .latents_print_rotation(x)
  cat("Profile proportions:",
      paste(sprintf("%.3f", x$profile_probabilities), collapse = " "), "\n")
  if (!is.null(x$distribution)) {
    df <- vapply(.fms_unpack(x$coefficients, x$spec)$profiles, `[[`, numeric(1), "df")
    if (all(is.finite(df))) {
      cat(sprintf("Degrees of freedom: %s (%s)\n",
                  paste(formatC(df, format = "f", digits = 2), collapse = ", "),
                  if (is.finite(x$spec$df_value)) "fixed" else
                    if (length(unique(x$spec$df)) == 1L && x$n_profiles > 1L) "equal" else
                      "varying"))
    }
    cat("Tables by name: get_results(x, \"coefficients\"); also \"loadings\",",
        paste0(c(if (!identical(x$spec$skew_on, "none")) "\"skews\"",
                 if (all(is.finite(df))) "\"degrees_of_freedom\""), collapse = ", "),
        "and the others of a factor mixture.",
        "Every table: get_results(x, \"all\"); summary(x).\n")
    return(invisible(x))
  }
  cat("Tables by name: get_results(x, \"coefficients\"); also \"loadings\",",
      "\"factor_regressions\", \"standardized\", \"factor_scores\".",
      "Every table: get_results(x, \"all\"); summary(x).\n")
  invisible(x)
}

#' @noRd
#' @export
summary.latents_fmm_structural <- function(object, ...) {
  extra <- list(...)
  supplied <- names(extra) %||% rep("", length(extra))
  .multilpa_reject_extra_arguments(
    extra[is.na(match(supplied, c("level", "vcov_type")))], "summary()",
    "A factor mixture fit's summary takes `level` and `vcov_type`.")
  shown <- setdiff(.fms_tables(object), c("assignments", "posteriors", "factor_scores",
                                          "class_factor_scores", "data"))
  tables <- stats::setNames(lapply(shown, function(name) {
    do.call(get_results.latents_fmm_structural, c(list(object, name), extra))
  }), shown)
  result <- structure(list(
    n_profiles = object$n_profiles, covariance_structure = object$covariance_structure,
    factor_names = object$factor_names, profile_covariates = object$profile_covariates,
    regressions = object$spec$regressions, direct = object$spec$direct,
    n_observations = object$n_observations, n_parameters = object$n_parameters,
    log_likelihood = object$log_likelihood, aic = object$aic, bic = object$bic,
    sabic = object$sabic, converged = object$converged, boundary = object$boundary,
    identified = object$identified,
    n_best_replicated = object$n_best_replicated, bounds = .fms_bounds(object),
    tables = Filter(function(table) nrow(table) > 0L, tables)),
    class = "summary_latents_fmm_structural")
  # Present only for a fit of fmm(distribution = ).
  result$distribution <- object$distribution
  result$skew_on <- object$spec$skew_on
  result
}

#' @noRd
#' @export
print.summary_latents_fmm_structural <- function(x, digits = NULL, rows = 10L, ...) {
  .multilpa_check_print_arguments(digits, rows)
  cat(.fms_model_name(x), "\n", sep = "")
  cat(sprintf("Observations: %d; parameters: %d; converged: %s\n",
              x$n_observations, x$n_parameters, x$converged))
  cat(sprintf("Log likelihood: %.6f; AIC: %.3f; BIC: %.3f; SABIC: %.3f\n",
              x$log_likelihood, x$aic, x$bic, x$sabic))
  cat(sprintf("Starts reaching the best log likelihood: %d\n", x$n_best_replicated))
  if (!isTRUE(x$converged)) cat("WARNING: the fit did not converge.\n")
  .latents_bound_print(x$bounds, isTRUE(x$converged) && isTRUE(x$identified))
  if (isFALSE(x$identified)) cat("WARNING: the fit is not identified at the estimate.\n")
  .multilpa_print_tables(x$tables, rows = rows, digits = digits)
  .multilpa_print_table_footer(x$tables)
  invisible(x)
}

#' @noRd
#' @export
get_results.summary_latents_fmm_structural <- function(x, what = NULL, ...) {
  what <- .multilpa_match_table(what, names(x$tables))
  .multilpa_check_table_arguments(what, character(), list(...))
  if (identical(what, "all")) return(x$tables)
  x$tables[[what]]
}

#' @noRd
#' @param row.names,optional Unused; part of the generic.
#' @export
as.data.frame.summary_latents_fmm_structural <- function(x, row.names = NULL,
                                                         optional = FALSE, ...) {
  .multilpa_coerce(x, row.names, list(...))
}

#' @noRd
#' @export
coef.latents_fmm_structural <- function(object, ...) object$coefficients

#' The covariance type of `vcov()` on a factor mixture fit of its own class
#'
#' `vcov()` of an [lpa()] fit, and so of a factor mixture of continuous
#' indicators, names the type `vcov_type`; the three other classes of
#' [fmm()] fit named it `type`. Both names are taken, so that one call reads
#' every fit of [fmm()].
#' @param type,vcov_type The two arguments; `vcov_type` is `NULL` when it is
#'   not given.
#' @param type_missing Whether `type` was left out.
#' @return A list of `type` (unmatched), `missing` (whether neither was
#'   given) and `name` (the argument given); raises `latents_bad_argument` when both are given.
#' @noRd
.fmm_vcov_type <- function(type, vcov_type, type_missing) {
  if (is.null(vcov_type)) return(list(type = type, missing = type_missing, name = "type"))
  if (!type_missing) {
    stop(errorCondition(paste(
      "`type` and `vcov_type` both name the covariance of vcov(); give one of them."),
      class = "latents_bad_argument", call = NULL))
  }
  list(type = vcov_type, missing = FALSE, name = "vcov_type")
}

#' @noRd
#' @param type Covariance type, as `vcov_type`.
#' @param vcov_type The same, under the name the other fits use.
#' @export
vcov.latents_fmm_structural <- function(object, type = c("observed", "robust"), ...,
                                        vcov_type = NULL) {
  .latents_warn_unused_arguments(list(...), "vcov()",
                                 "Choose the covariance with `vcov_type =`.")
  chosen <- .fmm_vcov_type(type, vcov_type, missing(type))
  .fms_vcov(object, .latents_design_vcov(
    object, .latents_match_arg(chosen$type, c("observed", "robust"), chosen$name),
    chosen$missing))
}

#' @noRd
#' @export
logLik.latents_fmm_structural <- function(object, ...) {
  structure(object$log_likelihood, df = object$n_parameters,
            nobs = object$n_informative, class = "logLik")
}

#' @noRd
#' @export
nobs.latents_fmm_structural <- function(object, ...) object$n_informative

#' @noRd
#' @export
plot.latents_fmm_structural <- function(x, main = NULL, subtitle = NULL, ...) {
  .latents_warn_unused_arguments(
    list(...), "plot()",
    "Style the returned plot with ggplot2, for example `+ ggplot2::theme()`.")
  .gg_require()
  frame <- .fms_table(x, "loadings")
  frame$profile <- factor(frame$profile)
  frame$indicator <- factor(frame$indicator, levels = x$vars)
  frame$factor <- factor(frame$factor, levels = x$factor_names)
  ggplot2::ggplot(frame, ggplot2::aes(x = indicator, y = loading, colour = profile,
                                      shape = profile, group = profile)) +
    ggplot2::geom_hline(yintercept = 0, colour = "#999999") +
    ggplot2::geom_line() +
    ggplot2::geom_point(size = 2.5) +
    ggplot2::facet_wrap(ggplot2::vars(factor), nrow = 1L) +
    ggplot2::scale_colour_manual(values = rep_len(.gg_class_palette, nlevels(frame$profile))) +
    ggplot2::scale_shape_manual(values = rep_len(c(16L, 17L, 15L, 18L, 8L, 3L, 4L, 7L, 9L),
                                                 nlevels(frame$profile))) +
    .gg_theme() +
    ggplot2::labs(x = "Indicator", y = "Loading", colour = "Profile", shape = "Profile") +
    .gg_titles(main, subtitle, "Factor loadings by profile",
               sprintf("Factor mixture model, %s", x$covariance_structure), NULL)
}

# ---------------------------------------------------------------------------
# Factor scores and standardized estimates of a factor mixture without
# structural parts (a `multilpa` fit of fmm()).

#' Read a fitted factor mixture as the structural engine reads its own fits
#'
#' The same model in the structural engine's coordinates, at the fit's
#' estimates and on its data, with the observed information there. Nothing
#' is refitted. Data given by the caller must be the fit's (the indicators
#' and the order of the rows), as [parameter_inference()] requires
#' (`.multilpa_inference_matrix()`). Whether the fit is at a boundary is the
#' fitter's own verdict: a model of Clark et al. bounds the eigenvalues of
#' the indicators' common covariance, not the factor variances this engine
#' has as coordinates.
#' @param x A `multilpa` fit with a factor-analyser structure.
#' @param data `NULL` for the fit's kept data, or the data it was fitted to.
#' @param inference Whether the information is needed.
#' @return A list with the fields of a `latents_fmm_structural` fit the
#'   tables read; `no_inference` gives the reason a fit has no standard
#'   errors, `n_rows` the rows of the data and `frame$row` those with an
#'   observed indicator.
#' @noRd
.fms_view <- function(x, data = NULL, inference = TRUE) {
  .latents_require_factor_fit(x)
  supplied <- !is.null(data)
  data <- data %||% x[["data"]]
  if (is.null(data)) {
    stop(errorCondition(paste(
      "This table needs the data the model was fitted to, which the fit does",
      "not hold; pass them as `data`."), class = "latents_bad_inference_data",
      call = NULL))
  }
  if (supplied) {
    .latents_check_data_frame(data)
    .multilpa_inference_matrix(x, .multilpa_resolve_data(x, data))
  }
  vars <- .multilpa_continuous_names(x)
  factor <- .latents_factor_structure(x$covariance_structure)
  y <- as.matrix(data[vars])
  storage.mode(y) <- "double"
  kept <- which(rowSums(!is.na(y)) > 0L)
  none <- matrix(0, length(kept), 0L)
  frame <- .fms_data(y[kept, , drop = FALSE], none, none)
  frame$row <- kept
  empty <- .fms_parse_terms(character(), "factor_regressions")
  spec <- .fms_spec(factor, vars, .latents_fit_factor_names(x), x$n_profiles,
                    character(), character(), empty, empty, x$min_variance)
  shares <- colMeans(matrix(x$profile_probabilities, ncol = spec$k))
  logit <- matrix(log(shares) - log(shares[spec$k]), spec$k, 1L)
  parts <- lapply(.fms_base_parts(x), function(part) {
    c(part, list(gamma = matrix(0, spec$q, 0L), beta = matrix(0, spec$q, spec$q),
                 kappa = matrix(0, spec$d, 0L)))
  })
  theta <- .fms_pack(parts, logit, spec, clip = FALSE)
  problem <- .fms_problem(spec, frame)
  phi <- .fms_phi(theta, problem)
  evaluated <- .fms_at(phi, problem, gradient = FALSE)
  assigned <- x$subject_profiles
  view <- list(spec = spec, coefficients = theta, phi = phi, frame = frame,
               n_rows = nrow(y), log_likelihood = evaluated$log_likelihood,
               covariate_moments = list(profiles = rep(list(matrix(0, 0L, 0L)), spec$k)),
               converged = isTRUE(x$converged), boundary = isTRUE(x$boundary),
               # The fitter's bound is on the common covariance, so a factor
               # that lost its variance is near this engine's bound, not on it.
               edge_relative = 1e-4,
               profiles = if (length(assigned) == nrow(y)) as.integer(assigned[kept]),
               score_transforms = if (!is.null(x$rotation))
                 lapply(.latents_rotated(x), `[[`, "transform"),
               finite_sample = TRUE)
  if (!inference) return(view)
  view$no_inference <- if (!.latents_factor_diagonal_model(factor$variance_model)) {
    paste("the unique variances are constrained (`variance_model = \"",
          factor$variance_model, "\"`), which this table's standard errors do not",
          " take; the loadings and unique-variance tables give theirs.", sep = "")
  } else if (!is.null(x$weights)) {
    "the fit has sampling weights, which this table's standard errors do not take."
  } else if (.latents_has_design(x)) {
    # Strata, a finite population correction or a subpopulation without
    # weights leave the likelihood that of the rows and change the variance
    # only: the information below is not the design's.
    "the fit has a sampling design, which this table's standard errors do not take."
  } else if (!isTRUE(x$converged)) {
    "the fit did not converge."
  } else if (abs(evaluated$log_likelihood - x$log_likelihood) >
             1e-6 * max(1, abs(x$log_likelihood))) {
    "the fit's likelihood is not that of its rows (a prior, a design or weights)."
  }
  if (is.null(view$no_inference)) {
    information <- -.fms_hessian(phi, problem)
    held <- .fms_fit_edge(view)$held
    view$identified <- .fms_held_state(information, held)$identified
    if (view$identified) view$information <- information else {
      view$no_inference <- "the observed information does not identify the parameters."
    }
  }
  view
}

#' The factor-score and standardized tables of a `multilpa` factor mixture
#' @param x A `multilpa` fit with a factor-analyser structure.
#' @param what `"factor_scores"`, `"class_factor_scores"`, `"standardized"`
#'   or `"r_squared"`.
#' @param data `NULL`, or the data the model was fitted to.
#' @param level,vcov_type The interval's level and the covariance.
#' @return A data frame; raises `latents_bad_argument` for a `level` outside
#'   (0, 1) and `latents_bad_inference_data` for data that are not the fit's.
#' @noRd
.fms_view_table <- function(x, what, data = NULL, level = 0.95, vcov_type = NULL) {
  scores <- what %in% c("factor_scores", "class_factor_scores")
  .latents_require("`level` must be a single finite number in (0, 1)" =
    is.numeric(level) && length(level) == 1L && is.finite(level) && level > 0 && level < 1)
  view <- .fms_view(x, data, inference = !scores)
  if (scores) return(.fms_score_table(view, combined = identical(what, "factor_scores")))
  vcov_type <- .latents_match_arg(vcov_type %||% "observed", c("observed", "robust"),
                                  "vcov_type")
  .fms_standardized_table(view, level, vcov_type, r_squared = identical(what, "r_squared"))
}
