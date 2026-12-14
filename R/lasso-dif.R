# Regularised screen for differential item functioning: a lasso penalty on the
# direct effects of covariates on the indicators of a latent class model.
#
# The model is the latent class model with covariates and direct effects on
# binary indicators (R/direct-categorical.R; Bandeen-Roche et al. 1997):
#
#   P(class k | z)            = multinomial logit, g_k0 + g_k' z  (g_1 = 0),
#   logit P(u_j = 1 | k, z)   = a_jk + b_j' z,
#
# with EVERY covariate x indicator effect b_jp free. The effects, and only the
# effects, carry an L1 penalty. With the covariates standardised (mean 0,
# standard deviation 1, divisor n) the estimate maximises
#
#   l(theta) / n  -  lambda * sum_jp |b_jp|,
#
# so a large enough `lambda` leaves the model without direct effects and
# `lambda = 0` the model with all of them (Tutz & Schauberger 2015; Belzak &
# Bauer 2020, for item response models). The effects are reported on the raw
# scale of the covariates, b_jp / sd_p.
#
# Estimation is EM. The M-step is not solved to its end; each of its sweeps
# is a majorise-minimise step that cannot lower the penalised expected
# complete-data log likelihood, so the penalised log likelihood never falls:
#   - intercepts a_jk: a step on the bound 1/4 of the logistic curvature;
#   - effects b_j: a proximal gradient step on the same bound, that is the
#     soft-threshold S(b + g / L, lambda / L) with L = lambdamax(Z'Z / n) / 4;
#   - membership logits: Boehning's (1992) bound 1/2 X'X of the multinomial
#     logit's information.
# The fit has converged when the Karush-Kuhn-Tucker conditions of the
# penalised observed-data log likelihood hold within `tol`: every free score
# (per observation) is zero, |score| = lambda for an effect that is not zero
# and |score| <= lambda for one that is.
#
# The path runs from the largest lambda to the smallest with warm starts. Its
# first start is the fit without direct effects that `lca()` makes with the
# same covariates. The Bayesian information criterion of a point of the path
# counts its non-zero effects as its degrees of freedom (Zou, Hastie &
# Tibshirani 2007).
#
# Belzak, W. C. M., & Bauer, D. J. (2020). Improving the assessment of
# measurement invariance: Using regularization to select anchor items and
# identify differential item functioning. Psychological Methods, 25, 673-690.
# Boehning, D. (1992). Multinomial logistic regression algorithm. Annals of
# the Institute of Statistical Mathematics, 44, 197-200.
# Tutz, G., & Schauberger, G. (2015). A penalty approach to differential item
# functioning in Rasch models. Psychometrika, 80, 21-43.
# Zou, H., Hastie, T., & Tibshirani, R. (2007). On the "degrees of freedom" of
# the lasso. Annals of Statistics, 35, 2173-2192.

#' Soft-threshold operator
#'
#' @param x Numeric values.
#' @param threshold A non-negative threshold.
#' @return `sign(x) * max(|x| - threshold, 0)`, the proximal map of the L1 norm.
#' @noRd
.latents_soft_threshold <- function(x, threshold) {
  sign(x) * pmax(abs(x) - threshold, 0)
}

#' log(1 + exp(x)) without overflow
#'
#' @param x Numeric values.
#' @return `log1p(exp(x))`, computed as `x + log1p(exp(-x))` for positive `x`.
#' @noRd
.latents_lasso_log1pexp <- function(x) {
  pmax(x, 0) + log1p(exp(-abs(x)))
}

#' Validate and prepare the data of a lasso DIF screen
#'
#' @param data The fitting data.
#' @param vars Names of the binary indicators.
#' @param covariates Names of the numeric covariates.
#' @return A list: `u`, the n x J matrix of 0/1 responses (1 = the second
#'   category); `z`, the n x P standardised covariates; `scale`, their standard
#'   deviations; `categories`, the J x 2 category labels.
#' @noRd
.latents_lasso_data <- function(data, vars, covariates) {
  bad <- function(message, class = "latents_bad_argument") {
    stop(errorCondition(message, class = class, call = NULL))
  }
  if (!is.character(covariates) || length(covariates) == 0L || anyNA(covariates) ||
      anyDuplicated(covariates) > 0L || !all(covariates %in% names(data))) {
    bad(paste("`penalty = \"lasso\"` screens the direct effects of",
              "`profile_covariates`: give the names of one or more columns of `data`."))
  }
  if (length(intersect(vars, covariates)) > 0L) {
    bad("A variable cannot be both an indicator in `vars` and one of `profile_covariates`.")
  }
  numeric_covariates <- vapply(data[covariates], is.numeric, logical(1))
  if (!all(numeric_covariates)) {
    bad(sprintf("The covariates of a lasso screen must be numeric; %s %s not.",
                paste(covariates[!numeric_covariates], collapse = ", "),
                if (sum(!numeric_covariates) == 1L) "is" else "are"),
        "latents_bad_covariate")
  }
  if (anyNA(data[c(vars, covariates)])) {
    bad(paste("A lasso screen needs complete rows: `vars` and `profile_covariates` have",
              "missing values."), "latents_bad_data")
  }
  levels <- lapply(data[vars], function(column) sort(unique(column)))
  binary <- lengths(levels) == 2L
  if (!all(binary)) {
    bad(sprintf(paste("A lasso screen is fitted with binary indicators; %s %s not",
                      "two categories."),
                paste(vars[!binary], collapse = ", "),
                if (sum(!binary) == 1L) "has" else "have"),
        "latents_bad_categorical")
  }
  u <- vapply(vars, function(item) {
    as.numeric(as.character(data[[item]]) == as.character(levels[[item]][[2L]]))
  }, numeric(nrow(data)))
  raw <- as.matrix(data[covariates])
  center <- colMeans(raw)
  centered <- sweep(raw, 2L, center)
  scale <- sqrt(colMeans(centered^2))
  if (any(scale < sqrt(.Machine$double.eps))) {
    bad(sprintf("The covariate %s does not vary.",
                paste(covariates[scale < sqrt(.Machine$double.eps)], collapse = ", ")),
        "latents_bad_covariate")
  }
  list(u = u, z = sweep(centered, 2L, scale, "/"), scale = scale,
       categories = do.call(rbind, lapply(levels, as.character)))
}

#' Posterior class probabilities, log likelihood and scores of a lasso DIF model
#'
#' @param u,z From `.latents_lasso_data()`.
#' @param theta A list: `intercepts` (J x K log odds at the covariates' means),
#'   `effects` (J x P, standardised covariates), `membership` ((1 + P) x K
#'   logit coefficients, first column zero).
#' @return A list: `log_likelihood`; `posteriors` (n x K); `fitted`, a list of
#'   the K matrices (n x J) of P(u = 1); `priors` (n x K); and the scores per
#'   observation `intercepts` (J x K), `effects` (J x P) and `membership`
#'   ((1 + P) x K, first column zero), which by Fisher's identity are the
#'   gradient of the observed-data log likelihood divided by n.
#' @noRd
.latents_lasso_expectation <- function(u, z, theta) {
  n <- nrow(u)
  classes <- seq_len(ncol(theta$intercepts))
  shift <- tcrossprod(z, theta$effects)
  design <- cbind(1, z)
  linear <- design %*% theta$membership
  top <- apply(linear, 1L, max)
  log_priors <- linear - (top + log(rowSums(exp(linear - top))))
  eta <- lapply(classes, function(k) sweep(shift, 2L, theta$intercepts[, k], "+"))
  joint <- vapply(classes, function(k) {
    rowSums(u * eta[[k]] - .latents_lasso_log1pexp(eta[[k]]))
  }, numeric(n)) + log_priors
  joint <- matrix(joint, n, length(classes))
  top <- apply(joint, 1L, max)
  marginal <- top + log(rowSums(exp(joint - top)))
  posteriors <- exp(joint - marginal)
  fitted <- lapply(eta, stats::plogis)
  residual <- lapply(classes, function(k) posteriors[, k] * (u - fitted[[k]]))
  priors <- exp(log_priors)
  membership <- crossprod(design, posteriors - priors) / n
  membership[, 1L] <- 0
  list(log_likelihood = sum(marginal), posteriors = posteriors, fitted = fitted,
       priors = priors,
       intercepts = matrix(vapply(residual, colSums, numeric(ncol(u))),
                           ncol(u), length(classes)) / n,
       effects = crossprod(Reduce(`+`, residual), z) / n,
       membership = membership)
}

#' Largest violation of the Karush-Kuhn-Tucker conditions
#'
#' @param expectation From `.latents_lasso_expectation()`.
#' @param theta The parameters it was computed at.
#' @param lambda The penalty.
#' @return The largest absolute departure, per observation: of a free score
#'   from zero, of the score of a non-zero effect from `lambda * sign(effect)`,
#'   and of the score of a zero effect beyond `lambda`.
#' @noRd
.latents_lasso_kkt <- function(expectation, theta, lambda) {
  zero <- theta$effects == 0
  effects <- ifelse(zero, pmax(abs(expectation$effects) - lambda, 0),
                    abs(expectation$effects - lambda * sign(theta$effects)))
  max(abs(expectation$intercepts), abs(expectation$membership), effects)
}

#' One majorise-minimise sweep of the penalised M-step
#'
#' @param u,z From `.latents_lasso_data()`.
#' @param theta The current parameters.
#' @param expectation The E-step at `theta`; its posteriors are held fixed.
#' @param lambda The penalty.
#' @param bounds A list: `effects`, the curvature bound of the effects' block;
#'   `membership`, the inverse of Boehning's bound of the membership block.
#' @return `theta` after the sweep.
#' @noRd
.latents_lasso_maximize <- function(u, z, theta, expectation, lambda, bounds) {
  n <- nrow(u)
  posteriors <- expectation$posteriors
  classes <- seq_len(ncol(posteriors))
  shift <- tcrossprod(z, theta$effects)
  # Intercepts: the curvature of a_jk is sum_i r_ik p (1 - p) <= sum_i r_ik / 4.
  score <- vapply(classes, function(k) {
    colSums(posteriors[, k] * (u - stats::plogis(sweep(shift, 2L, theta$intercepts[, k], "+"))))
  }, numeric(ncol(u)))
  theta$intercepts <- theta$intercepts +
    sweep(matrix(score, ncol(u), length(classes)), 2L, colSums(posteriors) / 4, "/")
  # Effects: a proximal gradient step on the bound of their block.
  residual <- Reduce(`+`, lapply(classes, function(k) {
    posteriors[, k] * (u - stats::plogis(sweep(shift, 2L, theta$intercepts[, k], "+")))
  }))
  theta$effects <- .latents_soft_threshold(
    theta$effects + crossprod(residual, z) / n / bounds$effects, lambda / bounds$effects)
  # Membership: the posteriors against the priors of the current logits.
  if (length(classes) > 1L) {
    design <- cbind(1, z)
    linear <- design %*% theta$membership
    priors <- exp(linear - apply(linear, 1L, max))
    priors <- priors / rowSums(priors)
    step <- bounds$membership %*% crossprod(design, posteriors - priors)
    step[, 1L] <- 0
    theta$membership <- theta$membership + step
  }
  theta
}

#' Fit a lasso DIF model at one penalty
#'
#' @param u,z From `.latents_lasso_data()`.
#' @param theta Start values.
#' @param lambda The penalty.
#' @param tol Convergence tolerance on the Karush-Kuhn-Tucker conditions.
#' @param max_iter Largest number of EM iterations.
#' @return A list: `theta`, `log_likelihood`, `kkt`, `iterations`, `converged`.
#' @noRd
.latents_lasso_fit <- function(u, z, theta, lambda, tol, max_iter) {
  bounds <- list(
    effects = max(eigen(crossprod(z) / nrow(z), symmetric = TRUE,
                        only.values = TRUE)$values) / 4,
    membership = 2 * chol2inv(chol(crossprod(cbind(1, z)))))
  iterations <- 0L
  # EM is sequential by nature: each iteration starts from the last one's
  # parameters, so this loop cannot be vectorised.
  repeat {
    expectation <- .latents_lasso_expectation(u, z, theta)
    kkt <- .latents_lasso_kkt(expectation, theta, lambda)
    if (kkt < tol || iterations >= max_iter) break
    theta <- .latents_lasso_maximize(u, z, theta, expectation, lambda, bounds)
    iterations <- iterations + 1L
  }
  list(theta = theta, log_likelihood = expectation$log_likelihood, kkt = kkt,
       iterations = iterations, converged = kkt < tol)
}

#' Start values of a lasso DIF path from a fit without direct effects
#'
#' @param base An `lca()` fit of the indicators with the covariates.
#' @param prepared From `.latents_lasso_data()`.
#' @param vars,covariates The indicators and covariates.
#' @return The `theta` list of `.latents_lasso_expectation()` with zero effects
#'   and zero membership slopes.
#' @noRd
.latents_lasso_start <- function(base, prepared, vars, covariates) {
  n_classes <- base$n_profiles
  intercepts <- t(vapply(seq_along(vars), function(j) {
    probabilities <- base$response_probabilities[[vars[[j]]]]
    second <- probabilities[, match(prepared$categories[j, 2L], colnames(probabilities))]
    stats::qlogis(pmin(pmax(second, 1e-6), 1 - 1e-6))
  }, numeric(n_classes)))
  if (n_classes == 1L) intercepts <- matrix(intercepts, length(vars), 1L)
  list(intercepts = intercepts,
       effects = matrix(0, length(vars), length(covariates)),
       membership = matrix(0, 1L + length(covariates), n_classes))
}

#' Regularised screen of direct effects in a latent class model
#'
#' The engine behind `lca(penalty = "lasso")`.
#'
#' @param data,vars,n_classes As in [lca()].
#' @param arguments The other arguments of the `lca()` call: `penalty`,
#'   `lambda`, `profile_covariates`, and what goes to the fit without direct effects
#'   (`n_starts`, `seed`, ...). `tol` and `max_iter` control the penalised fits.
#' @param call The `lca()` call.
#' @return An object of class `latents_lasso_dif`.
#' @noRd
.latents_lasso_dif <- function(data, vars, n_classes, arguments, call) {
  bad <- function(message) {
    stop(errorCondition(message, class = "latents_bad_argument", call = NULL))
  }
  .latents_match_arg(arguments$penalty, "lasso", "penalty")
  refused <- intersect(names(arguments), c("direct_effects", "constraints", "known_class", "missing",
                                           "ordinal", "count", "censored", "weights"))
  if (length(refused) > 0L) {
    bad(sprintf(paste("`penalty = \"lasso\"` frees every covariate x indicator direct",
                      "effect of a latent class model with binary indicators and",
                      "complete rows; it is not fitted with %s."),
                paste(sprintf("`%s`", refused), collapse = ", ")))
  }
  lambda <- arguments$lambda
  if (!is.null(lambda) && !(is.numeric(lambda) && length(lambda) > 0L &&
                            all(is.finite(lambda)) && all(lambda >= 0) &&
                            anyDuplicated(lambda) == 0L)) {
    bad(paste("`lambda` must be NULL (a grid is chosen) or distinct, finite,",
              "non-negative penalties."))
  }
  tol <- arguments$tol %||% 1e-7
  max_iter <- arguments$max_iter %||% 20000L
  .latents_require(
    "`tol` must be a single positive number" =
      is.numeric(tol) && length(tol) == 1L && is.finite(tol) && tol > 0,
    "`max_iter` must be a single positive whole number" =
      is.numeric(max_iter) && length(max_iter) == 1L && is.finite(max_iter) &&
      max_iter >= 1 && max_iter == round(max_iter))
  if (!is.character(vars) || length(vars) == 0L || !all(vars %in% names(data))) {
    bad("`vars` must name columns of `data`.")
  }
  covariates <- arguments$profile_covariates
  prepared <- .latents_lasso_data(data, vars, covariates)
  base <- do.call(lca, c(list(data = data, vars = vars, n_classes = n_classes),
                         arguments[setdiff(names(arguments),
                                           c("penalty", "lambda", "tol", "max_iter"))]))
  start <- .latents_lasso_start(base, prepared, vars, covariates)
  u <- prepared$u
  z <- prepared$z
  # The fit without direct effects, by this engine: the start of the path and
  # the source of lambda_max, the smallest penalty that keeps every effect out
  # (the largest absolute score of an effect at that fit).
  null <- .latents_lasso_fit(u, z, start, Inf, tol, max_iter)
  lambda_max <- max(abs(.latents_lasso_expectation(u, z, null$theta)$effects))
  grid <- sort(lambda %||% (lambda_max * exp(seq(0, log(0.01), length.out = 20L))),
               decreasing = TRUE)
  # Warm starts down the path: each fit starts from the one before it.
  fits <- Reduce(function(previous, penalty) {
    .latents_lasso_fit(u, z, previous$theta, penalty, tol, max_iter)
  }, grid, accumulate = TRUE, null)[-1L]
  n <- nrow(u)
  n_base <- length(vars) * n_classes + (n_classes - 1L) * (1L + length(covariates))
  df <- vapply(fits, function(fit) sum(fit$theta$effects != 0), numeric(1))
  log_likelihood <- vapply(fits, function(fit) fit$log_likelihood, numeric(1))
  bic <- -2 * log_likelihood + (n_base + df) * log(n)
  # Ties go to the larger penalty: `grid` is decreasing and which.min() takes
  # the first.
  chosen <- which.min(bic)
  path <- data.frame(
    lambda = grid, df = as.integer(df), log_likelihood = log_likelihood,
    n_parameters = as.integer(n_base + df), bic = bic,
    chosen = seq_along(grid) == chosen,
    iterations = vapply(fits, function(fit) fit$iterations, integer(1)),
    converged = vapply(fits, function(fit) fit$converged, logical(1)),
    kkt = vapply(fits, function(fit) fit$kkt, numeric(1)))
  unconverged <- c(if (!null$converged) "the fit without direct effects",
                   sprintf("lambda = %s", format(grid[!path$converged], digits = 4)))
  if (length(unconverged) > 0L) {
    warning(warningCondition(sprintf(
      paste("The lasso screen did not converge in %d iterations at %s; the",
            "`converged` column of the path marks the fits. Raise `max_iter`."),
      as.integer(max_iter), paste(unconverged, collapse = ", ")),
      class = "latents_no_converge", call = NULL))
  }
  selected <- as.vector(t(fits[[chosen]]$theta$effects != 0))
  effects <- do.call(rbind, lapply(seq_along(grid), function(index) {
    raw <- sweep(fits[[index]]$theta$effects, 2L, prepared$scale, "/")
    data.frame(lambda = grid[[index]],
               indicator = rep(vars, each = length(covariates)),
               covariate = rep(covariates, times = length(vars)),
               category = rep(prepared$categories[, 2L], each = length(covariates)),
               estimate = as.vector(t(raw)),
               selected = selected,
               chosen = index == chosen)
  }))
  rownames(effects) <- NULL
  structure(list(effects = effects, path = path, lambda = grid[[chosen]],
                 lambda_max = lambda_max, n_classes = as.integer(n_classes),
                 vars = vars, covariates = covariates, n = n,
                 standardized = lapply(fits, function(fit) fit$theta),
                 null = list(log_likelihood = null$log_likelihood,
                             n_parameters = as.integer(n_base),
                             converged = null$converged),
                 base = base, call = call),
            class = "latents_lasso_dif")
}

#' Tidy tables of a lasso DIF screen
#'
#' @param x A `latents_lasso_dif` object.
#' @param row.names,optional Unused, for the generic.
#' @param what `"effects"` (default): one row per lambda x indicator x
#'   covariate; `"path"`: one row per lambda; `"selected"`: the effects kept at
#'   the chosen lambda.
#' @param ... Unused.
#' @return A data frame.
#' @noRd
#' @export
as.data.frame.latents_lasso_dif <- function(x, row.names = NULL, optional = FALSE, ...,
                                            what = c("effects", "path", "selected")) {
  what <- .latents_match_arg(what, c("effects", "path", "selected"), "what")
  if (identical(what, "path")) return(x$path)
  if (identical(what, "effects")) return(x$effects)
  kept <- x$effects[x$effects$chosen & x$effects$selected,
                    c("lambda", "indicator", "covariate", "category", "estimate")]
  rownames(kept) <- NULL
  kept
}

#' Print a lasso DIF screen
#'
#' @param x A `latents_lasso_dif` object.
#' @param ... Unused.
#' @return `x`, invisibly.
#' @noRd
#' @export
print.latents_lasso_dif <- function(x, ...) {
  kept <- as.data.frame(x, what = "selected")
  cat(sprintf(paste0("Lasso screen of direct effects: %d classes, %d indicators x %d ",
                     "covariates, n = %d\n"),
              x$n_classes, length(x$vars), length(x$covariates), x$n))
  cat(sprintf("Path of %d penalties from %s to %s; BIC chose lambda = %s\n",
              nrow(x$path), format(max(x$path$lambda), digits = 4),
              format(min(x$path$lambda), digits = 4), format(x$lambda, digits = 4)))
  if (nrow(kept) == 0L) {
    cat("No direct effect is selected at the chosen lambda.\n")
  } else {
    cat(sprintf("Direct effects selected (%d of %d), penalised estimates:\n",
                nrow(kept), length(x$vars) * length(x$covariates)))
    print(kept[c("indicator", "covariate", "category", "estimate")], row.names = FALSE,
          digits = 4)
  }
  cat("Tables: as.data.frame(x), as.data.frame(x, what = \"path\"),",
      "as.data.frame(x, what = \"selected\")\n")
  invisible(x)
}
