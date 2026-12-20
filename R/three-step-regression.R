# Step three with a regression inside each class: a distal outcome regressed
# on covariates within class (Asparouhov and Muthen 2014, Web Note 21; Latent
# GOLD's step-three model with covariates in the dependent model), and count
# outcomes (Poisson and negative binomial) with or without covariates.
#
# Each class k has a generalized linear model for the outcome,
#   log f_k(y_i) = log f(y_i | eta_ik = x_i' b_k, phi_k),
# with an identity link and a normal error (phi the log standard deviation),
# or a log link with a Poisson or a negative-binomial (NB2, phi the log
# dispersion) distribution.
#
# * The weighted methods (BCH, proportional, modal) maximise
#   sum_i sum_k w_ik log f_k(y_i), the weights being the BCH weights, the
#   posteriors or the modal indicators: a weighted regression in each class,
#   as Mplus's manual BCH analysis runs it. The covariates' association with
#   the classes needs no model, because the weights carry it.
# * The ML method maximises sum_i log sum_k p_k(x_i) D[k, W_i] f_k(y_i), with
#   the classification errors D fixed at step two. With covariates the class
#   probabilities p_k(x_i) are a multinomial logit on the same covariates,
#   estimated jointly (Latent GOLD's `simultaneous` step three, Mplus's
#   `C ON x`); without them they are fixed at the average posteriors, as in
#   the ML model of a mean.
#
# Every search runs on standardized coordinates (covariates centred and
# scaled; a normal outcome centred and scaled too) and is mapped back
# linearly, so neither the units nor the origin of a variable matter.

#' The distributions a step-three regression offers
#' @param family `"gaussian"`, `"gaussian_means"` (the means alone, no
#'   variance), `"poisson"` or `"negative_binomial"`.
#' @return A list: `has_phi`, `phi_floor` (the lowest `phi` the density
#'   moves with; `NA` without one), `log_density(y, eta, phi)` (rows by classes,
#'   `eta` a matrix, `phi` one value per class) and `score(y, eta, phi)` (a
#'   list of rows-by-classes matrices `eta` and `phi`, the derivatives of the
#'   log density by the linear predictor and by `phi`).
#' @noRd
.step3_family <- function(family) {
  expand <- function(phi, eta) matrix(phi, nrow(eta), ncol(eta), byrow = TRUE)
  # `phi` is held at or above the family's floor: below it the density and
  # its scores are those at the floor, so a search cannot run to a class
  # without spread (a normal likelihood is unbounded there) or beyond the
  # Poisson limit of a negative binomial (flat there). A fit that ends on
  # the floor is on a boundary, which `.step3_regression_fit()` refuses.
  floors <- c(gaussian = 0.5 * log(1e-10), negative_binomial = log(.latents_min_dispersion))
  switch(family,
    gaussian = list(
      has_phi = TRUE, phi_floor = floors[["gaussian"]],
      log_density = function(y, eta, phi) {
        sd <- exp(expand(pmax(phi, floors[["gaussian"]]), eta))
        matrix(stats::dnorm(y, eta, sd, log = TRUE), nrow(eta))
      },
      score = function(y, eta, phi) {
        free <- expand(as.numeric(phi > floors[["gaussian"]]), eta)
        variance <- exp(2 * expand(pmax(phi, floors[["gaussian"]]), eta))
        residual <- y - eta
        list(eta = residual / variance, phi = free * (residual^2 / variance - 1))
      }),
    # The class means alone, by estimating equations that do not involve a
    # variance: the weighted means of a normal outcome without covariates.
    gaussian_means = list(
      has_phi = FALSE, phi_floor = NA_real_,
      log_density = function(y, eta, phi) {
        matrix(stats::dnorm(y, eta, 1, log = TRUE), nrow(eta))
      },
      score = function(y, eta, phi) list(eta = y - eta, phi = NULL)),
    poisson = list(
      has_phi = FALSE, phi_floor = NA_real_,
      log_density = function(y, eta, phi) {
        matrix(stats::dpois(y, exp(eta), log = TRUE), nrow(eta))
      },
      score = function(y, eta, phi) list(eta = y - exp(eta), phi = NULL)),
    negative_binomial = list(
      has_phi = TRUE, phi_floor = floors[["negative_binomial"]],
      log_density = function(y, eta, phi) {
        alpha <- exp(expand(pmax(phi, floors[["negative_binomial"]]), eta))
        .mixture_negative_binomial_log_density(y, exp(eta), alpha)
      },
      score = function(y, eta, phi) {
        mu <- exp(eta)
        held <- pmax(phi, floors[["negative_binomial"]])
        alpha <- exp(expand(held, eta))
        free <- expand(as.numeric(phi > floors[["negative_binomial"]]), eta)
        list(eta = (y - mu) / (1 + alpha * mu),
             phi = free *
               .latents_negative_binomial_dispersion_derivatives(y, mu, exp(held))$score)
      }))
}

#' The class regressions of step three, on standardized coordinates
#'
#' @param y The outcome (standardized for a normal one).
#' @param design The standardized design, intercept first.
#' @param family From `.step3_family()`.
#' @param n_classes Number of classes.
#' @param shared Whether one `phi` is shared by the classes.
#' @return A list: `n_beta`, `n_phi`, `unpack(theta)`, `log_density(theta)`
#'   and `scores(theta, weights)`, the per-unit derivatives of
#'   `sum_k weights[, k] log f_k` by `theta`, units by parameters.
#' @noRd
.step3_regression_model <- function(y, design, family, n_classes, shared) {
  p <- ncol(design)
  n_beta <- p * n_classes
  n_phi <- if (!family$has_phi) 0L else if (shared) 1L else n_classes
  unpack <- function(theta) {
    phi <- theta[n_beta + seq_len(n_phi)]
    list(beta = matrix(theta[seq_len(n_beta)], p, n_classes),
         phi = if (n_phi == 0L) numeric(0) else rep(phi, length.out = n_classes))
  }
  log_density <- function(theta) {
    parts <- unpack(theta)
    family$log_density(y, design %*% parts$beta, parts$phi)
  }
  scores <- function(theta, weights) {
    parts <- unpack(theta)
    derivative <- family$score(y, design %*% parts$beta, parts$phi)
    beta <- do.call(cbind, lapply(seq_len(n_classes), function(k) {
      design * (weights[, k] * derivative$eta[, k])
    }))
    if (n_phi == 0L) return(beta)
    phi <- weights * derivative$phi
    cbind(beta, if (shared) rowSums(phi) else phi)
  }
  list(n_beta = n_beta, n_phi = n_phi, n_classes = n_classes, unpack = unpack,
       log_density = log_density, scores = scores)
}

#' Maximise a smooth objective: BFGS, then Newton steps to the stationary point
#'
#' @param objective The function minimised.
#' @param gradient Its analytic gradient.
#' @param start The starting point.
#' @param max_iter Iterations allowed to BFGS.
#' @return A list: `par`, `value`, `converged` (the scaled gradient vanished),
#'   `hessian` at `par`, `iterations`.
#' @noRd
.step3_optimize <- function(objective, gradient, start, max_iter = 5000L) {
  scale <- rep(1, length(start))
  found <- stats::optim(start, objective, gradient, method = "BFGS",
                        control = list(maxit = max_iter, reltol = 1e-15))
  newton <- function(state, step) {
    if (isTRUE(state$done)) return(state)
    score <- gradient(state$par)
    if (max(abs(score)) < 1e-9 * (1 + abs(state$value))) {
      return(utils::modifyList(state, list(done = TRUE)))
    }
    hessian <- .multilpa_step_ml_hessian(gradient, state$par, scale)
    if (any(!is.finite(hessian)) || rcond(hessian) < .Machine$double.eps) {
      return(utils::modifyList(state, list(done = FALSE, stuck = TRUE)))
    }
    direction <- solve(hessian, score)
    candidates <- lapply(2^-(0:30), \(size) state$par - size * direction)
    values <- vapply(candidates, objective, numeric(1))
    accepted <- which(is.finite(values) & values <= state$value)[1L]
    if (is.na(accepted)) return(utils::modifyList(state, list(done = FALSE, stuck = TRUE)))
    list(par = candidates[[accepted]], value = values[accepted], done = NA)
  }
  state <- Reduce(newton, seq_len(50L),
                  init = list(par = found$par, value = found$value, done = NA))
  score <- gradient(state$par)
  list(par = state$par, value = state$value,
       converged = isTRUE(state$done) ||
         max(abs(score)) < 1e-6 * (1 + abs(state$value)),
       hessian = .multilpa_step_ml_hessian(gradient, state$par, scale),
       iterations = found$counts[["function"]])
}

#' Standardize the design and the outcome for the search
#'
#' @param design The model matrix, intercept first, in the covariates' units.
#' @param y The outcome.
#' @param family The family's name.
#' @return A list: `design` and `y` on the search coordinates, `beta_map` (the
#'   matrix taking one class's standardized coefficients to the natural ones),
#'   `beta_shift` (added to the natural intercept), `phi_shift` (added to
#'   `phi`) and `gamma_map` (for the membership logits).
#' @noRd
.step3_standardize <- function(design, y, family) {
  p <- ncol(design)
  centre <- colMeans(design[, -1L, drop = FALSE])
  spread <- sqrt(colMeans(sweep(design[, -1L, drop = FALSE], 2L, centre, "-")^2))
  # The design was checked for rank, so every covariate varies.
  standardized <- cbind(1, sweep(sweep(design[, -1L, drop = FALSE], 2L, centre, "-"),
                                 2L, spread, "/"))
  colnames(standardized) <- colnames(design)
  map <- diag(p)
  if (p > 1L) {
    map[1L, -1L] <- -centre / spread
    map[cbind(2:p, 2:p)] <- 1 / spread
  }
  gaussian <- identical(family, "gaussian")
  y_centre <- if (gaussian) mean(y) else 0
  y_scale <- if (gaussian) stats::sd(y) else 1
  list(design = standardized, y = (y - y_centre) / y_scale,
       beta_map = y_scale * map, beta_shift = y_centre, phi_shift = log(y_scale),
       gamma_map = map)
}

#' The linear map from the search coordinates to the natural parameters
#'
#' @param scaled From `.step3_standardize()`.
#' @param model From `.step3_regression_model()`.
#' @param n_gamma Number of membership logit coefficients (in front).
#' @return A list: `jacobian` and `shift`, so that the natural parameters are
#'   `jacobian %*% theta + shift`.
#' @noRd
.step3_natural_map <- function(scaled, model, n_gamma) {
  p <- nrow(scaled$beta_map)
  k <- model$n_classes
  blocks <- list(
    if (n_gamma > 0L) kronecker(diag(n_gamma / p), scaled$gamma_map),
    kronecker(diag(k), scaled$beta_map),
    if (model$n_phi > 0L) diag(model$n_phi))
  blocks <- Filter(Negate(is.null), blocks)
  sizes <- vapply(blocks, nrow, integer(1))
  jacobian <- matrix(0, sum(sizes), sum(sizes))
  ends <- cumsum(sizes)
  starts <- ends - sizes + 1L
  invisible(lapply(seq_along(blocks), function(b) {
    jacobian[starts[b]:ends[b], starts[b]:ends[b]] <<- blocks[[b]]
  }))
  shift <- numeric(sum(sizes))
  intercepts <- n_gamma + (seq_len(k) - 1L) * p + 1L
  shift[intercepts] <- scaled$beta_shift
  if (model$n_phi > 0L) shift[n_gamma + model$n_beta + seq_len(model$n_phi)] <- scaled$phi_shift
  list(jacobian = jacobian, shift = shift)
}

#' Fit the weighted class regressions of BCH, proportional or modal step three
#'
#' @param model From `.step3_regression_model()`.
#' @param scaled From `.step3_standardize()`.
#' @param weights Units by classes.
#' @param family_name The family's name.
#' @return A list: `theta`, `log_likelihood` (the weighted one), `converged`,
#'   `information` (the negative Hessian of the weighted log likelihood) and
#'   `scores` (units by parameters at the estimate).
#' @noRd
.step3_fit_weighted <- function(model, scaled, weights, family_name, start = NULL) {
  objective <- function(theta) -sum(weights * model$log_density(theta))
  gradient <- function(theta) -colSums(model$scores(theta, weights))
  begin <- function() start %||% .step3_start(model, scaled, weights, family_name)
  fitted <- if (family_name %in% c("gaussian", "gaussian_means")) {
    # Weighted least squares in each class solves the equations exactly,
    # whatever the signs of the weights.
    theta <- .step3_weighted_least_squares(scaled, weights, model$n_phi > 0L)
    list(par = theta, converged = all(is.finite(theta)),
         hessian = .multilpa_step_ml_hessian(gradient, theta, rep(1, length(theta))))
  } else if (all(weights >= 0)) {
    .step3_optimize(objective, gradient, begin())
  } else {
    # BCH weights can be negative, and a weighted log-linear likelihood with a
    # negative weight is unbounded: its maximum is at infinity, but the
    # estimating equations have the root BCH means. The root is found by
    # Newton steps on the equations from the caller's start, the
    # proportional fit.
    .step3_solve(gradient, begin())
  }
  list(theta = fitted$par, log_likelihood = -objective(fitted$par),
       converged = fitted$converged, information = fitted$hessian,
       scores = model$scores(fitted$par, weights))
}

#' Weighted least squares in each class, with the weighted residual variance
#' @param scaled From `.step3_standardize()`.
#' @param weights Units by classes.
#' @param with_variance Whether the log standard deviations follow the
#'   coefficients (a model with a `phi` for each class).
#' @return The parameters on the search coordinates: the coefficients class by
#'   class, then the log standard deviations. `latents_singular_information`
#'   when a class's weighted design is singular, `latents_inseparable_classes`
#'   when a class's weighted residual variance is not positive.
#' @noRd
.step3_weighted_least_squares <- function(scaled, weights, with_variance = TRUE) {
  crosses <- lapply(seq_len(ncol(weights)), function(k) {
    crossprod(scaled$design, scaled$design * weights[, k])
  })
  singular <- vapply(crosses, function(cross) {
    any(!is.finite(cross)) || rcond(cross) < 1e-12
  }, logical(1))
  if (any(singular)) {
    stop(errorCondition(sprintf(paste(
      "The weighted design of class %s is singular: its units do not identify",
      "every coefficient of the regression."),
      paste(which(singular), collapse = ", ")),
      class = "latents_singular_information", call = NULL))
  }
  fits <- lapply(seq_len(ncol(weights)), function(k) {
    w <- weights[, k]
    beta <- solve(crosses[[k]], crossprod(scaled$design, w * scaled$y))
    residual <- as.vector(scaled$y - scaled$design %*% beta)
    list(beta = as.vector(beta), variance = sum(w * residual^2) / sum(w))
  })
  beta <- unlist(lapply(fits, `[[`, "beta"))
  if (!with_variance) return(beta)
  variances <- vapply(fits, `[[`, numeric(1), "variance")
  if (any(!(variances > 0))) {
    stop(errorCondition(sprintf(paste(
      "The weighted residual variance of class %s is not positive: its BCH",
      "weights are too negative for a regression. The classes are poorly",
      "separated; `method = \"ml\"` keeps the variance positive."),
      paste(which(!(variances > 0)), collapse = ", ")),
      class = "latents_inseparable_classes", call = NULL))
  }
  c(beta, 0.5 * log(variances))
}

#' Solve estimating equations by Newton steps
#'
#' Each step is halved until the squared norm of the equations falls.
#' @param equations The function whose root is sought (a gradient).
#' @param start The starting point.
#' @param max_steps Most Newton steps.
#' @return A list: `par`, `converged` (the equations vanished to 1e-9 of
#'   their starting size) and `hessian` (the equations' Jacobian at `par`).
#' @noRd
.step3_solve <- function(equations, start, max_steps = 100L) {
  scale <- rep(1, length(start))
  initial <- equations(start)
  target <- 1e-10 * (1 + max(abs(initial)))
  step <- function(state, iteration) {
    if (!is.na(state$done)) return(state)
    if (max(abs(state$value)) < target) return(utils::modifyList(state, list(done = TRUE)))
    jacobian <- .multilpa_step_ml_hessian(equations, state$par, scale)
    if (any(!is.finite(jacobian)) || rcond(jacobian) < .Machine$double.eps) {
      return(utils::modifyList(state, list(done = FALSE)))
    }
    direction <- solve(jacobian, state$value)
    norm <- sum(state$value^2)
    trial <- function(size) {
      par <- state$par - size * direction
      value <- equations(par)
      list(par = par, value = value, norm = sum(value^2))
    }
    tried <- lapply(2^-(0:30), trial)
    better <- which(vapply(tried, function(t) is.finite(t$norm) && t$norm < norm,
                           logical(1)))[1L]
    if (is.na(better)) return(utils::modifyList(state, list(done = FALSE)))
    list(par = tried[[better]]$par, value = tried[[better]]$value, done = NA)
  }
  state <- Reduce(step, seq_len(max_steps),
                  init = list(par = start, value = initial, done = NA))
  converged <- max(abs(state$value)) < sqrt(target)
  list(par = state$par, converged = converged,
       hessian = .multilpa_step_ml_hessian(equations, state$par, scale))
}

#' Starting values of the class regressions from a weighted fit per class
#'
#' Least squares (normal) or a log-linear Poisson fit by `stats::glm.fit()`,
#' with the weights' positive part; a negative-binomial dispersion starts at
#' 0.1 of the squared mean.
#' @return A parameter vector on the search coordinates.
#' @noRd
.step3_start <- function(model, scaled, weights, family_name) {
  positive <- pmax(weights, 0)
  fits <- lapply(seq_len(model$n_classes), function(k) {
    if (identical(family_name, "gaussian")) {
      fit <- stats::lm.wfit(scaled$design, scaled$y, positive[, k])
      list(beta = fit$coefficients,
           phi = 0.5 * log(max(sum(positive[, k] * fit$residuals^2) / sum(positive[, k]),
                               1e-8)))
    } else {
      fit <- stats::glm.fit(scaled$design, scaled$y, positive[, k],
                            family = stats::poisson())
      # The NB2 dispersion by the moments of the Pearson residuals:
      # E (y - mu)^2 = mu + alpha mu^2.
      mu <- fit$fitted.values
      excess <- sum(positive[, k] * ((scaled$y - mu)^2 - mu)) /
        sum(positive[, k] * mu^2)
      list(beta = fit$coefficients, phi = log(min(max(excess, 0.01), 10)))
    }
  })
  beta <- vapply(fits, `[[`, numeric(ncol(scaled$design)), "beta")
  beta[!is.finite(beta)] <- 0
  phi <- vapply(fits, `[[`, numeric(1), "phi")
  c(as.vector(beta), if (model$n_phi == 1L) mean(phi) else if (model$n_phi > 1L) phi)
}

#' Fit the ML step-three model with class regressions
#'
#' @param model From `.step3_regression_model()`.
#' @param scaled From `.step3_standardize()`.
#' @param by_assigned Units by classes: `D[k, W_i]`, the probability that a
#'   unit of class k is assigned where unit i was.
#' @param sizes `NULL` when the class probabilities are a logit on the
#'   design; otherwise the fixed class shares.
#' @param starts Candidate starting values of the regression parameters.
#' @param shares The average posteriors, where the membership logits start.
#' @param family From `.step3_family()`, with its `name`.
#' @return A list as `.step3_fit_weighted()`'s, with `responsibilities`,
#'   `n_gamma`, `at_floor` (a `phi` on its floor) and `maximum` (whether the
#'   information is positive definite).
#' @noRd
.step3_fit_ml <- function(model, scaled, by_assigned, sizes, starts, shares, family) {
  k <- model$n_classes
  q <- ncol(scaled$design)
  n_gamma <- if (is.null(sizes)) q * (k - 1L) else 0L
  log_assigned <- log(by_assigned)
  prior <- function(theta) {
    if (n_gamma == 0L) return(matrix(sizes, nrow(by_assigned), k, byrow = TRUE))
    .multilpa_logit_prior(matrix(theta[seq_len(n_gamma)], q, k - 1L), scaled$design)
  }
  state <- function(theta) {
    regression <- theta[n_gamma + seq_len(length(theta) - n_gamma)]
    p_k <- prior(theta)
    joint <- log(p_k) + log_assigned + model$log_density(regression)
    largest <- apply(joint, 1L, max)
    log_marginal <- largest + log(rowSums(exp(joint - largest)))
    list(prior = p_k, regression = regression, log_likelihood = sum(log_marginal),
         responsibilities = exp(joint - log_marginal))
  }
  scores <- function(theta) {
    at <- state(theta)
    regression <- model$scores(at$regression, at$responsibilities)
    if (n_gamma == 0L) return(regression)
    residual <- (at$responsibilities - at$prior)[, seq_len(k - 1L), drop = FALSE]
    cbind(do.call(cbind, lapply(seq_len(k - 1L), function(j) scaled$design * residual[, j])),
          regression)
  }
  objective <- function(theta) {
    value <- -state(theta)$log_likelihood
    if (is.finite(value)) value else Inf
  }
  gradient <- function(theta) -colSums(scores(theta))
  # The membership logits start at the logits of the average posteriors, with
  # no slopes.
  gamma_start <- if (n_gamma == 0L) numeric(0) else {
    shares <- pmax(shares, 1e-8)
    as.vector(rbind(log(shares[-k] / shares[k]), matrix(0, q - 1L, k - 1L)))
  }
  attempts <- lapply(starts, function(start) {
    full <- c(gamma_start, start)
    if (!is.finite(objective(full))) return(NULL)
    .step3_optimize(objective, gradient, full)
  })
  attempts <- Filter(Negate(is.null), attempts)
  if (length(attempts) == 0L) {
    stop(errorCondition(paste(
      "Every start of the step-three model had an infinite log likelihood; the",
      "class regressions are not identified."),
      class = "latents_singular_information", call = NULL))
  }
  # Where each search ended: on the floor of `phi` (a class without spread,
  # or the Poisson limit of a negative binomial, where the search stops a
  # little short of the floor because the likelihood is flat), and whether
  # the stationary point is a maximum (a positive definite information).
  near <- if (identical(family$name, "negative_binomial")) log(100) else 0
  attempts <- lapply(attempts, function(attempt) {
    phi <- model$unpack(attempt$par[n_gamma + seq_len(length(attempt$par) - n_gamma)])$phi
    attempt$at_floor <- length(phi) > 0L && any(phi <= family$phi_floor + near)
    attempt$maximum <- .step3_positive_definite(attempt$hessian)
    attempt
  })
  # A normal class without spread has an unbounded likelihood, and a saddle
  # is not an estimate: neither is kept while another start ended elsewhere.
  # The Poisson limit is the maximum when the counts are not overdispersed.
  usable <- vapply(attempts, function(attempt) {
    if (attempt$at_floor) identical(family$name, "negative_binomial") else attempt$maximum
  }, logical(1))
  if (any(usable)) attempts <- attempts[usable]
  values <- vapply(attempts, `[[`, numeric(1), "value")
  # A later start replaces the first (the proportional fit, Latent GOLD's
  # start) only when it is clearly better.
  best <- which(values <= min(values) + 1e-9 * (1 + abs(min(values))))[1L]
  fitted <- attempts[[best]]
  at <- state(fitted$par)
  list(theta = fitted$par, log_likelihood = at$log_likelihood,
       converged = fitted$converged, information = fitted$hessian,
       scores = scores(fitted$par), responsibilities = at$responsibilities,
       n_gamma = n_gamma, at_floor = fitted$at_floor, maximum = fitted$maximum)
}

#' Whether a symmetric matrix is positive definite
#'
#' Judged on the matrix scaled to a unit diagonal, so the units of the
#' parameters do not decide it.
#' @param matrix A symmetric matrix (an information).
#' @return `TRUE` or `FALSE`.
#' @noRd
.step3_positive_definite <- function(matrix) {
  scale <- diag(matrix)
  if (any(!is.finite(matrix)) || any(scale <= 0)) return(FALSE)
  conditioned <- matrix / sqrt(tcrossprod(scale))
  min(eigen(conditioned, symmetric = TRUE, only.values = TRUE)$values) > 1e-10
}

#' Step three with class regressions: estimates and their covariance factor
#'
#' @param pieces The analysed units' assignments.
#' @param values The outcome, one value per unit.
#' @param design The model matrix, intercept first, one row per unit.
#' @param family `"gaussian"`, `"poisson"` or `"negative_binomial"`.
#' @param method The three-step method.
#' @param variance `"varying"` or `"equal"` (ML only; one `phi` shared).
#' @param vcov_type `"cluster"`, `"independent"` or `"observed"`.
#' @param unit_weights `NULL`, or a units-by-classes matrix multiplying the
#'   method's weights (inverse propensity weights).
#' @param by_assigned `NULL`, or the units-by-classes `D[k, W_i]` of the ML
#'   model (unit-specific errors); by default from the pooled error matrix.
#' @return A list: `estimates` (natural parameters: membership logits, then
#'   the coefficients class by class, then `phi`), `factor` (a matrix whose
#'   cross-product is their covariance), `n_gamma`, `n_beta`, `n_phi`,
#'   `terms`, `carrying` (units by classes), `log_likelihood`, `converged`.
#' @noRd
.step3_regression_fit <- function(pieces, values, design, family, method, variance,
                                  vcov_type, unit_weights = NULL, by_assigned = NULL) {
  k <- pieces$n_classes
  gaussian <- identical(family, "gaussian")
  if (gaussian && !isTRUE(stats::var(values) > 0)) {
    stop(errorCondition(
      "The outcome takes one value, so it has no distribution to estimate by class.",
      class = "latents_bad_outcome", call = NULL))
  }
  ml <- identical(method, "ml")
  scaled <- .step3_standardize(design, values, family)
  # The weighted means of a normal outcome without covariates solve equations
  # that hold no variance, and none is reported: none is estimated, so a
  # class whose BCH-weighted variance is negative still has its mean.
  shape <- if (gaussian && !ml && ncol(design) == 1L) "gaussian_means" else family
  distribution <- c(.step3_family(shape), list(name = shape))
  shared <- identical(variance, "equal")
  model <- .step3_regression_model(scaled$y, scaled$design, distribution, k, shared)
  weights_of <- function(how) {
    weights <- .multilpa_step_weights(pieces, how)
    if (!is.null(unit_weights)) weights <- weights * unit_weights
    if (any(colSums(weights) <= 0)) {
      stop(errorCondition("A class has no positive total outcome weight.",
                          class = "latents_inseparable_classes", call = NULL))
    }
    weights
  }
  weighted <- function(how, start = NULL, model) {
    weights <- weights_of(how)
    c(.step3_fit_weighted(model, scaled, weights, shape, start), list(carrying = weights))
  }
  # The BCH equations are solved from the proportional fit, which maximises a
  # weighted likelihood with positive weights.
  corrected <- function(model) {
    weighted("bch", weighted("proportional", model = model)$theta, model)
  }
  if (ml) {
    errors <- .multilpa_error_matrix(pieces)
    by_assigned <- by_assigned %||% t(errors)[pieces$modal, , drop = FALSE]
    covariates <- ncol(design) > 1L
    # The search starts from the proportional and the modal fit, and from
    # the BCH fit when the error matrix can be inverted. A start is optional:
    # one that does not exist (a class without modal units or with a singular
    # weighted design, BCH weights with a negative residual variance) is left
    # out, and the model is refused only when none is left.
    free <- if (gaussian && shared) {
      .step3_regression_model(scaled$y, scaled$design, distribution, k, shared = FALSE)
    } else model
    start_from <- function(how) {
      tryCatch({
        fit <- if (identical(how, "bch")) corrected(free) else weighted(how, model = free)
        .step3_pool_phi(fit$theta, free, model, colSums(fit$carrying))
      }, latents_inseparable_classes = function(condition) NULL,
      latents_singular_information = function(condition) NULL)
    }
    starts <- lapply(c("proportional", "modal", if (rcond(errors) > 1e-8) "bch"), start_from)
    starts <- Filter(function(start) !is.null(start) && all(is.finite(start)), starts)
    if (length(starts) == 0L) {
      stop(errorCondition(paste(
        "No weighted fit gives the step-three regression a start: every class",
        "needs units that identify its coefficients."),
        class = "latents_singular_information", call = NULL))
    }
    fit <- .step3_fit_ml(model, scaled, by_assigned,
                         sizes = if (covariates) NULL else .multilpa_step_sizes(pieces),
                         starts = starts, shares = .multilpa_step_sizes(pieces),
                         family = distribution)
    fit$carrying <- fit$responsibilities
  } else {
    fit <- if (identical(method, "bch")) corrected(model) else weighted(method, model = model)
    fit$n_gamma <- 0L
  }
  .step3_require_interior(fit, model, scaled, family, ml)
  if (!fit$converged) {
    warning(warningCondition(paste(
      "The step-three regression did not reach a stationary point, so its",
      "estimates are not a maximum."), class = "latents_unconverged", call = NULL))
  }
  map <- .step3_natural_map(scaled, model, fit$n_gamma)
  information <- fit$information
  if (any(!is.finite(information)) || rcond(information) < 1e-12) {
    stop(errorCondition(paste(
      "The information of the step-three regression is singular; its",
      "coefficients are not identified."),
      class = "latents_singular_information", call = NULL))
  }
  if (ml && !fit$maximum) {
    stop(errorCondition(paste(
      "The step-three regression ended at a stationary point that is not a",
      "maximum of its likelihood (the information is not positive definite): a",
      "saddle between classes the outcome does not tell apart, or coefficients",
      "the units do not identify. Its estimates and standard errors are not",
      "reported."),
      class = "latents_singular_information", call = NULL))
  }
  inverse <- solve(information)
  factor <- if (identical(vcov_type, "observed")) {
    root <- tryCatch(chol((inverse + t(inverse)) / 2), error = function(condition) {
      stop(errorCondition(paste(
        "The information of the step-three model is not positive definite, so",
        "its observed-information covariance does not exist."),
        class = "latents_singular_information", call = NULL))
    })
    root %*% t(map$jacobian)
  } else {
    .multilpa_step_clusters(fit$scores %*% inverse %*% t(map$jacobian), pieces, vcov_type)
  }
  # A class carried by a single independent unit has no standard error.
  thin <- .multilpa_step_thin(fit$carrying, pieces,
                              if (identical(vcov_type, "cluster")) "cluster" else "independent")
  if (any(thin)) {
    p <- ncol(design)
    columns <- unlist(lapply(which(thin), function(class) {
      c(fit$n_gamma + (class - 1L) * p + seq_len(p),
        if (model$n_phi == k) fit$n_gamma + model$n_beta + class)
    }))
    factor[, columns] <- NA_real_
  }
  if (!identical(vcov_type, "observed")) {
    unsupported <- .step3_unsupported_terms(fit$scores %*% solve(map$jacobian), pieces,
                                            vcov_type) & !is.na(colSums(factor))
    if (any(unsupported)) {
      labels <- .step3_parameter_labels(colnames(design), k, fit$n_gamma, model$n_phi)
      warning(warningCondition(sprintf(paste(
        "The scores of %s sum to zero within every %s: fewer than two of them",
        "carry %s, so %s standard error%s cannot be estimated and %s reported",
        "as NA."), paste(labels[unsupported], collapse = ", "),
        if (identical(vcov_type, "cluster")) "group" else "observation",
        if (sum(unsupported) > 1L) "these terms" else "this term",
        if (sum(unsupported) > 1L) "their" else "its",
        if (sum(unsupported) > 1L) "s" else "",
        if (sum(unsupported) > 1L) "are" else "is"),
        class = "latents_small_classes", call = NULL))
      factor[, unsupported] <- NA_real_
    }
  }
  list(estimates = as.vector(map$jacobian %*% fit$theta + map$shift), factor = factor,
       n_gamma = fit$n_gamma, n_beta = model$n_beta, n_phi = model$n_phi,
       terms = colnames(design), carrying = fit$carrying,
       # The search ran on a standardized normal outcome: its densities are
       # per standard deviation, so the log likelihood moves by n log(sd).
       log_likelihood = fit$log_likelihood - length(values) * scaled$phi_shift,
       converged = fit$converged)
}

#' Starting values of a shared `phi` from a fit with one for each class
#'
#' @param theta The parameters of the fit with a `phi` for each class.
#' @param free The model that fit used.
#' @param model The model to start.
#' @param totals The classes' total weights.
#' @return `theta` for `model`: unchanged when the two models are one, else
#'   the coefficients with the log standard deviation of the pooled variance,
#'   the classes' variances averaged by their weights; `NULL` when the pooled
#'   variance is not positive.
#' @noRd
.step3_pool_phi <- function(theta, free, model, totals) {
  if (free$n_phi == model$n_phi) return(theta)
  phi <- theta[free$n_beta + seq_len(free$n_phi)]
  pooled <- sum(totals * exp(2 * phi)) / sum(totals)
  if (!isTRUE(pooled > 0)) return(NULL)
  c(theta[seq_len(free$n_beta)], 0.5 * log(pooled))
}

#' Refuse a step-three regression on a boundary of its parameters
#'
#' An ML fit with a `phi` on its floor (a normal class without spread; a
#' negative binomial at its Poisson limit), and a count regression with a
#' class whose fitted mean is zero for every unit (a class of zero counts,
#' whose log mean runs to minus infinity), are on a boundary, where the
#' normal approximation behind a Wald standard error does not hold.
#' @param fit The fit, with `theta`, `n_gamma` and (ML) `at_floor`.
#' @param model From `.step3_regression_model()`.
#' @param scaled From `.step3_standardize()`.
#' @param family The family's name.
#' @param ml Whether the fit is the ML one.
#' @return `NULL`, invisibly, or `latents_boundary_fit`.
#' @noRd
.step3_require_interior <- function(fit, model, scaled, family, ml) {
  boundary <- function(...) {
    stop(errorCondition(paste(...), class = "latents_boundary_fit", call = NULL))
  }
  if (ml && isTRUE(fit$at_floor)) {
    if (identical(family, "gaussian")) {
      boundary("A class of the step-three regression has no residual variance left:",
               "its likelihood is unbounded there, so the class is not estimated",
               "and Wald inference is unavailable. The classes may be too many for",
               "the outcome, or `variance = \"equal\"` may identify the model.")
    }
    boundary("A negative-binomial dispersion of the step-three model is at zero, the",
             "Poisson limit: the counts are not overdispersed in that class, and Wald",
             "inference is unavailable on this boundary. Use `family = \"poisson\"`.")
  }
  if (family %in% c("poisson", "negative_binomial")) {
    regression <- fit$theta[fit$n_gamma + seq_len(length(fit$theta) - fit$n_gamma)]
    means <- exp(scaled$design %*% model$unpack(regression)$beta)
    empty <- apply(means, 2L, max) < 1e-6
    if (any(empty)) {
      boundary(sprintf("Class %s has a fitted count of zero for every unit:",
                       paste(which(empty), collapse = ", ")),
               "its log mean is at minus infinity, a boundary where Wald",
               "inference is unavailable. The class holds zero counts only.")
    }
  }
  invisible(NULL)
}

#' Which parameters have scores that vanish within every independent unit
#'
#' A sandwich sums each independent unit's scores. When a term varies in one
#' cluster only, that cluster's summed score is the whole estimating
#' equation, zero at the estimate, and every other cluster's is zero too:
#' the term's variance is then zero by construction (or borrowed from the
#' other terms), not estimated.
#' @param scores Units by parameters, the scores of the natural parameters.
#' @param pieces The analysed units.
#' @param vcov_type `"cluster"` or `"independent"`.
#' @return One logical per parameter.
#' @noRd
.step3_unsupported_terms <- function(scores, pieces, vcov_type) {
  units <- if (identical(vcov_type, "cluster")) pieces$group_index else seq_len(nrow(scores))
  summed <- abs(rowsum(scores, units, reorder = FALSE))
  mass <- colSums(abs(scores))
  mass > 0 & apply(summed, 2L, max) <= 1e-6 * mass
}

#' Names of the natural parameters of a step-three regression
#' @param terms The design's column names.
#' @param n_classes Number of classes.
#' @param n_gamma,n_phi Numbers of membership logits and of `phi`.
#' @return One label per parameter, in the order of the estimates.
#' @noRd
.step3_parameter_labels <- function(terms, n_classes, n_gamma, n_phi) {
  logits <- n_gamma %/% length(terms)
  c(sprintf("the membership logit of class %d on %s",
            rep(seq_len(logits), each = length(terms)), rep(terms, times = logits)),
    sprintf("`%s` in class %d", rep(terms, times = n_classes),
            rep(seq_len(n_classes), each = length(terms))),
    if (n_phi == 1L) "the shared variance or dispersion" else
      sprintf("the variance or dispersion of class %d", seq_len(n_phi)))
}

#' The step-three table of class regressions
#'
#' @param fitted From `.step3_regression_fit()`.
#' @param family,method,level,ci_level,contrast,adjust,vcov_type,variance As
#'   in [three_step()].
#' @param n_classes Number of classes.
#' @return The table [three_step()] returns with `covariates`, or the table of
#'   class means for a count outcome without them.
#' @noRd
.step3_regression_table <- function(fitted, family, method, level, n_classes, ci_level,
                                    contrast, adjust, vcov_type, variance) {
  p <- length(fitted$terms)
  beta_index <- fitted$n_gamma + seq_len(fitted$n_beta)
  beta <- fitted$estimates[beta_index]
  beta_factor <- fitted$factor[, beta_index, drop = FALSE]
  quantile <- stats::qnorm(1 - (1 - ci_level) / 2)
  phi_index <- fitted$n_gamma + fitted$n_beta + seq_len(fitted$n_phi)
  phi <- rep(fitted$estimates[phi_index], length.out = n_classes)
  if (p == 1L) {
    # No covariates: the class means, as the table of a numeric outcome has
    # them. A log-link mean is exp(intercept), its factor by the delta method;
    # the overall test is on the intercepts (the log means), as Latent GOLD's
    # Wald test of the class effect is.
    identity <- identical(family, "gaussian")
    means <- if (identity) beta else exp(beta)
    mean_factor <- if (identity) beta_factor else sweep(beta_factor, 2L, means, "*")
    if (identical(contrast, "overall")) {
      return(.multilpa_step_overall(beta, beta_factor, n_classes, level, method, vcov_type))
    }
    if (identical(contrast, "pairs")) {
      return(.multilpa_step_pairs(means, mean_factor, level, method, quantile, adjust,
                                  vcov_type))
    }
    errors <- sqrt(colSums(mean_factor^2))
    result <- data.frame(level = level, method = method, class = seq_len(n_classes),
                         estimate = means, standard_error = errors,
                         conf_low = means - quantile * errors,
                         conf_high = means + quantile * errors,
                         row.names = NULL, stringsAsFactors = FALSE)
    if (identical(family, "gaussian") && identical(method, "ml")) {
      result$variance <- exp(2 * phi)
    }
    if (identical(family, "negative_binomial")) result$dispersion <- exp(phi)
    result$effective_n <- if (identical(method, "ml")) colSums(fitted$carrying) else
      colSums(fitted$carrying)^2 / colSums(fitted$carrying^2)
    attr(result, "vcov_type") <- vcov_type
    attr(result, "family") <- family
    if (identical(method, "ml") && fitted$n_phi > 0L) attr(result, "variance") <- variance
    column <- .latents_column
    percent <- format(100 * ci_level)
    return(.latents_table(result, ci_level,
                          sprintf("Distal outcome by class (%s, %s, %s%% CI)", family, method,
                                  percent),
                          list(column("Class", "class", "integer"), column("Mean", "estimate"),
                               column(sprintf("%s%% CI", percent), c("conf_low", "conf_high"),
                                      "ci", "estimate"),
                               column("SE", "standard_error"),
                               column("Effective n", "effective_n"))))
  }
  classes <- rep(seq_len(n_classes), each = p)
  terms <- rep(fitted$terms, times = n_classes)
  if (identical(contrast, "overall")) {
    rows <- lapply(seq_len(p), function(term) {
      at <- (seq_len(n_classes) - 1L) * p + term
      test <- .multilpa_step_overall(beta[at], beta_factor[, at, drop = FALSE], n_classes,
                                     level, method, vcov_type)
      data.frame(level = level, method = method, term = fitted$terms[[term]],
                 statistic = test$statistic, df = test$df, p_value = test$p_value,
                 stringsAsFactors = FALSE)
    })
    result <- do.call(rbind, rows)
    attr(result, "vcov_type") <- vcov_type
    attr(result, "family") <- family
    column <- .latents_column
    return(.latents_table(result, NULL,
                          sprintf("Distal regression: each term equal across classes (%s, Wald)",
                                  method),
                          list(column("Term", "term", "label"), column("Wald", "statistic"),
                               column("df", "df", "integer"), column("p", "p_value", "p"))))
  }
  if (identical(contrast, "pairs")) {
    if (n_classes < 2L) {
      stop(errorCondition("A single class has no other class to be compared with.",
                          class = "latents_inseparable_classes", call = NULL))
    }
    pairs <- utils::combn(n_classes, 2L)
    rows <- do.call(rbind, lapply(seq_len(p), function(term) {
      upper <- (pairs[2L, ] - 1L) * p + term
      lower <- (pairs[1L, ] - 1L) * p + term
      data.frame(class = pairs[2L, ], reference_class = pairs[1L, ],
                 term = fitted$terms[[term]], estimate = beta[upper] - beta[lower],
                 standard_error = sqrt(colSums((beta_factor[, upper, drop = FALSE] -
                                                  beta_factor[, lower, drop = FALSE])^2)),
                 stringsAsFactors = FALSE)
    }))
    tested <- .step3_wald(rows$estimate, rows$standard_error, quantile)
    result <- data.frame(level = level, method = method, rows[c("class", "reference_class",
                                                                  "term", "estimate",
                                                                  "standard_error")],
                         statistic = tested$statistic, p_value = tested$p_value,
                         p_adjusted = stats::p.adjust(tested$p_value, method = adjust),
                         conf_low = tested$conf_low, conf_high = tested$conf_high,
                         row.names = NULL, stringsAsFactors = FALSE)
    attr(result, "adjust") <- adjust
    attr(result, "vcov_type") <- vcov_type
    attr(result, "family") <- family
    column <- .latents_column
    percent <- format(100 * ci_level)
    return(.latents_table(result, NULL,
                          sprintf("Distal regression: class differences (%s, %s%% CI)", method,
                                  percent),
                          list(column("Term", "term", "label"), column("Class", "class", "integer"),
                               column("vs", "reference_class", "integer"),
                               column("Difference", "estimate"),
                               column(sprintf("%s%% CI", percent), c("conf_low", "conf_high"),
                                      "ci", "estimate"),
                               column("p", "p_value", "p"),
                               column(sprintf("p (%s)", adjust), "p_adjusted", "p"))))
  }
  errors <- sqrt(colSums(beta_factor^2))
  tested <- .step3_wald(beta, errors, quantile)
  slopes <- terms != "(Intercept)"
  adjusted <- rep(NA_real_, length(beta))
  adjusted[slopes] <- stats::p.adjust(tested$p_value[slopes], method = adjust)
  result <- data.frame(level = level, method = method, class = classes, term = terms,
                       estimate = beta, standard_error = errors,
                       statistic = tested$statistic, p_value = tested$p_value,
                       p_adjusted = adjusted, conf_low = tested$conf_low,
                       conf_high = tested$conf_high, row.names = NULL,
                       stringsAsFactors = FALSE)
  if (fitted$n_phi > 0L) {
    # The residual variance (normal) or the dispersion (negative binomial) of
    # each class, by the delta method from phi; estimated, not tested.
    natural <- if (identical(family, "gaussian")) exp(2 * phi) else exp(phi)
    slope <- if (identical(family, "gaussian")) 2 * natural else natural
    phi_factor <- fitted$factor[, phi_index, drop = FALSE]
    if (fitted$n_phi == 1L) phi_factor <- phi_factor[, rep(1L, n_classes), drop = FALSE]
    phi_errors <- sqrt(colSums(sweep(phi_factor, 2L, slope, "*")^2))
    result <- rbind(result, data.frame(
      level = level, method = method, class = seq_len(n_classes),
      term = if (identical(family, "gaussian")) "residual_variance" else "dispersion",
      estimate = natural, standard_error = phi_errors, statistic = NA_real_,
      p_value = NA_real_, p_adjusted = NA_real_,
      conf_low = natural - quantile * phi_errors, conf_high = natural + quantile * phi_errors,
      row.names = NULL, stringsAsFactors = FALSE))
    result <- result[order(result$class, match(result$term, unique(result$term))), ,
                     drop = FALSE]
  }
  attr(result, "vcov_type") <- vcov_type
  attr(result, "adjust") <- adjust
  attr(result, "family") <- family
  if (identical(method, "ml") && fitted$n_phi > 0L) attr(result, "variance") <- variance
  column <- .latents_column
  percent <- format(100 * ci_level)
  .latents_table(result, ci_level,
                 sprintf("Distal regression within class (%s, %s, %s%% CI)", family, method,
                         percent),
                 list(column("Class", "class", "integer"), column("Term", "term", "label"),
                      column("Estimate", "estimate"),
                      column(sprintf("%s%% CI", percent), c("conf_low", "conf_high"), "ci",
                             "estimate"),
                      column("SE", "standard_error"), column("p", "p_value", "p")))
}

#' Wald statistics, p-values and intervals for estimates with standard errors
#' @param estimates,errors Vectors of one length.
#' @param quantile The normal quantile of the interval.
#' @return A list: `statistic`, `p_value`, `conf_low`, `conf_high`; `NA`
#'   where the error is missing or zero.
#' @noRd
.step3_wald <- function(estimates, errors, quantile) {
  valid <- is.finite(errors) & errors > 0
  statistic <- rep(NA_real_, length(estimates))
  statistic[valid] <- estimates[valid] / errors[valid]
  p_value <- rep(NA_real_, length(estimates))
  p_value[valid] <- 2 * stats::pnorm(-abs(statistic[valid]))
  list(statistic = statistic, p_value = p_value,
       conf_low = estimates - quantile * errors, conf_high = estimates + quantile * errors)
}

#' Check the arguments of a step-three regression or count outcome
#'
#' @param data,outcome,covariates,family,method,variance As given to
#'   [three_step()], `method` and `variance` matched.
#' @param categorical Whether the outcome is categorical.
#' @param known Whether the fit has known classes.
#' @param step_one The matched `step_one`.
#' @param variance_given Whether `variance` was supplied.
#' @return A list: `family` (`NA` for a categorical outcome) and `used`,
#'   whether the class-regression model is fitted.
#' @noRd
.step3_check_regression <- function(data, outcome, covariates, family, method, categorical,
                                    known, step_one, variance_given, variance,
                                    confounders = character()) {
  bad <- function(...) {
    stop(errorCondition(paste(...), class = "latents_bad_argument", call = NULL))
  }
  .latents_require(
    "`covariates` must be a character vector of distinct column names" =
      is.character(covariates) && !anyNA(covariates) && !anyDuplicated(covariates))
  .r3step_check_columns(data, covariates, "covariates")
  if (outcome %in% covariates) bad("`outcome` cannot also be one of `covariates`.")
  .latents_require(
    "`covariates` must be numeric" = all(vapply(data[covariates], is.numeric, logical(1))),
    "`covariates` must not be missing" = !anyNA(data[covariates]),
    "`covariates` must be finite" =
      all(vapply(data[covariates], function(value) all(is.finite(value)), logical(1))),
    "`confounders` must be a character vector of distinct column names" =
      is.character(confounders) && !anyNA(confounders) && !anyDuplicated(confounders))
  .r3step_check_columns(data, confounders, "confounders")
  if (outcome %in% confounders) bad("`outcome` cannot also be one of `confounders`.")
  .latents_require(
    "`confounders` must be numeric" = all(vapply(data[confounders], is.numeric, logical(1))),
    "`confounders` must not be missing" = !anyNA(data[confounders]),
    "`confounders` must be finite" =
      all(vapply(data[confounders], function(value) all(is.finite(value)), logical(1))))
  if (length(confounders) > 0L && !identical(method, "bch")) {
    bad("Inverse propensity weighting (`confounders`) is combined with the BCH",
        "correction only, as in Latent GOLD; use `method = \"bch\"`.")
  }
  counts <- c("poisson", "negative_binomial")
  if (is.null(family)) {
    family <- if (categorical) NA_character_ else "gaussian"
  } else {
    family <- .latents_match_arg(family, c("gaussian", counts), "family")
    if (categorical) {
      bad("`family` sets the distribution of a numeric outcome; a categorical outcome",
          "has a probability for each category instead.")
    }
    observed <- data[[outcome]][!is.na(data[[outcome]])]
    .latents_require("`outcome` must be finite" = all(is.finite(observed)))
    if (family %in% counts &&
        (any(observed < 0) || any(abs(observed - round(observed)) > sqrt(.Machine$double.eps)))) {
      stop(errorCondition(sprintf(
        "`family = \"%s\"` needs counts, and `%s` has negative or fractional values.",
        family, outcome), class = "latents_bad_outcome", call = NULL))
    }
  }
  used <- length(covariates) > 0L || length(confounders) > 0L ||
    (family %in% counts && identical(method, "ml"))
  if (variance_given && identical(family, "poisson")) {
    bad("`variance` sets the class variances (or dispersions) of the ML model; a",
        "Poisson outcome has its variance equal to its mean.")
  }
  if (!used) return(list(family = family, used = FALSE))
  if (categorical) {
    bad("`covariates` and `confounders` are available for a numeric outcome; a",
        "categorical outcome with them is not available yet.")
  }
  if (known) {
    stop(errorCondition(paste(
      "A regression of the outcome within class, or an ML count model, is not",
      "available for a fit with known classes."),
      class = "latents_unsupported_three_step", call = NULL))
  }
  if (identical(step_one, "estimated")) {
    stop(errorCondition(paste(
      "`step_one = \"estimated\"` is not available with `covariates` or an ML count",
      "outcome; use `step_one = \"fixed\"`."),
      class = "latents_unsupported_three_step", call = NULL))
  }
  list(family = family, used = TRUE)
}

#' Refuse a step-three covariate that helped define the classes
#' @param x The step-one fit.
#' @param covariates The covariate names.
#' @return `NULL`, invisibly, or `latents_bad_covariate`.
#' @noRd
.step3_check_covariates <- function(x, covariates) {
  reused <- intersect(covariates, .multilpa_measured_items(x))
  if (length(reused) > 0L) {
    stop(errorCondition(sprintf(
      "%s already helped define the fitted classes, so %s not an external covariate.",
      .latents_name_list(reused), if (length(reused) > 1L) "they are" else "it is"),
      class = c("multilpa_indicator_reused", "latents_bad_covariate"), call = NULL))
  }
  invisible(NULL)
}

#' Inverse propensity weights of latent class membership as the exposure
#'
#' The propensity of each class is its probability given the confounders in
#' the bias-adjusted step-three multinomial logit ([r3step()]'s model, with
#' the classification errors fixed). Under `ipw = "class"` a unit's
#' contribution to class k is weighted by `1 / e_k(z_i)` (Le, Clouth and
#' Vermunt 2025; Latent GOLD's default); under `"bray"` every class's
#' contribution is weighted by one weight, the inverse of the unit's expected
#' propensity over its posterior class probabilities, `1 / sum_k p_ik e_k(z_i)`
#' (Bray et al. 2019; Latent GOLD's `bray`, to which it agrees to the printed
#' four decimals).
#' @param pieces The classified units.
#' @param confounding The confounders' design, intercept first.
#' @param ipw `"class"` or `"bray"`.
#' @return Units by classes.
#' @noRd
.step3_ipw_weights <- function(pieces, confounding, ipw) {
  .r3step_require_classes(pieces)
  errors <- .multilpa_error_matrix(pieces)
  propensity <- .r3step_pooled(pieces, confounding, t(errors)[pieces$modal, , drop = FALSE],
                               "observed")$prior
  if (identical(ipw, "class")) return(1 / propensity)
  single <- 1 / rowSums(pieces$posteriors * propensity)
  matrix(single, length(single), pieces$n_classes)
}

#' Check a Lanza-Tran-Bray step three
#'
#' The fit must hold the outcome as a covariate of class membership at the
#' individual level: a numeric outcome under its own name, a categorical one
#' as the indicator columns of its categories (checked on the units by
#' `.step3_lanza_categorical()`). The method takes no step-three covariates,
#' confounders or family.
#' @param x The fit.
#' @param outcome The outcome's name.
#' @param categorical Whether the outcome is categorical.
#' @param level,step_one,covariates,confounders,family As given to
#'   [three_step()].
#' @return `NULL`, invisibly; `latents_bad_argument` otherwise.
#' @noRd
.step3_check_lanza <- function(x, outcome, categorical, level, step_one, covariates,
                               confounders, family) {
  bad <- function(...) {
    stop(errorCondition(paste(...), class = "latents_bad_argument", call = NULL))
  }
  if (categorical) {
    if (!inherits(x, "multilpa_covariates") || length(x$profile_covariates) == 0L) {
      bad(sprintf(paste(
        "`method = \"lanza\"` reads the class probabilities of a categorical",
        "outcome from a step-one fit that has its categories as the covariates",
        "of class membership; refit with `profile_covariates` naming a 0/1",
        "column for every category of `%s` but one (Lanza, Tran and Bray 2013)."),
        outcome))
    }
  } else if (!inherits(x, "multilpa_covariates") || !outcome %in% x$profile_covariates) {
    bad(sprintf(paste(
      "`method = \"lanza\"` reads the outcome's class means from a step-one fit",
      "that has it as a covariate of class membership; refit with",
      "`profile_covariates = \"%s\"` (Lanza, Tran and Bray 2013)."), outcome))
  }
  if (!identical(level, "individuals") || !identical(step_one, "fixed") ||
      length(covariates) > 0L || length(confounders) > 0L || !is.null(family)) {
    bad("`method = \"lanza\"` takes `level = \"individuals\"`, `step_one =",
        "\"fixed\"` and no `covariates`, `confounders` or `family`.")
  }
  invisible(NULL)
}

#' The Lanza-Tran-Bray class probabilities of a categorical outcome
#'
#' Mplus's former `AUXILIARY = (DCAT)`. The step-one model has the indicator
#' columns of the outcome's categories as its only covariates of class
#' membership, so it holds `P(class | category)` without restriction; with
#' the sample shares of the categories Bayes' theorem gives
#'
#'   P(category j | class k) = p_j pi_jk / sum_j' p_j' pi_j'k.
#'
#' At the maximum `pi_jk` is the mean posterior probability of class `k`
#' among the units of category `j` (the score equation of a saturated
#' membership regression), so the estimate is the posterior-weighted share of
#' the category in the class. Its covariance is the delta method on the
#' formula above (Asparouhov and Muthen 2014): the membership coefficients
#' carry the sandwich covariance of the step-one fit (`vcov(vcov_type =
#' "robust")`, Mplus's MLR), the shares `p` that of a multinomial sample, and the two are independent because the joint model
#' of outcome and class is saturated.
#' @param x The step-one fit.
#' @param pieces The classified units.
#' @param codes The outcome's category codes, one per unit.
#' @param categories The category labels.
#' @param outcome The outcome's name, for messages.
#' @return A list for `.multilpa_three_step_categorical(given = )`:
#'   `probabilities` (classes by categories), `clustered` (a root of the
#'   covariance of the probabilities laid out class by class) and
#'   `effective_n`.
#' @noRd
.step3_lanza_categorical <- function(x, pieces, codes, categories, outcome) {
  bad <- function(...) {
    stop(errorCondition(paste(...), class = "latents_bad_argument", call = NULL))
  }
  if (x$n_group_classes > 1L || length(x$group_covariates) > 0L) {
    bad("`method = \"lanza\"` with a categorical outcome takes a step-one fit",
        "with one group class and no group covariates.")
  }
  if (!is.null(pieces$step_one)) {
    bad(sprintf(paste(
      "`method = \"lanza\"` needs `%s` for every unit of step one, whose",
      "membership model it was a covariate of; `missing = \"exclude\"` does",
      "not apply."), outcome))
  }
  n_categories <- length(categories)
  n_classes <- pieces$n_classes
  design <- cbind(1, as.matrix(
    .multilpa_membership_covariate_frame(x)[pieces$kept, , drop = FALSE]))
  first <- match(seq_len(n_categories), codes)
  by_category <- design[first, , drop = FALSE]
  # A full coding of the categories: constant within a category, and the
  # intercept and the covariates tell every category apart and nothing more.
  saturated <- ncol(design) == n_categories &&
    isTRUE(all.equal(design, by_category[codes, , drop = FALSE],
                     check.attributes = FALSE)) &&
    qr(by_category)$rank == n_categories
  if (!saturated) {
    bad(sprintf(paste(
      "`method = \"lanza\"` with a categorical outcome needs a step-one fit",
      "whose `profile_covariates` are a full coding of the categories of `%s`",
      "and nothing else: a 0/1 column for each of its %d categories but one.",
      "This fit has %d membership covariate%s%s."), outcome, n_categories,
      ncol(design) - 1L, if (ncol(design) == 2L) "" else "s",
      if (ncol(design) == n_categories) ", which do not code the categories" else ""))
  }
  indicators <- outer(codes, seq_len(n_categories), "==") * 1
  posteriors <- pieces$posteriors
  counts <- crossprod(indicators, posteriors)
  sizes <- colSums(posteriors)
  # Categories by classes: P(category | class), P(class | category), and the
  # sample shares of the categories.
  shares <- sweep(counts, 2L, sizes, "/")
  prior <- counts / rowSums(counts)
  marginal <- rowSums(counts) / sum(counts)
  terms <- rownames(x$profile_coefficients)
  free <- colnames(x$profile_coefficients)
  names <- .multilpa_parameter_names(data.frame(
    level = "profile", parameter = "coefficient", outcome = rep(free, each = length(terms)),
    term = rep(terms, times = length(free)), stringsAsFactors = FALSE))
  coefficient_covariance <- tryCatch(
    stats::vcov(x, vcov_type = "robust")[names, names, drop = FALSE],
    error = function(condition) {
      warning(warningCondition(sprintf(paste(
        "The covariance of the step-one membership coefficients is unavailable",
        "(%s), so the class probabilities of `%s` are reported without standard",
        "errors, intervals or tests."), conditionMessage(condition), outcome),
        class = "latents_boundary", call = NULL))
      NULL
    })
  clustered <- if (is.null(coefficient_covariance)) {
    matrix(NA_real_, n_classes * n_categories, n_classes * n_categories)
  } else {
    share_covariance <- (diag(marginal, n_categories) - tcrossprod(marginal)) / sum(counts)
    # d P(j | k) / d pi_j'k = (p_j' / s_k) (1[j = j'] - P(j | k)) and
    # d P(j | k) / d p_j' = (pi_j'k / s_k) (1[j = j'] - P(j | k)), with
    # s_k = sum_j p_j pi_jk; d pi_j'k / d eta_j'l = pi_j'k (1[k = l] - pi_j'l)
    # for the logit eta_j'l of class l against the last class in category j'.
    jacobians <- lapply(seq_len(n_classes), function(class) {
      centring <- diag(n_categories) - matrix(shares[, class], n_categories, n_categories)
      total <- sum(marginal * prior[, class])
      on_prior <- do.call(cbind, lapply(seq_along(free), function(other) {
        (prior[, class] * ((class == other) - prior[, other])) * by_category
      }))
      list(coefficients = centring %*% (marginal / total * on_prior),
           shares = centring %*% diag(prior[, class] / total, n_categories))
    })
    on_coefficients <- do.call(rbind, lapply(jacobians, `[[`, "coefficients"))
    on_shares <- do.call(rbind, lapply(jacobians, `[[`, "shares"))
    covariance <- on_coefficients %*% coefficient_covariance %*% t(on_coefficients) +
      on_shares %*% share_covariance %*% t(on_shares)
    t(.multilpa_covariance_root(covariance))
  }
  list(probabilities = t(shares), clustered = clustered,
       effective_n = sizes^2 / colSums(posteriors^2))
}
