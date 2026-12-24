# Growth mixtures of a curvilinear outcome: mixture_regression(random = ,
# link = "beta" or "splines"). The latent process mixed model of Proust-Lima,
# Philipps and Liquet (2017): a monotone transformation H of the outcome, with
# its own parameters, follows the Gaussian growth mixture,
#   H(y_ij; eta) = x_ij' beta_k + z_ij' b_i + e_ij,
# so the likelihood is that growth mixture's at the transformed outcome times
# the Jacobian of the transformation, prod_ij H'(y_ij; eta).
#
# The transformation is normalized instead of the growth model (lcmm fixes
# the first class's intercept at 0 and the residual standard deviation at 1
# and lets H have a location and a scale): H rises from 0 to 1 over the
# outcome's range (the beta one over the widened range), and every class
# keeps its intercept and the model its residual variance. The two are the same model; with `variance = "equal"`
# the maximum of the likelihood is lcmm's.
#
#   "beta"     H(y) = pbeta((y - lower) / (upper - lower); a, b): two
#              parameters, log a and log b. The range is widened by a margin
#              at each end (lcmm's epsY), so the density stays finite there.
#   "splines"  H(y) = sum_l w_l I_l(y), I_l the integrals of the quadratic
#              M-splines on the knots (Ramsay 1988), w a softmax: n free
#              parameters for n knots (n + 1 weights that add up to one).

#' The link a call asks for, when it is a transformation of the outcome
#'
#' `"beta"`, `"splines"` (five equidistant knots, as in lcmm) or lcmm's
#' `"<n>-equi-splines"` and `"<n>-quant-splines"` (n knots, the inner ones
#' equidistant or at the quantiles of the outcome).
#' @param link The `link` argument as given.
#' @param given Whether the caller gave it.
#' @return `NULL` for the links of a categorical outcome, or a list with
#'   `type`, and for splines `n_knots` and `placement`.
#' @noRd
.glink_parse <- function(link, given) {
  if (!given || !is.character(link) || length(link) != 1L || is.na(link)) return(NULL)
  named <- c("logit", "probit", "beta", "splines")
  matched <- named[pmatch(link, named)]
  if (identical(matched, "beta")) return(list(type = "beta", label = "beta"))
  if (identical(matched, "splines")) {
    return(list(type = "splines", n_knots = 5L, placement = "equi",
                label = "5-equi-splines"))
  }
  parts <- regmatches(link, regexec("^([0-9]+)-(equi|quant)-splines$", link))[[1L]]
  if (length(parts) != 3L) return(NULL)
  n_knots <- as.integer(parts[[2L]])
  if (is.na(n_knots) || n_knots < 2L) {
    stop(errorCondition(sprintf(paste(
      "`link = \"%s\"`: a spline transformation needs at least 2 knots (the",
      "ends of the outcome's range)."), link),
      class = "latents_bad_argument", call = NULL))
  }
  list(type = "splines", n_knots = n_knots, placement = parts[[3L]], label = link)
}

#' Refuse a transformed outcome where the model does not define it
#' @param link The parsed link, or `NULL`.
#' @param supported A named logical vector: what the model needs, and whether
#'   the call has it.
#' @return `NULL`, invisibly; raises `latents_bad_argument` otherwise.
#' @noRd
.glink_check_arguments <- function(link, supported) {
  if (is.null(link) || all(supported)) return(invisible(NULL))
  stop(errorCondition(sprintf(paste(
    "`link = \"%s\"` transforms the outcome of a Gaussian growth mixture: it",
    "needs %s."), link$label, paste(names(supported)[!supported], collapse = "; ")),
    class = "latents_bad_argument", call = NULL))
}

#' The fixed part of a transformation: the outcome's range and the knots
#' @param link The parsed link.
#' @param y The outcome on the fitted rows.
#' @return `link` with `range`, `n_parameters`, `names`, and `lower`, `upper`
#'   and `margin` (beta) or `knots` (splines).
#' @noRd
.glink_basis <- function(link, y) {
  low <- min(y)
  high <- max(y)
  if (!is.finite(low) || !is.finite(high) || high <= low) {
    stop(errorCondition(
      "A transformed outcome needs finite values that are not all the same.",
      class = "latents_bad_data", call = NULL))
  }
  link$range <- c(low, high)
  if (identical(link$type, "beta")) {
    # Half the smallest distance between two values (0.5 for whole scores, as
    # lcmm's epsY), and at least a 200th of the range for a continuous outcome.
    link$margin <- max(min(diff(sort(unique(y)))) / 2, (high - low) / 200)
    link$lower <- low - link$margin
    link$upper <- high + link$margin
    link$n_parameters <- 2L
    link$names <- c("link.log_shape1", "link.log_shape2")
    return(link)
  }
  n_knots <- link$n_knots
  inner <- if (n_knots == 2L) numeric() else if (identical(link$placement, "equi")) {
    seq(low, high, length.out = n_knots)[-c(1L, n_knots)]
  } else {
    unname(stats::quantile(y, probs = seq_len(n_knots - 2L) / (n_knots - 1L)))
  }
  knots <- c(low, inner, high)
  if (any(diff(knots) <= 0)) {
    stop(errorCondition(sprintf(paste(
      "`link = \"%s\"`: the quantiles of the outcome give knots that coincide",
      "(%s); use fewer knots or equidistant ones."), link$label,
      paste(format(knots), collapse = ", ")),
      class = "latents_bad_data", call = NULL))
  }
  link$knots <- knots
  link$n_parameters <- n_knots
  link$names <- sprintf("link.spline_%d", seq_len(n_knots))
  link
}

#' The spline designs of a transformation at given outcome values
#'
#' The integral of the l-th quadratic M-spline is the sum of the cubic
#' B-splines after the l-th (de Boor 2001, ch. X), so the I-splines and their
#' derivatives are column sums of one B-spline design.
#' @param link The link with its knots.
#' @param y Outcome values within the range.
#' @return `NULL` for the beta link; else a list with `value` and `slope`,
#'   rows by n + 1 basis functions.
#' @noRd
.glink_designs <- function(link, y) {
  if (!identical(link$type, "splines")) return(NULL)
  n_knots <- length(link$knots)
  full <- c(rep(link$knots[[1L]], 3L), link$knots, rep(link$knots[[n_knots]], 3L))
  after <- outer(seq_len(n_knots + 2L), seq_len(n_knots + 1L), ">") * 1
  list(value = splines::splineDesign(full, y, ord = 4L) %*% after,
       slope = splines::splineDesign(full, y, ord = 4L, derivs = 1L) %*% after)
}

#' Refuse outcome values a fitted transformation is not defined on
#' @param link The fitted link.
#' @param y Outcome values.
#' @return `NULL`, invisibly; raises `latents_bad_data` otherwise.
#' @noRd
.glink_check_range <- function(link, y) {
  if (all(is.finite(y)) && all(y >= link$range[[1L]]) && all(y <= link$range[[2L]])) {
    return(invisible(NULL))
  }
  stop(errorCondition(sprintf(paste(
    "The transformation was estimated on outcomes from %s to %s; it is not",
    "defined for the values outside that range in the new data."),
    format(link$range[[1L]]), format(link$range[[2L]])),
    class = "latents_bad_data", call = NULL))
}

#' The spline weights of a parameter vector (a softmax, the last at zero)
#' @noRd
.glink_weights <- function(eta) {
  raw <- c(eta, 0)
  weights <- exp(raw - max(raw))
  weights / sum(weights)
}

#' The parameters at which the transformation is linear
#'
#' The beta distribution function with both shapes one, and the weights that
#' are the differences of the Greville abscissae: the model then starts as
#' the linear growth mixture of the outcome scaled to the unit interval.
#' @param link The link with its basis.
#' @return The named parameter vector.
#' @noRd
.glink_linear_start <- function(link) {
  if (identical(link$type, "beta")) return(stats::setNames(c(0, 0), link$names))
  n_knots <- length(link$knots)
  full <- c(rep(link$knots[[1L]], 3L), link$knots, rep(link$knots[[n_knots]], 3L))
  greville <- vapply(seq_len(n_knots + 2L), function(m) mean(full[m + seq_len(3L)]),
                     numeric(1))
  weights <- diff(greville) / (link$range[[2L]] - link$range[[1L]])
  stats::setNames(log(weights[-length(weights)] / weights[[length(weights)]]),
                  link$names)
}

#' A transformation and its derivatives at outcome values
#'
#' @param link The link with its basis.
#' @param eta Its parameters.
#' @param y Outcome values within the range.
#' @param designs The spline designs at `y`, when already made.
#' @return A list with `value` (H), `slope` (dH/dy), and the derivatives by
#'   the parameters, rows by parameters: `d_value` (of H) and `d_log_slope`
#'   (of log dH/dy).
#' @noRd
.glink_transform <- function(link, eta, y, designs = NULL) {
  if (identical(link$type, "beta")) {
    shapes <- exp(unname(eta))
    width <- link$upper - link$lower
    u <- (y - link$lower) / width
    total <- digamma(sum(shapes))
    # The distribution function has no closed derivative by its shapes: a
    # central difference on the log shapes, accurate to about 1e-10.
    step <- 1e-5
    by_shape <- function(up, down) {
      (stats::pbeta(u, up[[1L]], up[[2L]]) - stats::pbeta(u, down[[1L]], down[[2L]])) /
        (2 * step)
    }
    return(list(
      value = stats::pbeta(u, shapes[[1L]], shapes[[2L]]),
      slope = stats::dbeta(u, shapes[[1L]], shapes[[2L]]) / width,
      d_value = cbind(by_shape(shapes * exp(c(step, 0)), shapes * exp(c(-step, 0))),
                      by_shape(shapes * exp(c(0, step)), shapes * exp(c(0, -step)))),
      d_log_slope = cbind(shapes[[1L]] * (log(u) - digamma(shapes[[1L]]) + total),
                          shapes[[2L]] * (log1p(-u) - digamma(shapes[[2L]]) + total))))
  }
  designs <- designs %||% .glink_designs(link, y)
  weights <- .glink_weights(eta)
  value <- drop(designs$value %*% weights)
  slope <- drop(designs$slope %*% weights)
  free <- seq_along(eta)
  list(value = value, slope = slope,
       d_value = t(t(designs$value[, free, drop = FALSE] - value) * weights[free]),
       d_log_slope = t(t(designs$slope[, free, drop = FALSE] - slope) * weights[free]) /
         slope)
}

#' Outcome values of transformed values (the inverse transformation)
#'
#' Transformed values below 0 or above 1 are the ends of the outcome's range,
#' where the fitted outcome stops. The spline inverse is read off a grid of
#' 2001 points and refined by two Newton steps.
#' @param link The fitted link, with `eta`.
#' @param value Values on the transformed scale.
#' @return Outcome values within the range.
#' @noRd
.glink_inverse <- function(link, value) {
  low <- link$range[[1L]]
  high <- link$range[[2L]]
  clamp <- function(y) pmin(pmax(y, low), high)
  if (identical(link$type, "beta")) {
    shapes <- exp(unname(link$eta))
    return(clamp(link$lower + (link$upper - link$lower) *
                   stats::qbeta(pmin(pmax(value, 0), 1), shapes[[1L]], shapes[[2L]])))
  }
  grid <- seq(low, high, length.out = 2001L)
  on_grid <- .glink_transform(link, link$eta, grid)$value
  first <- stats::approx(on_grid, grid, xout = pmin(pmax(value, 0), 1),
                         ties = "ordered", rule = 2)$y
  refine <- function(y) {
    at <- .glink_transform(link, link$eta, y)
    clamp(ifelse(at$slope > 0, y - (at$value - pmin(pmax(value, 0), 1)) / at$slope, y))
  }
  refine(refine(first))
}

#' Growth statistics with the outcome replaced
#'
#' Only the cross-products with the outcome change with the transformation.
#' @param stats The statistics of the specification.
#' @param spec The specification.
#' @param y The transformed outcome.
#' @return `stats` for that outcome.
#' @noRd
.glink_statistics <- function(stats, spec, y) {
  y <- y - spec$offset
  person <- spec$group_index
  stats$raw$y <- y
  stats$yy <- as.vector(rowsum(y^2, person, reorder = TRUE))
  stats$xy <- unname(rowsum(stats$raw$design * y, person, reorder = TRUE))
  stats$zy <- unname(rowsum(stats$raw$random * y, person, reorder = TRUE))
  stats
}

#' The growth mixture at one value of the transformation's parameters
#' @param core A list with `spec`, `stats`, `link`, `y` (the outcome) and
#'   `designs`.
#' @param params Growth parameters.
#' @param eta Link parameters.
#' @return A list with the transformed `spec` and `stats`, the `expectation`,
#'   the transformation (`transformed`) and the `log_likelihood` of the
#'   outcome, Jacobian included.
#' @noRd
.glink_state <- function(core, params, eta) {
  transformed <- .glink_transform(core$link, eta, core$y, core$designs)
  spec <- core$spec
  spec$y <- transformed$value
  stats <- .glink_statistics(core$stats, spec, transformed$value)
  expectation <- .growth_expectation(spec, stats, params)
  list(spec = spec, stats = stats, expectation = expectation, transformed = transformed,
       jacobian = sum(log(transformed$slope)),
       log_likelihood = expectation$log_likelihood + sum(log(transformed$slope)))
}

#' Per-person scores of the growth and the link parameters
#'
#' The growth block is the growth mixture's at the transformed outcome. For
#' the link, with V the marginal covariance in class k,
#'   d l_i / d eta = sum_j (-g_ij dH_ij/d eta + d log H'_ij / d eta),
#'   g_i = sum_k tau_ik V^-1 (H_i - X beta_k) = sum_k tau_ik (r - Z m_k) / sigma_k^2.
#' @param state Output of `.glink_state()`.
#' @param params The growth parameters it was made at.
#' @param names_link Names of the link parameters.
#' @return A persons-by-parameters matrix, growth parameters first.
#' @noRd
.glink_scores <- function(state, params, names_link) {
  spec <- state$spec
  growth <- .growth_scores(spec, state$stats, params, state$expectation)
  person <- spec$group_index
  design <- cbind(spec$x, spec$z)
  posterior <- state$expectation$posterior
  pull <- Reduce(`+`, lapply(seq_len(spec$n_classes), function(k) {
    fitted <- drop(design %*% .growth_coefficients(params, k)) + spec$offset +
      rowSums(spec$random_design * state$expectation$means[[k]][person, , drop = FALSE])
    posterior[person, k] * (spec$y - fitted) / params$sigma2[k]
  }))
  link <- rowsum(state$transformed$d_log_slope - pull * state$transformed$d_value,
                 person, reorder = TRUE)
  scores <- cbind(growth, unname(link))
  colnames(scores) <- c(colnames(growth), names_link)
  scores
}

#' Value, scores and bounds of the joint likelihood on the estimation scale
#'
#' The estimation vector is the growth mixture's (`.growth_pack()`) followed
#' by the link parameters. Variances keep their floors; the link parameters
#' stay within 15 of zero (a spline weight of 3e-7 of another, a beta shape
#' of 3e-7 or 3e6), where the likelihood no longer changes.
#' @param core The fixed part (see `.glink_state()`).
#' @param template A growth parameter list of the right shapes.
#' @return A list of functions `split`, `value` (the log likelihood), `scores`
#'   and `held`, and the bounds `lower` and `upper`.
#' @noRd
.glink_problem <- function(core, template) {
  names_growth <- .growth_names(core$spec)
  n_growth <- length(names_growth)
  split <- function(v) {
    list(params = .growth_unpack(core$spec, v[seq_len(n_growth)], template),
         eta = v[-seq_len(n_growth)])
  }
  lower <- rep(-Inf, n_growth)
  floors <- startsWith(names_growth, "log_sigma.") |
    startsWith(names_growth, "random.log_cholesky.")
  lower[floors] <- 0.5 * log(core$spec$min_variance)
  lower <- c(lower, rep(-15, core$link$n_parameters))
  upper <- c(rep(Inf, n_growth), rep(15, core$link$n_parameters))
  inside <- function(v) all(v >= lower - 1e-12) && all(v <= upper + 1e-12)
  # The value and the scores of one point share its E-step.
  last <- NULL
  state_at <- function(v) {
    if (is.null(last) || !identical(last$v, v)) {
      at <- split(v)
      last <<- list(v = v, params = at$params,
                    state = .glink_state(core, at$params, at$eta))
    }
    last
  }
  list(split = split, lower = lower, upper = upper,
       names = c(names_growth, core$link$names),
       value = function(v) if (inside(v)) state_at(v)$state$log_likelihood else -Inf,
       scores = function(v) {
         at <- state_at(v)
         .glink_scores(at$state, at$params, core$link$names)
       },
       held = function(v) v <= lower + 1e-8 | v >= upper - 1e-8)
}

#' Maximize the joint likelihood from a point
#'
#' L-BFGS-B on the analytic gradient, then Newton steps on the Jacobian of
#' the score, as every growth fit ends.
#' @param core The fixed part.
#' @param params Starting growth parameters.
#' @param eta Starting link parameters.
#' @param tol The fit's tolerance.
#' @return A list with `params`, `eta`, `log_likelihood`, `converged`,
#'   `max_score` and `held` (names of the coordinates on a bound).
#' @noRd
.glink_maximize <- function(core, params, eta, tol) {
  problem <- .glink_problem(core, params)
  start <- stats::setNames(c(.growth_pack(core$spec, params), eta), problem$names)
  finish <- .latents_quasi_newton(
    start, problem$lower, function(v) -problem$value(v),
    function(v) -colSums(problem$scores(v)), tol,
    list(maxit = 2000L, factr = 10, pgtol = 0), scale = core$spec$n,
    upper = problem$upper)
  polished <- .latents_newton_finish(
    stats::setNames(finish$par, problem$names), problem$value, problem$scores,
    problem$held, lower = problem$lower, upper = problem$upper)
  at <- problem$split(polished$theta)
  list(params = at$params, eta = stats::setNames(at$eta, core$link$names),
       log_likelihood = polished$value,
       # At the maximum when the largest free score is small against the
       # number of observed values, the scale of the stopping rule.
       converged = isTRUE(finish$converged) || polished$max_score <= 1e-4,
       max_score = polished$max_score,
       held = problem$names[polished$held])
}

#' Fit a growth mixture of a transformed outcome
#'
#' The search of the linear growth mixture places the classes at the linear
#' transformation; the joint likelihood is maximized from there. The search
#' is then repeated at the estimated transformation, and where it finds a
#' higher likelihood the joint maximization starts again from it.
#'
#' @param spec The growth specification of the outcome in its own units.
#' @param link The parsed link.
#' @param search A function of a specification returning the growth fit of
#'   its outcome (starts, selection, class order), without inference.
#' @param tol The fit's tolerance.
#' @param min_variance The relative variance floor.
#' @return A `latents_growth_mixture` fit of the transformed outcome with
#'   `link`, classed `latents_growth_link` first.
#' @noRd
.glink_fit <- function(spec, link, search, tol, min_variance) {
  link <- .glink_basis(link, spec$y)
  core <- list(spec = spec, link = link, y = spec$y,
               designs = .glink_designs(link, spec$y))
  at <- function(eta) {
    transformed <- .glink_transform(link, eta, core$y, core$designs)
    placed <- spec
    placed$y <- transformed$value
    # The floor is a share of the transformed outcome's variance.
    placed$min_variance <- min_variance * max(.mixture_gaussian_reference(
      placed$y, placed$offset, cbind(placed$x, placed$z)), .Machine$double.xmin)
    list(spec = placed, jacobian = sum(log(transformed$slope)))
  }
  eta <- .glink_linear_start(link)
  linear <- at(eta)
  first <- search(linear$spec)
  core$spec <- linear$spec
  core$stats <- first$stats
  best <- .glink_maximize(core, first$params, eta, tol)
  searched <- first
  # One more search, at the estimated transformation: a class structure the
  # linear outcome hides can then start the joint maximization again.
  placed <- at(best$eta)
  again <- search(placed$spec)
  tie <- tol * max(1, spec$n)
  if (again$log_likelihood + placed$jacobian > best$log_likelihood + tie) {
    candidate <- .glink_maximize(core, again$params, best$eta, tol)
    if (candidate$log_likelihood > best$log_likelihood) {
      best <- candidate
      searched <- again
    }
  }
  .glink_assemble(core, best, searched, first, linear$jacobian)
}

#' Assemble the fit of a transformed outcome
#' @param core The fixed part.
#' @param best The maximization kept.
#' @param searched The growth fit whose search started it.
#' @param first The growth fit at the linear transformation.
#' @param linear_jacobian The log Jacobian of the linear transformation.
#' @return The fit.
#' @noRd
.glink_assemble <- function(core, best, searched, first, linear_jacobian) {
  state <- .glink_state(core, best$params, best$eta)
  params <- .growth_order_classes(state$spec, best$params, state$expectation)
  state <- .glink_state(core, params, best$eta)
  link <- core$link
  link$eta <- best$eta
  link$outcome <- core$y
  link$jacobian <- state$jacobian
  link$held <- intersect(best$held, link$names)
  link$linear_log_likelihood <- first$log_likelihood + linear_jacobian
  fit <- searched
  fit$spec <- state$spec
  fit$stats <- state$stats
  fit$params <- params
  fit$expectation <- state$expectation
  fit$log_likelihood <- state$log_likelihood
  fit$n_parameters <- .growth_count_parameters(state$spec) + link$n_parameters
  fit$converged <- isTRUE(best$converged)
  fit$history <- c(link$linear_log_likelihood, state$log_likelihood)
  # The starts are those of the search; their values are of the outcome
  # under the transformation they were searched at.
  fit$starts$log_likelihood <- fit$starts$log_likelihood +
    (state$log_likelihood - searched$log_likelihood)
  degenerate <- .growth_degenerate_covariances(state$spec, params)
  fit$degenerate_classes <- degenerate
  fit$random_boundary <- length(degenerate) > 0L
  # The fit is kept in the coordinates it was maximized in.
  fit$standard <- NULL
  fit$link <- link
  class(fit) <- c("latents_growth_link", "latents_growth_mixture")
  fit
}

#' The fixed part of a fitted transformed growth mixture
#' @param fit A fit with `link`.
#' @return The `core` list of `.glink_state()`.
#' @noRd
.glink_core <- function(fit) {
  list(spec = fit$spec, stats = fit$stats, link = fit$link, y = fit$link$outcome,
       designs = .glink_designs(fit$link, fit$link$outcome))
}

#' Covariance of the estimates of a transformed growth mixture
#'
#' The observed information is the Jacobian of the analytic total score of
#' the growth and link parameters together; the growth parameters' covariance
#' is their block of its inverse, so it carries the estimation of the
#' transformation. A link parameter on its bound is held and has no variance.
#' @param fit A fit with `link`.
#' @param vcov_type `"observed"`, `"robust"` or `"opg"`.
#' @return As `.growth_inference()`, with `link`: the link parameters'
#'   `theta` and `vcov`, and the whole covariance (`joint`).
#' @noRd
.glink_inference <- function(fit, vcov_type) {
  core <- .glink_core(fit)
  problem <- .glink_problem(core, fit$params)
  theta <- stats::setNames(c(.growth_pack(fit$spec, fit$params), fit$link$eta),
                           problem$names)
  scores <- problem$scores(theta)
  n_units <- nrow(scores)
  if (identical(vcov_type, "robust")) {
    .multilpa_require_clusters(n_units, length(theta), "A robust growth covariance",
                               unit = "independent units")
    .inference_require_rank(
      scores, "The unit scores are rank deficient; robust inference is unavailable.")
  }
  information <- if (identical(vcov_type, "opg")) crossprod(scores) else
    .inference_score_information(function(v) colSums(problem$scores(v)), theta, 1e-3,
                                 scheme = "central", h_rule = "scaled",
                                 scale = 1 / sqrt(colSums(scores^2)))
  dimnames(information) <- list(names(theta), names(theta))
  free <- !names(theta) %in% fit$link$held
  joint <- matrix(0, length(theta), length(theta), dimnames = dimnames(information))
  joint[free, free] <- .mixture_invert(information[free, free, drop = FALSE])
  if (identical(vcov_type, "robust")) {
    joint[free, free] <- .inference_sandwich(
      joint[free, free, drop = FALSE], crossprod(scores[, free, drop = FALSE]), n_units)
  }
  growth <- seq_len(length(theta) - fit$link$n_parameters)
  link_vcov <- joint[-growth, -growth, drop = FALSE]
  link_vcov[fit$link$held, ] <- NA_real_
  link_vcov[, fit$link$held] <- NA_real_
  # The growth parameters' information with the link profiled out (the Schur
  # complement of the free link parameters' block).
  link_free <- which(free)[which(free) > length(growth)]
  across <- information[growth, link_free, drop = FALSE]
  profiled <- information[growth, growth, drop = FALSE] - if (length(link_free)) {
    tryCatch(across %*% solve(information[link_free, link_free, drop = FALSE], t(across)),
             error = function(condition) NA_real_)
  } else 0
  list(theta = theta[growth], vcov = joint[growth, growth, drop = FALSE],
       vcov_type = vcov_type, information = profiled,
       score_norm = max(abs(colSums(scores)[free])),
       link = list(theta = theta[-growth], vcov = link_vcov, joint = joint))
}

#' The estimated transformation on a grid of outcome values
#'
#' @param x A fit with `link`.
#' @param level Confidence level.
#' @param inference The fit's inference, with its `link` part.
#' @return A data frame with `outcome`, `estimate` (the transformed value,
#'   between 0 and 1), `std_error`, `conf_low` and `conf_high` (delta method).
#' @noRd
.glink_table <- function(x, level, inference) {
  link <- x$link
  values <- sort(unique(link$outcome))
  grid <- if (length(values) <= 60L) values else
    seq(link$range[[1L]], link$range[[2L]], length.out = 60L)
  at <- .glink_transform(link, link$eta, grid)
  vcov <- inference$link$vcov
  vcov[is.na(vcov)] <- 0
  std_error <- sqrt(pmax(rowSums((at$d_value %*% vcov) * at$d_value), 0))
  critical <- stats::qnorm(1 - (1 - level) / 2)
  data.frame(outcome = grid, estimate = at$value, std_error = std_error,
             conf_low = at$value - critical * std_error,
             conf_high = at$value + critical * std_error)
}

#' One line describing a fitted transformation
#' @param link The fitted link.
#' @return A character string.
#' @noRd
.glink_description <- function(link) {
  if (identical(link$type, "beta")) {
    shapes <- exp(unname(link$eta))
    return(sprintf("beta distribution function (shapes %.3f, %.3f)", shapes[[1L]],
                   shapes[[2L]]))
  }
  sprintf("I-splines on %d knots (%s)", length(link$knots),
          paste(format(link$knots, digits = 4L), collapse = ", "))
}
