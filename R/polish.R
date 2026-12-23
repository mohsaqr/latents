#' Polish a fitted model to its maximum
#'
#' `polish()` takes a fitted model the last distance to its maximum. EM is
#' reliable from far away and slow close to a maximum, and its stopping rule,
#' a small change in the log likelihood between iterations, is met a little
#' short of it: by about 1e-5 in an estimate where profiles overlap. From the
#' fitted estimates `polish()` maximises the log likelihood by a quasi-Newton
#' search (L-BFGS-B) with the analytic scores, takes Newton steps until the
#' scores vanish, then refits the model from that point, so the result is a
#' fit like any other. The log likelihood never
#' falls. Fitting itself is unchanged; `polish()` is for results compared
#' with another program digit by digit.
#'
#' @param x A fitted model:
#'   * from [lpa()], [lca()] or [multilpa()] with profiles
#'     (`family = "profiles"`) and continuous, binary or nominal indicators,
#'     without covariates, a prior or a noise component, and with no variance
#'     or probability at its bound. Fixed and equal means and variances
#'     (`constraints`) are kept: the search moves their free coordinates
#'     only. Constrained response probabilities or class proportions and
#'     fits with ordinal or count indicators are not taken yet; a factor
#'     mixture is refused because [fmm()] takes its starts to the maximum
#'     itself;
#'   * from [mixture_regression()], with no estimate at a bound and no
#'     separating class; fixed and equal coefficients are kept. Growth
#'     mixtures are finished by a quasi-Newton search when they are fitted
#'     and are not taken.
#' @param tol The convergence tolerance: of the refit from the polished
#'   estimates, and of the quasi-Newton search.
#' @return The fitted model, of the same class as `x`, at the polished
#'   estimates. `get_results(fit, "fit")` describes it as it does any fit. A
#'   mixture regression keeps its record of starts, and its standard errors
#'   are recomputed at the polished estimates. A profile fit keeps its
#'   sampling design (`strata`, `fpc`).
#'   A fit that cannot be polished is refused with a `latents_bad_argument`
#'   error; a search, or a refit, that does not raise the log likelihood
#'   returns `x` with a `latents_not_polished` warning.
#' @references
#' Byrd, R. H., Lu, P., Nocedal, J., & Zhu, C. (1995). A limited memory
#' algorithm for bound constrained optimization. *SIAM Journal on Scientific
#' Computing*, 16(5), 1190-1208. \doi{10.1137/0916069}
#' @examples
#' fit <- lpa(iris, c("Sepal.Length", "Sepal.Width", "Petal.Length"),
#'            n_profiles = 2, seed = 1)
#' polished <- polish(fit)
#' logLik(polished) - logLik(fit)
#' @export
polish <- function(x, tol = 1e-12) {
  stopifnot(
    "`tol` must be a single positive number" =
      is.numeric(tol) && length(tol) == 1L && is.finite(tol) && tol > 0)
  if (inherits(x, "latents_mixture_regression")) return(.polish_mixture_regression(x, tol))
  .polish_check(x)
  data <- .multilpa_resolve_data(x, NULL)
  prepared <- .multilpa_inference_matrix(x, data)
  centered <- x
  centered$means <- sweep(x$means, 2L, prepared$centers, "-")
  full <- .multilpa_coefficients(centered, "unconstrained")
  free <- .multilpa_free_index(x, "unconstrained")
  # Fixed and equal means and variances are searched in their own chart
  # (`.latents_parameter_chart()`): a free equality group is one coordinate
  # and a fixed one none, so every point of the search is on the constraints.
  chart <- .latents_parameter_chart(x, prepared$centers)
  width <- if (is.null(chart)) 0L else chart$width
  if (!is.null(chart)) free <- setdiff(free, chart$logit)
  restore_held <- .multilpa_restore_held(full, free)
  in_chart <- length(free) + seq_len(width)
  restore <- if (is.null(chart)) restore_held else function(point) {
    values <- restore_held(point[seq_along(free)])
    values[chart$logit] <- chart$logits(point[in_chart])
    values
  }
  weights <- unname(x$sampling_weights)
  value <- function(point) {
    -.multilpa_expectation(prepared$x, x$group_index, .multilpa_decode(restore(point), x),
                           prepared$codes, weights, x$extra_data)$log_likelihood
  }
  gradient <- function(point) {
    score <- .multilpa_score(restore(point), prepared$x, x, prepared$codes)
    if (is.null(chart)) return(score[free])
    c(score[free], as.vector(crossprod(chart$jacobian(point[in_chart]), score[chart$logit])))
  }
  theta <- c(unname(full[free]), numeric(width))
  observed <- sum(!is.na(prepared$x)) + sum(!is.na(prepared$codes %||% NA))
  finish <- .latents_quasi_newton(
    theta, rep(-Inf, length(theta)), value, gradient, tol,
    control = list(maxit = 1000L, factr = 10, pgtol = 0), scale = observed)
  if (!finish$improved) return(.polish_unchanged(x))
  steps <- 1e-5 * c(.multilpa_coordinate_scale(x)[free], chart$scale)
  point <- .polish_newton(finish$par, gradient, steps)
  parameters <- .multilpa_decode(restore(point), x)
  parameters$means <- sweep(parameters$means, 2L, prepared$centers, "+")
  arguments <- .multilpa_refit_arguments(x)
  arguments$acceleration <- "none"
  polished <- do.call(.latents_refit_estimator(x), c(
    list(data = data), arguments,
    list(start = parameters[intersect(names(parameters), .polish_start_fields)],
         n_starts = 1L, seed = x$seed %||% 1L, tol = tol,
         max_iter = x$max_iter %||% 1000L)))
  # The refit climbs from the polished point; were it to end lower than the
  # fit given (another stationary point), the fit given is the better one.
  # At a maximum the two agree to the rounding of the log likelihood's sum.
  rounding <- 1e-12 * (1 + abs(x$log_likelihood))
  if (polished$log_likelihood < x$log_likelihood - rounding) return(.polish_unchanged(x))
  polished$call <- x$call
  # A sampling design changes the variance only: multilpa() fits without it
  # and reads it from the data afterwards, so the refit of the same units
  # takes the fit's own.
  polished[["design"]] <- x[["design"]]
  polished
}

#' Return a fit polish() could not raise, with its warning
#' @param x The fit given to [polish()].
#' @return `x`, unchanged; warns `latents_not_polished`.
#' @noRd
.polish_unchanged <- function(x) {
  warning(warningCondition(paste(
    "The quasi-Newton search did not raise the log likelihood, so the fit is",
    "returned as it was."), class = "latents_not_polished", call = NULL))
  x
}

# The fields of a decoded parameter list that `multilpa(start = )` reads.
.polish_start_fields <- c("means", "variances", "covariances", "profile_probabilities",
                          "group_probabilities", "response_probabilities")

#' Refuse a fit `polish()` cannot take
#' @param x The object given to [polish()].
#' @return `NULL`, invisibly; called for its errors.
#' @noRd
.polish_check <- function(x) {
  refuse <- function(what) {
    stop(errorCondition(sprintf("`polish()` does not take %s.", what),
                        class = "latents_bad_argument", call = NULL))
  }
  if (!inherits(x, "multilpa")) refuse(sprintf("%s", .latents_describe(x)))
  if (!identical(class(x)[1L], "multilpa")) {
    refuse(sprintf("a fit of class `%s`", class(x)[1L]))
  }
  if (.latents_is_factor_structure(x$covariance_structure)) {
    refuse(paste("a factor mixture model: `fmm()` takes its starts to the maximum itself",
                 "(`finish = TRUE`, its default)"))
  }
  if (length(c(x$ordinal, x$count)) > 0L) {
    refuse("a fit with ordinal or count indicators, which cannot yet be restarted from given estimates")
  }
  if (isTRUE(x$noise)) refuse("a fit with a noise component")
  if (.latents_posterior_mode(x$prior)) {
    refuse("a fit with a prior, which is not a maximum of the likelihood")
  }
  # Fixed and equal probabilities live on a simplex, which the quasi-Newton
  # search's unbounded coordinates cannot keep it on.
  if (!is.null(x$constraints) || !is.null(x$parameter_constraints$proportions)) {
    refuse("a fit with constrained response probabilities or class proportions")
  }
  if (isTRUE(x$staged) || length(x$fixed %||% character()) > 0L) refuse("a staged fit")
  if (!isTRUE(x$converged)) refuse("a fit that did not converge")
  if (isTRUE(x$boundary)) {
    refuse("a fit with a variance or probability at its bound, which has no interior maximum")
  }
  invisible(NULL)
}

#' Newton steps from a point near a maximum, until the scores vanish
#'
#' L-BFGS-B stops on the change in the log likelihood, which rounding limits
#' to about 1e-12 of its size; the scores there are near 1e-5. Newton's method
#' on the scores converges quadratically from such a point. The Hessian is the
#' central difference of the analytic gradient, each coordinate stepped on its
#' own scale. A step is kept only while it shrinks the largest score.
#'
#' @param point The starting coordinates.
#' @param gradient The gradient of the negative log likelihood.
#' @param steps One finite-difference step per coordinate.
#' @param max_iter The most Newton steps taken.
#' @return The coordinates with the smallest largest score found.
#' @noRd
.polish_newton <- function(point, gradient, steps, max_iter = 10L) {
  stopifnot("`steps` must carry one positive step per coordinate" =
              length(steps) == length(point) && all(is.finite(steps)) && all(steps > 0))
  current <- gradient(point)
  # Each Newton step depends on the one before it.
  for (iteration in seq_len(max_iter)) {
    hessian <- vapply(seq_along(point), function(j) {
      up <- down <- point
      up[j] <- up[j] + steps[j]
      down[j] <- down[j] - steps[j]
      (gradient(up) - gradient(down)) / (2 * steps[j])
    }, numeric(length(point)))
    hessian <- (hessian + t(hessian)) / 2
    step <- tryCatch(qr.solve(hessian, current), error = function(condition) NULL)
    if (is.null(step) || !all(is.finite(step))) break
    candidate <- point - step
    moved <- gradient(candidate)
    if (!all(is.finite(moved)) || max(abs(moved)) >= max(abs(current))) break
    point <- candidate
    current <- moved
    if (max(abs(current)) < 1e-10) break
  }
  point
}

#' Polish a mixture regression
#'
#' The same search on the packed coordinates of the regression mixture
#' (`.mixture_pack()`), with the analytic total score. The fit keeps its
#' search record; its estimates, posteriors, log likelihood and inference are
#' those of the polished point.
#'
#' @param x A `latents_mixture_regression` fit.
#' @param tol The tolerance of the quasi-Newton search.
#' @return The fit at the polished estimates.
#' @noRd
.polish_mixture_regression <- function(x, tol) {
  refuse <- function(what) {
    stop(errorCondition(sprintf("`polish()` does not take %s.", what),
                        class = "latents_bad_argument", call = NULL))
  }
  if (!identical(class(x)[1L], "latents_mixture_regression")) {
    refuse(sprintf("a fit of class `%s`", class(x)[1L]))
  }
  if (!isTRUE(x$converged)) refuse("a fit that did not converge")
  spec <- .mixture_carrying_spec(x$spec)
  template <- x$params
  theta <- .mixture_pack(spec, template)
  separating <- isTRUE(template$separation) || isTRUE(template$membership_separation) ||
    isTRUE(template$group_separation)
  if (separating || any(.mixture_boundary_coordinates(spec, theta, template))) {
    refuse("a fit with an estimate at its bound or a separating class, which has no interior maximum")
  }
  labels <- names(theta)
  # Fixed and equal coefficients: the search moves the free coordinates psi
  # of the constrained set theta = base + M psi (`.mixture_constraint_map()`),
  # so every point it visits keeps the constraints.
  map <- if (is.null(spec$coefficient_constraints)) {
    list(M = diag(length(theta)))
  } else .mixture_constraint_map(spec, theta)
  if (ncol(map$M) == 0L) return(.polish_unchanged(x))
  psi <- as.vector(crossprod(map$M, theta)) / colSums(map$M)
  base <- unname(theta) - as.vector(map$M %*% psi)
  coordinates <- function(point) base + as.vector(map$M %*% point)
  at <- function(point) {
    .mixture_unpack(spec, stats::setNames(coordinates(point), labels), template)
  }
  value <- function(point) -.mixture_expectation(spec, at(point))$log_likelihood
  gradient <- function(point) {
    -as.vector(crossprod(map$M, unname(.mixture_total_score(
      spec, stats::setNames(coordinates(point), labels), template))))
  }
  finish <- .latents_quasi_newton(
    psi, rep(-Inf, length(psi)), value, gradient, tol,
    control = list(maxit = 1000L, factr = 10, pgtol = 0), scale = .mixture_observed(spec))
  if (!finish$improved) return(.polish_unchanged(x))
  # Each coordinate is stepped on its own standard-error scale, as the
  # observed information of this model is (`.mixture_observed_information()`).
  unit_scores <- .mixture_unit_scores(spec, at(finish$par),
                                      .mixture_expectation(spec, at(finish$par))) %*% map$M
  steps <- 1e-3 / sqrt(pmax(colSums(unit_scores^2), .Machine$double.eps))
  polished <- x
  polished$params <- at(.polish_newton(finish$par, gradient, steps))
  polished$expectation <- .mixture_expectation(x$spec, polished$params, weighted = FALSE)
  polished$log_likelihood <- .mixture_expectation(spec, polished$params)$log_likelihood
  if (polished$log_likelihood < x$log_likelihood - 1e-12 * (1 + abs(x$log_likelihood))) {
    return(.polish_unchanged(x))
  }
  if (!is.null(x$inference)) {
    polished$inference <- .mixture_inference(polished, x$inference$vcov_type)
  }
  polished
}
