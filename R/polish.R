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
#' @param x A fit from [lpa()], [lca()] or [multilpa()] with profiles
#'   (`family = "profiles"`) and continuous, binary or nominal indicators,
#'   without covariates, a prior or a noise component, and with no variance
#'   or probability at its bound. Factor mixtures and fits with ordinal or
#'   count indicators are not taken yet.
#' @param tol The convergence tolerance of the refit from the polished
#'   estimates.
#' @return The fitted model, of the same class as `x`, at the polished
#'   estimates. `get_results(fit, "fit")` describes it as it does any fit.
#'   A fit that cannot be polished is refused with a `latents_bad_argument`
#'   error; a search that does not raise the log likelihood returns `x`
#'   with a `latents_not_polished` warning.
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
  .polish_check(x)
  data <- .multilpa_resolve_data(x, NULL)
  prepared <- .multilpa_inference_matrix(x, data)
  centered <- x
  centered$means <- sweep(x$means, 2L, prepared$centers, "-")
  full <- .multilpa_coefficients(centered, "unconstrained")
  free <- .multilpa_free_index(x, "unconstrained")
  restore <- .multilpa_restore_held(full, free)
  weights <- unname(x$sampling_weights)
  value <- function(point) {
    -.multilpa_expectation(prepared$x, x$group_index, .multilpa_decode(restore(point), x),
                           prepared$codes, weights, x$extra_data)$log_likelihood
  }
  gradient <- function(point) {
    .multilpa_score(restore(point), prepared$x, x, prepared$codes)[free]
  }
  theta <- unname(full[free])
  observed <- sum(!is.na(prepared$x)) + sum(!is.na(prepared$codes %||% NA))
  finish <- .latents_quasi_newton(
    theta, rep(-Inf, length(theta)), value, gradient, tol,
    control = list(maxit = 1000L, factr = 10, pgtol = 0), scale = observed)
  if (!finish$improved) {
    warning(warningCondition(paste(
      "The quasi-Newton search did not raise the log likelihood, so the fit is",
      "returned as it was."), class = "latents_not_polished", call = NULL))
    return(x)
  }
  steps <- 1e-5 * .multilpa_coordinate_scale(x)[free]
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
  polished$call <- x$call
  polished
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
    refuse("a factor mixture model, which `fmm()` cannot yet restart from given estimates")
  }
  if (length(c(x$ordinal, x$count)) > 0L) {
    refuse("a fit with ordinal or count indicators, which cannot yet be restarted from given estimates")
  }
  if (isTRUE(x$noise)) refuse("a fit with a noise component")
  if (!is.null(x$prior)) refuse("a fit with a prior, which is not a maximum of the likelihood")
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
