# Average marginal effects and marginal estimated values of a
# mixture_regression() fit, with delta-method standard errors (ledger row
# REG-15; Latent GOLD's output option `marginaleffects`).
#
# For class k, a numeric predictor v and the fitted class mean mu_ik of row
# i (the response scale: the mean, a count's expectation, a binomial
# outcome's success probability, an ordinal outcome's expected score):
#
#   AME_k(v) = sum_i tau_ik d mu_ik / d v / sum_i tau_ik,
#
# with the posterior class probabilities tau_ik as the weights of a row's
# contribution to each class (Latent GOLD 6.1 manual, section 10.4). For a
# factor, the marginal estimated value of level l is the same average of
# mu_ik with every row set to l, and its effect is the difference from the
# reference level (Bartus 2005). The derivative is a central difference of
# the class means in the predictor, on designs built once from the data, so
# it is a smooth function of the parameters and the delta method
# differentiates it as it does any other function of them.

#' Average marginal effects of a mixture regression
#'
#' The average change in each class's expected outcome per unit of each
#' predictor of the regression, and, for a factor, the change from its
#' reference level: Latent GOLD's *Average Marginal Effects*. A model whose
#' link is not the identity (Poisson, binomial, ordinal and the others) has
#' coefficients on the link scale; these effects are on the outcome's own
#' scale: the mean, a count's expectation, a binomial outcome's success
#' probability (per trial, as Latent GOLD and `predict.glm()` report it) and
#' an ordinal outcome's expected category score (categories scored 1, 2,
#' ...).
#'
#' @param x A [mixture_regression()] fit with a single-level or group-level
#'   class (not a nominal outcome).
#' @param ci_level Confidence level of the intervals (default 0.95).
#' @param vcov_type The covariance of the estimates the delta method uses:
#'   `NULL` (default) the fit's stored one, or `"observed"`, `"robust"` or
#'   `"opg"` as in `summary()`.
#' @param ... Unused.
#' @return A base `data.frame`, one row per class and effect: `class`,
#'   `predictor` (a variable of the regression formula), `level` (`NA` for a
#'   numeric predictor; the level compared with the reference level for a
#'   factor), `estimate` (the average marginal effect), `standard_error`
#'   (delta method), `statistic`, `p_value`, `conf_low` and `conf_high`.
#'   The attribute `vcov_type` records the covariance used.
#'
#'   A row's contribution to class `k` is weighted by its posterior
#'   probability of the class, held fixed in the standard error, as Latent
#'   GOLD does. A numeric predictor's effect is the derivative of the class
#'   mean, taken through every term the predictor enters (a polynomial or an
#'   interaction included). Effects on class membership, and the effects of
#'   covariates of a zero-inflation probability that are not in the
#'   regression, are not reported.
#'
#'   Errors: `latents_bad_argument` for an object other than a
#'   [mixture_regression()] fit, a nominal outcome, a two-level fit or an
#'   invalid argument.
#' @references
#' Bartus, T. (2005). Estimation of marginal effects using margeff. *The
#' Stata Journal*, 5(3), 309-329.
#'
#' Vermunt, J. K., & Magidson, J. (2025). *Upgrade manual for LatentGOLD
#' Basic, Advanced, Syntax, and Choice versions 6.0 and 6.1*. Statistical
#' Innovations Europe.
#' @seealso [get_marginal_means()] for the estimated values behind a
#'   factor's effects; `predict(x, type = "class_response")` for each row's
#'   class means.
#' @examples
#' set.seed(3)
#' n <- 300
#' second <- runif(n) < 0.5
#' x <- rnorm(n)
#' example_data <- data.frame(
#'   x = x, f = factor(sample(c("a", "b"), n, TRUE)),
#'   visits = rpois(n, exp(ifelse(second, 1.4 - 0.4 * x, 0.2 + 0.5 * x)))
#' )
#' fit <- mixture_regression(visits ~ x + f, example_data, n_classes = 2,
#'                           family = "poisson", n_starts = 4, seed = 1)
#' get_marginal_effects(fit)
#' @export
get_marginal_effects <- function(x, ...) UseMethod("get_marginal_effects")

#' Marginal estimated values of a mixture regression
#'
#' Each class's expected outcome with every row set to one level of a
#' factor of the regression, averaged over the rows with their posterior
#' class probabilities as weights: Latent GOLD's *Marginal Estimated
#' Values*, whose differences from the reference level are the factor's
#' average marginal effects ([get_marginal_effects()]).
#'
#' @inheritParams get_marginal_effects
#' @return A base `data.frame`, one row per class, factor and level:
#'   `class`, `predictor`, `level`, `estimate` (the marginal estimated
#'   value), `standard_error` (delta method), `statistic`, `p_value`,
#'   `conf_low` and `conf_high`; no rows when the regression has no factor.
#'   The attribute `vcov_type` records the covariance used. Errors as for
#'   [get_marginal_effects()].
#' @seealso [get_marginal_effects()].
#' @examples
#' set.seed(3)
#' n <- 300
#' second <- runif(n) < 0.5
#' f <- factor(sample(c("a", "b"), n, TRUE))
#' example_data <- data.frame(
#'   x = rnorm(n), f = f,
#'   visits = rpois(n, exp(ifelse(second, 1.4, 0.2) + 0.3 * (f == "b")))
#' )
#' fit <- mixture_regression(visits ~ x + f, example_data, n_classes = 2,
#'                           family = "poisson", n_starts = 4, seed = 1)
#' get_marginal_means(fit)
#' @export
get_marginal_means <- function(x, ...) UseMethod("get_marginal_means")

#' @rdname get_marginal_effects
#' @export
get_marginal_effects.default <- function(x, ...) {
  .mixture_marginal_refuse(x, "get_marginal_effects()")
}

#' @rdname get_marginal_means
#' @export
get_marginal_means.default <- function(x, ...) {
  .mixture_marginal_refuse(x, "get_marginal_means()")
}

#' Refuse an object without marginal effects
#' @param x The object.
#' @param verb The verb's name, for the message.
#' @return Never returns; raises `latents_bad_argument`.
#' @noRd
.mixture_marginal_refuse <- function(x, verb) {
  stop(errorCondition(sprintf(
    "%s takes a mixture_regression() fit, not an object of class %s.", verb,
    paste(class(x), collapse = "/")), class = "latents_bad_argument", call = NULL))
}

#' @rdname get_marginal_effects
#' @export
get_marginal_effects.latents_mixture_regression <- function(x, ci_level = 0.95,
                                                            vcov_type = NULL, ...) {
  .mixture_marginal(x, ci_level, vcov_type, "effects")
}

#' @rdname get_marginal_means
#' @export
get_marginal_means.latents_mixture_regression <- function(x, ci_level = 0.95,
                                                          vcov_type = NULL, ...) {
  .mixture_marginal(x, ci_level, vcov_type, "means")
}

#' Average marginal effects or marginal estimated values, with errors
#'
#' @param x A `latents_mixture_regression` fit.
#' @param ci_level,vcov_type As in [get_marginal_effects()].
#' @param output `"effects"` or `"means"`.
#' @return The table [get_marginal_effects()] or [get_marginal_means()]
#'   returns.
#' @noRd
.mixture_marginal <- function(x, ci_level, vcov_type, output) {
  stopifnot("`x` must be a mixture_regression() fit" =
              inherits(x, "latents_mixture_regression"))
  .latents_require(
    "`ci_level` must be a single number in (0, 1)" =
      is.numeric(ci_level) && length(ci_level) == 1L && is.finite(ci_level) &&
      ci_level > 0 && ci_level < 1)
  spec <- x$spec
  if (identical(spec$family, "nominal") || identical(spec$nesting, "two-level")) {
    stop(errorCondition(paste(
      "Marginal effects are on a mean: a nominal outcome has category",
      "probabilities instead, and a two-level fit's class means depend on the",
      "group class; neither is available."), class = "latents_bad_argument", call = NULL))
  }
  inference <- .mixture_resolve_inference(x, vcov_type)
  pieces <- .mixture_marginal_contrasts(spec, .mixture_model_data(x))
  rows <- if (identical(output, "effects")) pieces$effects else pieces$means
  tau <- x$expectation$tau
  shares <- colSums(tau)
  # Each contrast is a pair of designs (and zero-inflation designs) and a
  # divisor: the class-mean difference between them over the divisor,
  # averaged over the rows with the posterior weights.
  transform <- function(theta) {
    params <- .mixture_unpack(spec, theta, x$params)
    unlist(lapply(rows, function(contrast) {
      high <- .mixture_class_means(.mixture_marginal_spec(spec, contrast$high), params)
      low <- if (is.null(contrast$low)) 0 else
        .mixture_class_means(.mixture_marginal_spec(spec, contrast$low), params)
      colSums(tau * (high - low)) / shares / contrast$divisor
    }))
  }
  if (length(rows) == 0L) {
    estimate <- numeric()
    standard_error <- numeric()
  } else {
    delta <- .mixture_delta(inference$theta, inference$vcov, transform)
    estimate <- delta$estimate
    standard_error <- delta$std_error
  }
  n_classes <- spec$n_classes
  z <- stats::qnorm(1 - (1 - ci_level) / 2)
  table <- data.frame(
    class = rep(seq_len(n_classes), times = length(rows)),
    predictor = rep(vapply(rows, `[[`, character(1), "predictor"), each = n_classes),
    level = rep(vapply(rows, `[[`, character(1), "level"), each = n_classes),
    estimate = estimate, standard_error = standard_error,
    statistic = estimate / standard_error,
    p_value = 2 * stats::pnorm(-abs(estimate / standard_error)),
    conf_low = estimate - z * standard_error, conf_high = estimate + z * standard_error,
    stringsAsFactors = FALSE)
  table <- table[order(table$class, match(table$predictor, unique(table$predictor))), ,
                 drop = FALSE]
  rownames(table) <- NULL
  attr(table, "vcov_type") <- inference$vcov_type
  table
}

#' The designs behind every marginal effect and estimated value
#'
#' @param spec The fitted specification.
#' @param data The rows the model was fitted to.
#' @return A list: `effects` and `means`, each a list of contrasts with
#'   `predictor`, `level` (`NA` for a numeric predictor), `high` and `low`
#'   (designs: `x`, `z` and `inflation_x`; `low` is `NULL` for a value) and
#'   `divisor`.
#' @noRd
.mixture_marginal_contrasts <- function(spec, data) {
  variables <- all.vars(stats::delete.response(spec$terms))
  designs <- function(rows) {
    new <- .mixture_prediction_regression(spec, rows, FALSE)
    list(x = new$x, z = new$z,
         inflation_x = if (.mixture_inflation_regressed(spec)) .mixture_inflation_rows(spec, rows))
  }
  set_to <- function(variable, value) {
    rows <- data
    rows[[variable]] <- value
    rows
  }
  per_variable <- lapply(variables, function(variable) {
    value <- data[[variable]]
    if (is.numeric(value) && !is.factor(value)) {
      # A central difference over a thousandth of the predictor's spread:
      # exact for a term linear in it, and within (h b)^2 / 6 of the
      # derivative of a curved mean, 2e-7 of it at h b = 1e-3.
      spread <- stats::sd(value)
      step <- 1e-3 * if (is.finite(spread) && spread > 0) spread else 1
      return(list(effects = list(list(predictor = variable, level = NA_character_,
                                      high = designs(set_to(variable, value + step)),
                                      low = designs(set_to(variable, value - step)),
                                      divisor = 2 * step)),
                  means = list()))
    }
    # A factor or character column is set to each of its levels; a logical
    # one to FALSE and TRUE.
    levels <- if (is.logical(value)) c("FALSE", "TRUE") else
      spec$xlevels[[variable]] %||% levels(factor(value))
    at <- lapply(levels, function(level) {
      filled <- if (is.logical(value)) rep(as.logical(level), nrow(data)) else
        factor(rep(level, nrow(data)), levels = levels)
      designs(set_to(variable, filled))
    })
    means <- Map(function(level, design) {
      list(predictor = variable, level = level, high = design, low = NULL, divisor = 1)
    }, levels, at)
    effects <- Map(function(level, design) {
      list(predictor = variable, level = level, high = design, low = at[[1L]], divisor = 1)
    }, levels[-1L], at[-1L])
    list(effects = unname(effects), means = unname(means))
  })
  list(effects = unlist(lapply(per_variable, `[[`, "effects"), recursive = FALSE),
       means = unlist(lapply(per_variable, `[[`, "means"), recursive = FALSE))
}

#' The specification with its designs replaced
#' @param spec The fitted specification.
#' @param design A list of `x`, `z` and `inflation_x`.
#' @return The specification.
#' @noRd
.mixture_marginal_spec <- function(spec, design) {
  spec$x <- design$x
  spec$z <- design$z
  # A binomial outcome's mean is taken per trial: the success probability.
  if (identical(spec$family, "binomial")) spec$trials <- rep(1, nrow(design$x))
  if (!is.null(design$inflation_x)) spec$inflation_x <- design$inflation_x
  spec
}
