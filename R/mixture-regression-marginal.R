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
# the class means along the tangent of the designs (and the offset) in the
# predictor, on designs built once from the data, so it is a smooth function
# of the parameters and the delta method differentiates it as it does any
# other function of them. In a weighted fit tau_ik is multiplied by the
# row's sampling weight.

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
#' @return A base `data.frame`, one row per class and effect: `class` (the
#'   class, under the name [label_profiles()] gave it), `predictor` (a
#'   variable of the regression formula), `level` (`NA` for a derivative;
#'   the level compared with the reference level for a discrete predictor),
#'   `estimate` (the average marginal effect), `standard_error` (delta
#'   method), `statistic`, `p_value`, `conf_low` and `conf_high`. An effect
#'   that no estimated parameter moves (its coefficient is fixed by
#'   `constraints`) has no standard error, test or interval (`NA`). The
#'   attribute `vcov_type` records the covariance used.
#'
#'   A row's contribution to class `k` is weighted by its posterior
#'   probability of the class, held fixed in the standard error, as Latent
#'   GOLD does, times its sampling weight in a fit with `weights`: a row of
#'   weight zero moves no average.
#'
#'   How a predictor is treated follows the fitted formula. One that is a
#'   factor, a character or a logical column, or that the formula makes a
#'   factor (`factor(x)`), is discrete: its effect is the change from its
#'   reference level. A numeric predictor taking the values 0 and 1 only is
#'   a binary indicator, and its effect is the change from 0 to 1 (`level`
#'   `"1"`), the convention of `marginaleffects::avg_slopes()`. Any other
#'   numeric predictor has the derivative of the class mean, taken through
#'   every term it enters (a polynomial, an interaction or an `offset()`
#'   included) and computed inside the terms' domain (`log(x)` near zero).
#'   Effects on class membership, and the effects of covariates of a
#'   zero-inflation probability that are not in the regression, are not
#'   reported.
#'
#'   Errors: `latents_bad_argument` for an object other than a
#'   [mixture_regression()] fit, a nominal outcome, a two-level fit or an
#'   invalid argument; `latents_bad_data` when a numeric predictor's terms
#'   cannot be evaluated on either side of an observed value.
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
#' class probabilities (times their sampling weights) as weights: Latent
#' GOLD's *Marginal Estimated Values*, whose differences from the reference
#' level are the factor's average marginal effects
#' ([get_marginal_effects()]). A factor is a factor, character or logical
#' column, or a variable the formula makes one (`factor(x)`).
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
  rows <- .mixture_marginal_contrasts(spec, .mixture_model_data(x), output)
  # A row's contribution to a class: its posterior probability of the class
  # times its sampling weight, so a row of weight zero moves no average.
  carried <- x$expectation$tau * (spec$row_weights %||% rep(1, nrow(x$expectation$tau)))
  shares <- colSums(carried)
  # Each contrast is a pair of designs (with their offsets and
  # zero-inflation designs) and a divisor: the class-mean difference between
  # them over the divisor, averaged over the rows with those weights.
  transform <- function(theta) {
    params <- .mixture_unpack(spec, theta, x$params)
    unlist(lapply(rows, function(contrast) {
      high <- .mixture_class_means(.mixture_marginal_spec(spec, contrast$high), params)
      low <- if (is.null(contrast$low)) 0 else
        .mixture_class_means(.mixture_marginal_spec(spec, contrast$low), params)
      colSums(carried * (high - low)) / shares / contrast$divisor
    }))
  }
  if (length(rows) == 0L) {
    estimate <- numeric()
    standard_error <- numeric()
    size <- numeric()
  } else {
    delta <- .mixture_delta(inference$theta, inference$vcov, transform)
    estimate <- delta$estimate
    standard_error <- delta$std_error
    # The class means over the divisor: the rounding error of an effect, a
    # difference of two means over the divisor, is relative to them.
    params <- .mixture_unpack(spec, inference$theta, x$params)
    size <- unlist(lapply(rows, function(contrast) {
      high <- .mixture_class_means(.mixture_marginal_spec(spec, contrast$high), params)
      colSums(carried * abs(high)) / shares / abs(contrast$divisor)
    }))
  }
  # An effect that no estimated parameter moves (its coefficient is fixed by
  # a constraint) has no sampling error: none is reported, and no test. Its
  # numerical standard error is rounding error, not zero.
  estimated <- is.finite(standard_error) &
    standard_error > 1e-10 * pmax(abs(estimate), size)
  standard_error[!estimated] <- NA_real_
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
  # The classes carry the names label_profiles() gave them, as in the
  # coefficient tables.
  .latents_relabel(table, x)
}

#' The designs behind every marginal effect or estimated value
#'
#' @param spec The fitted specification.
#' @param data The rows the model was fitted to.
#' @param output `"effects"` or `"means"`: only that output's designs are
#'   built, so a derivative that does not exist cannot stop the estimated
#'   values.
#' @return A list of contrasts with `predictor`, `level` (`NA` for a
#'   derivative), `high` and `low` (designs: `x`, `z`, `offset` and
#'   `inflation_x`; `low` is `NULL` for a value) and `divisor`.
#' @noRd
.mixture_marginal_contrasts <- function(spec, data, output) {
  set_to <- function(variable, value) {
    rows <- data
    rows[[variable]] <- value
    rows
  }
  roles <- .mixture_marginal_roles(spec, data)
  base <- .mixture_marginal_designs(spec, data)
  per_variable <- lapply(names(roles), function(variable) {
    role <- roles[[variable]]
    if (identical(role$kind, "numeric")) {
      if (identical(output, "means")) return(list())
      return(list(.mixture_marginal_derivative(spec, data, variable, base)))
    }
    if (identical(output, "means") && !role$values_reported) return(list())
    at <- lapply(role$values, function(value) {
      .mixture_marginal_designs(spec, set_to(variable, rep(value, nrow(data))))
    })
    if (identical(output, "means")) {
      return(unname(Map(function(label, design) {
        list(predictor = variable, level = label, high = design, low = NULL, divisor = 1)
      }, role$labels, at)))
    }
    unname(Map(function(label, design) {
      list(predictor = variable, level = label, high = design, low = at[[1L]], divisor = 1)
    }, role$labels[-1L], at[-1L]))
  })
  unlist(per_variable, recursive = FALSE)
}

#' How each predictor of the regression enters a marginal effect
#'
#' Decided by the fitted formula, not by the column's storage: a predictor
#' is discrete when it is a factor, a character or a logical column, or
#' enters the formula through one (`factor(x)`), and its effect is then the
#' change from its reference level. A numeric predictor that takes the values
#' 0 and 1 only is a binary indicator, whose effect is the change from 0 to 1
#' (the convention of `marginaleffects::avg_slopes()`). Every other numeric
#' predictor has a derivative.
#' @param spec The fitted specification.
#' @param data The rows the model was fitted to.
#' @return A named list, one element per variable of the formula: `kind`
#'   (`"numeric"` or `"discrete"`), and for a discrete one `values` (a list,
#'   reference first, each of the column's own type), `labels` and
#'   `values_reported` (whether [get_marginal_means()] lists them: not for a
#'   binary indicator).
#' @noRd
.mixture_marginal_roles <- function(spec, data) {
  model_terms <- stats::delete.response(spec$terms)
  frame <- stats::model.frame(model_terms, data, xlev = spec$xlevels,
                              na.action = stats::na.pass)
  expressions <- as.list(attr(model_terms, "variables"))[-1L]
  discrete_column <- vapply(frame, function(column) {
    is.factor(column) || is.logical(column) || is.character(column)
  }, logical(1))
  # The columns of the data the formula names; a constant it takes from its
  # environment is not a predictor.
  variables <- intersect(all.vars(model_terms), names(data))
  roles <- lapply(variables, function(variable) {
    value <- data[[variable]]
    entering <- which(vapply(expressions, function(expression) {
      variable %in% all.vars(expression)
    }, logical(1)) & discrete_column)
    if (is.logical(value)) {
      return(list(kind = "discrete", values = list(FALSE, TRUE),
                  labels = c("FALSE", "TRUE"), values_reported = TRUE))
    }
    if (is.factor(value) || is.character(value)) {
      levels <- spec$xlevels[[variable]] %||% levels(factor(value))
      return(list(kind = "discrete",
                  values = lapply(levels, function(level) factor(level, levels = levels)),
                  labels = levels, values_reported = TRUE))
    }
    if (length(entering) > 0L) {
      # A number the formula makes a factor: its observed values, in the
      # order of the factor's levels and under their names.
      column <- frame[[entering[[1L]]]]
      observed <- sort(unique(value))
      first <- match(observed, value)
      position <- if (is.factor(column)) as.integer(column)[first] else seq_along(observed)
      return(list(kind = "discrete", values = as.list(observed[order(position)]),
                  labels = as.character(column[first])[order(position)],
                  values_reported = TRUE))
    }
    if (all(value %in% c(0, 1)) && all(c(0, 1) %in% value)) {
      return(list(kind = "discrete", values = list(0, 1), labels = c("0", "1"),
                  values_reported = FALSE))
    }
    list(kind = "numeric")
  })
  stats::setNames(roles, variables)
}

#' The designs of the regression on given rows
#'
#' @param spec The fitted specification.
#' @param rows A data frame of predictor rows.
#' @param strict Whether a design that is not finite is refused; `FALSE`
#'   returns it, for a probe that may leave a term's domain (`log(x)` below
#'   zero), whose `NaN` warning is then expected and muffled.
#' @return A list: `x`, `z`, `offset` and `inflation_x` (`NULL` without a
#'   regressed zero-inflation probability); `latents_bad_data` for a design
#'   that is not finite under `strict`.
#' @noRd
.mixture_marginal_designs <- function(spec, rows, strict = TRUE) {
  evaluate <- function(model_terms, xlevels, contrasts) {
    frame <- stats::model.frame(model_terms, rows, xlev = xlevels,
                                na.action = stats::na.pass)
    list(design = stats::model.matrix(model_terms, frame, contrasts.arg = contrasts),
         offset = as.numeric(stats::model.offset(frame) %||% rep(0, nrow(rows))))
  }
  build <- function() {
    regression <- evaluate(stats::delete.response(spec$terms), spec$xlevels, spec$contrasts)
    inflation <- if (.mixture_inflation_regressed(spec)) {
      blueprint <- spec$inflation_design
      evaluate(blueprint$terms, blueprint$xlevels, blueprint$contrasts)$design[
        , colnames(spec$inflation_x), drop = FALSE]
    }
    list(x = regression$design[, colnames(spec$x), drop = FALSE],
         z = regression$design[, colnames(spec$z), drop = FALSE],
         offset = regression$offset, inflation_x = inflation)
  }
  if (!strict) {
    return(withCallingHandlers(build(), warning = function(condition) {
      if (grepl("NaN", conditionMessage(condition), fixed = TRUE)) {
        invokeRestart("muffleWarning")
      }
    }))
  }
  designs <- build()
  if (!all(.mixture_marginal_finite(designs))) {
    stop(errorCondition("The evaluated regression design and offsets must be finite.",
                        class = "latents_bad_data", call = NULL))
  }
  designs
}

#' Which rows of a set of designs are finite
#' @param designs From `.mixture_marginal_designs()`.
#' @return One logical per row.
#' @noRd
.mixture_marginal_finite <- function(designs) {
  parts <- Filter(Negate(is.null), designs[c("x", "z", "inflation_x")])
  Reduce(`&`, lapply(parts, function(part) rowSums(!is.finite(part)) == 0L),
         is.finite(designs$offset))
}

#' The contrast whose class-mean difference is a numeric predictor's derivative
#'
#' The designs (and the offset) are differentiated in the predictor row by
#' row, with a step of a millionth of the row's own value, which keeps the
#' sign of the value and so stays inside a domain bounded at zero (`log(x)`,
#' `sqrt(x)`); a row at zero steps by a ten-thousandth of the predictor's
#' spread, and a row whose design does not exist on one side is
#' differentiated from the other. The class means are then differenced along
#' that tangent, over a thousandth of the spread: exact for a term linear in
#' the predictor, within `(h b)^2 / 6` of the derivative of a curved mean,
#' and never outside the domain of a term.
#' @param spec The fitted specification.
#' @param data The rows the model was fitted to.
#' @param variable The predictor.
#' @param base The designs on `data`.
#' @return A contrast, as `.mixture_marginal_contrasts()` lists them;
#'   `latents_bad_data` when a row's design exists on neither side.
#' @noRd
.mixture_marginal_derivative <- function(spec, data, variable, base) {
  value <- data[[variable]]
  spread <- stats::sd(value)
  scale <- if (is.finite(spread) && spread > 0) spread else 1
  local <- pmin(1e-4 * scale, 1e-6 * abs(value))
  local[value == 0] <- 1e-4 * scale
  probe <- function(moved) {
    rows <- data
    rows[[variable]] <- moved
    .mixture_marginal_designs(spec, rows, strict = FALSE)
  }
  up <- probe(value + local)
  down <- probe(value - local)
  above <- .mixture_marginal_finite(up)
  below <- .mixture_marginal_finite(down)
  if (any(!above & !below)) {
    stop(errorCondition(sprintf(paste(
      "The regression's terms in `%s` cannot be evaluated on either side of",
      "its value in %d row%s, so its marginal effect does not exist there."),
      variable, sum(!above & !below), if (sum(!above & !below) > 1L) "s" else ""),
      class = "latents_bad_data", call = NULL))
  }
  # Central where both sides exist, one-sided where one does.
  width <- local * (above + below)
  tangent <- function(part) {
    if (is.null(base[[part]])) return(NULL)
    high <- as.matrix(up[[part]])
    low <- as.matrix(down[[part]])
    origin <- as.matrix(base[[part]])
    high[!above, ] <- origin[!above, ]
    low[!below, ] <- origin[!below, ]
    (high - low) / width
  }
  step <- 1e-3 * scale
  moved <- function(sign) {
    parts <- lapply(stats::setNames(nm = c("x", "z", "offset", "inflation_x")), function(part) {
      slope <- tangent(part)
      if (is.null(slope)) return(NULL)
      shifted <- as.matrix(base[[part]]) + sign * step * slope
      if (identical(part, "offset")) as.vector(shifted) else shifted
    })
    parts
  }
  list(predictor = variable, level = NA_character_, high = moved(1), low = moved(-1),
       divisor = 2 * step)
}

#' The specification with its designs replaced
#' @param spec The fitted specification.
#' @param design A list of `x`, `z`, `offset` and `inflation_x`.
#' @return The specification.
#' @noRd
.mixture_marginal_spec <- function(spec, design) {
  spec$x <- design$x
  spec$z <- design$z
  # A predictor inside an offset moves the offset with it.
  spec$offset <- design$offset
  # A binomial outcome's mean is taken per trial: the success probability.
  if (identical(spec$family, "binomial")) spec$trials <- rep(1, nrow(design$x))
  if (!is.null(design$inflation_x)) spec$inflation_x <- design$inflation_x
  spec
}
