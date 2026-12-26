# Tables, trajectories, predictions and plots of two-part growth mixtures
# (R/growth-two-part.R). A fit has class `latents_growth_two_part` on top of
# `latents_growth_integrated`, whose methods it shares; what differs is here:
# the `part` column of the tables, the three trajectories of a class (the
# probability of any amount, the mean positive amount and the mean amount)
# and the predictions of the amount.

#' Two-part growth mixtures of a semicontinuous outcome
#'
#' @description
#' Calling [mixture_regression()] with `family = "two_part"` fits a growth
#' mixture model for an outcome that is zero on some occasions and positive on
#' others. A researcher might use it to study weekly tutoring hours across a
#' semester when many students log zero hours. The function implements the
#' two-part model of Olsen and Schafer (2001), which corresponds to Mplus's
#' `DATA TWOPART` growth mixture.
#'
#' @section When to use it:
#' Use this model when your longitudinal outcome piles up at zero and also has
#' positive values, such as hours of use, expenses, and drinks. It answers two
#' questions at once: who has any positive amount over time, and how large that
#' amount is when it occurs. Unlike a simpler single-equation growth mixture,
#' it separates the zero-versus-positive process from the positive amounts, and
#' it lets person-level deviations correlate across the two parts.
#'
#' @section How to ask for it:
#' ```
#' fit <- mixture_regression(hours ~ week, data = use, n_classes = 2,
#'                           family = "two_part", id = "person",
#'                           class_level = "group", random = "intercept",
#'                           random_covariance = "equal", variance = "equal",
#'                           n_starts = 2, seed = 1)
#' ```
#'
#' * `family = "two_part"`: Turns on the two-part growth mixture for
#'   semicontinuous outcomes.
#'
#' @section Reading the result:
#' Output tables follow the growth-integration layout with a `part` column, and
#' `fit` adds `positive` and `n_positive` to the fit summary. In
#' `coefficients`, each row represents one class, one part (`"binary"` or
#' `"continuous"`), and one term. The table also holds the residual standard
#' deviation of the positive part. In `random`, rows list the variances of each
#' part's random effects and their covariances, with the standard deviations
#' and correlations, using `part = "binary ~ continuous"` for cross-part terms.
#'
#' In `trajectories`, each class has three curves along `time`: `"binary"`,
#' `"continuous"`, and `"overall"`. The `"binary"` curve gives the linear
#' predictor with its interval and, under `response`, the probability of any
#' positive amount. The `"continuous"` curve gives the mean log amount and,
#' under `response`, the mean positive amount, `exp(eta + sigma^2 / 2)` for the
#' lognormal case. The `"overall"` curve gives the mean amount, their product.
#' Each `response` is evaluated at the random-effects mean, and
#' `marginal_response` averages it over the class random effects. For
#' `"continuous"` this is the mean among the positive amounts.
#'
#' `plot()` draws the three trajectories in three panels, and
#' `plot(what = "coefficients")` places estimates in a panel per part and term.
#' `predict()` returns `probability`, `positive_mean`, and `fitted` (the mean
#' amount) per row for `"response"`, `"class_response"`, `"conditional"`, and
#' `"class_conditional"`. For `"posterior"` and `"random_effects"`, `predict()`
#' returns person classes and random effects.
#'
#' @section Requirements:
#' The outcome must be non-negative and must include both zeros and positive
#' amounts. The model needs `random`. An `offset()` is not accepted in
#' `formula` or `common`, and `binary_random` does not accept a two-sided
#' formula. Identification also requires enough positive observations,
#' non-collinear predictors on positive rows, and persons with enough
#' observations for the random effects; the exact conditions are under
#' Convergence.
#'
#' @section Technical details:
#' ## The model
#'
#' For person `i` at occasion `j`, the outcome `y_ij >= 0` splits into two
#' parts. One part is the indicator `u_ij = 1(y_ij > 0)`. The other part is the
#' positive amount `m_ij`, which equals `log(y_ij)` under
#' `positive = "lognormal"` or `y_ij` under `"normal"`.
#'
#' Each part has its own growth model with class-specific coefficients. Within
#' class `k`, the binary part follows
#' `logit P(u_ij = 1) = x_ij' alpha_k + z_u,ij' b_u,i`. The positive part
#' follows `m_ij | u_ij = 1 ~ N(x_ij' beta_k + z_m,ij' b_m,i, sigma^2)`.
#'
#' The random effects `(b_u,i, b_m,i)` follow `N(0, G_k)`. They are correlated
#' across the parts, so a person with more frequent positive amounts can also
#' have larger amounts.
#'
#' The log likelihood is evaluated on the amounts themselves rather than on
#' transformed scales. Under `positive = "lognormal"`, it includes the Jacobian
#' `-sum(log(y_ij))` of the positive amounts. Mplus reports the log likelihood
#' of the logs, which is larger by `sum(log(y_ij))`.
#'
#' Evaluating on the amounts puts lognormal and normal fits on a common
#' log-likelihood and information-criterion scale. However, their supports
#' differ because the lognormal density lives on positive amounts and the
#' normal density lives on the whole line. A difference compares the two
#' densities at the observed amounts; it is not a test of one distribution
#' within the other.
#'
#' ## Integration
#'
#' Random effects are integrated numerically, as in the other non-Gaussian
#' growth mixtures, using adaptive Gauss-Hermite quadrature, a method that
#' approximates an integral as a weighted sum over nodes. The call uses
#' `integration_points`, and at most three random effects in total have a
#' default integration rule.
#'
#' Means over random effects are exact in the positive part. Let `a` and `c` be
#' the linear predictors of the binary and positive parts at the random-effects
#' mean. Let `v_m` be the variance of the positive part's random terms, and let
#' `c_um` be their covariance with the binary part's random terms.
#'
#' For lognormal fits, the mean amount is `exp(c + (v_m + sigma^2) / 2)` times
#' the mean inverse link at `a + c_um`. For normal fits, it is `c` times the
#' mean inverse link at `a` plus `c_um` times the mean derivative at `a`.
#'
#' The inverse-link mean over binary random effects is closed-form for probit.
#' For logit, it is a one-dimensional integral on nodes centered at the
#' integrand mode. `positive_mean` is the mean amount over the probability of
#' any.
#'
#' By default, `time` in `trajectories` is occasion time when occasion
#' variances are used. Otherwise `time` defaults to the first numeric variable
#' from `random`, `binary_random`, or the predictors. When
#' `variance = "occasion"`, `residual_time` follows that same fallback order.
#'
#' ## Starting values
#'
#' Starting values are the maxima of the corresponding model without random
#' effects. They come from a partition of persons by their own trajectories in
#' both parts plus `n_starts` random partitions.
#'
#' `ceiling(n_starts / 2)` of the starts are refined. Setting
#' `search = "random"` drops the trajectory partition, and it draws one random
#' partition when `n_starts` is zero.
#'
#' ## Convergence
#'
#' Integration uses the same convergence rule and boundary reports as the other
#' non-Gaussian growth mixtures. Models are not fit when the data cannot
#' identify the parameters. This is the case when the positive part has no more
#' positive amounts than coefficients, identical positive amounts, or collinear
#' predictors on positive rows.
#'
#' Identification also fails if a positive-part random intercept lacks a person
#' with two positive amounts. Occasion variances are not identified if any
#' occasion has fewer than two positive amounts.
#'
#' Binary-part random effects cannot be identified when every person has one
#' observation, because one binary observation cannot separate a random effect
#' from the link scale. A cross-part covariance fails identification without a
#' person who has an active binary observation and a positive amount on the
#' matching term, unless `random_diagonal = TRUE` omits covariances. A model is
#' also not fit when any other set of variances and covariances cannot be told
#' apart from the rows of the persons.
#'
#' A class whose members are always positive, or never, lies on a boundary. Its
#' probability of any amount is 1 or 0, and its binary coefficients have no
#' maximum. A class without positive amounts has no data on its positive part
#' either. In these cases the fit is returned with a warning, and only those
#' coefficients are reported where the search stopped, without standard errors
#' or intervals.
#'
#' ## Standard errors
#'
#' At the solution, a singular information matrix leaves standard errors
#' unavailable. For a class on a boundary, only the coefficients concerned have
#' no standard errors or intervals.
#'
#' @param formula Specifies the predictors for both parts of the model, while
#'   `common` names predictors whose coefficients are shared across classes in
#'   each part. The `random` argument specifies the random effects of the
#'   positive part, and at most three random effects in total have a default
#'   integration rule. An `offset()` in `formula` or `common` is not accepted for
#'   any values because one formula serves both parts and an offset has no single
#'   place across them.
#' @param positive Is given only with `family = "two_part"`, and controls the
#'   distribution assumed for positive amounts. The default `"lognormal"` fits a
#'   normal distribution to the logarithms of positive amounts, whereas
#'   `"normal"` fits a normal distribution to the amounts themselves. The
#'   `"normal"` option is the conventional two-part normal model and corresponds
#'   to Mplus's `DATA TWOPART` with `TRANSFORM = NONE`, which treats zero as a
#'   missing amount. It is not truncated at zero, so it places some probability
#'   on negative amounts and reports means below zero where its line is below
#'   zero.
#' @param binary_random Is given only with `family = "two_part"`, and specifies
#'   the random effects of the binary part as a one-sided formula. The default
#'   `NULL` fits a random intercept, and `~ 0` fits no random effects; a
#'   two-sided formula is not accepted.
#' @param link Changes the link function of the binary part from the logit to
#'   the probit when set to `"probit"`.
#' @param variance Controls the residual variance of the positive part,
#'   accepting `"occasion"` for one variance per occasion as in Mplus. When
#'   `"occasion"` is used, occasion time comes from `residual_time`, which
#'   defaults to the first numeric variable in `random`, in `binary_random`, or
#'   in the predictors.
#' @param missing Controls how incomplete rows are handled; `"omit"` drops any
#'   row with a missing value in any variable of either part.
#' @return
#' See the tables and prediction outputs described under Reading the result.
#' @references
#' Olsen, M. K., & Schafer, J. L. (2001). A two-part random-effects model for
#' semicontinuous longitudinal data. Journal of the American Statistical
#' Association, 96(454), 730-745.
#'
#' Tooze, J. A., Grunwald, G. K., & Jones, R. H. (2002). Analysis of repeated
#' measures data with clumping at zero. Statistical Methods in Medical
#' Research, 11(4), 341-355.
#'
#' Muthen, L. K., & Muthen, B. O. (2017). Mplus user's guide (8th ed.,
#' example 6.16 and DATA TWOPART). Muthen & Muthen.
#' @seealso
#' [mixture_regression()] for the arguments; [growth-integration] for the
#' estimation.
#' @examples
#' \donttest{
#' # Hours of use over four weeks, none in many of them: a person's level
#' # raises both the chance of any use and the hours; some persons rise.
#' set.seed(1)
#' use <- data.frame(person = rep(seq_len(200), each = 4), week = rep(0:3, 200),
#'                   level = rep(rnorm(200), each = 4),
#'                   taste = rep(rnorm(200, 0, 0.5), each = 4),
#'                   rising = rep(rbinom(200, 1, 0.4), each = 4))
#' use <- transform(use, hours = rbinom(800, 1, plogis(level - 1 + rising * week)) *
#'   exp(1 + 0.5 * level + taste + 0.4 * rising * week + rnorm(800, 0, 0.5)))
#' fit <- mixture_regression(hours ~ week, data = use, n_classes = 2,
#'                           family = "two_part", id = "person",
#'                           class_level = "group", random = "intercept",
#'                           random_covariance = "equal", variance = "equal",
#'                           n_starts = 2, seed = 1)
#' fit
#' get_results(fit, "trajectories")
#' }
#' @name growth-two-part
NULL

utils::globalVariables(c("marginal_response", "panel"))

#' Split a prefixed term ("binary:time") into its part and its term
#'
#' A covariance between two random effects ("a ~ b") is of its part when both
#' are of one part, and of `"binary ~ continuous"` otherwise; a term without
#' a prefix (the residual standard deviation) is of the continuous part.
#' @param terms Character vector of terms.
#' @return A data frame with `part` and `term`.
#' @noRd
.tp_split_terms <- function(terms) {
  one <- function(term) {
    sides <- strsplit(term, " ~ ", fixed = TRUE)[[1L]]
    prefixed <- grepl("^(binary|continuous):", sides)
    parts <- ifelse(prefixed, sub(":.*$", "", sides), "continuous")
    stripped <- ifelse(prefixed, sub("^(binary|continuous):", "", sides), sides)
    c(part = if (length(unique(parts)) == 1L) parts[[1L]] else
        paste(parts, collapse = " ~ "),
      term = paste(stripped, collapse = " ~ "))
  }
  split <- vapply(terms, one, character(2), USE.NAMES = FALSE)
  data.frame(part = split[1L, ], term = split[2L, ], stringsAsFactors = FALSE)
}

#' Give a table of a two-part fit its `part` column
#' @param table A table with `class` and `term`.
#' @return The table with `part` after `class` and the terms without prefix.
#' @noRd
.tp_part_column <- function(table) {
  split <- .tp_split_terms(table$term)
  table$term <- split$term
  at <- match("class", names(table))
  cbind(table[seq_len(at)], part = split$part,
        table[-seq_len(at)], stringsAsFactors = FALSE)
}

#' Random-effects design of the binary part on new rows
#' @param base The unstacked specification of the fit.
#' @param newdata Rows to evaluate `binary_random` on.
#' @return A matrix with the fitted columns.
#' @noRd
.tp_binary_random_design <- function(base, newdata) {
  .growth_random_design(list(random_terms = base$binary_random_terms,
                             random_xlevels = base$binary_random_xlevels,
                             random_design = base$binary_random_design), newdata)
}

#' Stack another set of rows as the fitted specification is stacked
#' @param spec The fitted (stacked) specification.
#' @param base An unstacked specification with both random designs.
#' @param with_response Whether the amounts are known.
#' @return A stacked specification the engine evaluates.
#' @noRd
.tp_restack <- function(spec, base, with_response) {
  out <- .tp_stack(base, spec$positive, 1, with_response)
  carried <- c("random_covariance", "random_diagonal", "n_random", "integration_points",
               "rule", "integrated", "link", "min_variance")
  out[carried] <- spec[carried]
  out
}

#' The unstacked specification of new persons
#' @param object The fit.
#' @param newdata Rows with the predictors and `id` (and the amount).
#' @param with_response Whether the amount must be present.
#' @return An unstacked specification with both random designs.
#' @noRd
.tp_new_base <- function(object, newdata, with_response) {
  base <- object$spec$base
  new <- .growth_new_spec(list(spec = base), newdata, with_response)
  if (with_response && (any(!is.finite(new$y)) || any(new$y < 0))) {
    stop(errorCondition(
      "The amounts in `newdata` must be finite and non-negative.",
      class = "latents_bad_data", call = NULL))
  }
  new$binary_random_design <- .tp_binary_random_design(base, newdata)
  new
}

#' Means of a two-part outcome at given linear predictors
#'
#' @param spec A stacked specification whose first half of rows is binary
#'   and second half continuous, row for row (`with_response = FALSE`).
#' @param params The parameter list.
#' @param eta Linear predictors of the stacked rows in one class: a vector,
#'   or a rows-by-nodes matrix.
#' @param variance The residual variances of the continuous rows in that
#'   class.
#' @return A list of `probability` (of any amount), `positive` (the mean
#'   amount where there is one) and `overall` (their product), each with one
#'   row per source row.
#' @noRd
.tp_means <- function(spec, params, eta, variance) {
  eta <- as.matrix(eta)
  binary <- spec$part_binary
  probability <- .mixture_inverse_link(eta[binary, , drop = FALSE], .mixture_link(spec))
  dim(probability) <- c(sum(binary), ncol(eta))
  level <- eta[!binary, , drop = FALSE]
  positive <- if (identical(spec$positive, "lognormal")) exp(level + variance / 2) else level
  list(probability = probability, positive = positive, overall = probability * positive)
}

#' Log of the mean of an inverse link over a normal linear predictor
#'
#' log E h(a + s T) for T standard normal: the probability of any amount
#' over a random effect of the binary part, or (`derivative = TRUE`) the
#' mean of the derivative h'. Under the probit both are closed forms,
#' Phi(a / sqrt(1 + s^2)) and phi(a / sqrt(1 + s^2)) / sqrt(1 + s^2). Under
#' the logit the integrand h(a + s t) phi(t) is log-concave in t with second
#' derivative of its log at most -1: it lies below its value at the mode
#' times exp(-(t - mode)^2 / 2), so the trapezoidal rule on mode +- 9.5 loses
#' nothing in the tails, and with a step of at most 0.6 / s (the poles of
#' the logistic function are pi / s from the real axis) it converges
#' geometrically. The nodes are centred on the mode because that is where
#' the mass is: at a = -200 and s = 20 it is near t = 10, where a rule
#' centred on zero has no node with weight.
#' @param a Linear predictors at the random effects' mean.
#' @param s Standard deviations of the random part of the linear predictor.
#' @param link `"logit"` or `"probit"`.
#' @param derivative Whether the mean of h' is wanted, not that of h.
#' @return A numeric vector, the length of `a`.
#' @noRd
.tp_log_mean_link <- function(a, s, link = "logit", derivative = FALSE) {
  s <- rep_len(s, length(a))
  if (identical(link, "probit")) {
    scaled <- a / sqrt(1 + s^2)
    return(if (derivative) stats::dnorm(scaled, log = TRUE) - 0.5 * log1p(s^2) else
      stats::pnorm(scaled, log.p = TRUE))
  }
  log_h <- function(eta) {
    stats::plogis(eta, log.p = TRUE) +
      if (derivative) stats::plogis(-eta, log.p = TRUE) else 0
  }
  # The slope of the log integrand in t, decreasing: its root is the mode,
  # between -s and s.
  slope <- function(t) {
    p <- stats::plogis(a + s * t)
    s * (if (derivative) 1 - 2 * p else 1 - p) - t
  }
  bracket <- Reduce(function(ends, iteration) {
    middle <- (ends$low + ends$high) / 2
    rising <- slope(middle) > 0
    list(low = ifelse(rising, middle, ends$low), high = ifelse(rising, ends$high, middle))
  }, seq_len(60L), list(low = -s, high = s))
  mode <- (bracket$low + bracket$high) / 2
  vapply(seq_along(a), function(i) {
    if (s[i] <= 0) return(log_h(a[i]))
    step <- min(0.25, 0.6 / s[i])
    t <- mode[i] + step * seq(-ceiling(9.5 / step), ceiling(9.5 / step))
    terms <- log_h(a[i] + s[i] * t) + stats::dnorm(t, log = TRUE)
    top <- max(terms)
    top + log(sum(exp(terms - top))) + log(step)
  }, numeric(1))
}

#' Class means of a two-part outcome at the random effects' mean and over them
#'
#' Over the random effects b ~ N(0, G) of a class, with a = the binary
#' linear predictor and c = the continuous one at b = 0, z_u and z_m the two
#' rows' random designs, v_u = z_u' G z_u, v_m = z_m' G z_m and c_um = z_u'
#' G z_m:
#'
#' * the probability of any amount is E h(a + z_u' b), a one-dimensional
#'   integral (`.tp_log_mean_link()`);
#' * the mean amount of a lognormal positive part is E h(a + z_u' b) exp(c +
#'   z_m' b + sigma^2 / 2) = exp(c + (v_m + sigma^2) / 2) E h(a + c_um + z_u'
#'   b): exp(z_m' b) tilts the normal density of b to mean G z_m, which
#'   shifts the binary linear predictor by c_um, so the lognormal mean is
#'   exact whatever the variances and only the bounded binary integral is
#'   numerical;
#' * the mean amount of a normal positive part is E h(a + z_u' b) (c + z_m'
#'   b) = c E h + c_um E h' (Stein's lemma for the pair z_u' b, z_m' b).
#'
#' The mean among the positive amounts is the mean amount over the
#' probability of any. A fixed quadrature rule at the prior, which these
#' replace, lost the lognormal mean's upper tail: at a random slope of
#' standard deviation 2.8 and time 4 it gave 1.5e-5 of the mean (review
#' 2026-12-12).
#' @param spec A stacked specification with both parts of every source row.
#' @param params The parameter list.
#' @return A list with `fixed` and `marginal`, each a list of rows-by-classes
#'   matrices `probability`, `positive` and `overall`. Over the random
#'   effects, `positive` is the mean amount among the positive ones,
#'   E(p m) / E(p).
#' @noRd
.tp_class_means <- function(spec, params) {
  eta <- .mixture_linear_predictors(spec, params)
  binary <- spec$part_binary
  variance <- .gi_dispersion(spec, params, eta)[!binary, , drop = FALSE]
  covariances <- .gi_covariances(params)
  link <- .mixture_link(spec)
  z_u <- spec$random_design[binary, , drop = FALSE]
  z_m <- spec$random_design[!binary, , drop = FALSE]
  per_class <- lapply(seq_len(spec$n_classes), function(k) {
    fixed <- .tp_means(spec, params, eta[, k], variance[, k])
    covariance <- covariances[[min(k, length(covariances))]]
    spread_u <- sqrt(pmax(rowSums((z_u %*% covariance) * z_u), 0))
    v_m <- rowSums((z_m %*% covariance) * z_m)
    c_um <- rowSums((z_u %*% covariance) * z_m)
    a <- eta[binary, k]
    level <- eta[!binary, k]
    log_probability <- .tp_log_mean_link(a, spread_u, link)
    if (identical(spec$positive, "lognormal")) {
      log_positive <- level + (v_m + variance[, k]) / 2 +
        .tp_log_mean_link(a + c_um, spread_u, link) - log_probability
      positive <- exp(log_positive)
      overall <- exp(log_positive + log_probability)
    } else {
      positive <- level +
        c_um * exp(.tp_log_mean_link(a, spread_u, link, derivative = TRUE) - log_probability)
      overall <- exp(log_probability) * positive
    }
    list(fixed = lapply(fixed, drop),
         marginal = list(probability = exp(log_probability), positive = positive,
                         overall = overall))
  })
  gather <- function(kind) {
    stats::setNames(lapply(c("probability", "positive", "overall"), function(quantity) {
      vapply(per_class, function(class) class[[kind]][[quantity]],
             numeric(sum(spec$part_binary))) |>
        matrix(sum(spec$part_binary), spec$n_classes)
    }), c("probability", "positive", "overall"))
  }
  list(fixed = gather("fixed"), marginal = gather("marginal"))
}

#' The variable a two-part fit's trajectories are drawn along
#'
#' The caller's choice; with occasion-specific variances the occasions'
#' time; or else the first numeric variable of the positive part's random
#' effects, of the binary part's, or of the predictors.
#' @param x The fit.
#' @param time `NULL` or a variable name.
#' @return The variable's name; raises `latents_bad_argument`.
#' @noRd
.tp_time_variable <- function(x, time = NULL) {
  spec <- x$spec
  base <- spec$base
  if (is.null(time) && .growth_is_occasion(spec)) time <- spec$occasion_time
  base$random <- .tp_time_formula(base$random, base$binary_random)
  .growth_time_variable(list(spec = base), time)
}

#' Class trajectories of a two-part growth mixture
#'
#' Per class, time and part: the linear predictor at the random effects'
#' mean with its Wald interval (`"binary"`: the logit or probit of any
#' amount; `"continuous"`: the mean of the log amount, or of the amount),
#' `response` (the probability of any amount, the mean positive amount, and
#' for `"overall"` their product, the mean amount) and `marginal_response`,
#' the same over the class's random effects (the mean positive amount among
#' the positive ones). With occasion-specific variances the grid is the
#' fitted occasions.
#' @noRd
.tp_trajectory_table <- function(x, level, inference, time = NULL, n_points = 60L) {
  spec <- x$spec
  base <- spec$base
  time <- .tp_time_variable(x, time)
  data <- base$model_data
  occasion <- .growth_is_occasion(spec)
  if (occasion && !identical(time, spec$occasion_time)) {
    stop(errorCondition(sprintf(paste(
      "With occasion-specific variances the trajectories are drawn along the",
      "occasions, `time = \"%s\"`."), spec$occasion_time),
      class = "latents_bad_argument", call = NULL))
  }
  grid <- if (occasion) spec$occasion_levels else
    seq(min(data[[time]]), max(data[[time]]), length.out = n_points)
  n_points <- length(grid)
  predictors <- Reduce(union, list(
    setdiff(all.vars(stats::delete.response(base$terms)), base$id),
    all.vars(base$random), all.vars(base$binary_random)))
  typical <- .mixture_typical_rows(data[predictors], time, grid)
  design <- .growth_design(list(spec = base), typical)
  at <- utils::modifyList(base, list(
    n = n_points, x = design[, colnames(base$x), drop = FALSE],
    z = design[, colnames(base$z), drop = FALSE], offset = rep(0, n_points),
    random_design = .growth_random_design(base, typical),
    binary_random_design = .tp_binary_random_design(base, typical),
    group_index = seq_len(n_points), kept_rows = seq_len(n_points)))
  if (occasion) at$occasion_index <- seq_len(n_points)
  at <- .tp_restack(spec, at, with_response = FALSE)
  theta <- inference$theta
  vcov <- inference$vcov
  held <- !is.finite(diag(vcov))
  vcov[!is.finite(vcov)] <- 0
  predictor <- function(v) {
    as.vector(.mixture_linear_predictors(at, .gi_unpack(spec, v, x$params)))
  }
  estimate <- predictor(theta)
  jacobian <- .inference_numeric_jacobian(predictor, theta)
  std_error <- .inference_delta_se(jacobian, vcov)
  std_error[as.vector(abs(jacobian[, held, drop = FALSE]) %*% rep(1, sum(held))) > 0] <- NA_real_
  wald <- .inference_wald(estimate, std_error, level)
  k <- spec$n_classes
  means <- .tp_class_means(at, x$params)
  # Stacked rows by class: the binary grid, then the continuous grid.
  in_part <- function(values, binary) {
    as.vector(matrix(values, 2L * n_points, k)[at$part_binary == binary, , drop = FALSE])
  }
  block <- function(part, linear, low, high, quantity) {
    data.frame(class = rep(paste0("class_", seq_len(k)), each = n_points),
               time = rep(grid, k), part = part, linear_predictor = linear,
               conf_low = low, conf_high = high,
               response = as.vector(means$fixed[[quantity]]),
               marginal_response = as.vector(means$marginal[[quantity]]),
               stringsAsFactors = FALSE)
  }
  out <- rbind(
    block("binary", in_part(estimate, TRUE), in_part(wald$conf_low, TRUE),
          in_part(wald$conf_high, TRUE), "probability"),
    block("continuous", in_part(estimate, FALSE), in_part(wald$conf_low, FALSE),
          in_part(wald$conf_high, FALSE), "positive"),
    block("overall", NA_real_, NA_real_, NA_real_, "overall"))
  names(out)[2L] <- time
  out
}

#' Print a two-part growth mixture
#' @param x A `latents_growth_two_part` fit.
#' @param digits Significant digits of the tables.
#' @param ... Unused.
#' @return `x`, invisibly; the fit, the classes and the coefficients of both
#'   parts are printed.
#' @noRd
#' @export
print.latents_growth_two_part <- function(x, digits = 4L, ...) {
  fit <- .gi_fit_table(x)
  cat(sprintf("Two-part growth mixture model (%s positive part, %s link)\n",
              x$spec$positive, .mixture_link(x$spec)))
  cat(sprintf("  %d classes, %d persons, %d observations, %d of them positive\n",
              fit$n_classes, fit$n_persons, fit$n_observations, fit$n_positive))
  cat(sprintf(paste0("  Random %s, covariance %s; ", if (.gi_monte_carlo(x$spec))
    "adaptive Monte Carlo integration, %d draws\n" else
      "adaptive quadrature, %d points per effect\n"),
              paste(colnames(x$spec$random_design), collapse = ", "),
              if (identical(fit$random_covariance, "equal")) "shared across classes" else
                "class-specific", fit$integration_points))
  cat(sprintf("  Log likelihood %.3f, BIC %.2f, entropy %.2f, %s\n", fit$log_likelihood,
              fit$bic, fit$entropy, if (fit$converged) "converged" else "NOT converged"))
  .latents_print_defaults(x)
  cat("\n")
  print(get_results(x, "classes"))
  cat("\n")
  print(get_results(x, "coefficients"))
  cat("\nMore: get_results(x, \"random\"), get_results(x, \"trajectories\"), plot(x), summary(x)\n")
  invisible(x)
}

#' Predictions from a two-part growth mixture
#'
#' @param object A `latents_growth_two_part` fit.
#' @param newdata `NULL` for the fitted rows, or a data frame with the
#'   predictors and `id` (and the amount, for the types that condition on
#'   it); every person in it is a new person.
#' @param type As for the other growth mixtures: `"response"` and
#'   `"class_response"` (each row's means over the random effects, over the
#'   classes' prior probabilities or per class), `"posterior"`,
#'   `"conditional"` and `"class_conditional"` (the means given the person's
#'   amounts) and `"random_effects"`.
#' @param ... Unused.
#' @return A data frame. The types of means have `row`, `probability` (of any
#'   amount), `positive_mean` (the mean amount among the positive ones) and
#'   `fitted` (the mean amount, their product), with `class` and `prior` or
#'   `posterior` for the class types; `"posterior"` has one row per person
#'   with `class`, `probability` and a `posterior_class_k` per class;
#'   `"random_effects"` one row per person and class with `posterior` and a
#'   column per random effect.
#' @noRd
#' @export
predict.latents_growth_two_part <- function(object, newdata = NULL,
                                            type = c("response", "class_response",
                                                     "posterior", "conditional",
                                                     "class_conditional",
                                                     "random_effects"), ...) {
  type <- .latents_match_formal(type)
  .latents_warn_unused_arguments(list(...), "predict()",
    "A growth mixture prediction takes `newdata` and `type`.")
  conditions <- type %in% c("posterior", "conditional", "class_conditional",
                            "random_effects")
  spec <- object$spec
  params <- object$params
  base <- if (is.null(newdata)) spec$base else .tp_new_base(object, newdata, conditions)
  k <- spec$n_classes
  n <- base$n
  classes <- paste0("class_", seq_len(k))
  person <- base$group_index
  full <- .tp_restack(spec, base, with_response = FALSE)
  # One row per source row (and class): the three means from their sums.
  frame <- function(weight, probability, overall, by_class, weight_name) {
    if (!by_class) {
      probability <- rowSums(weight * probability)
      overall <- rowSums(weight * overall)
      return(data.frame(row = base$kept_rows, probability = probability,
                        positive_mean = overall / probability, fitted = overall))
    }
    out <- data.frame(row = rep(base$kept_rows, k), class = rep(classes, each = n),
                      weight = as.vector(weight), probability = as.vector(probability),
                      positive_mean = as.vector(overall / probability),
                      fitted = as.vector(overall), stringsAsFactors = FALSE)
    names(out)[3L] <- weight_name
    out
  }
  if (!conditions) {
    means <- .tp_class_means(full, params)$marginal
    priors <- exp(.mixture_log_softmax(base$w, params$gamma))[person, , drop = FALSE]
    return(frame(priors, means$probability, means$overall,
                 identical(type, "class_response"), "prior"))
  }
  observed <- if (is.null(newdata)) spec else .tp_restack(spec, base, with_response = TRUE)
  nodes <- if (is.null(newdata)) object$nodes else .gi_locate(observed, params)
  evaluation <- if (is.null(newdata)) object$evaluation else
    .gi_evaluate(observed, params, nodes)
  if (identical(type, "posterior")) {
    return(.gi_assignment_table(list(spec = observed, evaluation = evaluation)))
  }
  posterior <- evaluation$posterior
  if (identical(type, "random_effects")) {
    terms <- colnames(observed$random_design)
    out <- data.frame(id = rep(observed$group_levels, k),
                      class = rep(classes, each = observed$n_groups),
                      posterior = as.vector(posterior),
                      do.call(rbind, .gi_posterior_effects(observed, params, nodes,
                                                           evaluation)),
                      stringsAsFactors = FALSE)
    names(out) <- c(.mixture_output_identifiers(observed)$id, "class", "posterior", terms)
    return(out)
  }
  # Each row's means under class j given the person's amounts: at every node
  # of the person, weighted by the node posterior in that class.
  n_nodes <- ncol(nodes$log_weight)
  eta <- .gi_node_predictors(full, params, nodes)$eta
  variance <- .gi_dispersion(full, params, .mixture_linear_predictors(full, params))
  own <- lapply(seq_len(k), function(j) {
    at_nodes <- .tp_means(full, params, matrix(eta[, j], full$n, n_nodes),
                          variance[!full$part_binary, j])
    weights <- evaluation$node_posterior[[j]][person, , drop = FALSE]
    list(probability = rowSums(at_nodes$probability * weights),
         overall = rowSums(at_nodes$overall * weights))
  })
  gather <- function(quantity) {
    vapply(own, `[[`, numeric(n), quantity) |> matrix(n, k)
  }
  frame(posterior[person, , drop = FALSE], gather("probability"), gather("overall"),
        identical(type, "class_conditional"), "posterior")
}

#' The trajectories of a two-part growth mixture, one panel per part
#' @param x The fit.
#' @param key The class key (`.gi_class_key()`).
#' @param time,level,main,subtitle As [plot.latents_growth_integrated()].
#' @return A ggplot.
#' @noRd
.tp_plot_trajectories <- function(x, key, time, level, main, subtitle) {
  table <- as.data.frame(.tp_trajectory_table(x, level, .gi_resolve_inference(x), time))
  names(table)[2L] <- "trajectory_time"
  table$class_label <- key$label[match(table$class, key$class)]
  panels <- c(binary = "Probability of any amount",
              continuous = "Mean positive amount", overall = "Mean amount")
  table$panel <- factor(panels[table$part], levels = unname(panels))
  times <- sort(unique(table$trajectory_time))
  marked <- times[unique(round(seq(1, length(times), length.out = min(6L, length(times)))))]
  # Classes differ in colour, line type and point shape, so the plot reads
  # without colour.
  ggplot2::ggplot(table, ggplot2::aes(trajectory_time, marginal_response,
                                      colour = class_label, linetype = class_label,
                                      shape = class_label)) +
    ggplot2::geom_line(linewidth = 0.9) +
    ggplot2::geom_point(data = table[table$trajectory_time %in% marked, , drop = FALSE],
                        size = 2.2) +
    ggplot2::facet_wrap(~ panel, scales = "free_y") +
    .growth_scales(key, legend = TRUE) +
    ggplot2::labs(x = .tp_time_variable(x, time), y = NULL,
                  colour = "Class", linetype = "Class", shape = "Class") +
    .gg_titles(main, subtitle, "Class trajectories of the two parts",
               "Means of each class over its random effects") +
    ggplot2::theme_minimal(base_size = 12)
}
