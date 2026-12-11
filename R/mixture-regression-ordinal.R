# Ordinal outcomes in regression mixtures: mixture_regression(family =
# "ordinal"), phase E7 of validation/ENGINE_DESIGN.md. The GLM block of the
# regression mixtures with a cumulative-logit density, under the same
# structures (rows, groups, two levels) and the same EM, scores and tables.
#
# Within class k the outcome Y in 1..C follows a proportional-odds regression
# (McCullagh 1980):
#
#   P(Y <= c | x, k) = F(t_kc - eta_ik),   F = plogis,  c = 1..C-1,
#   eta_ik = x_i' beta_k + z_i' gamma + offset_i,
#
# with ordered thresholds t_k1 < ... < t_k,C-1 that take the intercept's
# place. Write a = t_k,y - eta and b = t_k,y-1 - eta (t_k0 = -Inf,
# t_kC = Inf) and g = a - b, the gap between the two thresholds. Then
#
#   P(Y = y) = F(a) - F(b) = F(a) (1 - F(b)) (1 - exp(-g)),
#
# so log P(Y = y) is a sum of three terms each computed in its own stable
# form, with no cancellation in either tail and no special case for the
# first or last category (an infinite bound contributes zero).
#
# The joint log likelihood of (thresholds, slopes) is concave (Pratt 1981),
# so the class M-step is Newton's method on the natural thresholds and
# slopes, with steps halved until the posterior-weighted objective does not
# fall and the thresholds stay ordered. For packing and inference the
# thresholds are the unconstrained coordinates of MASS::polr(): the first
# threshold and the logs of the gaps between consecutive thresholds, so
# every coordinate vector is a valid, ordered model.
#
# With `thresholds = "equal"` the classes share one set of thresholds and
# differ in location by a class intercept a_k (a_1 = 0, the first class the
# reference):
#
#   P(Y <= c | x, k) = F(t_c - a_k - eta_ik),
#
# the latent class growth model of an ordinal outcome in Mplus (User's Guide
# example 8.10: thresholds held equal across classes, the intercept growth
# factor's mean free in all classes but one). The engine keeps one threshold
# column per class, t_kc = t_c - a_k, so densities, predictions and draws are
# unchanged; the restriction lives in the packed coordinates (the shared
# thresholds' first value and log gaps, then a_2..a_K, named as class
# intercepts) and in the M-step, whose Newton step is taken in those
# coordinates through the linear map of `.ordinal_restriction()`.
#
# With `link = "probit"`, F = pnorm: the cumulative probit (ordered probit)
# model, P(Y <= c | x, k) = Phi(t_kc - eta_ik). Its log probability
# log(Phi(a) - Phi(b)) is computed in the tail the category lies in
# (`.ordinal_probit_log_probability()`), and its log likelihood is concave
# too (Pratt 1981 covers every log-concave error density), so the same
# Newton M-step applies with the probit derivatives.
#
# References: McCullagh, P. (1980). Regression models for ordinal data.
# Journal of the Royal Statistical Society B, 42, 109-142. Pratt, J. W.
# (1981). Concavity of the log likelihood. Journal of the American Statistical
# Association, 76, 103-106.

#' Resolve an ordinal outcome to category codes
#'
#' An ordered factor or a factor is read in its level order; whole numbers
#' are read as categories in increasing order. Categories are those observed
#' (the model frame drops unused factor levels), because a category no row
#' takes has no finite threshold. With `levels`, the outcome of new data is
#' coded against the fitted categories instead.
#'
#' @param response The model response.
#' @param levels `NULL`, or the fitted category labels.
#' @return A list of numeric `y` (codes 1..C), `trials` (ones), `levels`
#'   (labels), `values` (the categories as given: factor levels or numbers)
#'   and `kind` (`"ordered"`, `"factor"` or `"numeric"`); raises
#'   `latents_bad_data`.
#' @noRd
.ordinal_response <- function(response, levels = NULL) {
  bad_data <- function(message) {
    stop(errorCondition(message, class = "latents_bad_data", call = NULL))
  }
  whole <- function(v) all(is.finite(v)) &&
    all(abs(v - round(v)) < sqrt(.Machine$double.eps))
  if (is.numeric(response) && !is.matrix(response) && whole(response)) {
    response <- round(as.vector(response))
  }
  if (!is.null(levels)) {
    # New data: any type whose values name the fitted categories.
    codes <- match(.category_text(response), levels)
    if (anyNA(codes)) {
      bad_data(sprintf(
        "The outcome has categories the model was not fitted with: %s.",
        paste(sprintf("`%s`", unique(.category_text(response)[is.na(codes)])),
              collapse = ", ")))
    }
    return(list(y = as.numeric(codes), trials = rep(1, length(codes))))
  }
  usable <- is.factor(response) ||
    (is.numeric(response) && !is.matrix(response) && whole(response))
  if (!usable) {
    bad_data(paste("An ordinal outcome must be an ordered factor, a factor",
                   "(its levels taken in order) or whole-number categories."))
  }
  kind <- if (is.ordered(response)) "ordered" else if (is.factor(response))
    "factor" else "numeric"
  values <- if (is.factor(response)) levels(response) else sort(unique(response))
  labels <- .category_text(values)
  if (length(values) < 2L) {
    bad_data("An ordinal outcome needs at least two observed categories.")
  }
  list(y = as.numeric(match(.category_text(response), labels)),
       trials = rep(1, length(response)), levels = labels, values = values,
       kind = kind)
}

#' Category labels of an outcome's values, exact for whole numbers
#'
#' A whole number is written out in full (`sprintf("%.0f")`), not in the
#' shortest form `as.character()` gives, which rounds to 15 significant
#' digits: 1e15 + 0, 2 and 4 all became `"1e+15"` (review 2026-12-11).
#' Other values (factor levels, text, a non-whole number in new data) are
#' taken as text.
#' @param values A vector or factor.
#' @return A character vector, one label per value.
#' @noRd
.category_text <- function(values) {
  if (!is.numeric(values)) return(as.character(values))
  values <- as.vector(values)
  whole <- is.finite(values) & abs(values - round(values)) < sqrt(.Machine$double.eps)
  out <- as.character(values)
  # Adding zero turns a negative zero into zero, which "%.0f" would print "-0".
  out[whole] <- sprintf("%.0f", round(values[whole]) + 0)
  out
}

#' Refuse an ordinal mixture that its data cannot identify
#'
#' With one outcome per class assignment (rows as the classified units), a
#' mixture of two-category outcomes follows this package's support restriction
#' for `family = "binomial"`. Identifiability with covariates depends on the
#' design and constraints; the Bernoulli-mixture identity at one predictor
#' value does not settle it. With no predictors at all a mixture of
#' categorical distributions is again one categorical distribution, whatever
#' the number of categories. Otherwise the classes are identified by how the
#' predictors shift the category probabilities, which needs continuous
#' predictors; `class_level = "group"` identifies them through each group's
#' repeated outcomes.
#'
#' The same holds for a nominal outcome, whose two-category model is the
#' binary logistic one.
#'
#' @param n_categories Number of categories C.
#' @param n_classes Number of classes.
#' @param nesting The nesting.
#' @param n_predictors Number of design columns (class-specific and shared).
#' @param family `"ordinal"` or `"nominal"`, for the messages.
#' @return `NULL`, invisibly; raises `latents_not_identified`.
#' @noRd
.ordinal_check_identified <- function(n_categories, n_classes, nesting,
                                      n_predictors, family = "ordinal") {
  if (n_classes < 2L || identical(nesting, "group")) return(invisible(NULL))
  if (n_categories == 2L) {
    stop(errorCondition(sprintf(paste(
      "A two-category %s mixture with one outcome per class assignment",
      "is not supported. Its identification depends on the predictor design",
      "and model constraints. With two categories the %s model is the",
      "binary mixture of `family = \"binomial\"`; give each class assignment several",
      "outcomes with `id` and `class_level = \"group\"`."), family, family),
      class = "latents_not_identified", call = NULL))
  }
  if (n_predictors == 0L) {
    stop(errorCondition(sprintf(paste(
      "%s %s mixture without predictors and with one outcome per class",
      "assignment is not identified: a mixture of categorical distributions",
      "is itself a categorical distribution. Add predictors, or give each",
      "class assignment several outcomes with `id` and",
      "`class_level = \"group\"`."), if (identical(family, "ordinal")) "An" else "A",
      family),
      class = "latents_not_identified", call = NULL))
  }
  invisible(NULL)
}

#' Refuse a single-level ordinal or nominal mixture with too few covariate patterns
#'
#' With one outcome per row, the data determine at most C - 1 category
#' probabilities for each distinct covariate pattern (the class-specific and
#' shared design rows, the offset and the membership covariates), so P
#' patterns identify at most P (C - 1) parameters. A mixture with more free
#' parameters -- every predictor discrete, say one binary factor -- is not
#' identified: its information matrix is singular at every estimate. Only
#' rows of positive weight count: a row of weight zero is not in the sample.
#' Groups of one row each are rows.
#'
#' @param spec The ordinal specification.
#' @param carried One logical per row, `FALSE` for a row of weight zero.
#' @param one_row_each Whether every class assignment has one row (rows, or
#'   groups of one row).
#' @return `NULL`, invisibly; raises `latents_not_identified`.
#' @noRd
.ordinal_check_patterns <- function(spec, carried = rep(TRUE, spec$n),
                                    one_row_each = identical(spec$nesting, "observation")) {
  if (spec$n_classes < 2L || !isTRUE(one_row_each)) {
    return(invisible(NULL))
  }
  # Group membership covariates sit on groups; a singleton group is its row.
  w <- if (identical(spec$nesting, "group")) spec$w[spec$group_index, , drop = FALSE] else
    spec$w
  patterns <- nrow(unique(cbind(spec$x, spec$z, spec$offset, w)[carried, , drop = FALSE]))
  capacity <- patterns * (spec$n_categories - 1L)
  n_parameters <- .mixture_count_parameters(spec)
  if (capacity < n_parameters) {
    stop(errorCondition(sprintf(paste(
      "This %s mixture is not identified: its predictors take %d distinct",
      "covariate pattern%s, which with %d categories determine at most %d",
      "category probabilities, fewer than its %d free parameters. Add a",
      "continuous predictor, fit fewer classes, or give each class assignment",
      "several outcomes with `id` and `class_level = \"group\"`."),
      spec$family, patterns, if (patterns == 1L) "" else "s", spec$n_categories, capacity,
      n_parameters), class = "latents_not_identified", call = NULL))
  }
  invisible(NULL)
}

#' Threshold labels, `"lower|upper"` as MASS::polr() names them
#' @param spec The model specification.
#' @return A character vector of length C - 1.
#' @noRd
.ordinal_threshold_labels <- function(spec) {
  levels <- spec$category_levels
  paste(levels[-length(levels)], levels[-1L], sep = "|")
}

#' Starting thresholds: the logits of the pooled cumulative proportions
#'
#' (Their probits under `link = "probit"`.) The fit without predictors, the
#' same for every class;
#' each category is observed, so every proportion is inside (0, 1).
#' @param spec The model specification.
#' @return A `(C - 1) x K` matrix.
#' @noRd
.ordinal_start_thresholds <- function(spec) {
  cumulative <- cumsum(tabulate(spec$y, spec$n_categories)) / spec$n
  quantile <- if (.mixture_probit(spec)) stats::qnorm else stats::qlogis
  start <- quantile(cumulative[-spec$n_categories])
  matrix(start, length(start), spec$n_classes,
         dimnames = list(.ordinal_threshold_labels(spec),
                         paste0("class_", seq_len(spec$n_classes))))
}

#' log(1 - exp(-gap)) for gap > 0, accurate at both ends
#'
#' `-expm1(-gap)` near zero and `log1p(-exp(-gap))` beyond log 2 (Maechler
#' 2012, "Accurately computing log(1 - exp(-|a|))"); an infinite gap gives
#' zero, and a gap that is not positive (thresholds out of order) gives
#' `-Inf`, an impossible model.
#' @param gap Numeric vector or matrix.
#' @return The same shape as `gap`.
#' @noRd
.ordinal_log1mexp <- function(gap) {
  out <- gap
  out[] <- -Inf
  small <- gap > 0 & gap <= log(2)
  large <- gap > log(2)
  out[small] <- log(-expm1(-gap[small]))
  out[large] <- log1p(-exp(-gap[large]))
  out
}

#' The bounds of every row's category under every class
#'
#' @param spec The model specification.
#' @param params The parameter list (`thresholds`).
#' @param eta Linear predictor matrix, `n x K`.
#' @return A list of `n x K` matrices: `upper` (a = t_y - eta), `lower`
#'   (b = t_y-1 - eta) and `gap` (a - b).
#' @noRd
.ordinal_bounds <- function(spec, params, eta) {
  extended <- rbind(-Inf, params$thresholds, Inf)
  upper <- extended[spec$y + 1L, , drop = FALSE]
  lower <- extended[spec$y, , drop = FALSE]
  list(upper = upper - eta, lower = lower - eta, gap = upper - lower)
}

#' Row-by-class log probabilities of the observed categories
#' @param spec The model specification.
#' @param params The parameter list.
#' @param eta Linear predictor matrix, `n x K`.
#' @return An `n x K` matrix.
#' @noRd
.ordinal_log_density <- function(spec, params, eta) {
  bounds <- .ordinal_bounds(spec, params, eta)
  if (.mixture_probit(spec)) {
    return(.ordinal_probit_log_probability(bounds$upper, bounds$lower))
  }
  stats::plogis(bounds$upper, log.p = TRUE) +
    stats::plogis(bounds$lower, lower.tail = FALSE, log.p = TRUE) +
    .ordinal_log1mexp(bounds$gap)
}

#' log(Phi(a) - Phi(b)) for a > b, in the tail the interval lies in
#'
#' Below zero (b <= 0) as log Phi(a) + log(1 - Phi(b) / Phi(a)), above it as
#' log Phi(-b) + log(1 - Phi(-a) / Phi(-b)): each ratio is formed from log
#' probabilities and `.ordinal_log1mexp()`, so a category far in either tail
#' keeps its relative precision. An infinite bound gives the one-sided
#' probability. A short interval, (a - b) (1 + max(|a|, |b|)) <= 1, has
#' log probabilities too close to subtract (b = 0, a = 1e-16 gave -Inf; review
#' 2026-12-11), and there the probability is the integral of the normal
#' density over [b, a] by Gauss-Legendre quadrature, in logs: across such an
#' interval log phi changes by about one unit at most, so ten nodes are exact
#' to rounding.
#' @param a,b Upper and lower bounds, the same shape.
#' @return The log probabilities, the shape of `a`.
#' @noRd
.ordinal_probit_log_probability <- function(a, b) {
  lower_a <- stats::pnorm(a, log.p = TRUE)
  lower_b <- stats::pnorm(b, log.p = TRUE)
  upper_a <- stats::pnorm(a, lower.tail = FALSE, log.p = TRUE)
  upper_b <- stats::pnorm(b, lower.tail = FALSE, log.p = TRUE)
  out <- lower_a + .ordinal_log1mexp(lower_a - lower_b)
  above <- b > 0
  out[above] <- (upper_b + .ordinal_log1mexp(upper_b - upper_a))[above]
  short <- is.finite(a) & is.finite(b) & a > b &
    (a - b) * (1 + pmax(abs(a), abs(b))) <= 1
  if (any(short)) out[short] <- .probit_log_interval(a[short], b[short])
  out
}

#' Gauss-Legendre nodes and weights on [-1, 1]
#'
#' Golub and Welsch (1969): the nodes are the eigenvalues of the Jacobi
#' matrix of the Legendre polynomials and the weights twice the squared first
#' components of its eigenvectors.
#' @param n Number of nodes.
#' @return A list of `nodes` and `weights`.
#' @references Golub, G. H., & Welsch, J. H. (1969). Calculation of Gauss
#'   quadrature rules. Mathematics of Computation, 23(106), 221-230.
#' @noRd
.gauss_legendre <- function(n) {
  k <- seq_len(n - 1L)
  jacobi <- matrix(0, n, n)
  off <- k / sqrt(4 * k^2 - 1)
  jacobi[cbind(k, k + 1L)] <- off
  jacobi[cbind(k + 1L, k)] <- off
  decomposition <- eigen(jacobi, symmetric = TRUE)
  list(nodes = decomposition$values, weights = 2 * decomposition$vectors[1L, ]^2)
}

#' Ten-node Gauss-Legendre rule for short probit intervals
#' @noRd
.probit_interval_rule <- .gauss_legendre(10L)

#' log of the normal probability of a short interval [b, a], by quadrature
#' @param a,b Finite bounds, a > b, vectors of one length.
#' @return log(Phi(a) - Phi(b)), one per interval.
#' @noRd
.probit_log_interval <- function(a, b) {
  half <- (a - b) / 2
  centre <- b + half
  rule <- .probit_interval_rule
  log_terms <- stats::dnorm(outer(centre, rep(1, length(rule$nodes))) +
                              outer(half, rule$nodes), log = TRUE) +
    matrix(log(rule$weights), length(a), length(rule$nodes), byrow = TRUE)
  top <- log_terms[cbind(seq_along(a), max.col(log_terms, ties.method = "first"))]
  log(half) + top + log(rowSums(exp(log_terms - top)))
}

#' Probit derivatives of the log probability in its two bounds
#'
#' With P = Phi(a) - Phi(b), r_a = phi(a) / P and r_b = phi(b) / P (in
#' logs): d/da = r_a, d/db = -r_b, d2/da2 = -r_a (a + r_a), d2/db2 = -r_b
#' (r_b - b), d2/da db = r_a r_b. An infinite bound has phi = 0 and
#' contributes nothing. Far below zero a + r_a is the small residual of two
#' nearly equal numbers (r_a tends to -a), so for a < 0 it is formed as
#' (e(a) - a s) / q, with e(a) = a + phi(a) / Phi(a) from
#' `.mixture_mills_excess()`, s = Phi(b) / Phi(a) and q = P / Phi(a): both
#' terms are positive. Above zero r_b - b is formed the same way in the upper
#' tails (review 2026-12-11: a one-sided category at a = -1e5 had curvature
#' +3170, not about -1).
#' @param bounds From `.ordinal_bounds()`.
#' @return As `.ordinal_derivatives()`.
#' @noRd
.ordinal_probit_derivatives <- function(bounds) {
  a <- bounds$upper
  b <- bounds$lower
  log_probability <- .ordinal_probit_log_probability(a, b)
  ratio_a <- exp(stats::dnorm(a, log = TRUE) - log_probability)
  ratio_b <- exp(stats::dnorm(b, log = TRUE) - log_probability)
  # q = P / Phi(a) (P / Phi(-b) above zero) is 1 - s, the complement of the
  # share, except in a short interval, where s rounds to one and q comes
  # from the quadrature's P.
  short <- is.finite(a) & is.finite(b) & (a - b) * (1 + pmax(abs(a), abs(b))) <= 1
  # a + r_a, and r_b - b; zero at an infinite bound, whose ratio is zero.
  excess_a <- a + ratio_a
  below <- is.finite(a) & a < 0
  if (any(below)) {
    point <- a[below]
    lower_a <- stats::pnorm(point, log.p = TRUE)
    lower_b <- stats::pnorm(b[below], log.p = TRUE)
    share <- exp(lower_b - lower_a)
    q <- ifelse(short[below], exp(log_probability[below] - lower_a), -expm1(lower_b - lower_a))
    mills <- .mixture_mills_excess(point)
    excess_a[below] <- (mills - point * share) / q
    # Beyond 8 the ratio itself is free of the rounding of large logs.
    far <- point < -8 & !short[below]
    ratio_a[below][far] <- ((mills - point) / q)[far]
  }
  excess_b <- ratio_b - b
  above <- is.finite(b) & b > 0
  if (any(above)) {
    point <- b[above]
    upper_b <- stats::pnorm(point, lower.tail = FALSE, log.p = TRUE)
    upper_a <- stats::pnorm(a[above], lower.tail = FALSE, log.p = TRUE)
    share <- exp(upper_a - upper_b)
    q <- ifelse(short[above], exp(log_probability[above] - upper_b), -expm1(upper_a - upper_b))
    mills <- .mixture_mills_excess(-point)
    excess_b[above] <- (mills + point * share) / q
    far <- point > 8 & !short[above]
    ratio_b[above][far] <- ((mills + point) / q)[far]
  }
  excess_a[!is.finite(a)] <- 0
  excess_b[!is.finite(b)] <- 0
  list(upper = ratio_a, lower = -ratio_b,
       upper_upper = -ratio_a * excess_a,
       lower_lower = -ratio_b * excess_b,
       upper_lower = ratio_a * ratio_b)
}

#' First and second derivatives of the log probability in its two bounds
#'
#' With r = 1 / (exp(g) - 1) and s = exp(g) / (exp(g) - 1)^2:
#' d/da = 1 - F(a) + r, d/db = -F(b) - r, d2/da2 = -F(a)(1 - F(a)) - s,
#' d2/db2 = -F(b)(1 - F(b)) - s, d2/da db = s. An infinite bound gives zero
#' in every term that involves it. The derivative in eta is
#' -(d/da + d/db) = F(a) + F(b) - 1.
#'
#' @inheritParams .ordinal_log_density
#' @return A list of `n x K` matrices `upper`, `lower`, `upper_upper`,
#'   `lower_lower`, `upper_lower`.
#' @noRd
.ordinal_derivatives <- function(spec, params, eta) {
  bounds <- .ordinal_bounds(spec, params, eta)
  if (.mixture_probit(spec)) return(.ordinal_probit_derivatives(bounds))
  f_upper <- stats::plogis(bounds$upper)
  s_upper <- stats::plogis(bounds$upper, lower.tail = FALSE)
  f_lower <- stats::plogis(bounds$lower)
  s_lower <- stats::plogis(bounds$lower, lower.tail = FALSE)
  decay <- exp(-bounds$gap)
  shortfall <- -expm1(-bounds$gap)
  ratio <- decay / shortfall
  curvature <- decay / shortfall^2
  list(upper = s_upper + ratio, lower = -f_lower - ratio,
       upper_upper = -f_upper * s_upper - curvature,
       lower_lower = -f_lower * s_lower - curvature,
       upper_lower = curvature)
}

#' Which threshold bounds each row's category from above and from below
#' @param y Category codes.
#' @param n_categories Number of categories C.
#' @return A list of `n x (C - 1)` indicator matrices `upper` (threshold y)
#'   and `lower` (threshold y - 1).
#' @noRd
.ordinal_indicators <- function(y, n_categories) {
  thresholds <- seq_len(n_categories - 1L)
  list(upper = outer(y, thresholds, `==`) * 1,
       lower = outer(y - 1, thresholds, `==`) * 1)
}

#' Whether every class's thresholds are strictly increasing
#' @noRd
.ordinal_ordered <- function(thresholds) {
  all(is.finite(thresholds)) && all(diff(thresholds) > 0)
}

#' Whether the classes share their thresholds (`thresholds = "equal"`)
#' @param spec The model specification.
#' @return `TRUE` or `FALSE`.
#' @noRd
.ordinal_shared <- function(spec) identical(spec$thresholds, "equal")

#' Number of packed threshold coordinates
#'
#' C - 1 per class, or, with shared thresholds, C - 1 shared ones and one
#' intercept per class but the first.
#' @param spec The model specification.
#' @return A single integer.
#' @noRd
.ordinal_n_coordinates <- function(spec) {
  m <- spec$n_categories - 1L
  if (.ordinal_shared(spec)) m + spec$n_classes - 1L else m * spec$n_classes
}

#' The linear map from the shared-threshold parameters to the class ones
#'
#' The M-step's natural parameters are, class by class, the C - 1 thresholds
#' and the p class slopes, then the q shared slopes. Under shared thresholds
#' they are `A r` for r = (shared thresholds, intercepts a_2..a_K, the class
#' slopes, the shared slopes), with t_k = t - a_k.
#' @param n_classes Number of classes K.
#' @param m Number of thresholds C - 1.
#' @param p Number of class-specific slopes.
#' @param q Number of shared slopes.
#' @return A `((m + p) K + q) x (m + K - 1 + p K + q)` matrix.
#' @noRd
.ordinal_restriction <- function(n_classes, m, p, q) {
  n_full <- (m + p) * n_classes + q
  n_restricted <- m + n_classes - 1L + p * n_classes + q
  entries <- do.call(rbind, lapply(seq_len(n_classes), function(k) {
    first <- (k - 1L) * (m + p)
    shared <- cbind(first + seq_len(m), seq_len(m), 1)
    shift <- if (k > 1L) cbind(first + seq_len(m), m + k - 1L, -1)
    slopes <- if (p > 0L) {
      cbind(first + m + seq_len(p), m + n_classes - 1L + (k - 1L) * p + seq_len(p), 1)
    }
    rbind(shared, shift, slopes)
  }))
  if (q > 0L) {
    entries <- rbind(entries, cbind((m + p) * n_classes + seq_len(q),
                                    n_restricted - q + seq_len(q), 1))
  }
  restriction <- matrix(0, n_full, n_restricted)
  restriction[entries[, 1:2, drop = FALSE]] <- entries[, 3L]
  restriction
}

#' M-step for an ordinal regression mixture
#'
#' Newton-Raphson on the posterior-weighted complete-data log likelihood,
#' `sum_ik tau_ik log P_k(y_i)`, jointly over every class's thresholds and
#' slopes and the slopes shared by every class (`common`), which couple the
#' classes. The objective is concave, so the Newton direction ascends; a step
#' is halved until the objective does not fall and the thresholds stay
#' ordered, so the update can only increase the EM likelihood. With shared
#' thresholds the Newton system is solved in the restricted coordinates of
#' `.ordinal_restriction()` (gradient `A' g`, information `A' I A`) and the
#' step mapped back, so the classes' thresholds stay one shifted set.
#'
#' @param spec The model specification.
#' @param params The current parameter list.
#' @param tau Row posteriors, `n x K`.
#' @param max_newton Maximum Newton iterations.
#' @return The parameter list with `thresholds`, `beta` and `common` updated
#'   and `separation` set when a threshold or slope diverged.
#' @noRd
.ordinal_update <- function(spec, params, tau, max_newton = 50L) {
  n_classes <- spec$n_classes
  m <- spec$n_categories - 1L
  p <- ncol(spec$x)
  q <- ncol(spec$z)
  own <- seq_len(m + p)
  shared <- m + p + seq_len(q)
  indicators <- .ordinal_indicators(spec$y, spec$n_categories)
  # A row's log probability depends on its two bounds a = t_y - eta and
  # b = t_y-1 - eta; these are their derivatives in (thresholds, beta, gamma).
  upper_design <- cbind(indicators$upper, -spec$x, -spec$z)
  lower_design <- cbind(indicators$lower, -spec$x, -spec$z)
  pack <- function(pars) c(as.vector(rbind(pars$thresholds, pars$beta)), pars$common)
  unpack <- function(theta, pars) {
    block <- matrix(theta[seq_len((m + p) * n_classes)], m + p, n_classes)
    pars$thresholds[] <- block[seq_len(m), , drop = FALSE]
    pars$beta[] <- block[m + seq_len(p), , drop = FALSE]
    if (q > 0L) pars$common[] <- theta[(m + p) * n_classes + seq_len(q)]
    pars
  }
  objective <- function(pars) .mixture_regression_objective(spec, pars, tau)
  restriction <- if (.ordinal_shared(spec)) .ordinal_restriction(n_classes, m, p, q)
  # The gradient and information of every class and the shared slopes, in
  # the coordinates the Newton step is taken in, from the derivatives `d` of
  # the rows' log probabilities in their two bounds.
  joint <- function(d) {
    blocks <- lapply(seq_len(n_classes), function(k) {
      w <- tau[, k]
      cross <- crossprod(upper_design, lower_design * (w * d$upper_lower[, k]))
      list(gradient = drop(crossprod(upper_design, w * d$upper[, k]) +
                             crossprod(lower_design, w * d$lower[, k])),
           information = -(crossprod(upper_design, upper_design * (w * d$upper_upper[, k])) +
                             crossprod(lower_design, lower_design * (w * d$lower_lower[, k])) +
                             cross + t(cross)))
    })
    gradient <- c(unlist(lapply(blocks, function(b) b$gradient[own])),
                  if (q > 0L) Reduce(`+`, lapply(blocks, function(b) b$gradient[shared])))
    information <- .mixture_block_diagonal(lapply(blocks, function(b) {
      b$information[own, own, drop = FALSE]
    }))
    if (q > 0L) {
      cross <- do.call(rbind, lapply(blocks, function(b) {
        b$information[own, shared, drop = FALSE]
      }))
      common_block <- Reduce(`+`, lapply(blocks, function(b) {
        b$information[shared, shared, drop = FALSE]
      }))
      information <- rbind(cbind(information, cross), cbind(t(cross), common_block))
    }
    if (is.null(restriction)) return(list(gradient = gradient, information = information))
    list(gradient = drop(crossprod(restriction, gradient)),
         information = crossprod(restriction, information %*% restriction))
  }
  newton_step <- function(pars) {
    system <- joint(.ordinal_derivatives(spec, pars, .mixture_linear_predictors(spec, pars)))
    direction <- .mixture_newton_direction(system$information, system$gradient)
    if (is.null(restriction)) direction else drop(restriction %*% direction)
  }
  current <- objective(params)
  iteration <- 0L
  # Newton iterations are inherently sequential; each needs the previous point.
  repeat {
    iteration <- iteration + 1L
    direction <- newton_step(params)
    theta <- pack(params)
    step <- 1
    accepted <- FALSE
    while (step > 1e-8 && !accepted) {
      candidate <- unpack(theta + step * direction, params)
      value <- if (.ordinal_ordered(candidate$thresholds)) objective(candidate) else -Inf
      accepted <- is.finite(value) && value >= current - 1e-12 * (1 + abs(current))
      if (!accepted) step <- step / 2
    }
    if (!accepted) break
    gain <- value - current
    params <- candidate
    current <- value
    if (gain <= 1e-12 * (1 + abs(current)) || iteration >= max_newton) break
  }
  # Threshold-minus-predictor logits retain their meaning when a predictor's
  # units change; raw slope magnitudes do not.
  eta <- .mixture_linear_predictors(spec, params)
  supported <- (spec$row_weights %||% rep(1, spec$n)) > 0
  extreme <- .mixture_extreme_predictor(.mixture_link(spec))
  params$separation <- any(vapply(seq_len(spec$n_classes), function(class) {
    any(abs(outer(params$thresholds[, class], eta[supported, class], "-")) > extreme)
  }, logical(1)))
  if (.mixture_probit(spec) && !params$separation) {
    # The probit's tails are so thin that Newton stops, its gain below
    # rounding, long before a separating predictor reaches the bound; the
    # curvature has then vanished along the diverging direction. It is
    # measured against unit curvature on the same rows (review 2026-12-11).
    unit <- matrix(-1, spec$n, n_classes)
    zero <- matrix(0, spec$n, n_classes)
    params$separation <- .mixture_flat_curvature(
      joint(.ordinal_derivatives(spec, params, eta))$information,
      joint(list(upper = zero, lower = zero, upper_upper = unit, lower_lower = unit,
                 upper_lower = zero))$information)
  }
  params
}

#' The log threshold gap below which two thresholds coincide
#'
#' A gap of exp(-15), 3e-7, is reached only by a class to which the posterior
#' gives no row of the category between them: the gap's maximum is then zero,
#' on the boundary, and the log gap only drifts towards minus infinity. Such a
#' coordinate is held (`.mixture_boundary_coordinates()`), its error and those
#' of the thresholds that depend on it are `NA`, and `latents_boundary` is
#' warned (review 2026-10-26, round 2, N5).
#' @noRd
.ordinal_min_log_gap <- -15

#' Jacobian of one class's natural thresholds in their packed coordinates
#'
#' The coordinates are the first threshold and the logs of the gaps, so
#' d t_j / d first = 1 and d t_j / d log gap_l = gap_l for l <= j.
#' @param thresholds One class's ordered thresholds.
#' @return A `(C - 1) x (C - 1)` matrix, rows thresholds, columns coordinates.
#' @noRd
.ordinal_threshold_jacobian <- function(thresholds) {
  m <- length(thresholds)
  scale <- c(1, diff(thresholds))
  (row(diag(m)) >= col(diag(m))) * matrix(scale, m, m, byrow = TRUE)
}

#' Pack every class's thresholds into named unconstrained coordinates
#' @param spec The model specification.
#' @param params The parameter list.
#' @return A named numeric vector: per class, `threshold.class_k.<a|b>` and
#'   `log_threshold_gap.class_k.<b|c>` for the gaps. With shared thresholds,
#'   `threshold.common.<a|b>` and `log_threshold_gap.common.<b|c>`, then the
#'   intercept of every class but the first, `coefficient.class_k.(Intercept)`
#'   (a_k = t_11 - t_k1).
#' @noRd
.ordinal_pack <- function(spec, params) {
  m <- spec$n_categories - 1L
  if (.ordinal_shared(spec)) {
    shared <- params$thresholds[, 1L]
    later <- seq_len(spec$n_classes)[-1L]
    return(c(
      stats::setNames(c(shared[[1L]], log(diff(shared))),
                      paste0(c("threshold.", rep("log_threshold_gap.", m - 1L)), "common.",
                             .ordinal_threshold_labels(spec))),
      stats::setNames(shared[[1L]] - params$thresholds[1L, later],
                      sprintf("coefficient.class_%d.(Intercept)", later))))
  }
  class_names <- paste0("class_", seq_len(spec$n_classes))
  coordinates <- rbind(params$thresholds[1L, , drop = FALSE],
                       log(diff(params$thresholds)))
  prefix <- c("threshold.", rep("log_threshold_gap.", m - 1L))
  stats::setNames(as.vector(coordinates),
                  paste0(rep(prefix, spec$n_classes), rep(class_names, each = m), ".",
                         rep(.ordinal_threshold_labels(spec), spec$n_classes)))
}

#' Natural thresholds from packed coordinates, one class per column
#' @param values Coordinates, `(C - 1) * K` of them in packing order.
#' @param m Number of thresholds per class.
#' @return An `m x K` matrix of ordered thresholds.
#' @noRd
.ordinal_natural <- function(values, m) {
  coordinates <- matrix(values, m)
  increments <- rbind(coordinates[1L, , drop = FALSE],
                      exp(coordinates[-1L, , drop = FALSE]))
  # A lower-triangular matrix of ones accumulates each column.
  (row(diag(m)) >= col(diag(m))) %*% increments
}

#' Every class's thresholds from the packed threshold coordinates
#'
#' The inverse of `.ordinal_pack()`: per class, or the shared thresholds
#' moved down by each class's intercept.
#' @param spec The model specification.
#' @param values The `.ordinal_n_coordinates(spec)` coordinates in packing
#'   order.
#' @return An `(C - 1) x K` matrix of ordered thresholds.
#' @noRd
.ordinal_unpack <- function(spec, values) {
  m <- spec$n_categories - 1L
  if (!.ordinal_shared(spec)) return(.ordinal_natural(values, m))
  shared <- .ordinal_natural(values[seq_len(m)], m)
  intercepts <- c(0, values[m + seq_len(spec$n_classes - 1L)])
  matrix(shared, m, spec$n_classes) - matrix(intercepts, m, spec$n_classes, byrow = TRUE)
}

#' Per-row scores of the threshold coordinates
#'
#' Fisher's identity: each row's score is its posterior-weighted
#' complete-data score, here in the natural thresholds, carried to the packed
#' coordinates by the Jacobian. With shared thresholds (t_k = t - a_k) the
#' shared coordinates collect every class's threshold scores, and a class
#' intercept's score is minus the sum of its class's.
#' @param spec The model specification.
#' @param params The parameter list.
#' @param tau Row posteriors.
#' @param derivatives From `.ordinal_derivatives()`.
#' @return An `n x .ordinal_n_coordinates(spec)` matrix in packing order.
#' @noRd
.ordinal_threshold_scores <- function(spec, params, tau, derivatives) {
  indicators <- .ordinal_indicators(spec$y, spec$n_categories)
  natural <- lapply(seq_len(spec$n_classes), function(k) {
    indicators$upper * (tau[, k] * derivatives$upper[, k]) +
      indicators$lower * (tau[, k] * derivatives$lower[, k])
  })
  if (.ordinal_shared(spec)) {
    later <- natural[-1L]
    return(cbind(Reduce(`+`, natural) %*% .ordinal_threshold_jacobian(params$thresholds[, 1L]),
                 matrix(-vapply(later, rowSums, numeric(spec$n)), spec$n, length(later))))
  }
  do.call(cbind, lapply(seq_len(spec$n_classes), function(k) {
    natural[[k]] %*% .ordinal_threshold_jacobian(params$thresholds[, k])
  }))
}

#' Category probabilities of one class
#' @param eta Linear predictors (a vector).
#' @param thresholds That class's ordered thresholds.
#' @param link `"logit"` or `"probit"`.
#' @return A `length(eta) x C` matrix whose rows sum to one.
#' @noRd
.ordinal_probabilities <- function(eta, thresholds, link = "logit") {
  extended <- c(-Inf, thresholds, Inf)
  gaps <- diff(extended)
  n_categories <- length(gaps)
  if (identical(link, "probit")) {
    return(matrix(vapply(seq_len(n_categories), function(category) {
      exp(.ordinal_probit_log_probability(extended[category + 1L] - eta,
                                          extended[category] - eta))
    }, numeric(length(eta))), length(eta), n_categories))
  }
  matrix(vapply(seq_len(n_categories), function(category) {
    exp(stats::plogis(extended[category + 1L] - eta, log.p = TRUE) +
          stats::plogis(extended[category] - eta, lower.tail = FALSE, log.p = TRUE) +
          .ordinal_log1mexp(gaps[category]))
  }, numeric(length(eta))), length(eta), n_categories)
}

#' Expected category score of every row under every class
#'
#' The categories are scored 1..C in their order, so the class "mean" of an
#' ordinal outcome is sum_c c P_k(Y = c | x), on the scale of the category
#' codes.
#' @param eta Linear predictor matrix, `n x K`.
#' @param thresholds A `(C - 1) x K` threshold matrix.
#' @param link `"logit"` or `"probit"`.
#' @return An `n x K` matrix.
#' @noRd
.ordinal_expected_scores <- function(eta, thresholds, link = "logit") {
  n_categories <- nrow(thresholds) + 1L
  matrix(vapply(seq_len(ncol(thresholds)), function(k) {
    drop(.ordinal_probabilities(eta[, k], thresholds[, k], link) %*% seq_len(n_categories))
  }, numeric(nrow(eta))), nrow(eta), ncol(thresholds))
}

#' Category values from codes, in the type the outcome was given
#'
#' A factor outcome comes back as a factor with the fitted levels (ordered
#' if it was), numbers as the fitted category values and text (a nominal
#' outcome given as characters) as text, so a simulated outcome
#' can replace the observed column and be refitted.
#' @param spec The model specification.
#' @param codes Category codes.
#' @return A factor or numeric vector.
#' @noRd
.ordinal_categories <- function(spec, codes) {
  if (identical(spec$category_kind, "numeric")) return(spec$category_values[codes])
  if (identical(spec$category_kind, "character")) return(spec$category_levels[codes])
  factor(spec$category_levels[codes], levels = spec$category_levels,
         ordered = identical(spec$category_kind, "ordered"))
}

#' Draw one outcome per row from its class's category probabilities
#' @param spec The model specification.
#' @param params The parameter list.
#' @param classes Each row's class.
#' @return Category values, as `.ordinal_categories()`.
#' @noRd
.ordinal_draw <- function(spec, params, classes) {
  eta <- .mixture_linear_predictors(spec, params)
  probabilities <- Reduce(`+`, lapply(seq_len(spec$n_classes), function(k) {
    .ordinal_probabilities(eta[, k], params$thresholds[, k], .mixture_link(spec)) *
      (classes == k)
  }))
  .ordinal_categories(spec, .latents_draw_rows(probabilities))
}

#' Category probabilities of every row under every class, as a tidy table
#' @param spec The (possibly new-data) specification.
#' @param params The parameter list.
#' @param priors Row-by-class prior probabilities.
#' @return A data frame, one row per data row, class and category: `row`,
#'   `class`, `category`, `prior`, `probability`.
#' @noRd
.ordinal_probability_table <- function(spec, params, priors) {
  eta <- .mixture_linear_predictors(spec, params)
  n_categories <- spec$n_categories
  probabilities <- vapply(seq_len(spec$n_classes), function(k) {
    .ordinal_probabilities(eta[, k], params$thresholds[, k], .mixture_link(spec))
  }, matrix(0, spec$n, n_categories))
  # probabilities is n x C x K; the table runs category fastest, then class.
  arranged <- aperm(array(probabilities, c(spec$n, n_categories, spec$n_classes)),
                    c(2L, 3L, 1L))
  data.frame(row = rep(spec$kept_rows, each = n_categories * spec$n_classes),
             class = rep(rep(paste0("class_", seq_len(spec$n_classes)),
                             each = n_categories), spec$n),
             category = rep(spec$category_levels, spec$n * spec$n_classes),
             prior = rep(as.vector(t(priors)), each = n_categories),
             probability = as.vector(arranged))
}

#' Threshold rows of the coefficient table
#'
#' The natural thresholds with delta-method standard errors from the packed
#' coordinates (an exact Jacobian).
#' @param spec The model specification.
#' @param inference The inference list (`theta`, `vcov`).
#' @param level Confidence level.
#' @return A data frame with `class` (`"common"` for shared thresholds),
#'   `term` (`"threshold:<a|b>"`) and the Wald columns.
#' @noRd
.ordinal_threshold_table <- function(spec, inference, level) {
  m <- spec$n_categories - 1L
  labels <- .ordinal_threshold_labels(spec)
  class_names <- if (.ordinal_shared(spec)) "common" else
    paste0("class_", seq_len(spec$n_classes))
  do.call(rbind, lapply(class_names, function(class) {
    coordinates <- paste0(c("threshold.", rep("log_threshold_gap.", m - 1L)), class,
                          ".", labels)
    natural <- drop(.ordinal_natural(inference$theta[coordinates], m))
    jacobian <- .ordinal_threshold_jacobian(natural)
    covariance <- inference$vcov[coordinates, coordinates, drop = FALSE]
    # A threshold that depends on a held (boundary) gap has no error.
    std_error <- vapply(seq_len(m), function(j) {
      used <- which(jacobian[j, ] != 0)
      if (anyNA(covariance[used, used])) return(NA_real_)
      .inference_delta_se(jacobian[j, used, drop = FALSE],
                          covariance[used, used, drop = FALSE], "rowsums")
    }, numeric(1))
    cbind(data.frame(class = class, term = paste0("threshold:", labels)),
          .inference_wald(natural, std_error, level))
  }))
}

#' Each ordinal class's expected-score trajectory with a delta-method band
#'
#' The expected category score depends on the class's thresholds as well as
#' its linear predictor, so its standard error comes from the delta method
#' over every packed estimate, and the band is formed on the score scale,
#' clipped to the range of the categories.
#' @param x A trajectory fit with `family = "ordinal"`.
#' @param design The regression design of the rows (class-specific columns,
#'   then shared ones).
#' @param inference The inference list.
#' @param z The critical value.
#' @param classes The class names.
#' @return As `.trajectory_band()`.
#' @noRd
.ordinal_trajectory_band <- function(x, design, inference, z, classes) {
  spec <- x$spec
  do.call(rbind, lapply(seq_along(classes), function(k) {
    delta <- .mixture_delta(inference$theta, inference$vcov, function(theta) {
      params <- .mixture_unpack(spec, theta, x$params)
      eta <- design %*% c(params$beta[, k], params$common) + attr(design, "offset")
      drop(.ordinal_expected_scores(eta, params$thresholds[, k, drop = FALSE],
                                    .mixture_link(spec)))
    })
    data.frame(class = classes[k], estimate = delta$estimate,
               std_error = delta$std_error,
               conf_low = pmax(delta$estimate - z * delta$std_error, 1),
               conf_high = pmin(delta$estimate + z * delta$std_error, spec$n_categories),
               stringsAsFactors = FALSE)
  }))
}
