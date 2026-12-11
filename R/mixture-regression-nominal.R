# Nominal outcomes in regression mixtures: mixture_regression(family =
# "nominal"). The GLM block of the regression mixtures with a multinomial
# (baseline-category) logit density, under the same structures (rows,
# groups, two levels) and the same EM, scores and tables.
#
# Within class k the outcome Y in 1..C is unordered, and every category but
# the first (the reference, as nnet::multinom takes it) has its own linear
# predictor:
#
#   log P(Y = c | x, k) / P(Y = 1 | x, k) = eta_ikc = x_i' beta_kc + z_i' gamma_c,
#
# c = 2..C, so a class has C - 1 coefficient vectors and a shared (`common`)
# term C - 1 coefficients. The engine keeps them in the same places as the
# other families: `params$beta` has one column per class, holding that class's
# C - 1 vectors one after another (category-major: the p coefficients of
# category 2, then those of category 3, ...), and `params$common` holds the
# shared coefficients in the same order. Their names are `<category>:<term>`,
# as nnet::multinom names its covariance.
#
# The multinomial logit log likelihood is concave in the coefficients, so the
# class M-step is Newton's method with steps halved until the
# posterior-weighted objective does not fall, jointly over every class and
# the shared coefficients that couple them. Its information for categories
# c, d is sum_i tau_ik p_ic (1[c = d] - p_id) x_i x_i'.
#
# References: McFadden, D. (1974). Conditional logit analysis of qualitative
# choice behavior. In P. Zarembka (Ed.), Frontiers in Econometrics (pp.
# 105-142). Academic Press. Wedel, M., & DeSarbo, W. S. (1995). A mixture
# likelihood approach for generalized linear models. Journal of
# Classification, 12, 21-55.

#' Resolve a nominal outcome to category codes
#'
#' A factor (ordered or not) is read in its level order, text in sorted
#' order, and whole numbers as categories in increasing order; the first is
#' the reference category. Categories are those observed (the model frame
#' drops unused factor levels). With `levels`, the outcome of new data is
#' coded against the fitted categories instead.
#'
#' @param response The model response.
#' @param levels `NULL`, or the fitted category labels.
#' @return A list of numeric `y` (codes 1..C), `trials` (ones), `levels`
#'   (labels), `values` (the categories as given) and `kind` (`"ordered"`,
#'   `"factor"`, `"character"` or `"numeric"`); raises `latents_bad_data`.
#' @noRd
.nominal_response <- function(response, levels = NULL) {
  bad_data <- function(message) {
    stop(errorCondition(message, class = "latents_bad_data", call = NULL))
  }
  whole <- function(v) all(is.finite(v)) &&
    all(abs(v - round(v)) < sqrt(.Machine$double.eps))
  if (is.numeric(response) && !is.matrix(response) && whole(response)) {
    response <- round(as.vector(response))
  }
  if (!is.null(levels)) {
    codes <- match(.category_text(response), levels)
    if (anyNA(codes)) {
      bad_data(sprintf(
        "The outcome has categories the model was not fitted with: %s.",
        paste(sprintf("`%s`", unique(.category_text(response)[is.na(codes)])),
              collapse = ", ")))
    }
    return(list(y = as.numeric(codes), trials = rep(1, length(codes))))
  }
  usable <- is.factor(response) || (is.character(response) && !is.matrix(response)) ||
    (is.numeric(response) && !is.matrix(response) && whole(response))
  if (!usable) {
    bad_data(paste("A nominal outcome must be a factor, text or whole-number",
                   "categories."))
  }
  kind <- if (is.ordered(response)) "ordered" else if (is.factor(response))
    "factor" else if (is.character(response)) "character" else "numeric"
  values <- if (is.factor(response)) levels(response) else sort(unique(response))
  labels <- .category_text(values)
  if (length(values) < 2L) {
    bad_data("A nominal outcome needs at least two observed categories.")
  }
  # A coefficient is named `<category>:<term>`, and terms hold `:` (x:z), so
  # a category with a `:` would make names ambiguous: "A:x:z" is category A's
  # x:z or category A:x's z (review 2026-12-11).
  if (any(grepl(":", labels, fixed = TRUE))) {
    bad_data(sprintf(paste(
      "A nominal outcome's categories name its coefficients as",
      "`<category>:<term>`, so they cannot contain `:`; rename %s."),
      paste(sprintf("`%s`", labels[grepl(":", labels, fixed = TRUE)]),
            collapse = ", ")))
  }
  list(y = as.numeric(match(.category_text(response), labels)),
       trials = rep(1, length(response)), levels = labels, values = values,
       kind = kind)
}

#' Number of linear predictors per class: C - 1 for a nominal outcome, else 1
#' @param spec The model specification.
#' @return A single integer.
#' @noRd
.mixture_n_equations <- function(spec) {
  if (identical(spec$family, "nominal")) spec$n_categories - 1L else 1L
}

#' Names of the coefficients a set of design columns gives every class
#'
#' The columns themselves, or for a nominal outcome `<category>:<term>` for
#' every category but the first, category-major.
#' @param spec The model specification.
#' @param columns Design column names.
#' @return A character vector.
#' @noRd
.mixture_coefficient_rows <- function(spec, columns) {
  if (!identical(spec$family, "nominal") || length(columns) == 0L) return(columns)
  m <- spec$n_categories - 1L
  paste0(rep(spec$category_levels[-1L], each = length(columns)), ":",
         rep(columns, m))
}

#' The category and term of each nominal coefficient name
#' @param spec The model specification.
#' @return A data frame with `label` (`<category>:<term>`), `category` and
#'   `term`, for the class-specific and the shared columns.
#' @noRd
.nominal_coefficient_key <- function(spec) {
  columns <- unique(c(colnames(spec$x), colnames(spec$z)))
  m <- spec$n_categories - 1L
  data.frame(label = .mixture_coefficient_rows(spec, columns),
             category = rep(spec$category_levels[-1L], each = length(columns)),
             term = rep(columns, m), stringsAsFactors = FALSE)
}

#' Move a centring of the design into every category's intercept
#'
#' Centring column j at c_j changes each category's intercept by c' beta
#' (class columns) plus c' gamma (shared columns), the fit being unchanged.
#' @param spec The model specification (before centring).
#' @param params The parameter list.
#' @param x_center,z_center Centres of the class-specific and shared columns.
#' @param sign `1` into the centred coordinates, `-1` back out of them.
#' @return The parameter list with the intercepts moved.
#' @noRd
.nominal_shift_intercepts <- function(spec, params, x_center, z_center, sign) {
  m <- spec$n_categories - 1L
  p <- ncol(spec$x)
  q <- ncol(spec$z)
  intercept <- match("(Intercept)", colnames(spec$x))
  shared <- if (q > 0L) drop(crossprod(z_center, matrix(params$common, q, m))) else
    numeric(m)
  moved <- vapply(seq_len(spec$n_classes), function(k) {
    drop(crossprod(x_center, matrix(params$beta[, k], p, m))) + shared
  }, numeric(m))
  rows <- intercept + (seq_len(m) - 1L) * p
  params$beta[rows, ] <- params$beta[rows, ] + sign * moved
  params
}

#' Every class's linear predictors of the categories but the first
#'
#' As `.mixture_linear_predictors()`, a predictor far from its origin (beyond
#' 1e6) is centred into the intercepts first, so the rows do not each lose
#' the cancellation of a large intercept against a large slope term.
#' @param spec The model specification.
#' @param params The parameter list.
#' @return A list of `K` matrices, each `n x (C - 1)`.
#' @noRd
.nominal_linear_predictors <- function(spec, params) {
  m <- spec$n_categories - 1L
  intercept <- match("(Intercept)", colnames(spec$x), nomatch = 0L)
  if (intercept > 0L && nrow(spec$x) > 0L &&
      (any(abs(spec$x) > 1e6) || any(abs(spec$z) > 1e6))) {
    far <- function(design) {
      centres <- .mixture_centre_columns(design, rep(TRUE, nrow(design)))
      centres[abs(centres) <= 1e6] <- 0
      centres
    }
    x_center <- far(spec$x)
    z_center <- far(spec$z)
    if (any(c(x_center, z_center) != 0)) {
      params <- .nominal_shift_intercepts(spec, params, x_center, z_center, 1)
      spec$x <- sweep(spec$x, 2L, x_center, "-")
      if (ncol(spec$z) > 0L) spec$z <- sweep(spec$z, 2L, z_center, "-")
    }
  }
  shared <- if (ncol(spec$z) > 0L) {
    spec$z %*% matrix(params$common, ncol(spec$z), m)
  } else matrix(0, nrow(spec$x), m)
  lapply(seq_len(spec$n_classes), function(k) {
    spec$x %*% matrix(params$beta[, k], ncol(spec$x), m) + shared
  })
}

#' Log category probabilities from the non-reference linear predictors
#'
#' The reference category's predictor is zero; the log normalizer is taken
#' about each row's largest predictor, so no exponential overflows, and is
#' subtracted from the predictors after that maximum, so it is not rounded
#' away against a large maximum (review 2026-12-11: predictors c(1e16, 1e16)
#' gave probabilities c(0, 1, 1)).
#' @param eta An `n x (C - 1)` matrix.
#' @return An `n x C` matrix of log probabilities.
#' @noRd
.nominal_log_probabilities <- function(eta) {
  full <- cbind(0, eta)
  top <- full[cbind(seq_len(nrow(full)), max.col(full, ties.method = "first"))]
  shifted <- full - top
  shifted - log(rowSums(exp(shifted)))
}

#' Every class's category probabilities, one matrix per class
#' @param spec The model specification.
#' @param params The parameter list.
#' @return A list of `K` matrices, each `n x C`, rows summing to one.
#' @noRd
.nominal_class_probabilities <- function(spec, params) {
  lapply(.nominal_linear_predictors(spec, params), function(eta) {
    exp(.nominal_log_probabilities(eta))
  })
}

#' Row-by-class log probabilities of the observed categories
#' @param spec The model specification.
#' @param params The parameter list.
#' @return An `n x K` matrix.
#' @noRd
.nominal_log_density <- function(spec, params) {
  observed <- cbind(seq_len(spec$n), spec$y)
  matrix(vapply(.nominal_linear_predictors(spec, params), function(eta) {
    .nominal_log_probabilities(eta)[observed]
  }, numeric(spec$n)), spec$n, spec$n_classes)
}

#' Indicators of the categories but the first, one column each
#' @param y Category codes.
#' @param n_categories Number of categories C.
#' @return An `n x (C - 1)` 0/1 matrix.
#' @noRd
.nominal_indicators <- function(y, n_categories) {
  outer(y, seq_len(n_categories)[-1L], `==`) * 1
}

#' Information of one class's multinomial logit, category-major
#'
#' Block (c, d) is sum_i w_i p_ic (1[c = d] - p_id) d_i d_i'.
#' @param design The rows' design (`n x r`).
#' @param weights Posterior weights of the class.
#' @param probability The class's probabilities of the categories but the
#'   first, `n x (C - 1)`.
#' @return An `(r (C - 1)) x (r (C - 1))` matrix.
#' @noRd
.nominal_information <- function(design, weights, probability) {
  m <- ncol(probability)
  rows <- lapply(seq_len(m), function(c) {
    do.call(cbind, lapply(seq_len(m), function(d) {
      crossprod(design, design *
                  (weights * probability[, c] * ((c == d) - probability[, d])))
    }))
  })
  do.call(rbind, rows)
}

#' Newton direction of a concave M-step, kept solvable
#'
#' As for the GLM families: a ridge far below the data scale keeps an empty
#' class solvable without moving a well-determined solution. When predictor
#' units make the diagonal span many orders of magnitude, that ridge would
#' swamp the smallest curvature, so the system is solved in
#' information-standardized coordinates instead.
#' @param information The information (minus the Hessian).
#' @param gradient The gradient.
#' @return The Newton direction.
#' @noRd
.mixture_newton_direction <- function(information, gradient) {
  diagonal <- diag(information)
  ridge <- 1e-10 * (1 + max(abs(diagonal)))
  if (any(ridge > 1e-7 * pmax(diagonal, .Machine$double.xmin))) {
    scale <- sqrt(pmax(diagonal, .Machine$double.xmin))
    standardized <- information / tcrossprod(scale)
    direction <- tryCatch(.mixture_solve(standardized, gradient / scale),
                          error = function(condition) {
      .mixture_solve(standardized + diag(1e-10, nrow(information)),
                     gradient / scale)
    })
    return(as.vector(direction / scale))
  }
  .mixture_solve(information + diag(ridge, nrow(information)), gradient)
}

#' M-step for a nominal regression mixture
#'
#' Newton-Raphson on the posterior-weighted complete-data log likelihood,
#' `sum_ik tau_ik log P_k(y_i)`, jointly over every class's coefficient
#' vectors and the shared coefficients (`common`), which couple the classes.
#' The objective is concave, so the Newton direction ascends; a step is
#' halved until the objective does not fall, so the update can only increase
#' the EM likelihood.
#'
#' @param spec The model specification.
#' @param params The current parameter list.
#' @param tau Row posteriors, `n x K`.
#' @param max_newton Maximum Newton iterations.
#' @return The parameter list with `beta` and `common` updated and
#'   `separation` set when a fitted logit is extreme.
#' @noRd
.nominal_update <- function(spec, params, tau, max_newton = 50L) {
  n_classes <- spec$n_classes
  m <- spec$n_categories - 1L
  p <- ncol(spec$x)
  q <- ncol(spec$z)
  r <- p + q
  # As the binomial and Poisson M-step: a predictor far from its origin is
  # centred into the intercepts, whose shift is undone at the end, so the
  # cross-products keep its spread (review 2026-12-11: x + 1e10 in place of a
  # 0/1 x lost 17 log-likelihood units).
  intercept <- match("(Intercept)", colnames(spec$x), nomatch = 0L)
  original <- spec
  x_center <- numeric(p)
  z_center <- numeric(q)
  if (intercept > 0L) {
    supported_rows <- rowSums(tau) > 0
    x_center <- .mixture_centre_columns(spec$x, supported_rows)
    z_center <- .mixture_centre_columns(spec$z, supported_rows)
  }
  centred <- any(c(x_center, z_center) != 0)
  if (centred) {
    params <- .nominal_shift_intercepts(spec, params, x_center, z_center, 1)
    spec$x <- sweep(spec$x, 2L, x_center, "-")
    if (q > 0L) spec$z <- sweep(spec$z, 2L, z_center, "-")
  }
  design <- cbind(spec$x, spec$z)
  indicators <- .nominal_indicators(spec$y, spec$n_categories)
  # Within a class's (r (C - 1)) coordinates, category-major: its own p
  # coefficients and the q shared ones of every category.
  own <- unlist(lapply(seq_len(m), function(c) (c - 1L) * r + seq_len(p)))
  shared <- unlist(lapply(seq_len(m), function(c) (c - 1L) * r + p + seq_len(q)))
  pack <- function(pars) c(as.vector(pars$beta), pars$common)
  unpack <- function(theta, pars) {
    pars$beta[] <- theta[seq_len(p * m * n_classes)]
    if (q > 0L) pars$common[] <- theta[p * m * n_classes + seq_len(q * m)]
    pars
  }
  objective <- function(pars) .mixture_regression_objective(spec, pars, tau)
  newton_step <- function(pars) {
    eta <- .nominal_linear_predictors(spec, pars)
    blocks <- lapply(seq_len(n_classes), function(k) {
      probability <- exp(.nominal_log_probabilities(eta[[k]]))[, -1L, drop = FALSE]
      list(gradient = as.vector(crossprod(design, tau[, k] * (indicators - probability))),
           information = .nominal_information(design, tau[, k], probability))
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
    .mixture_newton_direction(information, gradient)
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
      value <- objective(candidate)
      accepted <- is.finite(value) && value >= current - 1e-12 * (1 + abs(current))
      if (!accepted) step <- step / 2
    }
    if (!accepted) break
    gain <- value - current
    params <- candidate
    current <- value
    if (gain <= 1e-12 * (1 + abs(current)) || iteration >= max_newton) break
  }
  # A logit of a category against the reference keeps its meaning when a
  # predictor's units change; a raw slope does not.
  supported <- (spec$row_weights %||% rep(1, spec$n)) > 0
  params$separation <- any(vapply(.nominal_linear_predictors(spec, params), function(eta) {
    any(abs(eta[supported, , drop = FALSE]) > .mixture_extreme_predictor())
  }, logical(1)))
  if (centred) params <- .nominal_shift_intercepts(original, params, x_center, z_center, -1)
  params
}

#' Per-row scores of the nominal coefficients
#'
#' Fisher's identity: each row's score is its posterior-weighted
#' complete-data score, tau_ik (1[y_i = c] - p_ikc) x_i for class k and
#' category c, and the shared coefficients collect every class's.
#' @param spec The model specification.
#' @param params The parameter list.
#' @param tau Row posteriors.
#' @return A list of `regression` (`n x (p (C - 1) K)`, in packing order) and
#'   `common` (`n x (q (C - 1))`) score matrices.
#' @noRd
.nominal_regression_scores <- function(spec, params, tau) {
  m <- spec$n_categories - 1L
  indicators <- .nominal_indicators(spec$y, spec$n_categories)
  probabilities <- .nominal_class_probabilities(spec, params)
  residuals <- lapply(seq_len(spec$n_classes), function(k) {
    tau[, k] * (indicators - probabilities[[k]][, -1L, drop = FALSE])
  })
  by_category <- function(design, residual) {
    do.call(cbind, lapply(seq_len(m), function(c) design * residual[, c]))
  }
  list(regression = do.call(cbind, lapply(residuals, function(residual) {
         by_category(spec$x, residual)
       })),
       common = by_category(spec$z, Reduce(`+`, residuals)))
}

#' Residuals of one pooled nominal regression, reduced to one number per row
#'
#' The residual indicators of the categories but the first (`n x (C - 1)`)
#' projected on their first principal axis: the direction in which the rows
#' depart from the pooled fit the most, which is where classes that differ in
#' their category preferences separate. The sign is fixed by the axis's
#' largest element, so the start does not depend on the SVD's sign.
#' @param residual An `n x (C - 1)` matrix.
#' @return One number per row.
#' @noRd
.nominal_principal_residual <- function(residual) {
  centred <- sweep(residual, 2L, colMeans(residual))
  if (ncol(centred) == 1L) return(drop(centred))
  direction <- svd(centred, nu = 0L, nv = 1L)$v[, 1L]
  direction <- direction * sign(direction[which.max(abs(direction))])
  drop(centred %*% direction)
}

#' Pooled-fit residual indicators of a nominal outcome
#' @param spec The pooled specification.
#' @param params Its fitted parameters.
#' @return An `n x (C - 1)` matrix.
#' @noRd
.nominal_pooled_residuals <- function(spec, params) {
  .nominal_indicators(spec$y, spec$n_categories) -
    .nominal_class_probabilities(spec, params)[[1L]][, -1L, drop = FALSE]
}

#' Draw one outcome per row from its class's category probabilities
#' @param spec The model specification.
#' @param params The parameter list.
#' @param classes Each row's class.
#' @return Category values, as `.ordinal_categories()`.
#' @noRd
.nominal_draw <- function(spec, params, classes) {
  probabilities <- .nominal_class_probabilities(spec, params)
  chosen <- Reduce(`+`, lapply(seq_len(spec$n_classes), function(k) {
    probabilities[[k]] * (classes == k)
  }))
  .ordinal_categories(spec, .latents_draw_rows(chosen))
}

#' Category probabilities of every row under every class, as a tidy table
#' @param spec The (possibly new-data) specification.
#' @param params The parameter list.
#' @param priors Row-by-class prior probabilities.
#' @return A data frame, one row per data row, class and category: `row`,
#'   `class`, `category`, `prior`, `probability` (as the ordinal family's).
#' @noRd
.nominal_probability_table <- function(spec, params, priors) {
  n_categories <- spec$n_categories
  probabilities <- vapply(.nominal_class_probabilities(spec, params), identity,
                          matrix(0, spec$n, n_categories))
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

#' Category probabilities of every row, averaged over the classes
#' @param spec The (possibly new-data) specification.
#' @param params The parameter list.
#' @param weights Row-by-class weights summing to one per row (priors or
#'   posteriors).
#' @return An `n x C` matrix.
#' @noRd
.nominal_mixed_probabilities <- function(spec, params, weights) {
  probabilities <- .nominal_class_probabilities(spec, params)
  Reduce(`+`, lapply(seq_len(spec$n_classes), function(k) {
    probabilities[[k]] * weights[, k]
  }))
}

#' Category probabilities of every row under its class mixture, tidy
#' @param spec The (possibly new-data) specification.
#' @param params The parameter list.
#' @param priors Row-by-class prior probabilities.
#' @return A data frame, one row per data row and category: `row`,
#'   `category`, `probability`.
#' @noRd
.nominal_response_table <- function(spec, params, priors) {
  mixed <- .nominal_mixed_probabilities(spec, params, priors)
  data.frame(row = rep(spec$kept_rows, each = spec$n_categories),
             category = rep(spec$category_levels, spec$n),
             probability = as.vector(t(mixed)))
}

#' Fitted-values table of a nominal outcome
#'
#' One row per data row: the observed category, the most probable category
#' under the posterior-weighted class mixture (`fitted`) and under the most
#' likely class (`fitted_modal`), the posterior-weighted probability of the
#' observed category, and the most likely class.
#' @param x A nominal fit.
#' @return A data frame: `row`, `observed`, `fitted`, `fitted_modal`,
#'   `probability`, `class`.
#' @noRd
.nominal_fitted_table <- function(x) {
  spec <- x$spec
  tau <- x$expectation$tau
  modal <- max.col(tau, ties.method = "first")
  mixed <- .nominal_mixed_probabilities(spec, x$params, tau)
  modal_probabilities <- .nominal_mixed_probabilities(
    spec, x$params, outer(modal, seq_len(spec$n_classes), `==`) * 1)
  levels <- spec$category_levels
  data.frame(row = spec$kept_rows, observed = levels[spec$y],
             fitted = levels[max.col(mixed, ties.method = "first")],
             fitted_modal = levels[max.col(modal_probabilities, ties.method = "first")],
             probability = mixed[cbind(seq_len(spec$n), spec$y)],
             class = modal)
}
