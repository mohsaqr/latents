# Latent class factor analysis: discrete factors with ordered levels
# (Magidson and Vermunt 2001; Latent GOLD's DFactor module).
#
# Reached through `lca(factor_levels = )`. Each factor f has L_f ordered levels
# at the equally spaced scores 0, 1/(L_f - 1), ..., 1; the joint classes are
# the combinations of the levels, the factors are mutually independent, and
# each categorical indicator has a multinomial logit that is linear in the
# scores (first category the reference):
#   log P(y_j = k | c) / P(y_j = 1 | c) = a_jk + sum_f b_jfk * s_fc.
#
# The parameter vector is, in this order: for each factor the L_f - 1 logits
# of its level probabilities (level 1 the reference); for each indicator the
# (1 + F) x (K_j - 1) coefficients, category by category, the intercept first
# and then one loading per factor.

#' Layout of the joint classes of a discrete factor model
#'
#' @param factor_levels Integer vector, the number of levels of each factor.
#' @return A list with `grid` (joint classes by factors, the level of each
#'   factor), `scores` (the same shape, the equally spaced scores in 0..1) and
#'   `design` (joint classes by `1 + F`: a column of ones and the scores).
#' @noRd
.latents_dfactor_layout <- function(factor_levels) {
  grid <- as.matrix(expand.grid(lapply(factor_levels, seq_len),
                                KEEP.OUT.ATTRS = FALSE))
  dimnames(grid) <- list(NULL, sprintf("factor_%d", seq_along(factor_levels)))
  scores <- sweep(grid - 1, 2L, factor_levels - 1L, "/")
  list(grid = grid, scores = scores, design = cbind(intercept = 1, scores))
}

#' Split the parameter vector of a discrete factor model
#'
#' @param theta The parameter vector (see the file header for its order).
#' @param spec The model specification built by `.latents_dfactor_spec()`.
#' @return A list with `level_logits` (one vector of `L_f - 1` logits per
#'   factor) and `coefficients` (one `(1 + F)` by `(K_j - 1)` matrix per
#'   indicator).
#' @noRd
.latents_dfactor_unpack <- function(theta, spec) {
  list(level_logits = lapply(spec$index$levels, \(at) theta[at]),
       coefficients = Map(\(at, n_categories)
                          matrix(theta[at], nrow = ncol(spec$layout$design),
                                 ncol = n_categories - 1L),
                          spec$index$items, spec$n_categories))
}

#' Probabilities from logits against a reference category at zero
#'
#' @param logits Matrix, one row per distribution, the non-reference logits.
#' @return Matrix with one more column, rows summing to one; computed with the
#'   row maximum subtracted so large logits do not overflow.
#' @noRd
.latents_dfactor_softmax <- function(logits) {
  full <- cbind(0, logits)
  shifted <- exp(full - apply(full, 1L, max))
  shifted / rowSums(shifted)
}

#' Model-implied quantities of a discrete factor model
#'
#' @inheritParams .latents_dfactor_unpack
#' @return A list with `level_probabilities` (one vector per factor),
#'   `class_log_prior` (one per joint class) and `item_probabilities` (one
#'   joint-classes-by-categories matrix per indicator).
#' @noRd
.latents_dfactor_implied <- function(theta, spec) {
  parts <- .latents_dfactor_unpack(theta, spec)
  level_probabilities <- lapply(parts$level_logits,
                                \(logits) drop(.latents_dfactor_softmax(rbind(logits))))
  log_prior <- Reduce(`+`, Map(\(probability, level) log(probability)[level],
                               level_probabilities,
                               asplit(spec$layout$grid, 2L)))
  list(level_probabilities = level_probabilities,
       class_log_prior = unname(log_prior),
       item_probabilities = lapply(parts$coefficients, \(coefficient)
                                   .latents_dfactor_softmax(spec$layout$design %*% coefficient)))
}

#' Row log likelihoods and posteriors of a discrete factor model
#'
#' Missing cells contribute nothing (the observed-data likelihood under
#' ignorable missingness).
#'
#' @inheritParams .latents_dfactor_unpack
#' @return A list with `log_likelihood` (one per row), `posteriors` (rows by
#'   joint classes) and `implied` (`.latents_dfactor_implied()`).
#' @noRd
.latents_dfactor_rows <- function(theta, spec) {
  implied <- .latents_dfactor_implied(theta, spec)
  n_classes <- nrow(spec$layout$grid)
  contributions <- Map(function(code, probability) {
    contribution <- matrix(0, length(code), n_classes)
    observed <- !is.na(code)
    contribution[observed, ] <- t(log(probability))[code[observed], , drop = FALSE]
    contribution
  }, asplit(spec$codes, 2L), implied$item_probabilities)
  joint <- sweep(Reduce(`+`, contributions), 2L, implied$class_log_prior, "+")
  # log-sum-exp over the joint classes
  top <- apply(joint, 1L, max)
  row_log <- top + log(rowSums(exp(joint - top)))
  list(log_likelihood = row_log, posteriors = exp(joint - row_log), implied = implied)
}

#' Log likelihood of a discrete factor model
#'
#' @inheritParams .latents_dfactor_unpack
#' @return The log likelihood, a single number.
#' @noRd
.latents_dfactor_loglik <- function(theta, spec) {
  sum(.latents_dfactor_rows(theta, spec)$log_likelihood)
}

#' Per-observation scores of a discrete factor model
#'
#' The analytic derivative of every row's log likelihood with respect to the
#' parameter vector: for a level logit the posterior probability of the level
#' minus its prior probability; for an indicator coefficient the posterior
#' mean over the joint classes of (indicator of the category minus its
#' probability) times the design value.
#'
#' @inheritParams .latents_dfactor_unpack
#' @param rows `NULL`, or a precomputed `.latents_dfactor_rows()` result.
#' @return A rows-by-parameters matrix.
#' @noRd
.latents_dfactor_scores <- function(theta, spec, rows = NULL) {
  rows <- rows %||% .latents_dfactor_rows(theta, spec)
  posteriors <- rows$posteriors
  design <- spec$layout$design
  level_scores <- Map(function(level, probability) {
    marginal <- posteriors %*% outer(level, seq_along(probability), `==`)
    sweep(marginal, 2L, probability, "-")[, -1L, drop = FALSE]
  }, asplit(spec$layout$grid, 2L), rows$implied$level_probabilities)
  item_scores <- Map(function(code, probability) {
    observed <- !is.na(code)
    per_category <- lapply(seq_len(ncol(probability))[-1L], function(category) {
      residual <- outer(as.numeric(observed & code %in% category),
                        rep(1, nrow(probability))) -
        outer(as.numeric(observed), probability[, category])
      (posteriors * residual) %*% design
    })
    do.call(cbind, per_category)
  }, asplit(spec$codes, 2L), rows$implied$item_probabilities)
  unname(do.call(cbind, c(level_scores, item_scores)))
}

#' One EM step of a discrete factor model
#'
#' The level probabilities have a closed form (the mean marginal posterior).
#' The indicator coefficients take one Newton step on the expected
#' complete-data log likelihood, a multinomial logit weighted by the posterior
#' counts, halved until that expected log likelihood does not decrease
#' (a generalized EM step, so the log likelihood never decreases).
#'
#' @inheritParams .latents_dfactor_unpack
#' @return A list with `theta` (the updated vector) and `log_likelihood` (of
#'   the vector passed in).
#' @noRd
.latents_dfactor_em_step <- function(theta, spec) {
  rows <- .latents_dfactor_rows(theta, spec)
  posteriors <- rows$posteriors
  parts <- .latents_dfactor_unpack(theta, spec)
  design <- spec$layout$design
  level_logits <- lapply(asplit(spec$layout$grid, 2L), function(level) {
    share <- colSums(posteriors %*% outer(level, seq_len(max(level)), `==`))
    share <- pmax(share / sum(share), 1e-12)
    log(share[-1L] / share[[1L]])
  })
  coefficients <- Map(function(code, coefficient, n_categories) {
    observed <- !is.na(code)
    counts <- crossprod(posteriors[observed, , drop = FALSE],
                        outer(code[observed], seq_len(n_categories), `==`))
    totals <- rowSums(counts)
    expected <- \(value) sum(counts * log(pmax(.latents_dfactor_softmax(design %*% value),
                                               1e-300)))
    probability <- .latents_dfactor_softmax(design %*% coefficient)
    gradient <- as.vector(crossprod(design, counts[, -1L, drop = FALSE] -
                                      totals * probability[, -1L, drop = FALSE]))
    information <- Reduce(`+`, lapply(seq_len(nrow(design)), function(class) {
      p <- probability[class, -1L]
      totals[[class]] * kronecker(diag(p, length(p)) - tcrossprod(p),
                                  tcrossprod(design[class, ]))
    }))
    # The ridge keeps the step defined when a category is empty in every
    # class; it does not move the fixed point (a zero gradient stays zero).
    step <- solve(information + diag(1e-8, length(gradient)), gradient)
    before <- expected(coefficient)
    # The first of the halved steps that does not lower it; none, no move.
    halving <- Position(\(h) expected(coefficient + step / 2^h) >= before,
                        seq_len(21L) - 1L)
    if (is.na(halving)) return(coefficient)
    coefficient + step / 2^halving
  }, asplit(spec$codes, 2L), parts$coefficients, spec$n_categories)
  list(theta = c(unlist(level_logits, use.names = FALSE),
                 unlist(coefficients, use.names = FALSE)),
       log_likelihood = sum(rows$log_likelihood))
}

#' Run EM for a discrete factor model from one start
#'
#' @inheritParams .latents_dfactor_unpack
#' @param max_iter Maximum number of EM steps.
#' @param tol Convergence tolerance on the change in the log likelihood.
#' @return A list with `theta`, `log_likelihood`, `iterations`, `converged`.
#' @noRd
.latents_dfactor_em <- function(theta, spec, max_iter, tol) {
  previous <- -Inf
  iteration <- 0L
  converged <- FALSE
  # A loop on purpose: each EM step needs the result of the one before it and
  # stops on a convergence test.
  while (iteration < max_iter) {
    step <- .latents_dfactor_em_step(theta, spec)
    iteration <- iteration + 1L
    if (abs(step$log_likelihood - previous) < tol) {
      converged <- TRUE
      break
    }
    previous <- step$log_likelihood
    theta <- step$theta
  }
  list(theta = theta, log_likelihood = .latents_dfactor_loglik(theta, spec),
       iterations = iteration, converged = converged)
}

#' A random starting vector for a discrete factor model
#'
#' Equal level probabilities; loadings drawn from N(0, 2^2); intercepts set so
#' the logit at the middle score equals the observed marginal logit.
#'
#' @param spec The model specification.
#' @return A parameter vector.
#' @noRd
.latents_dfactor_start <- function(spec) {
  n_terms <- ncol(spec$layout$design)
  coefficients <- Map(function(code, n_categories) {
    share <- (tabulate(code[!is.na(code)], n_categories) + 0.5)
    marginal <- log(share[-1L] / share[[1L]])
    loadings <- matrix(stats::rnorm((n_terms - 1L) * (n_categories - 1L), sd = 2),
                       nrow = n_terms - 1L)
    rbind(marginal - colSums(loadings) / 2, loadings)
  }, asplit(spec$codes, 2L), spec$n_categories)
  c(rep(0, sum(spec$factor_levels - 1L)), unlist(coefficients, use.names = FALSE))
}

#' Turn every factor to its reported direction
#'
#' A factor read from its top level down is the same model: the intercepts
#' become intercept + loading, the loadings change sign and the level
#' probabilities reverse. Each factor is reported in the direction in which
#' the sum of its loadings is not negative.
#'
#' @inheritParams .latents_dfactor_unpack
#' @return The parameter vector of the same model in the reported direction.
#' @noRd
.latents_dfactor_orient <- function(theta, spec) {
  parts <- .latents_dfactor_unpack(theta, spec)
  flip <- vapply(seq_along(spec$factor_levels), function(factor) {
    sum(vapply(parts$coefficients, \(coefficient) sum(coefficient[factor + 1L, ]),
               numeric(1))) < 0
  }, logical(1))
  level_logits <- Map(function(logits, turned) {
    if (!turned) return(logits)
    full <- rev(c(0, logits))
    full[-1L] - full[[1L]]
  }, parts$level_logits, flip)
  coefficients <- lapply(parts$coefficients, function(coefficient) {
    coefficient[1L, ] <- coefficient[1L, ] +
      colSums(coefficient[-1L, , drop = FALSE] * flip)
    coefficient[-1L, ] <- coefficient[-1L, , drop = FALSE] * ifelse(flip, -1, 1)
    coefficient
  })
  c(unlist(level_logits, use.names = FALSE), unlist(coefficients, use.names = FALSE))
}

#' Covariance matrix of the estimates of a discrete factor model
#'
#' The inverse observed information; the information is the central
#' difference of the analytic score.
#'
#' @inheritParams .latents_dfactor_unpack
#' @return The covariance matrix, or `NULL` with a `latents_singular_information`
#'   warning when the information is not positive definite.
#' @noRd
.latents_dfactor_vcov <- function(theta, spec) {
  total_score <- \(value) colSums(.latents_dfactor_scores(value, spec))
  jacobian <- vapply(seq_along(theta), function(index) {
    step <- 1e-5 * (1 + abs(theta[[index]]))
    shift <- replace(numeric(length(theta)), index, step)
    (total_score(theta + shift) - total_score(theta - shift)) / (2 * step)
  }, numeric(length(theta)))
  information <- -(jacobian + t(jacobian)) / 2
  eigenvalues <- eigen(information, symmetric = TRUE, only.values = TRUE)$values
  if (!all(is.finite(eigenvalues)) ||
      min(eigenvalues) <= max(abs(eigenvalues)) * 1e-10) {
    warning(warningCondition(paste(
      "The information matrix of the discrete factor model is not positive",
      "definite (a response probability at 0 or 1, or an empty level), so",
      "standard errors are not reported."),
      class = "latents_singular_information", call = NULL))
    return(NULL)
  }
  chol2inv(chol(information))
}

#' Fit a latent class factor model with discrete ordered factors
#'
#' The engine behind `lca(factor_levels = )`.
#'
#' @param data,vars As in `lca()`.
#' @param factor_levels Integer vector, the number of levels of each factor.
#' @param n_classes `NULL`, or the number of joint classes, which must equal
#'   `prod(factor_levels)`.
#' @param call The call recorded on the fit.
#' @param n_starts Number of random starts.
#' @param max_iter Maximum number of EM steps per start.
#' @param tol Convergence tolerance on the change in the log likelihood.
#' @param seed `NULL`, or a seed set for the starts and restored afterwards.
#' @param missing `"error"` refuses missing indicator values; `"fiml"` lets a
#'   missing cell contribute nothing to the likelihood.
#' @param ... Refused: no other `lca()` argument applies to this model.
#' @return A `latents_discrete_factors` object.
#' @noRd
.latents_discrete_factors <- function(data, vars, factor_levels, n_classes = NULL,
                                      call = NULL, n_starts = 10L,
                                      max_iter = 2000L, tol = 1e-9, seed = NULL,
                                      missing = c("error", "fiml"), ...) {
  unused <- ...names()
  .latents_require(
    "`factor_levels` must be whole numbers of 2 or more, one per discrete factor." =
      is.numeric(factor_levels) && length(factor_levels) >= 1L &&
      !anyNA(factor_levels) && all(factor_levels >= 2) &&
      all(factor_levels == round(factor_levels)),
    "`vars` must be a character vector of column names" =
      is.character(vars) && length(vars) >= 1L && !anyNA(vars) && !anyDuplicated(vars),
    "`n_starts` must be a single positive whole number." =
      is.numeric(n_starts) && length(n_starts) == 1L && is.finite(n_starts) &&
      n_starts >= 1,
    "`max_iter` must be a single positive whole number." =
      is.numeric(max_iter) && length(max_iter) == 1L && is.finite(max_iter) &&
      max_iter >= 1,
    "`tol` must be a single positive number." =
      is.numeric(tol) && length(tol) == 1L && is.finite(tol) && tol > 0)
  if (length(unused) > 0L || ...length() > 0L) {
    stop(errorCondition(sprintf(paste(
      "With `factor_levels`, `lca()` takes `n_starts`, `max_iter`, `tol`,",
      "`seed` and `missing` only; %s cannot be combined with discrete factors."),
      paste(sprintf("`%s`", unused), collapse = ", ")),
      class = "latents_bad_argument", call = NULL))
  }
  factor_levels <- as.integer(factor_levels)
  if (!is.null(n_classes)) {
    .latents_require(
      "`n_classes` must equal the number of joint classes, `prod(factor_levels)`; leave it out with `factor_levels`." =
        is.numeric(n_classes) && length(n_classes) == 1L &&
        isTRUE(n_classes == prod(factor_levels)))
  }
  absent <- setdiff(vars, names(data))
  if (length(absent) > 0L) {
    stop(errorCondition(sprintf("`vars` names columns that are not in `data`: %s.",
                                paste(absent, collapse = ", ")),
                        class = "latents_bad_argument", call = NULL))
  }
  missing <- .latents_match_arg(missing, c("error", "fiml"), "missing")
  frame <- data[vars]
  if (identical(missing, "error") && anyNA(frame)) {
    stop(errorCondition(paste(
      "The indicators have missing values. Use `missing = \"fiml\"` to fit on",
      "the observed responses."), class = "latents_bad_data", call = NULL))
  }
  encoded <- .multilpa_encode_categorical(frame)
  spec <- list(codes = unclass(encoded$codes), levels = encoded$levels,
               n_categories = encoded$n_categories, vars = vars,
               factor_levels = factor_levels,
               layout = .latents_dfactor_layout(factor_levels))
  n_terms <- ncol(spec$layout$design)
  level_end <- cumsum(factor_levels - 1L)
  item_end <- level_end[[length(level_end)]] + cumsum(n_terms * (spec$n_categories - 1L))
  spec$index <- list(
    levels = Map(seq.int, level_end - (factor_levels - 1L) + 1L, level_end),
    items = Map(seq.int, item_end - n_terms * (spec$n_categories - 1L) + 1L, item_end))
  n_parameters <- item_end[[length(item_end)]]

  if (!is.null(seed)) {
    # Restore the caller's random stream after the seeded starts.
    old_seed <- if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
      get(".Random.seed", envir = globalenv(), inherits = FALSE)
    }
    on.exit(if (is.null(old_seed)) {
      rm(".Random.seed", envir = globalenv())
    } else {
      assign(".Random.seed", old_seed, envir = globalenv())
    }, add = TRUE, after = FALSE)
    set.seed(seed)
  }
  starts <- lapply(seq_len(n_starts), \(start) .latents_dfactor_start(spec))
  runs <- lapply(starts, .latents_dfactor_em, spec = spec, max_iter = max_iter, tol = tol)
  log_likelihoods <- vapply(runs, `[[`, numeric(1), "log_likelihood")
  if (!any(is.finite(log_likelihoods))) {
    stop(errorCondition("No start of the discrete factor model gave a finite log likelihood.",
                        class = "latents_no_valid_start", call = NULL))
  }
  best <- runs[[which.max(log_likelihoods)]]
  # Polish the best start by quasi-Newton with the analytic score, so the
  # reported solution is a stationary point and not only an EM stall.
  polished <- stats::optim(
    best$theta, fn = \(value) -.latents_dfactor_loglik(value, spec),
    gr = \(value) -colSums(.latents_dfactor_scores(value, spec)),
    method = "BFGS", control = list(maxit = 500L, reltol = 1e-14))
  theta <- if (is.finite(polished$value) && -polished$value >= best$log_likelihood) {
    polished$par
  } else best$theta
  theta <- .latents_dfactor_orient(theta, spec)
  rows <- .latents_dfactor_rows(theta, spec)
  n <- nrow(spec$codes)
  gradient <- colSums(.latents_dfactor_scores(theta, spec, rows))
  # Convergence is judged on the reported solution: it is a stationary point
  # of the log likelihood when the score per observation vanishes, whether EM
  # met its own tolerance or the quasi-Newton polish finished the work.
  converged <- all(is.finite(gradient)) && max(abs(gradient)) / n < 1e-6
  if (!converged) {
    warning(warningCondition(sprintf(paste(
      "The discrete factor model did not converge (%d EM steps and a",
      "quasi-Newton polish; largest score per observation %.2g). Raise",
      "`max_iter` or `n_starts`."),
      best$iterations, max(abs(gradient)) / n),
      class = "latents_no_converge", call = NULL))
  }
  log_likelihood <- sum(rows$log_likelihood)
  structure(list(
    call = call, vars = vars, factor_levels = factor_levels, spec = spec,
    estimates = theta, vcov = .latents_dfactor_vcov(theta, spec),
    log_likelihood = log_likelihood, n_parameters = n_parameters, n = n,
    aic = -2 * log_likelihood + 2 * n_parameters,
    bic = -2 * log_likelihood + log(n) * n_parameters,
    posteriors = rows$posteriors, converged = converged,
    iterations = best$iterations,
    start_log_likelihoods = log_likelihoods),
    class = "latents_discrete_factors")
}

#' Intercepts and loadings of a discrete factor model as a table
#'
#' @param x A `latents_discrete_factors` fit.
#' @return A data frame, one row per coefficient: `indicator`, `category`,
#'   `term` (`"intercept"` or `"loading"`), `factor` (`NA` for an intercept),
#'   `estimate`, `se`, `z`, `p`.
#' @noRd
.latents_dfactor_parameters <- function(x) {
  spec <- x$spec
  n_factors <- length(spec$factor_levels)
  se <- if (is.null(x$vcov)) rep(NA_real_, length(x$estimates)) else sqrt(diag(x$vcov))
  layout <- do.call(rbind, Map(function(indicator, levels, at) {
    categories <- levels[-1L]
    data.frame(indicator = indicator,
               category = rep(categories, each = n_factors + 1L),
               term = rep(c("intercept", rep("loading", n_factors)), length(categories)),
               factor = rep(c(NA_integer_, seq_len(n_factors)), length(categories)),
               at = at, stringsAsFactors = FALSE)
  }, spec$vars, spec$levels, spec$index$items))
  estimate <- x$estimates[layout$at]
  z <- estimate / se[layout$at]
  data.frame(indicator = layout$indicator, category = layout$category,
             term = layout$term, factor = layout$factor, estimate = estimate,
             se = se[layout$at], z = z, p = 2 * stats::pnorm(-abs(z)),
             row.names = NULL, stringsAsFactors = FALSE)
}

#' Level probabilities of a discrete factor model as a table
#'
#' @param x A `latents_discrete_factors` fit.
#' @return A data frame, one row per level of each factor: `factor`, `level`,
#'   `score`, `probability`, `se` (delta method from the level logits).
#' @noRd
.latents_dfactor_levels <- function(x) {
  spec <- x$spec
  implied <- .latents_dfactor_implied(x$estimates, spec)
  do.call(rbind, Map(function(factor, probability, at) {
    # d p / d logit for the non-reference logits: (diag(p) - p p')[, -1]
    jacobian <- (diag(probability, length(probability)) -
                   tcrossprod(probability))[, -1L, drop = FALSE]
    se <- if (is.null(x$vcov)) rep(NA_real_, length(probability)) else {
      sqrt(pmax(rowSums((jacobian %*% x$vcov[at, at, drop = FALSE]) * jacobian), 0))
    }
    data.frame(factor = factor, level = seq_along(probability),
               score = (seq_along(probability) - 1) / (length(probability) - 1),
               probability = probability, se = se)
  }, seq_along(spec$factor_levels), implied$level_probabilities, spec$index$levels))
}

#' Joint classes of a discrete factor model as a table
#'
#' @param x A `latents_discrete_factors` fit.
#' @return A data frame, one row per joint class: `class`, one `factor_<f>`
#'   column with the level of each factor, `probability`.
#' @noRd
.latents_dfactor_classes <- function(x) {
  grid <- x$spec$layout$grid
  data.frame(class = seq_len(nrow(grid)), grid,
             probability = exp(.latents_dfactor_implied(x$estimates, x$spec)$class_log_prior))
}

#' Implied response probabilities of a discrete factor model as a table
#'
#' @param x A `latents_discrete_factors` fit.
#' @return A data frame, one row per indicator, category and joint class:
#'   `indicator`, `category`, `class`, one `factor_<f>` column with the level
#'   of each factor, `probability`.
#' @noRd
.latents_dfactor_probabilities <- function(x) {
  spec <- x$spec
  grid <- spec$layout$grid
  implied <- .latents_dfactor_implied(x$estimates, spec)
  do.call(rbind, Map(function(indicator, levels, probability) {
    at <- rep(seq_len(nrow(grid)), times = length(levels))
    data.frame(indicator = indicator, category = rep(levels, each = nrow(grid)),
               class = at, grid[at, , drop = FALSE],
               probability = as.vector(probability),
               row.names = NULL, stringsAsFactors = FALSE)
  }, spec$vars, spec$levels, implied$item_probabilities))
}

#' Posterior classification of a discrete factor model as a table
#'
#' @param x A `latents_discrete_factors` fit.
#' @return A data frame, one row per observation: `observation`, `class` (the
#'   modal joint class), for each factor `factor_<f>` (its modal level, from
#'   the marginal posterior) and `score_<f>` (its posterior mean score), and
#'   `probability_<c>`, the posterior probability of each joint class.
#' @noRd
.latents_dfactor_posteriors <- function(x) {
  layout <- x$spec$layout
  posteriors <- x$posteriors
  modal <- as.data.frame(lapply(asplit(layout$grid, 2L), function(level) {
    max.col(posteriors %*% outer(level, seq_len(max(level)), `==`), ties.method = "first")
  }))
  mean_score <- as.data.frame(posteriors %*% layout$scores)
  names(mean_score) <- sub("^factor", "score", colnames(layout$grid))
  joint <- as.data.frame(posteriors)
  names(joint) <- sprintf("probability_%d", seq_len(ncol(posteriors)))
  data.frame(observation = seq_len(nrow(posteriors)),
             class = max.col(posteriors, ties.method = "first"),
             modal, mean_score, joint)
}

#' @noRd
#' @export
as.data.frame.latents_discrete_factors <- function(x, row.names = NULL, optional = FALSE,
                                                   what = c("parameters", "levels",
                                                            "classes", "probabilities",
                                                            "posteriors"), ...) {
  what <- .latents_match_arg(what, c("parameters", "levels", "classes",
                                     "probabilities", "posteriors"), "what")
  switch(what,
         parameters = .latents_dfactor_parameters(x),
         levels = .latents_dfactor_levels(x),
         classes = .latents_dfactor_classes(x),
         probabilities = .latents_dfactor_probabilities(x),
         posteriors = .latents_dfactor_posteriors(x))
}

#' @noRd
#' @export
print.latents_discrete_factors <- function(x, digits = 3L, ...) {
  cat(sprintf("Latent class factor model: %d discrete factor%s with %s ordered levels\n",
              length(x$factor_levels), if (length(x$factor_levels) > 1L) "s" else "",
              paste(x$factor_levels, collapse = " and ")))
  cat(sprintf("%d observations, %d indicators, %d parameters%s\n", x$n, length(x$vars),
              x$n_parameters, if (x$converged) "" else " (not converged)"))
  cat(sprintf("Log likelihood %.3f, AIC %.3f, BIC %.3f\n\n", x$log_likelihood, x$aic, x$bic))
  cat("Level probabilities\n")
  print(format(.latents_dfactor_levels(x), digits = digits), row.names = FALSE)
  cat("\nIntercepts and loadings (logits; first category the reference)\n")
  print(format(.latents_dfactor_parameters(x), digits = digits), row.names = FALSE)
  cat("\nas.data.frame(x, what = ) returns \"parameters\", \"levels\", \"classes\",",
      "\"probabilities\" or \"posteriors\".\n")
  invisible(x)
}

#' @noRd
#' @export
logLik.latents_discrete_factors <- function(object, ...) {
  structure(object$log_likelihood, df = object$n_parameters, nobs = object$n,
            class = "logLik")
}
