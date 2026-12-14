# Latent class models with several class variables (ledger LCA-14).
#
# Two categorical latent variables, each measured by its own categorical
# indicators. The joint distribution of the two class variables is a full
# table (saturated) or the product of its margins (independent). The
# saturated table is the same model as the multinomial regression of the
# second class variable on the first; the logits are a reparametrisation
# reported by `as.data.frame(x, what = "regression")`.
#
# The model is an ordinary latent class model with C1 * C2 classes whose item
# probabilities are equal across the joint classes that share the class of
# the item's own variable. The EM below works on that joint table directly.

#' Stop with a `latents_bad_argument` condition
#' @param ... Passed to [sprintf()].
#' @return Never returns.
#' @noRd
.scv_bad_argument <- function(...) {
  stop(errorCondition(sprintf(...), class = "latents_bad_argument", call = NULL))
}

#' Check and name the class variables of a several-class-variable model
#' @param data The data frame.
#' @param class_variables Named list of indicator-name vectors.
#' @param n_classes Number of classes per class variable.
#' @param vars `NULL`, or the `vars` argument of `lca()`.
#' @return A list with `class_variables` and `n_classes`, both named.
#' @noRd
.scv_check_design <- function(data, class_variables, n_classes, vars = NULL) {
  labels <- names(class_variables)
  indicators <- unlist(class_variables, use.names = FALSE)
  stopifnot(
    "`class_variables` must be a named list of indicator names, one entry per class variable" =
      is.list(class_variables) && !is.null(labels) && !anyNA(labels) &&
      all(nzchar(labels)) && !anyDuplicated(labels) &&
      all(vapply(class_variables, function(set) {
        is.character(set) && length(set) >= 1L && !anyNA(set)
      }, logical(1L))),
    "`n_classes` must give one number of classes (2 or more) per class variable" =
      is.numeric(n_classes) && length(n_classes) == length(class_variables) &&
      all(is.finite(n_classes)) && all(n_classes >= 2) &&
      all(abs(n_classes - round(n_classes)) < sqrt(.Machine$double.eps))
  )
  if (length(class_variables) != 2L) {
    .scv_bad_argument(paste(
      "`class_variables` must name exactly two class variables; %d were given.",
      "Models with more class variables are not available yet."),
      length(class_variables))
  }
  reserved <- intersect(labels, c("probability", "observation", "class",
                                  "class_variable"))
  if (length(reserved) > 0L) {
    .scv_bad_argument("A class variable cannot be named `%s`.", reserved[[1L]])
  }
  if (anyDuplicated(indicators)) {
    .scv_bad_argument(
      "Each indicator measures one class variable; `%s` is named more than once.",
      indicators[duplicated(indicators)][[1L]])
  }
  absent <- setdiff(indicators, names(data))
  if (length(absent) > 0L) {
    .scv_bad_argument("`class_variables` names columns that `data` does not have: %s.",
                      paste(sprintf("`%s`", absent), collapse = ", "))
  }
  if (!is.null(vars) && !setequal(vars, indicators)) {
    .scv_bad_argument(paste(
      "`vars` and `class_variables` name different indicators. With",
      "`class_variables`, `vars` can be left out."))
  }
  if (!is.null(names(n_classes))) {
    if (!setequal(names(n_classes), labels)) {
      .scv_bad_argument("The names of `n_classes` must be those of `class_variables`: %s.",
                        paste(sprintf("`%s`", labels), collapse = ", "))
    }
    n_classes <- n_classes[labels]
  }
  list(class_variables = class_variables,
       n_classes = stats::setNames(as.integer(round(n_classes)), labels))
}

#' Encode the indicators of one class variable as integer codes
#' @param data The data frame.
#' @param indicators Indicator names.
#' @return A list with `codes` (observations-by-indicators integer matrix, `NA`
#'   where unobserved) and `levels` (named list of category labels).
#' @noRd
.scv_encode <- function(data, indicators) {
  levels <- lapply(stats::setNames(indicators, indicators), function(indicator) {
    value <- data[[indicator]]
    found <- if (is.factor(value)) levels(droplevels(value)) else
      as.character(sort(unique(value[!is.na(value)])))
    if (length(found) < 2L) {
      stop(errorCondition(sprintf(
        "Indicator `%s` has fewer than two observed categories.", indicator),
        class = "latents_bad_data", call = NULL))
    }
    found
  })
  codes <- vapply(indicators, function(indicator) {
    match(as.character(data[[indicator]]), levels[[indicator]])
  }, integer(nrow(data)))
  list(codes = matrix(codes, nrow(data), length(indicators),
                      dimnames = list(NULL, indicators)), levels = levels)
}

#' Log density of one class variable's indicators given each of its classes
#' @param codes Observations-by-indicators integer matrix.
#' @param probabilities List of classes-by-categories matrices, one per indicator.
#' @return An observations-by-classes matrix; unobserved indicators contribute 0.
#' @noRd
.scv_log_density <- function(codes, probabilities) {
  n_classes <- nrow(probabilities[[1L]])
  Reduce(`+`, lapply(seq_len(ncol(codes)), function(indicator) {
    code <- codes[, indicator]
    observed <- !is.na(code)
    contribution <- matrix(0, nrow(codes), n_classes)
    contribution[observed, ] <-
      t(log(probabilities[[indicator]]))[code[observed], , drop = FALSE]
    contribution
  }))
}

#' Index of each joint class on the two class variables
#' @param sizes The two numbers of classes.
#' @return A list of two integer vectors of length `prod(sizes)`; joint class
#'   `k` is class `first[k]` of the first variable and `second[k]` of the second.
#' @noRd
.scv_cells <- function(sizes) {
  list(rep(seq_len(sizes[[1L]]), times = sizes[[2L]]),
       rep(seq_len(sizes[[2L]]), each = sizes[[1L]]))
}

#' Expectation step on the joint table
#' @param codes List of two code matrices.
#' @param probabilities List of two lists of item-probability matrices.
#' @param joint The joint class probabilities as a vector over the cells.
#' @param sizes The two numbers of classes.
#' @return A list with `log_likelihood`, `posterior` (observations by joint
#'   classes) and `marginal` (list of two observations-by-classes matrices).
#' @noRd
.scv_expectation <- function(codes, probabilities, joint, sizes) {
  cells <- .scv_cells(sizes)
  densities <- Map(.scv_log_density, codes, probabilities)
  log_joint <- densities[[1L]][, cells[[1L]], drop = FALSE] +
    densities[[2L]][, cells[[2L]], drop = FALSE] +
    rep(log(joint), each = nrow(codes[[1L]]))
  peak <- do.call(pmax, as.data.frame(log_joint))
  row_log <- peak + log(rowSums(exp(log_joint - peak)))
  posterior <- exp(log_joint - row_log)
  marginal <- Map(function(cell, size) {
    posterior %*% (outer(cell, seq_len(size), `==`) * 1)
  }, cells, sizes)
  list(log_likelihood = sum(row_log), posterior = posterior, marginal = marginal)
}

#' Maximisation step
#' @param codes List of two code matrices.
#' @param expectation The result of `.scv_expectation()`.
#' @param n_categories List of two integer vectors of category counts.
#' @param association `"saturated"` or `"independent"`.
#' @return A list with `probabilities` and `joint`.
#' @noRd
.scv_maximize <- function(codes, expectation, n_categories, association) {
  probabilities <- Map(function(code_matrix, posterior, categories) {
    lapply(seq_len(ncol(code_matrix)), function(indicator) {
      code <- code_matrix[, indicator]
      observed <- !is.na(code)
      counts <- crossprod(
        posterior[observed, , drop = FALSE],
        outer(code[observed], seq_len(categories[[indicator]]), `==`) * 1)
      counts / rowSums(counts)
    })
  }, codes, expectation$marginal, n_categories)
  joint <- if (identical(association, "independent")) {
    as.vector(outer(colMeans(expectation$marginal[[1L]]),
                    colMeans(expectation$marginal[[2L]])))
  } else {
    colMeans(expectation$posterior)
  }
  list(probabilities = probabilities, joint = joint)
}

#' Random starting values: item probabilities scattered around the observed shares
#' @param codes List of two code matrices.
#' @param sizes The two numbers of classes.
#' @param n_categories List of two integer vectors of category counts.
#' @return A list with `probabilities` and `joint` (uniform).
#' @noRd
.scv_start <- function(codes, sizes, n_categories) {
  probabilities <- Map(function(code_matrix, size, categories) {
    lapply(seq_len(ncol(code_matrix)), function(indicator) {
      shares <- tabulate(code_matrix[, indicator], categories[[indicator]])
      shares <- shares / sum(shares)
      draw <- matrix(exp(stats::rnorm(size * length(shares))), size) *
        rep(shares, each = size)
      draw / rowSums(draw)
    })
  }, codes, sizes, n_categories)
  list(probabilities = probabilities, joint = rep(1 / prod(sizes), prod(sizes)))
}

#' Run EM from one start
#' @param codes List of two code matrices.
#' @param start Starting values from `.scv_start()`.
#' @param sizes The two numbers of classes.
#' @param n_categories List of two integer vectors of category counts.
#' @param association `"saturated"` or `"independent"`.
#' @param max_iter Largest number of iterations.
#' @param tol Convergence bound on the change of the log likelihood.
#' @return A list with the estimates, `log_likelihood`, `iterations`,
#'   `converged` and `valid` (`FALSE` when a class emptied).
#' @noRd
.scv_em <- function(codes, start, sizes, n_categories, association, max_iter, tol) {
  state <- start
  previous <- -Inf
  iterations <- 0L
  converged <- FALSE
  valid <- TRUE
  # EM is a recursion: each iterate is computed from the one before, so the
  # iterations cannot be vectorised.
  repeat {
    expectation <- .scv_expectation(codes, state$probabilities, state$joint, sizes)
    current <- expectation$log_likelihood
    if (!is.finite(current)) {
      valid <- FALSE
      break
    }
    if (abs(current - previous) < tol) {
      converged <- TRUE
      break
    }
    if (iterations >= max_iter) break
    state <- .scv_maximize(codes, expectation, n_categories, association)
    if (!all(is.finite(unlist(state$probabilities)))) {
      valid <- FALSE
      break
    }
    previous <- current
    iterations <- iterations + 1L
  }
  c(state, list(log_likelihood = current, iterations = iterations,
                converged = converged, valid = valid))
}

#' Read the estimation settings of a several-class-variable fit
#' @param extra The `...` of `lca()`.
#' @return A list with `n_starts`, `seed`, `max_iter` and `tol`.
#' @noRd
.scv_settings <- function(extra) {
  known <- c("n_starts", "seed", "max_iter", "tol")
  unknown <- setdiff(names(extra), known)
  if (length(extra) > 0L && (is.null(names(extra)) || length(unknown) > 0L)) {
    .scv_bad_argument(paste(
      "With `class_variables`, `lca()` takes `n_starts`, `seed`, `max_iter` and",
      "`tol` besides the model arguments; it does not take %s."),
      if (length(unknown) > 0L) paste(sprintf("`%s`", unknown), collapse = ", ")
      else "unnamed arguments")
  }
  settings <- utils::modifyList(
    list(n_starts = 10L, seed = NULL, max_iter = 5000L, tol = 1e-8), extra)
  whole <- function(value) {
    is.numeric(value) && length(value) == 1L && is.finite(value) && value >= 1
  }
  stopifnot(
    "`n_starts` must be a single positive integer" = whole(settings$n_starts),
    "`max_iter` must be a single positive integer" = whole(settings$max_iter),
    "`tol` must be a single positive number" =
      is.numeric(settings$tol) && length(settings$tol) == 1L &&
      is.finite(settings$tol) && settings$tol > 0,
    "`seed` must be NULL or a single number" =
      is.null(settings$seed) || (is.numeric(settings$seed) &&
                                   length(settings$seed) == 1L &&
                                   is.finite(settings$seed))
  )
  settings
}

#' Fit a latent class model with two class variables
#'
#' @param data A data frame.
#' @param class_variables Named list of indicator-name vectors.
#' @param n_classes Number of classes per class variable.
#' @param association `"saturated"` or `"independent"`.
#' @param vars `NULL`, or the `vars` argument of `lca()`.
#' @param extra The `...` of `lca()`: `n_starts`, `seed`, `max_iter`, `tol`.
#' @param call The call to record.
#' @return A `latents_class_variables` fit.
#' @noRd
.scv_fit <- function(data, class_variables, n_classes, association, vars = NULL,
                     extra = list(), call = NULL) {
  association <- .latents_match_arg(association, c("saturated", "independent"),
                                    "association")
  design <- .scv_check_design(data, class_variables, n_classes, vars)
  settings <- .scv_settings(extra)
  sizes <- design$n_classes
  encoded <- lapply(design$class_variables, function(set) .scv_encode(data, set))
  codes <- lapply(encoded, `[[`, "codes")
  n_categories <- lapply(encoded, function(part) lengths(part$levels))
  .latents_local_seed(settings$seed)
  runs <- lapply(seq_len(settings$n_starts), function(start) {
    .scv_em(codes, .scv_start(codes, sizes, n_categories), sizes, n_categories,
            association, settings$max_iter, settings$tol)
  })
  valid <- vapply(runs, `[[`, logical(1L), "valid")
  if (!any(valid)) {
    stop(errorCondition(paste(
      "No start gave a valid solution: a class emptied in every run. Use fewer",
      "classes or more starts."), class = "latents_no_valid_start", call = NULL))
  }
  log_likelihoods <- vapply(runs, `[[`, numeric(1L), "log_likelihood")
  log_likelihoods[!valid] <- -Inf
  best <- runs[[which.max(log_likelihoods)]]
  if (!best$converged) {
    warning(warningCondition(sprintf(paste(
      "The model did not converge in %d iterations; the estimates are those of",
      "the last iteration. Raise `max_iter`."), settings$max_iter),
      class = "latents_no_converge", call = NULL))
  }
  probabilities <- Map(function(items, part, size) {
    stats::setNames(Map(function(item, categories) {
      dimnames(item) <- list(as.character(seq_len(size)), categories)
      item
    }, items, part$levels), names(part$levels))
  }, best$probabilities, encoded, sizes)
  labels <- names(sizes)
  joint <- matrix(best$joint, sizes[[1L]], sizes[[2L]],
                  dimnames = stats::setNames(lapply(sizes, function(size) {
                    as.character(seq_len(size))
                  }), labels))
  n_item_parameters <- sum(unlist(Map(function(size, categories) {
    size * (categories - 1L)
  }, sizes, n_categories)))
  n_parameters <- n_item_parameters + if (identical(association, "independent")) {
    sum(sizes - 1L)
  } else {
    prod(sizes) - 1L
  }
  final <- .scv_expectation(codes, best$probabilities, best$joint, sizes)
  n_obs <- nrow(data)
  structure(list(
    class_variables = design$class_variables, n_classes = sizes,
    association = association, item_probabilities = probabilities,
    joint = joint, log_likelihood = best$log_likelihood,
    n_parameters = as.integer(n_parameters), n_obs = n_obs,
    aic = -2 * best$log_likelihood + 2 * n_parameters,
    bic = -2 * best$log_likelihood + log(n_obs) * n_parameters,
    converged = best$converged, iterations = best$iterations,
    n_starts = as.integer(settings$n_starts),
    start_log_likelihoods = log_likelihoods,
    n_best_starts = sum(log_likelihoods >
                          best$log_likelihood - 1e-6 * abs(best$log_likelihood)),
    posterior = stats::setNames(final$marginal, labels),
    posterior_joint = final$posterior, call = call),
    class = "latents_class_variables")
}

#' Evaluate the log likelihood of a several-class-variable fit
#'
#' The likelihood of the fit's own estimates on a data frame with the same
#' indicators; on the fitted data it returns the fit's log likelihood.
#'
#' @param fit A `latents_class_variables` fit.
#' @param data A data frame with the fit's indicators.
#' @return A single number.
#' @noRd
.scv_log_likelihood <- function(fit, data) {
  codes <- Map(function(set, items) {
    matrix(vapply(set, function(indicator) {
      match(as.character(data[[indicator]]), colnames(items[[indicator]]))
    }, integer(nrow(data))), nrow(data), length(set))
  }, fit$class_variables, fit$item_probabilities)
  .scv_expectation(codes, lapply(fit$item_probabilities, unname),
                   as.vector(fit$joint), fit$n_classes)$log_likelihood
}

#' The tables of a several-class-variable fit
#' @param x A `latents_class_variables` fit.
#' @param what The table's name.
#' @return A data frame.
#' @noRd
.scv_table <- function(x, what) {
  labels <- names(x$n_classes)
  sizes <- x$n_classes
  cells <- .scv_cells(sizes)
  pair <- function(probability) {
    table <- data.frame(cells[[1L]], cells[[2L]], as.vector(probability))
    names(table) <- c(labels, "probability")
    table
  }
  conditional <- x$joint / rowSums(x$joint)
  switch(what,
    items = do.call(rbind, unlist(lapply(labels, function(label) {
      lapply(names(x$item_probabilities[[label]]), function(indicator) {
        item <- x$item_probabilities[[label]][[indicator]]
        data.frame(class_variable = label,
                   class = rep(seq_len(nrow(item)), times = ncol(item)),
                   indicator = indicator,
                   category = rep(colnames(item), each = nrow(item)),
                   probability = as.vector(item))
      })
    }), recursive = FALSE)),
    joint = pair(x$joint),
    conditional = pair(conditional),
    marginal = data.frame(
      class_variable = rep(labels, times = sizes),
      class = unlist(lapply(sizes, seq_len), use.names = FALSE),
      probability = c(rowSums(x$joint), colSums(x$joint))),
    regression = .scv_regression(x, conditional),
    posterior = do.call(rbind, lapply(labels, function(label) {
      posterior <- x$posterior[[label]]
      data.frame(observation = rep(seq_len(nrow(posterior)), times = ncol(posterior)),
                 class_variable = label,
                 class = rep(seq_len(ncol(posterior)), each = nrow(posterior)),
                 probability = as.vector(posterior))
    })),
    classification = {
      table <- data.frame(seq_len(x$n_obs), max.col(x$posterior[[1L]], "first"),
                          max.col(x$posterior[[2L]], "first"))
      names(table) <- c("observation", labels)
      table
    },
    fit = data.frame(
      association = x$association, log_likelihood = x$log_likelihood,
      n_parameters = x$n_parameters, n_obs = x$n_obs, aic = x$aic, bic = x$bic,
      converged = x$converged, iterations = x$iterations, n_starts = x$n_starts,
      n_best_starts = x$n_best_starts))
}

#' The multinomial regression of the second class variable on the first
#'
#' The saturated joint table written as logits of the second variable's
#' classes against its last class: an intercept (the logit in the last class
#' of the first variable) and one slope per other class of the first variable.
#'
#' @param x A `latents_class_variables` fit.
#' @param conditional The table of the second variable given the first.
#' @return A data frame with one row per logit coefficient.
#' @noRd
.scv_regression <- function(x, conditional) {
  labels <- names(x$n_classes)
  sizes <- x$n_classes
  if (any(conditional <= 0)) {
    warning(warningCondition(paste(
      "A cell of the joint class table is estimated at zero, so some logits of",
      "the regression are infinite. This is a boundary fit."),
      class = "latents_boundary", call = NULL))
  }
  logits <- log(conditional / conditional[, sizes[[2L]]])
  reference <- sizes[[1L]]
  coefficients <- rbind(logits[reference, ],
                        sweep(logits[-reference, , drop = FALSE], 2L,
                              logits[reference, ]))
  terms <- c("(Intercept)",
             sprintf("%s: class %d", labels[[1L]], seq_len(reference - 1L)))
  outcomes <- seq_len(sizes[[2L]] - 1L)
  data.frame(outcome = labels[[2L]],
             outcome_class = rep(outcomes, each = length(terms)),
             term = rep(terms, times = length(outcomes)),
             estimate = as.vector(coefficients[, outcomes, drop = FALSE]))
}

#' @noRd
#' @param row.names The row names of the result, as in the generic.
#' @param optional Unused; part of the generic.
#' @param what The table: `"items"`, `"joint"`, `"marginal"`, `"conditional"`,
#'   `"regression"`, `"posterior"`, `"classification"` or `"fit"`.
#' @return A data frame, one row per item probability, cell, class,
#'   coefficient or observation.
#' @export
as.data.frame.latents_class_variables <- function(x, row.names = NULL, optional = FALSE,
                                                  what = c("items", "joint", "marginal",
                                                           "conditional", "regression",
                                                           "posterior", "classification",
                                                           "fit"), ...) {
  what <- .latents_match_arg(what, c("items", "joint", "marginal", "conditional",
                                     "regression", "posterior", "classification",
                                     "fit"), "what")
  result <- .scv_table(x, what)
  row.names(result) <- row.names
  result
}

#' @noRd
#' @return The log likelihood, with `df` and `nobs` attributes.
#' @export
logLik.latents_class_variables <- function(object, ...) {
  structure(object$log_likelihood, df = object$n_parameters, nobs = object$n_obs,
            class = "logLik")
}

#' @noRd
#' @return `x`, invisibly.
#' @export
print.latents_class_variables <- function(x, digits = 3L, ...) {
  labels <- names(x$n_classes)
  cat(sprintf("Latent class model with two class variables: %s\n",
              paste(sprintf("%s (%d classes, %d indicators)", labels, x$n_classes,
                            lengths(x$class_variables)), collapse = ", ")))
  cat(sprintf("Association: %s\n", x$association))
  cat(sprintf(
    "Log likelihood %.3f, %d parameters, %d observations, AIC %.1f, BIC %.1f\n",
    x$log_likelihood, x$n_parameters, x$n_obs, x$aic, x$bic))
  cat(sprintf("%s after %d iterations; %d of %d starts reached this solution\n",
              if (x$converged) "Converged" else "NOT converged", x$iterations,
              x$n_best_starts, x$n_starts))
  cat("\nJoint class probabilities\n")
  joint <- .scv_table(x, "joint")
  joint$probability <- round(joint$probability, digits)
  print(joint, row.names = FALSE)
  cat(paste0(
    "\nOther tables: as.data.frame(x, what = ), with \"items\", \"marginal\", ",
    "\"conditional\", \"regression\", \"posterior\", \"classification\", \"fit\".\n"))
  invisible(x)
}
