#' Latent class model of ordinal items with a response-style class
#'
#' Reached through `lca(response_style = )`. The items follow the
#' adjacent-category model of `lca(ordinal = )`: for item j with categories
#' k = 0..K_j - 1, content class c and style class s,
#'
#'   log P(y_j = k | c, s) = a_jk + k * b_jc + d_s * e_jk - log(normaliser),
#'
#' with a_j0 = 0, b_jC = 0 (the last content class is the reference), d_1 = 0
#' (the first style class is the reference) and e_jk the style score of the
#' category: 1 for the two end categories under `"extreme"`, 1 for the middle
#' category (the two middle ones when K_j is even) under `"midpoint"`, and 0
#' otherwise. The style effect d is the same for every item, which is what
#' makes it a style and not a second content dimension. Content class and
#' style class are independent: P(c, s) = P(c) P(s). A missing item is left
#' out of its unit's product (full information).
#'
#' The observed-data log likelihood is maximised directly by BFGS with its
#' analytic gradient (Fisher's identity: the expected complete-data score),
#' from several random starts.
#'
#' References: Moors (2003) for the latent class factor formulation of an
#' extreme response style; Morren, Gelissen and Vermunt (2011) for the
#' ordinal-content, nominal-style specification.
#'
#' @param data,vars,n_classes As in [lca()].
#' @param style `"extreme"` or `"midpoint"`.
#' @param n_styles Number of style classes; 1 gives the model without a style.
#' @param n_starts Number of random starts.
#' @param max_iterations Bound on the BFGS iterations of a start.
#' @return A `latents_response_style` fit.
#' @noRd
.response_style_fit <- function(data, vars, n_classes, style, n_styles = 2L,
                                n_starts = 10L, max_iterations = 2000L) {
  codes <- .response_style_codes(data, vars)
  layout <- .response_style_layout(codes, n_classes, n_styles, style)
  # Random starts differ in the content locations and the style effect; the
  # intercepts start from the marginal category log odds.
  starts <- lapply(seq_len(n_starts), function(start) {
    .response_style_start(codes, layout)
  })
  fits <- lapply(starts, function(theta) {
    stats::optim(theta, fn = function(par) -.response_style_value(par, codes, layout)$value,
                 gr = function(par) -.response_style_gradient(par, codes, layout),
                 method = "BFGS",
                 control = list(maxit = max_iterations, reltol = 1e-13))
  })
  values <- vapply(fits, function(fit) -fit$value, numeric(1L))
  best <- fits[[which.max(values)]]
  converged <- identical(as.integer(best$convergence), 0L)
  if (!converged) {
    warning(warningCondition(sprintf(paste(
      "The response-style model did not converge in %d iterations; its",
      "estimates are not a maximum."), max_iterations),
      class = "latents_unconverged", call = NULL))
  }
  parameters <- .response_style_unpack(best$par, layout)
  evaluated <- .response_style_value(best$par, codes, layout)
  n <- nrow(codes$y)
  n_parameters <- length(best$par)
  result <- list(
    log_likelihood = evaluated$value, n_parameters = n_parameters,
    n_observations = n,
    aic = -2 * evaluated$value + 2 * n_parameters,
    bic = -2 * evaluated$value + log(n) * n_parameters,
    converged = converged,
    # Starts within 1e-6 of the best log likelihood, the replication count.
    replicated = sum(values > max(values) - 1e-6), n_starts = n_starts,
    start_log_likelihoods = values,
    class_probabilities = parameters$class_probabilities,
    style_probabilities = parameters$style_probabilities,
    intercepts = parameters$intercepts, locations = parameters$locations,
    style_effects = parameters$style_effects,
    posteriors = evaluated$posteriors, estimate = best$par,
    vars = vars, categories = codes$labels, style = style,
    n_classes = as.integer(n_classes), n_styles = as.integer(n_styles),
    layout = layout)
  class(result) <- "latents_response_style"
  result
}

#' Integer-code the ordinal items
#' @param data,vars The data frame and its item columns.
#' @return A list with `y` (n x J integer matrix of codes 1..K_j, `NA` kept)
#'   and `labels` (the sorted category values of each item).
#' @noRd
.response_style_codes <- function(data, vars) {
  refuse <- function(message) {
    stop(errorCondition(message, class = "latents_bad_argument", call = NULL))
  }
  usable <- vapply(data[vars], function(item) {
    is.ordered(item) || (is.numeric(item) &&
                           all(abs(item - round(item)) < 1e-8, na.rm = TRUE))
  }, logical(1L))
  if (!all(usable)) {
    refuse(sprintf(paste(
      "`response_style` needs ordinal items (ordered factors or whole",
      "numbers); %s %s not."), paste(sprintf("`%s`", vars[!usable]), collapse = ", "),
      if (sum(!usable) == 1L) "is" else "are"))
  }
  labels <- lapply(data[vars], function(item) {
    if (is.ordered(item)) levels(droplevels(item)) else sort(unique(item[!is.na(item)]))
  })
  if (any(lengths(labels) < 3L)) {
    refuse(paste("`response_style` needs at least three observed categories in",
                 "every item: with two there is no extreme or middle one."))
  }
  y <- vapply(seq_along(vars), function(j) {
    item <- data[[vars[[j]]]]
    match(if (is.ordered(item)) as.character(item) else item, labels[[j]])
  }, integer(nrow(data)))
  y <- matrix(y, nrow = nrow(data), dimnames = list(NULL, vars))
  if (any(rowSums(!is.na(y)) == 0L)) {
    refuse("Every row of `data` needs at least one observed item.")
  }
  list(y = y, labels = labels)
}

#' Where each parameter sits in the parameter vector
#' @param codes Result of `.response_style_codes()`.
#' @param n_classes,n_styles Numbers of content and style classes.
#' @param style `"extreme"` or `"midpoint"`.
#' @return A list of index vectors and the per-item style scores.
#' @noRd
.response_style_layout <- function(codes, n_classes, n_styles, style) {
  n_categories <- lengths(codes$labels)
  n_items <- length(n_categories)
  take <- function(from, count) from + seq_len(count)
  class_logits <- take(0L, n_classes - 1L)
  style_logits <- take(length(class_logits), n_styles - 1L)
  offset <- length(class_logits) + length(style_logits)
  intercept_start <- offset + cumsum(c(0L, n_categories[-n_items] - 1L))
  intercepts <- lapply(seq_len(n_items), function(j) {
    take(intercept_start[[j]], n_categories[[j]] - 1L)
  })
  offset <- offset + sum(n_categories - 1L)
  # Item by content class, the last class left out.
  locations <- matrix(take(offset, n_items * (n_classes - 1L)), nrow = n_items)
  offset <- offset + length(locations)
  style_effects <- take(offset, n_styles - 1L)
  scores <- lapply(n_categories, function(k) {
    position <- seq_len(k)
    if (identical(style, "extreme")) as.numeric(position %in% c(1L, k)) else
      as.numeric(position %in% c(floor((k + 1) / 2), ceiling((k + 1) / 2)))
  })
  list(n_classes = n_classes, n_styles = n_styles, n_items = n_items,
       n_categories = n_categories, class_logits = class_logits,
       style_logits = style_logits, intercepts = intercepts,
       locations = locations, style_effects = style_effects, scores = scores,
       n_parameters = offset + length(style_effects),
       # Cells are (content class, style class) pairs, the class varying fastest.
       cell_class = rep(seq_len(n_classes), times = n_styles),
       cell_style = rep(seq_len(n_styles), each = n_classes))
}

#' A random starting vector
#' @param codes,layout The coded items and the parameter layout.
#' @return A numeric parameter vector.
#' @noRd
.response_style_start <- function(codes, layout) {
  theta <- numeric(layout$n_parameters)
  marginal <- lapply(seq_len(layout$n_items), function(j) {
    counts <- tabulate(codes$y[, j], nbins = layout$n_categories[[j]]) + 0.5
    log(counts[-1L] / counts[[1L]])
  })
  theta[unlist(layout$intercepts)] <- unlist(marginal)
  theta[layout$locations] <- stats::rnorm(length(layout$locations), sd = 0.7)
  theta[layout$style_effects] <- stats::runif(length(layout$style_effects), 0.5, 2)
  theta
}

#' Parameters in their natural form
#' @param theta The parameter vector.
#' @param layout The parameter layout.
#' @return A list: `class_probabilities`, `style_probabilities`, `intercepts`
#'   (a list of full-length vectors, first element 0), `locations` (item x
#'   class, last column 0) and `style_effects` (first element 0).
#' @noRd
.response_style_unpack <- function(theta, layout) {
  softmax <- function(logits) {
    full <- c(logits, 0)
    exp(full - .multilpa_log_sum_exp(matrix(full, nrow = 1L)))
  }
  list(class_probabilities = softmax(theta[layout$class_logits]),
       style_probabilities = softmax(theta[layout$style_logits]),
       intercepts = lapply(layout$intercepts, function(at) c(0, theta[at])),
       locations = cbind(matrix(theta[layout$locations], nrow = layout$n_items), 0),
       style_effects = c(0, theta[layout$style_effects]))
}

#' Category log probabilities of one item in every cell
#' @param j The item.
#' @param parameters Result of `.response_style_unpack()`.
#' @param layout The parameter layout.
#' @return A cells x K_j matrix of log probabilities.
#' @noRd
.response_style_item <- function(j, parameters, layout) {
  steps <- seq_len(layout$n_categories[[j]]) - 1
  logits <- outer(parameters$locations[j, layout$cell_class], steps) +
    outer(parameters$style_effects[layout$cell_style], layout$scores[[j]]) +
    matrix(parameters$intercepts[[j]], length(layout$cell_class), length(steps),
           byrow = TRUE)
  logits - .multilpa_log_sum_exp(logits)
}

#' Log likelihood and posteriors at a parameter vector
#' @param theta,codes,layout The parameter vector, coded items and layout.
#' @return A list with `value`, `posteriors` (n x cells) and `items` (the
#'   per-item log probability matrices).
#' @noRd
.response_style_value <- function(theta, codes, layout) {
  parameters <- .response_style_unpack(theta, layout)
  items <- lapply(seq_len(layout$n_items), function(j) {
    .response_style_item(j, parameters, layout)
  })
  contributions <- lapply(seq_len(layout$n_items), function(j) {
    picked <- t(items[[j]][, codes$y[, j], drop = FALSE])
    # A missing item contributes nothing to its unit's product.
    picked[is.na(codes$y[, j]), ] <- 0
    picked
  })
  prior <- log(parameters$class_probabilities)[layout$cell_class] +
    log(parameters$style_probabilities)[layout$cell_style]
  joint <- sweep(Reduce(`+`, contributions), 2L, prior, "+")
  unit <- .multilpa_log_sum_exp(joint)
  list(value = sum(unit), posteriors = exp(joint - unit), items = items)
}

#' Gradient of the log likelihood
#'
#' By Fisher's identity the observed-data score is the posterior expectation
#' of the complete-data score, so every block is "expected count minus fitted
#' count" of a multinomial logit.
#'
#' @param theta,codes,layout The parameter vector, coded items and layout.
#' @return The gradient, in the order of `theta`.
#' @noRd
.response_style_gradient <- function(theta, codes, layout) {
  evaluated <- .response_style_value(theta, codes, layout)
  parameters <- .response_style_unpack(theta, layout)
  posteriors <- evaluated$posteriors
  gradient <- numeric(layout$n_parameters)
  mass <- colSums(posteriors)
  n <- nrow(posteriors)
  by_class <- as.vector(tapply(mass, layout$cell_class, sum))
  by_style <- as.vector(tapply(mass, layout$cell_style, sum))
  gradient[layout$class_logits] <-
    (by_class - n * parameters$class_probabilities)[-layout$n_classes]
  gradient[layout$style_logits] <-
    (by_style - n * parameters$style_probabilities)[-layout$n_styles]
  residuals <- lapply(seq_len(layout$n_items), function(j) {
    observed <- !is.na(codes$y[, j])
    indicator <- matrix(0, sum(observed), layout$n_categories[[j]])
    indicator[cbind(seq_len(sum(observed)), codes$y[observed, j])] <- 1
    counts <- crossprod(posteriors[observed, , drop = FALSE], indicator)
    counts - rowSums(counts) * exp(evaluated$items[[j]])
  })
  item_blocks <- lapply(seq_len(layout$n_items), function(j) {
    residual <- residuals[[j]]
    steps <- seq_len(ncol(residual)) - 1
    stepped <- as.vector(residual %*% steps)
    scored <- as.vector(residual %*% layout$scores[[j]])
    list(intercepts = colSums(residual)[-1L],
         locations = as.vector(tapply(stepped, layout$cell_class, sum))[-layout$n_classes],
         style = as.vector(tapply(scored, layout$cell_style, sum))[-1L])
  })
  gradient[unlist(layout$intercepts)] <-
    unlist(lapply(item_blocks, function(block) block$intercepts))
  # One class has no locations and one style class no effect to differentiate.
  if (layout$n_classes > 1L) {
    gradient[layout$locations] <- do.call(rbind, lapply(item_blocks, function(block) {
      block$locations
    }))
  }
  if (layout$n_styles > 1L) {
    gradient[layout$style_effects] <- Reduce(`+`, lapply(item_blocks, function(block) {
      block$style
    }))
  }
  gradient
}

#' Route `lca(response_style = )` to the response-style model
#' @param data,vars,n_classes,response_style The arguments of [lca()].
#' @param extra The arguments passed through `...`.
#' @param refused Named logical: other arguments of `lca()` that were given.
#' @param call The call to store.
#' @return A `latents_response_style` fit.
#' @noRd
.response_style_lca <- function(data, vars, n_classes, response_style, extra,
                                refused, call) {
  refuse <- function(message) {
    stop(errorCondition(message, class = "latents_bad_argument", call = NULL))
  }
  style <- .latents_match_arg(response_style, c("extreme", "midpoint"),
                              "response_style")
  if (!is.character(vars) || length(vars) < 2L || anyNA(vars) ||
      anyDuplicated(vars) > 0L || !all(vars %in% names(data))) {
    refuse("`vars` must name at least two distinct item columns of `data`.")
  }
  if (!is.numeric(n_classes) || length(n_classes) != 1L || !is.finite(n_classes) ||
      n_classes < 1 || abs(n_classes - round(n_classes)) > 0) {
    refuse("`n_classes` must be a single positive whole number.")
  }
  if (!is.null(extra$ordinal) && !setequal(extra$ordinal, vars)) {
    refuse("With `response_style` every indicator in `vars` is ordinal.")
  }
  unsupported <- c(setdiff(names(extra), c("ordinal", "n_starts")),
                   names(refused)[refused])
  if (length(unsupported) > 0L) {
    refuse(sprintf(paste(
      "`response_style` does not work with %s yet: the response-style model",
      "takes `data`, `vars`, `n_classes`, `ordinal` and `n_starts`."),
      paste(sprintf("`%s`", unsupported), collapse = ", ")))
  }
  n_starts <- extra$n_starts %||% 10L
  if (!is.numeric(n_starts) || length(n_starts) != 1L || !is.finite(n_starts) ||
      n_starts < 1) {
    refuse("`n_starts` must be a single positive whole number.")
  }
  fit <- .response_style_fit(data, vars, as.integer(n_classes), style,
                             n_starts = as.integer(n_starts))
  fit$call <- call
  fit
}

#' Parameters of a response-style fit as a tidy table
#' @param x A `latents_response_style` fit.
#' @return One row per parameter.
#' @noRd
.response_style_parameters <- function(x) {
  n_items <- length(x$vars)
  intercepts <- do.call(rbind, lapply(seq_len(n_items), function(j) {
    data.frame(parameter = "intercept", indicator = x$vars[[j]],
               class = NA_integer_, style = NA_integer_,
               category = as.character(x$categories[[j]]),
               estimate = x$intercepts[[j]])
  }))
  locations <- data.frame(
    parameter = "location", indicator = rep(x$vars, times = x$n_classes),
    class = rep(seq_len(x$n_classes), each = n_items), style = NA_integer_,
    category = NA_character_, estimate = as.vector(x$locations))
  rbind(
    data.frame(parameter = "class_probability", indicator = NA_character_,
               class = seq_len(x$n_classes), style = NA_integer_,
               category = NA_character_, estimate = x$class_probabilities),
    data.frame(parameter = "style_probability", indicator = NA_character_,
               class = NA_integer_, style = seq_len(x$n_styles),
               category = NA_character_, estimate = x$style_probabilities),
    data.frame(parameter = "style_effect", indicator = NA_character_,
               class = NA_integer_, style = seq_len(x$n_styles),
               category = NA_character_, estimate = x$style_effects),
    intercepts, locations)
}

#' Posteriors of a response-style fit as a tidy table
#' @param x A `latents_response_style` fit.
#' @return One row per unit, content class and style class.
#' @noRd
.response_style_posteriors <- function(x) {
  n <- x$n_observations
  cells <- ncol(x$posteriors)
  data.frame(row = rep(seq_len(n), times = cells),
             class = rep(x$layout$cell_class, each = n),
             style = rep(x$layout$cell_style, each = n),
             posterior = as.vector(x$posteriors))
}

#' @noRd
#' @export
as.data.frame.latents_response_style <- function(x, row.names = NULL,
                                                 optional = FALSE,
                                                 what = c("parameters", "posteriors",
                                                          "fit"), ...) {
  what <- .latents_match_arg(what, c("parameters", "posteriors", "fit"), "what")
  switch(what,
         parameters = .response_style_parameters(x),
         posteriors = .response_style_posteriors(x),
         fit = data.frame(n_classes = x$n_classes, n_styles = x$n_styles,
                          style = x$style, n_observations = x$n_observations,
                          log_likelihood = x$log_likelihood,
                          n_parameters = x$n_parameters, aic = x$aic, bic = x$bic,
                          converged = x$converged, replicated = x$replicated,
                          n_starts = x$n_starts))
}

#' @noRd
#' @export
print.latents_response_style <- function(x, ...) {
  cat(sprintf(paste0("Latent class model of %d ordinal items with a response-",
                     "style class (%s responding)\n"), length(x$vars), x$style))
  cat(sprintf("%d content classes x %d style classes, %d units\n", x$n_classes,
              x$n_styles, x$n_observations))
  cat(sprintf("Log likelihood %.4f, %d parameters, AIC %.2f, BIC %.2f%s\n",
              x$log_likelihood, x$n_parameters, x$aic, x$bic,
              if (x$converged) "" else " [not converged]"))
  cat(sprintf("Best log likelihood reached by %d of %d starts\n", x$replicated,
              x$n_starts))
  cat("Content class shares: ",
      paste(sprintf("%.3f", x$class_probabilities), collapse = "  "), "\n", sep = "")
  cat("Style class shares:   ",
      paste(sprintf("%.3f", x$style_probabilities), collapse = "  "), "\n", sep = "")
  cat(sprintf("Effect of style class 2 on the %s categor%s (logit): %.3f\n",
              if (identical(x$style, "extreme")) "end" else "middle",
              if (identical(x$style, "extreme")) "ies" else "y",
              x$style_effects[[2L]]))
  cat("Parameters: as.data.frame(x); posteriors: ",
      "as.data.frame(x, what = \"posteriors\").\n", sep = "")
  invisible(x)
}

#' @noRd
#' @export
logLik.latents_response_style <- function(object, ...) {
  structure(object$log_likelihood, df = object$n_parameters,
            nobs = object$n_observations, class = "logLik")
}
