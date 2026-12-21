# The screen for direct effects of covariates on indicators (differential
# item functioning, measurement non-invariance over a covariate), the branch
# of score_tests() for a fit with membership covariates.
#
# The fitted model regresses the classes on the covariates and leaves every
# indicator independent of them given the class. A cell of the screen frees
# one `indicator ~ covariate` direct effect, the same in every class: a shift
# `b z` of a continuous indicator's mean (R/direct-effects.R), or a shift
# `b_c z` of each baseline-category logit of a categorical one
# (R/direct-categorical.R). Its score statistic and expected parameter change
# are those of R/score-tests.R: with `H` the observed information of the
# extended model at the restricted estimates, split into the free block 1 and
# the omitted block 2, and `g2` the gradient of the omitted effect,
# `Sigma22 = (H22 - H21 H11^-1 H12)^-1`, the statistic is `g2' Sigma22 g2` and
# `EPC = Sigma22 g2`. No model is refitted. The log likelihood is written here
# independently of the estimation engine (complex-step gradient, central
# differences for the Hessian) and must reproduce the fit's own.
#
# Latent GOLD reports the same screen as the score tests of the direct
# effects of covariates on indicators (Vermunt & Magidson 2021); Masyn (2017)
# describes the stepwise procedure it serves.
#
# Masyn, K. E. (2017). Measurement invariance and differential item
# functioning in latent class analysis with stepwise multiple indicator
# multiple cause modeling. Structural Equation Modeling, 24(2), 180-197.
# Vermunt, J. K., & Magidson, J. (2021). How to perform three-step latent
# class analysis in the presence of measurement non-invariance or
# differential item functioning. Structural Equation Modeling, 28(3), 356-364.

#' Screen the direct effects of the membership covariates on the indicators
#'
#' @param x A fit with membership covariates.
#' @param adjust A [stats::p.adjust()] method, already matched.
#' @param alpha The level a cell is flagged at, on the adjusted p-value.
#' @param refit `TRUE` to refit with the flagged effects freed and return
#'   the comparison.
#' @param env Where the fit's call is evaluated again for the refit.
#' @return The screen, one row per covariate and indicator, or with `refit`
#'   the comparison of `.latents_dif_refit()`.
#' @noRd
.latents_dif_screen <- function(x, adjust, alpha, refit, env) {
  model <- .latents_dif_model(x)
  theta <- model$theta
  p <- length(theta)
  restricted <- function(t) model$log_likelihood(t, NULL)
  information <- -.latents_gradient_jacobian(restricted, theta, seq_len(p), model$steps)
  information <- (information + t(information)) / 2
  if (inherits(tryCatch(chol(information), error = identity), "error")) {
    stop(errorCondition(paste(
      "The observed information of the fitted parameters is not positive",
      "definite, so the score tests cannot be computed."),
      class = "latents_singular_information", call = NULL))
  }
  inverse <- chol2inv(chol(information))
  rows <- lapply(model$cells, function(cell) {
    score <- .latents_dif_cell(model, cell, inverse)
    data.frame(covariate = cell$covariate, indicator = cell$indicator, df = cell$size,
               statistic = score$statistic,
               p_value = stats::pchisq(score$statistic, df = cell$size, lower.tail = FALSE),
               epc = score$epc, stringsAsFactors = FALSE)
  })
  table <- do.call(rbind, rows)
  unidentified <- is.na(table$statistic)
  if (any(unidentified)) {
    warning(warningCondition(sprintf(paste(
      "The direct effect is not identified at the fitted estimates for %d",
      "row%s (%s); their statistic is NA."), sum(unidentified),
      if (sum(unidentified) == 1L) "" else "s",
      toString(sprintf("%s ~ %s", table$indicator[unidentified],
                       table$covariate[unidentified]))),
      class = "latents_unidentified_dependence", call = NULL))
  }
  table$p_adjusted <- stats::p.adjust(table$p_value, method = adjust)
  table$flagged <- !is.na(table$p_adjusted) & table$p_adjusted < alpha
  table <- table[c("covariate", "indicator", "df", "statistic", "p_value", "p_adjusted",
                   "epc", "flagged")]
  if (refit) return(.latents_dif_refit(x, table, alpha, env))
  .latents_table(table, title = sprintf(paste(
    "Score tests for direct effects of covariates on indicators",
    "(p adjusted by %s, flagged below %s)"), adjust, format(alpha)))
}

#' The score statistic and expected parameter change of one cell
#'
#' @param model The list of `.latents_dif_model()`.
#' @param cell One of its cells.
#' @param inverse The inverse information of the free parameters.
#' @return A list with `statistic`, `epc` and `epc_z`, the EPC over its
#'   standard error under the extended model (both `NA` with more than one
#'   freed parameter, and all `NA` for a cell that is not identified).
#' @noRd
.latents_dif_cell <- function(model, cell, inverse) {
  p <- length(model$theta)
  size <- cell$size
  extended <- function(v) {
    model$log_likelihood(v[seq_len(p)], list(cell = cell, value = v[p + seq_len(size)]))
  }
  at <- c(model$theta, numeric(size))
  omitted <- p + seq_len(size)
  # The complex-step derivative along the omitted coordinates only.
  gradient <- vapply(omitted, function(j) {
    point <- complex(real = at, imaginary = 0)
    point[j] <- complex(real = at[j], imaginary = 1e-20)
    Im(extended(point)) / 1e-20
  }, numeric(1))
  columns <- -.latents_gradient_jacobian(extended, at, omitted,
                                         c(model$steps, rep(1e-4, size)))
  cross <- columns[seq_len(p), , drop = FALSE]
  own <- columns[omitted, , drop = FALSE]
  own <- (own + t(own)) / 2
  schur <- own - crossprod(cross, inverse %*% cross)
  schur <- (schur + t(schur)) / 2
  curvature <- eigen(schur, symmetric = TRUE, only.values = TRUE)$values
  identified <- min(curvature) > sqrt(.Machine$double.eps) * max(abs(curvature))
  if (!identified) return(list(statistic = NA_real_, epc = NA_real_, epc_z = NA_real_))
  sigma <- chol2inv(chol(schur))
  change <- drop(sigma %*% gradient)
  list(statistic = drop(crossprod(gradient, sigma %*% gradient)),
       # The freed effect enters unit free (`cell$unit`); the change is
       # reported in the effect's own units.
       epc = if (size == 1L) change * cell$unit else NA_real_,
       epc_z = if (size == 1L) change / sqrt(sigma[1L, 1L]) else NA_real_)
}

#' The extended log likelihood of a fit with membership covariates
#'
#' The free parameters are the membership coefficients (intercept and one
#' slope per covariate, for every class but the last) and the measurement
#' parameters of `.latents_dif_gaussian()` or `.latents_dif_categorical()`.
#'
#' @param x The fit.
#' @return A list: `theta`, `log_likelihood(theta, omitted)` with `omitted`
#'   `NULL` or `list(cell =, value =)`, `steps` (the probe of each free
#'   coordinate) and `cells` (each with `covariate`, `indicator`, `index`,
#'   `column`, `size` and `unit`). Raises
#'   `latents_unsupported_fit_statistic` for a fit outside the screen.
#' @noRd
.latents_dif_model <- function(x) {
  refuse <- function(reason) {
    stop(errorCondition(sprintf("score_tests() is not available for this fit: %s", reason),
                        class = "latents_unsupported_fit_statistic", call = NULL))
  }
  if (inherits(x, c("multilpa_transitions", "multilpa_lta", "multilpa_additive",
                    "multilpa_cross_level"))) {
    refuse("it takes a profile or class model from lpa() or lca().")
  }
  if (x$n_group_classes > 1L || length(x$group_covariates) > 0L ||
      !identical(x$profile_slopes %||% "shared", "shared") ||
      !(isTRUE(x$single_level) ||
        identical(as.integer(x$n_groups), as.integer(x$n_observations)))) {
    refuse("with membership covariates it takes a single-level model.")
  }
  if (length(x$profile_covariates) == 0L || x$n_profiles < 2L) {
    refuse("the screen for direct effects needs `profile_covariates` and two or more classes.")
  }
  if (.latents_is_weighted(x)) refuse("sampling weights are not supported.")
  if (.latents_has_design(x)) {
    refuse(paste("`strata` and `fpc` define a design-based variance, and the score",
                 "statistic's chi-square reference is model-based."))
  }
  if (isTRUE(x$noise)) refuse("a noise component is not supported.")
  if (.latents_posterior_mode(x$prior)) {
    refuse("a fit with `prior` is not at a maximum of the likelihood.")
  }
  if (!is.null(x$local_dependence) || !is.null(x$covariance_pattern)) {
    refuse("local dependencies are not supported with membership covariates.")
  }
  if (length(.latents_fit_direct_argument(x$extra_data)) > 0L ||
      length(x$fixed %||% character()) > 0L || .latents_has_constraints(x)) {
    refuse("direct effects, fixed parameters and constraints are not supported.")
  }
  if (!isTRUE(x$converged)) refuse("the fit did not converge.")
  if (.latents_boundary_active(x)) {
    refuse("a parameter is on its bound (a variance or a response probability at its floor).")
  }
  continuous <- .multilpa_continuous_names(x)
  categorical <- x$categorical %||% character()
  others <- setdiff(x$vars, c(continuous, categorical))
  if (length(others) > 0L || (length(continuous) > 0L && length(categorical) > 0L)) {
    refuse("every indicator must be continuous, or every indicator categorical.")
  }
  covariates <- as.matrix(.multilpa_membership_covariate_frame(x))
  if (ncol(covariates) != length(x$profile_covariates) || anyNA(covariates)) {
    refuse("the fit does not carry its covariates.")
  }
  coefficients <- x$profile_coefficients
  if (!is.matrix(coefficients) ||
      !identical(dim(coefficients), c(ncol(covariates) + 1L, x$n_profiles - 1L))) {
    refuse("its membership coefficients are not one column per class but the last.")
  }
  membership <- list(design = cbind(1, covariates), theta = as.vector(coefficients),
                     n_classes = x$n_profiles)
  spread <- apply(covariates, 2L, stats::sd)
  membership$steps <- 1e-4 * rep(c(1, 1 / spread), times = x$n_profiles - 1L)
  model <- if (length(continuous) > 0L) {
    structure <- x$covariance_structure %||% ""
    if (!structure %in% c("EEI", "VVI")) {
      refuse("a profile model needs the diagonal structure \"EEI\" or \"VVI\".")
    }
    y <- x$indicator_data[, x$vars, drop = FALSE]
    if (anyNA(y)) refuse("missing indicator values are not supported.")
    # The variances of a fit with covariates carry no names: their columns
    # are those of the means.
    # One row per class, or a single row shared by the classes.
    variances <- if (identical(dim(x$variances), dim(x$means))) x$variances else
      if (length(x$variances) == ncol(x$means)) {
        matrix(as.vector(x$variances), nrow(x$means), ncol(x$means), byrow = TRUE)
      } else refuse("its variances are not one per class and indicator.")
    columns <- match(x$vars, colnames(x$means))
    .latents_dif_gaussian(y, membership, x$means[, columns, drop = FALSE],
                          variances[, columns, drop = FALSE],
                          equal = identical(structure, "EEI"))
  } else {
    codes <- x$categorical_data[, x$vars, drop = FALSE]
    if (anyNA(codes)) refuse("missing indicator values are not supported.")
    .latents_dif_categorical(codes, membership, x$response_probabilities[x$vars])
  }
  # The independent likelihood must be the fitted one, at the fitted point
  # (to the precision EM stopped at; a term the screen does not model moves
  # it by far more).
  reproduced <- model$log_likelihood(model$theta, NULL)
  if (!isTRUE(all.equal(reproduced, x$log_likelihood, tolerance = 1e-6))) {
    refuse(sprintf(paste(
      "its log likelihood (%s) is not reproduced from its estimates (%s), so it",
      "holds a term the screen does not model."),
      format(x$log_likelihood, digits = 12), format(reproduced, digits = 12)))
  }
  vars <- x$vars
  model$cells <- unlist(lapply(seq_len(ncol(covariates)), function(column) {
    lapply(seq_along(vars), function(index) {
      list(covariate = colnames(covariates)[[column]], indicator = vars[[index]],
           index = index, column = column, size = model$sizes[[index]],
           unit = model$scales[[index]] / spread[[column]])
    })
  }), recursive = FALSE)
  model$covariates <- covariates
  model
}

#' Log class shares of every row from the membership coefficients
#' @param t The membership coordinates (real or complex).
#' @param membership The list with `design` and `n_classes`.
#' @return Rows by classes, the last class the reference.
#' @noRd
.latents_dif_log_shares <- function(t, membership) {
  gamma <- matrix(t, ncol(membership$design), membership$n_classes - 1L)
  eta <- cbind(membership$design %*% gamma, 0)
  eta - .latents_row_log_sum(eta)
}

#' The extended likelihood of a diagonal Gaussian model with covariates
#'
#' The measurement parameters are the means and the log variances (one per
#' class and indicator, or one per indicator when equal across classes). An
#' omitted cell shifts its indicator by `value * unit * covariate` in every
#' class.
#' @noRd
.latents_dif_gaussian <- function(y, membership, means, variances, equal) {
  n_classes <- nrow(means)
  n_vars <- ncol(means)
  n_membership <- length(membership$theta)
  log_variances <- if (equal) log(variances[1L, ]) else log(as.vector(t(variances)))
  theta <- c(membership$theta, as.vector(t(means)), log_variances)
  log_likelihood <- function(t, omitted) {
    log_share <- .latents_dif_log_shares(t[seq_len(n_membership)], membership)
    at <- n_membership
    mean <- matrix(t[at + seq_len(n_classes * n_vars)], n_classes, n_vars, byrow = TRUE)
    at <- at + n_classes * n_vars
    variance <- matrix(exp(t[at + seq_len(if (equal) n_vars else n_classes * n_vars)]),
                       n_classes, n_vars, byrow = TRUE)
    shift <- if (!is.null(omitted)) {
      membership$design[, omitted$cell$column + 1L] * omitted$value * omitted$cell$unit
    }
    columns <- vapply(seq_len(n_classes), function(k) {
      residual <- sweep(y, 2L, mean[k, ], "-")
      if (!is.null(omitted)) {
        residual[, omitted$cell$index] <- residual[, omitted$cell$index] - shift
      }
      log_share[, k] - 0.5 * rowSums(
        log(2 * pi * matrix(variance[k, ], nrow(y), n_vars, byrow = TRUE)) +
          sweep(residual^2, 2L, variance[k, ], "/"))
    }, vector(mode(t), nrow(y)))
    sum(.latents_row_log_sum(columns))
  }
  list(theta = theta, log_likelihood = log_likelihood,
       steps = c(membership$steps, 1e-4 * sqrt(as.vector(t(variances))),
                 rep(1e-4, length(log_variances))),
       sizes = rep(1L, n_vars),
       # A shift of one pooled standard deviation per covariate standard
       # deviation is the unit of the freed effect.
       scales = sqrt(colMeans(variances)))
}

#' The extended likelihood of a latent class model with covariates
#'
#' The measurement parameters are, per class and item, the log odds of each
#' category against the first. An omitted cell adds `value_c * unit *
#' covariate` to each of its item's baseline-category logits in every class.
#' @noRd
.latents_dif_categorical <- function(codes, membership, probabilities) {
  n_classes <- membership$n_classes
  n_membership <- length(membership$theta)
  n_categories <- vapply(probabilities, ncol, integer(1))
  item_logits <- lapply(probabilities, function(p) log(p[, -1L, drop = FALSE] / p[, 1L]))
  theta <- c(membership$theta, unlist(lapply(item_logits, \(l) as.vector(t(l)))))
  sizes <- vapply(item_logits, length, integer(1))
  ends <- cumsum(c(n_membership, sizes))
  rows <- nrow(codes)
  log_likelihood <- function(t, omitted) {
    log_share <- .latents_dif_log_shares(t[seq_len(n_membership)], membership)
    logits <- lapply(seq_along(sizes), function(j) {
      cbind(0, matrix(t[ends[j] + seq_len(sizes[j])], n_classes, n_categories[j] - 1L,
                      byrow = TRUE))
    })
    shift <- if (!is.null(omitted)) {
      outer(membership$design[, omitted$cell$column + 1L],
            c(0, omitted$value * omitted$cell$unit))
    }
    columns <- vapply(seq_len(n_classes), function(k) {
      terms <- vapply(seq_along(logits), function(j) {
        if (!is.null(omitted) && j == omitted$cell$index) {
          linear <- shift + matrix(logits[[j]][k, ], rows, n_categories[j], byrow = TRUE)
          linear[cbind(seq_len(rows), codes[, j])] - .latents_row_log_sum(linear)
        } else {
          (logits[[j]][k, ] - .latents_log_sum(logits[[j]][k, ]))[codes[, j]]
        }
      }, vector(mode(t), rows))
      log_share[, k] + rowSums(terms)
    }, vector(mode(t), rows))
    sum(.latents_row_log_sum(columns))
  }
  list(theta = theta, log_likelihood = log_likelihood,
       steps = c(membership$steps, rep(1e-4, sum(sizes))),
       sizes = unname(n_categories - 1L), scales = rep(1, length(sizes)))
}

#' Refit with the flagged direct effects freed, and compare
#'
#' The fit's own call is evaluated again where score_tests() was called, with
#' `direct_effects` set to the flagged cells (as [stats::update()] does).
#' A model the engine does not fit (direct effects on continuous indicators
#' are not combined with `profile_covariates`) fails with the engine's own
#' message, as `latents_refit_failed`. The classes of the refit are matched to the screened fit's
#' by their posterior probabilities, so the membership coefficients are
#' compared class by class in the screened fit's order and reference class.
#'
#' @param x The screened fit.
#' @param screen The screen's table.
#' @param alpha The level of the flags, for the message.
#' @param env Where the call is evaluated.
#' @return A `latents_table`, one row per quantity: `quantity`
#'   (`"log_likelihood"`, `"n_parameters"`, `"bic"`, then one
#'   `"<term> -> <class>"` per membership coefficient), `screened`,
#'   `refitted` and `change`. The freed effects are its attribute
#'   `"direct_effects"` and its title.
#' @noRd
.latents_dif_refit <- function(x, screen, alpha, env) {
  flagged <- screen[screen$flagged, , drop = FALSE]
  if (nrow(flagged) == 0L) {
    stop(errorCondition(sprintf(paste(
      "No direct effect is flagged (adjusted p below %s), so there is no model",
      "to refit."), format(alpha)), class = "latents_no_flagged_effects", call = NULL))
  }
  terms <- sprintf("%s ~ %s", flagged$indicator, flagged$covariate)
  call <- x$call
  if (!is.call(call)) {
    stop(errorCondition("The fit does not carry its call, so it cannot be refitted.",
                        class = "latents_unsupported_fit_statistic", call = NULL))
  }
  call$direct_effects <- terms
  # The data the fit keeps, so the refit does not depend on the caller's
  # object still being there under its name.
  if (is.data.frame(x$data)) call$data <- x$data
  refitted <- tryCatch(eval(call, envir = env), error = function(e) {
    stop(errorCondition(sprintf(
      "The refit with the direct effects %s failed: %s", toString(terms),
      conditionMessage(e)), class = c("latents_refit_failed", class(e)), call = NULL))
  })
  if (!isTRUE(refitted$converged)) {
    warning(warningCondition(
      "The refit with the flagged direct effects did not converge.",
      class = "latents_no_converge", call = NULL))
  }
  order <- .latents_dif_match_classes(x$subject_posteriors, refitted$subject_posteriors)
  # Full logits (last class zero), reordered, then against the last class again.
  full <- cbind(refitted$profile_coefficients, 0)[, order, drop = FALSE]
  aligned <- (full - full[, ncol(full)])[, -ncol(full), drop = FALSE]
  before <- x$profile_coefficients
  quantity <- c("log_likelihood", "n_parameters", "bic",
                as.vector(outer(rownames(before), colnames(before),
                                function(term, class) sprintf("%s -> %s", term, class))))
  table <- data.frame(
    quantity = quantity,
    screened = c(x$log_likelihood, x$n_parameters, x$bic, as.vector(before)),
    refitted = c(refitted$log_likelihood, refitted$n_parameters, refitted$bic,
                 as.vector(aligned)),
    stringsAsFactors = FALSE)
  table$change <- table$refitted - table$screened
  table <- .latents_table(table, title = sprintf(
    "Refit with the flagged direct effects freed: %s", toString(terms)))
  attr(table, "direct_effects") <- terms
  table
}

#' Match the classes of a refit to those of the first fit
#'
#' Each class of the first fit takes the refit's class whose posterior
#' probabilities correlate most with its own, greedily from the strongest
#' match, so the result is a permutation.
#' @param first,second Rows by classes posterior probabilities.
#' @return For each class of `first`, the matching class of `second`.
#' @noRd
.latents_dif_match_classes <- function(first, second) {
  stopifnot("the two fits classify the same rows into the same number of classes" =
              identical(dim(first), dim(second)))
  agreement <- crossprod(first, second)
  n_classes <- ncol(first)
  Reduce(function(match, step) {
    open <- agreement
    open[!is.na(match), ] <- -Inf
    open[, match[!is.na(match)]] <- -Inf
    best <- arrayInd(which.max(open), dim(open))
    match[best[1L]] <- best[2L]
    match
  }, seq_len(n_classes), rep(NA_integer_, n_classes))
}
