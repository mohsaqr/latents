# Two-part (semicontinuous) growth mixtures: mixture_regression(random =,
# family = "two_part").
#
# A semicontinuous outcome y_ij >= 0 (an amount that is often zero) is read
# as two outcomes (Olsen and Schafer, 2001; Mplus's DATA TWOPART): the binary
# u_ij = 1(y_ij > 0), whether there is any amount, and, where there is, the
# amount m_ij = log y_ij (or y_ij itself). Within class k
#
#   logit P(u_ij = 1) = x_ij' alpha_k + c_ij' alpha_c + z_u,ij' b_u,i,
#   m_ij | u_ij = 1   ~ N(x_ij' beta_k + c_ij' beta_c + z_m,ij' b_m,i, sigma^2),
#   (b_u,i, b_m,i)    ~ N(0, G_k),
#
# so each part has its own growth model and the random effects of the two
# parts are correlated: a person who is more often positive may also have
# larger amounts. The model is the integrated growth mixture
# (R/growth-integrated.R) of the stacked rows: one binary row per
# observation and one continuous row per positive observation, every design
# column split by part ("binary:<term>", "continuous:<term>"). The density
# of a row is the Bernoulli (logit or probit) density of a binary row and
# the normal density of a continuous one (with the Jacobian -log y_ij of the
# log, so the log likelihood is that of y and is comparable between the two
# distributions of the positive part).
#
# References:
#   Olsen, M. K., & Schafer, J. L. (2001). A two-part random-effects model
#     for semicontinuous longitudinal data. Journal of the American
#     Statistical Association, 96(454), 730-745.
#   Tooze, J. A., Grunwald, G. K., & Jones, R. H. (2002). Analysis of
#     repeated measures data with clumping at zero. Statistical Methods in
#     Medical Research, 11(4), 341-355.
#   Muthen, B. (2001). Two-part growth mixture modeling. Unpublished
#     manuscript, University of California, Los Angeles.

#' Whether a specification is a two-part growth mixture
#' @noRd
.tp_is <- function(spec) identical(spec$family, "two_part")

#' Whether a family has a normal residual variance in the integrated engine
#'
#' The censored normal, and the continuous part of a two-part outcome.
#' @param family The family name.
#' @noRd
.gi_normal <- function(family) .mixture_normal(family) || identical(family, "two_part")

#' Refuse what a two-part growth mixture does not take
#'
#' An `offset()` is refused on the formula, not on its values: one that is
#' zero in the fitted rows would otherwise be accepted and then move both
#' parts of a prediction for new rows whose offset is not zero. It has no
#' single place in a two-part model (the logit of any amount, or the mean of
#' the amounts; GLMMadaptive's hurdle models give each part its own formula
#' and its own offset, which one `formula` for both parts cannot say).
#' @param family,random,binary_random,formula,common As given to
#'   [mixture_regression()], the formulas resolved.
#' @param positive_given Whether `positive` was given.
#' @return `NULL`, invisibly; raises `latents_bad_argument`.
#' @noRd
.tp_check_arguments <- function(family, random, positive_given, binary_random,
                                formula = NULL, common = NULL) {
  two_part <- identical(family, "two_part")
  bad <- function(message) {
    stop(errorCondition(message, class = "latents_bad_argument", call = NULL))
  }
  if (!two_part && (positive_given || !is.null(binary_random))) {
    bad(paste("`positive` and `binary_random` describe the two parts of a",
              "semicontinuous outcome; they need `family = \"two_part\"`."))
  }
  if (!two_part) return(invisible(NULL))
  if (is.null(random)) {
    bad(paste("`family = \"two_part\"` is a growth mixture of a semicontinuous",
              "outcome: it needs `random` (the random effects of the positive",
              "part; `binary_random` gives those of the binary part), `id` and",
              "`class_level = \"group\"`."))
  }
  if (!is.null(binary_random) && length(binary_random) != 2L) {
    bad(paste("`binary_random` must be a one-sided formula such as `~ 1 + time`",
              "(or variable names): the random effects of the binary part have",
              "no response of their own."))
  }
  with_offset <- vapply(Filter(Negate(is.null), list(formula, common)), function(one) {
    !is.null(attr(stats::terms(one), "offset"))
  }, logical(1))
  if (any(with_offset)) {
    bad(paste("An offset has no single place in a two-part model (the logit of any",
              "amount, or the mean of the amounts): remove `offset()` from `formula`."))
  }
  invisible(NULL)
}

#' The random-effect variables of both parts, as one formula
#'
#' The default time of occasion-specific variances is the first numeric
#' variable of the random effects: of either part's, for a two-part outcome
#' (the positive part's first).
#' @param random,binary_random One-sided formulas, or `NULL`.
#' @return A one-sided formula of their variables (`~ 1` without any).
#' @noRd
.tp_time_formula <- function(random, binary_random) {
  variables <- unique(c(all.vars(random %||% ~ 1), all.vars(binary_random %||% ~ 1)))
  if (length(variables) == 0L) return(stats::as.formula("~ 1", env = baseenv()))
  stats::reformulate(sprintf("`%s`", variables), env = baseenv())
}

#' The amounts of a two-part outcome, checked
#' @param y The outcome on the fitted rows.
#' @return `y`; raises `latents_bad_data`.
#' @noRd
.tp_check_response <- function(y) {
  bad <- function(message) {
    stop(errorCondition(message, class = "latents_bad_data", call = NULL))
  }
  if (!is.numeric(y) || any(!is.finite(y)) || any(y < 0)) {
    bad(paste("A two-part outcome is a finite, non-negative amount: zero where",
              "there is none and positive where there is."))
  }
  if (!any(y > 0) || all(y > 0)) {
    bad(paste("A two-part outcome needs both zeros and positive amounts: without",
              "zeros the gaussian family fits the amounts, and without positive",
              "amounts the binomial family fits their presence."))
  }
  y
}

#' Refuse a positive part the data cannot estimate
#'
#' The continuous part is a regression of the positive amounts only: it
#' needs more of them than it has coefficients (every class's and the shared
#' ones) and a residual variance, amounts that are not all equal, and a
#' design of full rank on the rows that have one (a predictor that is
#' constant among the positive amounts is aliased with the intercept there,
#' whatever it is over all the rows).
#' @param base The regression specification of the amounts.
#' @param positive `"lognormal"` or `"normal"`.
#' @return `NULL`, invisibly; raises `latents_not_identified`.
#' @noRd
.tp_check_positive_part <- function(base, positive) {
  refuse <- function(message) {
    stop(errorCondition(message, class = "latents_not_identified", call = NULL))
  }
  rows <- which(base$y > 0)
  amounts <- if (identical(positive, "lognormal")) log(base$y[rows]) else base$y[rows]
  n_coefficients <- base$n_classes * ncol(base$x) + ncol(base$z)
  if (length(rows) <= n_coefficients) {
    refuse(sprintf(paste(
      "The positive part has %d coefficient%s and a residual variance, and the",
      "outcome only %d positive amount%s: the model of the amounts is not",
      "identified. Fewer classes or predictors, or `family = \"binomial\"` for",
      "whether there is any amount."), n_coefficients,
      if (n_coefficients == 1L) "" else "s", length(rows),
      if (length(rows) == 1L) "" else "s"))
  }
  spread <- stats::var(amounts)
  if (!is.finite(spread) || spread <= .Machine$double.eps * max(1, mean(amounts)^2)) {
    refuse(paste(
      "The positive amounts are all equal, so their part has no variance to",
      "model: `family = \"binomial\"` fits whether there is any amount."))
  }
  design <- cbind(base$x, base$z)[rows, , drop = FALSE]
  decomposition <- qr(sweep(design, 2L, pmax(sqrt(colSums(design^2)), .Machine$double.xmin),
                            "/"), tol = 1e-10)
  if (decomposition$rank < ncol(design)) {
    aliased <- colnames(design)[decomposition$pivot[-seq_len(decomposition$rank)]]
    refuse(sprintf(paste(
      "On the rows with a positive amount the predictors are collinear: %s",
      "cannot be told from the others there (a predictor that is constant",
      "wherever the amount is positive, say), so the positive part's",
      "coefficients are not identified."),
      paste(sprintf("`%s`", aliased), collapse = ", ")))
  }
  invisible(NULL)
}

#' Stack a specification of the amounts into its binary and continuous rows
#'
#' @param base The regression specification of the amounts (family
#'   `"gaussian"`), with `random_design` (the continuous part's) and
#'   `binary_random_design`.
#' @param positive `"lognormal"` or `"normal"`.
#' @param min_variance The caller's floor, relative to the variance of the
#'   continuous response.
#' @param with_response Whether the amounts are known: without them (new
#'   rows to predict the mean of) every row has both parts.
#' @return The stacked specification of family `"two_part"`: `part_binary`
#'   marks the binary rows, `source_row` the row of `base` each came from,
#'   `jacobian` the log Jacobian of the transformation, and `base` keeps the
#'   unstacked specification.
#' @noRd
.tp_stack <- function(base, positive, min_variance, with_response = TRUE) {
  n <- base$n
  amount <- base$y
  continuous_rows <- if (with_response) which(amount > 0) else seq_len(n)
  rows <- c(seq_len(n), continuous_rows)
  binary <- rep(c(TRUE, FALSE), c(n, length(continuous_rows)))
  by_part <- function(design) {
    picked <- design[rows, , drop = FALSE]
    out <- cbind(picked * binary, picked * !binary)
    colnames(out) <- c(sprintf("binary:%s", colnames(design)),
                       sprintf("continuous:%s", colnames(design)))[seq_len(ncol(out))]
    out
  }
  logged <- identical(positive, "lognormal")
  observed <- with_response & !binary
  response <- rep(0, length(rows))
  response[binary] <- if (with_response) as.numeric(amount > 0) else 0
  jacobian <- rep(0, length(rows))
  if (with_response) {
    response[observed] <- if (logged) log(amount[continuous_rows]) else
      amount[continuous_rows]
    if (logged) jacobian[observed] <- -log(amount[continuous_rows])
  }
  spec <- base
  spec$family <- "two_part"
  spec$positive <- positive
  spec$n <- length(rows)
  spec$part_binary <- binary
  spec$source_row <- rows
  spec$y <- response
  spec$jacobian <- jacobian
  spec$trials <- rep(1, length(rows))
  spec$log_normalizer <- rep(0, length(rows))
  spec$x <- by_part(base$x)
  spec$z <- by_part(base$z)
  spec$offset <- base$offset[rows]
  binary_design <- base$binary_random_design[rows, , drop = FALSE] * binary
  continuous_design <- base$random_design[rows, , drop = FALSE] * !binary
  spec$random_design <- cbind(binary_design, continuous_design)
  colnames(spec$random_design) <- c(
    sprintf("binary:%s", colnames(base$binary_random_design)),
    sprintf("continuous:%s", colnames(base$random_design)))[seq_len(ncol(spec$random_design))]
  spec$group_index <- base$group_index[rows]
  spec$kept_rows <- base$kept_rows[rows]
  if (!is.null(base$occasion_index)) spec$occasion_index <- base$occasion_index[rows]
  if (with_response) {
    spread <- stats::var(response[!binary])
    spec$min_variance <- min_variance *
      max(if (is.finite(spread)) spread else 1, .Machine$double.xmin)
  }
  spec$base <- base
  spec
}

#' The two-part specification of the amounts in `data`
#'
#' @param base The regression specification of the amounts.
#' @param data The data the specification was built on.
#' @param binary_random One-sided formula of the binary part's random
#'   effects, or `NULL` for a random intercept.
#' @param positive,min_variance As `.tp_stack()`.
#' @return The stacked specification.
#' @noRd
.tp_spec <- function(base, data, binary_random, positive, min_variance) {
  .tp_check_response(base$y)
  .tp_check_positive_part(base, positive)
  binary_random <- binary_random %||% ~ 1
  rows <- data[base$kept_rows, , drop = FALSE]
  absent <- setdiff(all.vars(binary_random), names(rows))
  if (length(absent) > 0L || anyNA(rows[all.vars(binary_random)])) {
    stop(errorCondition(sprintf(paste(
      "`binary_random` needs columns of `data` without missing values on the",
      "fitted rows%s."), if (length(absent)) sprintf(
        "; `data` has no %s", paste(sprintf("`%s`", absent), collapse = ", ")) else ""),
      class = "latents_bad_data", call = NULL))
  }
  frame <- stats::model.frame(binary_random, data = rows, na.action = stats::na.fail,
                              drop.unused.levels = TRUE)
  base$binary_random <- binary_random
  base$binary_random_terms <- stats::terms(frame)
  base$binary_random_xlevels <- stats::.getXlevels(base$binary_random_terms, frame)
  base$binary_random_design <- stats::model.matrix(base$binary_random_terms, frame)
  # The typical rows of the trajectories need every variable of both parts.
  extra <- setdiff(all.vars(binary_random), names(base$model_data))
  base$model_data[extra] <- rows[extra]
  if (any(!is.finite(base$binary_random_design))) {
    stop(errorCondition("The evaluated random-effects design must be finite.",
                        class = "latents_bad_data", call = NULL))
  }
  spec <- .tp_stack(base, positive, min_variance)
  # Every person needs a positive amount somewhere in the sample for the
  # continuous part to be a model of persons; an occasion's variance needs
  # positive amounts at that occasion.
  if (!is.null(spec$occasion_index)) {
    seen <- tabulate(spec$occasion_index[!spec$part_binary], length(spec$occasion_levels))
    if (any(seen < 2L)) {
      stop(errorCondition(sprintf(paste(
        "Occasion-specific variances of the positive part need at least two",
        "positive amounts at every occasion; %s has fewer."),
        paste(spec$occasion_levels[seen < 2L], collapse = ", ")),
        class = "latents_not_identified", call = NULL))
    }
  }
  spec
}

#' Check that the two parts' random designs identify the covariance
#'
#' The binary part has no residual variance and the continuous part has one:
#' each part's own covariance entries are checked on its own rows, the
#' continuous part's against its residual variance. The covariance of the
#' two parts together is then checked on the persons' stacked rows
#' (`.tp_check_joint_covariance()`).
#' @param spec The stacked specification.
#' @return `NULL`, invisibly; raises `latents_not_identified`.
#' @noRd
.tp_check_covariance_design <- function(spec) {
  part <- function(binary) {
    rows <- which(spec$part_binary == binary)
    columns <- which(startsWith(colnames(spec$random_design),
                                if (binary) "binary:" else "continuous:"))
    if (length(columns) == 0L) return(NULL)
    own <- spec
    own$n <- length(rows)
    own$random_design <- spec$random_design[rows, columns, drop = FALSE]
    own$group_index <- spec$group_index[rows]
    own$row_weights <- NULL
    if (!is.null(spec$occasion_index)) own$occasion_index <- spec$occasion_index[rows]
    own
  }
  binary <- part(TRUE)
  continuous <- part(FALSE)
  refuse <- function(message) {
    stop(errorCondition(message, class = "latents_not_identified", call = NULL))
  }
  if (!is.null(binary)) {
    # One binary observation cannot tell a random effect from the scale of
    # the link (exactly so under the probit, whose mixture over a normal
    # random effect is a probit again), as for a binary growth mixture.
    if (all(tabulate(binary$group_index, spec$n_groups) <= 1L)) {
      refuse(paste(
        "Every person has only one observation, and one binary observation",
        "cannot tell a random effect of the binary part from the scale of its",
        "link: the binary part's random effects need repeated observations of",
        "a person (`binary_random = ~ 0` leaves them out)."))
    }
    binary$variance <- "equal"
    .growth_check_covariance_design(binary, residual = FALSE)
  }
  if (!is.null(continuous)) {
    if (all(tabulate(continuous$group_index, spec$n_groups) <= 1L) &&
        any(endsWith(colnames(continuous$random_design), "(Intercept)"))) {
      refuse(paste(
        "No person has more than one positive amount, so the random intercept",
        "of the positive part and its residual variance are indistinguishable."))
    }
    .growth_check_covariance_design(continuous, residual = TRUE)
  }
  .tp_check_joint_covariance(spec)
  invisible(NULL)
}

#' Check that the stacked rows identify the joint random-effect covariance
#'
#' A person's stacked rows have, on the scale of the linear predictors, the
#' covariance Z G Z' + D: Z the random design (a binary row has the binary
#' part's columns, a continuous row the continuous part's) and D diagonal,
#' the residual variance on the continuous rows (the occasion's, when each
#' has its own) and the fixed variance of the link on the binary rows.
#' Rescaling the binary rows only rescales the binary part's coefficients
#' and random effects, so the link's variance counts as one more free scale.
#' Every free entry of G and every such scale multiplies a known matrix; if
#' these are linearly dependent over the persons, distinct covariance
#' matrices give the same distribution of the stacked rows. Two cases are
#' named: a covariance between a random effect of the binary part and one of
#' the continuous part enters a person's likelihood only if the person has
#' a binary row on which the first is active and a positive amount on which
#' the second is; and no entry of G may be confounded with another.
#' @param spec The stacked specification.
#' @return `NULL`, invisibly; raises `latents_not_identified`.
#' @noRd
.tp_check_joint_covariance <- function(spec) {
  design <- spec$random_design
  q <- ncol(design)
  terms <- colnames(design)
  of_binary <- startsWith(terms, "binary:")
  refuse <- function(message) {
    stop(errorCondition(message, class = "latents_not_identified", call = NULL))
  }
  free <- which(if (isTRUE(spec$random_diagonal)) diag(TRUE, q) else
    upper.tri(matrix(FALSE, q, q), diag = TRUE), arr.ind = TRUE)
  # Which persons have each random effect active on a row of its part.
  active <- vapply(seq_len(q), function(a) {
    tabulate(spec$group_index[design[, a] != 0], spec$n_groups) > 0L
  }, logical(spec$n_groups)) |> matrix(spec$n_groups, q)
  across <- which(of_binary[free[, 1L]] != of_binary[free[, 2L]])
  unseen <- across[vapply(across, function(j) {
    !any(active[, free[j, 1L]] & active[, free[j, 2L]])
  }, logical(1))]
  if (length(unseen) > 0L) {
    pair <- free[unseen[1L], ]
    refuse(sprintf(paste(
      "No person has both a binary observation on which the random effect %s is",
      "active and a positive amount on which %s is: their covariance enters no",
      "person's likelihood and cannot be estimated. `random_diagonal = TRUE`",
      "leaves the covariances out."), terms[pair[1L]], terms[pair[2L]]))
  }
  # The residual scale of each stacked row: the binary rows', then the
  # continuous rows' (one, or one per occasion).
  occasion <- .growth_is_occasion(spec)
  scale_of <- ifelse(spec$part_binary, 1L,
                     1L + if (occasion) spec$occasion_index else 1L)
  n_scales <- max(scale_of)
  rows <- split(seq_len(spec$n), spec$group_index)
  keys <- vapply(rows, function(i) paste(
    paste(sprintf("%a", as.vector(design[i, , drop = FALSE])), collapse = ":"),
    paste(scale_of[i], collapse = ":"), sep = "/"), "")
  rows <- rows[!duplicated(keys)]
  # The Gram matrix of the components' matrices, summed over the persons, so
  # that a long person's own block is never kept.
  gram <- Reduce(`+`, lapply(rows, function(i) {
    z <- design[i, , drop = FALSE]
    pairs <- which(upper.tri(matrix(FALSE, length(i), length(i)), diag = TRUE),
                   arr.ind = TRUE)
    weight <- ifelse(pairs[, 1L] == pairs[, 2L], 1, sqrt(2))
    random <- vapply(seq_len(nrow(free)), function(j) {
      a <- free[j, 1L]
      b <- free[j, 2L]
      product <- z[pairs[, 1L], a] * z[pairs[, 2L], b]
      if (a != b) product <- product + z[pairs[, 1L], b] * z[pairs[, 2L], a]
      product
    }, numeric(nrow(pairs))) |> matrix(nrow(pairs), nrow(free))
    scales <- vapply(seq_len(n_scales), function(s) {
      as.numeric(pairs[, 1L] == pairs[, 2L] & scale_of[i][pairs[, 1L]] == s)
    }, numeric(nrow(pairs))) |> matrix(nrow(pairs), n_scales)
    crossprod(cbind(random, scales) * weight)
  }))
  size <- sqrt(diag(gram))
  present <- size > 0
  correlation <- gram[present, present, drop = FALSE] / tcrossprod(size[present])
  smallest <- min(eigen(correlation, symmetric = TRUE, only.values = TRUE)$values)
  if (any(!present[seq_len(nrow(free))]) || smallest < 1e-12) {
    refuse(sprintf(paste(
      "The persons' rows do not identify the %d variances and covariances of the",
      "random effects of the two parts beside the residual variance%s of the",
      "positive part and the scale of the binary part's link: some of them are",
      "confounded. More occasions, or a simpler `random` or `binary_random`."),
      nrow(free), if (n_scales > 2L) "s" else ""))
  }
  invisible(NULL)
}

#' Row log densities of a two-part outcome
#' @inheritParams .gi_log_density
#' @return A rows-by-classes matrix.
#' @noRd
.tp_log_density <- function(spec, params, eta) {
  binary <- spec$part_binary
  out <- matrix(0, nrow(eta), ncol(eta))
  any_amount <- spec$y[binary]
  at <- eta[binary, , drop = FALSE]
  out[binary, ] <- if (.mixture_probit(spec)) {
    .mixture_probit_pieces(any_amount, rep(1, length(any_amount)), at,
                           derivatives = FALSE)$log_density
  } else any_amount * at - .mixture_log1pexp(at)
  variance <- .gi_dispersion(spec, params, eta)[!binary, , drop = FALSE]
  residual <- spec$y[!binary] - eta[!binary, , drop = FALSE]
  out[!binary, ] <- -0.5 * log(2 * pi * variance) - residual^2 / (2 * variance) +
    spec$jacobian[!binary]
  out
}

#' Derivatives of the two-part row log densities in eta
#' @inheritParams .gi_log_density
#' @return A list of rows-by-classes matrices `gradient` and `weight` (minus
#'   the second derivative).
#' @noRd
.tp_eta_derivatives <- function(spec, params, eta) {
  binary <- spec$part_binary
  gradient <- weight <- matrix(0, nrow(eta), ncol(eta))
  any_amount <- spec$y[binary]
  at <- eta[binary, , drop = FALSE]
  if (.mixture_probit(spec)) {
    pieces <- .mixture_probit_pieces(any_amount, rep(1, length(any_amount)), at)
    gradient[binary, ] <- pieces$gradient
    weight[binary, ] <- pieces$weight
  } else {
    probability <- stats::plogis(at)
    gradient[binary, ] <- any_amount - probability
    weight[binary, ] <- probability * (1 - probability)
  }
  variance <- .gi_dispersion(spec, params, eta)[!binary, , drop = FALSE]
  gradient[!binary, ] <- (spec$y[!binary] - eta[!binary, , drop = FALSE]) / variance
  weight[!binary, ] <- 1 / variance
  list(gradient = gradient, weight = weight)
}

#' Row derivatives of the two-part log density in the log residual variance
#' @inheritParams .gi_log_density
#' @return A rows-by-classes matrix, zero on the binary rows.
#' @noRd
.tp_log_variance_scores <- function(spec, params, eta) {
  binary <- spec$part_binary
  out <- matrix(0, nrow(eta), ncol(eta))
  variance <- .gi_dispersion(spec, params, eta)[!binary, , drop = FALSE]
  residual <- spec$y[!binary] - eta[!binary, , drop = FALSE]
  out[!binary, ] <- (residual^2 / variance - 1) / 2
  out
}

# ---------------------------------------------------------------------------
# Starts: the two-part latent class growth model (no random effects) by EM

#' E-step of the two-part model without random effects
#' @noRd
.tp_seed_expectation <- function(spec, params) {
  eta <- .mixture_linear_predictors(spec, params)
  .mixture_structure_expectation(spec, params, .tp_log_density(spec, params, eta))
}

#' M-step of the two-part model without random effects
#'
#' Newton steps on the class and shared coefficients of both parts (the
#' expected complete-data log likelihood is concave in them; each step is
#' halved until it rises), then the residual variance of the continuous rows
#' in closed form, then the class shares.
#' @param spec The stacked specification, one residual variance per class or
#'   shared.
#' @param params The parameter list.
#' @param expectation From `.tp_seed_expectation()`.
#' @return The updated parameter list.
#' @noRd
.tp_seed_maximization <- function(spec, params, expectation) {
  tau <- expectation$tau
  k <- spec$n_classes
  p <- ncol(spec$x)
  q <- ncol(spec$z)
  objective <- function(point) {
    sum(tau * .tp_log_density(spec, point, .mixture_linear_predictors(spec, point)))
  }
  move <- function(point, direction, step) {
    point$beta[] <- point$beta + step * direction[seq_len(p * k)]
    if (q > 0L) point$common[] <- point$common + step * direction[p * k + seq_len(q)]
    point
  }
  newton <- function(point, iteration) {
    pieces <- .tp_eta_derivatives(spec, point, .mixture_linear_predictors(spec, point))
    slope <- tau * pieces$gradient
    curve <- tau * pieces$weight
    gradient <- c(as.vector(crossprod(spec$x, slope)),
                  if (q > 0L) rowSums(crossprod(spec$z, slope)))
    information <- .mixture_block_diagonal(lapply(seq_len(k), function(j) {
      crossprod(spec$x, spec$x * curve[, j])
    }))
    if (q > 0L) {
      cross <- do.call(rbind, lapply(seq_len(k), function(j) {
        crossprod(spec$x, spec$z * curve[, j])
      }))
      information <- rbind(cbind(information, cross),
                           cbind(t(cross), crossprod(spec$z, spec$z * rowSums(curve))))
    }
    ridge <- 1e-8 * (1 + max(abs(diag(information))))
    direction <- .mixture_solve(information + diag(ridge, nrow(information)), gradient)
    current <- objective(point)
    steps <- 2^-(0:12)
    values <- vapply(steps, function(step) {
      value <- objective(move(point, direction, step))
      if (is.finite(value)) value else -Inf
    }, numeric(1))
    risen <- which(values >= current)
    if (length(risen) == 0L) point else move(point, direction, steps[risen[1L]])
  }
  params <- Reduce(newton, seq_len(3L), params)
  continuous <- !spec$part_binary
  residual <- (spec$y[continuous] -
                 .mixture_linear_predictors(spec, params)[continuous, , drop = FALSE])^2
  weight <- tau[continuous, , drop = FALSE]
  params$sigma2 <- if (identical(spec$variance, "varying")) {
    colSums(weight * residual) / pmax(colSums(weight), .Machine$double.xmin)
  } else rep(sum(weight * residual) / sum(weight), k)
  params$sigma2 <- pmax(params$sigma2, spec$min_variance)
  .mixture_update_mixing(spec, params, expectation)
}

#' Each person's least-squares coefficients on a design, pooled where short
#' @param design Rows-by-columns design.
#' @param y The rows' response.
#' @param group The rows' person, in `seq_len(n_groups)`.
#' @param n_groups Number of persons.
#' @return A persons-by-columns matrix.
#' @noRd
.tp_person_coefficients <- function(design, y, group, n_groups) {
  pooled <- qr.coef(qr(design), y)
  pooled[is.na(pooled)] <- 0
  rows <- split(seq_along(y), factor(group, levels = seq_len(n_groups)))
  t(vapply(rows, function(at) {
    if (length(at) <= ncol(design)) return(pooled)
    fitted <- qr.coef(qr(design[at, , drop = FALSE]), y[at])
    ifelse(is.na(fitted), pooled, fitted)
  }, numeric(ncol(design)))) |> matrix(n_groups, ncol(design))
}

#' Starts of a two-part growth mixture: maxima of the model without random
#' effects
#'
#' One partition of the persons from their own trajectories in both parts
#' (each person's least-squares coefficients of any amount and of the
#' amounts on the class-specific design, standardized and grouped by Ward's
#' method, as `.growth_trajectory_seed()`), then `n_starts` random
#' partitions; each is run by EM of the two-part model without random
#' effects. The partition by trajectories is the informed start of this
#' family: `search = "random"` leaves it out (and draws one random partition
#' when `n_starts` is zero, so that there is a start).
#' @param spec The stacked specification.
#' @param n_starts,max_iter,tol,search As in [mixture_regression()].
#' @return A list of starts as `.mixture_run_starts()` returns them:
#'   `params`, `expectation`, `converged`, `degenerate` and `kind`.
#' @noRd
.tp_seeds <- function(spec, n_starts, max_iter, tol, search = c("informed", "random")) {
  search <- match.arg(search)
  seed_spec <- spec
  if (.growth_is_occasion(seed_spec)) {
    seed_spec$variance <- if (identical(spec$variance, "occasion")) "equal" else "varying"
  }
  binary <- spec$part_binary
  informed <- if (identical(search, "informed")) {
    design <- spec$base$x
    features <- cbind(
      .tp_person_coefficients(design, spec$y[binary], spec$group_index[binary],
                              spec$n_groups),
      .tp_person_coefficients(design[spec$source_row[!binary], , drop = FALSE],
                              spec$y[!binary], spec$group_index[!binary], spec$n_groups))
    spread <- apply(features, 2L, stats::sd)
    usable <- is.finite(spread) & spread > 0
    standardized <- if (any(usable)) {
      scale(features[, usable, drop = FALSE], scale = spread[usable])
    } else matrix(0, spec$n_groups, 1L)
    list(list(labels = .multilpa_ward_assignments(unname(as.matrix(standardized)),
                                                  spec$n_classes),
              kind = "trajectories"))
  }
  n_random <- if (is.null(informed)) max(n_starts, 1L) else n_starts
  launches <- c(informed, lapply(seq_len(n_random), function(start) {
    list(labels = sample(rep_len(seq_len(spec$n_classes), spec$n_groups)),
         kind = "random")
  }))
  null <- .mixture_null_params(.gi_pack_spec(seed_spec))
  null$sigma2[] <- max(stats::var(spec$y[!binary]), spec$min_variance)
  lapply(launches, function(launch) {
    start <- .tp_seed_maximization(seed_spec, null,
                                   .mixture_seed_expectation(seed_spec, launch$labels))
    fit <- .latents_em(start, function(point) .tp_seed_expectation(seed_spec, point),
                       function(point, expectation) {
                         .tp_seed_maximization(seed_spec, point, expectation)
                       }, min(max_iter, 200L), max(tol, 1e-6),
                       .mixture_em_settings(stop_scale = spec$n))
    sizes <- colSums(fit$expectation$group_tau)
    list(params = fit$state, expectation = fit$expectation, converged = fit$converged,
         iterations = fit$iterations,
         degenerate = any(sizes < ncol(spec$x) + 1L) ||
           any(fit$state$sigma2 <= spec$min_variance * (1 + 1e-8)),
         kind = launch$kind)
  })
}

#' Starting random effects of a two-part growth mixture
#'
#' Half a unit of variance on the link scale for the binary part's random
#' intercept and half the residual variance for the continuous part's (whose
#' residual keeps the other half); every other random term the variance
#' that gives it a quarter of its part's intercept spread over the term's
#' range; no covariance between or within the parts.
#' @param spec The stacked specification.
#' @param params Parameters of the model without random effects.
#' @return The parameter list with `random_factor` (and occasion variances).
#' @noRd
.tp_start_params <- function(spec, params) {
  terms <- colnames(spec$random_design)
  of_binary <- startsWith(terms, "binary:")
  level <- ifelse(of_binary, 0.5, mean(params$sigma2) / 2)
  params$sigma2 <- params$sigma2 / 2
  spread <- vapply(seq_along(terms), function(a) {
    stats::var(spec$random_design[spec$part_binary == of_binary[a], a])
  }, numeric(1))
  intercept <- endsWith(terms, ":(Intercept)")
  variances <- ifelse(intercept | !is.finite(spread) | spread <= 0, level,
                      level / 4 / pmax(spread, .Machine$double.eps))
  n_matrices <- if (identical(spec$random_covariance, "equal")) 1L else spec$n_classes
  params$random_factor <- rep(list(diag(sqrt(variances), spec$n_random)), n_matrices)
  if (.growth_is_occasion(spec)) {
    params$occasion_variance <- matrix(mean(params$sigma2),
                                       length(spec$occasion_levels), spec$n_classes)
  }
  params
}

#' Largest posterior-weighted count of an outcome that counts as none
#'
#' A class whose persons have, weighted by their posterior probabilities of
#' the class, fewer than one ten-thousandth of a zero (or of a positive
#' amount) has none: the maximum of its binary intercept would lie beyond a
#' logit of log(n / 1e-4), where the search stops short of it.
#' @noRd
.tp_empty_count <- function() 1e-4

#' Coordinates of a two-part fit that a class without zeros or without
#' positive amounts leaves at a boundary
#'
#' A class all of whose persons are always positive (or never) has a binary
#' part with no maximum: its probability of any amount goes to one (zero)
#' and the coefficients run off until the search stops, with standard errors
#' that only say where it stopped. A class without positive amounts has,
#' besides, no data on its continuous part at all. Their coordinates are
#' held: reported, with no standard error.
#' @param spec The stacked specification.
#' @param posterior Persons-by-classes posterior probabilities.
#' @param names_theta Names of the packed estimates.
#' @return A list with `held`, the names of the held coordinates, and
#'   `classes`, a data frame of the classes concerned (`class`, `zeros`,
#'   `positive`: the weighted counts).
#' @noRd
.tp_separation <- function(spec, posterior, names_theta) {
  binary <- spec$part_binary
  weight <- posterior[spec$group_index[binary], , drop = FALSE]
  positive <- colSums(weight * spec$y[binary])
  zeros <- colSums(weight * (1 - spec$y[binary]))
  no_positive <- positive < .tp_empty_count()
  no_zeros <- zeros < .tp_empty_count()
  held <- unlist(lapply(which(no_positive | no_zeros), function(k) {
    class <- sprintf("class_%d", k)
    starts <- function(prefix) startsWith(names_theta, sprintf(prefix, class))
    # The class's own random-effect covariance, when the classes differ in it.
    random <- starts("random.log_cholesky.%s.") | starts("random.cholesky.%s.")
    names_theta[
      starts("coefficient.%s.binary:") |
        (random & grepl("binary:", names_theta, fixed = TRUE)) |
        (no_positive[k] & (
          starts("coefficient.%s.continuous:") | starts("log_sigma.%s.") |
            names_theta == sprintf("log_sigma.%s", class) |
            (random & grepl("continuous:", names_theta, fixed = TRUE))))]
  }))
  list(held = unique(held %||% character()),
       classes = data.frame(class = which(no_positive | no_zeros),
                            zeros = zeros[no_positive | no_zeros],
                            positive = positive[no_positive | no_zeros]))
}

#' Warn about the classes of a two-part fit without zeros or positive amounts
#' @param separation From `.tp_separation()`.
#' @return `NULL`, invisibly; a `latents_separation` warning when a class is
#'   concerned.
#' @noRd
.tp_warn_separation <- function(separation) {
  classes <- separation$classes
  if (nrow(classes) == 0L) return(invisible(NULL))
  described <- vapply(seq_len(nrow(classes)), function(i) {
    sprintf("class %d has no %s", classes$class[i],
            if (classes$positive[i] < .tp_empty_count()) "positive amounts" else "zeros")
  }, character(1))
  warning(warningCondition(sprintf(paste(
    "%s: the probability of any amount is 0 or 1 there, a boundary at which",
    "the binary coefficients of the class have no maximum (and a class without",
    "positive amounts has no data on its continuous part). They are reported",
    "where the search stopped, without standard errors."),
    paste(described, collapse = "; ")),
    class = "latents_separation", call = NULL))
  invisible(NULL)
}
