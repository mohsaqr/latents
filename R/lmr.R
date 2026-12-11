# The Vuong-Lo-Mendell-Rubin test of K against K + 1 classes (Vuong 1989;
# Lo, Mendell and Rubin 2001), in the form Latent GOLD implements (Vermunt
# 2024). The likelihood-ratio statistic LR = 2 (l1 - l0) is referred to a
# weighted sum of independent chi-square(1) variables whose weights are the
# eigenvalues of
#
#   W = [ -B1 A1^-1   -B10 A0^-1 ]
#       [ B10' A1^-1   B0 A0^-1  ],
#
# with A the Hessian of each model's log likelihood, B the cross-product of
# its per-unit scores and B10 the cross-product of the larger model's scores
# with the smaller one's. The p-value is computed by Imhof's (1961) method.

#' The scores and Hessian of one fitted model, for Vuong's test
#'
#' Read from [parameter_inference()] with `vcov_type = "robust"`, which keeps
#' the per-unit (per-group) scores; its observed information is computed once
#' per session for a fit and reused.
#' @param fit A fitted profile or class model.
#' @return A list of `scores` (units by free coordinates), `information`
#'   (minus the Hessian, in the same coordinates), `log_likelihood` and
#'   `n_parameters` and the counted independent `n_units`.
#' @noRd
.latents_vuong_parts <- function(fit) {
  if (.latents_has_design(fit)) {
    .latents_refuse_design("the Vuong-Lo-Mendell-Rubin test")
  }
  inference <- .latents_inference(fit, vcov_type = "robust")
  scores <- attr(inference, "group_scores_conditioned") %||%
    attr(inference, "group_scores")
  information <- attr(inference, "hessian_conditioned") %||%
    attr(inference, "hessian")
  if (is.null(scores) || is.null(information)) {
    stop(errorCondition(paste(
      "The Vuong-Lo-Mendell-Rubin test is unavailable for this model:",
      "parameter_inference() does not provide per-unit scores and observed information."),
      class = "latents_invalid_lmr", call = NULL))
  }
  list(scores = scores, information = information,
       log_likelihood = fit$log_likelihood, n_parameters = fit$n_parameters,
       n_units = sum(.multilpa_inference_groups(fit)))
}

#' The weights of the reference distribution of Vuong's statistic
#'
#' With `A = -information`, `-B A^-1 = B information^-1`, so in terms of the
#' information matrices
#' `W = [ B1 I1^-1, B10 I0^-1 ; -B10' I1^-1, -B0 I0^-1 ]`.
#' For two regular nested models whose information equals the variance of
#' the score, the nonzero eigenvalues are `p1 - p0` ones, and the reference
#' distribution is the familiar chi-square on `p1 - p0` degrees of freedom.
#' @param alternative,null From `.latents_vuong_parts()`, on the same units.
#' @return The eigenvalues of `W`, computed from an equivalent symmetric matrix.
#' @noRd
.latents_vuong_weights <- function(alternative, null) {
  stopifnot("the two models must be scored on the same units" =
              nrow(alternative$scores) == nrow(null$scores))
  # Congruent scaling of information and score columns changes only the
  # chart, so Vuong's eigenvalues are unchanged. Raw inverses can otherwise
  # reject a regular model merely because an indicator's units changed.
  condition <- function(parts) {
    diagonal <- diag(parts$information)
    if (any(!is.finite(diagonal) | diagonal <= 0)) {
      stop(errorCondition("The Vuong comparison information is not positive definite.",
                          class = "latents_singular_information", call = NULL))
    }
    scale <- 1 / sqrt(diagonal)
    parts$scores <- sweep(parts$scores, 2L, scale, "*")
    parts$information <- parts$information * tcrossprod(scale)
    parts
  }
  # Preserve the exact empirical-Gram identity before rounding the chart.
  # When supplied information is the computed S'S, an orthogonal score
  # basis realizes its whitening without ill-conditioned normal equations.
  alternative$score_gram <- identical(unname(alternative$information),
                                       unname(crossprod(alternative$scores)))
  null$score_gram <- identical(unname(null$information), unname(crossprod(null$scores)))
  alternative <- condition(alternative)
  null <- condition(null)
  unresolved <- function() {
    stop(errorCondition(paste(
      "The Vuong reference weights cannot be resolved reliably in these coordinates;",
      "the comparison probability cannot be reported."),
      class = "latents_inaccurate_probability", call = NULL))
  }
  whiten <- function(parts) {
    tryCatch({
      if (isTRUE(parts$score_gram)) {
        decomposition <- svd(parts$scores, nv = 0L)
        epsilon <- .Machine$double.eps
        rank_error <- max(dim(parts$scores)) * epsilon * max(decomposition$d)
        if (length(decomposition$d) < ncol(parts$scores) ||
            min(decomposition$d) <= rank_error) unresolved()
        span_error <- rank_error / min(decomposition$d)
        return(list(scores = decomposition$u,
                    weight_error = 2 * span_error / (1 - span_error)))
      }
      root <- chol(parts$information)
      inverse <- backsolve(root, diag(ncol(root)))
      scores <- t(backsolve(root, t(parts$scores), transpose = TRUE))
      columns <- ncol(root)
      epsilon <- .Machine$double.eps
      gamma <- columns * epsilon / (1 - columns * epsilon)
      chol_gamma <- (columns + 1) * epsilon / (1 - (columns + 1) * epsilon)
      # Cholesky has componentwise backward error gamma[p+1] |R'| |R|.
      # Include the preceding diagonal congruence's two rounded products,
      # then propagate that information error through R^-1. Near-collinear
      # charts amplify it even though the final score matrix has unit scale.
      information_error <- chol_gamma * crossprod(abs(root)) +
        (2 * epsilon / (1 - 2 * epsilon)) * abs(parts$information)
      relative_error <- norm(crossprod(abs(inverse),
        information_error %*% abs(inverse)), "2")
      if (!is.finite(relative_error) || relative_error >= 1) {
        stop("Information whitening cannot resolve the fitted coordinates.")
      }
      score_norm <- norm(scores, "2")
      # Triangular solves and the initial score scaling have componentwise
      # error bounds too. Bound the resulting perturbation of S S' by
      # 2 ||S|| ||dS|| + ||dS||^2; Weyl then bounds every reference weight.
      score_error <- gamma * norm(abs(scores) %*% abs(root) %*% abs(inverse), "2") +
        epsilon * norm(abs(parts$scores) %*% abs(inverse), "2")
      weight_error <- score_norm^2 * relative_error / (1 - relative_error) +
        2 * score_norm * score_error + score_error^2
      if (!is.finite(weight_error)) unresolved()
      list(scores = scores, weight_error = weight_error)
    }, error = function(condition) {
      if (inherits(condition, "latents_inaccurate_probability")) stop(condition)
      stop(errorCondition("The Vuong comparison information is singular or nonpositive.",
                          class = "latents_singular_information", call = NULL))
    })
  }
  alternative_whitened <- whiten(alternative)
  null_whitened <- whiten(null)
  combined <- cbind(alternative_whitened$scores, null_whitened$scores)
  signs <- c(rep(1, ncol(alternative$scores)), rep(-1, ncol(null$scores)))
  # W is similar to J S'S for the information-whitened combined scores S.
  # Its nonzero eigenvalues equal those of S J S'. With S = U D V', use
  # the smaller symmetric D V' J V D: the unsymmetric W has defective zero
  # eigenvalues in regular nested models, and a generic eigen() can turn
  # their rounding error into spurious positive/negative weights of 1e-7.
  decomposition <- svd(combined, nu = 0L)
  signed <- crossprod(decomposition$v, signs * decomposition$v) *
    tcrossprod(decomposition$d)
  if (any(!is.finite(signed))) unresolved()
  weights <- eigen(signed, symmetric = TRUE, only.values = TRUE)$values
  # Only matrix-construction roundoff identifies numerical zeros. A larger
  # whitening uncertainty does not establish zero: genuine small signed
  # weights can change probabilities materially near a zero statistic.
  rounding <- 64 * .Machine$double.eps * ncol(combined) * max(decomposition$d)^2
  uncertainty <- rounding + alternative_whitened$weight_error +
    null_whitened$weight_error
  if (!is.finite(uncertainty) || uncertainty >= max(abs(weights)) ||
      any(abs(weights) > rounding & abs(weights) <= uncertainty)) unresolved()
  weights[abs(weights) <= rounding] <- 0
  c(weights, rep(0, ncol(combined) - length(weights)))
}

#' Upper tail of a weighted sum of chi-square(1) variables
#'
#' `P(sum_j lambda_j X_j > q)` for independent `X_j ~ chi-square(1)`:
#' `1/2 + (1/pi) int_0^Inf sin(theta(u)) / (u rho(u)) du`, with
#' `theta(u) = sum_j atan(lambda_j u) / 2 - q u / 2` and
#' `rho(u) = prod_j (1 + lambda_j^2 u^2)^(1/4)`. Weights that are
#' exactly zero contribute nothing and are dropped. Small nonzero weights
#' are retained: their relative size does not bound the probability error
#' near a statistic of zero. Negative statistics are handled by the symmetry
#' `P(Q > q) = 1 - P(-Q > -q)` for the continuous nonzero-weight distribution.
#'
#' The integral has two regimes, and each is integrated where it is smooth.
#' Up to `u = 2 pi / q` the phase is dominated by the arctangents, which bend
#' at `u = 1 / |lambda_j|`; that lead is integrated by adaptive quadrature
#' between breakpoints at those scales and at every decade, so no segment
#' spans more than an order of magnitude. When `q = 0` there is no
#' oscillation at all and the lead is the whole integral, ended where
#' Imhof's truncation bound falls below `1e-12`: with weights of both
#' signs the integrand then decays monotonically, and extrapolating its
#' partial sums (the method this replaces) settled on wrong limits, 32% off
#' for weights `(1, -1e4, -1e4, -1e4)`. Beyond the lead, `sin(q u / 2)`
#' dominates, so the tail is integrated in half-periods aligned to it, whose
#' partial sums alternate, and accelerated by Wynn's epsilon algorithm, as
#' QUADPACK's QAWF does for Fourier integrals. The value is accepted when two
#' successive estimates agree to `1e-10`; otherwise, or when a segment cannot
#' be integrated, `latents_inaccurate_probability` is raised. The integral
#' is taken on weights normalised to unit size, which leaves the probability
#' unchanged. Against 312 exact F and chi-square probabilities and two-weight
#' convolutions, with weights from 1e-6 to 1e6, the absolute error is at most
#' 3.2e-13 when `q = 0` and 1e-15 otherwise.
#' @param q The statistic.
#' @param lambda The weights.
#' @return A probability.
#' @noRd
.latents_imhof_upper <- function(q, lambda) {
  stopifnot(is.numeric(q), length(q) == 1L, is.finite(q),
            is.numeric(lambda), all(is.finite(lambda)))
  lambda <- lambda[lambda != 0]
  if (length(lambda) == 0L) return(as.numeric(q < 0))
  if (q < 0) return(1 - .latents_imhof_upper(-q, -lambda))
  if (q == 0 && all(lambda > 0)) return(1)
  if (all(lambda < 0)) return(0)
  # P(sum lambda_j X_j > q) = P(sum (lambda_j / c) X_j > q / c): the integral
  # is taken on weights of unit size, so its breakpoints and tolerances do
  # not depend on the weights' units (weights of size 1e-6 failed to
  # integrate before).
  size <- max(abs(lambda))
  lambda <- lambda / size
  q <- q / size
  integrand <- function(u) {
    theta <- 0.5 * vapply(u, function(value) sum(atan(lambda * value)), numeric(1)) -
      0.5 * q * u
    log_rho <- vapply(u, function(value) {
      # log(1 + exp(2 z)) without squaring huge integration coordinates or
      # multiplying many small factors; both overflow at extreme weight ratios.
      logs <- log(abs(lambda)) + log(value)
      sum(0.5 * pmax(logs, 0) + 0.25 * log1p(exp(-2 * abs(logs))))
    }, numeric(1))
    ifelse(u == 0, 0.5 * (sum(lambda) - q),
           sin(theta) * exp(-log(u) - log_rho))
  }
  inaccurate <- function(reason) {
    stop(errorCondition(sprintf(paste(
      "The tail probability of the weighted chi-square distribution %s",
      "(statistic %g, %d weights); the p-value cannot be reported."),
      reason, q, length(lambda)), class = "latents_inaccurate_probability", call = NULL))
  }
  segment <- function(lower, upper) {
    tryCatch(stats::integrate(integrand, lower, upper, rel.tol = 1e-11,
                              abs.tol = 1e-14, subdivisions = 2000L)$value,
             error = function(condition) {
               inaccurate(sprintf("could not be integrated over [%g, %g]: %s", lower,
                                  upper, conditionMessage(condition)))
             })
  }
  clamp <- function(integral) min(1, max(0, 0.5 + integral / pi))
  if (any(lambda == 0)) inaccurate("has weights beyond representable relative precision")
  scales <- 1 / abs(lambda)
  # With q = 0 the lead is the whole integral. Past u its integrand is at
  # most u^(-1 - n/2) / prod |lambda_j|^(1/2), so the rest is at most
  # (2 / n) u^(-n/2) / prod |lambda_j|^(1/2) (Imhof 1961); the lead ends
  # where that bound is 1e-12, and nothing is left to an infinite range.
  n_weights <- length(lambda)
  truncation <- exp(2 / n_weights *
    (log(2 / n_weights) - log(1e-12) - 0.5 * sum(log(abs(lambda)))))
  lead_end <- if (q > 0) 2 * pi / q else max(truncation, 1e3 * max(scales))
  if (!is.finite(lead_end) || any(!is.finite(scales))) {
    inaccurate("has weights or a statistic beyond the integration range")
  }
  top <- lead_end
  decades <- 10^seq(floor(log10(min(scales))), ceiling(log10(top)))
  breaks <- sort(unique(c(0, scales, decades)))
  breaks <- c(breaks[breaks < lead_end], lead_end)
  lead <- sum(vapply(seq_len(length(breaks) - 1L), function(index) {
    segment(breaks[index], breaks[index + 1L])
  }, numeric(1)))
  if (q <= 0) return(clamp(lead))
  half_period <- 2 * pi / q
  piece <- function(k) segment(lead_end + k * half_period, lead_end + (k + 1) * half_period)
  pieces <- vapply(seq_len(20L) - 1L, piece, numeric(1))
  previous <- .latents_wynn(lead + cumsum(pieces))
  # Each round adds 20 half-periods until two successive estimates agree;
  # the number of rounds is bounded, and reaching the bound is reported.
  round <- 0L
  while (round < 25L) {
    round <- round + 1L
    pieces <- c(pieces, vapply(length(pieces) + seq_len(20L) - 1L, piece, numeric(1)))
    current <- .latents_wynn(lead + cumsum(pieces))
    if (abs(current - previous) < 1e-10) return(clamp(current))
    previous <- current
  }
  inaccurate("did not settle")
}

#' The limit of a sequence by Wynn's epsilon algorithm
#'
#' Builds the epsilon table column by column from the partial sums `s`
#' (`e[-1] = 0`, `e[0] = s`, `e[j + 1][k] = e[j - 1][k + 1] + 1 /
#' (e[j][k + 1] - e[j][k])`) and returns the last entry of the last even
#' column, the accelerated limit. Two equal neighbours mean the sequence has
#' already settled there.
#' @param s Partial sums.
#' @return The estimated limit.
#' @noRd
.latents_wynn <- function(s) {
  table <- list(rep(0, length(s) + 1L), s)
  limit <- s[length(s)]
  # The table is built column by column, each from the two before it.
  while (length(table[[length(table)]]) > 2L) {
    current <- table[[length(table)]]
    before <- table[[length(table) - 1L]]
    gaps <- diff(current)
    if (any(gaps == 0)) break
    following <- before[-c(1L, length(before))][seq_along(gaps)] + 1 / gaps
    table <- c(table, list(following))
    if ((length(table) - 2L) %% 2L == 0L) limit <- following[length(following)]
  }
  limit
}

#' One VLMR and adjusted LMR comparison of two fitted candidates
#'
#' The adjusted statistic divides LR by `1 + 1 / (d log n)`, with `d` the
#' difference in the number of parameters and `n` the number of independent
#' units (Lo, Mendell and Rubin 2001, eq. 15, with their three parameters per
#' added univariate normal component replaced by the models' own difference),
#' and is referred to the same distribution.
#' @param alternative,null From `.latents_vuong_parts()`.
#' @return A one-row data frame: `n_units`, `parameters_added`, `lr`,
#'   `vlmr_p`, `adjusted_lr`, `almr_p`, `reference_mean`, `reference_sd`.
#' @noRd
.latents_vuong_row <- function(alternative, null) {
  lr <- 2 * (alternative$log_likelihood - null$log_likelihood)
  if (lr < -1e-8 * (1 + abs(null$log_likelihood))) {
    stop(errorCondition(paste("The alternative has a lower likelihood than the null;",
                              "the nested comparison needs a better-fitting alternative."),
                        class = "latents_invalid_lmr", call = NULL))
  }
  lr <- max(0, lr)
  lambda <- .latents_vuong_weights(alternative, null)
  added <- alternative$n_parameters - null$n_parameters
  n_units <- alternative$n_units %||% nrow(alternative$scores)
  stopifnot("the two models must count the same independent units" =
              n_units == (null$n_units %||% nrow(null$scores)))
  adjusted <- lr / (1 + 1 / (added * log(n_units)))
  data.frame(n_units = n_units, parameters_added = added, lr = lr,
             vlmr_p = .latents_imhof_upper(lr, lambda), adjusted_lr = adjusted,
             almr_p = .latents_imhof_upper(adjusted, lambda),
             reference_mean = sum(lambda), reference_sd = sqrt(2 * sum(lambda^2)))
}

#' The VLMR and adjusted LMR tests between neighbouring candidates of a grid
#'
#' Each converged candidate is compared with the converged candidate of one
#' more profile at the same number of group classes and structure, and with
#' the one of one more group class at the same number of profiles and
#' structure. A comparison that cannot be computed (a candidate on a boundary,
#' a singular information) keeps its row, with `NA` statistics and the reason
#' in `note`; the warnings raised while scoring a candidate are recorded there
#' too.
#' @param x A `multilpa_enumeration`.
#' @return A data frame, one row per comparison: `direction`
#'   (`"profiles"` or `"group_classes"`), `null_candidate`,
#'   `alternative_candidate`, `n_profiles`, `n_group_classes`, `model` (of the
#'   alternative), then the columns of `.latents_vuong_row()` and `note`.
#' @noRd
.latents_lmr_table <- function(x) {
  table <- .latents_named_table(x)
  structures <- ifelse(is.na(table$model), "", table$model)
  usable <- table$converged %in% TRUE
  find <- function(n_profiles, n_group_classes, model) {
    which(usable & table$n_profiles == n_profiles &
            table$n_group_classes == n_group_classes & structures == model)
  }
  pairs <- do.call(rbind, lapply(which(usable), function(at) {
    profile_step <- find(table$n_profiles[at] + 1L, table$n_group_classes[at], structures[at])
    group_step <- find(table$n_profiles[at], table$n_group_classes[at] + 1L, structures[at])
    rbind(if (length(profile_step) == 1L) {
      data.frame(direction = "profiles", null = at, alternative = profile_step)
    }, if (length(group_step) == 1L) {
      data.frame(direction = "group_classes", null = at, alternative = group_step)
    })
  }))
  if (is.null(pairs) || nrow(pairs) == 0L) {
    stop(errorCondition(paste(
      "No two converged candidates of this grid differ by one profile or one",
      "group class, so there is no Lo-Mendell-Rubin test to compute."),
      class = c("latents_no_lmr", "latents_nothing_to_plot"), call = NULL))
  }
  # Each candidate is scored once, whatever the number of comparisons it is in.
  involved <- sort(unique(c(pairs$null, pairs$alternative)))
  scored <- lapply(stats::setNames(involved, involved), function(at) {
    notes <- character()
    parts <- tryCatch(
      withCallingHandlers(.latents_vuong_parts(get_candidate(x, table$candidate[at])),
        warning = function(condition) {
          notes <<- c(notes, conditionMessage(condition))
          invokeRestart("muffleWarning")
        }),
      latents_boundary_fit = function(condition) condition,
      latents_invalid_lmr = function(condition) condition,
      latents_singular_information = function(condition) condition,
      latents_unsupported_inference = function(condition) condition,
      latents_no_converge = function(condition) condition,
      latents_too_few_groups = function(condition) condition)
    list(parts = parts, notes = notes)
  })
  rows <- lapply(seq_len(nrow(pairs)), function(index) {
    null <- scored[[as.character(pairs$null[index])]]
    alternative <- scored[[as.character(pairs$alternative[index])]]
    failed <- Filter(function(entry) inherits(entry$parts, "condition"),
                     list(null = null, alternative = alternative))
    statistics <- if (length(failed) > 0L) {
      data.frame(n_units = NA_integer_, parameters_added = NA_integer_, lr = NA_real_,
                 vlmr_p = NA_real_, adjusted_lr = NA_real_, almr_p = NA_real_,
                 reference_mean = NA_real_, reference_sd = NA_real_)
    } else tryCatch(.latents_vuong_row(alternative$parts, null$parts),
      latents_invalid_lmr = identity,
      latents_singular_information = identity,
      latents_inaccurate_probability = identity)
    comparison_reason <- character()
    if (inherits(statistics, "condition")) {
      comparison_reason <- conditionMessage(statistics)
      statistics <- data.frame(n_units = NA_integer_, parameters_added = NA_integer_,
                               lr = NA_real_, vlmr_p = NA_real_, adjusted_lr = NA_real_,
                               almr_p = NA_real_, reference_mean = NA_real_,
                               reference_sd = NA_real_)
    }
    reasons <- c(vapply(names(failed), function(role) {
      sprintf("%s model: %s", role, conditionMessage(failed[[role]]$parts))
    }, character(1)), comparison_reason, unique(c(null$notes, alternative$notes)))
    alternative_at <- pairs$alternative[index]
    data.frame(direction = pairs$direction[index],
               null_candidate = table$candidate[pairs$null[index]],
               alternative_candidate = table$candidate[alternative_at],
               n_profiles = table$n_profiles[alternative_at],
               n_group_classes = table$n_group_classes[alternative_at],
               model = table$model[alternative_at], statistics,
               note = if (length(reasons) == 0L) NA_character_ else
                 paste(reasons, collapse = " | "),
               stringsAsFactors = FALSE)
  })
  result <- do.call(rbind, rows)
  rownames(result) <- NULL
  result
}
