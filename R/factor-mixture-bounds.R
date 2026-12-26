# Parameters at the edge of their range, in every factor mixture of fmm().
#
# A unique variance or a factor variance at zero, a response probability at 0
# or 1 (a threshold or logit without a finite value), a count mean at zero and
# an empty profile have no interior maximum. One rule holds for them in the
# four engines (continuous, structural, categorical, two-level):
#
# * the fit names the parameter, by indicator and profile, in its print, in
#   its tables (`boundary = TRUE`) and in one condition of class
#   `latents_boundary`;
# * the parameter is held where it is and has no standard error; the
#   information is that of the other parameters with it held, so that their
#   standard errors are conditional on it, as Mplus reports a model after
#   fixing a parameter at the edge (Muthen & Muthen, 2017, ch. 14);
# * `converged` says whether the maximum was reached, and `boundary`,
#   separately, whether a parameter is held.
#
# A parameter that has no information once another is at the edge (the loadings
# of a factor without variance in a profile of its own, the measurement
# parameters of an empty profile) is held with it.

#' The bounds of a fit, one row per held parameter
#' @param parameter What it is, in words: `"unique variance"`, ...
#' @param profile,indicator,factor Where it is; `NA` where it does not apply.
#'   Profile 0 stands for a parameter shared by the profiles.
#' @param estimate Its value.
#' @param edge Whether it is itself at the edge (`FALSE`: held because of one
#'   that is).
#' @return A data frame, zero rows without arguments.
#' @noRd
.latents_bound_rows <- function(parameter = character(), profile = integer(),
                                indicator = NA_character_, factor = NA_character_,
                                estimate = numeric(), edge = TRUE) {
  n <- max(length(profile), length(estimate), length(parameter)) *
    (length(parameter) > 0L && length(estimate) > 0L)
  fill <- function(value) rep_len(value, n)
  data.frame(parameter = fill(as.character(parameter)), profile = fill(as.integer(profile)),
             indicator = fill(as.character(indicator)), factor = fill(as.character(factor)),
             estimate = fill(as.numeric(estimate)), edge = fill(edge),
             stringsAsFactors = FALSE)
}

#' The parameters of a factor mixture at the edge of their range
#' @param fit A fit of any of the four engines.
#' @return `.latents_bound_rows()`'s data frame.
#' @noRd
.latents_fmm_bounds <- function(fit) {
  if (inherits(fit, "latents_fmm_structural")) return(.fms_bounds(fit))
  if (inherits(fit, "latents_fmm_categorical")) return(.fmc_bounds(fit))
  if (inherits(fit, "latents_fmm_two_level")) return(.ftl_bound_rows(fit))
  .latents_factor_bounds(fit)
}

#' Name held parameters in words
#' @param rows From `.latents_bound_rows()`.
#' @return One phrase per row: "the unique variance of `y1` in profile 2
#'   (0.000001)".
#' @noRd
.latents_bound_phrases <- function(rows) {
  where <- ifelse(is.na(rows$indicator), "", sprintf(" of `%s`", rows$indicator))
  factor <- ifelse(is.na(rows$factor), "",
                   sprintf(ifelse(nzchar(where), " on %s", " of %s"), rows$factor))
  profile <- ifelse(is.na(rows$profile), "", ifelse(
    rows$profile == 0L, " in every profile", sprintf(" in profile %d", rows$profile)))
  value <- vapply(rows$estimate, function(value) format(signif(value, 3)), character(1))
  sprintf("the %s%s%s%s (%s)", rows$parameter, where, factor, profile, value)
}

#' The sentence that says which parameters are held
#' @param rows From `.latents_bound_rows()`.
#' @param conditional Whether the fit has standard errors for the others.
#' @param limit The most parameters named; the rest are counted.
#' @return A single string.
#' @noRd
.latents_bound_sentence <- function(rows, conditional = TRUE, limit = 6L) {
  named <- .latents_bound_phrases(rows[rows$edge, , drop = FALSE])
  shown <- utils::head(named, limit)
  more <- length(named) - length(shown)
  list <- paste(c(shown, if (more > 0L) sprintf("%d more", more)), collapse = "; ")
  plural <- length(named) > 1L
  also <- sum(!rows$edge)
  paste0(
    if (plural) "These estimates are at the edge of their range: " else
      "This estimate is at the edge of its range: ", list, ". ",
    if (plural) "They are held there and have" else "It is held there and has",
    " no standard error",
    if (also > 0L) sprintf(", nor %s that depend%s on %s",
                           if (also == 1L) "has 1 other parameter" else
                             sprintf("have %d other parameters", also),
                           if (also == 1L) "s" else "", if (plural) "them" else "it"),
    ". ",
    if (conditional) sprintf(paste(
      "The standard errors of the other parameters are conditional on %s, as those",
      "of Mplus are."), if (plural) "them" else "it") else
      "The other parameters have no standard errors.")
}

#' Raise the one condition of a fit with parameters at the edge
#' @param rows From `.latents_bound_rows()`.
#' @param conditional As in `.latents_bound_sentence()`.
#' @param class Further classes, before `latents_boundary`.
#' @param advice `NULL`, or a sentence added at the end.
#' @return `NULL`, invisibly; warns with class `latents_boundary`, whose
#'   `parameters` field is `rows`.
#' @noRd
.latents_bound_warning <- function(rows, conditional = TRUE, class = character(),
                                   advice = NULL) {
  if (nrow(rows) == 0L) return(invisible(NULL))
  warning(warningCondition(
    paste(c(.latents_bound_sentence(rows, conditional), advice), collapse = " "),
    parameters = rows, class = c(class, "latents_boundary"), call = NULL))
}

#' The lines a printed fit gives its parameters at the edge
#' @param rows From `.latents_bound_rows()`.
#' @param conditional As in `.latents_bound_sentence()`.
#' @return `NULL`, invisibly; prints nothing without held parameters.
#' @noRd
.latents_bound_print <- function(rows, conditional = TRUE) {
  if (nrow(rows) == 0L) return(invisible(NULL))
  cat(strwrap(paste("Boundary:", .latents_bound_sentence(rows, conditional)),
              width = 78, exdent = 2), sep = "\n")
  invisible(NULL)
}

#' Say that a start which did not converge ended higher
#'
#' The reported fit is the best of the converged starts; a start still
#' climbing at `max_iter` above it is evidence of a higher maximum.
#' @param scores One log likelihood per start.
#' @param converged Which starts converged.
#' @param eligible Which starts the selection could take.
#' @param reported The reported log likelihood.
#' @param tie The largest difference treated as none.
#' @return The log likelihood of the start passed over, `NA` without one;
#'   warns with class `latents_no_converge` when there is one.
#' @noRd
.latents_passed_over <- function(scores, converged, eligible, reported, tie) {
  above <- scores[eligible & !converged & is.finite(scores)]
  above <- above[above > reported + tie]
  if (length(above) == 0L) return(NA_real_)
  warning(warningCondition(sprintf(paste(
    "A start that did not converge ended at a higher log likelihood (%.4f) than",
    "the reported one (%.4f), which `select_start = \"converged\"` prefers. Raise",
    "`max_iter`, or report it with `select_start = \"likelihood\"`."),
    max(above), reported),
    class = "latents_no_converge", call = NULL))
  max(above)
}

#' Standard errors from the diagonal of a covariance matrix
#'
#' A variance that is negative beyond rounding is no variance (a covariance
#' matrix of an information that is not positive definite), and its standard
#' error is `NA`, not zero.
#' @param variance A numeric vector of variances.
#' @param scale The size rounding is measured against, recycled: a value
#'   between `-1e-10 * scale` and zero counts as zero.
#' @return Standard errors, `NA` where the variance is negative.
#' @noRd
.latents_errors_of <- function(variance, scale = 1) {
  result <- rep(NA_real_, length(variance))
  usable <- is.finite(variance) & variance >= -1e-10 * abs(scale)
  result[usable] <- sqrt(pmax(variance[usable], 0))
  names(result) <- names(variance)
  result
}

# ---------------------------------------------------------------------------
# The continuous engine (R/factor-mixture.R, -clark.R, -pgmm.R).

#' Where a factor mixture of continuous indicators is at the edge
#'
#' Its coordinates (`.multilpa_coefficients(x, "unconstrained")`) divide into
#' the free ones, the `held` ones, constants of the conditional likelihood, and
#' the `dependent` ones, which the active bound makes functions of the free
#' ones:
#'
#' * a unique variance with its own coordinate is held;
#' * where the structure writes `log Psi_k = A_k eta`, each unique variance at
#'   the bound is one linear equation in `eta`, solved for as many
#'   coordinates;
#' * a factor covariance matrix `Phi` whose common covariance is on the bound
#'   has lost rank. With `r` the factors that keep their own variance and `o`
#'   the others, `Phi_oo = Phi_or Phi_rr^-1 Phi_ro + H` with `H` held: one
#'   factor alone is a held variance, two perfectly correlated ones leave
#'   both variances free and the covariance a function of them;
#' * loadings of a factor without variance that no profile mean depends on
#'   have no information and are held;
#' * an empty profile's own parameters are held with its probability.
#' @param x A fit with a factor-analyser structure, or a start dressed as one.
#' @param min_variance The variance bound.
#' @return `NULL` when nothing is at the edge; otherwise a list: `held` and
#'   `dependent` (positions among the unconstrained coordinates), `value` (a
#'   function of the full coordinates giving the dependent ones), `jacobian`
#'   (a function of the full coordinates giving their derivatives with respect
#'   to all coordinates) and `rows` (`.latents_bound_rows()`).
#' @noRd
.latents_factor_edge <- function(x, min_variance = x$min_variance) {
  full <- .multilpa_coefficients_raw(x, "unconstrained")
  at <- .latents_factor_edge_state(x, min_variance)
  if (!any(at$unique) && all(lengths(at$singular) == 0L) && length(at$empty) == 0L) return(NULL)
  offset <- length(x$means)
  chart <- at$chart
  block <- function(name) {
    offset + chart$offsets[[name]] + seq_len(chart$widths[[name]])
  }
  pieces <- c(list(.latents_factor_edge_unique(x, at, block("uniquenesses"), unname(full))),
              .latents_factor_edge_phi(x, at, block, unname(full)),
              list(.latents_factor_edge_empty(x, at, block, full)))
  pieces <- Filter(Negate(is.null), pieces)
  held <- sort(unique(unlist(lapply(pieces, `[[`, "held"))))
  dependent <- lapply(pieces, function(piece) setdiff(piece$dependent, held))
  linked <- which(lengths(dependent) > 0L)
  gather <- function(full, name, bind) {
    do.call(bind, lapply(linked, function(index) {
      piece <- pieces[[index]]
      keep <- match(dependent[[index]], piece$dependent)
      found <- piece[[name]](full)
      if (is.matrix(found)) found[keep, , drop = FALSE] else found[keep]
    }))
  }
  rows <- do.call(rbind, lapply(pieces, `[[`, "rows"))
  list(held = as.integer(held), dependent = as.integer(unlist(dependent)),
       value = function(full) if (length(linked) == 0L) numeric() else gather(full, "value", c),
       jacobian = function(full) {
         if (length(linked) == 0L) return(matrix(0, 0L, length(full)))
         found <- gather(full, "jacobian", rbind)
         found[, held] <- 0
         found
       },
       rows = rows[!duplicated(rows[c("parameter", "profile", "indicator", "factor")]), ,
                   drop = FALSE])
}

#' Which bounds of a factor mixture of continuous indicators are active
#' @inheritParams .latents_factor_edge
#' @return A list: `chart`, `factor` (the parsed structure), `unique` (a k by
#'   d logical matrix) with the `uniquenesses`, `singular` (per row of the
#'   factor covariance block, the factors without a variance of their own,
#'   given the others), `phis`, `empty` (the empty profiles) and `vars`.
#' @noRd
.latents_factor_edge_state <- function(x, min_variance) {
  vars <- .multilpa_continuous_names(x)
  d <- length(vars)
  k <- x$n_profiles
  factor <- .latents_factor_structure(x$covariance_structure)
  chart <- .latents_factor_chart(x$covariance_structure, k, d)
  loadings <- .latents_factor_loadings(x)
  uniquenesses <- .latents_factor_uniquenesses(
    array(unlist(.multilpa_fitted_blocks(x), use.names = FALSE), c(d, d, k)),
    array(unlist(loadings, use.names = FALSE), c(d, ncol(loadings[[1L]]), k)),
    x$factor_covariances)
  uniquenesses <- matrix(uniquenesses, k, d)
  if (identical(chart$form, "correlated")) {
    # One correlation matrix for every profile (R/factor-mixture-correlated.R).
    chart$phi_rows <- 1L
    chart$phi_of <- rep(1L, k)
  }
  phi_rows <- chart$phi_rows %||% 0L
  q <- factor$n_factors
  phis <- lapply(seq_len(phi_rows), function(row) {
    unname(matrix(x$factor_covariances[, , match(row, chart$phi_of)], q, q))
  })
  singular <- lapply(seq_len(phi_rows), function(row) {
    profiles <- which(chart$phi_of == row)
    common <- lapply(profiles, function(profile) {
      .latents_factor_common(phis[[row]], unname(matrix(loadings[[profile]], d, q)))$values
    })
    rank <- sum(Reduce(pmin, common) > min_variance * (1 + 1e-6))
    if (rank == q) return(integer())
    # The factors in the order of the variance each keeps given those before
    # it, in units of its indicators' common variance.
    spread <- sqrt(colSums(loadings[[profiles[1L]]]^2))
    order <- .latents_pivot_order(phis[[row]] * tcrossprod(spread))
    order[seq_len(q) > rank]
  })
  shares <- as.vector(x$group_probabilities %*% x$profile_probabilities)
  list(chart = chart, factor = factor, vars = vars, uniquenesses = uniquenesses,
       unique = uniquenesses <= min_variance * (1 + 1e-6), phis = phis,
       singular = singular, loadings = loadings,
       empty = which(shares * NROW(x$group_index) < 1e-6))
}

#' The order of a pivoted Cholesky factorization
#' @param matrix A positive semi-definite matrix.
#' @return A permutation: each entry the row with the largest variance left
#'   given the rows before it.
#' @noRd
.latents_pivot_order <- function(matrix) {
  n <- nrow(matrix)
  step <- function(state, position) {
    left <- diag(state$rest)
    left[state$order] <- -Inf
    pivot <- which.max(left)
    column <- state$rest[, pivot]
    if (column[pivot] > 0) state$rest <- state$rest - tcrossprod(column) / column[pivot]
    state$order <- c(state$order, pivot)
    state
  }
  Reduce(step, seq_len(n), list(rest = matrix, order = integer()))$order
}

#' The unique variances at the edge
#' @param x,at The fit and `.latents_factor_edge_state()`.
#' @param positions The coordinates of the unique variances.
#' @param full The full coordinates.
#' @return `NULL`, or a piece of `.latents_factor_edge()`.
#' @noRd
.latents_factor_edge_unique <- function(x, at, positions, full) {
  if (!any(at$unique)) return(NULL)
  design <- at$chart$uniqueness_design
  shared <- at$factor$uniqueness_shared || identical(at$factor$variance_model, "isotropic")
  cells <- which(at$unique, arr.ind = TRUE)
  cells <- cells[order(cells[, 1L], cells[, 2L]), , drop = FALSE]
  if (shared) cells <- cells[!duplicated(cells[, 2L]), , drop = FALSE]
  rows <- .latents_bound_rows("unique variance", if (shared) 0L else cells[, 1L],
                              at$vars[cells[, 2L]], estimate = at$uniquenesses[cells])
  if (is.null(design)) {
    row <- at$chart$uniqueness_of[cells[, 1L]]
    return(list(held = positions[(row - 1L) * at$chart$d + cells[, 2L]],
                dependent = integer(), rows = rows))
  }
  # C eta = c, one row per unique variance at the bound; repeated equations
  # (an isotropic profile) are dropped by the pivoted decomposition.
  equations <- do.call(rbind, lapply(seq_len(nrow(cells)), function(cell) {
    design$design[[cells[cell, 1L]]][cells[cell, 2L], ]
  }))
  across <- qr(t(equations))
  equations <- equations[across$pivot[seq_len(across$rank)], , drop = FALSE]
  chosen <- qr(equations)$pivot[seq_len(nrow(equations))]
  target <- drop(equations %*% full[positions])
  solved <- solve(equations[, chosen, drop = FALSE])
  slopes <- -solved %*% equations
  slopes[, chosen] <- 0
  constant <- drop(solved %*% target)
  # An equation in one coordinate alone holds it.
  alone <- rowSums(abs(slopes) > 1e-12) == 0L
  list(held = positions[chosen[alone]], dependent = positions[chosen[!alone]],
       value = function(full) {
         (constant + drop(slopes %*% full[positions]))[!alone]
       },
       jacobian = function(full) {
         block <- matrix(0, sum(!alone), length(full))
         block[, positions] <- slopes[!alone, , drop = FALSE]
         block
       }, rows = rows)
}

#' The edge of a correlation matrix of factors
#'
#' Correlated factors have unit variances, so a singular matrix R is a
#' relation among their correlations. With the factors in the order of the
#' variance each keeps given those before it, `O` those that keep none and
#' `I` the others, the remainder `R_OO - R_OI R_II^-1 R_IO` stays what it is
#' at the bound. That is one equation per pair of factors in `O`, each solved
#' for one correlation. Two factors that are one hold their own correlation
#' and leave the others free.
#' @param x,at As in `.latents_factor_edge_phi()`.
#' @param positions The coordinates of the correlations.
#' @return One piece, as `.latents_factor_edge()` takes.
#' @noRd
.latents_factor_edge_correlation <- function(x, at, positions) {
  chart <- at$chart
  q <- chart$q
  outside <- sort(at$singular[[1L]])
  inside <- setdiff(seq_len(q), outside)
  among <- lower.tri(diag(length(outside)), diag = TRUE)
  remainder <- function(correlations) {
    phi <- diag(q)
    phi[chart$phi_positions] <- correlations
    phi[chart$phi_positions[, 2:1, drop = FALSE]] <- correlations
    (phi[outside, outside, drop = FALSE] - phi[outside, inside, drop = FALSE] %*%
       solve(phi[inside, inside, drop = FALSE], phi[inside, outside, drop = FALSE]))[among]
  }
  slopes_at <- function(correlations) .inference_numeric_jacobian(remainder, correlations)
  phi <- at$phis[[1L]]
  start <- phi[chart$phi_positions]
  target <- remainder(start)
  across <- qr(slopes_at(start))
  chosen <- across$pivot[seq_len(across$rank)]
  solve_for <- function(correlations, remaining = 25L) {
    off <- remainder(correlations) - target
    if (max(abs(off)) < 1e-14 || remaining == 0L) return(correlations)
    step <- qr.solve(slopes_at(correlations)[, chosen, drop = FALSE], off)
    correlations[chosen] <- correlations[chosen] - step
    solve_for(correlations, remaining - 1L)
  }
  display <- .latents_display_factor(.latents_factor_names(q), x)
  list(held = integer(), dependent = positions[chosen],
       value = function(full) solve_for(full[positions])[chosen],
       jacobian = function(full) {
         slopes <- slopes_at(full[positions])
         block <- matrix(0, length(chosen), length(full))
         block[, positions] <- -qr.solve(slopes[, chosen, drop = FALSE], slopes)
         block[, positions[chosen]] <- 0
         block
       },
       rows = .latents_singular_rows(phi, integer(), outside, 0L, display,
                                     replace(rep(1, q), outside, diag(as.matrix(
                                       phi[outside, outside, drop = FALSE] -
                                         phi[outside, inside, drop = FALSE] %*%
                                         solve(phi[inside, inside, drop = FALSE],
                                               phi[inside, outside, drop = FALSE]))))))
}

#' The factor covariances that lost rank, and the loadings they leave free
#' @param x,at,full As in `.latents_factor_edge_unique()`.
#' @param block A function giving the positions of a block of coordinates.
#' @return A list of pieces of `.latents_factor_edge()`.
#' @noRd
.latents_factor_edge_phi <- function(x, at, block, full) {
  chart <- at$chart
  affected <- which(lengths(at$singular) > 0L)
  if (length(affected) == 0L) return(list())
  if (identical(chart$form, "correlated")) {
    return(list(.latents_factor_edge_correlation(x, at, block("factor_covariances"))))
  }
  q <- chart$q
  factors <- .latents_factor_names(q)
  display <- .latents_display_factor(factors, x)
  shared <- identical(chart$factor_variances, "equal")
  cell <- function(row, first, second) {
    at_pair <- which(chart$phi_positions[, 1L] == max(first, second) &
                       chart$phi_positions[, 2L] == min(first, second))
    block("factor_covariances")[(row - 1L) * chart$per_phi + at_pair]
  }
  lapply(affected, function(row) {
    outside <- sort(at$singular[[row]])
    inside <- setdiff(seq_len(q), outside)
    phi <- at$phis[[row]]
    size <- sqrt(pmax(diag(phi), 0))
    profiles <- which(chart$phi_of == row)
    label <- if (shared) 0L else profiles[1L]
    # Without variance at all, against with variance but none of its own.
    spread <- sqrt(colSums(at$loadings[[profiles[1L]]]^2))
    left <- vapply(outside, function(factor) {
      if (length(inside) == 0L) return(0)
      drop(phi[factor, inside, drop = FALSE] %*% solve(phi[inside, inside, drop = FALSE],
                                                       phi[inside, factor])) / size[factor]^2
    }, numeric(1))
    null <- outside[left < 0.5]
    twin <- setdiff(outside, null)
    pairs <- do.call(rbind, lapply(seq_along(outside), function(index) {
      cbind(outside[index], outside[seq_len(index)])
    }))
    # A factor without variance has no covariances either.
    lonely <- expand.grid(null, inside)
    dependent_pair <- !(pairs[, 1L] %in% null | pairs[, 2L] %in% null) & length(inside) > 0L
    held_pairs <- rbind(pairs[!dependent_pair, , drop = FALSE], as.matrix(lonely))
    held <- vapply(seq_len(nrow(held_pairs)), function(index) {
      cell(row, held_pairs[index, 1L], held_pairs[index, 2L])
    }, numeric(1))
    link <- pairs[dependent_pair, , drop = FALSE]
    dependent <- vapply(seq_len(nrow(link)), function(index) {
      cell(row, link[index, 1L], link[index, 2L])
    }, numeric(1))
    rebuild <- function(full) {
      found <- matrix(0, q, q)
      values <- full[block("factor_covariances")[(row - 1L) * chart$per_phi +
                                                   seq_len(chart$per_phi)]]
      diagonal <- chart$phi_positions[, 1L] == chart$phi_positions[, 2L]
      values[diagonal] <- exp(values[diagonal])
      found[chart$phi_positions] <- values
      found[chart$phi_positions[, 2:1, drop = FALSE]] <- values
      found
    }
    implied <- function(full) {
      found <- rebuild(full)
      if (nrow(link) == 0L) return(numeric())
      vapply(seq_len(nrow(link)), function(index) {
        drop(found[link[index, 1L], inside, drop = FALSE] %*%
               solve(found[inside, inside, drop = FALSE], found[inside, link[index, 2L]]))
      }, numeric(1))
    }
    # The held remainder H keeps the common covariance at its bound.
    remainder <- if (nrow(link) > 0L) phi[link] - implied(full) else numeric()
    value <- function(full) {
      total <- implied(full) + remainder
      diagonal <- link[, 1L] == link[, 2L]
      total[diagonal] <- log(total[diagonal])
      total
    }
    phi_at <- block("factor_covariances")[(row - 1L) * chart$per_phi + seq_len(chart$per_phi)]
    flat <- .latents_factor_flat_loadings(at, null, profiles, display)
    kept <- rep(1, q)
    kept[outside] <- pmax(1 - left, 0)
    rows <- rbind(.latents_singular_rows(phi, null, twin, label, display, kept),
      flat$rows)
    list(held = as.integer(c(held, block("loadings")[flat$positions])),
         dependent = as.integer(dependent), value = value,
         jacobian = function(full) {
           found <- matrix(0, length(dependent), length(full))
           if (length(dependent) == 0L) return(found)
           free_phi <- setdiff(phi_at, dependent)
           found[, free_phi] <- .inference_numeric_jacobian(function(point) {
             moved <- full
             moved[free_phi] <- point
             value(moved)
           }, full[free_phi])
           found
         }, rows = rows)
  })
}

#' Loadings without information: those of a factor without variance
#'
#' A loading enters the likelihood through the factor's variance and, where
#' the intercepts are equal, through the profile's factor mean. With neither
#' in any profile that uses the row it cannot be estimated.
#' @param at From `.latents_factor_edge_state()`.
#' @param null The factors without variance.
#' @param profiles The profiles whose factor covariance it is.
#' @param display The factors' names in the output.
#' @return A list with `positions` (within the block of loadings) and `rows`.
#' @noRd
.latents_factor_flat_loadings <- function(at, null, profiles, display) {
  chart <- at$chart
  none <- list(positions = integer(), rows = .latents_bound_rows())
  if (length(null) == 0L) return(none)
  flat_rows <- Filter(function(row) {
    users <- which(chart$loadings_of == row)
    # Profile 1's factor means are zero; those of the others are estimated.
    all(users %in% profiles) && (!chart$intercepts_shared || all(users == 1L))
  }, seq_len(chart$loading_rows))
  own <- which(chart$positions[, 2L] %in% null)
  if (length(flat_rows) == 0L || length(own) == 0L) return(none)
  positions <- as.vector(outer(own, (flat_rows - 1L) * chart$per_loadings, "+"))
  cells <- chart$positions[rep(own, times = length(flat_rows)), , drop = FALSE]
  row <- rep(flat_rows, each = length(own))
  list(positions = positions, rows = .latents_bound_rows(
    "loading", if (chart$loadings_shared) 0L else row, at$vars[cells[, 1L]],
    display[cells[, 2L]],
    vapply(seq_along(row), function(index) {
      at$loadings[[match(row[index], chart$loadings_of)]][cells[index, , drop = FALSE]]
    }, numeric(1)), edge = FALSE))
}

#' The coordinates of an empty profile
#'
#' A profile no row belongs to has no information on its own parameters: its
#' means, factor means and the loadings and variances no other profile shares.
#' @param x,at,block As in `.latents_factor_edge_phi()`.
#' @param full The full coordinates, named.
#' @return `NULL`, or a piece of `.latents_factor_edge()`.
#' @noRd
.latents_factor_edge_empty <- function(x, at, block, full) {
  if (length(at$empty) == 0L || x$n_group_classes > 1L) return(NULL)
  k <- x$n_profiles
  d <- length(at$vars)
  chart <- at$chart
  shares <- as.vector(x$group_probabilities %*% x$profile_probabilities)
  # The logits are against the last profile: when that one is empty the others
  # grow together, and holding the largest leaves their differences free.
  logits <- length(x$means) + chart$width +
    c(setdiff(at$empty, k), if (k %in% at$empty) which.max(shares[-k]))
  own <- function(name, owner, size) {
    if (chart$widths[[name]] == 0L || size == 0L) return(integer())
    alone <- vapply(at$empty, function(profile) sum(owner == owner[profile]) == 1L, logical(1))
    rows <- owner[at$empty[alone]]
    block(name)[as.vector(outer(seq_len(size), (rows - 1L) * size, "+"))]
  }
  means <- if (isTRUE(chart$intercepts_shared)) {
    own("factor_means", c(0L, seq_len(k - 1L)), chart$q)
  } else as.vector(outer(seq_len(d), (at$empty - 1L) * d, "+"))
  unique_width <- if (is.null(chart$uniqueness_design)) {
    own("uniquenesses", chart$uniqueness_of, d)
  } else {
    block("uniquenesses")[chart$uniqueness_design$owner %in% at$empty]
  }
  others <- as.integer(c(
    means, own("loadings", chart$loadings_of, chart$per_loadings),
    if (!is.null(chart$phi_rows)) own("factor_covariances", chart$phi_of, chart$per_phi),
    unique_width))
  labels <- names(full)[others]
  list(held = c(as.integer(unique(logits)), others), dependent = integer(), rows = rbind(
    .latents_bound_rows("probability", at$empty, estimate = shares[at$empty]),
    .latents_bound_rows(sub("\\[.*$", "", labels), NA,
                        gsub("^[^[]*\\[|\\]$", "", labels),
                        estimate = unname(full[others]), edge = FALSE)))
}

#' The rows of a continuous fit's parameters at the edge
#' @param x A `multilpa` fit.
#' @return `.latents_bound_rows()`'s data frame.
#' @noRd
.latents_factor_bounds <- function(x) {
  if (!.latents_is_factor_structure(x$covariance_structure)) return(.latents_bound_rows())
  .latents_factor_edge(x)$rows %||% .latents_bound_rows()
}

#' Free and dependent coordinates of a fit at the edge
#'
#' The coordinates the inference and the finish move: the free ones, with the
#' dependent ones carried along.
#' @param edge From `.latents_factor_edge()`, or `NULL`.
#' @param free Positions of the free coordinates without the edge.
#' @param template The full coordinates.
#' @return A list: `free`, `restore` (free values to full coordinates),
#'   `pull` (a full-length score, or a matrix of them by row, and the full
#'   coordinates to the score of the free ones) and `spread` (a function of
#'   the full coordinates: the derivative of all coordinates with respect to
#'   the free ones).
#' @noRd
.latents_edge_map <- function(edge, free, template) {
  free <- setdiff(free, c(edge$held, edge$dependent))
  base <- .multilpa_restore_held(template, free)
  dependent <- edge$dependent
  slopes <- function(full) edge$jacobian(full)[, free, drop = FALSE]
  linked <- length(dependent) > 0L
  list(free = free,
       restore = if (!linked) base else function(values) {
         full <- base(values)
         full[dependent] <- edge$value(full)
         full
       },
       pull = if (!linked) function(score, full) {
         if (is.matrix(score)) score[, free, drop = FALSE] else score[free]
       } else function(score, full) {
         if (is.matrix(score)) {
           score[, free, drop = FALSE] + score[, dependent, drop = FALSE] %*% slopes(full)
         } else score[free] + drop(score[dependent] %*% slopes(full))
       },
       spread = function(full) {
         total <- matrix(0, length(full), length(free))
         total[cbind(free, seq_along(free))] <- 1
         if (linked) total[dependent, ] <- slopes(full)
         total
       })
}

#' Which rows of a table are at the edge
#' @param rows From `.latents_bound_rows()`.
#' @param parameter The names a table's rows go by in `rows$parameter`.
#' @param profile The rows' profiles.
#' @param indicator,factor `NULL`, or the rows' indicators and factors.
#' @return One logical per row.
#' @noRd
.latents_at_edge <- function(rows, parameter, profile, indicator = NULL, factor = NULL) {
  n <- length(profile)
  rows <- rows[rows$parameter %in% parameter, , drop = FALSE]
  if (nrow(rows) == 0L) return(rep(FALSE, n))
  matches <- function(given, held) {
    if (is.null(given)) matrix(TRUE, n, nrow(rows)) else outer(given, held, `==`)
  }
  found <- (matches(profile, rows$profile) | matrix(rows$profile == 0L, n, nrow(rows),
                                                    byrow = TRUE)) &
    matches(indicator, rows$indicator) & matches(factor, rows$factor)
  rowSums(found, na.rm = TRUE) > 0
}

#' The names of a continuous fit's held coordinates
#' @param x A fit with a factor-analyser structure.
#' @param edge From `.latents_factor_edge()`, or `NULL`.
#' @return A character vector of names as [coef()] gives them.
#' @noRd
.latents_edge_names <- function(x, edge) {
  if (is.null(edge)) return(character())
  full <- unname(.multilpa_coefficients_raw(x, "unconstrained"))
  # A dependent coordinate that no other one moves is as good as held.
  still <- edge$dependent[rowSums(abs(edge$jacobian(full))) < 1e-8]
  names(.multilpa_coefficients(x, "unconstrained"))[sort(c(edge$held, still))]
}

#' The covariance of every coordinate of a fit at the edge
#' @param covariance The covariance of the free coordinates.
#' @param map From `.latents_edge_map()`.
#' @param full The full coordinates, named.
#' @return A covariance of all coordinates: zero for the held ones, the delta
#'   method's for the dependent ones.
#' @noRd
.latents_edge_covariance <- function(covariance, map, full) {
  spread <- map$spread(unname(full))
  found <- spread %*% unname(covariance) %*% t(spread)
  dimnames(found) <- list(names(full), names(full))
  found
}

#' Withhold the errors of natural quantities that are held
#' @param covariance The covariance of the natural quantities.
#' @param x The fit.
#' @param edge From `.latents_factor_edge()`, or `NULL`.
#' @param jacobian Their derivatives with respect to the free coordinates.
#' @param rows Their positions among the natural coordinates.
#' @return The covariance, `NA` in the rows and columns of quantities no free
#'   coordinate moves and of an empty profile's.
#' @noRd
.latents_edge_natural <- function(covariance, x, edge, jacobian, rows) {
  if (is.null(edge)) return(covariance)
  empty <- edge$rows$profile[edge$rows$parameter == "probability"]
  labels <- .multilpa_coefficient_labels(x, "natural")[rows, , drop = FALSE]
  of_empty <- Reduce(`|`, lapply(labels, `%in%`, paste0("profile_", empty)),
                     rep(FALSE, length(rows)))
  held <- rowSums(abs(jacobian)) == 0 | (length(empty) > 0L & of_empty)
  covariance[held, ] <- NA_real_
  covariance[, held] <- NA_real_
  covariance
}

# ---------------------------------------------------------------------------
# The structural engine (R/factor-mixture-structural.R).

#' Where a structural factor mixture is at the edge
#'
#' Its coordinates are the logarithms of the variances and of the pivots of
#' the factors' Cholesky factor, bounded below, so a parameter at the edge is
#' a coordinate on its bound, and it is held. With it are held the entries
#' below a pivot of zero (the variance they add is the later factor's own),
#' the loadings and regressions on a factor that does not vary, every
#' membership coefficient of a profile whose logit runs off, and the
#' parameters of an empty profile alone.
#' @param phi The search coordinates.
#' @param problem From `.fms_problem()`.
#' @param relative The share of its variance a factor keeps given the others
#'   below which its pivot is at the edge; 0 leaves the bound alone to decide.
#' @return A list: `held`, one logical per coordinate, and `rows`
#'   (`.latents_bound_rows()`).
#' @noRd
.fms_edge <- function(phi, problem, relative = 0) {
  spec <- problem$spec
  held <- logical(spec$n)
  k <- spec$k
  parts <- .fms_unpack(.fms_theta(phi, problem), spec)
  at_bound <- function(index) phi[index] <= problem$lower[index] + 1e-8
  own <- function(index, profile) {
    # The profile a coordinate is reported under: 0 when several share it.
    if (k > 1L && identical(index[profile], index[if (profile == 1L) 2L else 1L])) 0L else
      profile
  }
  rows <- list()
  note <- function(...) rows[[length(rows) + 1L]] <<- .latents_bound_rows(...)
  unique_at <- matrix(at_bound(spec$theta), k, spec$d)
  held[spec$theta[unique_at]] <- TRUE
  cells <- which(unique_at & !duplicated(as.vector(spec$theta)), arr.ind = TRUE)
  lapply(seq_len(nrow(cells)), function(row) {
    profile <- cells[row, 1L]
    column <- cells[row, 2L]
    note("unique variance", own(spec$theta[, column], profile), spec$vars[column],
         estimate = exp(phi[spec$theta[profile, column]]))
  })
  still <- matrix(FALSE, k, spec$q)
  if (identical(spec$psi, "free")) {
    lapply(seq_len(k), function(profile) {
      part <- parts$profiles[[profile]]
      index <- spec$chol[[profile]]
      shared <- own(vapply(spec$chol, function(block) block[1L], integer(1)), profile)
      first <- shared > 0L || profile == 1L
      if (length(index) > 0L) {
        pivots <- diag(index)
        size <- diag(part$psi)[spec$exogenous]
        dead <- at_bound(pivots) | exp(2 * phi[pivots]) <= relative * size
        held[pivots[dead]] <<- TRUE
        lapply(seq_along(pivots)[-1L], function(row) {
          columns <- which(dead[seq_len(row - 1L)])
          if (length(columns) == 0L) return(NULL)
          keep <- if (dead[row]) columns[which.max(abs(phi[index[row, columns]]))]
          held[index[row, setdiff(columns, keep)]] <<- TRUE
        })
        if (any(dead) && first) {
          null <- which(dead & size <= exp(2 * phi[pivots]) * (1 + 1e-3))
          rows <<- c(rows, list(.latents_singular_rows(
            part$psi[spec$exogenous, spec$exogenous, drop = FALSE], null,
            setdiff(which(dead), null), shared, spec$factor_names[spec$exogenous],
            exp(2 * phi[pivots]) / size)))
        }
      }
      residual <- spec$residual[profile, ]
      if (length(residual) > 0L) {
        gone <- at_bound(residual) | exp(phi[residual]) <= relative *
          diag(part$a %*% part$psi %*% t(part$a))[spec$endogenous]
        held[residual[gone]] <<- TRUE
        if (any(gone) && first) {
          note("residual variance", shared, factor = spec$factor_names[spec$endogenous[gone]],
               estimate = exp(phi[residual[gone]]))
        }
      }
      # A factor that is one value for every row of the profile.
      spread <- diag(part$a %*% part$psi %*% t(part$a))
      moves <- rowSums(abs(part$a %*% part$gamma)) > 0
      floor <- spec$min_variance * (1 + 1e-3)
      still[profile, ] <<- !moves & spread <= pmax(floor, 0)
    })
    held <- .fms_hold_still(held, still, spec, parts, note)
  }
  empty <- .fms_hold_membership(phi, problem, note)
  held <- held | empty
  # The degrees of freedom of fmm(distribution = ) on a bound
  # (R/factor-mixture-distribution.R).
  if (!is.null(spec$distribution)) {
    tails <- .fmd_edge(phi, problem)
    held <- held | tails$held
    rows <- c(rows, list(tails$rows))
  }
  list(held = held, rows = do.call(rbind, c(list(.latents_bound_rows()), rows)))
}

#' Hold the loadings and regressions on a factor that does not vary
#' @param held The coordinates held so far.
#' @param still Profiles by factors: whether the factor is one value there.
#' @param spec The specification.
#' @param parts From `.fms_unpack()`.
#' @param note Records a row.
#' @return `held`, extended.
#' @noRd
.fms_hold_still <- function(held, still, spec, parts, note) {
  if (!any(still)) return(held)
  # A factor's own value moves the mean unless it is zero, as in profile 1.
  zero <- vapply(parts$profiles, function(part) {
    as.vector(part$a %*% part$alpha) == 0
  }, logical(spec$q))
  flat <- still & t(matrix(zero, spec$q, spec$k))
  find <- function(blocks, name, rows) {
    index <- do.call(cbind, lapply(blocks, as.vector))
    column <- rep(seq_len(spec$q), each = length(rows))
    lapply(seq_len(nrow(index)), function(cell) {
      at <- index[cell, 1L]
      if (at == 0L) return(NULL)
      # Every profile that uses the coordinate must have the factor flat.
      lapply(unique(index[cell, ]), function(coordinate) {
        users <- which(index[cell, ] == coordinate)
        if (!all(flat[users, column[cell]])) return(NULL)
        held[coordinate] <<- TRUE
        note(name, if (length(users) > 1L) 0L else users,
             rows[(cell - 1L) %% length(rows) + 1L], spec$factor_names[column[cell]],
             if (identical(name, "loading"))
               parts$profiles[[users[1L]]]$lambda[cell] else
                 parts$profiles[[users[1L]]]$beta[cell], edge = FALSE)
      })
    })
  }
  find(spec$lambda, "loading", spec$vars)
  find(spec$beta, "regression", spec$factor_names)
  held
}

#' Hold the membership coefficients that run off, and an empty profile
#' @param phi,problem As in `.fms_edge()`.
#' @param note Records a row.
#' @param limit As in `.fms_extreme()`.
#' @return One logical per coordinate.
#' @noRd
.fms_hold_membership <- function(phi, problem, note, limit = 20) {
  spec <- problem$spec
  held <- logical(spec$n)
  if (spec$k == 1L || length(problem$logit) == 0L) return(held)
  index <- spec$logit[-spec$k, , drop = FALSE]
  far <- rowSums(matrix(abs(phi[index]) > limit, nrow(index))) > 0L
  if (!any(far)) return(held)
  posterior <- .fms_at(phi, problem, gradient = FALSE)$posterior
  share <- colMeans(posterior)
  empty <- which(share * nrow(posterior) < 1e-6)
  chosen <- if (spec$k %in% empty) which.max(share[-spec$k]) else which(far)
  held[index[c(setdiff(empty, spec$k), chosen), ]] <- TRUE
  lapply(setdiff(chosen, empty), function(profile) {
    if (!spec$k %in% empty) {
      note("membership logit", profile,
           estimate = phi[index[profile, ]][which.max(abs(phi[index[profile, ]]))])
    }
  })
  lapply(empty, function(profile) {
    note("probability", profile, estimate = share[profile])
    mine <- .fms_owned(spec, profile)
    held[mine] <<- TRUE
    note(sub("\\[.*$", "", spec$names[mine]), profile,
         gsub("^[^[]*\\[|\\]$", "", spec$names[mine]), estimate = unname(phi[mine]),
         edge = FALSE)
  })
  held
}

#' The coordinates only one profile uses
#' @param spec From `.fms_spec()`.
#' @param profile The profile.
#' @return Their positions, the membership coefficients left out.
#' @noRd
.fms_owned <- function(spec, profile) {
  used <- function(of) {
    blocks <- c(lapply(spec[c("nu", "alpha", "theta", "residual")],
                       function(block) block[of, ]),
                lapply(spec[c("lambda", "chol", "gamma", "beta", "kappa")], function(block) {
                  unlist(block[of], use.names = FALSE)
                }))
    found <- unlist(blocks, use.names = FALSE)
    unique(found[found > 0L])
  }
  setdiff(used(profile), used(setdiff(seq_len(spec$k), profile)))
}

#' The rows of a factor covariance matrix that lost rank
#' @param phi The covariance matrix.
#' @param null The factors without variance.
#' @param twin The factors whose variance the others explain.
#' @param profile The profile, 0 for a shared matrix.
#' @param display The factors' names.
#' @param left The share of its variance each factor keeps given the others.
#' @return `.latents_bound_rows()`'s data frame: a factor variance at zero, a
#'   correlation of one, or a variance the other factors explain together.
#' @noRd
.latents_singular_rows <- function(phi, null, twin, profile, display, left) {
  size <- sqrt(pmax(diag(phi), 0))
  pairs <- which(upper.tri(phi), arr.ind = TRUE)
  perfect <- pairs[(pairs[, 1L] %in% twin | pairs[, 2L] %in% twin) &
                     !(pairs[, 1L] %in% null | pairs[, 2L] %in% null) &
                     abs(phi[pairs]) >= (1 - 1e-4) * size[pairs[, 1L]] * size[pairs[, 2L]], ,
                   drop = FALSE]
  explained <- setdiff(twin, as.vector(perfect))
  rbind(
    .latents_bound_rows(rep("factor variance", length(null)), profile, factor = display[null],
                        estimate = diag(phi)[null]),
    .latents_bound_rows(rep("correlation", nrow(perfect)), profile,
                        factor = paste(display[perfect[, 1L]], "and", display[perfect[, 2L]]),
                        estimate = phi[perfect] / (size[perfect[, 1L]] * size[perfect[, 2L]])),
    .latents_bound_rows(rep("variance beyond the other factors'", length(explained)), profile,
                        factor = display[explained], estimate = left[explained]))
}

#' The information of the free coordinates, inverted
#' @param information The information of every coordinate.
#' @param held One logical per coordinate.
#' @return `.fms_information_state()`'s list for the free block, `inverse` and
#'   `scale` of full size with zeros for the held coordinates.
#' @noRd
.fms_held_state <- function(information, held) {
  if (!any(held)) return(.fms_information_state(information))
  state <- .fms_information_state(information[!held, !held, drop = FALSE])
  if (!is.null(state$scale)) state$scale <- replace(numeric(length(held)), !held, state$scale)
  if (!is.null(state$inverse)) {
    inverse <- matrix(0, length(held), length(held))
    inverse[!held, !held] <- state$inverse
    state$inverse <- inverse
  }
  state
}

#' The rows of a structural fit's parameters at the edge
#' @param fit A `latents_fmm_structural` fit, or a view of a factor mixture.
#' @return `.latents_bound_rows()`'s data frame.
#' @noRd
.fms_bounds <- function(fit) {
  if (!isTRUE(fit$boundary)) return(.latents_bound_rows())
  .fms_fit_edge(fit)$rows
}

#' Where a structural fit or view is at the edge
#' @param fit A `latents_fmm_structural` fit, or a view.
#' @return `.fms_edge()`'s list.
#' @noRd
.fms_fit_edge <- function(fit) {
  if (!isTRUE(fit$boundary)) {
    return(list(held = logical(length(fit$coefficients)), rows = .latents_bound_rows()))
  }
  .fms_edge(fit$phi, .fms_problem(fit$spec, fit$frame), fit$edge_relative %||% 0)
}

#' Which reported values of a structural fit are held
#' @param fit A `latents_fmm_structural` fit, or a view.
#' @param layout From `.fms_layout()`.
#' @return One logical per row of `layout`: a value that only held
#'   coordinates move, or a correlation or variance at the edge.
#' @noRd
.fms_held_rows <- function(fit, layout) {
  if (!isTRUE(fit$boundary)) return(rep(FALSE, nrow(layout)))
  edge <- .fms_fit_edge(fit)
  jacobian <- .inference_numeric_jacobian(function(theta) .fms_values(theta, fit$spec),
                                          fit$coefficients)
  moved <- function(of) rowSums(abs(jacobian[, of, drop = FALSE])) > 0
  # A squared Cholesky entry held at zero leaves nothing but rounding.
  only_held <- layout$free & moved(edge$held) & !moved(!edge$held)
  factors <- layout$table == "factor_covariances"
  variance <- factors & layout$first == layout$second
  only_held |
    (variance & .latents_at_edge(edge$rows, c("factor variance", "residual variance",
                                              "variance beyond the other factors'"),
                                 layout$profile, factor = layout$first)) |
    (factors & .latents_at_edge(edge$rows, "correlation", layout$profile,
                                factor = paste(layout$first, "and", layout$second)))
}

# ---------------------------------------------------------------------------
# The engine of categorical indicators (R/factor-mixture-categorical.R).

#' The probability or count mean that counts as zero
#' @noRd
.fmc_edge_probability <- 1e-6

#' The cuts of an indicator without a finite threshold in a profile
#'
#' A category of probability zero at the end of the scale sends the threshold
#' beside it to infinity, and those beyond it are not determined. One inside
#' the scale makes two cumulative thresholds meet; in the adjacent-category
#' model it sends the two beside it to opposite infinities, their sum
#' staying finite: one of the two is held and carries nothing, the other the
#' sum.
#' @param probability The probability of each category.
#' @param cumulative Whether the thresholds are cumulative.
#' @return A list of cuts: `held`; `named`, those at an infinity, without a
#'   standard error; and `tied`, those that meet the one before them, whose
#'   standard error is that one's.
#' @noRd
.fmc_dead_cuts <- function(probability, cumulative) {
  n <- length(probability)
  runs <- rle(probability <= .fmc_edge_probability)
  last <- cumsum(runs$lengths)
  first <- last - runs$lengths + 1L
  dead <- which(runs$values)
  pieces <- lapply(dead, function(run) {
    from <- first[run]
    to <- last[run]
    if (from == 1L) return(list(held = from:to, named = from:to))
    if (to == n) return(list(held = (from:to) - 1L, named = (from:to) - 1L))
    if (cumulative) list(held = from:to, tied = from:to) else
      list(held = (from:to) - 1L, named = (from - 1L):to)
  })
  list(held = unlist(lapply(pieces, `[[`, "held")) %||% integer(),
       named = unlist(lapply(pieces, `[[`, "named")) %||% integer(),
       tied = unlist(lapply(pieces, `[[`, "tied")) %||% integer())
}

#' The edge of the covariance matrices of several factors
#'
#' On the working scale (R/factor-mixture-categorical-multi.R) a free matrix
#' is the factors' standard deviations and the partial correlations of its
#' correlation matrix. A factor without variance has its standard deviation
#' at the lower bound: that coordinate is held, and the factor's partial
#' correlations with it, which move nothing. A factor the others explain has
#' a partial correlation of one, in a free matrix as in a correlation matrix:
#' the share of its variance the factors before it leave (a squared diagonal
#' cell of the correlation matrix's Cholesky factor) is `min_variance` or
#' less. That partial correlation is held, and those after it in the row. The
#' factor is then a function of those before it, and the coordinates that
#' would rotate the effect it lost are held as well: they do not move the
#' likelihood on their own. Both tests are on a factor's own variance or on a
#' share of it, so a pair of factors is at the edge in either order.
#' @param theta,spec,min_variance As in `.fmc_edge()`, on the working scale.
#' @return A list with `held` (working positions), `named` (the reported
#'   parameters without a standard error), `null` (profiles by factors: a
#'   factor without variance) and `rows` (a list of `.latents_bound_rows()`).
#' @noRd
.fmq_edge <- function(theta, spec, min_variance) {
  q <- spec$n_factors
  cells <- .fmq_lower_cells(q)
  null_of <- matrix(FALSE, spec$n_profiles, q)
  theta <- unname(theta)
  found <- if (!isTRUE(spec$working)) list() else lapply(.fmq_holders(spec), function(holder) {
    free <- identical(holder$kind, "free")
    values <- theta[holder$positions]
    below <- (if (free) q else 0L) + seq_len(nrow(cells))
    factor <- .fmq_chart(values, holder$kind, q)
    covariance <- tcrossprod(factor)
    # The share of its variance each factor keeps beyond those before it.
    share <- diag(.fmq_chart(values[below], "correlation", q))^2
    null <- if (free) which(diag(covariance) <= 1.01 * min_variance) else integer()
    twin <- setdiff(which(share <= 1.01 * min_variance), null)
    lost <- c(null, twin)
    if (length(lost) == 0L) return(NULL)
    held <- unlist(lapply(lost, function(a) {
      own <- which(cells[, 1L] == a)
      rotating <- below[cells[, 2L] == a]
      if (a %in% null) return(c(a, below[own], rotating))
      # The partial correlation of one, and those that come after it.
      largest <- which.max(abs(values[below[own]]))
      c(below[own[seq_along(own) >= largest]], rotating)
    }))
    profile <- if (length(holder$profiles) > 1L) 0L else holder$profiles
    rows <- .latents_singular_rows(covariance, null, twin, profile, spec$factor_names, share)
    pair <- paste(spec$factor_names[cells[, 2L]], "and", spec$factor_names[cells[, 1L]])
    one <- rows$factor[rows$parameter == "correlation"]
    beyond <- match(rows$factor[rows$parameter == "variance beyond the other factors'"],
                    spec$factor_names)
    named <- c(below[pair %in% one | cells[, 1L] %in% null | cells[, 2L] %in% null],
               if (free) c(null, beyond))
    null_of[holder$profiles, null] <<- TRUE
    list(held = holder$positions[unique(held)], named = holder$positions[named], rows = rows)
  })
  list(held = as.integer(unlist(lapply(found, `[[`, "held"))),
       named = as.integer(unlist(lapply(found, `[[`, "named"))),
       null = null_of, rows = Filter(Negate(is.null), lapply(found, `[[`, "rows")))
}

#' The covariances of factors that no item sees in a profile
#' @param spec The specification.
#' @param away A logical profiles-by-factors matrix.
#' @return The positions of their rows and columns in the matrices of those
#'   profiles alone.
#' @noRd
.fmq_idle_factors <- function(spec, away) {
  q <- spec$n_factors
  cells <- .fmq_lower_cells(q)
  as.integer(unlist(lapply(.fmq_holders(spec), function(holder) {
    gone <- which(colSums(!away[holder$profiles, , drop = FALSE]) == 0L)
    if (length(gone) == 0L) return(integer())
    off <- cells[, 1L] %in% gone | cells[, 2L] %in% gone
    holder$positions[c(if (identical(holder$kind, "free")) seq_len(q) %in% gone, off)]
  })))
}

#' Where the partial correlations near one would be at one
#' @param theta,spec,min_variance As in `.fmq_edge()`.
#' @return One value per parameter: for a partial correlation beyond 0.9, of
#'   a correlation matrix or of a free covariance matrix, the working value
#'   that leaves the factor the share `min_variance` of its variance, `NA`
#'   for the other parameters.
#' @noRd
.fmq_correlation_bound <- function(theta, spec, min_variance) {
  bound <- rep(NA_real_, length(theta))
  q <- spec$n_factors
  positions <- as.integer(unlist(lapply(.fmq_holders(spec), function(holder) {
    # A free matrix has the logs of its standard deviations first.
    if (identical(holder$kind, "free")) holder$positions[-seq_len(q)] else holder$positions
  })))
  near <- positions[abs(tanh(theta[positions])) > 0.9]
  bound[near] <- sign(theta[near]) * atanh(sqrt(1 - min_variance))
  bound
}

#' Where a factor mixture of categorical indicators is at the edge
#' @param theta The packed vector on the scale of `spec`.
#' @param spec Result of `.fmc_spec()`.
#' @param min_variance The factor variance's lower bound.
#' @return A list of one logical per coordinate each, `held` (constants of
#'   the conditional likelihood), `named` (parameters without a standard
#'   error) and `tied` (cumulative thresholds that meet the one before them
#'   and have its standard error), and `rows` (`.latents_bound_rows()`).
#' @noRd
.fmc_edge <- function(theta, spec, min_variance) {
  held <- named <- tied <- logical(spec$n)
  rows <- list()
  note <- function(...) rows[[length(rows) + 1L]] <<- .latents_bound_rows(...)
  hold <- function(at, also = at) {
    held[at] <<- TRUE
    named[c(at, also)] <<- TRUE
  }
  k <- spec$n_profiles
  natural <- spec
  natural$working <- FALSE
  value <- unname(.fmc_natural(theta, spec))
  parameters <- .fmc_unpack(value, natural)
  pi <- exp(parameters$log_pi)
  empty <- which(pi <= .fmc_edge_probability)
  users <- function(index, coordinate) {
    found <- which(index == coordinate)
    # A loading of several factors is a cell of profile, item and factor.
    if (length(dim(index)) == 3L) unique(slice.index(index, 1L)[found]) else found
  }
  multi <- isTRUE(spec$multi)
  factor_names <- if (multi) spec$factor_names else "factor_1"
  # A coordinate is held when every profile that uses it asks for it.
  everywhere <- function(index, wanted) {
    found <- unique(index[wanted])
    found <- found[!is.na(found)]
    found[vapply(found, function(coordinate) {
      all(wanted[which(index == coordinate)])
    }, logical(1))]
  }
  profile_of <- function(index, coordinate) {
    of <- users(index, coordinate)
    if (length(of) > 1L) 0L else of
  }
  if (length(empty) > 0L) {
    note("probability", empty, estimate = pi[empty])
    # The logits are against profile 1: when that one is empty, holding the
    # largest leaves the differences of the others free.
    hold(c(spec$logit_index[setdiff(empty, 1L)],
           if (1L %in% empty) spec$logit_index[-1L][which.max(pi[-1L])]))
  }
  # Without variance, or with an empty profile, a profile has no factor.
  still <- if (multi) rep(FALSE, k) else
    !is.na(spec$variance_index) & parameters$variances <= 1.01 * min_variance
  # A singular covariance matrix of several factors, on the working scale.
  singular <- if (multi) .fmq_edge(theta, spec, min_variance)
  if (multi) {
    hold(singular$held, integer())
    named[singular$held] <- FALSE
    named[singular$named] <- TRUE
    rows <- c(rows, singular$rows)
  }
  lapply(everywhere(spec$variance_index, still), function(coordinate) {
    hold(coordinate)
    note("factor variance", profile_of(spec$variance_index, coordinate), factor = "factor_1",
         estimate = exp(value[coordinate]))
  })
  if (!is.null(spec$block_variance_index) &&
      parameters$block_variances <= 1.01 * min_variance) {
    hold(spec$block_variance_index)
    note("variance", 0L, factor = "block", estimate = parameters$block_variances)
  }
  derived <- .fmc_derived(list(spec = natural))
  quantity <- derived$transform(value)
  # The response curve of an item in a profile is flat when one category (or
  # a mean of zero) is all there is.
  flat <- matrix(FALSE, k, spec$n_items)
  lapply(seq_len(spec$n_items), function(item) {
    of_item <- derived$layout$item == item
    index <- spec$threshold_index[[item]]
    if (spec$family[item] == "count") {
      none <- quantity[of_item][order(derived$layout$profile[of_item])] <= .fmc_edge_probability
      flat[, item] <<- none
      lapply(everywhere(index, matrix(none, k, 1L)), function(coordinate) {
        hold(coordinate)
        note("count mean", profile_of(index, coordinate), spec$items[item],
             estimate = max(quantity[of_item]
                            [derived$layout$profile[of_item] %in% users(index, coordinate)]))
      })
      return(NULL)
    }
    cumulative <- identical(spec$ordinal_model, "cumulative") || spec$n_thresholds[item] == 1L
    cuts <- lapply(seq_len(k), function(profile) {
      .fmc_dead_cuts(quantity[of_item & derived$layout$profile == profile], cumulative)
    })
    marked <- function(name) {
      t(matrix(vapply(cuts, function(found) {
        seq_len(spec$n_thresholds[item]) %in% found[[name]]
      }, logical(spec$n_thresholds[item])), spec$n_thresholds[item], k))
    }
    wanted <- marked("held")
    # A gap at its own bound is a category of probability zero as well.
    gaps <- if (isTRUE(spec$working)) matrix(index %in% .fmc_gap_positions(spec), k) else
      matrix(FALSE, k, spec$n_thresholds[item])
    closed <- gaps & matrix(theta[index] <= .ordinal_min_log_gap + 0.01, k)
    chosen <- everywhere(index, wanted | closed)
    # A threshold a held gap above the one before it moves with that one.
    together <- everywhere(index, marked("tied") | (closed & !marked("named")))
    tied[together] <<- TRUE
    seen <- union(everywhere(index, marked("named")), together)
    if (length(chosen) > 0L) {
      hold(setdiff(chosen, together), setdiff(seen, together))
      held[together] <<- TRUE
    }
    flat[, item] <<- rowSums(marked("held")) == spec$n_thresholds[item]
    lapply(intersect(sort(seen), which(named | tied)), function(coordinate) {
      cut <- col(index)[match(coordinate, index)]
      profile <- row(index)[match(coordinate, index)]
      note(if (spec$n_thresholds[item] == 1L) "threshold" else sprintf("threshold (cut %d)", cut),
           if (sum(index == coordinate) > 1L) 0L else profile, spec$items[item],
           estimate = value[coordinate])
    })
  })
  shared <- vapply(spec$threshold_index, function(index) {
    k > 1L && identical(index[1L, 1L], index[2L, 1L])
  }, logical(1))
  if (multi) {
    # With shared thresholds it is the means of a factor that run off, where
    # every item it moves is flat in a profile.
    moves <- array(rep(is.na(spec$loading_fixed) | spec$loading_fixed != 0, each = k),
                   dim(spec$loading_index))
    away <- apply(!moves | array(flat, dim(moves)), c(1L, 3L), all) & !is.na(spec$mean_index)
    away <- matrix(away, k, spec$n_factors)
    if (all(shared) && any(away) && !any(held[unlist(spec$threshold_index)])) {
      hold(spec$mean_index[away])
      note("factor mean", row(away)[away], factor = factor_names[col(away)[away]],
           estimate = parameters$means[away])
      alone <- .fmq_idle_factors(spec, away)
      hold(alone)
    }
  }
  # With shared thresholds it is the factor's mean that runs off.
  all_flat <- if (multi) FALSE else rowSums(!flat) == 0L & !is.na(spec$mean_index) &
    !named[ifelse(is.na(spec$mean_index), 1L, spec$mean_index)]
  if (all(shared) && any(all_flat) && !any(held[unlist(spec$threshold_index)])) {
    hold(spec$mean_index[all_flat])
    note("factor mean", which(all_flat), factor = "factor_1",
         estimate = parameters$means[all_flat])
    alone <- everywhere(spec$variance_index, all_flat & !still)
    if (length(alone) > 0L) hold(alone)
  }
  # A loading acts through the factor's spread, its mean, and the curve.
  if (!is.null(spec$loading_index)) {
    without <- if (multi) {
      none <- singular$null & is.na(spec$mean_index)
      array(none[cbind(rep(seq_len(k), times = spec$n_items * spec$n_factors),
                       rep(seq_len(spec$n_factors), each = k * spec$n_items))],
            dim(spec$loading_index))
    } else {
      matrix(still & is.na(spec$mean_index) & is.null(spec$blocks), k, spec$n_items)
    }
    idle <- setdiff(everywhere(spec$loading_index, without | as.vector(flat)), which(held))
    if (length(idle) > 0L) {
      hold(idle)
      at <- match(idle, spec$loading_index)
      note("loading", vapply(idle, function(coordinate) {
        found <- users(spec$loading_index, coordinate)
        if (length(found) > 1L) 0L else found
      }, integer(1)), spec$items[slice.index(spec$loading_index, 2L)[at]],
      if (multi) factor_names[slice.index(spec$loading_index, 3L)[at]] else "factor_1",
      value[idle],
      edge = FALSE)
    }
  }
  if (length(empty) > 0L) {
    layout <- .fmc_parameter_layout(natural)
    own <- setdiff(which(layout$profile %in% empty & layout$block != "logit"), which(held))
    if (length(own) > 0L) {
      hold(own)
      note(sub("^log_", "", sub("[.].*$", "", spec$names[own])), layout$profile[own],
           layout$indicator[own], estimate = value[own], edge = FALSE)
    }
  }
  list(held = held, named = named, tied = tied & !named,
       rows = do.call(rbind, c(list(.latents_bound_rows()), rows)))
}

#' Whether a category is running to probability zero
#'
#' At a maximum inside the range the members of a profile expected to give a
#' category (or the count expected of them) are those observed to. Where the
#' observed ones are fewer and the probability is already small, the
#' likelihood rises all the way to zero, and Newton's steps have stopped on
#' the size of the score only: the score is then a share of the expected
#' count, where at a maximum it is rounding.
#' @param theta,spec As in `.fmc_edge()`.
#' @param score The total score at `theta`.
#' @param design The response patterns.
#' @param posterior Patterns by profiles.
#' @return A single logical.
#' @noRd
.fmc_running_off <- function(theta, spec, design, posterior, score) {
  natural <- spec
  natural$working <- FALSE
  derived <- .fmc_derived(list(spec = natural))
  quantity <- derived$transform(unname(.fmc_natural(theta, spec)))
  small <- which(quantity > .fmc_edge_probability & quantity <= 1e-3)
  weighted <- posterior * design$weights
  any(vapply(small, function(row) {
    cell <- derived$layout[row, ]
    values <- design$values[, cell$item]
    seen <- !is.na(values)
    found <- if (identical(cell$kind, "count_mean")) values else values == cell$category
    expected <- quantity[row] * sum(weighted[seen, cell$profile])
    beside <- spec$threshold_index[[cell$item]][cell$profile, ]
    sum(weighted[seen, cell$profile] * found[seen]) < 0.9 * expected &&
      max(abs(score[beside])) > 0.05 * expected
  }, logical(1)))
}

#' The rows of a categorical fit's parameters at the edge
#' @param fit A `latents_fmm_categorical` fit.
#' @return `.latents_bound_rows()`'s data frame.
#' @noRd
.fmc_bounds <- function(fit) fit$edge$rows %||% .latents_bound_rows()

# ---------------------------------------------------------------------------
# The two-level engine (R/factor-mixture-twolevel.R).

#' Where a two-level factor mixture is at the edge
#' @param spec,theta The model and its estimates, standardized.
#' @param bounds Result of `.ftl_bounds()`.
#' @return A list of logical vectors over the coordinates: `edge`, those
#'   at the edge of their range, `idle`, those without information because of
#'   one that is, and `tied`, the cumulative thresholds of `edge` that meet the
#'   one before them, which is free or tied itself: they have its standard
#'   error.
#' @noRd
.ftl_edge <- function(spec, theta, bounds) {
  at <- spec$index
  theta <- unname(theta)
  edge <- unname(theta <= bounds$lower + 1e-3 | theta >= bounds$upper - 1e-3)
  # A standard deviation at zero: the likelihood is flat in its sign there.
  # Of the logits' slopes on one effect that holds for all of them together: one
  # near zero beside others is an ordinary value.
  flat <- function(index) {
    index <- c(stats::na.omit(index))
    index[all(abs(theta[index]) < 1e-3)]
  }
  edge[c(flat(at$sd), flat(at$slope))] <- TRUE
  on <- function(index) !is.na(index) & edge[replace(index, is.na(index), 1L)]
  idle <- logical(spec$n)
  # Profiles are numbered by size, so an empty one is never the reference.
  # Its logit is at the bound, and no covariate (standardized) lifts it from there.
  out <- function(intercept, slopes) {
    lift <- if (length(slopes) == 0L) 0 else {
      rowSums(abs(matrix(theta[slopes], nrow(slopes))), na.rm = TRUE)
    }
    on(intercept) & theta[replace(intercept, is.na(intercept), 1L)] + 3 * lift < -10
  }
  empty <- out(at$logit, at$member)
  vacant <- out(at$omega, at$group)
  own <- c(at$slope[empty], at$alpha[empty],
           # A parameter shared by the profiles is not an empty one's own.
           if (identical(spec$intercepts, "varying")) {
             c(at$nu[empty, , ], at$nu[, vacant, ], at$cut[empty, , ], at$cut[, vacant, ])
           },
           at$member[empty, ], at$group[vacant, ],
           if (length(unique(at$psi)) > 1L) at$psi[empty],
           if (identical(spec$unique_variances, "varying")) at$theta[empty, ],
           # The loadings of a factor without variance, means and predictors.
           if (all(on(at$psi)) && length(at$beta) == 0L) at$within,
           if (all(on(at$sd)) && all(is.na(at$alpha)) && length(at$kappa) == 0L) at$between)
  idle[own[!is.na(own)]] <- TRUE
  edge <- edge & !idle
  tied <- logical(spec$n)
  if (spec$cumulative) {
    # In the order of the cuts: a tied one carries the next.
    invisible(lapply(seq_along(spec$cut_item), function(cut) {
      item <- spec$cut_item[[cut]]
      after <- cut > 1L && spec$cut_item[[cut - 1L]] == item
      here <- as.vector(at$cut[, , cut])
      before <- as.vector(if (after) at$cut[, , cut - 1L] else at$nu[, , item])
      meets <- edge[here] & theta[here] <= bounds$lower[here] + 1e-3 &
        ((!edge[before] & !idle[before]) | tied[before])
      tied[here[meets]] <<- TRUE
    }))
  }
  list(edge = edge, idle = idle, tied = tied)
}

#' Take estimates to a bound where the likelihood does not fall on the way
#'
#' A search stops on a threshold or logit without a finite maximum where the
#' likelihood has become flat, short of the bound. There the likelihood does
#' not fall on the way to the bound; at a maximum inside, it does. A move
#' that costs any likelihood is refused: the estimate then has a maximum.
#' @param theta The estimates.
#' @param moves A list of functions of the estimates, each returning them with
#'   one or several coordinates moved to their bounds (a pair of thresholds of
#'   an ordinal item moves together).
#' @param value A function of the estimates: their log likelihood.
#' @return `theta` after the moves that cost nothing, each judged with the
#'   earlier ones in place.
#' @noRd
.latents_follow_bound <- function(theta, moves, value) {
  if (length(moves) == 0L) return(theta)
  Reduce(function(current, move) {
    moved <- move(current$theta)
    there <- value(moved)
    if (is.finite(there) && there >= current$value - 1e-10 * max(1, abs(current$value))) {
      list(theta = moved, value = there)
    } else current
  }, moves, list(theta = theta, value = value(theta)))$theta
}

#' The far thresholds, logits and slopes of a two-level fit, taken to their bounds
#'
#' Besides one estimate at a time, two moves of an ordinal indicator's
#' thresholds. In an adjacent-category model whose middle category nobody
#' uses, two thresholds part and only their sum counts, so they move together.
#' In a cumulative model a further threshold is the first one plus a gap: when
#' the first one goes down, the gap takes up the difference.
#' @param spec,theta,bounds As in `.ftl_edge()`.
#' @param value A function of a packed vector: its log likelihood.
#' @return `theta`, with such coordinates at their bound.
#' @noRd
.ftl_follow <- function(spec, theta, bounds, value) {
  lower <- bounds$lower
  upper <- bounds$upper
  cuts <- unique(as.vector(spec$index$cut))
  # Each threshold of an indicator and its next one, by cell.
  steps <- unique(do.call(rbind, lapply(seq_along(spec$cut_item), function(cut) {
    item <- spec$cut_item[[cut]]
    after <- cut > 1L && spec$cut_item[[cut - 1L]] == item
    cbind(as.vector(if (after) spec$index$cut[, , cut - 1L] else spec$index$nu[, , item]),
          as.vector(spec$index$cut[, , cut]), !after)
  })))
  parted <- if (is.null(steps) || spec$cumulative) integer() else {
    which(theta[steps[, 1L]] - theta[steps[, 2L]] > 8)
  }
  part <- lapply(parted, function(row) {
    first <- steps[[row, 1L]]
    second <- steps[[row, 2L]]
    function(current) {
      room <- min(upper[[first]] - current[[first]], current[[second]] - lower[[second]])
      replace(current, c(first, second), current[c(first, second)] + c(room, -room))
    }
  })
  # A gap lies between bounds that are not symmetric, and a further threshold
  # counts for nothing once the one before it is far out: every one is tried.
  middle <- (lower + upper) / 2
  far <- which(is.finite(upper) & abs(theta) > 7 & abs(theta) < upper)
  single <- lapply(union(far, cuts), function(one) {
    function(current) {
      down <- current[[one]] < middle[[one]]
      to <- if (down) lower[[one]] else upper[[one]]
      gap <- if (spec$cumulative && down) steps[steps[, 1L] == one & steps[, 3L] == 1, 2L]
      if (length(gap) == 1L) {
        current[[gap]] <- min(upper[[gap]], log(exp(current[[gap]]) + current[[one]] - to))
      }
      replace(current, one, to)
    }
  })
  .latents_follow_bound(theta, c(part, single), value)
}

#' The rows of a two-level fit's parameters at the edge
#' @param fit A `latents_fmm_two_level` fit.
#' @return `.latents_bound_rows()`'s data frame.
#' @noRd
.ftl_bound_rows <- function(fit) {
  if (is.null(fit$edge) || !any(fit$edge$edge | fit$edge$idle)) return(.latents_bound_rows())
  spec <- fit$spec
  at <- spec$index
  value <- unname(fit$coefficients)
  one <- function(index, parameter, profile = NA_integer_, indicator = NA_character_,
                  factor = NA_character_, scale = identity) {
    # A shared parameter has one position, in several cells.
    seen <- which(!is.na(index) & !duplicated(as.vector(index)))
    seen <- seen[fit$edge$edge[index[seen]] | fit$edge$idle[index[seen]]]
    if (length(seen) == 0L) return(NULL)
    pick <- function(field) if (length(field) == 1L) field else field[seen]
    .latents_bound_rows(rep_len(pick(parameter), length(seen)), pick(profile),
                        pick(indicator), pick(factor), scale(value[index[seen]]),
                        fit$edge$edge[index[seen]])
  }
  k <- spec$n_profiles
  classes <- spec$n_group_classes
  cells <- expand.grid(profile = seq_len(k), group = seq_len(classes), item = seq_len(spec$d))
  kind <- ifelse(spec$kind %in% c("binary", "ordinal"), "threshold", "intercept")
  # The threshold's number of an ordinal indicator, and the class of clusters.
  in_class <- function(names, group, cut = NA_integer_) {
    place <- paste0(ifelse(is.na(cut), "", sprintf("cut %d", cut)),
                    ifelse(is.na(cut) | classes == 1L, "", ", "),
                    if (classes > 1L) sprintf("group class %d", group) else "")
    ifelse(nzchar(place), sprintf("%s (%s)", names, place), names)
  }
  number <- sequence(tabulate(spec$cut_item, spec$d)) + 1L
  cuts <- expand.grid(profile = seq_len(k), group = seq_len(classes),
                      cut = seq_along(spec$cut_item))
  effect <- function(names, on) sprintf("effect of %s on %s", rep(names, each = length(on)), on)
  shared <- identical(spec$intercepts, "equal")
  rows <- do.call(rbind, list(
    one(at$logit, "logit", seq_len(k)),
    one(at$slope, "random effect on the logit", seq_len(k), scale = \(x) x^2),
    one(at$omega, sprintf("logit of group class %d", seq_len(classes))),
    if (length(at$member) > 0L) {
      one(at$member, effect(spec$covariates$member, rep("the logit", k)),
          rep(seq_len(k), ncol(at$member)))
    },
    if (length(at$group) > 0L) {
      one(at$group, effect(spec$covariates$group,
                           sprintf("the logit of group class %d", seq_len(classes))))
    },
    one(at$nu, in_class(kind[cells$item], cells$group,
                        ifelse(spec$kind[cells$item] == "ordinal", 1L, NA_integer_)),
        if (shared) NA_integer_ else cells$profile, spec$vars[cells$item]),
    if (length(at$cut) > 0L) {
      one(at$cut, in_class(rep("threshold", nrow(cuts)), cuts$group, number[cuts$cut]),
          if (shared) NA_integer_ else cuts$profile, spec$vars[spec$cut_item[cuts$cut]])
    },
    one(at$alpha, "factor mean", seq_len(k), factor = "between"),
    one(at$within, "loading", indicator = spec$vars, factor = "within"),
    one(at$between, "loading", indicator = spec$vars, factor = "between"),
    one(at$psi, "factor variance",
        if (length(unique(at$psi)) > 1L) seq_len(k) else NA_integer_,
        factor = "within", scale = exp),
    # Several factors: the diagonal of L, of the factor covariance L L'.
    if (!is.null(at$chol)) {
      pairs <- .ftl_wide_pairs(ncol(at$within))
      own <- pairs[, 1L] == pairs[, 2L]
      one(at$chol[, own, drop = FALSE], "factor variance",
          if (length(unique(at$chol[, 1L])) > 1L) rep(seq_len(k), sum(own)) else NA_integer_,
          factor = rep(sprintf("within, factor_%d", pairs[own, 1L]), each = k),
          scale = \(x) exp(2 * x))
    },
    one(at$theta, "unique variance",
        if (identical(spec$unique_variances, "varying")) rep(seq_len(k), spec$d) else NA_integer_,
        rep(spec$vars, each = k), scale = exp),
    one(at$sd, "factor variance", factor = "between", scale = \(x) x^2)))
  rownames(rows) <- NULL
  rows
}

#' Which quantities of a two-level fit's tables are at the edge
#' @param fit A `latents_fmm_two_level` fit.
#' @param table Result of `.ftl_natural()`.
#' @param jacobian Its derivatives by the packed estimates.
#' @return One logical per row.
#' @noRd
.ftl_edge_rows <- function(fit, table, jacobian) {
  if (is.null(fit$edge) || !any(fit$held)) return(rep(FALSE, nrow(table)))
  rows <- .ftl_bound_rows(fit)
  still <- rowSums(abs(jacobian[, !fit$held, drop = FALSE])) < 1e-8
  certain <- table$kind == "probability" &
    (table$estimate <= 1e-6 | table$estimate >= 1 - 1e-6) |
    table$block == "count_mean" & table$estimate <= 1e-6
  empty <- rows$profile[rows$parameter == "logit" & rows$estimate < 0]
  table$free & (still | certain | table$profile %in% stats::na.omit(empty))
}

# ---------------------------------------------------------------------------
# The verbs that compare fits.

#' Whether a fit is a factor mixture of any engine
#' @param fit A fit.
#' @return A single logical.
#' @noRd
.latents_is_factor_mixture <- function(fit) {
  inherits(fit, c("latents_fmm_structural", "latents_fmm_categorical",
                  "latents_fmm_two_level")) ||
    (inherits(fit, "multilpa") && .latents_is_factor_structure(fit$covariance_structure))
}

#' Say in a comparison which factor mixtures have a parameter at the edge
#' @param table The comparison, one row per fit.
#' @param fits The fits.
#' @return `table`, with a last column `boundary` when a fit is a factor
#'   mixture.
#' @noRd
.latents_compare_boundary <- function(table, fits) {
  if (!any(vapply(fits, .latents_is_factor_mixture, logical(1)))) return(table)
  table$boundary <- unname(vapply(fits, .latents_boundary_active, logical(1)))
  table
}

#' The start a factor mixture of continuous indicators passed over
#' @param fit The fit, with its `starts` table.
#' @return As `.latents_passed_over()`.
#' @noRd
.latents_plain_passed_over <- function(fit) {
  starts <- fit$starts
  if (is.null(starts) || !identical(fit$select_start, "converged")) return(NA_real_)
  eligible <- if (is.null(starts$stage)) rep(TRUE, nrow(starts)) else starts$stage == "final"
  if (identical(fit$boundary_policy, "exclude") && !isTRUE(fit$boundary)) {
    eligible <- eligible & !(starts$boundary %in% TRUE)
  }
  .latents_passed_over(starts$log_likelihood, starts$converged %in% TRUE, eligible %in% TRUE,
                       fit$log_likelihood, fit$replication_tolerance %||% 1e-3)
}

#' Factor mixture parameter estimates at the boundary of the parameter space
#'
#' @description
#' Factor mixture models sometimes produce estimates on the edge of the allowed
#' parameter space rather than inside it. This page describes how [fmm()]
#' handles those boundary estimates and how to read them.
#'
#' @details
#' A boundary estimate happens when the data leave no room for an interior
#' maximum. Examples include unique or factor variances near zero, thresholds
#' or membership logits diverging to infinity when a category is never or
#' always observed in a profile, zero-valued count rates across a whole
#' profile, factor correlations of one or minus one, and empty profiles, whose
#' estimated proportion is zero.
#'
#' All [fmm()] specifications handle boundary estimates in the same way:
#'
#' * A boundary parameter is held at its edge without a standard error.
#'   Standard errors for the remaining parameters treat the boundary parameter
#'   as fixed, matching Mplus. Those standard errors understate sampling
#'   uncertainty if sampling variation alone caused the boundary.
#' * When an intermediate category is unobserved in a profile, adjacent
#'   cumulative thresholds collide. Their separation stays at its minimum
#'   bound, and the upper threshold is flagged at the boundary while keeping a
#'   finite value and the lower threshold's standard error.
#' * Printed output and warnings name boundary parameters by indicator and
#'   profile, and parameter tables set `boundary = TRUE`.
#' * Dependent parameters that lose identifiability at a boundary, such as
#'   means in an empty profile, are held fixed as well.
#' * With `intercepts = "equal"`, constant responses in a profile can push a
#'   factor mean to infinity. When that happens, all standard errors are
#'   omitted with a warning.
#' * `converged` indicates optimization to a maximum rather than an interior
#'   point, so a converged fit can still contain boundary estimates.
#'
#' Boundary estimates often point to overparameterization for the sample.
#' Reducing the number of profiles or factors, or adding cross-profile equality
#' constraints through `variance_model` or `loadings`, may resolve them. A
#' separate warning flags when an unconverged start reaches a higher
#' log-likelihood than the reported converged fit, meaning that the reported
#' fit may not be the best one and should be re-estimated with a larger
#' `max_iter`.
#'
#' @seealso
#' [fmm()], [fmm-categorical], and [fmm-two-level] cover model specifications.
#' See `min_variance` and `boundary` in [fmm()]'s `...` for variance lower
#' bounds and boundary-start options.
#' @examples
#' scores <- c("cognitive_strategies", "intrinsic_value", "self_efficacy",
#'             "self_regulation", "test_anxiety")
#' # The column `boundary` marks an estimate held at the edge of its range.
#' # Two starts keep the example short.
#' fit <- fmm(srl, scores, n_profiles = 2, variance_model = "varying",
#'            n_starts = 2, seed = 1)
#' get_results(fit, "unique_variances")
#' @name fmm-boundary
#' @aliases fmm_boundary
NULL
