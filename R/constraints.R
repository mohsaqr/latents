# Fixed and equal response probabilities in a latent class model.
#
# A latent class model is often given simple restrictions: a response
# probability fixed at a value (a class that always endorses an item, a
# structural zero), or probabilities held equal (two items that measure a
# class the same way, a class that mirrors another). Mplus writes these as
# `@` and as equality labels (User's Guide example 7.13), Latent GOLD as `=`
# and `~~` restrictions. `lca(constraints = )` takes them as a table, one row
# per probability, each fixed to a value or put in a named set whose members
# are equal. A general constraint language (functions of parameters) is not
# offered.
#
# Every restriction is linear in the response probabilities: a probability
# equals a number, two probabilities are equal, and each class's distribution
# over an item's categories sums to one. So the constrained parameter space is
# an affine set, of dimension `cells - rank(A)` where `A` stacks those rows,
# and that dimension is what the restrictions leave free: the parameter count,
# the M-step and the standard errors all work in it.
#
# M-step. Only the classes and items a restriction touches ("simplexes", one
# per class and item) change; the rest keep the closed-form shares. With
# posterior-weighted counts n_c, a constrained component (simplexes linked by
# equality sets) maximizes
#
#   sum_free n_c log p_c + sum_g N_g log theta_g
#
# over its free cells p_c and set values theta_g (N_g the counts of the set's
# cells), with fixed cells at their values F and every simplex summing to one.
# The objective is concave and the constraints linear, so the maximum is the
# Karush-Kuhn-Tucker point: p_c = n_c / lambda_s, theta_g = N_g / Lambda_g with
# Lambda_g = sum_{c in g} lambda_{s(c)}, where lambda_s is the multiplier of
# simplex s's sum. Substituting gives the dual
#
#   D(lambda) = sum_s lambda_s (1 - F_s) - sum_s R_s log lambda_s
#               - sum_g N_g log Lambda_g,
#
# R_s the counts of s's free cells, which is convex; its minimum is reached by
# Newton's method (a handful of steps; its gradient is the row-sum residual).
# Two cases are closed form and are used directly: a simplex with fixed cells
# only, whose free cells share 1 - F_s in proportion to their counts; and one
# set holding one cell of each of its simplexes (no fixed cell), whose value
# is the pooled proportion N_g / (N_g + sum_s R_s), the free cells sharing the
# rest in proportion. A probability below `min_probability` is held there and
# the rest re-solved, the active-set rule `.multilpa_bound_probabilities()`
# applies to an unconstrained row.

#' Validate `constraints` and compile it for the fit
#'
#' @param constraints The caller's table: one row per constrained probability
#'   with `class` (or `profile`), `indicator`, `category`, and `value` or
#'   `equal`.
#' @param n_profiles Number of classes.
#' @param categorical The categorical indicators, in fitted order.
#' @param levels Named list of each indicator's category labels, in code order.
#' @param min_probability The fit's lower bound on a probability.
#' @return A list: `table` (the normalized constraints),
#'   `cells` (every cell of a constrained class and item, with its role),
#'   `components`, `n_free` (free parameters left in those cells),
#'   `reduction` (parameters removed), `determined` (cells the constraints
#'   determine), and what recompiling needs. Raises `latents_bad_constraints`.
#' @noRd
.latents_compile_constraints <- function(constraints, n_profiles, categorical,
                                         levels, min_probability) {
  table <- .latents_constraint_table(constraints, n_profiles, categorical, levels,
                                     min_probability)
  cells <- .latents_constraint_cells(table, categorical, levels)
  system <- .latents_constraint_system(cells)
  rank <- qr(system$A)$rank
  if (qr(cbind(system$A, system$b))$rank > rank) {
    .latents_constraint_error(paste(
      "The constraints contradict each other: no probabilities satisfy all of",
      "them (a probability fixed to two values, an equality set whose members",
      "are fixed to different values, or rows that cannot sum to one)."))
  }
  basis <- .latents_constraint_basis(cells, system$A)
  n_categories <- vapply(levels[categorical], length, integer(1))
  simplex_items <- cells$item[!duplicated(cells$simplex)]
  compiled <- list(
    table = table, cells = cells,
    components = .latents_constraint_components(cells),
    n_free = ncol(basis$N),
    reduction = as.integer(sum(n_categories[simplex_items] - 1L) - ncol(basis$N)),
    determined = rowSums(abs(basis$N)) == 0,
    n_profiles = as.integer(n_profiles), categorical = categorical,
    levels = levels[categorical], min_probability = min_probability)
  # The analytic centre of the constrained set (the M-step with one count per
  # cell) exists exactly when the constraints leave room for every
  # probability to be at least `min_probability`; finding it is the check.
  centre <- tryCatch(
    .latents_constrained_cells(rep(1, nrow(cells)), compiled, min_probability),
    latents_bad_constraints = function(condition) NULL)
  if (is.null(centre) ||
      max(abs(system$A %*% centre - system$b)) > 1e-8) {
    .latents_constraint_error(paste(
      "The constraints leave no admissible probabilities: with them, some",
      "probability would have to be below `min_probability` or a class's",
      "probabilities could not sum to one."))
  }
  compiled
}

#' Raise `latents_bad_constraints`
#' @param message The reason.
#' @noRd
.latents_constraint_error <- function(message) {
  stop(errorCondition(message, class = "latents_bad_constraints", call = NULL))
}

#' Check the caller's constraints table and normalize it
#' @inheritParams .latents_compile_constraints
#' @return A data frame with `class` (integer), `indicator`, `category`
#'   (character), `value` (numeric, `NA` for an equality) and `equal`
#'   (character, `NA` for a fixed value), one row per constrained probability.
#' @noRd
.latents_constraint_table <- function(constraints, n_profiles, categorical, levels,
                                      min_probability) {
  if (!is.data.frame(constraints) || nrow(constraints) == 0L) {
    .latents_constraint_error(paste(
      "`constraints` must be a data frame with one row per constrained",
      "probability: `class`, `indicator`, `category`, and `value` or `equal`."))
  }
  columns <- names(constraints)
  class_column <- intersect(c("class", "profile"), columns)
  allowed <- c("class", "profile", "indicator", "category", "value", "equal")
  unknown <- setdiff(columns, allowed)
  if (length(class_column) != 1L || !all(c("indicator", "category") %in% columns) ||
      !any(c("value", "equal") %in% columns) || length(unknown) > 0L) {
    .latents_constraint_error(sprintf(paste(
      "`constraints` needs the columns `class` (or `profile`), `indicator`,",
      "`category`, and `value` or `equal`%s."),
      if (length(unknown) > 0L) sprintf("; it also has %s",
        paste(sprintf("`%s`", unknown), collapse = ", ")) else ""))
  }
  class <- constraints[[class_column]]
  if (!is.numeric(class) || anyNA(class) || any(class != floor(class)) ||
      any(class < 1) || any(class > n_profiles)) {
    .latents_constraint_error(sprintf(
      "`constraints$%s` must hold class numbers between 1 and %d.",
      class_column, n_profiles))
  }
  indicator <- as.character(constraints$indicator)
  if (anyNA(indicator) || !all(indicator %in% categorical)) {
    bad <- unique(indicator[is.na(indicator) | !indicator %in% categorical])
    .latents_constraint_error(sprintf(
      "`constraints$indicator` names %s, which %s not a categorical indicator of this model.",
      paste(sprintf("`%s`", bad), collapse = ", "),
      if (length(bad) == 1L) "is" else "are"))
  }
  category <- as.character(constraints$category)
  known <- !is.na(category) & mapply(function(item, label) label %in% levels[[item]],
                                     indicator, category)
  if (!all(known)) {
    .latents_constraint_error(sprintf(
      "`constraints$category` has %s, which %s not a category of %s.",
      paste(sprintf("\"%s\"", category[!known]), collapse = ", "),
      if (sum(!known) == 1L) "is" else "are",
      paste(sprintf("`%s`", unique(indicator[!known])), collapse = ", ")))
  }
  value <- if ("value" %in% columns) constraints$value else rep(NA_real_, length(class))
  equal <- if ("equal" %in% columns) constraints$equal else rep(NA, length(class))
  if (!is.numeric(value) && !all(is.na(value))) {
    .latents_constraint_error("`constraints$value` must be numeric, `NA` for an equality.")
  }
  value <- as.numeric(value)
  equal <- as.character(equal)
  both <- !is.na(value) & !is.na(equal)
  neither <- is.na(value) & is.na(equal)
  if (any(both | neither)) {
    .latents_constraint_error(sprintf(paste(
      "Each row of `constraints` either fixes a probability (`value`) or puts",
      "it in an equality set (`equal`); row%s %s %s."),
      if (sum(both | neither) == 1L) "" else "s",
      paste(which(both | neither), collapse = ", "),
      if (any(both)) "give both" else "give neither"))
  }
  fixed <- !is.na(value)
  if (any(!is.finite(value[fixed])) || any(value[fixed] < min_probability) ||
      any(value[fixed] > 1 - min_probability)) {
    .latents_constraint_error(sprintf(paste(
      "A fixed probability must lie between `min_probability` (%g) and one",
      "minus it. For a probability of practically zero or one, fix it at, say,",
      "plogis(-15) or plogis(15), as Mplus does with a threshold of -15 or 15."),
      min_probability))
  }
  key <- paste(class, indicator, category, sep = "\r")
  if (anyDuplicated(key)) {
    .latents_constraint_error(sprintf(paste(
      "`constraints` names the same probability more than once (class %s,",
      "`%s`, category \"%s\"); each probability is fixed or in one set."),
      class[duplicated(key)][[1L]], indicator[duplicated(key)][[1L]],
      category[duplicated(key)][[1L]]))
  }
  sizes <- table(equal[!fixed])
  if (any(sizes < 2L)) {
    .latents_constraint_error(sprintf(
      "An equality set needs at least two members; %s %s one.",
      paste(sprintf("\"%s\"", names(sizes)[sizes < 2L]), collapse = ", "),
      if (sum(sizes < 2L) == 1L) "has" else "have"))
  }
  data.frame(class = as.integer(class), indicator = indicator, category = category,
             value = value, equal = equal, stringsAsFactors = FALSE)
}

#' Every cell of the constrained classes and items, with its role
#' @param table The normalized constraints.
#' @param categorical,levels As for `.latents_compile_constraints()`.
#' @param pairs `NULL`, or a data frame of `class` and `item` naming the
#'   class-and-item pairs to lay out (a superset of those `table` touches).
#' @return A data frame with one row per class, item and category of every
#'   class-and-item pair a constraint touches: `simplex`, `class`, `item`
#'   (position in `categorical`), `category` (code), `last` (the item's last
#'   category), `role` (`"fixed"`, `"equal"` or `"free"`), `value` and `set`
#'   (integer set number).
#' @noRd
.latents_constraint_cells <- function(table, categorical, levels, pairs = NULL) {
  item <- match(table$indicator, categorical)
  pairs <- unique(rbind(pairs, data.frame(class = table$class, item = item)))
  pairs <- pairs[order(pairs$item, pairs$class), , drop = FALSE]
  sizes <- vapply(levels[categorical[pairs$item]], length, integer(1))
  cells <- data.frame(
    simplex = rep(seq_len(nrow(pairs)), sizes),
    class = rep(pairs$class, sizes),
    item = rep(pairs$item, sizes),
    category = sequence(sizes))
  cells$last <- cells$category == sizes[cells$simplex]
  code <- mapply(function(position, label) match(label, levels[[categorical[position]]]),
                 item, table$category)
  row <- match(paste(table$class, item, code), paste(cells$class, cells$item, cells$category))
  sets <- unique(table$equal[!is.na(table$equal)])
  cells$role <- "free"
  cells$value <- NA_real_
  cells$set <- NA_integer_
  cells$role[row] <- ifelse(is.na(table$value), "equal", "fixed")
  cells$value[row] <- table$value
  cells$set[row] <- match(table$equal, sets)
  rownames(cells) <- NULL
  cells
}

#' The linear system the constrained cells satisfy
#' @param cells From `.latents_constraint_cells()`.
#' @return A list with `A` (one row per simplex sum, fixed cell and equality
#'   between a set's member and its first member) and `b`.
#' @noRd
.latents_constraint_system <- function(cells) {
  n_cells <- nrow(cells)
  simplexes <- unique(cells$simplex)
  sums <- t(vapply(simplexes, function(s) as.numeric(cells$simplex == s), numeric(n_cells)))
  fixed <- which(cells$role == "fixed")
  fixing <- t(vapply(fixed, function(cell) as.numeric(seq_len(n_cells) == cell),
                     numeric(n_cells)))
  members <- which(cells$role == "equal")
  first <- members[match(cells$set[members], cells$set[members])]
  later <- members != first
  equality <- t(vapply(which(later), function(position) {
    as.numeric(seq_len(n_cells) == members[position]) -
      as.numeric(seq_len(n_cells) == first[position])
  }, numeric(n_cells)))
  coefficients <- rbind(matrix(sums, ncol = n_cells), matrix(fixing, ncol = n_cells),
                        matrix(equality, ncol = n_cells))
  list(A = coefficients, b = c(rep(1, length(simplexes)), cells$value[fixed],
                    rep(0, sum(later))))
}

#' A basis of the directions the constraints leave free
#'
#' The free parameters are cells: each class's first categories where they can
#' be, as the unrestricted model's logits are measured against the last. The
#' dependent cells are chosen greedily in the order fixed cells, last
#' categories, later members of an equality set, then the rest from the last
#' category down: `qr()`'s default (LINPACK) decomposition keeps the columns in
#' the order given and moves only those dependent on earlier ones to the end,
#' which is that greedy choice.
#' @param cells From `.latents_constraint_cells()`.
#' @param system_matrix The constraint matrix `A`.
#' @return A list with `free` and `dependent` (cell positions) and `N`, the
#'   cells-by-free matrix with `p = p0 + N phi` over the constrained set.
#' @noRd
.latents_constraint_basis <- function(cells, system_matrix) {
  members <- which(cells$role == "equal")
  later <- members[duplicated(cells$set[members])]
  preference <- unique(c(which(cells$role == "fixed"), which(cells$last), later,
                         rev(seq_len(nrow(cells)))))
  decomposition <- qr(system_matrix[, preference, drop = FALSE])
  dependent <- preference[decomposition$pivot[seq_len(decomposition$rank)]]
  free <- setdiff(seq_len(nrow(cells)), dependent)
  directions <- matrix(0, nrow(cells), length(free))
  directions[cbind(free, seq_along(free))] <- 1
  if (length(free) > 0L && length(dependent) > 0L) {
    directions[dependent, ] <- qr.solve(system_matrix[, dependent, drop = FALSE],
                                        -system_matrix[, free, drop = FALSE])
  }
  directions[abs(directions) < 1e-12] <- 0
  list(free = free, dependent = dependent, N = directions)
}

#' Group the constrained simplexes that equality sets link
#' @param cells From `.latents_constraint_cells()`.
#' @return A list of integer vectors of cell positions, one per component.
#' @noRd
.latents_constraint_components <- function(cells) {
  n_simplexes <- max(cells$simplex)
  grouped <- !is.na(cells$set)
  # Simplexes are linked when they share a set; the components are the
  # transitive closure of that link.
  membership <- matrix(0, n_simplexes, max(c(0L, cells$set), na.rm = TRUE))
  membership[cbind(cells$simplex[grouped], cells$set[grouped])] <- 1
  reach <- (tcrossprod(membership) + diag(n_simplexes)) > 0
  # Each squaring doubles the path lengths covered, so this ends within
  # log2(simplexes) steps.
  repeat {
    wider <- (reach %*% reach) > 0
    if (identical(wider, reach)) break
    reach <- wider
  }
  component <- max.col(reach, ties.method = "first")[cells$simplex]
  unname(split(seq_len(nrow(cells)), component))
}

#' The constrained maximum of every constrained cell
#'
#' @param counts Posterior-weighted counts, one per cell of `compiled$cells`.
#' @param compiled From `.latents_compile_constraints()`.
#' @param min_probability Lower bound on every probability.
#' @return The probabilities, one per cell.
#' @noRd
.latents_constrained_cells <- function(counts, compiled, min_probability) {
  cells <- compiled$cells
  probabilities <- numeric(nrow(cells))
  invisible(lapply(compiled$components, function(positions) {
    probabilities[positions] <<- .latents_solve_component(
      counts[positions], cells[positions, , drop = FALSE], min_probability)
  }))
  probabilities
}

#' Solve one component with the probabilities held at or above the bound
#'
#' An active-set method for the concave maximum of `sum n log p` on the
#' constrained set with every probability at least `min_probability`. The
#' unit (a free cell, or an equality set with all its members) furthest below
#' the bound is held at it, and the rest is solved again. When nothing is below
#' it, the Karush-Kuhn-Tucker multiplier of every held unit is read off the
#' stationarity condition: the gradient `n / p`, projected on the directions
#' the constraints leave free (`.latents_constraint_basis()`), is balanced by
#' the held units' bound gradients. A negative multiplier means the objective
#' rises as that unit leaves its bound, so the most negative is released and
#' the component solved again; a solution with every multiplier non-negative
#' is the maximum. Holding a unit is not final, so a cell held early (when
#' others were still below the bound) cannot keep a feasible M-step from its
#' maximum.
#' @param counts,cells One component's counts and cells.
#' @param min_probability Lower bound on every probability.
#' @return The component's probabilities; `latents_bad_constraints` when the
#'   active set does not settle.
#' @noRd
.latents_solve_component <- function(counts, cells, min_probability) {
  variable <- cells$role != "fixed"
  unit <- ifelse(cells$role == "equal", paste0("set", cells$set), paste0("cell", seq_len(nrow(cells))))
  units <- unique(unit[variable])
  representative <- match(units, unit)
  held <- logical(length(units))
  basis <- NULL
  max_passes <- 4L * (length(units) + 1L)
  # Each pass changes the active set the next one solves with.
  for (pass in seq_len(max_passes)) {
    role <- cells$role
    value <- cells$value
    pinned <- variable & unit %in% units[held]
    role[pinned] <- "fixed"
    value[pinned] <- min_probability
    shares <- .latents_component_shares(counts, cells$simplex, role, value, cells$set)
    shortfall <- vapply(units, function(name) {
      min_probability - min(shares[unit == name])
    }, numeric(1))
    below <- !held & shortfall > 0
    if (any(below)) {
      # One unit at a time, the furthest below: holding every one below at
      # once can ask for more mass than the simplexes have.
      held[which(below)[which.max(shortfall[below])]] <- TRUE
      next
    }
    if (!any(held)) return(shares)
    basis <- basis %||% .latents_constraint_basis(cells, .latents_constraint_system(cells)$A)$N
    multiplier <- .latents_bound_multipliers(counts, shares, basis, representative[held])
    scale <- 1 + max(abs(counts / shares))
    if (all(multiplier >= -1e-9 * scale)) return(shares)
    held[which(held)[which.min(multiplier)]] <- FALSE
  }
  .latents_constraint_error(paste(
    "The constrained probabilities could not be solved for: the bounds at",
    "`min_probability` did not settle."))
}

#' The Karush-Kuhn-Tucker multipliers of the probabilities held at the bound
#'
#' At the maximum of `f(p) = sum n log p` on `{p = p0 + N z}` with the held
#' cells `r` at their bound, `N' grad f + N' E mu = 0`, `E` the columns of
#' the identity at `r`; `mu >= 0` at the maximum. Solved by least squares, the
#' minimum-norm solution where held units are dependent (a whole simplex at
#' its bound), whose multipliers are then not unique.
#' @param counts,shares The component's counts and its solution.
#' @param basis The constraint basis `N` (cells by free directions).
#' @param representative One cell of each held unit.
#' @return One multiplier per held unit.
#' @noRd
.latents_bound_multipliers <- function(counts, shares, basis, representative) {
  gradient <- ifelse(counts > 0, counts / shares, 0)
  if (ncol(basis) == 0L) return(rep(0, length(representative)))
  projected <- as.vector(crossprod(basis, gradient))
  bounds <- basis[representative, , drop = FALSE]
  decomposition <- svd(t(bounds))
  kept <- decomposition$d > max(decomposition$d, 0) * 1e-10
  if (!any(kept)) return(rep(0, length(representative)))
  -as.vector(decomposition$v[, kept, drop = FALSE] %*%
               (crossprod(decomposition$u[, kept, drop = FALSE], projected) /
                  decomposition$d[kept]))
}

#' The constrained shares of one component, without the bound
#' @param counts Counts, one per cell.
#' @param simplex,role,value,set The cells' simplex, role, fixed value and set.
#' @return The probabilities, one per cell.
#' @noRd
.latents_component_shares <- function(counts, simplex, role, value, set) {
  simplexes <- unique(simplex)
  at <- match(simplex, simplexes)
  fixed <- role == "fixed"
  free <- role == "free"
  grouped <- role == "equal"
  fixed_mass <- as.vector(rowsum(ifelse(fixed, value, 0), at, reorder = TRUE))
  free_counts <- as.vector(rowsum(ifelse(free, counts, 0), at, reorder = TRUE))
  shares <- ifelse(fixed, value, 0)
  if (any(1 - fixed_mass[at[free | grouped]] <= 0)) {
    .latents_constraint_error("A class's fixed probabilities leave nothing for its other categories.")
  }
  sets <- unique(set[grouped])
  if (length(sets) == 0L) {
    # Closed form: the free cells share what the fixed ones leave.
    # A simplex whose free cells have no counts is flat in them; they share
    # what is left evenly, as an empty transition row is uniform.
    n_free <- tabulate(at[free], length(simplexes))
    shares[free] <- (1 - fixed_mass[at[free]]) *
      ifelse(free_counts[at[free]] > 0, counts[free] / free_counts[at[free]],
             1 / n_free[at[free]])
    return(shares)
  }
  in_set <- match(set, sets)
  multiplicity <- matrix(vapply(seq_along(sets), function(g) {
    tabulate(at[grouped & in_set %in% g], length(simplexes))
  }, numeric(length(simplexes))), length(simplexes), length(sets))
  set_counts <- as.vector(rowsum(counts[grouped], in_set[grouped], reorder = TRUE))
  if (length(sets) == 1L && all(multiplicity == 1) && !any(fixed) &&
      all(free_counts > 0)) {
    # Closed form: one set holding one cell of each simplex is the pooled
    # proportion, and each simplex's free cells share the rest.
    theta <- set_counts / (set_counts + sum(free_counts))
    shares[grouped] <- theta
    shares[free] <- (1 - theta) * counts[free] / free_counts[at[free]]
    return(shares)
  }
  dual <- .latents_constraint_dual(free_counts, fixed_mass, set_counts, multiplicity)
  shares[free] <- counts[free] / dual$lambda[at[free]]
  theta <- set_counts / dual$Lambda
  shares[grouped] <- theta[in_set[grouped]]
  # The row sums are met to the Newton tolerance; the free cells absorb the
  # rounding so every class sums to one exactly.
  set_mass <- as.vector(multiplicity %*% theta)
  rest <- 1 - fixed_mass - set_mass
  have_free <- free_counts > 0
  scale <- ifelse(have_free, rest / ifelse(have_free, free_counts / dual$lambda, 1), 1)
  shares[free] <- shares[free] * scale[at[free]]
  # Free cells without counts share what their simplex leaves evenly.
  n_free <- tabulate(at[free], length(simplexes))
  flat <- free & !have_free[at]
  shares[flat] <- rest[at[flat]] / n_free[at[flat]]
  stopifnot("the constrained shares are finite" = all(is.finite(shares)),
            "each class's probabilities sum to one" =
              all(abs(as.vector(rowsum(shares, at, reorder = TRUE)) - 1) < 1e-8))
  shares
}

#' Minimize the dual of a constrained multinomial M-step
#'
#' `D(lambda) = sum_s lambda_s (1 - F_s) - sum_s R_s log lambda_s -
#' sum_g N_g log Lambda_g`, `Lambda = M' lambda`, is convex; Newton's method
#' with a backtracking line search (Armijo) that keeps `lambda_s > 0` where
#' `R_s > 0` and `Lambda_g > 0` reaches its minimum. A direction along which
#' `D` is flat (several simplexes linked only through their sets) leaves the
#' primal solution unchanged, so the step is the minimum-norm one.
#'
#' @param free_counts `R`, one per simplex.
#' @param fixed_mass `F`, one per simplex.
#' @param set_counts `N`, one per set.
#' @param multiplicity `M`, simplexes by sets: how many cells of each set
#'   each simplex holds.
#' @param tolerance Largest row-sum residual accepted.
#' @param max_steps Newton steps allowed.
#' @return A list with `lambda` and `Lambda`; `latents_bad_constraints` when
#'   the minimum is not reached (the constraints admit no probabilities).
#' @noRd
.latents_constraint_dual <- function(free_counts, fixed_mass, set_counts, multiplicity,
                                     tolerance = 1e-12, max_steps = 200L) {
  room <- 1 - fixed_mass
  positive <- free_counts > 0
  weighted <- set_counts > 0
  shares <- sweep(multiplicity, 2L, pmax(colSums(multiplicity), 1), "/")
  lambda <- (free_counts + as.vector(shares %*% set_counts)) / room
  lambda[!is.finite(lambda) | lambda <= 0] <- 1
  inside <- function(l) {
    all(l[positive] > 0) && all(as.vector(crossprod(multiplicity, l))[weighted] > 0)
  }
  objective <- function(l) {
    totals <- as.vector(crossprod(multiplicity, l))
    sum(l * room) - sum(free_counts[positive] * log(l[positive])) -
      sum(set_counts[weighted] * log(totals[weighted]))
  }
  gradient <- function(l) {
    totals <- as.vector(crossprod(multiplicity, l))
    room - ifelse(positive, free_counts / l, 0) -
      as.vector(multiplicity %*% ifelse(weighted, set_counts / totals, 0))
  }
  converged <- FALSE
  step <- 0L
  # Each Newton step starts from the last; there is nothing to vectorize.
  while (!converged && step < max_steps) {
    g <- gradient(lambda)
    if (max(abs(g)) <= tolerance) {
      converged <- TRUE
      break
    }
    totals <- as.vector(crossprod(multiplicity, lambda))
    hessian <- diag(ifelse(positive, free_counts / lambda^2, 0), length(lambda)) +
      multiplicity %*% (ifelse(weighted, set_counts / totals^2, 0) * t(multiplicity))
    decomposition <- eigen(hessian, symmetric = TRUE)
    kept <- decomposition$values > max(decomposition$values) * 1e-12
    direction <- -as.vector(decomposition$vectors[, kept, drop = FALSE] %*%
      (crossprod(decomposition$vectors[, kept, drop = FALSE], g) /
         decomposition$values[kept]))
    current <- objective(lambda)
    slope <- sum(g * direction)
    # Armijo's sufficient decrease, with room for the rounding of `D` itself:
    # near the minimum the decrease is below what a double of `D` resolves.
    rounding <- 1e-12 * (1 + abs(current))
    t <- 1
    while (t > 1e-20 && (!inside(lambda + t * direction) ||
                         objective(lambda + t * direction) >
                           current + 1e-4 * t * slope + rounding)) {
      t <- t / 2
    }
    if (t <= 1e-20) break
    lambda <- lambda + t * direction
    step <- step + 1L
  }
  if (!converged) {
    .latents_constraint_error(paste(
      "The constrained response probabilities could not be solved for: the",
      "constraints admit no probabilities at or above `min_probability`."))
  }
  list(lambda = lambda, Lambda = as.vector(crossprod(multiplicity, lambda)))
}

#' The constrained M-step for categorical indicators
#'
#' @param codes Integer matrix of category codes.
#' @param posteriors Observations-by-classes posterior weights.
#' @param blocks The unrestricted M-step's response probabilities.
#' @param compiled From `.latents_compile_constraints()`.
#' @param min_probability Lower bound on every probability.
#' @return `blocks`, with every constrained class and item replaced by its
#'   constrained maximum.
#' @noRd
.latents_constrained_maximize <- function(codes, posteriors, blocks, compiled,
                                          min_probability) {
  cells <- compiled$cells
  items <- unique(cells$item)
  counts <- lapply(stats::setNames(items, items), function(item) {
    code <- codes[, item]
    observed <- !is.na(code)
    membership <- outer(code[observed], seq_len(ncol(blocks[[item]])), "==")
    crossprod(posteriors[observed, , drop = FALSE], membership)
  })
  cell_counts <- vapply(seq_len(nrow(cells)), function(cell) {
    counts[[as.character(cells$item[cell])]][cells$class[cell], cells$category[cell]]
  }, numeric(1))
  .latents_place_cells(blocks, cells,
                       .latents_constrained_cells(cell_counts, compiled, min_probability))
}

#' Write constrained cells into response probability blocks
#' @param blocks List of classes-by-categories matrices.
#' @param cells The constrained cells.
#' @param probabilities One probability per cell.
#' @return `blocks` with those cells replaced.
#' @noRd
.latents_place_cells <- function(blocks, cells, probabilities) {
  invisible(lapply(unique(cells$item), function(item) {
    rows <- cells$item == item
    blocks[[item]][cbind(cells$class[rows], cells$category[rows])] <<- probabilities[rows]
  }))
  blocks
}

#' Read constrained cells out of response probability blocks
#' @param blocks List of classes-by-categories matrices.
#' @param cells The constrained cells.
#' @return One probability per cell.
#' @noRd
.latents_read_cells <- function(blocks, cells) {
  vapply(seq_len(nrow(cells)), function(cell) {
    blocks[[cells$item[cell]]][cells$class[cell], cells$category[cell]]
  }, numeric(1))
}

#' Put a start on the constraints
#'
#' Every start begins on the constrained set, at the constrained maximum of its
#' own probabilities taken as counts, so that EM never leaves an unconstrained
#' point for a constrained one (which could lower the likelihood).
#' @param initial A start's parameters.
#' @param compiled From `.latents_compile_constraints()`, or `NULL`.
#' @param min_probability Lower bound on every probability.
#' @return `initial`, its response probabilities on the constraints.
#' @noRd
.latents_constrain_start <- function(initial, compiled, min_probability) {
  if (is.null(compiled)) return(initial)
  blocks <- initial$response_probabilities
  initial$response_probabilities <- .latents_place_cells(
    blocks, compiled$cells,
    .latents_constrained_cells(.latents_read_cells(blocks, compiled$cells),
                               compiled, min_probability))
  initial
}

#' The arguments a constrained fit cannot be combined with
#'
#' @param given A named logical vector: which conflicting options the call
#'   uses.
#' @param what The constrained parameters the refusal is about.
#' @return `NULL`, invisibly, or `latents_bad_argument`.
#' @noRd
.latents_check_constraint_conflicts <- function(given, what = NULL) {
  if (!any(given)) return(invisible(NULL))
  stop(errorCondition(sprintf(paste(
    "`constraints` fixes and equates %s of a single-level profile or latent",
    "class model; it is not combined with %s."),
    what %||% "the parameters", paste(names(given)[given], collapse = ", ")),
    class = "latents_bad_argument", call = NULL))
}

#' Positions of the constrained cells in the coefficient vectors
#' @param x A fitted `multilpa` model with `constraints`.
#' @return A list with `natural` (one position per cell in
#'   `.multilpa_coefficients(x, "natural")`) and `logit` (one per cell that is
#'   not its item's last category, in `"unconstrained"`), and `logit_cells`
#'   (the cells those logits belong to).
#' @noRd
.latents_constraint_positions <- function(x) {
  cells <- x$constraints$cells
  blocks <- x$response_probabilities
  natural_widths <- .multilpa_coordinate_widths(x, "natural")
  free_widths <- .multilpa_coordinate_widths(x, "unconstrained")
  natural_start <- natural_widths[["means"]] + natural_widths[["variances"]] +
    c(0, cumsum(vapply(blocks, length, numeric(1))))
  free_start <- free_widths[["means"]] + free_widths[["variances"]] +
    c(0, cumsum(vapply(blocks, function(block) nrow(block) * (ncol(block) - 1), numeric(1))))
  n_categories <- vapply(blocks, ncol, integer(1))[cells$item]
  natural <- natural_start[cells$item] + (cells$class - 1L) * n_categories + cells$category
  logit_cells <- which(!cells$last)
  logit <- free_start[cells$item[logit_cells]] +
    (cells$class[logit_cells] - 1L) * (n_categories[logit_cells] - 1L) +
    cells$category[logit_cells]
  list(natural = as.integer(natural), logit = as.integer(logit),
       logit_cells = logit_cells)
}

#' The chart Wald inference uses for the constrained cells
#'
#' The constrained set is affine, `p = p_hat + N phi`, so the free cells'
#' probabilities `phi` (displacements from the estimate) are coordinates in
#' which the constrained likelihood is smooth and unconstrained near the
#' estimate. The observed information is taken in them; the logits the
#' likelihood is written in follow from `p`, and their derivative is
#' `diag(1 / p) N` less the last category's row. Fixed and determined cells
#' have zero rows in `N`: no standard error.
#'
#' @param x A fitted `multilpa` model with `constraints`.
#' @param floor The probability at or below which an unconstrained cell is on
#'   its bound, or `NULL` to hold none.
#' @return A list: `width`, `natural` and `logit` positions, `estimated` (one
#'   flag per cell), `names` (of the free cells), `scale`, `logits(phi)`,
#'   `jacobian(phi)` (logits by `phi`), `natural_jacobian(rows)` and `bound`
#'   (the cells held at their bound).
#' @noRd
.latents_constraint_chart <- function(x, floor = NULL) {
  compiled <- x$constraints
  cells <- compiled$cells
  estimate <- .latents_read_cells(x$response_probabilities, cells)
  bound <- if (is.null(floor)) integer() else
    which(cells$role != "fixed" & !compiled$determined & estimate <= floor)
  positions <- .latents_constraint_positions(x)
  chart <- .latents_simplex_chart(
    cells, estimate, positions,
    names(.multilpa_coefficients(x, "natural"))[positions$natural], bound)
  chart$n_free <- compiled$n_free
  chart
}

#' The chart of constrained simplexes, for any block of probabilities
#'
#' The algebra of `.latents_constraint_chart()`, for cells laid out as
#' `.latents_constraint_cells()` lays them out: the response probabilities'
#' cells, or the one simplex of the class proportions.
#' @param cells The constrained cells.
#' @param estimate The fitted probability of each cell.
#' @param positions A list with `natural` (one position per cell in the
#'   natural coefficients), `logit` (one per cell that is not its simplex's
#'   last, in the unconstrained ones) and `logit_cells`.
#' @param natural_names The natural coefficient name of each cell.
#' @param bound Cells held at their bound.
#' @return The chart, as `.latents_constraint_chart()` describes it.
#' @noRd
.latents_simplex_chart <- function(cells, estimate, positions, natural_names,
                                   bound = integer()) {
  cells$role[bound] <- "fixed"
  cells$value[bound] <- estimate[bound]
  basis <- .latents_constraint_basis(cells, .latents_constraint_system(cells)$A)
  directions <- basis$N
  logit_cells <- positions$logit_cells
  last_of <- match(cells$simplex[logit_cells], cells$simplex[cells$last])
  last_cells <- which(cells$last)[last_of]
  probabilities <- function(phi) estimate + as.vector(directions %*% phi)
  touched <- abs(directions) > 0
  scale <- vapply(seq_len(ncol(directions)), function(j) {
    min((estimate * (1 - estimate))[touched[, j]] / abs(directions[touched[, j], j]))
  }, numeric(1))
  list(
    width = ncol(directions), natural = positions$natural, logit = positions$logit,
    estimated = rowSums(touched) > 0, names = natural_names[basis$free],
    scale = scale, bound = bound, n_free = ncol(directions),
    logits = function(phi) {
      p <- probabilities(phi)
      log(p[logit_cells]) - log(p[last_cells])
    },
    jacobian = function(phi) {
      p <- probabilities(phi)
      directions[logit_cells, , drop = FALSE] / p[logit_cells] -
        directions[last_cells, , drop = FALSE] / p[last_cells]
    },
    natural_jacobian = function(rows) {
      result <- matrix(0, length(rows), ncol(directions))
      at <- match(rows, positions$natural)
      result[!is.na(at), ] <- directions[at[!is.na(at)], , drop = FALSE]
      result
    })
}

#' The response probabilities whose bound would disqualify Wald inference
#'
#' A probability fixed by `constraints`, or determined by them, is a constant
#' of the model, not an estimate on its boundary.
#' @param object A fitted model.
#' @return The probabilities, unnamed.
#' @noRd
.latents_estimated_responses <- function(object) {
  blocks <- .multilpa_floored_responses(object)
  if (is.null(object$constraints)) return(unlist(blocks, use.names = FALSE))
  cells <- object$constraints$cells
  determined <- cells[object$constraints$determined, , drop = FALSE]
  # Constraints refuse direct effects, so every block is here, in order.
  unlist(lapply(seq_along(blocks), function(item) {
    keep <- matrix(TRUE, nrow(blocks[[item]]), ncol(blocks[[item]]))
    own <- determined$item == item
    keep[cbind(determined$class[own], determined$category[own])] <- FALSE
    blocks[[item]][keep]
  }), use.names = FALSE)
}

#' The constraints of a fit as a tidy table
#' @param x A fitted `multilpa` model with `constraints`.
#' @return One row per constrained probability: `profile`, `indicator`,
#'   `category`, `constraint` (`"fixed"` or `"equal"`), `set` (the equality
#'   set, `NA` for a fixed value), `value` (the fixed value, `NA` for an
#'   equality) and `probability` (the estimate).
#' @noRd
.latents_constraint_frame <- function(x) {
  table <- x$constraints$table
  probability <- mapply(function(class, indicator, category) {
    x$response_probabilities[[indicator]][class, category]
  }, table$class, table$indicator, table$category)
  data.frame(profile = table$class, indicator = table$indicator,
             category = table$category,
             constraint = ifelse(is.na(table$value), "equal", "fixed"),
             set = table$equal, value = table$value,
             probability = unname(probability), stringsAsFactors = FALSE)
}

#' Move a fit's constraints with its classes
#' @param compiled The fit's constraints.
#' @param order New class `j` is old class `order[j]`.
#' @return The constraints compiled again under the new numbering.
#' @noRd
.latents_permute_constraints <- function(compiled, order) {
  if (is.null(compiled)) return(NULL)
  table <- compiled$table
  table$class <- match(table$class, order)
  .latents_compile_constraints(table, compiled$n_profiles, compiled$categorical,
                               compiled$levels, compiled$min_probability)
}

#' Does a relabelling of the classes leave the constraints as they are?
#'
#' A relabelling that maps every constraint onto a constraint of the same
#' kind, value and set (classes that the constraints treat alike) describes
#' the same model; any other would move a restriction to another class.
#' @param compiled A fit's constraints, or `NULL`.
#' @param order New class `j` is old class `order[j]`.
#' @return A single logical; `TRUE` without constraints.
#' @noRd
.latents_constraints_preserved <- function(compiled, order) {
  if (is.null(compiled)) return(TRUE)
  table <- compiled$table
  key <- function(class) {
    sort(paste(class, table$indicator, table$category, table$value, table$equal, sep = "\r"))
  }
  identical(key(match(table$class, order)), key(table$class))
}

#' Is one fit's set of constraints a restriction of another's?
#'
#' The second fit's constraints must hold wherever the first's do: each of its
#' rows must follow from the first's (the stacked systems have the first's
#' rank and are consistent).
#' @param null,alternative Fitted models.
#' @return `NULL` when nested, otherwise the reason as one phrase.
#' @noRd
.latents_constraints_nested <- function(null, alternative) {
  if (is.null(alternative$constraints)) return(NULL)
  if (is.null(null$constraints)) {
    return("the second constrains response probabilities the first leaves free")
  }
  if (!identical(null$constraints$n_profiles, alternative$constraints$n_profiles)) {
    return("the two fits constrain different numbers of classes")
  }
  # Both systems are laid out over the cells of every class and item either
  # fit constrains, so their columns line up.
  compiled <- null$constraints
  if (!identical(compiled$levels, alternative$constraints$levels)) {
    return("the two fits code their categorical indicators differently")
  }
  tables <- list(null$constraints$table, alternative$constraints$table)
  pairs <- unique(do.call(rbind, lapply(tables, function(table) {
    data.frame(class = table$class, item = match(table$indicator, compiled$categorical))
  })))
  systems <- lapply(tables, function(table) {
    .latents_constraint_system(.latents_constraint_cells(
      table, compiled$categorical, compiled$levels, pairs))
  })
  first <- systems[[1L]]
  second <- systems[[2L]]
  rank <- qr(first$A)$rank
  stacked <- rbind(cbind(first$A, first$b), cbind(second$A, second$b))
  if (qr(rbind(first$A, second$A))$rank > rank || qr(stacked)$rank > rank) {
    return("a constraint of the second does not hold in the first")
  }
  NULL
}
