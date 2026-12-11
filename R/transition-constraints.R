# Fixed and equal initial and transition probabilities of a latent transition
# model.
#
# A transition model is often restricted the way a latent class model is: a
# move that cannot happen (a transition probability fixed near zero), a
# profile every unit starts in with a known share, or stability that is the
# same in every profile (the probabilities of staying held equal). Mplus
# writes these with `PARAMETERIZATION = PROBABILITY` as `@` and equality
# labels on `[c1#k]` and `c2#k ON c1#j`; `lta(constraints = )` takes them as a
# table, one row per probability:
#
#   parameter  "initial" or "transition"
#   from       the profile moved from (`NA` for an initial probability)
#   to         the profile moved to, or started in
#   value      a fixed probability, or
#   equal      the name of a set whose members are equal
#
# Each restriction is linear in the probabilities, and so are the sums of the
# initial distribution and of every transition row; the constrained set is
# affine, as for the response probabilities of lca() (R/constraints.R), whose
# machinery is reused here cell for cell: an initial distribution or a
# transition row is a simplex, an equality set may link cells of different
# rows and of the initial distribution, and the M-step's constrained maximum
# of the expected counts (initial counts, move counts) is the Karush-Kuhn-
# Tucker point `.latents_constrained_cells()` solves. SQUAREM extrapolates the
# homogeneous engine's probabilities linearly, which keeps every point on the
# affine set, so it is kept. Standard errors are taken in the free cells of
# the constrained simplexes (`.latents_simplex_chart()`); a fixed probability,
# or one the restrictions determine, has none.
#
# Homogeneous transitions only (one transition matrix, one group class); the
# general engine's logits (occasion-specific or covariate transitions) and
# group classes are refused.

#' Validate an `lta()` `constraints` table and compile it for the fit
#'
#' @param constraints The caller's table: one row per constrained probability.
#' @param n_profiles Number of profiles.
#' @param min_probability The fit's lower bound on a probability.
#' @return A list: `table` (normalized), `cells` (every cell of a constrained
#'   simplex, as `.latents_constraint_cells()` lays cells out, with
#'   `parameter` and `from`), `components`, `n_free`, `reduction`,
#'   `determined`, `n_profiles` and `min_probability`. Raises
#'   `latents_bad_constraints`.
#' @noRd
.lta_compile_constraints <- function(constraints, n_profiles, min_probability) {
  table <- .lta_constraint_table(constraints, n_profiles, min_probability)
  cells <- .lta_constraint_cells(table, n_profiles)
  system <- .latents_constraint_system(cells)
  rank <- qr(system$A)$rank
  if (qr(cbind(system$A, system$b))$rank > rank) {
    .latents_constraint_error(paste(
      "The constraints contradict each other: no initial and transition",
      "probabilities satisfy all of them (a probability fixed to two values, an",
      "equality set whose members are fixed to different values, or a row that",
      "cannot sum to one)."))
  }
  basis <- .latents_constraint_basis(cells, system$A)
  n_simplexes <- length(unique(cells$simplex))
  compiled <- list(
    table = table, cells = cells,
    components = .latents_constraint_components(cells),
    n_free = ncol(basis$N),
    reduction = as.integer(n_simplexes * (n_profiles - 1L) - ncol(basis$N)),
    determined = rowSums(abs(basis$N)) == 0,
    n_profiles = as.integer(n_profiles), min_probability = min_probability)
  # The constrained maximum with one count per cell exists exactly when the
  # restrictions leave room for every probability to reach `min_probability`.
  centre <- tryCatch(
    .latents_constrained_cells(rep(1, nrow(cells)), compiled, min_probability),
    latents_bad_constraints = function(condition) NULL)
  if (is.null(centre) || max(abs(system$A %*% centre - system$b)) > 1e-8) {
    .latents_constraint_error(paste(
      "The constraints leave no admissible probabilities: with them, an initial",
      "or transition probability would have to be below `min_probability`, or",
      "a row could not sum to one."))
  }
  compiled
}

#' Check an `lta()` constraints table and normalize it
#' @inheritParams .lta_compile_constraints
#' @return A data frame of `parameter`, `from` (integer, `NA` for an initial
#'   probability), `to` (integer), `value` (`NA` for an equality) and `equal`
#'   (`NA` for a fixed value), one row per constrained probability.
#' @noRd
.lta_constraint_table <- function(constraints, n_profiles, min_probability) {
  usage <- paste(
    "`constraints` must be a data frame with one row per constrained",
    "probability: `parameter` (\"initial\" or \"transition\"), `from` (the",
    "profile moved from; `NA` for an initial probability), `to`, and `value`",
    "or `equal`.")
  if (!is.data.frame(constraints) || nrow(constraints) == 0L) {
    .latents_constraint_error(usage)
  }
  columns <- names(constraints)
  unknown <- setdiff(columns, c("parameter", "from", "to", "value", "equal"))
  if (!all(c("parameter", "to") %in% columns) || !any(c("value", "equal") %in% columns) ||
      length(unknown) > 0L) {
    .latents_constraint_error(paste0(usage, if (length(unknown) > 0L) sprintf(
      " It also has %s.", paste(sprintf("`%s`", unknown), collapse = ", "))))
  }
  parameter <- as.character(constraints$parameter)
  if (anyNA(parameter) || !all(parameter %in% c("initial", "transition"))) {
    .latents_constraint_error(paste(
      "`constraints$parameter` must be \"initial\" or \"transition\" in a",
      "transition model."))
  }
  # A column of missing values only (`from = NA` of initial rows) is logical.
  profile_number <- function(value) {
    all(is.na(value)) || is.numeric(value) &&
      all(is.na(value) | (value == floor(value) & value >= 1 & value <= n_profiles))
  }
  to <- constraints$to
  from <- if ("from" %in% columns) constraints$from else rep(NA_integer_, length(to))
  transition <- parameter == "transition"
  if (!profile_number(to) || anyNA(to) || !profile_number(from) ||
      anyNA(from[transition]) || any(!is.na(from[!transition]))) {
    .latents_constraint_error(sprintf(paste(
      "`constraints$to` and, for a transition, `constraints$from` must hold",
      "profile numbers between 1 and %d; an initial probability has `from = NA`."),
      n_profiles))
  }
  value <- if ("value" %in% columns) constraints$value else rep(NA_real_, length(to))
  equal <- if ("equal" %in% columns) constraints$equal else rep(NA, length(to))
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
      "minus it. For a move that practically never happens, fix it at a small",
      "value such as 1e-6."), min_probability))
  }
  key <- paste(parameter, from, to, sep = "\r")
  if (anyDuplicated(key)) {
    at <- which(duplicated(key))[[1L]]
    .latents_constraint_error(sprintf(paste(
      "`constraints` names the same probability more than once (%s); each",
      "probability is fixed or in one set."),
      if (transition[[at]]) sprintf("the move from %d to %d", from[[at]], to[[at]]) else
        sprintf("the initial probability of profile %d", to[[at]])))
  }
  sizes <- table(equal[!fixed])
  if (any(sizes < 2L)) {
    .latents_constraint_error(sprintf(
      "An equality set needs at least two members; %s %s one.",
      paste(sprintf("\"%s\"", names(sizes)[sizes < 2L]), collapse = ", "),
      if (sum(sizes < 2L) == 1L) "has" else "have"))
  }
  data.frame(parameter = parameter, from = as.integer(from), to = as.integer(to),
             value = value, equal = equal, stringsAsFactors = FALSE)
}

#' Every cell of the constrained initial distribution and transition rows
#' @param table The normalized constraints.
#' @param n_profiles Number of profiles.
#' @param rows `NULL`, or the simplexes to lay out (a data frame of
#'   `parameter` and `from`, which must include every one `table` touches), so
#'   that two tables are laid out over the same cells.
#' @return A data frame as `.latents_constraint_cells()` returns, one row per
#'   profile of every simplex a constraint touches (the initial distribution
#'   first, then the transition rows by origin): `simplex`, `parameter`,
#'   `from`, `category` (the profile moved to), `last`, `role`, `value`, `set`.
#' @noRd
.lta_constraint_cells <- function(table, n_profiles, rows = NULL) {
  rows <- unique(rows %||% data.frame(parameter = table$parameter, from = table$from))
  rows <- rows[order(rows$parameter != "initial", rows$from), , drop = FALSE]
  cells <- data.frame(
    simplex = rep(seq_len(nrow(rows)), each = n_profiles),
    parameter = rep(rows$parameter, each = n_profiles),
    from = rep(rows$from, each = n_profiles),
    category = rep(seq_len(n_profiles), nrow(rows)), stringsAsFactors = FALSE)
  cells$last <- cells$category == n_profiles
  at <- match(paste(table$parameter, table$from, table$to),
              paste(cells$parameter, cells$from, cells$category))
  sets <- unique(table$equal[!is.na(table$equal)])
  cells$role <- "free"
  cells$value <- NA_real_
  cells$set <- NA_integer_
  cells$role[at] <- ifelse(is.na(table$value), "equal", "fixed")
  cells$value[at] <- table$value
  cells$set[at] <- match(table$equal, sets)
  rownames(cells) <- NULL
  cells
}

#' The parameters the constraints remove, beside those of empty rows
#'
#' An empty transition row (no one in its profile before the last occasion)
#' is already uncounted, all `K - 1` of its probabilities; a constraint on it
#' removes nothing more. The constraints remove the rest: of the constrained
#' simplexes that are not empty, the `K - 1` each would have, less the
#' dimension of the constrained set on their cells.
#' @param compiled From `.lta_compile_constraints()`, or `NULL`.
#' @param empty One logical per origin profile: whether its row is empty.
#' @return A non-negative integer.
#' @noRd
.lta_constraint_reduction <- function(compiled, empty) {
  if (is.null(compiled)) return(0L)
  cells <- compiled$cells
  vacant <- cells$parameter == "transition" & empty[ifelse(is.na(cells$from), 1L, cells$from)]
  if (!any(vacant)) return(compiled$reduction)
  basis <- .latents_constraint_basis(cells, .latents_constraint_system(cells)$A)$N
  kept <- !vacant
  n_kept <- length(unique(cells$simplex[kept]))
  dimension <- if (any(kept) && ncol(basis) > 0L) {
    qr(basis[kept, , drop = FALSE])$rank
  } else 0L
  as.integer(n_kept * (compiled$n_profiles - 1L) - dimension)
}

#' Read the constrained cells out of an initial distribution and a transition
#' matrix
#' @param initial A vector over profiles (probabilities or counts).
#' @param transition A from-by-to matrix (probabilities or counts).
#' @param cells The constrained cells.
#' @return One value per cell.
#' @noRd
.lta_read_cells <- function(initial, transition, cells) {
  initial_cell <- cells$parameter == "initial"
  values <- numeric(nrow(cells))
  values[initial_cell] <- initial[cells$category[initial_cell]]
  values[!initial_cell] <- transition[cbind(cells$from[!initial_cell],
                                            cells$category[!initial_cell])]
  values
}

#' Put constrained initial and transition probabilities in a parameter list
#' @param parameters Parameters of the homogeneous engine (one group class).
#' @param cells The constrained cells.
#' @param probabilities One probability per cell.
#' @return `parameters` with those cells replaced.
#' @noRd
.lta_place_cells <- function(parameters, cells, probabilities) {
  initial_cell <- cells$parameter == "initial"
  # cbind() drops a zero-length column, so each kind is placed only when present.
  if (any(initial_cell)) {
    parameters$initial_probabilities[cbind(1L, cells$category[initial_cell])] <-
      probabilities[initial_cell]
  }
  if (any(!initial_cell)) {
    parameters$transition_probabilities[cbind(cells$from[!initial_cell],
                                              cells$category[!initial_cell], 1L)] <-
      probabilities[!initial_cell]
  }
  parameters
}

#' The constrained M-step of the initial and transition probabilities
#' @param parameters The unrestricted M-step's parameters.
#' @param moments The expected counts of the one group class
#'   (`expectation$sequence[[1]]`).
#' @param compiled From `.lta_compile_constraints()`, or `NULL`.
#' @param min_probability Lower bound on every probability.
#' @return `parameters`, every constrained simplex at its constrained maximum.
#' @noRd
.lta_constrained_sequence <- function(parameters, moments, compiled, min_probability) {
  if (is.null(compiled)) return(parameters)
  counts <- .lta_read_cells(moments$initial, moments$transition, compiled$cells)
  .lta_place_cells(parameters, compiled$cells,
                   .latents_constrained_cells(counts, compiled, min_probability))
}

#' Put a start on the constraints
#'
#' The start's own probabilities, read as counts, give its constrained
#' maximum, so EM begins on the constrained set.
#' @param initial A start's parameters.
#' @param compiled From `.lta_compile_constraints()`, or `NULL`.
#' @param min_probability Lower bound on every probability.
#' @return `initial` on the constraints.
#' @noRd
.lta_constrain_start <- function(initial, compiled, min_probability) {
  if (is.null(compiled)) return(initial)
  .lta_constrained_sequence(
    initial, list(initial = initial$initial_probabilities[1L, ],
                  transition = matrix(initial$transition_probabilities[, , 1L],
                                      compiled$n_profiles)),
    compiled, min_probability)
}

#' Refuse `lta()` options that constraints are not combined with
#' @param given A named logical vector: which conflicting options the call uses.
#' @return `NULL`, invisibly, or `latents_bad_argument`.
#' @noRd
.lta_check_constraint_options <- function(given) {
  if (!any(given)) return(invisible(NULL))
  stop(errorCondition(sprintf(paste(
    "`constraints` fixes and equates the initial and transition probabilities",
    "of a homogeneous transition model with one group class; it is not combined",
    "with %s."), paste(names(given)[given], collapse = ", ")),
    class = "latents_bad_argument", call = NULL))
}

#' The initial and transition probabilities that are estimates
#'
#' A probability the constraints fix or determine is a constant of the model,
#' not an estimate on its boundary.
#' @param parameters The fitted parameters (one group class when constrained).
#' @param compiled From `.lta_compile_constraints()`, or `NULL`.
#' @return The estimated probabilities, unnamed.
#' @noRd
.lta_estimated_sequence <- function(parameters, compiled) {
  initial <- parameters$initial_probabilities
  transition <- parameters$transition_probabilities
  if (is.null(compiled)) return(c(initial, transition))
  cells <- compiled$cells[compiled$determined, , drop = FALSE]
  keep_initial <- array(TRUE, dim(initial))
  keep_transition <- array(TRUE, dim(transition))
  first <- cells$parameter == "initial"
  if (any(first)) keep_initial[cbind(1L, cells$category[first])] <- FALSE
  if (any(!first)) {
    keep_transition[cbind(cells$from[!first], cells$category[!first], 1L)] <- FALSE
  }
  c(initial[keep_initial], transition[keep_transition])
}

#' The constrained simplexes' internal names
#' @param compiled From `.lta_compile_constraints()`.
#' @param scale `"natural"` (one name per cell) or `"unconstrained"` (one per
#'   cell that is not its simplex's last).
#' @return Names as `.multilpa_transition_encode()` spells them.
#' @noRd
.lta_constraint_names <- function(compiled, scale = c("natural", "unconstrained")) {
  cells <- compiled$cells
  if (identical(match.arg(scale), "unconstrained")) cells <- cells[!cells$last, , drop = FALSE]
  natural <- identical(match.arg(scale), "natural")
  ifelse(cells$parameter == "initial",
         sprintf("%s[1,%d]", if (natural) "initial_probability" else "initial_logit",
                 cells$category),
         sprintf("%s[1,%d,%d]", if (natural) "transition_probability" else
           "transition_logit", cells$from, cells$category))
}

#' The chart Wald inference uses for the constrained simplexes
#'
#' As `.latents_constraint_chart()`: the free cells' displacements `phi` from
#' the estimate are the coordinates, `p = p_hat + N phi`, and the logits the
#' likelihood is written in follow from `p`.
#' @param x A fitted `multilpa_transitions` model with `transition_constraints`.
#' @param theta_names The names of its unconstrained coordinates.
#' @return The chart of `.latents_simplex_chart()`, its `logit` positions in
#'   `theta_names` and `fixed` (natural names of the cells without an error).
#' @noRd
.lta_constraint_chart <- function(x, theta_names) {
  compiled <- x$transition_constraints
  cells <- compiled$cells
  estimate <- .lta_read_cells(x$initial_probabilities[1L, ],
                              matrix(x$transition_probabilities[, , 1L], x$n_profiles),
                              cells)
  natural_names <- .lta_constraint_names(compiled, "natural")
  positions <- list(natural = seq_len(nrow(cells)),
                    logit = match(.lta_constraint_names(compiled, "unconstrained"),
                                  theta_names),
                    logit_cells = which(!cells$last))
  stopifnot("every constrained logit is a coordinate of the fit" = !anyNA(positions$logit))
  chart <- .latents_simplex_chart(cells, estimate, positions, natural_names)
  chart$fixed <- natural_names[!chart$estimated]
  chart
}

#' The constraints of a transition fit as a tidy table
#' @param x A fitted `multilpa_transitions` model with `transition_constraints`.
#' @return One row per constrained probability: `parameter`, `from`, `to`,
#'   `constraint` (`"fixed"` or `"equal"`), `set`, `value` and `estimate`.
#' @noRd
.lta_constraints_frame <- function(x) {
  table <- x$transition_constraints$table
  estimate <- ifelse(
    table$parameter == "initial",
    x$initial_probabilities[cbind(1L, table$to)],
    x$transition_probabilities[cbind(ifelse(is.na(table$from), 1L, table$from),
                                     table$to, 1L)])
  data.frame(parameter = table$parameter,
             from = ifelse(is.na(table$from), NA_character_,
                           paste0("profile_", table$from)),
             to = paste0("profile_", table$to),
             constraint = ifelse(is.na(table$value), "equal", "fixed"),
             set = table$equal, value = table$value, estimate = unname(estimate),
             stringsAsFactors = FALSE)
}

#' Print a transition fit's count of fixed and equal probabilities
#' @param x A fitted `multilpa_transitions` model.
#' @return `x`, invisibly; prints one line when `x` has constraints.
#' @noRd
.lta_print_constraints <- function(x) {
  table <- x$transition_constraints$table
  if (is.null(table)) return(invisible(x))
  n_sets <- length(unique(stats::na.omit(table$equal)))
  cat(sprintf(paste("Constrained probabilities: %d fixed, %d held equal in %d",
                    "set%s; get_results(x, \"constraints\")\n"),
              sum(!is.na(table$value)), sum(!is.na(table$equal)), n_sets,
              if (n_sets == 1L) "" else "s"))
  invisible(x)
}

#' Is one transition fit's set of constraints a restriction of another's?
#'
#' Both tables are laid out over the same cells (every initial distribution
#' and transition row either constrains) and written as linear systems in the
#' probabilities, the sums of the simplexes included; the alternative's must
#' follow from the null's. Fixing a move at the alternative's value and
#' another besides is a restriction of it; fixing it elsewhere is not.
#' @param null,alternative The `constraints` tables of two fits (`NULL` for
#'   none), as `.lta_arguments()` returns them.
#' @param n_profiles The number of profiles both fits have, or `NULL` when
#'   they differ (only identical tables then nest).
#' @return A single logical: every restriction of the alternative holds in the
#'   null.
#' @noRd
.lta_constraints_nested <- function(null, alternative, n_profiles = NULL) {
  if (is.null(alternative) || identical(null, alternative)) return(TRUE)
  if (is.null(null) || is.null(n_profiles)) return(FALSE)
  rows <- unique(rbind(data.frame(parameter = null$parameter, from = null$from),
                       data.frame(parameter = alternative$parameter, from = alternative$from)))
  rows <- rows[order(rows$parameter != "initial", rows$from), , drop = FALSE]
  systems <- lapply(list(null, alternative), function(table) {
    .latents_constraint_system(.lta_constraint_cells(table, n_profiles, rows))
  })
  first <- systems[[1L]]
  second <- systems[[2L]]
  rank <- qr(first$A)$rank
  stacked <- rbind(cbind(first$A, first$b), cbind(second$A, second$b))
  qr(rbind(first$A, second$A))$rank == rank && qr(stacked)$rank == rank
}
