# Logits a group class does not move, and group classes of clusters.
#
# `lta(n_group_classes = )` gives every group class its own initial and
# transition logits. Two-level transition models often let the class act on
# part of them only (Mplus User's Guide example 10.13: the class shifts the
# intercepts of the initial state and of the transitions, the covariate
# slopes are shared). `lta(constraints = )` takes those equalities as a table
# of logits, one row per logit or set of logits:
#
#   parameter    "initial", "transition" or "destination"
#   from, to     profiles (`NA`: every one)
#   term         a column of the logit design (`NA`: every one)
#   group_class  a group class (`NA`: every one)
#   equal        the name of the equality
#
# Rows naming the same logit under the same `equal` in two or more group
# classes hold it equal across them. A `"destination"` row gives a transition
# covariate one effect on the log odds of each destination against the last
# profile, the same from every origin and in every group class (Mplus
# `c2 ON x` in `%OVERALL%`); in this package's logits, whose reference is
# staying, the effect on the move from k to l is `g_l - g_k`.
#
# Every restriction is linear in the logit coefficients: `c = M f`, `c` the
# coefficients in the covariates' own units and `f` the free ones. The engine
# works on centred and scaled covariates (`.lta_design_chart()`), where the
# admissible set is the image of `M` under the chart's linear map; an
# orthonormal basis `Q` of it is what EM's M-step, the quasi-Newton finish and
# the information are computed in.
#
# With `cluster`, a group class is a class of clusters (Mplus `BETWEEN = cb`):
# every unit of a cluster is in the cluster's class, so the cluster's
# likelihood is `sum_h P(h | w) prod_i L_i(h)` over its units `i`.

#' Is an `lta()` `constraints` table one of logits?
#' @param constraints The caller's table, or `NULL`.
#' @param n_group_classes Number of group classes.
#' @return A single logical: the table holds logits equal (group classes, or a
#'   `"destination"` row), not probabilities of the homogeneous model.
#' @noRd
.lta_logit_constraints <- function(constraints, n_group_classes) {
  if (is.null(constraints)) return(FALSE)
  n_group_classes > 1L ||
    (is.data.frame(constraints) && "parameter" %in% names(constraints) &&
       any(as.character(constraints$parameter) %in% "destination"))
}

#' Refuse a table of logit equalities
#'
#' A table of probabilities given with group classes was a refused argument
#' before logit tables existed, so the condition is of both classes.
#' @param message The message.
#' @return Does not return; raises `latents_bad_constraints`, which here also
#'   inherits from `latents_bad_argument`.
#' @noRd
.lta_logit_constraint_error <- function(message) {
  stop(errorCondition(message, class = c("latents_bad_constraints", "latents_bad_argument"),
                      call = NULL))
}

#' Check a table of logit equalities and expand it to one row per logit
#'
#' @param constraints The caller's table.
#' @param n_profiles,n_classes Numbers of profiles and of group classes.
#' @param initial_terms,transition_terms Columns of the two logit designs.
#' @return A data frame of `parameter`, `from`, `to`, `term`, `group_class`
#'   and `equal`, one row per logit and group class (`"destination"` rows have
#'   `from = NA` and one row per destination but the last). Raises
#'   `latents_bad_constraints`.
#' @noRd
.lta_logit_constraint_table <- function(constraints, n_profiles, n_classes,
                                        initial_terms, transition_terms) {
  usage <- paste(
    "With group classes, `constraints` must be a data frame of logits held",
    "equal across them, one row per logit or set of logits: `parameter`",
    "(\"initial\", \"transition\" or \"destination\"), `equal` (a name), and",
    "optionally `from`, `to`, `term` and `group_class` (`NA`: every one).")
  if (!is.data.frame(constraints) || nrow(constraints) == 0L) {
    .lta_logit_constraint_error(usage)
  }
  columns <- names(constraints)
  unknown <- setdiff(columns, c("parameter", "from", "to", "term", "group_class",
                                "equal", "value"))
  if (!all(c("parameter", "equal") %in% columns) || length(unknown) > 0L) {
    .lta_logit_constraint_error(paste0(usage, if (length(unknown) > 0L) sprintf(
      " It also has %s.", paste(sprintf("`%s`", unknown), collapse = ", "))))
  }
  if ("value" %in% columns && !all(is.na(constraints$value))) {
    .lta_logit_constraint_error(paste(
      "A logit of a model with group classes or a `\"destination\"` row can be",
      "held equal (`equal`), not fixed at a `value`."))
  }
  n_rows <- nrow(constraints)
  column <- function(name) {
    if (name %in% columns) constraints[[name]] else rep(NA, n_rows)
  }
  parameter <- as.character(constraints$parameter)
  equal <- as.character(constraints$equal)
  if (anyNA(parameter) || !all(parameter %in% c("initial", "transition", "destination"))) {
    .lta_logit_constraint_error(
      "`constraints$parameter` must be \"initial\", \"transition\" or \"destination\".")
  }
  if (anyNA(equal)) {
    .lta_logit_constraint_error("Every row of `constraints` needs a name in `equal`.")
  }
  whole <- function(value, most) {
    all(is.na(value)) || is.numeric(value) &&
      all(is.na(value) | (value == floor(value) & value >= 1 & value <= most))
  }
  from <- column("from")
  to <- column("to")
  group_class <- column("group_class")
  term <- as.character(column("term"))
  if (!whole(from, n_profiles) || !whole(to, n_profiles) || !whole(group_class, n_classes)) {
    .lta_logit_constraint_error(sprintf(paste(
      "`constraints$from` and `constraints$to` must hold profile numbers between",
      "1 and %d and `constraints$group_class` group classes between 1 and %d",
      "(`NA`: every one)."), n_profiles, n_classes))
  }
  covariates <- setdiff(transition_terms, "(Intercept)")
  expand <- function(row) {
    kind <- parameter[[row]]
    terms <- if (identical(kind, "initial")) initial_terms else
      if (identical(kind, "transition")) transition_terms else covariates
    if (identical(kind, "destination") && length(covariates) == 0L) {
      .lta_logit_constraint_error(paste(
        "A `\"destination\"` row holds the effect of a transition covariate",
        "equal over the origins; the model has no `transition_covariates`."))
    }
    if (!is.na(term[[row]]) && !term[[row]] %in% terms) {
      .lta_logit_constraint_error(sprintf(
        "`constraints$term` \"%s\" is not a term of the %s logits (%s).", term[[row]],
        if (identical(kind, "initial")) "initial" else "transition",
        paste(sprintf("\"%s\"", terms), collapse = ", ")))
    }
    if (!identical(kind, "transition") && !is.na(from[[row]])) {
      .lta_logit_constraint_error(sprintf(paste(
        "Row %d of `constraints` gives `from` for %s; only a \"transition\" row",
        "has an origin."), row, if (identical(kind, "initial"))
          "an initial logit" else "a \"destination\" effect"))
    }
    if (identical(kind, "destination") &&
        (!is.na(to[[row]]) || !is.na(group_class[[row]]))) {
      .lta_logit_constraint_error(paste(
        "A `\"destination\"` row covers every destination and group class of",
        "its `term`: leave `to` and `group_class` out."))
    }
    if (identical(kind, "initial") && identical(as.numeric(to[[row]]), as.numeric(n_profiles))) {
      .lta_logit_constraint_error(sprintf(paste(
        "The initial logits are against profile %d, which has none; name",
        "another profile in `to`."), n_profiles))
    }
    cells <- if (identical(kind, "transition")) {
      grid <- expand.grid(to = seq_len(n_profiles), from = seq_len(n_profiles))
      grid <- grid[grid$from != grid$to, , drop = FALSE]
      if (!is.na(from[[row]]) && !is.na(to[[row]]) &&
          isTRUE(all.equal(as.numeric(from[[row]]), as.numeric(to[[row]])))) {
        .lta_logit_constraint_error(sprintf(paste(
          "Row %d of `constraints` names staying in profile %d, the reference of",
          "its transition logits; name a move to another profile."), row,
          as.integer(from[[row]])))
      }
      grid[(is.na(from[[row]]) | grid$from == from[[row]]) &
             (is.na(to[[row]]) | grid$to == to[[row]]), , drop = FALSE]
    } else {
      targets <- seq_len(n_profiles - 1L)
      data.frame(to = if (is.na(to[[row]])) targets else as.integer(to[[row]]),
                 from = NA_integer_)
    }
    classes <- if (is.na(group_class[[row]])) seq_len(n_classes) else
      as.integer(group_class[[row]])
    chosen <- if (is.na(term[[row]])) terms else term[[row]]
    expanded <- merge(merge(cells, data.frame(term = chosen, stringsAsFactors = FALSE)),
                      data.frame(group_class = classes))
    data.frame(parameter = kind, from = as.integer(expanded$from),
               to = as.integer(expanded$to), term = expanded$term,
               group_class = as.integer(expanded$group_class), equal = equal[[row]],
               stringsAsFactors = FALSE)
  }
  table <- do.call(rbind, lapply(seq_len(n_rows), expand))
  key <- paste(table$parameter, table$from, table$to, table$term, table$group_class,
               sep = "\r")
  if (anyDuplicated(key)) {
    at <- which(duplicated(key))[[1L]]
    .lta_logit_constraint_error(sprintf(paste(
      "`constraints` names the same logit more than once (%s, term \"%s\",",
      "group class %d)."),
      if (identical(table$parameter[[at]], "initial"))
        sprintf("the initial logit of profile %d", table$to[[at]]) else
        if (identical(table$parameter[[at]], "transition"))
          sprintf("the move from %d to %d", table$from[[at]], table$to[[at]]) else
          sprintf("the destination effect on profile %d", table$to[[at]]),
      table$term[[at]], table$group_class[[at]]))
  }
  # A covariate with a "destination" effect has no logits left to equate.
  additive <- unique(table$term[table$parameter == "destination"])
  if (any(table$parameter == "transition" & table$term %in% additive)) {
    .lta_logit_constraint_error(sprintf(paste(
      "%s has a \"destination\" row, which sets all its transition logits; it",
      "cannot also appear in a \"transition\" row."),
      paste(sprintf("\"%s\"", additive), collapse = ", ")))
  }
  plain <- table$parameter != "destination"
  members <- table(paste(table$parameter, table$from, table$to, table$term,
                         table$equal, sep = "\r")[plain])
  if (any(members < 2L)) {
    .lta_logit_constraint_error(paste(
      "An equality needs the same logit in at least two group classes; a row",
      "that names one group class needs a partner with the same `equal`, and a",
      "model with one group class takes \"destination\" rows only."))
  }
  rownames(table) <- NULL
  table
}

#' The linear map from free logit coefficients to all of them
#'
#' @param table From `.lta_logit_constraint_table()`.
#' @param n_profiles,n_classes Numbers of profiles and of group classes.
#' @param initial_terms,transition_terms Columns of the two logit designs.
#' @return A matrix with one row per logit coefficient, the initial ones
#'   (term, profile, class) then the transition ones (term, destination,
#'   origin, class), as `.lta_pack()` orders them, and one column per free
#'   coefficient.
#' @noRd
.lta_tie_map <- function(table, n_profiles, n_classes, initial_terms, transition_terms) {
  p0 <- length(initial_terms)
  p <- length(transition_terms)
  n_initial <- p0 * (n_profiles - 1L) * n_classes
  n_transition <- p * (n_profiles - 1L) * n_profiles * n_classes
  initial_at <- function(term, to, class) {
    match(term, initial_terms) + p0 * ((to - 1L) + (n_profiles - 1L) * (class - 1L))
  }
  transition_at <- function(term, from, to, class) {
    # Destination index among the profiles other than the origin.
    destination <- to - (to > from)
    n_initial + match(term, transition_terms) +
      p * ((destination - 1L) + (n_profiles - 1L) * ((from - 1L) + n_profiles * (class - 1L)))
  }
  map <- diag(n_initial + n_transition)
  plain <- table[table$parameter != "destination", , drop = FALSE]
  position <- ifelse(plain$parameter == "initial",
                     initial_at(plain$term, plain$to, plain$group_class),
                     transition_at(plain$term, plain$from, plain$to, plain$group_class))
  sets <- split(position, paste(plain$parameter, plain$from, plain$to, plain$term,
                                plain$equal, sep = "\r"))
  # Each set's members read the first member's coefficient; the sets are
  # disjoint, so the rows are replaced independently.
  invisible(lapply(sets, function(members) {
    map[members, ] <<- matrix(map[members[[1L]], ], length(members), ncol(map),
                              byrow = TRUE)
  }))
  additive <- unique(table$term[table$parameter == "destination"])
  extra <- matrix(0, nrow(map), length(additive) * (n_profiles - 1L))
  cells <- expand.grid(to = seq_len(n_profiles), from = seq_len(n_profiles),
                       class = seq_len(n_classes))
  cells <- cells[cells$from != cells$to, , drop = FALSE]
  invisible(lapply(seq_along(additive), function(index) {
    rows <- transition_at(additive[[index]], cells$from, cells$to, cells$class)
    map[rows, ] <<- 0
    offset <- (index - 1L) * (n_profiles - 1L)
    # The effect on the move from k to l is g_l - g_k, with g_K = 0.
    plus <- cells$to < n_profiles
    minus <- cells$from < n_profiles
    extra[cbind(rows[plus], offset + cells$to[plus])] <<- 1
    extra[cbind(rows[minus], offset + cells$from[minus])] <<-
      extra[cbind(rows[minus], offset + cells$from[minus])] - 1
  }))
  map <- cbind(map, extra)
  map[, colSums(abs(map)) > 0, drop = FALSE]
}

#' Compile the logit equalities of a general transition model
#'
#' @param constraints The caller's table.
#' @param spec The model's specification: `n_profiles`, `n_group_classes`,
#'   `designs` (in the covariates' own units), `layout`, `order`, `stayer`.
#' @return A list with `table` (expanded), `supplied` (the caller's table) and
#'   `map` (`.lta_tie_map()`). Raises `latents_bad_constraints`.
#' @noRd
.lta_compile_ties <- function(constraints, spec) {
  initial_terms <- colnames(spec$designs$initial)
  transition_terms <- colnames(spec$designs$transition[[1L]])
  table <- .lta_logit_constraint_table(constraints, spec$n_profiles,
                                       spec$n_group_classes, initial_terms,
                                       transition_terms)
  map <- .lta_tie_map(table, spec$n_profiles, spec$n_group_classes, initial_terms,
                      transition_terms)
  stopifnot("the free logits must determine all of them" =
              qr(map)$rank == ncol(map))
  list(table = table, supplied = constraints, map = map)
}

#' An orthonormal basis of the admissible logits in a design chart
#'
#' @param ties From `.lta_compile_ties()`.
#' @param spec The specification with the designs in the covariates' own units.
#' @param chart From `.lta_design_chart()`, or `NULL` for the own units.
#' @return `ties` with `basis`, a matrix with one row per logit coefficient
#'   and orthonormal columns spanning the admissible coefficients in that
#'   chart.
#' @noRd
.lta_ties_basis <- function(ties, spec, chart = NULL) {
  map <- ties$map
  if (!is.null(chart)) {
    n_theta <- length(.lta_names(spec))
    logits <- n_theta - nrow(map) + seq_len(nrow(map))
    to_chart <- .lta_chart_jacobian(spec, chart, n_theta, "to_chart")
    map <- to_chart[logits, logits, drop = FALSE] %*% map
  }
  ties$basis <- qr.Q(qr(map))[, seq_len(ncol(map)), drop = FALSE]
  ties
}

#' Project logit coefficients onto the admissible set
#' @param parameters A parameter list with `initial` and `transition`.
#' @param ties With `basis`.
#' @return `parameters`, its logits the nearest admissible ones.
#' @noRd
.lta_project_ties <- function(parameters, ties) {
  .lta_place_logits(parameters, ties$basis %*% crossprod(ties$basis, .lta_read_logits(parameters)))
}

#' The logit coefficients of a parameter list as one vector
#' @param parameters A parameter list with `initial` and `transition`.
#' @return The initial then the transition coefficients, as `.lta_pack()`
#'   orders them (first order, no stayers).
#' @noRd
.lta_read_logits <- function(parameters) {
  c(as.vector(parameters$initial), as.vector(parameters$transition))
}

#' Put a vector of logit coefficients back into a parameter list
#' @param parameters A parameter list with `initial` and `transition`.
#' @param values From `.lta_read_logits()`.
#' @return `parameters` with those coefficients; attributes kept.
#' @noRd
.lta_place_logits <- function(parameters, values) {
  n_initial <- length(parameters$initial)
  stopifnot("one value per logit coefficient" =
              length(values) == n_initial + length(parameters$transition))
  parameters$initial[] <- values[seq_len(n_initial)]
  parameters$transition[] <- values[n_initial + seq_len(length(parameters$transition))]
  parameters
}

#' M-step of the initial and transition logits under equalities
#'
#' The expected complete-data log likelihood of the logits is a sum of
#' weighted multinomial log likelihoods, one per group class for the initial
#' state and one per group class and origin for the moves. Under the
#' equalities they share coefficients, so they are maximised together by
#' Newton steps in the basis of the admissible set, each halved until the
#' objective does not fall.
#'
#' @param designs The logit designs, with `ties`.
#' @param expectation The E-step (its `moments`).
#' @param parameters The current parameters (admissible).
#' @param max_newton Most Newton steps.
#' @return `parameters` with updated `initial` and `transition`.
#' @noRd
.lta_tied_logits <- function(designs, expectation, parameters, max_newton = 50L) {
  basis <- designs$ties$basis
  n_profiles <- dim(parameters$transition)[3L]
  n_classes <- dim(parameters$transition)[4L]
  p0 <- ncol(designs$initial)
  p <- ncol(designs$transition[[1L]])
  stacked <- do.call(rbind, designs$transition)
  width0 <- p0 * (n_profiles - 1L)
  width <- p * (n_profiles - 1L)
  n_initial <- width0 * n_classes
  # One block per multinomial: its design, counts (reference last) and the
  # positions of its coefficients.
  blocks <- c(
    lapply(seq_len(n_classes), function(h) {
      counts <- expectation$moments[[h]]$initial
      keep <- rowSums(counts) > 0
      list(design = designs$initial[keep, , drop = FALSE],
           counts = counts[keep, , drop = FALSE],
           at = (h - 1L) * width0 + seq_len(width0))
    }),
    unlist(lapply(seq_len(n_classes), function(h) {
      lapply(seq_len(n_profiles), function(k) {
        others <- setdiff(seq_len(n_profiles), k)
        counts <- do.call(rbind, lapply(expectation$moments[[h]]$pairs, function(pair) {
          matrix(pair[, k, c(others, k)], nrow(pair))
        }))
        keep <- rowSums(counts) > 0
        list(design = stacked[keep, , drop = FALSE],
             counts = counts[keep, , drop = FALSE],
             at = n_initial + ((h - 1L) * n_profiles + (k - 1L)) * width + seq_len(width))
      })
    }), recursive = FALSE))
  blocks <- blocks[vapply(blocks, function(block) nrow(block$design) > 0L, logical(1))]
  n_free <- n_profiles - 1L
  evaluate <- function(coefficients, derivatives = TRUE) {
    value <- 0
    gradient <- numeric(length(coefficients))
    hessian <- matrix(0, length(coefficients), length(coefficients))
    # Sums over the blocks, each filling its own coefficients.
    invisible(lapply(blocks, function(block) {
      log_p <- .multilpa_log_softmax(block$design,
                                     matrix(coefficients[block$at], ncol(block$design)))
      value <<- value + sum(block$counts * log_p)
      if (!derivatives) return(NULL)
      total <- rowSums(block$counts)
      probability <- exp(log_p[, seq_len(n_free), drop = FALSE])
      residual <- block$counts[, seq_len(n_free), drop = FALSE] - total * probability
      gradient[block$at] <<- as.vector(crossprod(block$design, residual))
      size <- ncol(block$design)
      invisible(lapply(seq_len(n_free), function(a) {
        lapply(seq_len(a), function(b) {
          weight <- total * probability[, a] * ((a == b) - probability[, b])
          piece <- crossprod(block$design, block$design * weight)
          rows <- block$at[(a - 1L) * size + seq_len(size)]
          columns <- block$at[(b - 1L) * size + seq_len(size)]
          hessian[rows, columns] <<- piece
          hessian[columns, rows] <<- piece
        })
      }))
      NULL
    }))
    list(value = value, gradient = gradient, hessian = hessian)
  }
  current <- .lta_read_logits(parameters)
  free <- as.vector(crossprod(basis, current))
  state <- evaluate(as.vector(basis %*% free))
  total_count <- sum(vapply(blocks, function(block) sum(block$counts), numeric(1)))
  # A bounded Newton iteration; each pass depends on the last.
  for (step_index in seq_len(max_newton)) {
    reduced_gradient <- as.vector(crossprod(basis, state$gradient))
    if (max(abs(reduced_gradient)) <= 1e-9 * max(1, total_count)) break
    reduced_hessian <- crossprod(basis, state$hessian %*% basis)
    ridge <- 1e-10 * max(1, max(abs(diag(reduced_hessian))))
    direction <- tryCatch(
      solve(reduced_hessian + diag(ridge, nrow(reduced_hessian)), reduced_gradient),
      error = function(condition) reduced_gradient / max(abs(diag(reduced_hessian)), 1))
    scale <- 1
    accepted <- FALSE
    while (scale > 1e-8) {
      candidate <- free + scale * direction
      value <- evaluate(as.vector(basis %*% candidate), derivatives = FALSE)$value
      if (is.finite(value) && value >= state$value) {
        accepted <- TRUE
        break
      }
      scale <- scale / 2
    }
    if (!accepted) break
    gain <- value - state$value
    free <- candidate
    state <- evaluate(as.vector(basis %*% free))
    if (gain <= 1e-12 * max(1, abs(state$value))) break
  }
  .lta_place_logits(parameters, as.vector(basis %*% free))
}

#' Refuse options that cluster-level classes or logit equalities do not take
#'
#' @param what What is refused with them, as the message names it, or `NULL`
#'   when the call does not use it.
#' @param given Named logical: which conflicting options the call uses.
#' @return `NULL`, invisibly; raises `latents_bad_argument`.
#' @noRd
.lta_check_group_options <- function(what, given) {
  if (is.null(what) || !any(given)) return(invisible(NULL))
  stop(errorCondition(sprintf("%s is not combined with %s.", what,
                              paste(names(given)[given], collapse = ", ")),
                      class = "latents_bad_argument", call = NULL))
}

#' Refuse group-class covariates that change within a cluster
#' @param design The group-class design (units by terms), or `NULL`.
#' @param clusters From `.lta_clusters()`.
#' @return `NULL`, invisibly; raises `latents_bad_data`.
#' @noRd
.lta_check_cluster_design <- function(design, clusters) {
  if (is.null(design)) return(invisible(NULL))
  reference <- design[clusters$first[clusters$index], , drop = FALSE]
  varying <- colSums(abs(design - reference) >
                       sqrt(.Machine$double.eps) * pmax(1, abs(reference))) > 0
  if (any(varying)) {
    stop(errorCondition(sprintf(paste(
      "With `cluster`, `group_covariates` describe the cluster, so they must be",
      "the same for all its units; %s changes within clusters."),
      paste(sprintf("`%s`", colnames(design)[varying]), collapse = ", ")),
      class = "latents_bad_data", call = NULL))
  }
  invisible(NULL)
}

#' Record logit equalities and clusters on a fitted transition model
#'
#' @param result The fit from `.lta_result()`.
#' @param ties The compiled equalities with their basis in the covariates'
#'   own units, or `NULL`.
#' @param constraints,cluster The arguments.
#' @return `result` with `ties`, `cluster` and the arguments a refit needs;
#'   the parameters the equalities remove are taken off `n_parameters` and
#'   the criteria.
#' @noRd
.lta_record_group_options <- function(result, ties, constraints, cluster) {
  if (!is.null(cluster)) {
    result$cluster <- cluster
    result$arguments$cluster <- cluster
    result$n_clusters <- result$designs$cluster$n
  }
  if (is.null(ties)) return(result)
  result$ties <- ties
  result$arguments$constraints <- constraints
  result$n_parameters <- as.integer(result$n_parameters - (nrow(ties$map) - ncol(ties$map)))
  result$aic <- -2 * result$log_likelihood + 2 * result$n_parameters
  result$bic <- -2 * result$log_likelihood +
    log(result$n_informative_groups) * result$n_parameters
  result$bic_individual <- -2 * result$log_likelihood +
    log(result$n_informative) * result$n_parameters
  result
}

#' The clusters of a transition model's units
#'
#' @param data The data.
#' @param cluster The cluster column's name.
#' @param groups Prepared units (`index`, `n`).
#' @return A list with `name`, `index` (each unit's cluster, 1..C), `ids`,
#'   `n`, `sizes`, `first` (a unit of each cluster) and `weight` (one over
#'   the size of each unit's cluster, so that sums over units count each
#'   cluster once). Raises `latents_bad_argument` and `latents_bad_data`.
#' @noRd
.lta_clusters <- function(data, cluster, groups) {
  .latents_require(
    "`cluster` must be NULL or a single column name" =
      is.character(cluster) && length(cluster) == 1L && !is.na(cluster))
  if (!cluster %in% names(data)) {
    stop(errorCondition(sprintf("`cluster` column `%s` is not in `data`.", cluster),
                        class = "latents_bad_data", call = NULL))
  }
  values <- data[[cluster]]
  if (anyNA(values)) {
    stop(errorCondition(sprintf("`cluster` column `%s` has missing values.", cluster),
                        class = "latents_bad_data", call = NULL))
  }
  first_row <- match(seq_len(groups$n), groups$index)
  if (any(as.character(values) != as.character(values[first_row[groups$index]]))) {
    stop(errorCondition(sprintf(paste(
      "`cluster` column `%s` changes within a unit; every occasion of a unit",
      "must be in the same cluster."), cluster),
      class = "latents_bad_data", call = NULL))
  }
  of_unit <- values[first_row]
  ids <- unique(of_unit)
  index <- match(of_unit, ids)
  sizes <- tabulate(index, length(ids))
  list(name = cluster, index = index, ids = ids, n = length(ids), sizes = sizes,
       first = match(seq_along(ids), index), weight = 1 / sizes[index])
}

#' Group-class posteriors of clusters
#'
#' @param scores Units by group classes: each unit's log likelihood in each
#'   class.
#' @param log_prior Units by group classes log class probabilities, constant
#'   within a cluster.
#' @param cluster From `.lta_clusters()`.
#' @return A list with `log_likelihood` (one per cluster) and `posteriors`
#'   (clusters by group classes).
#' @noRd
.lta_cluster_posteriors <- function(scores, log_prior, cluster) {
  weighted <- rowsum(scores, cluster$index, reorder = TRUE) +
    log_prior[cluster$first, , drop = FALSE]
  posteriors <- exp(weighted - .multilpa_row_max(weighted))
  list(log_likelihood = .multilpa_log_sum_exp(weighted),
       posteriors = posteriors / rowSums(posteriors))
}

#' Refuse a verb that does not handle cluster-level group classes
#' @param fit A transition fit.
#' @param verb The verb, as the user calls it.
#' @param class The condition's class.
#' @return `NULL`, invisibly; raises a condition of `class`, which also
#'   inherits from `latents_bad_argument`.
#' @noRd
.lta_refuse_clustered <- function(fit, verb, class) {
  if (is.null(fit$designs$cluster)) return(invisible(NULL))
  stop(errorCondition(sprintf(paste(
    "%s does not handle a transition model whose group classes are classes of",
    "clusters (`cluster = \"%s\"`)."), verb, fit$designs$cluster$name),
    class = c(class, "latents_bad_argument"), call = NULL))
}

#' The logit equalities of a general transition fit as a tidy table
#' @param fit A `multilpa_lta` fit with `constraints`.
#' @return One row per logit held equal and group class: `parameter`, `from`,
#'   `to`, `term`, `group_class`, `set` and `estimate` (the coefficient; for a
#'   `"destination"` row the effect on the log odds of `to` against the last
#'   profile).
#' @noRd
.lta_ties_frame <- function(fit) {
  table <- fit$ties$table
  profiles <- paste0("profile_", seq_len(fit$n_profiles))
  classes <- names(fit$group_probabilities)
  transition_terms <- colnames(fit$designs$transition[[1L]])
  estimate <- vapply(seq_len(nrow(table)), function(row) {
    term <- table$term[[row]]
    class <- table$group_class[[row]]
    to <- table$to[[row]]
    if (identical(table$parameter[[row]], "initial")) {
      return(fit$initial_coefficients[match(term, colnames(fit$designs$initial)), to, class])
    }
    # A destination effect g_l is minus the effect on the move from l to the
    # last profile, whose own effect is zero.
    if (identical(table$parameter[[row]], "destination")) {
      return(-fit$transition_coefficients[match(term, transition_terms),
                                          fit$n_profiles - 1L, to, class])
    }
    from <- table$from[[row]]
    fit$transition_coefficients[match(term, transition_terms), to - (to > from), from, class]
  }, numeric(1))
  data.frame(parameter = table$parameter,
             from = ifelse(is.na(table$from), NA_character_, profiles[table$from]),
             to = profiles[table$to], term = table$term,
             group_class = classes[table$group_class], set = table$equal,
             estimate = unname(estimate), stringsAsFactors = FALSE)
}

#' Estimation-scale covariance under logit equalities or clusters
#'
#' `.lta_inference()` for a fit whose logits are held equal, whose group
#' classes are classes of clusters, or both. The steps are those of
#' `.lta_inference()`, with two changes. Under equalities the coordinates
#' are the free ones: `phi = B psi`, `B` the identity on the measurement and
#' class coordinates and the basis of the admissible logits on the rest, so
#' the scores are `S B`, the information `B' I B`, and the covariance of all
#' coefficients `B V B'` (singular: logits held equal have one standard error
#' and correlation one). With clusters the independent units are the
#' clusters, whose scores are the sums of their units'.
#'
#' @param fit A `multilpa_lta` fit with `ties` or clusters.
#' @param theta Its named estimates.
#' @param identified Which coordinates are identified.
#' @param vcov_type,step As for `.lta_inference()`.
#' @return As `.lta_inference()`; `group_scores` has one row per cluster when
#'   there are clusters, and `information` is the pseudo-inverse of `vcov`
#'   under equalities.
#' @noRd
.lta_group_inference <- function(fit, theta, identified, vcov_type, step) {
  used <- .lta_used_rows(fit$layout, fit$x, fit$codes, fit$extra_data,
                         unname(fit$sampling_weights))
  chart <- .lta_design_chart(fit$designs, fit$layout, used)
  internal <- fit
  internal$designs <- .lta_chart_designs(fit$designs, chart)
  n_theta <- length(theta)
  basis <- diag(n_theta)
  if (!is.null(fit$ties)) {
    in_chart <- .lta_ties_basis(fit$ties, fit, chart)
    internal$designs$ties <- in_chart
    logits <- n_theta - nrow(in_chart$basis) + seq_len(nrow(in_chart$basis))
    basis <- cbind(basis[, -logits, drop = FALSE],
                   rbind(matrix(0, n_theta - length(logits), ncol(in_chart$basis)),
                         in_chart$basis))
  }
  # A free coordinate is identified when every coefficient it moves is.
  free_identified <- colSums(abs(basis[!identified, , drop = FALSE]) > 0) == 0
  basis <- basis[, free_identified, drop = FALSE]
  phi <- .lta_pack(.lta_map_coefficients(.lta_parameters(fit), chart, "to_chart"),
                   fit$variance_model, fit$extra_data)
  cluster <- fit$designs$cluster
  unit_scores <- function(point) {
    scores <- .lta_group_scores(point, internal)
    if (is.null(cluster)) scores else rowsum(scores, cluster$index, reorder = TRUE)
  }
  all_scores <- unit_scores(phi)
  observed <- .multilpa_inference_groups(fit, observed_only = TRUE)
  independent <- if (is.null(cluster)) observed else
    seq_len(cluster$n) %in% cluster$index[observed]
  n_units <- if (is.null(cluster)) sum(.multilpa_inference_groups(fit)) else sum(independent)
  if (vcov_type != "observed") {
    .multilpa_require_clusters(sum(independent), ncol(basis),
                               "A robust or OPG transition covariance")
  }
  free_scores <- all_scores %*% basis
  parameter_scale <- 1 / sqrt(colSums(free_scores^2))
  parameter_scale[!is.finite(parameter_scale) | parameter_scale <= 0] <- 1
  # The step of a free coordinate is capped by the smallest scale among the
  # coefficients it moves, as `.lta_inference()` caps each coefficient's.
  coefficient_scale <- .lta_inference_scales(fit)
  derivative_scale <- pmin(parameter_scale, vapply(seq_len(ncol(basis)), function(j) {
    min(coefficient_scale[abs(basis[, j]) > 0])
  }, numeric(1)))
  scaled_scores <- sweep(free_scores, 2L, parameter_scale, "*")
  total <- function(displacement) {
    point <- phi + as.vector(basis %*% (displacement * parameter_scale))
    as.vector(colSums(.lta_group_scores(point, internal)) %*% basis) * parameter_scale
  }
  scaled_information <- .inference_score_information(
    total, numeric(ncol(basis)), step, scheme = "five_point", h_rule = "scaled",
    scale = derivative_scale / parameter_scale)
  inverse <- .inference_invert(scaled_information, "min_le_eps_max")
  meat <- crossprod(scaled_scores)
  if (vcov_type != "observed") {
    .inference_require_rank(scaled_scores[independent, , drop = FALSE],
                            "Too few groups for a robust or OPG covariance.")
  }
  scaled_covariance <- switch(vcov_type, observed = inverse,
                              robust = .inference_sandwich(inverse, meat, n_units),
                              opg = chol2inv(chol(meat)))
  free_covariance <- scaled_covariance * tcrossprod(parameter_scale)
  free_information <- scaled_information / tcrossprod(parameter_scale)
  to_raw <- .lta_chart_jacobian(fit, chart, n_theta, "to_raw")
  to_chart <- .lta_chart_jacobian(fit, chart, n_theta, "to_chart")
  lift <- (to_raw %*% basis)[identified, , drop = FALSE]
  lower <- crossprod(to_chart, basis)[identified, , drop = FALSE]
  covariance <- information <- matrix(NA_real_, n_theta, n_theta)
  covariance[identified, identified] <- lift %*% free_covariance %*% t(lift)
  information[identified, identified] <- lower %*% free_information %*% t(lower)
  scores <- all_scores %*% to_chart
  dimnames(information) <- dimnames(covariance) <- list(names(theta), names(theta))
  colnames(scores) <- names(theta)
  list(theta = theta, vcov = covariance, information = information,
       group_scores = scores, gradient = colSums(scores), vcov_type = vcov_type,
       identified = stats::setNames(identified, names(theta)))
}

#' Are the clusters of `data` those the fit was estimated on?
#' @param fit A `multilpa_lta` fit.
#' @param data The data offered as the fit's.
#' @param groups Its prepared units.
#' @return A single logical; `TRUE` for a fit without clusters.
#' @noRd
.lta_same_clusters <- function(fit, data, groups) {
  if (is.null(fit$designs$cluster)) return(TRUE)
  offered <- tryCatch(.lta_clusters(data, fit$designs$cluster$name, groups),
                      latents_bad_data = function(condition) NULL)
  !is.null(offered) && identical(offered$index, fit$designs$cluster$index)
}

#' Do the null's logit equalities imply the alternative's?
#'
#' @param null,alternative Two transition fits.
#' @return A single logical: the alternative holds no logits equal, or both
#'   do over the same logits and every coefficient vector the null admits the
#'   alternative admits too.
#' @noRd
.lta_ties_nested <- function(null, alternative) {
  if (is.null(alternative$ties)) return(TRUE)
  if (is.null(null$ties) || nrow(null$ties$map) != nrow(alternative$ties$map)) {
    return(FALSE)
  }
  qr(cbind(alternative$ties$map, null$ties$map))$rank == ncol(alternative$ties$map)
}
