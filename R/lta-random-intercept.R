# Random-intercept latent transition analysis (Muthen & Asparouhov, 2022).
#
# A latent transition model reads every stable difference between persons as
# a difference of state, which overstates staying. Here each person carries
# one standard normal intercept eta that shifts the linear predictor of every
# indicator at every occasion,
#
#   linear[s, d] = b[s, d] + lambda[d] eta_i,
#
# the logit of a binary indicator, the slope of an ordinal one's
# adjacent-category logits, the log mean of a count, the mean of a continuous
# one. The states and their transitions then describe what changes within a
# person. With every loading at zero the model is the latent transition model
# without the intercept.
#
# The likelihood given eta is that of a hidden Markov chain, summed by the
# forward recursion the other transition models use; eta is integrated out
# by the adaptive quadrature of R/quadrature.R. Estimation is quasi-Newton on
# the quadrature sum with its exact gradient, the nodes re-centred between
# rounds, and a Newton finish on the observed information.

#' The indicators of a random-intercept transition model
#'
#' Every indicator has the linear predictor `b[s, d] + lambda[d] * eta` in
#' profile `s`. A binary indicator takes it as the logit of its second
#' category; an ordinal one as the slope of an adjacent-category logit with
#' category intercepts shared by the profiles, the last profile's `b` fixed
#' at zero (the model of the ordinal indicators elsewhere in the package); a
#' count as the log of a Poisson mean; a continuous one as the mean of a
#' normal with a residual variance per profile or one for all.
#'
#' @param items Indicator names.
#' @param family One of `"binary"`, `"ordinal"`, `"count"`, `"continuous"`
#'   per indicator.
#' @param n_categories Number of categories of each indicator (2 for binary,
#'   `NA` for counts and continuous ones).
#' @param variance_model `"varying"` (a residual variance per profile) or
#'   `"equal"` (one per indicator), for the continuous indicators.
#' @param min_variance Lower bound of those variances, as in the model
#'   without the intercept: a variance is the bound plus the exponential of
#'   its parameter, so that a profile on one tied value of an indicator has a
#'   bounded likelihood.
#' @param initial_terms,transition_terms Names of the columns of the designs
#'   of the initial and of the transition logits: `"(Intercept)"`, or one
#'   `"occasion_t"` per move, followed by the covariates.
#' @param mover_stayer Whether a class of units that never change profile is
#'   added, with its own initial distribution.
#' @param order The order of the chain: with 2 the moves after the first have
#'   a logit per pair of the two profiles before and destination.
#' @return A list with the arguments and the positions of the indicators
#'   that are `tabled` (every family but continuous: their likelihood needs a
#'   term per pattern-node pair), `gaussian` and `ordinal`.
#' @noRd
.lta_ri_spec <- function(items, family = rep("binary", length(items)),
                         n_categories = NULL, variance_model = "varying",
                         min_variance = 0, initial_terms = "(Intercept)",
                         transition_terms = "(Intercept)", mover_stayer = FALSE,
                         order = 1L) {
  stopifnot(
    "`initial_terms` and `transition_terms` must name at least one column each" =
      is.character(initial_terms) && length(initial_terms) >= 1L &&
      is.character(transition_terms) && length(transition_terms) >= 1L,
    "`items` must name the indicators" = is.character(items) && length(items) >= 1L,
    "`family` must give a known family per indicator" =
      length(family) == length(items) &&
      all(family %in% c("binary", "ordinal", "count", "continuous")),
    "`variance_model` must be \"varying\" or \"equal\"" =
      identical(variance_model, "varying") || identical(variance_model, "equal"),
    "`min_variance` must be a single number, zero or above" =
      is.numeric(min_variance) && length(min_variance) == 1L &&
      is.finite(min_variance) && min_variance >= 0)
  n_categories <- as.integer(n_categories %||%
                               ifelse(family == "binary", 2L, NA_integer_))
  stopifnot("`n_categories` must give at least two categories for a binary or ordinal indicator" =
              length(n_categories) == length(items) &&
              all(n_categories[family %in% c("binary", "ordinal")] >= 2L))
  list(items = items, family = family, n_categories = n_categories,
       variance_model = variance_model, min_variance = min_variance,
       initial_terms = initial_terms, transition_terms = transition_terms,
       mover_stayer = isTRUE(mover_stayer), order = as.integer(order),
       n_items = length(items),
       tabled = which(family != "continuous"),
       gaussian = which(family == "continuous"),
       ordinal = which(family == "ordinal"))
}

#' A specification from what a caller has: itself, item names, or a count
#' @param x A specification, a character vector of binary indicators, or
#'   their number.
#' @return A specification; binary indicators when `x` is not one.
#' @noRd
.lta_ri_as_spec <- function(x) {
  if (is.list(x)) return(x)
  .lta_ri_spec(if (is.character(x)) x else sprintf("u%d", seq_len(x)))
}

#' Reduce the persons to their distinct response patterns
#'
#' Persons with the same responses at the same occasions have the same
#' likelihood, so the model is evaluated once per pattern and weighted by the
#' number of persons who show it. Continuous indicators rarely repeat, and a
#' pattern is then one person.
#'
#' @param values Rows-by-items matrix: category codes from 1 for binary and
#'   ordinal indicators, the value for counts and continuous ones, `NA` when
#'   missing.
#' @param layout Sequence layout from `.multilpa_sequence_layout()`.
#' @param spec Result of `.lta_ri_spec()`; binary indicators when `NULL`.
#' @param unit_weights `NULL`, or one sampling weight per person.
#' @param chain `NULL` (one initial distribution and one transition matrix),
#'   or the designs of the initial and transition logits by person, from
#'   `.lta_ri_chain_design()`. Persons who differ in a covariate are different
#'   patterns.
#' @param extension `NULL`, or the designs by person of a model with options
#'   (`.lta_rix_designs()`): the covariates of the direct effects per occasion
#'   and the design of the group-class logits. Persons who differ in one are
#'   different patterns; the result holds them by pattern in `extension`.
#' @return A list with one entry per occasion, patterns by items, in `scored`
#'   (the statistic the linear predictor multiplies: the code less one, or
#'   the value; 0 where missing), `observed` (1 where the item is observed)
#'   and `squared` (the squared values of the continuous indicators); `codes`
#'   (per occasion, the ordinal indicators' codes, 0 where missing);
#'   `constant` (per pattern, the part of the log likelihood that involves no
#'   parameter); `complete` (per occasion, whether every pattern observes
#'   every tabled item); `within` (patterns by occasions); `weights` (persons
#'   per pattern, or the sum of their sampling weights); `square_weights`
#'   (the sum of their squared weights, which the sandwich needs); `pattern_of_group`; `spec`; and the counts `n_units`,
#'   `n_occasions`, `n_items`; `chain`, the designs by pattern (`NULL` when
#'   `chain` is).
#' @noRd
.lta_ri_design <- function(values, layout, spec = NULL, unit_weights = NULL,
                           chain = NULL, extension = NULL) {
  spec <- .lta_ri_as_spec(spec %||% ncol(values))
  coded <- spec$family %in% c("binary", "ordinal")
  stopifnot(
    "`values` must be a numeric matrix with a column per indicator" =
      is.matrix(values) && is.numeric(values) && ncol(values) == spec$n_items,
    "`values` must hold category codes from 1 for binary and ordinal indicators" =
      all(vapply(which(coded), function(item) {
        all(values[, item] %in% c(seq_len(spec$n_categories[item]), NA))
      }, logical(1))),
    "`layout` must be a sequence layout" = is.list(layout) && is.matrix(layout$slot),
    "`unit_weights` must give one weight per person" = is.null(unit_weights) ||
      (is.numeric(unit_weights) && length(unit_weights) == nrow(layout$slot)))
  occasions <- seq_len(layout$n_occasions)
  cells <- lapply(occasions, function(occasion) {
    values[layout$slot[, occasion], , drop = FALSE]
  })
  # A pattern is the responses and the occasions inside the person's span: a
  # missing response there differs from an occasion after the person's last.
  covariates <- if (!is.null(chain)) {
    c(if (!chain$initial_shared) list(chain$initial),
      if (!chain$transition_shared) c(chain$transition, chain$second))
  }
  covariates <- c(covariates, extension$direct,
                  if (!is.null(extension$group)) list(extension$group))
  pattern_of_group <- .lta_distinct_rows(c(
    as.data.frame(do.call(cbind, cells)), as.data.frame(layout$within),
    if (length(covariates) > 0L) as.data.frame(unname(do.call(cbind, covariates)))))
  first <- match(seq_len(max(pattern_of_group)), pattern_of_group)
  if (!is.null(chain)) {
    chain$initial <- chain$initial[first, , drop = FALSE]
    chain$transition <- lapply(chain$transition, function(block) {
      block[first, , drop = FALSE]
    })
    chain$second <- if (!is.null(chain$second)) lapply(chain$second, function(block) {
      block[first, , drop = FALSE]
    })
  }
  cells <- lapply(cells, function(block) block[first, , drop = FALSE])
  observed <- lapply(cells, function(block) 1 * !is.na(block))
  shift <- matrix(as.numeric(coded), length(first), spec$n_items, byrow = TRUE)
  scored <- lapply(cells, function(block) {
    ifelse(is.na(block), 0, block - shift)
  })
  counted <- spec$family == "count"
  # Persons with the same pattern share its likelihood whatever their
  # weights: the pattern carries the sum of the weights, and of their squares.
  summed <- function(weights) {
    as.vector(rowsum(weights, pattern_of_group, reorder = TRUE))
  }
  list(scored = scored, observed = observed,
       squared = lapply(scored, function(block) {
         sweep(block^2, 2L, as.numeric(spec$family == "continuous"), "*")
       }),
       codes = lapply(cells, function(block) {
         ifelse(is.na(block[, spec$ordinal, drop = FALSE]), 0L,
                block[, spec$ordinal, drop = FALSE])
       }),
       constant = -Reduce(`+`, lapply(scored, function(block) {
         rowSums(lgamma(block[, counted, drop = FALSE] + 1))
       })),
       complete = vapply(observed, function(block) {
         all(block[, spec$tabled] == 1)
       }, logical(1)),
       within = layout$within[first, , drop = FALSE],
       weights = summed(unit_weights %||% rep(1, length(pattern_of_group))),
       square_weights = summed((unit_weights %||% rep(1, length(pattern_of_group)))^2),
       pattern_of_group = pattern_of_group, spec = spec, n_units = length(first),
       n_occasions = layout$n_occasions, n_items = spec$n_items, chain = chain,
       extension = .lta_rix_take(extension, first))
}

#' The designs of the initial and transition logits of a random-intercept model
#'
#' The designs of the model without the intercept (`.lta_designs()`): an
#' intercept, or one per move, and the covariates read at each person's
#' first occasion (initial) and at the destination occasion (transitions).
#'
#' @param designs Result of `.lta_designs()`.
#' @return A list with `initial` (persons by columns), `transition` (per
#'   move, persons by columns), and whether each is `shared` by all persons:
#'   it then holds no covariate.
#' @noRd
.lta_ri_chain_design <- function(designs) {
  stopifnot("`designs` must hold an initial and a transition design" =
              is.matrix(designs$initial) && is.list(designs$transition))
  intercept <- function(terms) terms == "(Intercept)" | grepl("^occasion_[0-9]+$", terms)
  list(initial = designs$initial, transition = designs$transition,
       initial_shared = all(intercept(colnames(designs$initial))),
       transition_shared = all(intercept(colnames(designs$transition[[1L]]))))
}

#' Initial and transition probabilities of every pattern
#'
#' Every initial distribution is a multinomial logit against the last
#' profile and every row of a transition matrix one against staying, with
#' logits linear in the design columns.
#'
#' @param parameters Unpacked parameters.
#' @param chain The designs by pattern, from `.lta_ri_design()`.
#' @return A list with `initial` (patterns by profiles, or one row when
#'   shared) and `transition`: per move, a profiles-by-profiles matrix when
#'   shared, otherwise patterns by cells, the cell of origin `o` and
#'   destination `d` in column `(d - 1) * n_profiles + o`.
#' @noRd
.lta_ri_chain <- function(parameters, chain) {
  n_profiles <- nrow(parameters$intercepts)
  profiles <- seq_len(n_profiles)
  origin <- rep(profiles, times = n_profiles)
  destination <- rep(profiles, each = n_profiles)
  free <- which(origin != destination)
  # In the order of the packed logits: by origin, then destination.
  free <- free[order(origin[free], destination[free])]
  softmax <- function(logits, group) {
    by_group <- function(values, summary) {
      matrix(vapply(seq_len(max(group)), function(index) {
        summary(values[, group == index, drop = FALSE])
      }, numeric(nrow(values))), nrow(values))
    }
    raised <- exp(logits - by_group(logits, .multilpa_row_max)[, group, drop = FALSE])
    raised / by_group(raised, rowSums)[, group, drop = FALSE]
  }
  rows <- function(block, shared) if (shared) block[1L, , drop = FALSE] else block
  initial <- softmax(cbind(rows(chain$initial, chain$initial_shared) %*%
                             parameters$initial_coefficients, 0),
                     rep(1L, n_profiles))
  transition <- lapply(chain$transition, function(block) {
    block <- rows(block, chain$transition_shared)
    logits <- matrix(0, nrow(block), n_profiles * n_profiles)
    logits[, free] <- block %*% parameters$transition_coefficients
    cells <- softmax(logits, origin)
    if (chain$transition_shared) matrix(cells, n_profiles, n_profiles) else cells
  })
  list(initial = initial, transition = transition)
}

#' Initial and transition probabilities averaged over the persons
#'
#' @param parameters Unpacked parameters.
#' @param chain The designs by pattern.
#' @param weights Persons per pattern, or the sum of their sampling weights.
#' @param within Patterns by occasions: whether the occasion is in the span.
#' @return A list with `initial` (one per profile, over all persons),
#'   `transition` (per move, profiles by profiles, over the persons who make
#'   the move; `NA` when none does) and `pooled` (those matrices averaged
#'   with the numbers of persons who make each move).
#' @noRd
.lta_ri_chain_average <- function(parameters, chain, weights, within) {
  n_profiles <- nrow(parameters$intercepts)
  probabilities <- .lta_ri_chain(parameters, chain)
  n_units <- length(weights)
  initial <- matrix(probabilities$initial, n_units, n_profiles,
                    byrow = nrow(probabilities$initial) == 1L)
  movers <- lapply(seq_along(probabilities$transition), function(move) {
    weights * within[, move + 1L]
  })
  transition <- Map(function(cells, weight) {
    if (ncol(cells) == n_profiles) return(cells)
    matrix(colSums(weight * cells) / sum(weight), n_profiles, n_profiles)
  }, probabilities$transition, movers)
  made <- vapply(movers, sum, numeric(1))
  list(initial = colSums(weights * initial) / sum(weights), transition = transition,
       pooled = Reduce(`+`, Map(`*`, transition[made > 0], made[made > 0])) / sum(made))
}

#' Forward and backward messages of chains whose transitions change
#'
#' The scaled recursion of `.latents_scaled_forward_backward()` with a
#' transition matrix per move, shared by the rows or one per row.
#'
#' @param emission Per occasion, rows by profiles: log densities with the
#'   row maximum removed.
#' @param within Rows by occasions: whether the occasion is inside the span.
#' @param initial Rows by profiles: initial probabilities.
#' @param transition Per move, a profiles-by-profiles matrix or rows by
#'   cells, as `.lta_ri_chain()` lays them out.
#' @param step `NULL`, or a function of the state (rows by profiles), a move
#'   of `transition` and whether the recursion runs forward, returning the
#'   state a move later or earlier: a chain whose moves are not laid out as
#'   above (the pairs of a second-order chain with designs) brings its own.
#' @param dense With `step`, a function of a move returning its rows by
#'   states by states array of probabilities, for the recursion in logs.
#' @return A list with the log messages `alpha` and `beta` per occasion and
#'   `log_scaled`, each row's log likelihood.
#' @noRd
.lta_ri_recursion <- function(emission, within, initial, transition, step = NULL,
                              dense = NULL) {
  n_rows <- nrow(initial)
  n_profiles <- ncol(initial)
  profiles <- seq_len(n_profiles)
  later <- seq_along(emission)[-1L]
  density <- lapply(emission, exp)
  # The state a move later (forward) or earlier (backward).
  step <- step %||% function(state, move, forward) {
    if (ncol(move) == n_profiles) {
      return(if (forward) state %*% move else state %*% t(move))
    }
    matrix(vapply(profiles, function(index) {
      cells <- if (forward) (index - 1L) * n_profiles + profiles else
        (profiles - 1L) * n_profiles + index
      rowSums(state * move[, cells, drop = FALSE])
    }, numeric(n_rows)), n_rows, n_profiles)
  }
  first <- initial * density[[1L]]
  forward <- Reduce(function(previous, occasion) {
    inside <- within[, occasion]
    updated <- step(previous$state, transition[[occasion - 1L]], TRUE) *
      density[[occasion]]
    normaliser <- rowSums(updated)
    normaliser[!inside] <- 1
    updated <- updated / normaliser
    updated[!inside, ] <- previous$state[!inside, , drop = FALSE]
    list(state = updated, normaliser = normaliser)
  }, later, init = list(state = first / rowSums(first), normaliser = rowSums(first)),
  accumulate = TRUE)
  backward <- Reduce(function(occasion, following) {
    updated <- step(following * density[[occasion]], transition[[occasion - 1L]],
                    FALSE) / forward[[occasion]]$normaliser
    outside <- !within[, occasion]
    updated[outside, ] <- following[outside, , drop = FALSE]
    updated
  }, later, init = matrix(1, n_rows, n_profiles), right = TRUE, accumulate = TRUE)
  log_scale <- lapply(forward, function(message) log(message$normaliser))
  finite <- all(vapply(c(lapply(forward, `[[`, "state"), backward, log_scale),
                       function(values) all(is.finite(values)), logical(1)))
  if (!finite) {
    # Probabilities too small for the scaled messages: the recursion in logs.
    log_cells <- lapply(transition, function(move) {
      if (!is.null(dense)) return(log(dense(move)))
      cells <- if (ncol(move) == n_profiles) {
        matrix(as.vector(move), n_rows, n_profiles * n_profiles, byrow = TRUE)
      } else move
      array(log(cells), c(n_rows, n_profiles, n_profiles))
    })
    return(.latents_forward_backward(
      emission, list(slot = matrix(NA_integer_, n_rows, 1L), within = within,
                     n_occasions = length(emission)), log(initial), log_cells))
  }
  prefix <- Reduce(`+`, log_scale, accumulate = TRUE)
  suffix <- Reduce(`+`, log_scale[-1L], init = numeric(n_rows), right = TRUE,
                   accumulate = TRUE)
  list(alpha = Map(function(message, offset) log(message$state) + offset, forward,
                   prefix),
       beta = Map(function(message, offset) log(message) + offset, backward, suffix),
       log_scaled = Reduce(`+`, log_scale))
}

#' Forward and backward messages of a second-order chain
#'
#' The chain is first order on the pairs of the profile before and the
#' current one (the pair of `i` and `j` at position `(i - 1) * n_profiles +
#' j`): a move from the pair (`i`, `j`) goes to a pair (`j`, `l`). At the
#' first occasion the profile before does not exist; the initial probability
#' of a profile is spread evenly over it, and the first move, which is first
#' order, does not read it.
#'
#' @param emission Per occasion, rows by profiles: log densities with the
#'   row maximum removed.
#' @param within Rows by occasions: whether the occasion is inside the span.
#' @param initial One initial probability per profile.
#' @param first Profiles by profiles: the probabilities of the first move.
#' @param second Pairs by profiles: the probabilities of the later moves.
#' @return As `.lta_ri_recursion()`, the messages by pair.
#' @noRd
.lta_ri_pair_recursion <- function(emission, within, initial, first, second) {
  n_profiles <- length(initial)
  n_pairs <- n_profiles * n_profiles
  pairs <- seq_len(n_pairs)
  current <- rep(seq_len(n_profiles), times = n_profiles)
  stopifnot(
    "`first` must be a square matrix over the profiles" =
      is.matrix(first) && all(dim(first) == n_profiles),
    "`second` must have a row per pair of profiles and a column per profile" =
      is.matrix(second) && nrow(second) == n_pairs && ncol(second) == n_profiles)
  # Pairs by pairs: from (i, j) to (j, l) with the probability of `l`.
  between_pairs <- function(by_pair) {
    out <- matrix(0, n_pairs, n_pairs)
    out[cbind(rep(pairs, times = n_profiles),
              (rep(current, times = n_profiles) - 1L) * n_profiles +
                rep(seq_len(n_profiles), each = n_pairs))] <- as.vector(by_pair)
    out
  }
  .lta_ri_recursion(
    lapply(emission, function(block) block[, current, drop = FALSE]), within,
    matrix(initial[current] / n_profiles, nrow(emission[[1L]]), n_pairs, byrow = TRUE),
    c(list(between_pairs(first[current, , drop = FALSE])),
      rep(list(between_pairs(second)), length(emission) - 2L)))
}

#' Number the distinct rows of a set of columns
#'
#' Each column's values are first numbered by `match()`, which compares the
#' values themselves, and the rows are then keyed by those whole numbers. A
#' key pasted from the values' text made one row of two: 1.2 beside 3 and 1
#' beside 2.3 both read "1.2.3", and numbers that differ past the fifteenth
#' digit print alike.
#'
#' @param columns A list (or data frame) of equally long vectors.
#' @param n Number of rows, needed when there is no column.
#' @return One integer per row, numbering the distinct rows in the order
#'   they first appear; `NA` is a value like any other.
#' @noRd
.lta_distinct_rows <- function(columns, n = length(columns[[1L]])) {
  if (length(columns) == 0L) return(rep(1L, n))
  codes <- lapply(unname(as.list(columns)), function(column) {
    match(column, unique(column))
  })
  key <- do.call(paste, c(codes, sep = "."))
  match(key, unique(key))
}

#' Positions of each block in the packed vector
#' @param n_profiles Number of profiles.
#' @param spec Result of `.lta_ri_spec()`, the item names, or their number.
#' @return A list of integer vectors: `intercepts`, `loadings`, `initial`,
#'   `transition`, `category` (the ordinal indicators' category intercepts)
#'   and `variance` (the log residual variances). The initial and transition
#'   logits are stored a design column at a time: `n_initial_terms` and
#'   `n_transition_terms` count the columns. `free_moves`, the
#'   column-major cells of the transition matrix that the transition logits
#'   fill; `intercept_cells`, the (profile, item) cells the intercepts fill,
#'   by profile and then item; `category_of`, the positions per indicator;
#'   `variance_index`, profiles by items, the position of each cell's log
#'   variance; and `n`, the number of parameters.
#' @noRd
.lta_ri_blocks <- function(n_profiles, spec) {
  spec <- .lta_ri_as_spec(spec)
  if (!is.null(spec$extension)) return(.lta_rix_blocks(n_profiles, spec))
  n_items <- spec$n_items
  profiles <- seq_len(n_profiles)
  cells <- cbind(rep(profiles, each = n_items), rep(seq_len(n_items), times = n_profiles))
  # An ordinal indicator's last profile is its reference.
  free <- !(spec$family[cells[, 2L]] == "ordinal" & cells[, 1L] == n_profiles)
  n_intercepts <- sum(free)
  n_moves <- n_profiles * (n_profiles - 1L)
  origin <- rep(profiles, each = n_profiles - 1L)
  destination <- unlist(lapply(profiles, function(profile) profiles[-profile]))
  # A model made before the designs were part of the specification has the
  # one intercept column of each.
  n_initial_terms <- max(1L, length(spec$initial_terms))
  n_transition_terms <- max(1L, length(spec$transition_terms))
  n_initial <- (n_profiles - 1L) * n_initial_terms
  chain <- n_intercepts + n_items + n_initial + n_moves * n_transition_terms
  category_sizes <- ifelse(spec$family == "ordinal", spec$n_categories - 1L, 0L)
  category_of <- lapply(seq_len(n_items), function(item) {
    chain + sum(category_sizes[seq_len(item - 1L)]) + seq_len(category_sizes[item])
  })
  n_category <- sum(category_sizes)
  variance_index <- matrix(NA_integer_, n_profiles, n_items)
  gaussian <- spec$gaussian
  per_item <- if (identical(spec$variance_model, "equal")) 1L else n_profiles
  if (length(gaussian) > 0L) {
    # By profile and then item, as the intercepts are; one value per item
    # when the variances are equal.
    variance_index[, gaussian] <- chain + n_category +
      if (per_item == 1L) {
        matrix(seq_along(gaussian), n_profiles, length(gaussian), byrow = TRUE)
      } else {
        matrix(seq_len(n_profiles * length(gaussian)), n_profiles, length(gaussian),
               byrow = TRUE)
      }
  }
  n_variance <- per_item * length(gaussian)
  # The stayer class: its logit against the movers, then its initial logits
  # against the last profile.
  n_stayer <- if (isTRUE(spec$mover_stayer)) n_profiles else 0L
  # A second-order chain: for every pair of the profile before and the
  # current one, the logits of the other destinations against staying.
  n_second <- if (identical(spec$order, 2L)) n_profiles * n_moves else 0L
  list(stayer = chain + n_category + n_variance + seq_len(n_stayer),
       second = chain + n_category + n_variance + n_stayer + seq_len(n_second),
       intercepts = seq_len(n_intercepts),
       loadings = n_intercepts + seq_len(n_items),
       initial = n_intercepts + n_items + seq_len(n_initial),
       transition = n_intercepts + n_items + n_initial +
         seq_len(n_moves * n_transition_terms),
       n_initial_terms = n_initial_terms, n_transition_terms = n_transition_terms,
       category = chain + seq_len(n_category),
       variance = chain + n_category + seq_len(n_variance),
       free_moves = (destination - 1L) * n_profiles + origin,
       # The (pair, destination) cells the second-order logits fill, in
       # packing order: by the profile before, the current one, the destination.
       second_cells = cbind(
         (rep(profiles, each = n_moves) - 1L) * n_profiles + rep(origin, times = n_profiles),
         rep(destination, times = n_profiles))[seq_len(n_second), , drop = FALSE],
       intercept_cells = cells[free, , drop = FALSE], category_of = category_of,
       variance_index = variance_index,
       n = chain + n_category + n_variance + n_stayer + n_second)
}

#' Names of the packed parameters
#' @inheritParams .lta_ri_blocks
#' @return A character vector in packing order: intercepts by profile then
#'   item (an ordinal indicator's are its profile locations), loadings,
#'   initial logits against the last profile, transition logits against
#'   staying, the ordinal indicators' category intercepts, and the log
#'   residual variances. The logits of a design column other than
#'   `"(Intercept)"` carry its name: `transition.occasion_2.profile_1->profile_2`,
#'   `initial.x.profile_1`.
#' @noRd
.lta_ri_names <- function(n_profiles, spec) {
  spec <- .lta_ri_as_spec(spec)
  if (!is.null(spec$extension)) return(.lta_rix_names(n_profiles, spec))
  items <- spec$items
  blocks <- .lta_ri_blocks(n_profiles, spec)
  profiles <- paste0("profile_", seq_len(n_profiles))
  moves <- unlist(lapply(seq_len(n_profiles), function(origin) {
    sprintf("transition.%s->%s", profiles[origin], profiles[-origin])
  }))
  # A design column at a time; the one intercept column is not named.
  by_term <- function(prefix, terms, cells) {
    unlist(lapply(terms %||% "(Intercept)", function(term) {
      sprintf("%s.%s%s", prefix,
              if (identical(term, "(Intercept)")) "" else paste0(term, "."), cells)
    }))
  }
  cell_item <- blocks$intercept_cells[, 2L]
  category <- unlist(lapply(spec$ordinal, function(item) {
    sprintf("category.%s.%d", items[item], seq_len(spec$n_categories[item])[-1L])
  }))
  gaussian <- spec$gaussian
  variance <- if (identical(spec$variance_model, "equal")) {
    sprintf("log_variance.%s", items[gaussian])
  } else {
    sprintf("log_variance.%s.%s", rep(profiles, each = length(gaussian)),
            rep(items[gaussian], times = n_profiles))
  }
  c(sprintf("%s.%s.%s", ifelse(spec$family[cell_item] == "ordinal", "location", "intercept"),
            profiles[blocks$intercept_cells[, 1L]], items[cell_item]),
    sprintf("loading.%s", items),
    by_term("initial", spec$initial_terms, profiles[-n_profiles]),
    by_term("transition", spec$transition_terms, sub("^transition\\.", "", moves)),
    category,
    if (length(gaussian) > 0L) variance,
    if (isTRUE(spec$mover_stayer)) {
      c("stayer.class", sprintf("stayer.initial.%s", profiles[-n_profiles]))
    },
    # By the profile before, then the current one, then the destination:
    # `transition2.profile_1.profile_2->profile_1` is the logit of moving to
    # profile 1 from profile 2 when the profile before that was 1.
    if (identical(spec$order, 2L)) {
      sprintf("transition2.%s.%s", rep(profiles, each = length(moves)),
              rep(sub("^transition\\.", "", moves), times = n_profiles))
    })
}

#' Unpack a parameter vector
#' @param theta Packed parameters.
#' @inheritParams .lta_ri_blocks
#' @return A list with `intercepts` (profiles by items; zero where fixed),
#'   `loadings`, `initial_coefficients` (design columns by profiles but the
#'   last), `transition_coefficients` (design columns by moves, in the order
#'   of `free_moves`), `log_initial` and `log_transition` (rows are origins;
#'   both at the first design column alone, which is the whole model when
#'   the designs are one intercept),
#'   `category` (per indicator, the category intercepts with the first at
#'   zero, `NULL` unless ordinal) and `variance` (profiles by items, `NA`
#'   unless continuous): the bound `min_variance` plus the exponential of the
#'   packed value.
#' @noRd
.lta_ri_unpack <- function(theta, n_profiles, spec) {
  spec <- .lta_ri_as_spec(spec)
  if (!is.null(spec$extension)) return(.lta_rix_unpack(theta, n_profiles, spec))
  blocks <- .lta_ri_blocks(n_profiles, spec)
  stopifnot("`theta` must hold one value per parameter" =
              is.numeric(theta) && length(theta) == blocks$n)
  log_softmax <- function(logits) logits - max(logits) - log(sum(exp(logits - max(logits))))
  initial_coefficients <- matrix(unname(theta[blocks$initial]), blocks$n_initial_terms,
                                 n_profiles - 1L, byrow = TRUE)
  transition_coefficients <- matrix(unname(theta[blocks$transition]),
                                    blocks$n_transition_terms,
                                    length(blocks$free_moves), byrow = TRUE)
  transition_logits <- matrix(0, n_profiles, n_profiles)
  transition_logits[blocks$free_moves] <- transition_coefficients[1L, ]
  intercepts <- matrix(0, n_profiles, spec$n_items)
  intercepts[blocks$intercept_cells] <- theta[blocks$intercepts]
  list(intercepts = intercepts,
       loadings = unname(theta[blocks$loadings]),
       initial_coefficients = initial_coefficients,
       transition_coefficients = transition_coefficients,
       log_initial = log_softmax(c(initial_coefficients[1L, ], 0)),
       log_transition = t(apply(transition_logits, 1L, log_softmax)),
       category = lapply(blocks$category_of, function(positions) {
         if (length(positions) > 0L) c(0, unname(theta[positions]))
       }),
       variance = matrix(spec$min_variance + exp(unname(theta[blocks$variance_index])),
                         n_profiles, spec$n_items),
       # The logs of the shares of movers and stayers, and of the stayers'
       # initial distribution; `NULL` without a stayer class.
       log_classes = if (length(blocks$stayer) > 0L) {
         log_softmax(c(0, unname(theta[blocks$stayer[1L]])))
       },
       log_stayer_initial = if (length(blocks$stayer) > 0L) {
         log_softmax(c(unname(theta[blocks$stayer[-1L]]), 0))
       },
       # Second order: pairs (the profile before, the current one; the pair
       # of `i` and `j` in row `(i - 1) * n_profiles + j`) by destinations,
       # the log probabilities of the moves after the first. `NULL` at order 1.
       log_second = if (length(blocks$second) > 0L) {
         logits <- matrix(0, n_profiles * n_profiles, n_profiles)
         logits[blocks$second_cells] <- unname(theta[blocks$second])
         t(apply(logits, 1L, log_softmax))
       })
}

#' Category probabilities of an ordinal indicator along its linear predictor
#' @param linear Values of the linear predictor.
#' @param category The category intercepts, the first zero.
#' @return A list with `normaliser` (the log of the sum the probabilities are
#'   divided by), `probabilities` (values by categories) and `scores`.
#' @noRd
.lta_ri_ordinal <- function(linear, category) {
  scores <- seq_along(category) - 1
  logits <- outer(linear, scores) +
    matrix(category, length(linear), length(category), byrow = TRUE)
  normaliser <- .latents_log_sum_exp(logits)
  list(normaliser = normaliser, probabilities = exp(logits - normaliser),
       scores = scores)
}

#' The term of each tabled indicator's log density that the response leaves out
#'
#' A binary, ordinal or count response `u` has the log density
#' `h(u) + t(u) * linear - cost(linear)`: the cost is `log(1 + exp(linear))`,
#' the log of the sum over the categories, or `exp(linear)`.
#'
#' @param linear Pairs-by-tabled-items matrix of linear predictors.
#' @param spec Result of `.lta_ri_spec()`.
#' @param parameters Unpacked parameters.
#' @return A matrix as `linear`.
#' @noRd
.lta_ri_cost <- function(linear, spec, parameters) {
  family <- spec$family[spec$tabled]
  binary <- family == "binary"
  count <- family == "count"
  out <- linear
  out[, binary] <- .mixture_log1pexp(linear[, binary, drop = FALSE])
  out[, count] <- exp(linear[, count, drop = FALSE])
  out[, family == "ordinal"] <- vapply(which(family == "ordinal"), function(column) {
    .lta_ri_ordinal(linear[, column],
                    parameters$category[[spec$tabled[column]]])$normaliser
  }, numeric(nrow(linear)))
  out
}

#' The expected statistic of each tabled indicator: the derivative of the cost
#' @inheritParams .lta_ri_cost
#' @return A matrix as `linear`: the probability of the second category, the
#'   expected category score, or the Poisson mean.
#' @noRd
.lta_ri_expected <- function(linear, spec, parameters) {
  family <- spec$family[spec$tabled]
  binary <- family == "binary"
  count <- family == "count"
  out <- linear
  out[, binary] <- stats::plogis(linear[, binary, drop = FALSE])
  out[, count] <- exp(linear[, count, drop = FALSE])
  out[, family == "ordinal"] <- vapply(which(family == "ordinal"), function(column) {
    fitted <- .lta_ri_ordinal(linear[, column],
                              parameters$category[[spec$tabled[column]]])
    drop(fitted$probabilities %*% fitted$scores)
  }, numeric(nrow(linear)))
  out
}

#' Likelihood of every pattern with the intercept held at given values
#'
#' Each pattern is paired with each column of `eta`, and the pairs are run
#' through the forward and backward recursions together, as the groups of an
#' ordinary transition model are. The linear predictor is linear in the
#' intercept, so what the responses multiply is computed per pattern. Only
#' the cost of a binary, ordinal or count indicator is computed per pair, and
#' where an occasion is complete it is the same at every occasion; a
#' continuous indicator's log density is a quadratic in the intercept with
#' coefficients per pattern.
#'
#' @param parameters Unpacked parameters.
#' @param design Result of `.lta_ri_design()`.
#' @param eta Patterns-by-columns matrix of values of the intercept.
#' @return A list with `log_likelihood` (patterns by columns) and what
#'   `.lta_ri_moments()` needs: `linear` (per profile, pairs by tabled
#'   items), `emission`, `pass`, `within`, `unit` and `effect`, the pairs
#'   stacked by column, and `chain` (from `.lta_ri_chain()`, `NULL` without
#'   designs).
#' @noRd
.lta_ri_forward <- function(parameters, design, eta) {
  spec <- design$spec
  if (!is.null(spec$extension)) return(.lta_rix_forward(parameters, design, eta))
  n_profiles <- nrow(parameters$intercepts)
  profiles <- seq_len(n_profiles)
  unit <- rep(seq_len(design$n_units), ncol(eta))
  effect <- as.vector(eta)
  n_rows <- length(effect)
  tabled <- spec$tabled
  gaussian <- spec$gaussian
  has_tabled <- length(tabled) > 0L
  linear <- if (has_tabled) {
    shifted <- outer(effect, parameters$loadings[tabled])
    lapply(profiles, function(profile) {
      sweep(shifted, 2L, parameters$intercepts[profile, tabled], "+")
    })
  }
  cost <- lapply(linear, .lta_ri_cost, spec = spec, parameters = parameters)
  cost_of <- function(observed = NULL) {
    matrix(vapply(cost, function(block) {
      if (is.null(observed)) rowSums(block) else rowSums(observed * block)
    }, numeric(n_rows)), n_rows, n_profiles)
  }
  complete_cost <- if (has_tabled && any(design$complete)) cost_of()
  # The continuous indicators: precisions, and the coefficients of the
  # quadratic in the intercept, profiles by items.
  precision <- 1 / parameters$variance[, gaussian, drop = FALSE]
  centre <- parameters$intercepts[, gaussian, drop = FALSE]
  slope <- matrix(parameters$loadings[gaussian], n_profiles, length(gaussian),
                  byrow = TRUE)
  log_density <- lapply(seq_len(design$n_occasions), function(occasion) {
    scored <- design$scored[[occasion]]
    level <- scored[, tabled, drop = FALSE] %*%
      t(parameters$intercepts[, tabled, drop = FALSE])
    tilt <- matrix(drop(scored[, tabled, drop = FALSE] %*% parameters$loadings[tabled]),
                   design$n_units, n_profiles)
    codes <- design$codes[[occasion]]
    level <- level + Reduce(`+`, lapply(seq_along(spec$ordinal), function(index) {
      # Position 1 is a missing response, which contributes nothing.
      c(0, parameters$category[[spec$ordinal[index]]])[codes[, index] + 1L]
    }), numeric(design$n_units))
    value <- level[unit, , drop = FALSE] + effect * tilt[unit, , drop = FALSE]
    if (length(gaussian) > 0L) {
      seen <- design$observed[[occasion]][, gaussian, drop = FALSE]
      response <- scored[, gaussian, drop = FALSE]
      constant <- -0.5 * (design$squared[[occasion]][, gaussian, drop = FALSE] %*%
                            t(precision) -
                            2 * response %*% t(precision * centre) +
                            seen %*% t(precision * centre^2 + log(2 * pi) - log(precision)))
      first <- response %*% t(precision * slope) - seen %*% t(precision * centre * slope)
      second <- -0.5 * seen %*% t(precision * slope^2)
      value <- value + constant[unit, , drop = FALSE] +
        effect * first[unit, , drop = FALSE] + effect^2 * second[unit, , drop = FALSE]
    }
    if (!has_tabled) return(value)
    value - if (design$complete[occasion]) complete_cost else {
      cost_of(design$observed[[occasion]][unit, tabled, drop = FALSE])
    }
  })
  # The row maximum is taken out of each occasion before the recursion and
  # added back to the log likelihood, as `.multilpa_sequence_emission()` does.
  offsets <- lapply(log_density, .multilpa_row_max)
  emission <- Map(function(block, offset) block - offset, log_density, offsets)
  # The shared recursion reads the number of sequences from `slot` and their
  # spans from `within`; it needs nothing else of a layout.
  within <- design$within[unit, , drop = FALSE]
  # One initial distribution and one transition matrix, or those of the
  # designs: per move, and per pattern where a covariate enters.
  chain <- if (!is.null(design$chain)) .lta_ri_chain(parameters, design$chain)
  second_order <- !is.null(parameters$log_second)
  pass <- if (second_order) {
    # Second order (fitted without designs): the messages are by pair of
    # profiles, which `.lta_ri_moments()` reads as such.
    .lta_ri_pair_recursion(emission, within, exp(parameters$log_initial),
                           exp(parameters$log_transition), exp(parameters$log_second))
  } else if (is.null(chain)) {
    .latents_scaled_forward_backward(
      emission, list(slot = matrix(NA_integer_, n_rows, 1L), within = within,
                     n_occasions = design$n_occasions),
      matrix(exp(parameters$log_initial), n_rows, n_profiles, byrow = TRUE),
      exp(parameters$log_transition))
  } else {
    .lta_ri_recursion(
      emission, within,
      if (nrow(chain$initial) == 1L) {
        matrix(chain$initial, n_rows, n_profiles, byrow = TRUE)
      } else chain$initial[unit, , drop = FALSE],
      lapply(chain$transition, function(move) {
        if (ncol(move) == n_profiles) move else move[unit, , drop = FALSE]
      }))
  }
  log_likelihood <- pass$log_scaled
  mover_share <- NULL
  stayer_state <- NULL
  if (!is.null(parameters$log_classes)) {
    # A stayer keeps one profile: its likelihood is the initial distribution
    # times the densities of every occasion in that profile. The pair's
    # likelihood is the two classes' mixed, and each class's share of it and
    # the stayers' profile are kept for the scores.
    stay <- sweep(Reduce(`+`, emission), 2L, parameters$log_stayer_initial, "+") +
      parameters$log_classes[2L]
    move <- parameters$log_classes[1L] + pass$log_scaled
    log_likelihood <- .latents_log_sum_exp(cbind(move, stay))
    mover_share <- exp(move - log_likelihood)
    stayer_state <- exp(stay - log_likelihood)
  }
  list(chain = chain, mover_share = mover_share, stayer_state = stayer_state,
       log_likelihood = matrix(log_likelihood + Reduce(`+`, offsets),
                               design$n_units, ncol(eta)) + design$constant,
       linear = linear, emission = emission, pass = pass, within = within,
       unit = unit, effect = effect)
}

#' Scores and posterior moments of every pattern
#'
#' By Fisher's identity a pattern's score is the mean, over the posterior of
#' its intercept and of its states, of the score of the complete data. The
#' responses enter that mean through the posterior state probabilities of the
#' pattern, which need one row per pattern; only the fitted statistics of the
#' binary, ordinal and count indicators need one row per pattern-node pair.
#' The continuous indicators' scores are sums of the pattern's posterior
#' state probabilities weighted by the intercept and by its square.
#'
#' @param forward Result of `.lta_ri_forward()`.
#' @param node_posterior Patterns-by-nodes posterior weights of the nodes.
#' @param parameters Unpacked parameters.
#' @param design Result of `.lta_ri_design()`.
#' @return A list with `unit_scores` (patterns by parameters), `states` (per
#'   occasion, patterns by profiles: the posterior state probabilities),
#'   `moves` (patterns by origin-destination cells, column-major: the expected
#'   moves of one person with the pattern; at order 2 those of the first move,
#'   which the first-order probabilities govern), `moves_by_occasion` (the same
#'   per move; `NULL` without designs) and `stayer_states` (patterns by
#'   profiles: the posterior of being a stayer in each profile; `NULL`
#'   without a stayer class) and `pair_moves` (at order 2, patterns by
#'   pair-destination cells: the expected moves after the first, the cell of
#'   pair `p` and destination `d` in column `(d - 1) * n_profiles^2 + p`).
#' @noRd
.lta_ri_moments <- function(forward, node_posterior, parameters, design) {
  spec <- design$spec
  if (!is.null(spec$extension)) {
    return(.lta_rix_moments(forward, node_posterior, parameters, design))
  }
  n_profiles <- nrow(parameters$intercepts)
  n_items <- spec$n_items
  n_units <- design$n_units
  profiles <- seq_len(n_profiles)
  occasions <- seq_len(design$n_occasions)
  tabled <- spec$tabled
  gaussian <- spec$gaussian
  unit <- forward$unit
  effect <- forward$effect
  pass <- forward$pass
  node_weight <- as.vector(node_posterior)
  per_unit <- function(values) unname(rowsum(values, unit, reorder = TRUE))
  # With a stayer class the chain's messages are those of a mover: they are
  # weighted by the pair's share of movers, and the stayers' profile is
  # added to the profiles occupied at every occasion.
  stayers <- !is.null(forward$mover_share)
  chain_weight <- if (stayers) node_weight * forward$mover_share else node_weight
  occupancy <- Map(function(alpha, beta) {
    chain_weight * exp(alpha + beta - pass$log_scaled)
  }, pass$alpha, pass$beta)
  # Second order: the messages are by pair (the profile before, the current
  # one). The pairs' posteriors are kept for the moves, and summed over the
  # profile before for everything that reads the current profile.
  second_order <- !is.null(parameters$log_second)
  n_pairs <- n_profiles * n_profiles
  pair_current <- rep(profiles, times = n_profiles)
  pair_occupancy <- if (second_order) occupancy
  if (second_order) {
    occupancy <- lapply(pair_occupancy, function(occupied) {
      matrix(vapply(profiles, function(profile) {
        rowSums(occupied[, pair_current == profile, drop = FALSE])
      }, numeric(nrow(occupied))), nrow(occupied), n_profiles)
    })
  }
  mover_first <- if (stayers) per_unit(occupancy[[1L]])
  stayer_states <- if (stayers) per_unit(node_weight * forward$stayer_state)
  if (stayers) {
    occupancy <- lapply(occupancy, function(occupied) {
      occupied + node_weight * forward$stayer_state
    })
  }
  states <- lapply(occupancy, per_unit)
  # The initial profile of a mover, and the pattern's share of movers.
  first <- mover_first %||% states[[1L]]
  mover_total <- if (stayers) rowSums(mover_first) else 1
  shifted_states <- lapply(occupancy, function(occupied) per_unit(effect * occupied))
  # A pattern's posterior of the profiles at each occasion, times a statistic
  # of its responses there, summed over the occasions.
  of_states <- function(posteriors, statistics, profile, columns) {
    Reduce(`+`, Map(function(posterior, statistic) {
      posterior[, profile] * statistic[, columns, drop = FALSE]
    }, posteriors, statistics))
  }
  intercept_score <- lapply(profiles, function(profile) matrix(0, n_units, n_items))
  loading_score <- matrix(0, n_units, n_items)
  category_score <- NULL
  if (length(tabled) > 0L) {
    all_complete <- all(design$complete)
    observed <- if (!all_complete) {
      lapply(design$observed, function(block) block[unit, tabled, drop = FALSE])
    }
    ordinal_columns <- which(spec$family[tabled] == "ordinal")
    # Per profile: what the responses contribute, from the pattern's posterior
    # state probabilities, less what the model expects, from the fitted
    # statistics at each pair. The second block is the same with every term
    # multiplied by the intercept, which the loadings' scores sum over profiles.
    by_profile <- lapply(profiles, function(profile) {
      exposure <- if (all_complete) {
        Reduce(`+`, lapply(occupancy, function(occupied) occupied[, profile]))
      } else {
        Reduce(`+`, Map(function(occupied, block) occupied[, profile] * block,
                        occupancy, observed))
      }
      linear <- forward$linear[[profile]]
      expected <- exposure * .lta_ri_expected(linear, spec, parameters)
      list(intercept = of_states(states, design$scored, profile, tabled) -
             per_unit(expected),
           loading = of_states(shifted_states, design$scored, profile, tabled) -
             per_unit(effect * expected),
           # The expected number of responses in each category but the first.
           category = lapply(ordinal_columns, function(column) {
             fitted <- .lta_ri_ordinal(linear[, column],
                                       parameters$category[[tabled[column]]])
             per_unit((if (all_complete) exposure else exposure[, column]) *
                        fitted$probabilities[, -1L, drop = FALSE])
           }))
    })
    intercept_score <- Map(function(score, part) {
      score[, tabled] <- part$intercept
      score
    }, intercept_score, by_profile)
    loading_score[, tabled] <- Reduce(`+`, lapply(by_profile, `[[`, "loading"))
    category_score <- lapply(seq_along(ordinal_columns), function(index) {
      item <- tabled[ordinal_columns[index]]
      categories <- seq_len(spec$n_categories[item])[-1L]
      chosen <- Reduce(`+`, lapply(design$codes, function(codes) {
        1 * outer(codes[, index], categories, `==`)
      }))
      chosen - Reduce(`+`, lapply(by_profile, function(part) part$category[[index]]))
    })
  }
  variance_score <- lapply(profiles, function(profile) matrix(0, n_units, n_items))
  if (length(gaussian) > 0L) {
    second_states <- lapply(occupancy, function(occupied) per_unit(effect^2 * occupied))
    slope <- matrix(parameters$loadings[gaussian], n_units, length(gaussian), byrow = TRUE)
    by_profile <- lapply(profiles, function(profile) {
      precision <- matrix(1 / parameters$variance[profile, gaussian], n_units,
                          length(gaussian), byrow = TRUE)
      centre <- matrix(parameters$intercepts[profile, gaussian], n_units,
                       length(gaussian), byrow = TRUE)
      # Posterior sums over the occasions of 1, eta and eta^2 in the profile,
      # with the indicator observed, and of the response times the first two.
      seen <- of_states(states, design$observed, profile, gaussian)
      seen_shifted <- of_states(shifted_states, design$observed, profile, gaussian)
      seen_second <- of_states(second_states, design$observed, profile, gaussian)
      response <- of_states(states, design$scored, profile, gaussian)
      response_shifted <- of_states(shifted_states, design$scored, profile, gaussian)
      squared <- of_states(states, design$squared, profile, gaussian)
      residual <- response - centre * seen - slope * seen_shifted
      residual_shifted <- response_shifted - centre * seen_shifted - slope * seen_second
      # The posterior sum of the squared residuals.
      spread <- squared - 2 * centre * response + centre^2 * seen -
        2 * slope * (response_shifted - centre * seen_shifted) + slope^2 * seen_second
      # The variance is the bound plus exp(parameter): the derivative in the
      # log variance, times the share of the variance above the bound.
      list(intercept = precision * residual, loading = precision * residual_shifted,
           variance = 0.5 * (precision * spread - seen) *
             (1 - spec$min_variance * precision))
    })
    intercept_score <- Map(function(score, part) {
      score[, gaussian] <- part$intercept
      score
    }, intercept_score, by_profile)
    loading_score[, gaussian] <- Reduce(`+`, lapply(by_profile, `[[`, "loading"))
    variance_score <- Map(function(score, part) {
      score[, gaussian] <- part$variance
      score
    }, variance_score, by_profile)
  }
  origin <- rep(profiles, times = n_profiles)
  destination <- rep(profiles, each = n_profiles)
  blocks <- .lta_ri_blocks(n_profiles, spec)
  chain <- forward$chain
  # The expected moves into an occasion, given the log probability of each.
  moves_into <- function(occasion, log_move) {
    arriving <- forward$emission[[occasion]] + pass$beta[[occasion]]
    joint <- pass$alpha[[occasion - 1L]][, origin, drop = FALSE] +
      arriving[, destination, drop = FALSE] - pass$log_scaled
    forward$within[, occasion] * exp(joint + log_move)
  }
  # A pattern's expected moves less those its origins' probabilities give.
  excess <- function(moves, probability) {
    origin_total <- matrix(vapply(profiles, function(profile) {
      rowSums(moves[, origin == profile, drop = FALSE])
    }, numeric(n_units)), n_units, n_profiles)
    moves - origin_total[, origin, drop = FALSE] * probability
  }
  moves_by_occasion <- NULL
  pair_moves <- NULL
  second_score <- NULL
  if (second_order) {
    # The first move: the pair at the second occasion is the first two
    # profiles. Cell (origin, destination) is pair (origin - 1) * K + destination.
    moves <- per_unit(forward$within[, 2L] * pair_occupancy[[2L]][
      , (origin - 1L) * n_profiles + destination, drop = FALSE])
    move_score <- excess(moves, matrix(exp(as.vector(parameters$log_transition)), n_units,
                                       n_pairs, byrow = TRUE))[
      , blocks$free_moves, drop = FALSE]
    initial_score <- sweep(first[, -n_profiles, drop = FALSE], 2L,
                           exp(parameters$log_initial)[-n_profiles], "-")
    # The later moves, from a pair to a destination: column
    # (destination - 1) * K^2 + pair.
    from_pair <- rep(seq_len(n_pairs), times = n_profiles)
    into <- rep(profiles, each = n_pairs)
    log_second <- matrix(as.vector(parameters$log_second), length(unit),
                         n_pairs * n_profiles, byrow = TRUE)
    pair_moves <- per_unit(node_weight * Reduce(`+`, lapply(occasions[-(1:2)], function(occasion) {
      joint <- pass$alpha[[occasion - 1L]][, from_pair, drop = FALSE] + log_second +
        forward$emission[[occasion]][, into, drop = FALSE] +
        pass$beta[[occasion]][, (pair_current[from_pair] - 1L) * n_profiles + into,
                              drop = FALSE] - pass$log_scaled
      forward$within[, occasion] * exp(joint)
    })))
    pair_total <- Reduce(`+`, lapply(profiles, function(profile) {
      pair_moves[, into == profile, drop = FALSE]
    }))
    cells <- blocks$second_cells
    second_score <- pair_moves[, (cells[, 2L] - 1L) * n_pairs + cells[, 1L], drop = FALSE] -
      pair_total[, cells[, 1L], drop = FALSE] *
      matrix(exp(parameters$log_second)[cells], n_units, nrow(cells), byrow = TRUE)
  } else if (is.null(chain)) {
    log_move <- as.vector(parameters$log_transition)
    moves <- per_unit(chain_weight * Reduce(`+`, lapply(occasions[-1L], function(occasion) {
      moves_into(occasion, matrix(log_move, length(unit), length(log_move), byrow = TRUE))
    })))
    move_score <- excess(moves, matrix(exp(log_move), n_units, length(log_move),
                                       byrow = TRUE))[, blocks$free_moves, drop = FALSE]
    initial <- exp(parameters$log_initial)
    initial_score <- if (stayers) {
      first[, -n_profiles, drop = FALSE] - outer(mover_total, initial[-n_profiles])
    } else sweep(first[, -n_profiles, drop = FALSE], 2L, initial[-n_profiles], "-")
  } else {
    # One set of cells per pattern, whether or not the patterns share it.
    by_pattern <- lapply(chain$transition, function(move) {
      if (ncol(move) == n_profiles) {
        matrix(as.vector(move), n_units, n_profiles * n_profiles, byrow = TRUE)
      } else move
    })
    moves_by_occasion <- Map(function(occasion, probability) {
      per_unit(chain_weight * moves_into(occasion, log(probability)[unit, , drop = FALSE]))
    }, occasions[-1L], by_pattern)
    moves <- Reduce(`+`, moves_by_occasion)
    residual <- Map(function(counted, probability) {
      excess(counted, probability)[, blocks$free_moves, drop = FALSE]
    }, moves_by_occasion, by_pattern)
    # A logit's score is its design column times the excess, over the moves.
    move_score <- do.call(cbind, lapply(seq_len(blocks$n_transition_terms), function(term) {
      Reduce(`+`, Map(function(block, part) block[, term] * part,
                      design$chain$transition, residual))
    }))
    initial_excess <- first[, -n_profiles, drop = FALSE] -
      mover_total * matrix(chain$initial, n_units, n_profiles,
                           byrow = nrow(chain$initial) == 1L)[, -n_profiles, drop = FALSE]
    initial_score <- do.call(cbind, lapply(seq_len(blocks$n_initial_terms), function(term) {
      design$chain$initial[, term] * initial_excess
    }))
  }
  # Cells stacked by profile and then item, as `intercept_cells` counts them.
  cell <- function(cells) (cells[, 1L] - 1L) * n_items + cells[, 2L]
  by_cell <- do.call(cbind, variance_score)
  cell_position <- as.vector(t(blocks$variance_index))
  list(unit_scores = cbind(
         do.call(cbind, intercept_score)[, cell(blocks$intercept_cells), drop = FALSE],
         loading_score,
         initial_score, move_score,
         do.call(cbind, as.list(category_score)),
         # With equal variances one parameter is the sum of its profiles' cells.
         matrix(vapply(blocks$variance, function(position) {
           rowSums(by_cell[, which(cell_position == position), drop = FALSE])
         }, numeric(n_units)), n_units),
         # The stayer class against the movers, and its initial profiles.
         if (stayers) {
           stayer_total <- rowSums(stayer_states)
           cbind(stayer_total - exp(parameters$log_classes[2L]),
                 stayer_states[, -n_profiles, drop = FALSE] -
                   outer(stayer_total, exp(parameters$log_stayer_initial)[-n_profiles]))
         },
         second_score),
       states = states, moves = moves, moves_by_occasion = moves_by_occasion,
       stayer_states = stayer_states, pair_moves = pair_moves)
}

#' Pattern-node pairs evaluated at once
#' @return `2e5`: a pairs-by-items matrix of ten indicators then takes 16 MB.
#'   The size sets memory only; whole fits ran no faster at `2e4`.
#' @noRd
.lta_ri_max_pairs <- function() 2e5

#' The patterns in runs whose pairs with the nodes fit the working size
#'
#' Continuous indicators and counts leave a pattern per person, and every
#' pattern is paired with every node: the patterns are taken a run at a time,
#' so that memory is set by the run, not by the sample.
#'
#' @param n_units Number of patterns.
#' @param n_nodes Number of nodes.
#' @return A list of integer vectors that partition the patterns.
#' @noRd
.lta_ri_chunks <- function(n_units, n_nodes) {
  per_chunk <- max(1L, as.integer(.lta_ri_max_pairs() %/% n_nodes))
  units <- seq_len(n_units)
  unname(split(units, (units - 1L) %/% per_chunk))
}

#' Some patterns of a design
#' @param design Result of `.lta_ri_design()`.
#' @param units Positions of the patterns to keep.
#' @return The design of those patterns. `complete` is kept as it is: an
#'   occasion complete for every pattern is complete for these.
#' @noRd
.lta_ri_take <- function(design, units) {
  rows <- function(blocks) lapply(blocks, function(block) block[units, , drop = FALSE])
  design[c("scored", "observed", "squared", "codes")] <-
    lapply(design[c("scored", "observed", "squared", "codes")], rows)
  design$constant <- design$constant[units]
  design$within <- design$within[units, , drop = FALSE]
  design$weights <- design$weights[units]
  design$square_weights <- design$square_weights[units]
  design$n_units <- length(units)
  if (!is.null(design$chain)) {
    design$chain$initial <- design$chain$initial[units, , drop = FALSE]
    design$chain$transition <- rows(design$chain$transition)
    if (!is.null(design$chain$second)) design$chain$second <- rows(design$chain$second)
  }
  design$extension <- .lta_rix_take(design$extension, units)
  design
}

#' The conditional log likelihoods of every pattern, a run at a time
#' @param parameters Unpacked parameters.
#' @param design Result of `.lta_ri_design()`.
#' @param eta Patterns-by-columns matrix of values of the intercept.
#' @return The patterns-by-columns matrix of log likelihoods.
#' @noRd
.lta_ri_log_conditional <- function(parameters, design, eta) {
  chunks <- .lta_ri_chunks(design$n_units, ncol(eta))
  if (length(chunks) == 1L) {
    return(.lta_ri_forward(parameters, design, eta)$log_likelihood)
  }
  do.call(rbind, lapply(chunks, function(units) {
    .lta_ri_forward(parameters, .lta_ri_take(design, units),
                    eta[units, , drop = FALSE])$log_likelihood
  }))
}

#' The marginal likelihood on a grid of nodes, with its scores
#'
#' @param theta Packed parameters.
#' @param design Result of `.lta_ri_design()`.
#' @param grid Result of `.quadrature_grid()`.
#' @param n_profiles Number of profiles.
#' @param moments Whether to compute the scores and the posterior moments.
#' @return A list with `log_likelihood` (per pattern) and `node_posterior`;
#'   with `moments`, also `unit_scores`, `states` and `moves` from
#'   `.lta_ri_moments()`.
#' @noRd
.lta_ri_evaluate <- function(theta, design, grid, n_profiles, moments = TRUE) {
  parameters <- .lta_ri_unpack(theta, n_profiles, design$spec)
  evaluate <- function(part, part_grid) {
    forward <- .lta_ri_forward(parameters, part, part_grid$eta)
    marginal <- .quadrature_marginal(forward$log_likelihood, part_grid)
    result <- list(log_likelihood = marginal$log_likelihood,
                   node_posterior = marginal$posterior)
    if (!moments) return(result)
    c(result, .lta_ri_moments(forward, marginal$posterior, parameters, part))
  }
  chunks <- .lta_ri_chunks(design$n_units, ncol(grid$eta))
  if (length(chunks) == 1L) return(evaluate(design, grid))
  parts <- lapply(chunks, function(units) {
    evaluate(.lta_ri_take(design, units),
             list(eta = grid$eta[units, , drop = FALSE],
                  log_weight = grid$log_weight[units, , drop = FALSE]))
  })
  stacked <- function(name) do.call(rbind, lapply(parts, `[[`, name))
  result <- list(log_likelihood = unlist(lapply(parts, `[[`, "log_likelihood")),
                 node_posterior = stacked("node_posterior"))
  if (!moments) return(result)
  c(result, list(
    unit_scores = stacked("unit_scores"),
    states = lapply(seq_len(design$n_occasions), function(occasion) {
      do.call(rbind, lapply(parts, function(part) part$states[[occasion]]))
    }),
    moves = stacked("moves"),
    # In the order `.lta_ri_moments()` returns them.
    moves_by_occasion = if (!is.null(design$chain)) {
      lapply(seq_along(parts[[1L]]$moves_by_occasion), function(move) {
        do.call(rbind, lapply(parts, function(part) part$moves_by_occasion[[move]]))
      })
    },
    stayer_states = if (isTRUE(design$spec$mover_stayer)) stacked("stayer_states"),
    pair_moves = if (identical(design$spec$order, 2L)) stacked("pair_moves")),
    # A model with options: its other matrices by pattern.
    if (!is.null(parts[[1L]]$extra)) {
      list(extra = lapply(stats::setNames(nm = names(parts[[1L]]$extra)), function(name) {
        do.call(rbind, lapply(parts, function(part) part$extra[[name]]))
      }))
    })
}

#' Place each pattern's nodes for the current parameters
#' @param theta,design,n_profiles As for `.lta_ri_evaluate()`.
#' @param rule Result of `.quadrature_rule()`.
#' @param start An earlier location, or `NULL`.
#' @return A list with `location` and `grid`.
#' @noRd
.lta_ri_locate <- function(theta, design, rule, n_profiles, start = NULL) {
  parameters <- .lta_ri_unpack(theta, n_profiles, design$spec)
  location <- .quadrature_locate(
    function(eta) .lta_ri_log_conditional(parameters, design, eta),
    design$n_units, rule, start = start)
  list(location = location, grid = .quadrature_grid(location, rule))
}

#' The log likelihood and its score with the nodes placed for `theta`
#'
#' This is the function whose maximum is reported: wherever it is evaluated
#' the nodes are placed for the parameters at hand.
#'
#' @inheritParams .lta_ri_locate
#' @return A list with `log_likelihood` (total), `score` (total, named),
#'   `evaluation` (from `.lta_ri_evaluate()`), `location` and `grid`.
#' @noRd
.lta_ri_at <- function(theta, design, rule, n_profiles, start = NULL) {
  placed <- .lta_ri_locate(theta, design, rule, n_profiles, start)
  evaluation <- .lta_ri_evaluate(theta, design, placed$grid, n_profiles)
  list(log_likelihood = sum(design$weights * evaluation$log_likelihood),
       score = stats::setNames(colSums(design$weights * evaluation$unit_scores),
                               names(theta)),
       evaluation = evaluation, location = placed$location, grid = placed$grid)
}

#' How far the log likelihoods move when the nodes are doubled
#'
#' The same placement with half the spacing. The sum converges geometrically
#' in the spacing, so the difference between a rule and its double is the
#' error of the coarser one to within a small fraction of itself. The
#' patterns' differences are added in absolute value: errors of opposite
#' signs in two patterns would otherwise cancel in the total and pass a rule
#' that is wrong for both, and the scores and posteriors are taken pattern by
#' pattern.
#'
#' @param log_likelihood The patterns' log likelihoods on the rule.
#' @param theta,design,n_profiles As for `.lta_ri_at()`.
#' @param location The placement the rule was evaluated at.
#' @param other The rule with twice, or half, the nodes.
#' @return The weighted sum of the patterns' absolute differences, a bound on
#'   the difference of the two total log likelihoods.
#' @noRd
.lta_ri_rule_difference <- function(log_likelihood, theta, design, location, other,
                                    n_profiles) {
  compared <- .lta_ri_evaluate(theta, design, .quadrature_grid(location, other),
                               n_profiles, moments = FALSE)
  sum(design$weights * abs(compared$log_likelihood - log_likelihood))
}

#' The error of a rule at a point: its difference from the doubled rule
#' @param at Result of `.lta_ri_at()`.
#' @param theta,design,rule,n_profiles As for `.lta_ri_at()`.
#' @return As `.lta_ri_rule_difference()`.
#' @noRd
.lta_ri_quadrature_error <- function(at, theta, design, rule, n_profiles) {
  .lta_ri_rule_difference(at$evaluation$log_likelihood, theta, design, at$location,
                          .quadrature_double(rule), n_profiles)
}

#' Maximise the likelihood from one starting value
#'
#' Rounds of BFGS on the quadrature sum with the nodes held where the round
#' began, so that the gradient is exact for the function being maximised;
#' between rounds the nodes are placed again and the result is checked on
#' twice the nodes.
#'
#' The integration has to be accurate against the progress being made: a
#' round is kept on its rule while doubling the nodes moves the log
#' likelihood by less than a hundredth of the round's gain, or by less than
#' `accuracy`, which is what a converged round must meet. Otherwise the rule
#' is doubled. It is also doubled, and the round discarded, when a round ends
#' with a lower log likelihood than it began with once its nodes are placed
#' again: on too coarse a rule the sum can be raised by sharpening the model
#' between the nodes, which is an error of integration, not a better fit.
#' The rule is halved when half the nodes serve as well, so that steep
#' starting values do not set the cost of the whole run.
#'
#' @param theta Starting values (named).
#' @param design,n_profiles As for `.lta_ri_at()`.
#' @param max_iter Total number of BFGS iterations allowed.
#' @param tolerance Absolute change of the log likelihood below which a round
#'   has converged; the larger of it and `accuracy` is used.
#' @param accuracy Largest accepted quadrature error of the log likelihood.
#' @param n_nodes Smallest number of nodes.
#' @param max_nodes The rule is not doubled beyond this many nodes.
#' @return A start attempt: `theta`, `expectation$log_likelihood`,
#'   `converged`, `iterations`, `history`, `location`, `n_nodes` and
#'   `quadrature_error`.
#' @noRd
.lta_ri_maximise <- function(theta, design, n_profiles, max_iter, tolerance,
                             accuracy, n_nodes = 31L, max_nodes = 481L) {
  can_double <- function(rule) 2L * length(rule$nodes) - 1L <= max_nodes
  error_of <- function(at, point, rule) {
    .lta_ri_quadrature_error(at, point, design, rule, n_profiles)
  }
  rule <- .quadrature_rule(n_nodes)
  current <- .lta_ri_at(theta, design, rule, n_profiles)
  quadrature_error <- error_of(current, theta, rule)
  # Before any round has shown what progress is to be had, the rule only has
  # to be far from grossly wrong.
  target <- 1e4 * accuracy
  # Each doubling starts from the rule and the placement of the last.
  while (quadrature_error > target && can_double(rule)) {
    rule <- .quadrature_double(rule)
    current <- .lta_ri_at(theta, design, rule, n_profiles, start = current$location)
    quadrature_error <- error_of(current, theta, rule)
  }
  history <- current$log_likelihood
  iterations <- 0L
  converged <- FALSE
  stuck <- FALSE
  # Placing the nodes again moves the log likelihood by about the error of
  # the rule, so no smaller change can be told from none.
  slack <- max(tolerance, accuracy)
  # Rounds are short while the rule is unproven and lengthen as rounds are
  # kept, so that little work is lost when one has to be discarded.
  budget <- 50L
  # Each round starts from the parameters and the nodes the last one reached.
  while (!converged && !stuck && iterations < max_iter) {
    grid <- current$grid
    cache <- new.env(parent = emptyenv())
    # A trial step of the line search can reach parameters whose likelihood
    # is zero in double precision at a node (a Poisson mean of exp(710)): the
    # objective is infinite there, which makes the search shorten the step.
    on_grid <- function(point) {
      if (!identical(cache$point, point)) {
        cache$point <- point
        cache$value <- tryCatch(
          .lta_ri_evaluate(point, design, grid, n_profiles),
          latents_vanished_density = function(condition) list(log_likelihood = -Inf))
      }
      cache$value
    }
    round <- stats::optim(
      theta,
      fn = function(point) -sum(design$weights * on_grid(point)$log_likelihood),
      gr = function(point) -colSums(design$weights * on_grid(point)$unit_scores),
      method = "BFGS",
      control = list(maxit = min(budget, max_iter - iterations), reltol = 1e-13))
    iterations <- iterations + as.integer(round$counts[["gradient"]])
    # A round can end where the likelihood is zero at a node of the new
    # placement; it is discarded like one whose log likelihood fell.
    proposal <- tryCatch(
      .lta_ri_at(round$par, design, rule, n_profiles, start = current$location),
      latents_vanished_density = function(condition) list(log_likelihood = -Inf))
    gain <- proposal$log_likelihood - current$log_likelihood
    dropped <- !is.finite(gain) || gain < -slack
    if (!dropped) {
      theta <- round$par
      current <- proposal
      history <- c(history, current$log_likelihood)
      quadrature_error <- error_of(current, theta, rule)
      target <- max(accuracy, min(0.01 * abs(gain), 1e4 * accuracy))
    }
    coarse <- dropped || quadrature_error > target
    budget <- if (dropped) max(10L, budget %/% 2L) else min(200L, 2L * budget)
    if (coarse && can_double(rule)) {
      rule <- .quadrature_double(rule)
      current <- .lta_ri_at(theta, design, rule, n_profiles, start = current$location)
      history <- c(history, current$log_likelihood)
      quadrature_error <- error_of(current, theta, rule)
    } else {
      # A discarded round on the finest rule cannot be improved on. Where
      # that rule is still coarse, a change below its error cannot be told
      # from none either: the start stops there, and the fit reports the
      # error it is left with.
      stuck <- dropped
      converged <- !dropped && round$convergence == 0L &&
        abs(gain) <= max(slack, if (coarse) quadrature_error else 0)
    }
    if (!coarse && !converged && (length(rule$nodes) + 1L) %/% 2L >= n_nodes) {
      halved <- .quadrature_halve(rule)
      sparse_error <- .lta_ri_rule_difference(current$evaluation$log_likelihood,
                                              theta, design, current$location,
                                              halved, n_profiles)
      if (sparse_error <= target / 10) {
        rule <- halved
        current <- .lta_ri_at(theta, design, rule, n_profiles, start = current$location)
        history <- c(history, current$log_likelihood)
        quadrature_error <- sparse_error
      }
    }
  }
  list(theta = theta, expectation = list(log_likelihood = current$log_likelihood),
       converged = converged, iterations = iterations, history = history,
       location = current$location, n_nodes = length(rule$nodes),
       quadrature_error = quadrature_error)
}

#' Settle the integration and finish with Newton steps
#'
#' The starts are compared on a rule accurate enough to tell them apart. The
#' start that is reported is first moved to a rule that meets the accuracy
#' its log likelihood is reported with. Quasi-Newton stops on the change of
#' the likelihood, which leaves the score small but not zero on a flat ridge;
#' a few Newton steps bring it to zero and leave the information that the
#' standard errors use. The information is the difference quotient of the
#' score with the nodes held where they are: the nodes cover each pattern's
#' posterior mass with room to spare, and a difference step does not move
#' that mass.
#'
#' @param attempt A start attempt from `.lta_ri_maximise()`.
#' @param design,n_profiles As for `.lta_ri_at()`.
#' @param accuracy Largest accepted quadrature error of the log likelihood.
#' @param max_nodes The rule is not doubled beyond this many nodes.
#' @param max_steps Maximum number of Newton steps.
#' @return A list with `theta`, `at` (from `.lta_ri_at()`), `information`
#'   (`NULL` when it is not finite and positive definite), `steps`, `max_score`,
#'   `n_nodes` and `quadrature_error`.
#' @noRd
.lta_ri_finish <- function(attempt, design, n_profiles, accuracy,
                           max_nodes = 481L, max_steps = 8L) {
  information_at <- function(point, grid) {
    information <- .inference_score_information(
      function(candidate) {
        evaluation <- .lta_ri_evaluate(candidate, design, grid, n_profiles)
        stats::setNames(colSums(design$weights * evaluation$unit_scores),
                        names(point))
      }, point, step = 1e-4, scheme = "central", h_rule = "plus1")
    if (any(!is.finite(information))) return(NULL)
    values <- eigen(information, symmetric = TRUE, only.values = TRUE)$values
    if (min(values) <= 1e-10 * max(values)) NULL else information
  }
  # Double the rule, from the placement at hand, until the log likelihood at
  # `point` is as accurate as it is reported to be.
  settle <- function(point, rule, at) {
    error <- .lta_ri_quadrature_error(at, point, design, rule, n_profiles)
    # Each doubling starts from the rule and the placement of the last.
    while (error > accuracy && 2L * length(rule$nodes) - 1L <= max_nodes) {
      rule <- .quadrature_double(rule)
      at <- .lta_ri_at(point, design, rule, n_profiles, start = at$location)
      error <- .lta_ri_quadrature_error(at, point, design, rule, n_profiles)
    }
    list(rule = rule, at = at, error = error)
  }
  theta <- attempt$theta
  rule <- .quadrature_rule(attempt$n_nodes)
  # The nodes keep the mass they have seen. Mass that the search's first,
  # coarse rule never saw (a narrow second mode between two of its nodes) is
  # looked for once more on the rule the search ended with: the placement
  # starts from a range that spans both the search's nodes and the
  # intercept's own distribution.
  searched <- attempt$location
  lower <- pmin(searched$centre - rule$reach * searched$scale, -rule$reach)
  upper <- pmax(searched$centre + rule$reach * searched$scale, rule$reach)
  spanning <- list(centre = (lower + upper) / 2,
                   scale = (upper - lower) / (2 * rule$reach), widen = searched$widen)
  settled <- settle(theta, rule, .lta_ri_at(theta, design, rule, n_profiles,
                                            start = spanning))
  rule <- settled$rule
  at <- settled$at
  information <- information_at(theta, at$grid)
  steps <- 0L
  improving <- TRUE
  # Placing the nodes again moves the log likelihood by about the rule's
  # error, so a step is refused only for a larger fall.
  noise <- max(1e-9, settled$error)
  # Newton's method is a recursion on the current point.
  while (!is.null(information) && improving && steps < max_steps &&
         max(abs(at$score)) > 1e-7) {
    move <- solve(information, at$score)
    proposal <- .lta_ri_at(theta + move, design, rule, n_profiles,
                           start = at$location)
    halvings <- 0L
    # Step halving: each trial halves the last move.
    while (proposal$log_likelihood < at$log_likelihood - noise && halvings < 6L) {
      halvings <- halvings + 1L
      move <- move / 2
      proposal <- .lta_ri_at(theta + move, design, rule, n_profiles,
                             start = at$location)
    }
    improving <- proposal$log_likelihood >= at$log_likelihood - noise
    if (improving) {
      theta <- theta + move
      at <- proposal
      steps <- steps + 1L
      information <- information_at(theta, at$grid)
    }
  }
  if (steps > 0L) {
    # The steps moved the point; the rule has to be accurate there too.
    settled <- settle(theta, rule, at)
    if (length(settled$rule$nodes) > length(rule$nodes)) {
      rule <- settled$rule
      at <- settled$at
      information <- information_at(theta, at$grid)
    }
  }
  quadrature_error <- settled$error
  list(theta = theta, at = at, information = information, steps = steps,
       max_score = max(abs(at$score)), n_nodes = length(rule$nodes),
       quadrature_error = quadrature_error)
}

#' Response probabilities of a profile, averaged over the intercept
#'
#' The probability of the second category in a profile is the logistic curve
#' averaged over the standard normal intercept, summed on equally spaced
#' points from -8 to 8.
#'
#' @param intercepts Profiles-by-items matrix of logit intercepts.
#' @param loadings One loading per item.
#' @return A profiles-by-items matrix of probabilities.
#' @noRd
.lta_ri_marginal_probability <- function(intercepts, loadings) {
  stopifnot("`loadings` must give one value per column of `intercepts`" =
              is.matrix(intercepts) && length(loadings) == ncol(intercepts))
  points <- seq(-8, 8, length.out = 1601L)
  weight <- stats::dnorm(points) * (points[2L] - points[1L])
  averaged <- vapply(seq_along(loadings), function(item) {
    vapply(intercepts[, item], function(intercept) {
      sum(weight * stats::plogis(intercept + loadings[item] * points))
    }, numeric(1))
  }, numeric(nrow(intercepts)))
  matrix(averaged, nrow(intercepts), ncol(intercepts), dimnames = dimnames(intercepts))
}

#' Refuse the options a random intercept does not combine with
#' @param unsupported Named logical vector: whether each option was asked for.
#' @return `NULL`, invisibly.
#' @noRd
.lta_ri_check_options <- function(unsupported) {
  stopifnot("`unsupported` must be a named logical vector" =
              is.logical(unsupported) && !is.null(names(unsupported)))
  if (!any(unsupported)) return(invisible(NULL))
  stop(errorCondition(sprintf(paste(
    "`random_intercept = TRUE` fits transitions of latent profiles; it does",
    "not combine with %s."),
    paste(names(unsupported)[unsupported], collapse = ", ")),
    class = "latents_bad_argument", call = NULL))
}

#' The pairs of options of the random-intercept model not yet offered
#'
#' The model with options holds a stayer class and a second-order chain
#' beside every other option (`R/lta-random-intercept-options.R`), and its
#' likelihood is tested against the definition for each pair. A pair is
#' offered once it has been compared with another program; these have not
#' been (the Mplus inputs are written, kit `equivalence/ri-lta-cross/`).
#' @param order 1 or 2.
#' @param mover_stayer Whether a stayer class was asked for.
#' @param measurement_model `"invariant"`, `"occasion"` or `"partial"`.
#' @param direct_effects The direct effects asked for.
#' @param n_group_classes Number of group classes.
#' @param group_covariates Covariates of the group classes.
#' @return Named logical vector for `.lta_ri_check_options()`: whether each
#'   pair was asked for.
#' @noRd
.lta_ri_uncompared <- function(order, mover_stayer, measurement_model, direct_effects,
                               n_group_classes, group_covariates) {
  c("`order = 2` with `mover_stayer = TRUE`" = order == 2 && mover_stayer,
    "`order = 2` with `measurement` of a part of the indicators per occasion" =
      order == 2 && identical(measurement_model, "partial"),
    "`order = 2` with `direct_effects`" = order == 2 && length(direct_effects) > 0L,
    "`order = 2` with `n_group_classes` above 1 or `group_covariates`" =
      order == 2 && (n_group_classes > 1L || length(group_covariates) > 0L),
    "`mover_stayer = TRUE` with `measurement` other than \"invariant\"" =
      mover_stayer && !identical(measurement_model, "invariant"),
    "`mover_stayer = TRUE` with `direct_effects`" =
      mover_stayer && length(direct_effects) > 0L)
}

#' Pack named parameter blocks into one vector
#' @param n_profiles Number of profiles.
#' @param spec Result of `.lta_ri_spec()`.
#' @param intercepts Profiles-by-items matrix (an ordinal indicator's last
#'   row is ignored).
#' @param loadings One loading per indicator.
#' @param initial_logits,move_logits The chain's logits, in packing order, or
#'   as matrices with a row per design column.
#' @param category Per indicator, the category intercepts with the first at
#'   zero (`NULL` unless ordinal).
#' @param variance Profiles-by-items matrix of residual variances above
#'   the bound (`NA` unless continuous; with equal variances the first row
#'   is used).
#' @param stayer With a stayer class, its logit against the movers and its
#'   initial logits against the last profile.
#' @param second At order 2, the second-order logits in packing order.
#' @return The named packed vector.
#' @noRd
.lta_ri_pack <- function(n_profiles, spec, intercepts, loadings, initial_logits,
                         move_logits, category = NULL, variance = NULL,
                         stayer = NULL, second = NULL) {
  blocks <- .lta_ri_blocks(n_profiles, spec)
  theta <- numeric(blocks$n)
  theta[blocks$intercepts] <- intercepts[blocks$intercept_cells]
  theta[blocks$loadings] <- loadings
  # A design column at a time: the rows of a matrix of logits.
  by_term <- function(logits) if (is.matrix(logits)) as.vector(t(logits)) else logits
  theta[blocks$initial] <- by_term(initial_logits)
  theta[blocks$transition] <- by_term(move_logits)
  theta[blocks$category] <- unlist(lapply(spec$ordinal, function(item) {
    category[[item]][-1L]
  }))
  first_cell <- match(blocks$variance, blocks$variance_index)
  theta[blocks$variance] <- log(variance[first_cell] - spec$min_variance)
  theta[blocks$stayer] <- stayer
  theta[blocks$second] <- second
  stats::setNames(theta, .lta_ri_names(n_profiles, spec))
}

#' The measurement and chain of the model without the intercept
#'
#' The two result classes of `lta()` keep their measurement parameters in
#' different places; the chain is read from their tables, which agree.
#'
#' @param baseline A fit of `lta()` without the intercept.
#' @param spec Result of `.lta_ri_spec()`.
#' @param n_profiles Number of profiles.
#' @param chart `NULL`, or the centring and scaling of the designs' covariate
#'   columns (`.lta_design_chart()`): the logits are returned for the centred
#'   and scaled designs.
#' @return A list with `intercepts` (profiles by items, on the scale of the
#'   linear predictor), `category`, `variance`, and the logits
#'   `initial_logits` (design columns by profiles but the last) and
#'   `move_logits` (design columns by moves, by origin and then destination);
#'   without designs also the probabilities `initial` and `transition`.
#' @noRd
.lta_ri_baseline <- function(baseline, spec, n_profiles, chart = NULL) {
  bound <- function(probability) pmin(pmax(probability, 0.02), 0.98)
  # `[[`, not `$`: the other class has a `measurement_model`, which `$` would
  # match in part.
  measurement <- if (is.null(baseline[["measurement"]])) baseline else
    baseline[["measurement"]][[1L]]
  items <- spec$items
  # In the order of the binary indicators; a fit with `max_iter = 0` and an
  # ordinal or count indicator leaves the list without names.
  responses <- stats::setNames(as.list(measurement$response_probabilities),
                               items[spec$family == "binary"])
  intercepts <- matrix(vapply(seq_along(items), function(item) {
    name <- items[item]
    switch(spec$family[item],
      binary = stats::qlogis(bound(responses[[name]][, 2L])),
      ordinal = measurement$ordinal_locations[, name],
      count = log(pmax(measurement$count_means[, name], 1e-3)),
      continuous = measurement$means[, name])
  }, numeric(n_profiles)), n_profiles, length(items))
  variance <- matrix(NA_real_, n_profiles, length(items))
  variance[, spec$gaussian] <- measurement$variances[, items[spec$gaussian]]
  c(list(intercepts = intercepts,
       category = lapply(seq_along(items), function(item) {
         if (spec$family[item] == "ordinal") {
           c(0, unname(measurement$ordinal_intercepts[[items[item]]]))
         }
       }),
       variance = variance),
    .lta_ri_baseline_chain(baseline, spec, n_profiles, chart, bound))
}

#' The chain's logits in the model without the intercept
#' @inheritParams .lta_ri_baseline
#' @param bound A function that keeps probabilities off zero and one.
#' @return A list with `initial_logits` and `move_logits`, as
#'   `.lta_ri_baseline()` returns them, with a stayer class `stayer` (its
#'   logit against the movers and its initial logits) and at order 2 `second`
#'   (the logits of the moves after the first, in packing order).
#' @noRd
.lta_ri_baseline_chain <- function(baseline, spec, n_profiles, chart, bound) {
  profiles <- paste0("profile_", seq_len(n_profiles))
  if (is.null(chart)) {
    initial <- bound(.lta_ri_baseline_table(baseline, "initial")$probability)
    transition <- matrix(bound(.lta_ri_baseline_table(baseline, "transitions")$probability),
                         n_profiles, n_profiles, byrow = TRUE)
    # At order 2 that model's logits of the later moves: per pair of the
    # profile before and the current one, the other destinations against
    # staying. One it could not estimate starts at zero.
    second <- if (identical(spec$order, 2L)) {
      limit <- stats::qlogis(bound(1))
      logits <- as.vector(baseline$second_order_coefficients[1L, , , 1L])
      pmin(pmax(ifelse(is.finite(logits), logits, 0), -limit), limit)
    }
    return(list(
      initial = initial, transition = transition, second = second,
      initial_logits = matrix(log(initial[-n_profiles] / initial[n_profiles]), 1L),
      move_logits = matrix(unlist(lapply(seq_len(n_profiles), function(origin) {
        log(transition[origin, -origin] / transition[origin, origin])
      })), 1L)))
  }
  # The logits of the designs, as that model reports them: one row per
  # design column. A logit it could not estimate starts at zero, and none
  # starts beyond the logit of the bound.
  limit <- stats::qlogis(bound(1))
  logits <- function(table, terms, cell, cells) {
    out <- matrix(0, length(terms), length(cells))
    position <- cbind(match(table$term, terms), match(cell, cells))
    kept <- stats::complete.cases(position) & is.finite(table$estimate)
    out[position[kept, , drop = FALSE]] <- table$estimate[kept]
    out
  }
  # With a stayer class, the movers' logits; the stayers have their share
  # and initial distribution.
  class_of <- function(table, stayers) {
    table[(table$group_class == "stayers") == stayers, , drop = FALSE]
  }
  initial_all <- .lta_ri_baseline_table(baseline, "initial_coefficients")
  initial <- class_of(initial_all, FALSE)
  moves <- class_of(.lta_ri_baseline_table(baseline, "transition_coefficients"), FALSE)
  stayer <- if (isTRUE(spec$mover_stayer)) {
    shares <- .lta_ri_baseline_table(baseline, "group_classes")
    share <- bound(shares$weight[shares$group_class == "stayers"])
    staying <- class_of(initial_all, TRUE)
    kept <- staying$estimate[match(profiles[-n_profiles], staying$profile)]
    # A logit that model does not report starts at zero.
    c(stats::qlogis(share),
      pmin(pmax(ifelse(is.finite(kept), kept, 0), -limit), limit))
  }
  move_cells <- unlist(lapply(seq_len(n_profiles), function(origin) {
    sprintf("%s->%s", profiles[origin], profiles[-origin])
  }))
  clip <- function(values) pmin(pmax(values, -limit), limit)
  list(stayer = stayer,
       initial_logits = clip(.lta_chart_matrix(chart$initial, "to_chart") %*%
                               logits(initial, spec$initial_terms, initial$profile,
                                      profiles[-n_profiles])),
       move_logits = clip(.lta_chart_matrix(chart$transition, "to_chart") %*%
                            logits(moves, spec$transition_terms,
                                   sprintf("%s->%s", moves$from, moves$to), move_cells)))
}

#' Move the chain's logits between the fitted and the supplied designs
#'
#' The search runs on designs whose covariate columns are centred and scaled
#' (`.lta_design_chart()`); the estimates are reported for the columns as
#' supplied. The map is linear and the two models are the same.
#'
#' @param theta Packed parameters.
#' @param n_profiles Number of profiles.
#' @param spec Result of `.lta_ri_spec()`.
#' @param chart Result of `.lta_design_chart()`.
#' @param direction `"to_raw"` or `"to_chart"`.
#' @return The packed parameters in the other chart.
#' @noRd
.lta_ri_chart_theta <- function(theta, n_profiles, spec, chart,
                                direction = c("to_raw", "to_chart")) {
  direction <- match.arg(direction)
  blocks <- .lta_ri_blocks(n_profiles, spec)
  moved <- function(positions, part, n_terms) {
    logits <- matrix(theta[positions], n_terms, length(positions) / n_terms, byrow = TRUE)
    as.vector(t(.lta_chart_matrix(part, direction) %*% logits))
  }
  theta[blocks$initial] <- moved(blocks$initial, chart$initial, blocks$n_initial_terms)
  theta[blocks$transition] <- moved(blocks$transition, chart$transition,
                                    blocks$n_transition_terms)
  if (!is.null(spec$extension)) {
    theta <- .lta_rix_chart_theta(theta, n_profiles, spec, chart, direction)
  }
  theta
}

#' A table of the model without the intercept
#' @param baseline A fit of `lta()` without the intercept.
#' @param what `"initial"` or `"transitions"`.
#' @return The table, its rows by profile, or by origin and then destination.
#' @noRd
.lta_ri_baseline_table <- function(baseline, what) {
  get_results(baseline, what)
}

#' Starting values for one start
#'
#' Every start takes its profiles from the model without the intercept, and
#' the starts differ in how much of the dependence between occasions they
#' give to the intercept, which is where the maxima of this model differ:
#'
#' * start 1 keeps that model's profiles and transitions, with loadings 1;
#' * start 2 draws the profiles halfway together, doubles the loadings and
#'   halves the transition logits: more to the intercept, less to the chain;
#' * later odd starts perturb the first, with loadings between 0.3 and 3;
#' * later even starts draw the intercepts afresh around the indicators'
#'   overall level, with loadings between 0.3 and 5 and transitions at
#'   random: maxima where an indicator is almost all intercept lie far from
#'   any profile of the model without it.
#'
#' A loading is in units of the linear predictor: logits or log means, and
#' for a continuous indicator its residual standard deviation without the
#' intercept, of whose variance the loading takes its share.
#'
#' @param baseline The fitted model without the intercept.
#' @param spec Result of `.lta_ri_spec()`, or the names of binary indicators.
#' @param n_profiles Number of profiles.
#' @param start_index Position of the start.
#' @param chart `NULL`, or the chart of the designs' covariate columns; the
#'   start is then for the centred and scaled designs.
#' @return A named packed parameter vector.
#' @noRd
.lta_ri_start <- function(baseline, spec, n_profiles, start_index, chart = NULL) {
  spec <- .lta_ri_as_spec(spec)
  if (!is.null(spec$extension)) {
    return(.lta_rix_start(baseline, spec, n_profiles, start_index, chart))
  }
  n_items <- spec$n_items
  plain <- .lta_ri_baseline(baseline, spec, n_profiles, chart)
  intercepts <- plain$intercepts
  overall <- matrix(colMeans(intercepts), n_profiles, n_items, byrow = TRUE)
  spread <- rep(1, n_items)
  spread[spec$gaussian] <- sqrt(colMeans(plain$variance[, spec$gaussian, drop = FALSE]))
  noise <- function(sd = 1) {
    sweep(matrix(stats::rnorm(length(intercepts), sd = sd), n_profiles, n_items), 2L,
          spread, "*")
  }
  initial_logits <- plain$initial_logits
  move_logits <- plain$move_logits
  # A fresh draw of a covariate's logits is around zero, on the scale of a
  # standard deviation of the covariate.
  slopes <- function(logits, terms, centre) {
    covariate <- !(terms == "(Intercept)" | grepl("^occasion_[0-9]+$", terms))
    logits[covariate, ] <- 0.3 * (logits[covariate, ] - centre)
    logits
  }
  loadings <- rep(1, n_items)
  # The second-order logits follow the first-order ones: halved, perturbed
  # or drawn afresh with them.
  second <- plain$second
  if (!is.null(second)) {
    second <- if (start_index == 2L) {
      0.5 * second
    } else if (start_index > 2L && start_index %% 2L == 1L) {
      0.6 * second + stats::rnorm(length(second), sd = 0.5)
    } else if (start_index > 2L) {
      stats::rnorm(length(second), mean = -1)
    } else second
  }
  if (start_index == 2L) {
    intercepts <- (intercepts + overall) / 2
    loadings <- rep(2, n_items)
    move_logits <- 0.5 * move_logits
  } else if (start_index > 2L && start_index %% 2L == 1L) {
    intercepts <- intercepts + noise()
    loadings <- exp(stats::runif(n_items, log(0.3), log(3)))
    initial_logits <- initial_logits + stats::rnorm(length(initial_logits), sd = 0.5)
    move_logits <- 0.6 * move_logits + stats::rnorm(length(move_logits), sd = 0.5)
  } else if (start_index > 2L) {
    intercepts <- overall + noise(1.5)
    loadings <- exp(stats::runif(n_items, log(0.3), log(5)))
    initial_logits <- slopes(
      matrix(stats::rnorm(length(initial_logits)), nrow(initial_logits)),
      spec$initial_terms, 0)
    move_logits <- slopes(
      matrix(stats::rnorm(length(move_logits), mean = -1), nrow(move_logits)),
      spec$transition_terms, -1)
  }
  # A continuous indicator's variance without the intercept is shared out
  # between the intercept and the residual.
  share <- matrix(1 + loadings^2, n_profiles, n_items, byrow = TRUE)
  variance <- plain$variance / share
  # A start is strictly above the bound, by at least a hundredth of itself.
  variance <- spec$min_variance + pmax(variance - spec$min_variance, variance / 100)
  loadings <- loadings * ifelse(spec$family == "continuous",
                                sqrt(colMeans(variance)), 1)
  # An ordinal indicator's last profile is its reference: a shift of every
  # profile is the same model as a change of the category intercepts.
  category <- lapply(seq_len(n_items), function(item) {
    if (spec$family[item] == "ordinal") {
      plain$category[[item]] +
        (seq_along(plain$category[[item]]) - 1) * intercepts[n_profiles, item]
    }
  })
  reference <- ifelse(spec$family == "ordinal", intercepts[n_profiles, ], 0)
  # The stayers' share and initial distribution, moved a little in the
  # starts that perturb the chain.
  stayer <- plain$stayer
  if (!is.null(stayer) && start_index > 2L) {
    stayer <- stayer + stats::rnorm(length(stayer), sd = 0.5)
  }
  .lta_ri_pack(n_profiles, spec, sweep(intercepts, 2L, reference, "-"), loadings,
               initial_logits, move_logits, category, variance, stayer, second)
}

#' Prepare a random-intercept transition fit without running its starts
#'
#' Called by `.lta_setup()` after it has checked the arguments it shares with
#' the other transition models.
#'
#' @inheritParams lta
#' @param time_values The ordering values `.lta_setup()` read from `time`.
#' @param ordinal,count,variance_model,min_variance As for [lta()].
#' @param transitions,transition_covariates,initial_covariates,mover_stayer,order As
#'   for [lta()].
#' @param measurement_model `"invariant"`, `"occasion"` or `"partial"`; with
#'   `"partial"`, `occasion_items` names the indicators measured per occasion.
#' @param direct_effects,group_covariates,n_group_classes As for [lta()].
#' @param call The public fitting call.
#' @return A prepared start plan for `.lta_run_plan()`.
#' @noRd
.lta_ri_setup <- function(data, vars, id, time, n_profiles, n_starts, max_iter,
                          tol, seed, missing, categorical, min_probability,
                          occasions, select_start, drop_empty, time_values, call,
                          ordinal = character(), count = character(),
                          variance_model = "varying", min_variance = NULL,
                          weights = NULL, transitions = "homogeneous",
                          transition_covariates = character(),
                          initial_covariates = character(), mover_stayer = FALSE,
                          order = 1L,
                          measurement_model = "invariant", occasion_items = NULL,
                          direct_effects = character(),
                          group_covariates = character(), n_group_classes = 1L) {
  if (n_profiles < 2L) {
    stop(errorCondition(
      "`n_profiles` must be at least two; a single profile has nothing to move between.",
      class = "latents_bad_transition", call = NULL))
  }
  # The encoders lay their columns out in the order of `categorical`,
  # `ordinal` and `count`; the parameters are named in the order of `vars`,
  # so each is put in that order first.
  categorical <- intersect(vars, categorical)
  ordinal <- intersect(vars, ordinal)
  count <- intersect(vars, count)
  # A person of weight zero is not part of the sample: its rows do not
  # decide an indicator's categories, are not refused for a missing value
  # and do not set the variance bound, as in the other weighted models. A
  # value such a row holds outside the categories is missing.
  contributing <- .multilpa_contributing_rows(data, weights)
  measurement <- .multilpa_prepare_indicators(data, vars, categorical, missing,
                                              min_probability,
                                              other = c(ordinal, count),
                                              weights = weights)
  wide <- measurement$n_categories != 2L
  if (any(wide)) {
    stop(errorCondition(sprintf(paste(
      "`random_intercept = TRUE` takes an indicator in `categorical` only with",
      "two categories; %s %s more. Name an ordered one in `ordinal`."),
      paste(sprintf("`%s`", names(measurement$n_categories)[wide]), collapse = ", "),
      if (sum(wide) == 1L) "has" else "have"),
      class = "latents_bad_data", call = NULL))
  }
  extra <- .latents_prepare_extra(data, ordinal, count, missing,
                                  contributing = contributing)
  family <- ifelse(vars %in% categorical, "binary",
                   ifelse(vars %in% ordinal, "ordinal",
                          ifelse(vars %in% count, "count", "continuous")))
  n_categories <- rep(NA_integer_, length(vars))
  n_categories[family == "binary"] <- 2L
  n_categories[family == "ordinal"] <- extra$ordinal_categories
  # The bound of the model without the intercept, in the units of the data.
  min_variance <- .latents_resolve_min_variance(min_variance, measurement$x,
                                                if (!all(contributing)) 1 * contributing)
  spec <- .lta_ri_spec(vars, family, n_categories, variance_model, min_variance,
                       order = order)
  values <- matrix(vapply(seq_along(vars), function(item) {
    name <- vars[item]
    as.numeric(switch(family[item],
      binary = measurement$codes[, name], ordinal = extra$ordinal[, name],
      count = extra$count[, name], continuous = measurement$x[, name]))
  }, numeric(nrow(data))), nrow(data), length(vars), dimnames = list(NULL, vars))
  levels <- stats::setNames(lapply(seq_along(vars), function(item) {
    switch(family[item], binary = measurement$encoded$levels[[vars[item]]],
           ordinal = extra$ordinal_levels[[vars[item]]])
  }), vars)
  groups <- .multilpa_prepare_groups(data[[id]])
  layout <- .multilpa_sequence_layout(groups$index, time_values, groups$n, occasions)
  if (layout$n_occasions < 2L) {
    stop(errorCondition(
      "No group is observed at two occasions, so no transition can be estimated.",
      class = "latents_bad_transition", call = NULL))
  }
  if (!any(.lta_occupied_occasions(layout, values, NULL, NULL,
                                   if (!all(contributing)) 1 * contributing)[-1L])) {
    stop(errorCondition(paste(
      "No occasion after the first has an observed indicator, so no transition",
      "can be estimated."), class = "latents_bad_transition", call = NULL))
  }
  # One initial distribution and one transition matrix need no design;
  # transitions per move and covariates take those of the model without the
  # intercept, which checks them (rank, gaps inside a span).
  # Measurement per occasion, direct effects and group classes
  # (R/lta-random-intercept-options.R) are written on the designs too.
  if (order == 2L && layout$n_occasions < 3L) {
    stop(errorCondition("Second-order transitions require at least three occasions.",
                        class = "latents_bad_transition", call = NULL))
  }
  # The model of this file has a second-order chain without a design, and a
  # stayer class without covariates of the initial logits. A second-order
  # chain with transitions per occasion or covariates, a stayer class with
  # covariates of the initial logits, and the two together are written in the
  # model with options, as is either beside an option.
  n_covariates <- length(transition_covariates) + length(initial_covariates)
  general <- (order == 2L && (!identical(transitions, "homogeneous") || n_covariates > 0L ||
                                isTRUE(mover_stayer))) ||
    (isTRUE(mover_stayer) && length(initial_covariates) > 0L)
  options <- .lta_rix_prepare(data, vars, layout, groups, measurement_model,
                              occasion_items, direct_effects, group_covariates,
                              n_group_classes, values, contributing,
                              mover_stayer = isTRUE(mover_stayer), always = general)
  designed <- !identical(transitions, "homogeneous") || isTRUE(mover_stayer) ||
    n_covariates > 0L || !is.null(options)
  sampling_weights <- .latents_sampling_weights(data, weights, groups$index, groups$n)
  chain <- NULL
  chart <- NULL
  if (designed) {
    .lta_check_covariate_gaps(layout, groups, time_values, transition_covariates)
    used <- .lta_used_rows(layout, values, NULL, NULL, sampling_weights)
    raw <- .lta_designs(layout, .lta_covariate_matrix(data, transition_covariates),
                        .lta_covariate_matrix(data, initial_covariates), transitions,
                        order = order, used = used)
    raw$group <- options$designs$group
    chart <- .lta_design_chart(raw, layout, used)
    chart$direct <- options$direct_chart
    chain <- .lta_ri_chain_design(raw)
    second_terms <- NULL
    if (order == 2L) {
      # The first move reads the first-order logits, the later ones the
      # second-order logits: each block has its own designs and chart.
      blocks <- .lta_rix_split_designs(raw$transition, chart$transition)
      chain$transition <- blocks$first
      chain$second <- blocks$second
      chart$transition <- blocks$first_chart
      chart$second <- blocks$second_chart
      second_terms <- colnames(blocks$second[[1L]])
    }
    spec <- .lta_ri_spec(vars, family, n_categories, variance_model, min_variance,
                         initial_terms = colnames(raw$initial),
                         transition_terms = colnames(chain$transition[[1L]]),
                         mover_stayer = mover_stayer, order = order)
    spec$second_terms <- second_terms
    if (!is.null(options)) {
      spec$extension <- options$extension
      spec$extension$blocks <- .lta_rix_blocks(n_profiles, spec)
    }
  }
  n_parameters <- as.integer(.lta_ri_blocks(n_profiles, spec)$n)
  # Indicators with categories give the longest sequence a finite number of
  # response patterns, one of them fixed by the others: no more parameters
  # can be told apart, whatever the sample. A count or a continuous
  # indicator sets no such limit.
  log2_patterns <- layout$n_occasions * sum(log2(n_categories))
  if (!is.na(log2_patterns) && log2(n_parameters + 1) > log2_patterns) {
    stop(errorCondition(sprintf(paste(
      "%d occasions of these indicators have %.0f free response patterns,",
      "fewer than the %d parameters of this model."), layout$n_occasions,
      2^log2_patterns - 1, n_parameters),
      class = "latents_unidentified", call = NULL))
  }
  .latents_local_seed(seed)
  # One weight per person, scaled to sum to the number of persons with a
  # positive weight: the pseudo log likelihood stays on the sample's scale.
  # The designs as supplied; the search runs on their covariate columns
  # centred and scaled, the same model in a chart quasi-Newton handles.
  design_raw <- .lta_ri_design(values, layout, spec, sampling_weights, chain,
                               options$designs)
  design <- design_raw
  if (designed) {
    fitted <- .lta_chart_designs(design_raw$chain[c("initial", "transition")], chart)
    design$chain[c("initial", "transition")] <- fitted[c("initial", "transition")]
    if (!is.null(design_raw$chain$second)) {
      design$chain$second <- .lta_chart_designs(
        list(initial = design_raw$chain$initial, transition = design_raw$chain$second),
        list(initial = chart$initial, transition = chart$second))$transition
    }
    design$extension <- .lta_rix_chart_design(design_raw$extension, chart)
  }
  # The model without the intercept gives the first start and the fit the
  # intercept is compared with. Its warnings describe that auxiliary fit, not
  # the one reported, and its estimates only start the search.
  # The auxiliary fit draws its starts from the rows in the order it is
  # given them, and leaves the random numbers the starts of this model are
  # drawn from. It is given the rows by person and then time, so that
  # neither depends on the order of the rows of `data`; rows already in that
  # order are passed as they are.
  canonical <- order(data[[id]], time_values, method = "radix")
  baseline <- withCallingHandlers(
    .lta_run_plan(.lta_setup(
      data[canonical, , drop = FALSE], vars, id, n_profiles, time, variance_model = variance_model,
      min_variance = min_variance, n_starts = n_starts, max_iter = max_iter, tol = tol, missing = missing,
      categorical = categorical, min_probability = min_probability,
      occasions = occasions, select_start = select_start, ordinal = ordinal,
      count = count, drop_empty = drop_empty, weights = weights, call = call,
      transitions = transitions, transition_covariates = transition_covariates,
      initial_covariates = initial_covariates, mover_stayer = mover_stayer,
      order = order,
      measurement = switch(measurement_model, partial = list(occasion = occasion_items),
                           measurement_model),
      direct_effects = direct_effects, group_covariates = group_covariates,
      n_group_classes = n_group_classes), 1L),
    warning = function(condition) {
      if (any(grepl("^latents_", class(condition)))) invokeRestart("muffleWarning")
    })
  initial <- .latents_prepare_starts(n_starts, function(start_index) {
    .lta_ri_start(baseline, spec, n_profiles, start_index, chart)
  })
  n_observed <- .latents_observed_values(
    values, row_weights = if (!all(contributing)) 1 * contributing)
  # A start stops, and two starts tie, at the larger of `tol` and the error
  # the integral is allowed while the starts are compared, both per observed
  # value: no smaller difference of log likelihoods means anything.
  context <- list(
    design = design, design_raw = design_raw, chart = chart,
    transitions = transitions, transition_covariates = transition_covariates,
    initial_covariates = initial_covariates, mover_stayer = isTRUE(mover_stayer),
    order = as.integer(order),
    measurement_model = measurement_model, occasion_items = occasion_items,
    direct_effects = direct_effects, group_covariates = group_covariates,
    n_profiles = as.integer(n_profiles), max_iter = max_iter,
    tol = max(tol, .lta_ri_search_accuracy()), requested_tol = tol,
    n_observed = n_observed, n_starts = n_starts, screen = NULL,
    select_start = select_start, structure = NULL, call = call, vars = vars,
    id = id, time = time, time_values = time_values, groups = groups,
    layout = layout, occasions = occasions, missing = missing,
    values = values, spec = spec, levels = levels,
    min_probability = min_probability, drop_empty = drop_empty,
    n_parameters = n_parameters, row_names = rownames(data),
    weights = weights, sampling_weights = sampling_weights,
    contributing = contributing,
    baseline = list(log_likelihood = baseline$log_likelihood,
                    n_parameters = baseline$n_parameters,
                    converged = baseline$converged))
  .lta_plan(context, initial, .lta_ri_run_start, .lta_ri_finalise,
            c("design", "n_profiles", "max_iter", "tol", "n_observed"),
            n_observed = n_observed)
}

#' Accepted integration error per observed value while starts are compared
#' @return `1e-7`; the reported fit is integrated to a hundredth of it.
#' @noRd
.lta_ri_search_accuracy <- function() 1e-7

#' Run one random-intercept start
#' @param start_index Original start index.
#' @param initial Starting values.
#' @param pause,resume Unused: these fits are not screened.
#' @param context Forced inputs from setup.
#' @return One start attempt.
#' @noRd
.lta_ri_run_start <- function(start_index, initial, pause = Inf, resume = NULL,
                              context) {
  scale <- max(1, context$n_observed)
  .lta_ri_maximise(initial, context$design, context$n_profiles, context$max_iter,
                   tolerance = context$tol * scale,
                   accuracy = .lta_ri_search_accuracy() * scale)
}

#' Assemble the fitted random-intercept transition model
#' @param starts The shared start-selection result.
#' @param context Evaluated setup inputs.
#' @return A `multilpa_ri_lta` fit.
#' @noRd
.lta_ri_finalise <- function(starts, context) {
  design <- context$design
  layout <- context$layout
  groups <- context$groups
  n_profiles <- context$n_profiles
  items <- context$vars
  attempts <- starts$attempts
  valid <- starts$valid
  # A start whose integral did not settle to the accuracy the starts are
  # compared with has a log likelihood known only to within its integration
  # error: on too coarse a rule the sum can exceed the maximum of the
  # likelihood. Beside a start that settled it is compared by the least its
  # log likelihood can be, so it wins only when it is ahead by more than that
  # error. When all settled, or none did, this is the shared selection.
  scale <- max(1, context$n_observed)
  errors <- vapply(attempts, function(attempt) {
    as.numeric(attempt$quadrature_error %||% NA_real_)
  }, numeric(1))
  settled <- valid & !is.na(errors) & errors <= .lta_ri_search_accuracy() * scale
  if (any(settled) && !all(settled[valid])) {
    least <- ifelse(settled, starts$scores,
                    ifelse(is.finite(errors), starts$scores - errors, -Inf))
    starts$best_start <- .multilpa_select_start(
      least, starts$converged, context$select_start, tie = context$tol * scale)
  }
  best <- attempts[[starts$best_start]]
  blocks <- .lta_ri_blocks(n_profiles, design$spec)
  # The likelihood is the same when every loading changes sign, the random
  # intercept changing sign with them; the loadings are reported with a
  # positive sum.
  if (sum(best$theta[blocks$loadings]) < 0) {
    best$theta[blocks$loadings] <- -best$theta[blocks$loadings]
    best$location$centre <- -best$location$centre
  }
  # A hundredth of the error the starts were compared with.
  accuracy <- .lta_ri_search_accuracy() / 100 * max(1, context$n_observed)
  # With `max_iter = 0` the starting values are reported as they are, on a
  # rule that integrates them as accurately as a fit.
  finished <- .lta_ri_finish(best, design, n_profiles, accuracy,
                             max_steps = if (context$max_iter > 0L) 8L else 0L)
  theta <- finished$theta
  at <- finished$at
  # The search and the Newton steps ran on centred and scaled covariates,
  # where a difference step is of the size of every parameter. The model is
  # the same for the designs as supplied: the estimates are moved there, and
  # the scores and the information with them, by the linear map between the
  # two (`theta_chart = to_chart %*% theta`).
  if (!is.null(context$chart)) {
    to_chart <- vapply(seq_along(theta), function(index) {
      .lta_ri_chart_theta(replace(numeric(length(theta)), index, 1), n_profiles,
                          design$spec, context$chart, "to_chart")
    }, numeric(length(theta)))
    theta <- .lta_ri_chart_theta(theta, n_profiles, design$spec, context$chart, "to_raw")
    at$evaluation$unit_scores <- at$evaluation$unit_scores %*% to_chart
    if (!is.null(finished$information)) {
      finished$information <- crossprod(to_chart, finished$information %*% to_chart)
    }
    design <- context$design_raw
  }
  parameters <- .lta_ri_unpack(theta, n_profiles, design$spec)
  profile_names <- paste0("profile_", seq_len(n_profiles))
  dimnames(parameters$intercepts) <- list(profile_names, items)
  loadings <- stats::setNames(parameters$loadings, items)
  # With designs, the probabilities averaged over the persons: the initial
  # ones over all, those of a move over the persons who make it.
  averaged <- if (!is.null(design$spec$extension)) {
    .lta_rix_chain_average(parameters, design)
  } else if (!is.null(design$chain)) {
    .lta_ri_chain_average(parameters, design$chain, design$weights, design$within)
  }
  by_occasion <- !is.null(design$chain) &&
    (!identical(context$transitions, "homogeneous") || !design$chain$transition_shared)
  initial <- stats::setNames(averaged$initial %||% exp(parameters$log_initial),
                             profile_names)
  transition <- averaged$pooled %||% exp(parameters$log_transition)
  dimnames(transition) <- list(profile_names, profile_names)
  # Posterior quantities: each pattern's nodes carry the posterior of its
  # intercept, and each node the posterior of the states given the intercept.
  node_posterior <- at$evaluation$node_posterior
  pattern_states <- at$evaluation$states
  subject_posteriors <- matrix(NA_real_, layout$n_observations, n_profiles,
                               dimnames = list(context$row_names, profile_names))
  placed <- do.call(rbind, lapply(seq_len(layout$n_occasions), function(occasion) {
    rows <- layout$slot[, occasion]
    cbind(rows, pattern_states[[occasion]][design$pattern_of_group, , drop = FALSE])[
      !is.na(rows), , drop = FALSE]
  }))
  subject_posteriors[placed[, 1L], ] <- placed[, -1L, drop = FALSE]
  # A row with no observed indicator is not classified, and a group without
  # one has no estimate of its intercept, as in the model without it.
  observed_per_row <- rowSums(!is.na(context$values))
  classified <- observed_per_row > 0L
  subject_posteriors[!classified, ] <- NA_real_
  subject_profiles <- rep(NA_integer_, layout$n_observations)
  subject_profiles[classified] <- max.col(
    subject_posteriors[classified, , drop = FALSE], ties.method = "first")
  informative_group <- seq_len(groups$n) %in% groups$index[classified]
  # A person of weight zero is classified but is not part of the sample: its
  # rows are in no count, as in the other weighted transition models.
  informative <- classified & context$contributing
  intercept_mean <- rowSums(node_posterior * at$grid$eta)
  intercept_sd <- sqrt(pmax(rowSums(node_posterior * (at$grid$eta - intercept_mean)^2), 0))
  transition_counts <- matrix(
    colSums(design$weights * at$evaluation$moves), n_profiles, n_profiles,
    dimnames = list(profile_names, profile_names))
  log_likelihood <- at$log_likelihood
  n_parameters <- context$n_parameters
  n_informative_groups <- sum(informative_group)
  counted_rows <- if (isTRUE(context$drop_empty)) informative else
    rep(TRUE, layout$n_observations)
  group_sample_size <- if (isTRUE(context$drop_empty)) n_informative_groups else groups$n
  # A person of weight zero is not part of a weighted sample.
  if (!is.null(context$sampling_weights)) {
    group_sample_size <- sum(context$sampling_weights > 0 &
                               (informative_group | !isTRUE(context$drop_empty)))
  }
  start_table <- do.call(rbind, lapply(seq_along(attempts), function(start_index) {
    attempt <- attempts[[start_index]]
    ok <- valid[start_index]
    data.frame(start = start_index, log_likelihood = starts$scores[start_index],
               converged = if (ok) attempt$converged else FALSE,
               iterations = if (ok) attempt$iterations else NA_integer_,
               n_nodes = if (ok) attempt$n_nodes else NA_integer_,
               quadrature_error = if (ok) attempt$quadrature_error else NA_real_,
               error = if (ok) NA_character_ else attempt$error,
               selected = start_index == starts$best_start)
  }))
  replication_tolerance <- .latents_replication_tolerance(context$n_observed)
  # A model with options: what its fit holds beyond the others.
  options <- if (!is.null(design$spec$extension)) {
    .lta_rix_finish(parameters, design, at$evaluation, context, informative_group)
  }
  # The stayer class of a model with options is held by its own fields.
  plain_stayer <- isTRUE(context$mover_stayer) && is.null(design$spec$extension)
  probability_boundary <- any(c(initial, transition, unlist(averaged$transition),
                                options$probabilities,
                                if (plain_stayer) {
                                  exp(c(parameters$log_classes,
                                        parameters$log_stayer_initial))
                                },
                                if (!is.null(parameters$log_second)) {
                                  exp(parameters$log_second)
                                }) <= 1e-6)
  # At order 2: pairs (the profile before, the current one) by destinations.
  pair_names <- paste(rep(profile_names, each = n_profiles),
                      rep(profile_names, times = n_profiles), sep = ".")
  # Within twice the bound: a profile fits one value of an indicator.
  floor <- design$spec$min_variance
  variance_boundary <- floor > 0 &&
    any(parameters$variance[, design$spec$gaussian] <= 2 * floor)
  estimated <- context$max_iter > 0L
  singular <- estimated && is.null(finished$information)
  # The start converged, and the estimates it led to pass the checks made of
  # them: the integral settled, and a zero score where the Newton steps ran.
  settled <- finished$quadrature_error <= accuracy
  stationary <- singular || finished$max_score <= 1e-3
  converged <- isTRUE(best$converged) && settled && stationary
  result <- structure(list(
    call = context$call, vars = items, spec = design$spec,
    categorical = items[design$spec$family == "binary"],
    categorical_levels = context$levels, id = context$id, time = context$time,
    time_values = context$time_values, group_ids = groups$ids,
    group_values = groups$values, group_index = groups$index,
    n_groups = groups$n, n_observations = layout$n_observations,
    n_informative = sum(informative), informative = informative,
    n_informative_groups = n_informative_groups, drop_empty = context$drop_empty,
    n_occasions = layout$n_occasions, occasions = context$occasions,
    sequence_lengths = stats::setNames(layout$span, groups$ids),
    missing = context$missing, n_profiles = n_profiles,
    coefficients = theta, intercepts = parameters$intercepts, loadings = loadings,
    initial_probabilities = initial, transition_probabilities = transition,
    category_intercepts = stats::setNames(parameters$category, items),
    variances = structure(parameters$variance, dimnames = list(profile_names, items)),
    transition_counts = transition_counts,
    transitions = context$transitions %||% "homogeneous",
    transition_covariates = context$transition_covariates %||% character(),
    initial_covariates = context$initial_covariates %||% character(),
    chain = design$chain, by_occasion = by_occasion,
    mover_stayer = isTRUE(context$mover_stayer),
    order = context$order %||% 1L,
    # At order 2, `transition_probabilities` are those of the first move and
    # these of the later ones; the counts are the expected moves after the
    # first.
    second_order_probabilities = if (!is.null(parameters$log_second)) {
      structure(exp(parameters$log_second), dimnames = list(pair_names, profile_names))
    },
    second_order_counts = if (!is.null(parameters$log_second)) {
      matrix(colSums(design$weights * at$evaluation$pair_moves), n_profiles^2, n_profiles,
             dimnames = list(pair_names, profile_names))
    },
    stayer_probability = if (plain_stayer) {
      exp(parameters$log_classes[2L])
    },
    stayer_initial_probabilities = if (plain_stayer) {
      stats::setNames(exp(parameters$log_stayer_initial), profile_names)
    },
    # Each unit's posterior probability of being a stayer.
    stayer_posteriors = if (plain_stayer) {
      ifelse(informative_group,
             rowSums(at$evaluation$stayer_states)[design$pattern_of_group], NA_real_)
    },
    pattern_within = design$within, pattern_of_group = design$pattern_of_group,
    transition_probabilities_by_occasion = if (by_occasion) {
      lapply(averaged$transition, function(cells) {
        structure(cells, dimnames = list(profile_names, profile_names))
      })
    },
    transition_counts_by_occasion = if (by_occasion) {
      lapply(at$evaluation$moves_by_occasion, function(moves) {
        matrix(colSums(design$weights * moves), n_profiles, n_profiles,
               dimnames = list(profile_names, profile_names))
      })
    },
    subject_posteriors = subject_posteriors,
    subject_profiles = subject_profiles,
    random_intercepts = data.frame(
      estimate = ifelse(informative_group, intercept_mean[design$pattern_of_group],
                        NA_real_),
      standard_deviation = ifelse(informative_group,
                                  intercept_sd[design$pattern_of_group], NA_real_)),
    information = if (estimated) finished$information,
    unit_scores = at$evaluation$unit_scores, pattern_weights = design$weights,
    pattern_square_weights = design$square_weights,
    weights = context$weights, sampling_weights = context$sampling_weights,
    log_likelihood = log_likelihood, n_parameters = n_parameters,
    aic = -2 * log_likelihood + 2 * n_parameters,
    bic = -2 * log_likelihood + log(group_sample_size) * n_parameters,
    bic_individual = -2 * log_likelihood + log(sum(counted_rows)) * n_parameters,
    group_sample_size = group_sample_size,
    converged = converged, iterations = best$iterations,
    log_likelihood_history = best$history, newton_steps = finished$steps,
    max_score = finished$max_score, n_nodes = finished$n_nodes,
    quadrature_error = finished$quadrature_error, quadrature_accuracy = accuracy,
    starts = start_table, best_start = starts$best_start,
    n_failed_starts = sum(!valid),
    boundary = probability_boundary || variance_boundary || singular,
    probability_boundary = probability_boundary,
    variance_boundary = variance_boundary, singular_information = singular,
    n_best_replicated = sum(valid & abs(starts$scores - best$expectation$log_likelihood) <=
                              replication_tolerance),
    replication_tolerance = replication_tolerance, baseline = context$baseline,
    n_starts = as.integer(context$n_starts), select_start = context$select_start,
    max_iter = as.integer(context$max_iter), tol = context$requested_tol,
    min_probability = context$min_probability), class = "multilpa_ri_lta")
  result[names(options$fields)] <- options$fields
  if (any(!valid)) {
    warning(warningCondition(sprintf(
      paste("%d of %d starts failed; read their messages with",
            "get_results(fit, \"starts\")."), sum(!valid), length(attempts)),
      class = "latents_failed_starts", call = NULL))
  }
  if (!best$converged && context$max_iter > 0L) {
    warning(warningCondition(
      "The best start did not converge; increase max_iter and inspect starts.",
      class = "latents_unconverged", call = NULL))
  }
  if (log_likelihood < context$baseline$log_likelihood - replication_tolerance) {
    warning(warningCondition(sprintf(paste(
      "The log likelihood (%.4f) is below that of the model without the random",
      "intercept (%.4f), which this model contains: no start reached the",
      "maximum. Increase n_starts."), log_likelihood,
      context$baseline$log_likelihood), class = "latents_unconverged", call = NULL))
  }
  if (estimated && !stationary) {
    warning(warningCondition(sprintf(paste(
      "The largest derivative of the log likelihood at the reported estimates",
      "is %.2g, not zero: they are not at a maximum."), finished$max_score),
      class = "latents_unconverged", call = NULL))
  }
  if (!settled) {
    warning(warningCondition(sprintf(paste(
      "The log likelihood still moves by %.2g when the %d quadrature nodes are",
      "doubled; the integral over the random intercept is not settled."),
      finished$quadrature_error, finished$n_nodes),
      class = "latents_unconverged", call = NULL))
  }
  if (probability_boundary) {
    warning(warningCondition(paste(
      "An initial or transition probability is at its numerical boundary;",
      "Wald inference is withheld."), class = "latents_boundary", call = NULL))
  } else if (variance_boundary) {
    warning(warningCondition(paste(
      "A residual variance is at its lower bound `min_variance`: a profile sits",
      "on one value of an indicator. Wald inference is withheld;",
      "`variance_model = \"equal\"` gives the profiles one variance."),
      class = "latents_boundary", call = NULL))
  } else if (singular) {
    warning(warningCondition(paste(
      "The observed information is not positive definite: a parameter is not",
      "determined by these data, and standard errors are withheld."),
      class = "latents_boundary", call = NULL))
  }
  result
}
