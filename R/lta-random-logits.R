# Latent transition models with normal random effects of clusters on the
# initial and transition logits (a two-level latent transition model with
# continuous between-level effects; Mplus User's Guide example 10.12).
#
# Persons i (the units of `id`) are nested in clusters j. Given the cluster's
# standard normal effects z_j (one or two), a person follows the latent
# transition model of R/lta-engine.R with its logit intercepts moved:
#
#   initial logit of profile s against the last:  x0_i' b0_s  + (G Lambda z_j)_s
#   logit of the move k -> l against staying:     x_it' b_kl  + (G Lambda z_j)_kl
#
# Lambda (random coefficients by effects) holds the loadings and G is the
# known design that carries a random coefficient to the logits it moves:
# `"initial"` one coefficient per initial logit, `"transition"` one per move,
# `"destination"` one per profile but the last, moving the log odds of that
# destination against the last profile from every origin (the move k -> l by
# g_l - g_k, Mplus's random intercept of `c2#l`). One kind of coefficient has
# one effect with a loading per coefficient; `"initial"` with one of the
# others has two effects, the second loading on the transition coefficients
# only, so the two kinds have variances and a covariance (Mplus's
# `c2#1 ON c1#1` on the between level).
#
# A cluster's likelihood is the integral over z of the product of its
# persons' transition likelihoods (each the forward recursion over the
# person's occasions),
#
#   L_j = integral phi(z) prod_{i in j} L_i(z) dz,
#
# by adaptive Gauss-Hermite quadrature (R/quadrature-multi.R): a whole
# product rule centred at the mode of the cluster's integrand and scaled by
# its curvature there, placed afresh at every evaluation; an integrand with
# several modes is integrated over all of them (the modes' normal
# approximations mixed as the proposal, as R/multilevel-random.R). The scores
# are Fisher's identity at the nodes; estimation is quasi-Newton on the
# adaptive log likelihood, as for the cluster random-effect mixtures.
#
# References:
#   Asparouhov, T., & Muthen, B. (2008). Multilevel mixture models. In G. R.
#     Hancock & K. M. Samuelsen (Eds.), Advances in latent variable mixture
#     models (pp. 27-51). Information Age.
#   Altman, R. M. (2007). Mixed hidden Markov models: an extension of the
#     hidden Markov model to the longitudinal data setting. Journal of the
#     American Statistical Association, 102, 201-210.
#   Liu, Q., & Pierce, D. A. (1994). A note on Gauss-Hermite quadrature.
#     Biometrika, 81, 624-629.

#' The random coefficients of the logits and the effects they load on
#'
#' @param kinds `"initial"`, `"transition"` and `"destination"`, in the
#'   order initial first; at most one of the last two.
#' @param n_profiles Number of profiles.
#' @return A list with `kinds`, `design` (logit intercepts by random
#'   coefficients: the initial logits, then the moves by origin and
#'   destination, as the engine orders them), `labels` (one row per random
#'   coefficient: `effect`, `from`, `to`, `name`), `pattern` (random
#'   coefficients by effects: which loadings are free) and `n_random`.
#' @noRd
.lrl_effects <- function(kinds, n_profiles) {
  profiles <- seq_len(n_profiles)
  n_free <- n_profiles - 1L
  moves <- expand.grid(to = profiles, from = profiles)
  moves <- moves[moves$from != moves$to, , drop = FALSE]
  n_logits <- n_free + nrow(moves)
  name <- function(k) sprintf("profile_%d", k)
  pieces <- lapply(kinds, function(kind) {
    if (identical(kind, "initial")) {
      design <- rbind(diag(n_free), matrix(0, nrow(moves), n_free))
      labels <- data.frame(effect = kind, from = NA_character_, to = name(seq_len(n_free)),
                           name = sprintf("initial.%s", name(seq_len(n_free))))
    } else if (identical(kind, "transition")) {
      design <- rbind(matrix(0, n_free, nrow(moves)), diag(nrow(moves)))
      labels <- data.frame(effect = kind, from = name(moves$from), to = name(moves$to),
                           name = sprintf("transition.%s->%s", name(moves$from),
                                          name(moves$to)))
    } else {
      # The move k -> l takes g_l - g_k, with g of the last profile zero.
      toward <- outer(moves$to, seq_len(n_free), `==`) -
        outer(moves$from, seq_len(n_free), `==`)
      design <- rbind(matrix(0, n_free, n_free), toward)
      labels <- data.frame(effect = kind, from = NA_character_, to = name(seq_len(n_free)),
                           name = sprintf("destination.%s", name(seq_len(n_free))))
    }
    list(design = design, labels = labels)
  })
  design <- do.call(cbind, lapply(pieces, `[[`, "design"))
  labels <- do.call(rbind, lapply(pieces, `[[`, "labels"))
  n_random <- length(kinds)
  pattern <- matrix(TRUE, nrow(labels), n_random)
  if (n_random == 2L) pattern[labels$effect == kinds[[1L]], 2L] <- FALSE
  stopifnot("one row of the design per logit intercept" = nrow(design) == n_logits)
  list(kinds = kinds, design = design, labels = labels, pattern = pattern,
       n_random = n_random)
}

#' The specification of a transition model with random logits
#'
#' @param base The model without random effects: a `multilpa_lta` fit of the
#'   general engine with one group class, whose data, layout and logit
#'   designs (in the covariates' own units) the model shares.
#' @param cluster Each person's cluster, 1..C.
#' @param effects From `.lrl_effects()`.
#' @param integration_points Nodes per effect.
#' @return The specification: the data (`slot`, `within`, the designs), the
#'   measurement `blocks`, the map from free logit coefficients to all of
#'   them, the `rule`, and the `names`, `lower` bounds and `index` of the
#'   packed vector (the blocks, the free logit coefficients, the loadings).
#' @noRd
.lrl_spec <- function(base, cluster, effects, integration_points = 15L) {
  n_profiles <- as.integer(base$n_profiles)
  layout <- base$layout
  n_rows <- nrow(base$x)
  stopifnot(
    "`cluster` must give one cluster per person" =
      length(cluster) == nrow(layout$slot) && !anyNA(cluster),
    "the model without random effects must have one group class" =
      base$n_group_classes == 1L)
  values <- sweep(base$x, 2L, base$centers %||% rep(0, ncol(base$x)), "+")
  colnames(values) <- base$continuous
  blocks <- c(
    if (!is.null(base$codes) && ncol(base$codes) > 0L) {
      list(.mlr_block_categorical(base$codes, base$categorical_levels, n_profiles))
    },
    if (ncol(values) > 0L) {
      list(.mlr_block_gaussian(values, n_profiles, base$variance_model,
                               base$min_variance))
    })
  block_names <- lapply(blocks, function(block) {
    sub("class_([0-9]+)", "profile_\\1", block$names)
  })
  initial_terms <- colnames(base$designs$initial)
  transition_terms <- colnames(base$designs$transition[[1L]])
  n_free <- n_profiles - 1L
  profile <- function(k) sprintf("profile_%d", k)
  map <- if (is.null(base$ties)) {
    diag(length(initial_terms) * n_free + length(transition_terms) * n_free * n_profiles)
  } else base$ties$map
  moves <- expand.grid(to = seq_len(n_profiles), from = seq_len(n_profiles))
  moves <- moves[moves$from != moves$to, , drop = FALSE]
  full_names <- c(
    as.vector(outer(initial_terms, seq_len(n_free), function(term, s) {
      sprintf("initial.%s.%s", profile(s), term)
    })),
    unlist(lapply(seq_len(nrow(moves)), function(r) {
      sprintf("transition.%s->%s.%s", profile(moves$from[r]), profile(moves$to[r]),
              transition_terms)
    })))
  full_terms <- c(rep(initial_terms, n_free), rep(transition_terms, nrow(moves)))
  # A free coefficient is named by the first logit it sets; a destination
  # effect, which sets several with either sign, by its covariate and profile.
  first <- apply(map != 0, 2L, function(column) which(column)[[1L]])
  shared <- colSums(map != 0) > 1L
  logit_names <- full_names[first]
  additive <- if (is.null(base$ties)) character() else
    unique(base$ties$table$term[base$ties$table$parameter == "destination"])
  if (any(shared)) {
    logit_names[shared] <- unlist(lapply(additive, function(term) {
      sprintf("destination.%s.%s", profile(seq_len(n_free)), term)
    }))
  }
  stopifnot("every shared coefficient is a destination effect" =
              sum(shared) == length(additive) * n_free)
  loading_at <- which(effects$pattern, arr.ind = TRUE)
  loading_names <- sprintf("loading.%s.effect_%d", effects$labels$name[loading_at[, 1L]],
                           loading_at[, 2L])
  sizes <- c(lengths(block_names), length(logit_names), length(loading_names))
  ends <- cumsum(sizes)
  starts <- ends - sizes
  n_blocks <- length(blocks)
  index <- list(
    blocks = lapply(seq_len(n_blocks), function(b) starts[b] + seq_len(sizes[b])),
    logits = starts[n_blocks + 1L] + seq_len(sizes[n_blocks + 1L]),
    loadings = starts[n_blocks + 2L] + seq_len(sizes[n_blocks + 2L]))
  row_person <- integer(n_rows)
  placed <- !is.na(layout$slot)
  row_person[layout$slot[placed]] <- row(layout$slot)[placed]
  n_clusters <- max(cluster)
  list(n_profiles = n_profiles, n_units = nrow(layout$slot), n_rows = n_rows,
       n_occasions = layout$n_occasions, slot = layout$slot, within = layout$within,
       cluster = as.integer(cluster), n_clusters = as.integer(n_clusters),
       row_cluster = as.integer(cluster)[row_person],
       blocks = blocks, initial = base$designs$initial,
       transition = base$designs$transition, map = map,
       logit_terms = full_terms, effects = effects, n_random = effects$n_random,
       loading_at = loading_at, integration_points = as.integer(integration_points),
       rule = .agh_rule(integration_points, effects$n_random),
       names = c(unlist(block_names), logit_names, loading_names),
       lower = c(unlist(lapply(blocks, `[[`, "lower")),
                 rep(-Inf, length(logit_names) + length(loading_names))),
       index = index, multimodal = FALSE)
}

#' Unpack the vector of a transition model with random logits
#' @param spec The specification.
#' @param theta The packed vector.
#' @return A list with `blocks` (each block's parameters), `initial` (terms
#'   by initial logits), `transition` (terms by moves), `loadings` (random
#'   coefficients by effects) and `shift` (logit intercepts by effects: what a
#'   unit of each effect adds to each logit).
#' @noRd
.lrl_unpack <- function(spec, theta) {
  n_free <- spec$n_profiles - 1L
  coefficients <- drop(spec$map %*% theta[spec$index$logits])
  p0 <- ncol(spec$initial)
  n_initial <- p0 * n_free
  loadings <- matrix(0, nrow(spec$effects$pattern), spec$n_random)
  loadings[spec$loading_at] <- theta[spec$index$loadings]
  list(blocks = lapply(spec$index$blocks, function(at) theta[at]),
       initial = matrix(coefficients[seq_len(n_initial)], p0),
       transition = matrix(coefficients[-seq_len(n_initial)], ncol(spec$transition[[1L]])),
       loadings = loadings, shift = spec$effects$design %*% loadings)
}

#' What an evaluation needs that does not depend on the random effects
#' @param spec,parts The specification and the unpacked parameters.
#' @return A list with `density` (per occasion, persons by profiles: the
#'   measurement density of the person's row, each row scaled by its
#'   largest; ones where the person has no row), `constant` (per person, the
#'   log of what was scaled out), and the logits' fixed parts `initial`
#'   (persons by initial logits) and `transition` (per move's occasion,
#'   persons by moves).
#' @noRd
.lrl_context <- function(spec, parts) {
  log_density <- Reduce(`+`, lapply(seq_along(spec$blocks), function(b) {
    spec$blocks[[b]]$log_density(parts$blocks[[b]])
  }))
  largest <- log_density[cbind(seq_len(spec$n_rows), max.col(log_density, "first"))]
  scaled <- exp(log_density - largest)
  density <- lapply(seq_len(spec$n_occasions), function(t) {
    rows <- spec$slot[, t]
    out <- matrix(1, spec$n_units, spec$n_profiles)
    out[!is.na(rows), ] <- scaled[rows[!is.na(rows)], ]
    out
  })
  observed <- !is.na(spec$slot)
  constant <- drop(rowsum(largest[spec$slot[observed]], row(spec$slot)[observed],
                          reorder = TRUE))
  stopifnot("every person has a row" = length(constant) == spec$n_units)
  list(density = density, constant = unname(constant),
       initial = spec$initial %*% parts$initial,
       transition = lapply(spec$transition, function(design) design %*% parts$transition))
}

#' Row-wise softmax of a matrix of logits
#' @param logits Persons by categories.
#' @return The probabilities, each row summing to one.
#' @noRd
.lrl_softmax <- function(logits) {
  shifted <- exp(logits - logits[cbind(seq_len(nrow(logits)), max.col(logits, "first"))])
  shifted / rowSums(shifted)
}

#' Every person's transition likelihood given the clusters' logit shifts
#'
#' The scaled forward recursion over the occasions, for every person at
#' once; with `backward`, the backward recursion and the derivative of each
#' person's log likelihood in its logits (the posterior probability of an
#' initial profile or a move, less its probability given the origin).
#' @param spec,context The specification and `.lrl_context()`.
#' @param offset Clusters by logit intercepts: what the cluster's random
#'   effects add to each logit.
#' @param backward Whether to run the backward recursion.
#' @return A list with `log_likelihood` (per person); with `backward`, also
#'   `occupancy` (per occasion, persons by profiles: the posterior of the
#'   profile), `initial` (persons by initial logits) and `transition` (per
#'   move's occasion, persons by moves): the derivatives in the logits.
#' @noRd
.lrl_units <- function(spec, context, offset, backward = FALSE) {
  n_profiles <- spec$n_profiles
  n_free <- n_profiles - 1L
  n_units <- spec$n_units
  n_occasions <- spec$n_occasions
  profiles <- seq_len(n_profiles)
  free <- seq_len(n_free)
  shift <- offset[spec$cluster, , drop = FALSE]
  prior <- .lrl_softmax(cbind(context$initial + shift[, free, drop = FALSE], 0))
  moves <- function(t) {
    lapply(profiles, function(k) {
      columns <- (k - 1L) * n_free + free
      logits <- matrix(0, n_units, n_profiles)
      logits[, -k] <- context$transition[[t - 1L]][, columns] + shift[, n_free + columns]
      .lrl_softmax(logits)
    })
  }
  current <- prior * context$density[[1L]]
  size <- rowSums(current)
  current <- current / size
  log_likelihood <- context$constant + log(size)
  forward <- vector("list", n_occasions)
  forward[[1L]] <- current
  probability <- vector("list", n_occasions)
  sizes <- vector("list", n_occasions)
  # The forward recursion: each occasion needs the one before it.
  for (t in seq_len(n_occasions)[-1L]) {
    probability[[t]] <- moves(t)
    reached <- Reduce(`+`, lapply(profiles, function(k) current[, k] * probability[[t]][[k]])) *
      context$density[[t]]
    size <- rowSums(reached)
    moved <- spec$within[, t]
    current[moved, ] <- (reached / size)[moved, ]
    log_likelihood[moved] <- log_likelihood[moved] + log(size[moved])
    forward[[t]] <- current
    sizes[[t]] <- size
  }
  if (!backward) return(list(log_likelihood = log_likelihood))
  future <- matrix(1, n_units, n_profiles)
  occupancy <- vector("list", n_occasions)
  transition <- vector("list", n_occasions - 1L)
  # The backward recursion: each occasion needs the one after it.
  for (t in rev(seq_len(n_occasions)[-1L])) {
    occupancy[[t]] <- forward[[t]] * future
    moved <- spec$within[, t]
    ahead <- context$density[[t]] * future / sizes[[t]]
    before <- vapply(profiles, function(k) rowSums(probability[[t]][[k]] * ahead),
                     numeric(n_units)) |> matrix(nrow = n_units)
    origin <- forward[[t - 1L]] * before
    transition[[t - 1L]] <- do.call(cbind, lapply(profiles, function(k) {
      (forward[[t - 1L]][, k] * probability[[t]][[k]][, -k, drop = FALSE] *
         ahead[, -k, drop = FALSE] -
         origin[, k] * probability[[t]][[k]][, -k, drop = FALSE]) * moved
    }))
    future[moved, ] <- before[moved, ]
  }
  occupancy[[1L]] <- forward[[1L]] * future
  list(log_likelihood = log_likelihood, occupancy = occupancy,
       initial = occupancy[[1L]][, free, drop = FALSE] - prior[, free, drop = FALSE],
       transition = transition)
}

#' Sum persons' values over their clusters
#' @param spec The specification.
#' @param values A vector or matrix with one row per person.
#' @return A matrix with one row per cluster.
#' @noRd
.lrl_cluster_sum <- function(spec, values) {
  unname(rowsum(values, spec$cluster, reorder = TRUE))
}

#' The positive semidefinite part of small symmetric matrices
#'
#' Each matrix with its negative eigenvalues set to zero, in closed form for
#' one and two dimensions.
#' @param matrices Units by q^2, column-major.
#' @param q The dimension, 1 or 2.
#' @return The same layout.
#' @noRd
.lrl_positive_part <- function(matrices, q) {
  if (q == 1L) return(pmax(matrices, 0))
  a <- matrices[, 1L]
  b <- matrices[, 2L]
  d <- matrices[, 4L]
  centre <- (a + d) / 2
  radius <- sqrt(((a - d) / 2)^2 + b^2)
  high <- pmax(centre + radius, 0)
  low <- pmax(centre - radius, 0)
  # The eigenvector of the larger eigenvalue, (cos, sin).
  angle <- atan2(2 * b, a - d) / 2
  cosine <- cos(angle)
  sine <- sin(angle)
  cbind(high * cosine^2 + low * sine^2, (high - low) * cosine * sine,
        (high - low) * cosine * sine, high * sine^2 + low * cosine^2)
}

#' The cluster log likelihoods and their derivatives in the random effects
#'
#' The gradient is exact (the persons' derivatives in their logits times the
#' shifts); minus the Hessian is the forward difference of the gradient,
#' symmetrized, with its negative eigenvalues set to zero (the integrand's
#' logarithm is not concave: see `.lrl_locate()`), and its fallback the
#' cross-product of the persons' gradients. Both only place the nodes.
#' @param spec,parts,context The specification, parameters and context.
#' @return A function of a clusters-by-effects matrix, as `.agh_mode()` takes.
#' @noRd
.lrl_derivatives <- function(spec, parts, context) {
  q <- spec$n_random
  pairs <- expand.grid(a = seq_len(q), b = seq_len(q))
  shift <- parts$shift
  at <- function(u) {
    cell <- .lrl_units(spec, context, u %*% t(shift), backward = TRUE)
    person <- cbind(cell$initial, Reduce(`+`, cell$transition)) %*% shift
    list(value = drop(.lrl_cluster_sum(spec, cell$log_likelihood)),
         gradient = .lrl_cluster_sum(spec, person), person = person)
  }
  step <- 1e-4
  function(u) {
    here <- at(u)
    columns <- lapply(seq_len(q), function(a) {
      moved <- u
      moved[, a] <- moved[, a] + step
      (at(moved)$gradient - here$gradient) / step
    })
    hessian <- vapply(seq_len(nrow(pairs)), function(r) {
      (columns[[pairs$a[r]]][, pairs$b[r]] + columns[[pairs$b[r]]][, pairs$a[r]]) / 2
    }, numeric(spec$n_clusters)) |> matrix(nrow = spec$n_clusters)
    outer_product <- vapply(seq_len(nrow(pairs)), function(r) {
      drop(.lrl_cluster_sum(spec, here$person[, pairs$a[r]] * here$person[, pairs$b[r]]))
    }, numeric(spec$n_clusters)) |> matrix(nrow = spec$n_clusters)
    list(value = here$value, gradient = here$gradient,
         information = .lrl_positive_part(-hessian, q), fallback = outer_product)
  }
}

#' Starting points of the mode searches of every cluster
#'
#' The integrand's logarithm on a grid of the standard normal effects over
#' -6 to 6; the grid points no lower than their neighbours and within 35 of
#' the cluster's highest are the candidates, the highest four kept (as
#' `.mlr_scan()`). The curvature a person adds along an effect is at most a
#' quarter of the squared range of its shifts per occasion, so no mode is
#' narrower than (1 + n T kappa)^(-1/2) and the spacing is twice that, with
#' at most 81 points for one effect and 25 per effect for two.
#' @param spec,parts,context The specification, parameters and context.
#' @return A list of clusters-by-effects matrices of starting values, best
#'   first, `NA` where a cluster has no such candidate.
#' @noRd
.lrl_scan <- function(spec, parts, context) {
  q <- spec$n_random
  largest <- max(tabulate(spec$cluster, spec$n_clusters))
  kappa <- apply(parts$shift, 2L, function(column) diff(range(c(0, column)))^2 / 4)
  narrowest <- 1 / sqrt(1 + largest * spec$n_occasions * kappa)
  cap <- if (q == 1L) 81L else 25L
  points <- pmin(cap, pmax(5L, as.integer(ceiling(6 / narrowest)) + 1L))
  grid <- as.matrix(expand.grid(lapply(points, function(m) seq(-6, 6, length.out = m)),
                                KEEP.OUT.ATTRS = FALSE))
  dimnames(grid) <- NULL
  n_rows <- spec$n_clusters
  surface <- vapply(seq_len(nrow(grid)), function(m) {
    offset <- matrix(drop(parts$shift %*% grid[m, ]), n_rows, nrow(parts$shift),
                     byrow = TRUE)
    drop(.lrl_cluster_sum(spec, .lrl_units(spec, context, offset)$log_likelihood)) -
      sum(grid[m, ]^2) / 2
  }, numeric(n_rows)) |> matrix(nrow = n_rows)
  surface[!is.finite(surface)] <- -Inf
  # A point's neighbours on the grid: every shift by -1, 0 or 1 per effect.
  dims <- c(n_rows, points, if (q == 1L) 1L)
  cells <- array(surface, dims)
  shifted <- function(by) {
    out <- array(-Inf, dims)
    first <- seq_len(dims[2L])
    second <- seq_len(dims[3L])
    from_first <- first + by[1L]
    from_second <- second + by[2L]
    keep_first <- from_first >= 1L & from_first <= dims[2L]
    keep_second <- from_second >= 1L & from_second <= dims[3L]
    out[, first[keep_first], second[keep_second]] <-
      cells[, from_first[keep_first], from_second[keep_second]]
    out
  }
  shifts <- as.matrix(expand.grid(-1:1, if (q == 1L) 0L else -1:1))
  shifts <- shifts[rowSums(abs(shifts)) > 0L, , drop = FALSE]
  peak <- Reduce(`&`, lapply(seq_len(nrow(shifts)), function(r) cells >= shifted(shifts[r, ])))
  candidate <- matrix(peak & is.finite(cells), n_rows)
  highest <- surface[cbind(seq_len(n_rows), max.col(surface, ties.method = "first"))]
  height <- ifelse(candidate & surface >= highest - 35, surface, -Inf)
  n_slots <- min(4L, max(rowSums(is.finite(height))))
  # The candidates in order of height: each pick removes its point.
  picked <- Reduce(function(state, slot) {
    at <- max.col(state$height, ties.method = "first")
    cell <- cbind(seq_len(n_rows), at)
    start <- grid[at, , drop = FALSE]
    start[!is.finite(state$height[cell]), ] <- NA_real_
    state$height[cell] <- -Inf
    state$starts[[slot]] <- start
    state
  }, seq_len(n_slots), list(height = height, starts = list()))
  picked$starts
}

#' Place every cluster's nodes at every mode of its integrand
#'
#' As `.mlr_locate_modes()`: the mode the Newton search reaches from `start`
#' (or zero) and those reached from the candidates of the scan; a cluster
#' with one mode has the adaptive rule's nodes and weights exactly, one with
#' several the nodes of every mode's rule weighted against the mixture of
#' their normal approximations.
#' @param spec,parts,context The specification, parameters and context.
#' @param start Starting modes, or `NULL`.
#' @return As `.lrl_locate()`, with `n_modes`.
#' @noRd
.lrl_locate_modes <- function(spec, parts, context) {
  start <- NULL
  n_rows <- spec$n_clusters
  q <- spec$n_random
  derivatives <- .lrl_derivatives(spec, parts, context)
  first <- .agh_mode(derivatives, start %||% matrix(0, n_rows, q))
  # A cluster with one mode takes the rule a fit not marked multimodal gives
  # it, moved to the moments of its integrand; only the clusters with several
  # modes are integrated over all of them.
  single <- .lrl_single_rule(spec, parts, context, first)
  searches <- c(list(first), lapply(.lrl_scan(spec, parts, context), function(from) {
    absent <- is.na(from[, 1L])
    from[absent, ] <- first$mode[absent, ]
    found <- .agh_mode(derivatives, from)
    found$unit_converged <- found$unit_converged & !absent
    found
  }))
  # A search counts when it converged at a mode no earlier search has.
  active <- Reduce(function(kept, s) {
    found <- searches[[s]]
    repeated <- Reduce(`|`, lapply(seq_len(s - 1L), function(earlier) {
      kept[, earlier] & .mlr_mode_distance(found$mode, searches[[earlier]]) < 1e-3
    }))
    kept[, s] <- found$unit_converged & is.finite(found$objective) & !repeated
    kept
  }, seq_along(searches)[-1L],
  cbind(rep(TRUE, n_rows), matrix(FALSE, n_rows, length(searches) - 1L)))
  searches <- searches[colSums(active) > 0L]
  active <- active[, colSums(active) > 0L, drop = FALSE]
  placed <- lapply(searches, function(found) .agh_nodes(found$mode, found$factor, spec$rule))
  n_modes <- rowSums(active)
  n_nodes <- nrow(spec$rule$nodes)
  log_weight <- single$log_weight
  u <- single$u
  if (length(searches) > 1L) {
    at <- function(a, b) a + (b - 1L) * q
    # Laplace's mass of each mode, as a share of the cluster's.
    mass <- vapply(searches, function(found) {
      found$objective - rowSums(log(found$factor[, at(seq_len(q), seq_len(q)), drop = FALSE]))
    }, numeric(n_rows)) |> matrix(nrow = n_rows)
    mass[!active] <- -Inf
    log_share <- mass - .latents_log_sum_exp(mass)
    several <- n_modes > 1L
    rule_log_w <- spec$rule$log_weight + rowSums(stats::dnorm(spec$rule$nodes, log = TRUE))
    weights <- lapply(seq_along(searches), function(s) {
      nodes <- placed[[s]]$u
      proposal <- vapply(seq_along(searches), function(other) {
        log_share[, other] + .mlr_log_normal(nodes, searches[[other]]$mode,
                                              searches[[other]]$factor)
      }, matrix(0, n_rows, n_nodes))
      log_q <- matrix(.latents_log_sum_exp(matrix(proposal, n_rows * n_nodes)), n_rows)
      mixed <- log_share[, s] + matrix(rule_log_w, n_rows, n_nodes, byrow = TRUE) +
        Reduce(`+`, lapply(nodes, stats::dnorm, log = TRUE)) - log_q
      # One mode: the adaptive rule's own weights; an absent mode: none.
      own <- if (s == 1L) single$log_weight else matrix(-Inf, n_rows, n_nodes)
      mixed[!several, ] <- own[!several, ]
      mixed[!active[, s], ] <- -Inf
      mixed
    })
    log_weight <- do.call(cbind, weights)
    # The nodes of an absent mode are the first mode's: finite, of no weight.
    u <- lapply(seq_len(q), function(a) {
      do.call(cbind, lapply(seq_along(searches), function(s) {
        nodes <- placed[[s]]$u[[a]]
        nodes[!active[, s], ] <- placed[[1L]]$u[[a]][!active[, s], ]
        if (s == 1L) nodes[!several, ] <- single$u[[a]][!several, ]
        nodes
      }))
    })
  }
  list(u = u, log_weight = log_weight, mode = first$mode,
       unit_converged = first$unit_converged, converged = first$converged,
       n_modes = n_modes)
}

#' Every cluster's conditional log likelihood at its nodes
#' @param spec,parts,context The specification, parameters and context.
#' @param u A list of one clusters-by-nodes matrix per effect.
#' @return Clusters by nodes.
#' @noRd
.lrl_conditional <- function(spec, parts, context, u) {
  n_nodes <- ncol(u[[1L]])
  vapply(seq_len(n_nodes), function(m) {
    offset <- vapply(u, function(values) values[, m], numeric(spec$n_clusters)) |>
      matrix(nrow = spec$n_clusters) |> tcrossprod(parts$shift)
    drop(.lrl_cluster_sum(spec, .lrl_units(spec, context, offset)$log_likelihood))
  }, numeric(spec$n_clusters)) |> matrix(ncol = n_nodes)
}

#' Move a rule to the mean and covariance of each cluster's integrand
#'
#' The posterior mean and covariance of the effects under the rule as it
#' stands; the rule is placed again at that mean with that covariance. A
#' cluster whose covariance is not positive definite keeps its rule.
#' @param spec,parts,context The specification, parameters and context.
#' @param placed A rule from `.agh_nodes()`, with `mode` and `factor`.
#' @return The rule placed again, with its `mode` (the mean) and `factor`
#'   (the lower Cholesky factor of the inverse covariance).
#' @noRd
.lrl_moment_rule <- function(spec, parts, context, placed) {
  q <- spec$n_random
  posterior <- .agh_marginal(.lrl_conditional(spec, parts, context, placed$u),
                             placed$log_weight)$posterior
  mean <- vapply(placed$u, function(values) rowSums(posterior * values),
                 numeric(spec$n_clusters)) |> matrix(nrow = spec$n_clusters)
  pairs <- expand.grid(a = seq_len(q), b = seq_len(q))
  covariance <- vapply(seq_len(nrow(pairs)), function(r) {
    rowSums(posterior * (placed$u[[pairs$a[r]]] - mean[, pairs$a[r]]) *
              (placed$u[[pairs$b[r]]] - mean[, pairs$b[r]]))
  }, numeric(spec$n_clusters)) |> matrix(nrow = spec$n_clusters)
  precision <- if (q == 1L) 1 / covariance else {
    determinant <- covariance[, 1L] * covariance[, 4L] - covariance[, 2L]^2
    cbind(covariance[, 4L], -covariance[, 2L], -covariance[, 2L], covariance[, 1L]) /
      determinant
  }
  factor <- .agh_batch_cholesky(precision, q)
  kept <- attr(factor, "failed") | rowSums(!is.finite(mean)) > 0L
  attr(factor, "failed") <- NULL
  factor[kept, ] <- placed$factor[kept, ]
  mean[kept, ] <- placed$mode[kept, ]
  c(.agh_nodes(mean, factor, spec$rule), list(mode = mean, factor = factor))
}

#' How often a rule is moved to the moments of its integrand
#' @noRd
.lrl_refinements <- function() 1L

#' Place every cluster's nodes
#'
#' The rule starts at the mode its Newton search reaches from zero, with the
#' curvature there but never wider than the prior: a cluster's integrand is a
#' product of sums over the paths of profiles and can be flat or convex at
#' its mode (the persons of a cluster about as likely in either profile),
#' where the curvature would spread the nodes over many prior standard
#' deviations. It is then moved to the mean and covariance of the integrand
#' (`.lrl_moment_rule()`, `.lrl_refinements()` times), which place the nodes
#' over a flat top as well as over a peak (Naylor & Smith, 1982;
#' Rabe-Hesketh, Skrondal & Pickles, 2005). The placement is a function of
#' the parameters alone. A specification marked `multimodal` is integrated
#' over every mode (`.lrl_locate_modes()`).
#' @param spec The specification.
#' @param theta The packed vector.
#' @param start Unused starting modes of an earlier call (the search starts
#'   from zero, so the rule does not depend on the path to `theta`).
#' @return The nodes of `.agh_nodes()` with `mode`, `unit_converged` and
#'   `converged`.
#' @references Naylor, J. C., & Smith, A. F. M. (1982). Applications of a
#'   method for the efficient computation of posterior distributions.
#'   Applied Statistics, 31, 214-225. Rabe-Hesketh, S., Skrondal, A., &
#'   Pickles, A. (2005). Maximum likelihood estimation of limited and
#'   discrete dependent variable models with nested random effects. Journal
#'   of Econometrics, 128, 301-323.
#' @noRd
.lrl_locate <- function(spec, theta, start = NULL) {
  parts <- .lrl_unpack(spec, theta)
  context <- .lrl_context(spec, parts)
  if (isTRUE(spec$multimodal)) return(.lrl_locate_modes(spec, parts, context))
  located <- .agh_mode(.lrl_derivatives(spec, parts, context),
                       matrix(0, spec$n_clusters, spec$n_random))
  placed <- .lrl_single_rule(spec, parts, context, located)
  c(placed[c("u", "log_weight", "mode")],
    located[c("unit_converged", "converged")])
}

#' The rule of a cluster with one mode
#'
#' The rule at the mode `located` (with the curvature there), moved to the
#' mean and covariance of the integrand `.lrl_refinements()` times.
#' @param spec,parts,context The specification, parameters and context.
#' @param located From `.agh_mode()`.
#' @return The rule of `.agh_nodes()` with its `mode` and `factor`.
#' @noRd
.lrl_single_rule <- function(spec, parts, context, located) {
  placed <- c(.agh_nodes(located$mode, located$factor, spec$rule),
              located[c("mode", "factor")])
  Reduce(function(rule, pass) .lrl_moment_rule(spec, parts, context, rule),
         seq_len(spec$refinements %||% .lrl_refinements()), placed)
}

#' Whether the rule centred on one mode misses others
#'
#' Only the clusters with several modes are compared: the others take the
#' same rule either way.
#' @param spec The specification, not marked `multimodal`.
#' @param theta The packed vector.
#' @param single The clusters' log likelihoods under the rule centred on one
#'   mode.
#' @param start The modes of that rule.
#' @return A list with `n_multimodal` and `change` (summed over the clusters
#'   with several modes).
#' @noRd
.lrl_mode_check <- function(spec, theta, single, start = NULL) {
  spec$multimodal <- TRUE
  nodes <- .lrl_locate(spec, theta, start)
  several <- nodes$n_modes > 1L
  list(n_multimodal = sum(several),
       change = if (!any(several)) 0 else
         sum(.lrl_evaluate(spec, theta, nodes)$cluster_log_likelihood[several] -
               single[several]))
}

#' The log likelihood, posteriors and scores at given nodes
#'
#' With rho_jm the posterior weight of node m in cluster j, the cluster's
#' score is the posterior mean of the complete-data score (Fisher's
#' identity): the measurement blocks take the persons' posterior profile
#' probabilities, a logit coefficient the person's derivative in its logit
#' times the covariate, a loading that derivative times the node's value of
#' its effect.
#' @param spec The specification.
#' @param theta The packed vector.
#' @param nodes From `.lrl_locate()`.
#' @param scores Whether to compute the scores and posteriors.
#' @return A list with `log_likelihood` and `cluster_log_likelihood`; with
#'   `scores`, also `scores` (clusters by parameters), `row_posterior` (rows
#'   by profiles), `random_mean` and `random_sd` (clusters by effects, in
#'   standard units) and `random_cross` (the posterior mean of the product of
#'   two effects).
#' @noRd
.lrl_evaluate <- function(spec, theta, nodes, scores = FALSE) {
  parts <- .lrl_unpack(spec, theta)
  context <- .lrl_context(spec, parts)
  n_nodes <- ncol(nodes$log_weight)
  n_units <- spec$n_units
  q <- spec$n_random
  offset_at <- function(m) {
    vapply(nodes$u, function(u) u[, m], numeric(spec$n_clusters)) |>
      matrix(nrow = spec$n_clusters) |> tcrossprod(parts$shift)
  }
  conditional <- vapply(seq_len(n_nodes), function(m) {
    drop(.lrl_cluster_sum(spec, .lrl_units(spec, context, offset_at(m))$log_likelihood))
  }, numeric(spec$n_clusters)) |> matrix(ncol = n_nodes)
  marginal <- .agh_marginal(conditional, nodes$log_weight)
  out <- list(log_likelihood = sum(marginal$log_likelihood),
              cluster_log_likelihood = marginal$log_likelihood)
  if (!scores) return(out)
  n_logits <- nrow(parts$shift)
  n_free <- spec$n_profiles - 1L
  total <- list(rows = matrix(0, spec$n_rows, spec$n_profiles),
                initial = matrix(0, n_units, n_free),
                transition = lapply(spec$transition, function(design) {
                  matrix(0, n_units, n_logits - n_free)
                }),
                loading = rep(list(matrix(0, n_units, n_logits)), q),
                moment = matrix(0, spec$n_clusters, q),
                square = matrix(0, spec$n_clusters, q),
                cross = numeric(spec$n_clusters))
  observed <- !is.na(spec$slot)
  # A loop on purpose: each node's persons-by-logits derivatives are added to
  # the running totals and dropped; mapping over the nodes would hold all of
  # them (nodes x persons x logits) before summing.
  for (m in seq_len(n_nodes)) {
    cell <- .lrl_units(spec, context, offset_at(m), backward = TRUE)
    rho <- marginal$posterior[, m]
    weight <- rho[spec$cluster]
    # Within the node's pass: each occasion's rows take their persons' weights.
    for (t in seq_len(spec$n_occasions)) {
      rows <- spec$slot[observed[, t], t]
      total$rows[rows, ] <- total$rows[rows, ] +
        weight[observed[, t]] * cell$occupancy[[t]][observed[, t], , drop = FALSE]
    }
    total$initial <- total$initial + weight * cell$initial
    total$transition <- Map(function(sum, piece) sum + weight * piece,
                            total$transition, cell$transition)
    derivative <- cbind(cell$initial, Reduce(`+`, cell$transition))
    value <- vapply(nodes$u, function(u) u[, m], numeric(spec$n_clusters)) |>
      matrix(nrow = spec$n_clusters)
    total$loading <- lapply(seq_len(q), function(a) {
      total$loading[[a]] + (weight * value[spec$cluster, a]) * derivative
    })
    total$moment <- total$moment + rho * value
    total$square <- total$square + rho * value^2
    if (q == 2L) total$cross <- total$cross + rho * value[, 1L] * value[, 2L]
  }
  block_scores <- lapply(seq_along(spec$blocks), function(b) {
    unname(rowsum(spec$blocks[[b]]$scores(parts$blocks[[b]], total$rows),
                  spec$row_cluster, reorder = TRUE))
  })
  full <- cbind(
    do.call(cbind, lapply(seq_len(n_free), function(s) {
      .lrl_cluster_sum(spec, spec$initial * total$initial[, s])
    })),
    do.call(cbind, lapply(seq_len(n_logits - n_free), function(move) {
      Reduce(`+`, Map(function(design, piece) {
        .lrl_cluster_sum(spec, design * piece[, move])
      }, spec$transition, total$transition))
    })))
  loading <- vapply(seq_len(nrow(spec$loading_at)), function(r) {
    drop(.lrl_cluster_sum(spec, total$loading[[spec$loading_at[r, 2L]]] %*%
                            spec$effects$design[, spec$loading_at[r, 1L]]))
  }, numeric(spec$n_clusters)) |> matrix(nrow = spec$n_clusters)
  cluster_scores <- cbind(do.call(cbind, block_scores), full %*% spec$map, loading)
  colnames(cluster_scores) <- spec$names
  c(out, list(scores = cluster_scores, row_posterior = total$rows,
              random_mean = total$moment,
              random_sd = sqrt(pmax(total$square - total$moment^2, 0)),
              random_cross = total$cross))
}

#' The adaptive log likelihood as a function of the packed vector
#'
#' The contract of `.gi_adaptive()` and `.mlr_adaptive()`: the nodes are
#' placed afresh at every vector, the modes of the last finite evaluation
#' starting the next search.
#' @param spec The specification.
#' @param modes Starting modes, or `NULL`.
#' @return A function of the packed vector and `scores`, returning
#'   `.lrl_evaluate()`'s list with the `nodes`, or `NULL` where the
#'   likelihood is not finite.
#' @noRd
.lrl_adaptive <- function(spec, modes = NULL) {
  warm <- new.env()
  warm$modes <- modes
  function(theta, scores = FALSE) {
    result <- tryCatch({
      nodes <- .lrl_locate(spec, theta, start = warm$modes)
      c(.lrl_evaluate(spec, theta, nodes, scores = scores), list(nodes = nodes))
    }, latents_vanished_density = function(condition) NULL)
    if (is.null(result) || !is.finite(result$log_likelihood) ||
        (scores && any(!is.finite(result$scores)))) return(NULL)
    warm$modes <- result$nodes$mode
    result
  }
}

#' Typical magnitudes of the coordinates of the packed vector
#'
#' One for every coordinate but the logit coefficients of a covariate, which
#' take one over the covariate's standard deviation, so the search does not
#' depend on a covariate's units.
#' @param spec The specification.
#' @return One positive number per coordinate.
#' @noRd
.lrl_parscale <- function(spec) {
  spread <- function(design) {
    out <- apply(design, 2L, stats::sd)
    ifelse(is.finite(out) & out > 0, 1 / out, 1)
  }
  by_term <- c(spread(spec$initial), spread(do.call(rbind, spec$transition)))
  first <- apply(spec$map != 0, 2L, function(column) which(column)[[1L]])
  scale <- rep(1, length(spec$names))
  scale[spec$index$logits] <- unname(by_term[spec$logit_terms[first]])
  scale
}

#' The change in log likelihood at which one mode's rule is given up
#' @noRd
.lrl_mode_tolerance <- function() 1e-6

#' Maximize the adaptive log likelihood from one starting vector
#'
#' As `.mlr_maximize()`: quasi-Newton (L-BFGS-B) with the score at the placed
#' nodes as the gradient, judged by the gain a Newton step would still make
#' with the differenced gradient and curvature of the adaptive log likelihood
#' (`.gi_stationarity()`), and continued by up to ten such steps while the
#' gain exceeds `tol` per person. The rule centred on one mode is checked
#' against the rule over every mode at the starting vector and where the
#' search ends.
#' @param spec The specification.
#' @param theta Starting vector.
#' @param tol Convergence tolerance per person.
#' @param max_iter Maximum quasi-Newton iterations.
#' @param polish Whether to judge and polish the result.
#' @return A list with `theta`, `log_likelihood`, `converged`, `gain`,
#'   `modes`, `modes_unconverged` and `multimodal`.
#' @noRd
.lrl_maximize <- function(spec, theta, tol, max_iter = 500L, polish = TRUE) {
  scale <- spec$n_units
  lower <- spec$lower
  parscale <- .lrl_parscale(spec)
  theta <- pmax(theta, lower)
  adaptive <- .lrl_adaptive(spec)
  penalty <- sqrt(.Machine$double.xmax)
  control <- list(maxit = max_iter, pgtol = 0,
                  factr = max(1e3, 1e-3 * tol / .Machine$double.eps))
  last <- new.env()
  evaluate <- function(v) {
    if (!identical(last$theta, v)) {
      result <- adaptive(v, scores = TRUE)
      last$theta <- v
      last$value <- if (is.null(result)) penalty else -result$log_likelihood
      last$gradient <- if (is.null(result)) rep(0, length(v)) else -colSums(result$scores)
    }
    last
  }
  first <- adaptive(theta)
  if (is.null(first)) {
    stop(errorCondition("The likelihood is not finite at the starting values.",
                        class = "latents_vanished_density", call = NULL))
  }
  misses <- function(at) {
    !isTRUE(spec$multimodal) &&
      abs(.lrl_mode_check(spec, theta, at$cluster_log_likelihood, at$nodes$mode)$change) >
      .lrl_mode_tolerance()
  }
  if (misses(first)) {
    spec$multimodal <- TRUE
    adaptive <- .lrl_adaptive(spec)
  }
  finish <- .latents_quasi_newton(theta, lower, function(v) evaluate(v)$value,
                                  function(v) evaluate(v)$gradient, tol, control,
                                  scale = scale, parscale = parscale)
  theta <- finish$par
  if (!polish) {
    final <- adaptive(theta)
    return(list(theta = theta, log_likelihood = final$log_likelihood, converged = FALSE,
                gain = NA_real_, modes = final$nodes$mode,
                modes_unconverged = sum(!final$nodes$unit_converged),
                multimodal = isTRUE(spec$multimodal)))
  }
  threshold <- .gi_gain_tolerance(tol, scale)
  state <- .gi_stationarity(adaptive, theta, lower, parscale)
  steps <- 0L
  # Newton steps with the differenced gradient: each starts from the last.
  while (state$gain > tol * scale && is.finite(state$gain) && steps < 10L) {
    steps <- steps + 1L
    current <- state$evaluation$log_likelihood
    halvings <- 0L
    moved <- NULL
    while (is.null(moved) && halvings <= 8L) {
      candidate <- pmax(theta + state$step / 2^halvings, lower)
      value <- adaptive(candidate)$log_likelihood %||% -Inf
      if (value > current) moved <- candidate
      halvings <- halvings + 1L
    }
    if (is.null(moved)) break
    theta <- moved
    state <- .gi_stationarity(adaptive, theta, lower, parscale)
  }
  final <- state$evaluation
  if (is.null(final)) {
    stop(errorCondition("The likelihood is not finite where the search stopped.",
                        class = "latents_vanished_density", call = NULL))
  }
  # Modes the search's rule did not cover: once more, over every mode.
  if (misses(final)) {
    spec$multimodal <- TRUE
    return(.lrl_maximize(spec, theta, tol, max_iter, polish))
  }
  modes_unconverged <- sum(!final$nodes$unit_converged)
  list(theta = theta, log_likelihood = final$log_likelihood,
       converged = state$gain <= threshold && modes_unconverged == 0L,
       gain = state$gain, modes = final$nodes$mode,
       modes_unconverged = modes_unconverged, multimodal = isTRUE(spec$multimodal))
}

#' Starting vectors of a transition model with random logits
#'
#' Three kinds, as `.mlr_starts()`: `"baseline"`, the maximum of the model
#' without random effects with every free loading at `spread` (a
#' cross-loading of the second kind of coefficient on the first effect at
#' zero); `"perturbed"` (`n_starts` of them), every coordinate moved by
#' normal noise (a tenth of a unit) and the loadings drawn afresh with either
#' sign; `"wide"` (half as many), noise of half a unit and loadings of two to
#' several times `spread`.
#' @param spec The specification.
#' @param base The packed vector of the model without random effects, the
#'   loadings at zero.
#' @param spread The starting loading.
#' @param n_starts Number of perturbed starts.
#' @return A list with `theta` (the vectors) and `kind`.
#' @noRd
.lrl_starts <- function(spec, base, spread, n_starts) {
  random <- spec$index$loadings
  own <- spec$effects$labels$effect[spec$loading_at[, 1L]] ==
    spec$effects$kinds[spec$loading_at[, 2L]]
  first <- base
  first[random] <- spread * own
  perturbed <- lapply(seq_len(n_starts), function(start) {
    moved <- base + stats::rnorm(length(base), sd = 0.1)
    moved[random] <- spread * stats::rnorm(length(random), sd = 1.5)
    pmax(moved, spec$lower)
  })
  n_wide <- as.integer(ceiling(n_starts / 2))
  wide <- lapply(seq_len(n_wide), function(start) {
    moved <- base + stats::rnorm(length(base), sd = 0.5)
    size <- 2 + abs(stats::rnorm(length(random), sd = 1.5))
    moved[random] <- spread * size * sample(c(-1, 1), length(random), replace = TRUE)
    pmax(moved, spec$lower)
  })
  list(theta = c(list(first), perturbed, wide),
       kind = c("baseline", rep("perturbed", n_starts), rep("wide", n_wide)))
}

#' Fit a transition model with random logits from several starts
#'
#' As `.mlr_search()`: every perturbed and wide start runs `screen_iter`
#' quasi-Newton iterations; the baseline start, the best perturbed ones (a
#' quarter, at least two) and the best wide ones (a quarter, at least one)
#' are run to convergence. A wide start is reported only when it ends higher
#' than the others by more than the replication tolerance.
#' @param spec The specification.
#' @param starts From `.lrl_starts()`.
#' @param tol,max_iter Convergence tolerance per person and iteration limit.
#' @param select_start `"likelihood"` or `"converged"`.
#' @param screen_iter Iterations of the screening run.
#' @return The chosen start's list of `.lrl_maximize()` with `starts` (one
#'   row per start), `n_best_replicated`, `replication_tolerance` and
#'   `passed_over`.
#' @noRd
.lrl_search <- function(spec, starts, tol, max_iter, select_start = "likelihood",
                        screen_iter = 20L) {
  attempt <- function(theta, polish, iterations) {
    tryCatch(.lrl_maximize(spec, theta, tol, iterations, polish = polish),
             latents_vanished_density = function(condition) NULL)
  }
  kind <- starts$kind
  n <- length(kind)
  screened_kind <- kind %in% c("perturbed", "wide")
  screened <- stats::setNames(vector("list", n), seq_len(n))
  screened[screened_kind] <- lapply(starts$theta[screened_kind], attempt, polish = FALSE,
                                    iterations = screen_iter)
  value <- vapply(screened, function(run) run$log_likelihood %||% -Inf, numeric(1))
  # The best of a screened kind: a quarter of its starts, at least `least`.
  best_of <- function(of, least) {
    members <- which(kind == of)
    n_kept <- min(length(members), max(least, ceiling(length(members) / 4)))
    kept <- members[order(-value[members])][seq_len(n_kept)]
    kept[is.finite(value[kept])]
  }
  carried <- c(best_of("perturbed", 2L), best_of("wide", 1L))
  direct <- which(!screened_kind)
  origin <- c(direct, carried)
  finished <- c(lapply(starts$theta[direct], attempt, polish = TRUE, iterations = max_iter),
                lapply(screened[carried], function(run) attempt(run$theta, TRUE, max_iter)))
  final <- vapply(finished, function(run) run$log_likelihood %||% -Inf, numeric(1))
  done <- vapply(finished, function(run) isTRUE(run$converged), logical(1))
  if (!any(is.finite(final))) {
    stop(errorCondition("No start gave a finite likelihood.",
                        class = "latents_no_converge", call = NULL))
  }
  tolerance <- .latents_replication_tolerance(spec$n_units)
  best <- .mixture_pick_start(
    final, done, which(is.finite(final)),
    informed = !kind[origin] %in% c("baseline", "perturbed"), select_start,
    tie = NULL, tolerance = tolerance)
  table <- data.frame(
    start = seq_len(n), kind = kind, stage = "screened",
    log_likelihood = value, converged = FALSE, selected = FALSE)
  table$log_likelihood[!screened_kind] <- NA_real_
  table$stage[origin] <- "finished"
  table$log_likelihood[origin] <- final
  table$converged[origin] <- done
  table$selected[origin[best]] <- TRUE
  higher <- final[is.finite(final) & final > final[best] + tolerance]
  c(finished[[best]],
    list(starts = table,
         n_best_replicated = sum(is.finite(final) & abs(final - final[best]) <= tolerance),
         replication_tolerance = tolerance,
         passed_over = if (length(higher)) max(higher) else NA_real_))
}

#' Assemble the fit at the chosen vector: signs, boundary, accuracy
#'
#' One sign per effect: its largest loading among its own kind of
#' coefficient is not negative. An effect is at the boundary of its variance
#' when the log likelihood with its loadings at zero, the other estimates as
#' they are, is within `threshold` of the maximum (the gain below which the
#' search stops): its loadings are then set to zero and held, without
#' standard errors. The integration's accuracy is the change of the log
#' likelihood under a whole rule with four more points per effect, the nodes
#' placed afresh.
#' @param spec The specification.
#' @param found From `.lrl_search()`.
#' @param threshold The gain in log likelihood below which the search stops.
#' @return The fit's engine fields.
#' @noRd
.lrl_assemble <- function(spec, found, threshold) {
  theta <- stats::setNames(found$theta, spec$names)
  spec$multimodal <- isTRUE(found$multimodal)
  kinds <- spec$effects$kinds
  of_effect <- spec$loading_at[, 2L]
  own <- spec$effects$labels$effect[spec$loading_at[, 1L]] == kinds[of_effect]
  # Fixed in the order of the effects: each flips its own loadings only.
  for (effect in seq_len(spec$n_random)) {
    positions <- spec$index$loadings[of_effect == effect]
    lead <- spec$index$loadings[of_effect == effect & own]
    if (theta[[lead[which.max(abs(theta[lead]))]]] < 0) {
      theta[positions] <- -theta[positions]
      found$modes[, effect] <- -found$modes[, effect]
    }
  }
  value <- function(theta) {
    .lrl_evaluate(spec, theta, .lrl_locate(spec, theta))$log_likelihood
  }
  maximum <- .lrl_evaluate(spec, theta,
                           .lrl_locate(spec, theta, start = found$modes))$log_likelihood
  held <- character()
  rotated <- FALSE
  # Two effects: the first kind of coefficient has no variance when its own
  # loadings can be set to zero. The second kind's loadings on the two
  # effects are then identified only up to a rotation of the effects, which
  # is fixed by turning its first cross-loading onto the second effect; that
  # cross-loading is held at zero with the first kind's loadings.
  if (spec$n_random == 2L) {
    first_own <- spec$index$loadings[of_effect == 1L & own]
    if (maximum - value(replace(theta, first_own, 0)) <= threshold) {
      theta[first_own] <- 0
      theta <- .lrl_rotate_second(spec, theta)
      lead <- spec$index$loadings[of_effect == 2L & own]
      if (theta[[lead[which.max(abs(theta[lead]))]]] < 0) {
        second <- spec$index$loadings[of_effect == 2L]
        theta[second] <- -theta[second]
      }
      cross <- spec$index$loadings[of_effect == 1L & !own][[1L]]
      held <- spec$names[c(first_own, cross)]
      rotated <- TRUE
    }
  }
  # The second effect first: without it the first is the model's only one.
  for (effect in rev(seq_len(spec$n_random))) {
    positions <- setdiff(spec$index$loadings[of_effect == effect], match(held, spec$names))
    if (length(positions) && maximum - value(replace(theta, positions, 0)) <= threshold) {
      theta[positions] <- 0
      held <- c(held, spec$names[positions])
    }
  }
  nodes <- .lrl_locate(spec, theta, start = if (length(held) == 0L) found$modes)
  evaluation <- .lrl_evaluate(spec, theta, nodes, scores = TRUE)
  finer <- spec
  finer$rule <- .agh_rule(spec$integration_points + 4L, spec$n_random)
  check <- .lrl_evaluate(finer, theta, .lrl_locate(finer, theta, start = nodes$mode))
  # Summed over the clusters in absolute value: errors of opposite sign in two
  # clusters must not cancel.
  quadrature_change <- sum(abs(check$cluster_log_likelihood -
                                 evaluation$cluster_log_likelihood))
  if (abs(quadrature_change) > .gi_quadrature_tolerance()) {
    warning(warningCondition(sprintf(paste(
      "%d quadrature points per random effect are too few here: %d points",
      "change the log likelihood at the estimates by %.3g, so the estimates",
      "are those of the rule more than of the model."),
      spec$integration_points, spec$integration_points + 4L, quadrature_change),
      class = "latents_quadrature_inaccurate", call = NULL))
  }
  several <- (nodes$n_modes %||% rep(1L, spec$n_clusters)) > 1L
  n_multimodal <- sum(several)
  mode_change <- 0
  if (spec$multimodal && n_multimodal > 0L) {
    single <- spec
    single$multimodal <- FALSE
    mode_change <- sum(evaluation$cluster_log_likelihood[several] -
      .lrl_evaluate(single, theta, .lrl_locate(single, theta))$cluster_log_likelihood[several])
    if (abs(mode_change) > .gi_quadrature_tolerance()) warning(warningCondition(sprintf(paste(
      "The integrand of %d of %d clusters has more than one mode in the random",
      "effects: a rule centred on one mode differs by %.3g in the log",
      "likelihood at the estimates. These clusters are integrated over all",
      "their modes."), n_multimodal, spec$n_clusters, mode_change),
      class = "latents_quadrature_multimodal", call = NULL))
  }
  floor <- spec$names[is.finite(spec$lower) & theta <= spec$lower + 1e-6]
  # A category expected less than a hundredth of once among all the rows.
  emptied <- unlist(lapply(seq_along(spec$blocks), function(b) {
    block <- spec$blocks[[b]]
    if (is.null(block$extreme)) return(character())
    spec$names[spec$index$blocks[[b]]][
      block$extreme(theta[spec$index$blocks[[b]]], 0.01 / spec$n_rows)]
  }))
  if (length(emptied)) {
    warning(warningCondition(sprintf(paste(
      "%s: probabilities estimated at 0 or 1. These parameters have no finite",
      "maximum; they are reported as the search left them, without standard",
      "errors."), paste(emptied, collapse = ", ")),
      class = "latents_boundary", call = NULL))
  }
  if (length(held) || length(floor)) {
    warning(warningCondition(sprintf(paste(
      "%s: a boundary fit. A random effect without spread has a variance of",
      "zero, on the boundary of its range; these parameters have no standard",
      "error, and a likelihood-ratio test of the variance is not chi-square.%s"),
      paste(c(if (length(held)) sprintf(
        "%s %s zero (the log likelihood without %s is within %.1g of the maximum)",
        paste(held, collapse = ", "), if (length(held) == 1L) "is" else "are",
        if (length(held) == 1L) "it" else "them", threshold),
        if (length(floor)) sprintf("%s %s on a lower bound",
                                   paste(floor, collapse = ", "),
                                   if (length(floor) == 1L) "is" else "are")),
        collapse = "; "),
      if (rotated) paste(" The first kind of coefficient has no variance, so the",
                         "second kind's first cross-loading is held at zero as well:",
                         "it only fixed the rotation of the two effects.") else ""),
      class = "latents_random_boundary", call = NULL))
  }
  modes_unconverged <- sum(!nodes$unit_converged)
  c(evaluation, list(
    spec = spec, theta = theta, nodes = nodes, n_parameters = length(theta),
    converged = isTRUE(found$converged) && modes_unconverged == 0L, gain = found$gain,
    modes_unconverged = modes_unconverged, held = c(held, floor, emptied),
    held_effects = held,
    boundary = length(held) + length(floor) + length(emptied) > 0L,
    starts = found$starts, n_best_replicated = found$n_best_replicated,
    replication_tolerance = found$replication_tolerance, passed_over = found$passed_over,
    quadrature_change = quadrature_change, n_multimodal = n_multimodal,
    mode_change = mode_change,
    null_log_likelihood = value(replace(theta, spec$index$loadings, 0))))
}

#' Turn the second kind's first loading onto the second effect
#'
#' Post-multiplies the loadings by the rotation that sets the first
#' cross-loading of the second kind to zero and its loading on the second
#' effect to the length of the two. With the first kind's loadings at zero
#' the likelihood does not change: the effects are standard normal and
#' independent.
#' @param spec The specification (two effects).
#' @param theta The packed vector.
#' @return `theta` with its loadings rotated.
#' @noRd
.lrl_rotate_second <- function(spec, theta) {
  loadings <- matrix(0, nrow(spec$effects$pattern), 2L)
  loadings[spec$loading_at] <- theta[spec$index$loadings]
  second <- spec$effects$labels$effect == spec$effects$kinds[[2L]]
  lead <- loadings[which(second)[[1L]], ]
  radius <- sqrt(sum(lead^2))
  if (radius > 0) {
    rotation <- matrix(c(lead[[2L]], -lead[[1L]], lead[[1L]], lead[[2L]]), 2L) / radius
    loadings <- loadings %*% rotation
  }
  theta[spec$index$loadings] <- loadings[spec$loading_at]
  theta
}

#' Observed information of a transition model with random logits
#'
#' Minus the Jacobian of the score of the adaptive log likelihood by central
#' differences, the nodes re-placed at every differenced point, each
#' coordinate's step a thousandth of its standard-error scale.
#' @param fit The assembled fit.
#' @return The information matrix of every coordinate, named.
#' @noRd
.lrl_information <- function(fit) {
  theta <- fit$theta
  adaptive <- .lrl_adaptive(fit$spec, fit$nodes$mode)
  total <- function(v) {
    result <- adaptive(v, scores = TRUE)
    if (is.null(result)) rep(NA_real_, length(v)) else colSums(result$scores)
  }
  spread <- sqrt(colSums(fit$scores^2))
  information <- .inference_score_information(
    total, unname(theta), 1e-3, scheme = "central", h_rule = "scaled",
    scale = 1 / ifelse(spread > 0, spread, 1))
  dimnames(information) <- list(names(theta), names(theta))
  information
}

#' Covariance of the estimates of a transition model with random logits
#'
#' `"observed"` is the inverse observed information; `"robust"` the sandwich
#' with the clusters' scores and the factor G / (G - 1); `"opg"` the inverse
#' cross-product of the clusters' scores. Held coordinates have no variance.
#' @param fit The assembled fit, with `information`.
#' @param type `"observed"`, `"robust"` or `"opg"`.
#' @return A named covariance matrix, `NA` in held coordinates.
#' @noRd
.lrl_covariance <- function(fit, type = c("observed", "robust", "opg")) {
  type <- match.arg(type)
  theta <- fit$theta
  scores <- fit$scores
  free <- !names(theta) %in% fit$held
  if (!identical(type, "observed")) {
    .multilpa_require_clusters(nrow(scores), max(sum(free), 1L),
                               sprintf("A%s covariance", if (identical(type, "robust"))
                                 " robust" else "n outer-product"), unit = "clusters")
  }
  information <- if (identical(type, "opg")) crossprod(scores) else fit$information
  vcov <- matrix(NA_real_, length(theta), length(theta),
                 dimnames = list(names(theta), names(theta)))
  inverse <- .mixture_invert(information[free, free, drop = FALSE])
  vcov[free, free] <- if (identical(type, "robust")) {
    .inference_sandwich(inverse, crossprod(scores[, free, drop = FALSE]), nrow(scores))
  } else inverse
  vcov
}

#' The packed vector of the model without random effects
#'
#' The general engine's estimates in this model's coordinates: logits of the
#' categories against the first, means and log standard deviations, the free
#' logit coefficients (the least-squares solution of the map, exact for
#' estimates that satisfy the equalities), the loadings zero.
#' @param spec The specification.
#' @param base The `multilpa_lta` fit of the model without random effects.
#' @return The packed vector, named.
#' @noRd
.lrl_base_theta <- function(spec, base) {
  measurement <- base$measurement[[1L]]
  blocks <- lapply(spec$blocks, function(block) {
    if (identical(block$kind, "categorical")) {
      unlist(lapply(block$items, function(item) {
        probability <- measurement$response_probabilities[[item]]
        as.vector(log(probability[, -1L, drop = FALSE]) - log(probability[, 1L]))
      }))
    } else {
      means <- measurement$means[, block$items, drop = FALSE]
      variances <- measurement$variances[, block$items, drop = FALSE]
      c(as.vector(means), if (block$varying) as.vector(log(variances) / 2) else
        log(variances[1L, ]) / 2)
    }
  })
  coefficients <- c(as.vector(base$initial_coefficients),
                    as.vector(base$transition_coefficients))
  free <- qr.solve(spec$map, coefficients)
  theta <- c(unlist(blocks), free, rep(0, length(spec$index$loadings)))
  stats::setNames(pmax(theta, spec$lower), spec$names)
}
