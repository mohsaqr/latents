# Latent transition models whose number of profiles differs between occasions
# (ledger LTA-14): `lta(n_profiles = c(2, 3, 3))`, Mplus's wide-format model
# with one class variable per occasion, `CLASSES = c1(2) c2(3) c3(3)` with
# each regressed on the one before.
#
# Every occasion has its own profiles, so the measurement and the transitions
# are occasion-specific by construction, and the transition matrix from
# occasion t to t + 1 has one row per profile of t and one column per profile
# of t + 1. The sequences are summed over by the forward-backward recursions;
# the best EM solution is finished by Newton steps in an unconstrained chart
# (means, log variances, logits against each distribution's largest entry),
# where the standard errors are computed as well.
#
# The parameters travel in three forms: a list of matrices (the recursions and
# the M-step), the vector of `.lop_layout()` (one row per reported parameter)
# and the chart.

#' Stop with a `latents_bad_argument` condition
#' @param ... Passed to [sprintf()].
#' @return Never returns.
#' @noRd
.lop_bad_argument <- function(...) {
  stop(errorCondition(sprintf(...), class = "latents_bad_argument", call = NULL))
}

#' The parameters of a model, one row each
#'
#' @param spec A list with `n_profiles` (one per occasion), `continuous`,
#'   `categorical`, `levels` (one character vector per categorical indicator)
#'   and `variance_model`.
#' @return A data frame with `kind`, `occasion` (of a transition, the one it
#'   leaves), `profile` (`NA` for a variance the profiles share), `item`,
#'   `category` (of a transition, the destination), `simplex` (which
#'   probability distribution a row belongs to, `NA` for the others) and
#'   `name`. Within a matrix of the parameter list the rows run over its
#'   cells column by column, occasion by occasion.
#' @noRd
.lop_layout <- function(spec) {
  sizes <- spec$n_profiles
  occasions <- seq_along(sizes)
  equal <- identical(spec$variance_model, "equal")
  cells <- function(kind, occasion, profiles, items, categories = NA_integer_) {
    grid <- expand.grid(profile = profiles, category = categories, item = items,
                        KEEP.OUT.ATTRS = FALSE)
    data.frame(kind = rep(kind, nrow(grid)), occasion = rep(occasion, nrow(grid)),
               grid[c("profile", "item", "category")])
  }
  gaussian <- function(kind, profiles) lapply(occasions, function(t) {
    cells(kind, t, profiles(t), seq_along(spec$continuous))
  })
  rows <- do.call(rbind, c(
    gaussian("mean", \(t) seq_len(sizes[[t]])),
    gaussian("variance", \(t) if (equal) NA_integer_ else seq_len(sizes[[t]])),
    lapply(occasions, function(t) do.call(rbind, lapply(seq_along(spec$levels), function(item) {
      cells("response", t, seq_len(sizes[[t]]), item, seq_along(spec$levels[[item]]))
    }))),
    list(data.frame(kind = "initial", occasion = 1L, profile = NA_integer_,
                    item = NA_integer_, category = seq_len(sizes[[1L]]))),
    lapply(occasions[-length(sizes)], function(t) {
      cells("transition", t, seq_len(sizes[[t]]), NA_integer_, seq_len(sizes[[t + 1L]]))
    })))
  simplex <- ifelse(rows$kind %in% c("response", "initial", "transition"),
                    paste(rows$kind, rows$occasion, rows$profile, rows$item), NA)
  rows$simplex <- match(simplex, unique(simplex[!is.na(simplex)]))
  rows$name <- vapply(seq_len(nrow(rows)), function(row) {
    at <- rows[row, ]
    owner <- if (is.na(at$profile)) "shared" else sprintf("profile_%d", at$profile)
    switch(at$kind,
      mean = , variance = sprintf("%s.occasion_%d.%s.%s", at$kind, at$occasion, owner,
                                  spec$continuous[[at$item]]),
      response = sprintf("response.occasion_%d.%s.%s.%s", at$occasion, owner,
                         spec$categorical[[at$item]], spec$levels[[at$item]][[at$category]]),
      initial = sprintf("initial.profile_%d", at$category),
      transition = sprintf("transition.occasion_%d.%s.to_profile_%d", at$occasion, owner,
                           at$category))
  }, character(1))
  rownames(rows) <- NULL
  rows
}

#' The vector of a parameter list, in the order of `.lop_layout()`
#' @param parameters A list with `means`, `variances` and `responses` (one
#'   entry per occasion), `initial` and `transitions`.
#' @param spec As for `.lop_layout()`.
#' @return A numeric vector.
#' @noRd
.lop_pack <- function(parameters, spec) {
  equal <- identical(spec$variance_model, "equal")
  c(unlist(lapply(parameters$means, as.vector)),
    unlist(lapply(parameters$variances, \(v) if (equal) v[1L, ] else as.vector(v))),
    unlist(lapply(parameters$responses, \(items) lapply(items, as.vector))),
    parameters$initial, unlist(lapply(parameters$transitions, as.vector)))
}

#' The parameter list of a vector
#' @param values A vector in the order of `.lop_layout()`.
#' @param spec,layout The model and its layout.
#' @return A parameter list, as for `.lop_pack()`.
#' @noRd
.lop_unpack <- function(values, spec, layout) {
  sizes <- spec$n_profiles
  d <- length(spec$continuous)
  pick <- function(kind, t, item = NULL) {
    values[layout$kind == kind & layout$occasion == t &
             (is.null(item) | layout$item %in% item)]
  }
  occasions <- seq_along(sizes)
  equal <- identical(spec$variance_model, "equal")
  list(
    means = lapply(occasions, \(t) matrix(pick("mean", t), sizes[[t]], d)),
    variances = lapply(occasions, \(t) matrix(pick("variance", t), sizes[[t]], d,
                                              byrow = equal)),
    responses = lapply(occasions, \(t) lapply(seq_along(spec$levels), \(item) {
      matrix(pick("response", t, item), sizes[[t]], length(spec$levels[[item]]))
    })),
    initial = values[layout$kind == "initial"],
    transitions = lapply(occasions[-length(sizes)], \(t) {
      matrix(pick("transition", t), sizes[[t]], sizes[[t + 1L]])
    }))
}

#' The unconstrained chart at a point
#'
#' @param values A parameter vector.
#' @param layout The model's layout.
#' @param floor Probabilities at or below it are on the boundary: their
#'   logits are held where they are.
#' @return A list with `free` (the rows estimated), `to` (a vector to the
#'   chart's values of every row) and `from` (the reverse). The reference of
#'   each distribution is its largest entry at `values`.
#' @noRd
.lop_chart <- function(values, layout, floor) {
  in_simplex <- !is.na(layout$simplex)
  groups <- layout$simplex[in_simplex]
  probability <- values[in_simplex]
  largest <- tapply(probability, groups, which.max)
  positions <- split(which(in_simplex), groups)
  references <- unname(mapply(\(rows, at) rows[[at]], positions, largest))
  reference_of <- references[groups]
  fixed <- rep(FALSE, length(values))
  fixed[in_simplex] <- probability <= floor
  list(
    free = setdiff(which(!fixed), references),
    boundary = which(fixed),
    to = function(natural) {
      chart <- natural
      chart[layout$kind == "variance"] <- log(natural[layout$kind == "variance"])
      chart[in_simplex] <- log(pmax(natural[in_simplex], 1e-300)) -
        log(natural[reference_of])
      chart
    },
    from = function(chart) {
      natural <- chart
      natural[layout$kind == "variance"] <- exp(chart[layout$kind == "variance"])
      logits <- chart[in_simplex]
      relative <- exp(logits - tapply(logits, groups, max)[groups])
      natural[in_simplex] <- relative / rowsum(relative, groups)[groups, 1L]
      natural
    })
}

#' The derivative of the reported parameters in the chart
#' @param values A parameter vector.
#' @param layout,free The layout and the chart's free rows.
#' @return A matrix, reported parameters by free chart coordinates.
#' @noRd
.lop_jacobian <- function(values, layout, free) {
  same <- outer(layout$simplex, layout$simplex, `==`)
  same[is.na(same)] <- FALSE
  scale <- ifelse(layout$kind == "mean", 1, values)
  jacobian <- diag(scale, nrow = length(values)) - outer(values, values) * same
  jacobian[, free, drop = FALSE]
}

#' Log densities of every unit at every occasion
#' @param parameters A parameter list.
#' @param design A list with `x` and `codes` (one matrix per occasion, one row
#'   per unit, `NA` where nothing was observed).
#' @return One units-by-profiles matrix per occasion; 0 for a unit that
#'   observed nothing there.
#' @noRd
.lop_emission <- function(parameters, design) {
  lapply(seq_along(design$x), function(t) {
    x <- design$x[[t]]
    codes <- design$codes[[t]]
    vapply(seq_len(nrow(parameters$means[[t]])), function(k) {
      gaussian <- if (ncol(x) == 0L) 0 else {
        rowSums(matrix(stats::dnorm(
          x, rep(parameters$means[[t]][k, ], each = nrow(x)),
          rep(sqrt(parameters$variances[[t]][k, ]), each = nrow(x)), log = TRUE),
          nrow(x)), na.rm = TRUE)
      }
      categorical <- Reduce(`+`, lapply(seq_along(parameters$responses[[t]]), function(item) {
        value <- log(parameters$responses[[t]][[item]][k, codes[, item]])
        value[is.na(codes[, item])] <- 0
        value
      }), 0)
      rep_len(gaussian + categorical, nrow(x))
    }, numeric(nrow(x))) |> matrix(nrow = nrow(x))
  })
}

#' E-step: the forward and backward recursions over rectangular transitions
#'
#' @param parameters A parameter list.
#' @param design As for `.lop_emission()`, with `last` (each unit's last
#'   observed occasion).
#' @return A list with `unit_log_likelihood`, `log_likelihood`, `posterior`
#'   (one units-by-profiles matrix per occasion) and `moves` (one
#'   units-by-origin-by-destination array per transition, zero after a
#'   unit's last observed occasion).
#' @noRd
.lop_expectation <- function(parameters, design) {
  log_density <- .lop_emission(parameters, design)
  n_occasions <- length(log_density)
  offset <- lapply(log_density, \(block) do.call(pmax, as.data.frame(block)))
  density <- Map(\(block, peak) exp(block - peak), log_density, offset)
  n_units <- nrow(density[[1L]])
  scaled <- function(block) {
    total <- rowSums(block)
    list(value = block / total, scale = total)
  }
  # Each occasion's forward probabilities are those of the one before, moved:
  # a recursion.
  forward <- Reduce(function(before, t) {
    scaled((before$value %*% parameters$transitions[[t - 1L]]) * density[[t]])
  }, seq_len(n_occasions)[-1L], accumulate = TRUE,
  init = scaled(rep(parameters$initial, each = n_units) * density[[1L]]))
  backward <- Reduce(function(after, t) {
    ((density[[t + 1L]] * after) %*% t(parameters$transitions[[t]])) / forward[[t + 1L]]$scale
  }, rev(seq_len(n_occasions - 1L)), accumulate = TRUE,
  init = matrix(1, n_units, ncol(density[[n_occasions]])))
  backward <- rev(backward)
  posterior <- Map(\(a, b) a$value * b, forward, backward)
  moves <- lapply(seq_len(n_occasions - 1L), function(t) {
    transition <- parameters$transitions[[t]]
    arriving <- density[[t + 1L]] * backward[[t + 1L]] / forward[[t + 1L]]$scale
    arriving[design$last <= t, ] <- 0
    k <- rep(seq_len(nrow(transition)), times = ncol(transition))
    l <- rep(seq_len(ncol(transition)), each = nrow(transition))
    array(forward[[t]]$value[, k] * arriving[, l] *
            rep(as.vector(transition), each = n_units), c(n_units, dim(transition)))
  })
  unit <- Reduce(`+`, lapply(forward, \(f) log(f$scale))) + Reduce(`+`, offset)
  list(unit_log_likelihood = unit, log_likelihood = sum(unit), posterior = posterior,
       moves = moves)
}

#' Probabilities from expected counts, held above a floor
#' @param counts A matrix, one distribution per row.
#' @param floor The smallest probability.
#' @param previous The distributions to keep where a row has no counts.
#' @return A matrix of probabilities.
#' @noRd
.lop_shares <- function(counts, floor, previous) {
  total <- rowSums(counts)
  shares <- counts / total
  empty <- total <= 0
  shares[empty, ] <- previous[empty, ]
  shares <- pmax(shares, floor)
  shares / rowSums(shares)
}

#' M-step
#' @param parameters The current parameter list.
#' @param expectation The E-step at it.
#' @param design The data by occasion.
#' @param spec The model, with `min_variance` and `min_probability`.
#' @return The updated parameter list.
#' @noRd
.lop_maximization <- function(parameters, expectation, design, spec) {
  gaussian <- Map(function(x, posterior, old_means, old_variances) {
    if (ncol(x) == 0L) return(list(means = old_means, variances = old_variances))
    seen <- !is.na(x)
    filled <- ifelse(seen, x, 0)
    mass <- crossprod(posterior, seen)
    means <- ifelse(mass > 0, crossprod(posterior, filled) / mass, old_means)
    squares <- crossprod(posterior, filled^2) - 2 * means * crossprod(posterior, filled) +
      means^2 * mass
    variances <- if (identical(spec$variance_model, "equal")) {
      matrix(colSums(squares) / colSums(mass), nrow(means), ncol(x), byrow = TRUE)
    } else ifelse(mass > 0, squares / mass, old_variances)
    list(means = means, variances = pmax(variances, spec$min_variance))
  }, design$x, expectation$posterior, parameters$means, parameters$variances)
  responses <- Map(function(codes, posterior, old) {
    lapply(seq_along(old), function(item) {
      code <- codes[, item]
      counts <- crossprod(posterior, outer(code, seq_len(ncol(old[[item]])), `==`) &
                            !is.na(code))
      .lop_shares(counts, spec$min_probability, old[[item]])
    })
  }, design$codes, expectation$posterior, parameters$responses)
  list(means = lapply(gaussian, `[[`, "means"),
       variances = lapply(gaussian, `[[`, "variances"), responses = responses,
       initial = drop(.lop_shares(matrix(colSums(expectation$posterior[[1L]]), 1L),
                                  spec$min_probability, matrix(parameters$initial, 1L))),
       transitions = Map(function(moves, old) {
         .lop_shares(matrix(colSums(moves), nrow(old), ncol(old)), spec$min_probability, old)
       }, expectation$moves, parameters$transitions))
}

#' Each unit's derivative of the log likelihood in the chart
#' @param parameters A parameter list.
#' @param expectation The E-step at it.
#' @param design The data by occasion.
#' @param spec The model.
#' @return A units-by-parameters matrix in the order of `.lop_layout()`
#'   (the columns of references and fixed logits included).
#' @noRd
.lop_unit_scores <- function(parameters, expectation, design, spec) {
  occasions <- seq_along(design$x)
  n_units <- nrow(design$x[[1L]])
  empty <- matrix(0, n_units, 0L)
  residual_blocks <- function(kind) do.call(cbind, lapply(occasions, function(t) {
    do.call(cbind, lapply(seq_along(spec$continuous), function(item) {
      x <- design$x[[t]][, item]
      columns <- vapply(seq_len(spec$n_profiles[[t]]), function(k) {
        residual <- x - parameters$means[[t]][k, item]
        variance <- parameters$variances[[t]][k, item]
        part <- if (identical(kind, "mean")) residual / variance else
          (residual^2 / variance - 1) / 2
        ifelse(is.na(x), 0, expectation$posterior[[t]][, k] * part)
      }, numeric(n_units)) |> matrix(nrow = n_units)
      if (identical(kind, "variance") && identical(spec$variance_model, "equal")) {
        matrix(rowSums(columns), n_units)
      } else columns
    }))
  }))
  # Observed less expected, by distribution: the softmax score.
  distribution <- function(counts, probability) {
    k <- rep(seq_len(nrow(probability)), times = ncol(probability))
    total <- apply(counts, c(1L, 2L), sum)
    matrix(counts, n_units) - total[, k, drop = FALSE] *
      rep(as.vector(probability), each = n_units)
  }
  response_blocks <- do.call(cbind, lapply(occasions, function(t) {
    do.call(cbind, lapply(seq_along(spec$levels), function(item) {
      probability <- parameters$responses[[t]][[item]]
      code <- design$codes[[t]][, item]
      hit <- outer(code, seq_len(ncol(probability)), `==`)
      hit[is.na(hit)] <- FALSE
      posterior <- expectation$posterior[[t]] * !is.na(code)
      k <- rep(seq_len(nrow(probability)), times = ncol(probability))
      category <- rep(seq_len(ncol(probability)), each = nrow(probability))
      distribution(array(posterior[, k] * hit[, category],
                         c(n_units, dim(probability))), probability)
    }))
  }))
  initial <- distribution(array(expectation$posterior[[1L]],
                                c(n_units, 1L, length(parameters$initial))),
                          matrix(parameters$initial, 1L))
  transitions <- do.call(cbind, Map(distribution, expectation$moves, parameters$transitions))
  cbind(residual_blocks("mean") %||% empty, residual_blocks("variance") %||% empty,
        response_blocks %||% empty, initial, transitions)
}

#' Starting values from a partition of each occasion's rows
#'
#' Each occasion's observed rows are partitioned by k-means from random
#' centres (the first start uses the best of ten); the partition, softened so
#' that no profile is empty, gives the measurement, and the moves between the
#' partitions, plus one per cell, the transitions.
#' @param design The data by occasion.
#' @param spec The model.
#' @param start The start's number.
#' @return A parameter list.
#' @noRd
.lop_start <- function(design, spec, start) {
  partitions <- Map(function(x, codes, size) {
    dummies <- do.call(cbind, lapply(seq_along(spec$levels), function(item) {
      outer(codes[, item], seq_along(spec$levels[[item]]), `==`) * 1
    }))
    features <- cbind(x, dummies)
    observed <- rowSums(!is.na(features)) > 0L
    centre <- colMeans(features, na.rm = TRUE)
    spread <- apply(features, 2L, stats::sd, na.rm = TRUE)
    scaled <- sweep(sweep(features, 2L, centre), 2L, ifelse(spread > 0, spread, 1), "/")
    scaled[is.na(scaled)] <- 0
    distinct <- unique(scaled[observed, , drop = FALSE])
    if (nrow(distinct) < size) {
      stop(errorCondition(sprintf(paste(
        "An occasion has %d distinct rows of indicators, fewer than its %d",
        "profiles."), nrow(distinct), size), class = "latents_bad_data", call = NULL))
    }
    centres <- distinct[sample.int(nrow(distinct), size), , drop = FALSE]
    # A starting partition need not be a converged k-means solution.
    clusters <- suppressWarnings(stats::kmeans(
      scaled[observed, , drop = FALSE], if (start == 1L) size else centres,
      iter.max = 25L, nstart = if (start == 1L) 10L else 1L))$cluster
    assigned <- rep(NA_integer_, nrow(x))
    assigned[observed] <- clusters
    assigned
  }, design$x, design$codes, spec$n_profiles)
  posterior <- Map(function(assigned, size) {
    soft <- matrix(0.2 / size, length(assigned), size)
    known <- which(!is.na(assigned))
    soft[cbind(known, assigned[known])] <- 0.8 + 0.2 / size
    soft / rowSums(soft)
  }, partitions, spec$n_profiles)
  moves <- Map(function(before, after, from, to) {
    counts <- table(factor(before, seq_len(from)), factor(after, seq_len(to))) + 1
    array(counts, c(1L, from, to))
  }, partitions[-length(partitions)], partitions[-1L],
  spec$n_profiles[-length(partitions)], spec$n_profiles[-1L])
  overall <- colMeans(do.call(rbind, design$x), na.rm = TRUE)
  d <- length(spec$continuous)
  blank <- list(
    means = lapply(spec$n_profiles, \(size) matrix(overall, size, d, byrow = TRUE)),
    variances = lapply(spec$n_profiles, \(size) matrix(1, size, d)),
    responses = lapply(spec$n_profiles, \(size) lapply(spec$levels, \(categories) {
      matrix(1 / length(categories), size, length(categories))
    })),
    initial = rep(1 / spec$n_profiles[[1L]], spec$n_profiles[[1L]]),
    transitions = Map(\(from, to) matrix(1 / to, from, to),
                      spec$n_profiles[-length(partitions)], spec$n_profiles[-1L]))
  .lop_maximization(blank, list(posterior = posterior, moves = moves), design, spec)
}

#' Number the profiles of each occasion by their first indicator
#'
#' The profiles of two occasions are different profiles, and their numbers
#' carry no meaning; ordering them by the mean (or the expected category) of
#' the first indicator makes the numbers the same whatever start won.
#' @param parameters A parameter list.
#' @return The parameter list, relabelled.
#' @noRd
.lop_relabel <- function(parameters) {
  orders <- Map(function(means, responses) {
    key <- if (ncol(means) > 0L) means[, 1L] else
      drop(responses[[1L]] %*% seq_len(ncol(responses[[1L]])))
    order(key)
  }, parameters$means, parameters$responses)
  steps <- seq_along(parameters$transitions)
  list(means = Map(\(m, o) m[o, , drop = FALSE], parameters$means, orders),
       variances = Map(\(v, o) v[o, , drop = FALSE], parameters$variances, orders),
       responses = Map(\(r, o) lapply(r, \(item) item[o, , drop = FALSE]),
                       parameters$responses, orders),
       initial = parameters$initial[orders[[1L]]],
       transitions = lapply(steps, \(t) {
         parameters$transitions[[t]][orders[[t]], orders[[t + 1L]], drop = FALSE]
       }))
}

#' Finish a solution by Newton's method and compute its information
#'
#' @param values The EM solution, a parameter vector.
#' @param design,spec,layout The data, the model and its layout.
#' @return A list with `values`, `expectation`, `unit_scores` and
#'   `information` (both in the free coordinates of the chart), `free`,
#'   `boundary` and `max_score`. `information` is `NULL` when it is not
#'   positive definite.
#' @noRd
.lop_finish <- function(values, design, spec, layout) {
  chart <- .lop_chart(values, layout, floor = max(1e-6, 2 * spec$min_probability))
  free <- chart$free
  evaluate <- function(point) {
    parameters <- .lop_unpack(chart$from(point), spec, layout)
    expectation <- .lop_expectation(parameters, design)
    scores <- .lop_unit_scores(parameters, expectation, design, spec)[, free, drop = FALSE]
    list(point = point, expectation = expectation, unit_scores = scores,
         score = colSums(scores), log_likelihood = expectation$log_likelihood)
  }
  information_at <- function(point) {
    columns <- vapply(free, function(coordinate) {
      step <- 1e-5 * max(1, abs(point[[coordinate]]))
      moved <- function(sign) {
        there <- point
        there[[coordinate]] <- there[[coordinate]] + sign * step
        evaluate(there)$score
      }
      (moved(-1) - moved(1)) / (2 * step)
    }, numeric(length(free))) |> matrix(nrow = length(free))
    (columns + t(columns)) / 2
  }
  definite <- function(information) {
    roots <- eigen(information, symmetric = TRUE, only.values = TRUE)$values
    all(is.finite(roots)) && min(roots) > 1e-10 * max(roots)
  }
  at <- evaluate(chart$to(values))
  # Newton's method: each step starts where the last one ended.
  advance <- function(at, remaining) {
    if (remaining == 0L || max(abs(at$score)) < 1e-7) return(at)
    information <- information_at(at$point)
    if (!definite(information)) return(at)
    direction <- solve(information, at$score)
    candidates <- lapply(2^-(0:6), function(size) {
      there <- at$point
      there[free] <- there[free] + size * direction
      there
    })
    better <- Reduce(function(found, point) {
      if (!is.null(found)) return(found)
      tried <- evaluate(point)
      if (is.finite(tried$log_likelihood) && tried$log_likelihood >= at$log_likelihood - 1e-9 &&
          max(abs(tried$score)) < max(abs(at$score))) tried
    }, candidates, NULL)
    if (is.null(better)) return(at)
    advance(better, remaining - 1L)
  }
  at <- advance(at, 20L)
  information <- information_at(at$point)
  list(values = chart$from(at$point), expectation = at$expectation,
       unit_scores = at$unit_scores,
       information = if (definite(information)) information,
       free = free, boundary = chart$boundary, max_score = max(abs(at$score)))
}

#' Lay the data out with one row per unit and one block per occasion
#' @param x,codes Rows by continuous indicators; rows by categorical ones.
#' @param unit,occasion Each row's unit and occasion.
#' @param n_units,n_occasions Their numbers.
#' @return A list with `x`, `codes` (one matrix per occasion), `row` (units by
#'   occasions, the data row) and `last`.
#' @noRd
.lop_design <- function(x, codes, unit, occasion, n_units, n_occasions) {
  row <- matrix(NA_integer_, n_units, n_occasions)
  row[cbind(unit, occasion)] <- seq_along(unit)
  blocks <- function(values) lapply(seq_len(n_occasions), function(t) {
    values[row[, t], , drop = FALSE]
  })
  seen <- rowSums(!is.na(cbind(x, codes))) > 0L
  last <- as.integer(tapply(occasion[seen], factor(unit[seen], seq_len(n_units)), max))
  list(x = blocks(x), codes = blocks(codes), row = row, last = last)
}

#' Refuse the options of `lta()` this model does not take
#' @param supplied The names of the arguments of the caller's `lta()` call.
#' @return `NULL`, invisibly.
#' @noRd
.lop_check_options <- function(supplied) {
  taken <- c("data", "vars", "id", "n_profiles", "time", "variance_model", "n_starts",
             "max_iter", "tol", "min_variance", "seed", "missing", "categorical",
             "min_probability", "transitions", "measurement")
  refused <- setdiff(supplied, c(taken, ""))
  if (length(refused) == 0L) return(invisible(NULL))
  .lop_bad_argument(paste(
    "A transition model with its own number of profiles at each occasion",
    "(`n_profiles` with several numbers) does not take %s."),
    paste(sprintf("`%s`", refused), collapse = ", "))
}

#' Fit a transition model with its own number of profiles at each occasion
#'
#' @param data,vars,id,n_profiles,time,variance_model,n_starts,max_iter,tol,min_variance,seed,missing,categorical,min_probability,transitions,measurement
#'   As in [lta()], `n_profiles` with one number per occasion.
#' @param call The call to record.
#' @return A `latents_occasion_profiles` fit.
#' @noRd
.lop_fit <- function(data, vars, id, n_profiles, time,
                     variance_model = c("varying", "equal"), n_starts = 10L,
                     max_iter = 5000L, tol = 1e-10, min_variance = NULL, seed = NULL,
                     missing = c("error", "fiml"), categorical = character(),
                     min_probability = 1e-10, transitions = "occasion",
                     measurement = "occasion", call = NULL) {
  .lop_check_options(names(as.list(call))[-1L])
  if (!identical(transitions, "occasion") || !identical(measurement, "occasion")) {
    .lop_bad_argument(paste(
      "With several numbers in `n_profiles` the profiles and the transitions are",
      "those of each occasion: `transitions` and `measurement` can only be",
      "\"occasion\"."))
  }
  .latents_require("`n_profiles` must hold one positive whole number per occasion" =
    is.numeric(n_profiles) && all(is.finite(n_profiles)) && all(n_profiles >= 1) &&
      all(n_profiles == round(n_profiles)) && any(n_profiles > 1))
  n_profiles <- as.integer(n_profiles)
  variance_model <- .latents_match_arg(variance_model, c("varying", "equal"), "variance_model")
  missing <- .latents_match_arg(missing, c("error", "fiml"), "missing")
  .multilpa_check_arguments(data, vars, id, max(n_profiles), 1L, n_starts, max_iter, tol,
                            min_variance, min_probability, seed, categorical)
  time_values <- .multilpa_time_values(data, time, id, vars)
  occasions <- sort(unique(time_values))
  if (length(occasions) != length(n_profiles)) {
    .lop_bad_argument(paste(
      "`n_profiles` holds %d numbers and `%s` has %d distinct values; it takes one",
      "number per occasion."), length(n_profiles), time, length(occasions))
  }
  prepared <- .multilpa_prepare_indicators(data, vars, categorical, missing, min_probability)
  x <- prepared$x
  codes <- prepared$codes %||% matrix(NA_integer_, nrow(data), 0L)
  groups <- .multilpa_prepare_groups(data[[id]])
  informative <- rowSums(!is.na(cbind(x, codes))) > 0L
  kept <- sort(unique(groups$index[informative]))
  unit <- match(groups$index, kept)
  rows <- which(!is.na(unit))
  design <- .lop_design(x[rows, , drop = FALSE], codes[rows, , drop = FALSE], unit[rows],
                        match(time_values, occasions)[rows], length(kept), length(occasions))
  spec <- list(n_profiles = n_profiles, continuous = prepared$continuous,
               categorical = categorical, levels = unname(prepared$encoded$levels),
               variance_model = variance_model,
               min_variance = .latents_resolve_min_variance(min_variance, x),
               min_probability = min_probability)
  layout <- .lop_layout(spec)
  .latents_local_seed(seed)
  n_observed <- sum(!is.na(x)) + sum(!is.na(codes))
  attempts <- lapply(seq_len(n_starts), function(start) {
    .latents_em(.lop_start(design, spec, start),
                evaluate = \(state) .lop_expectation(state, design),
                maximize = \(state, expectation) .lop_maximization(state, expectation,
                                                                   design, spec),
                max_iter = max_iter, tol = tol,
                settings = .latents_em_settings(decrease_tolerance = 1e-8,
                                                stop_scale = n_observed))
  })
  scores <- vapply(attempts, \(attempt) attempt$expectation$log_likelihood, numeric(1))
  best <- which.max(scores)
  values <- .lop_pack(.lop_relabel(attempts[[best]]$state), spec)
  finished <- .lop_finish(values, design, spec, layout)
  .lop_result(finished, attempts, scores, best, list(
    call = call, vars = vars, id = id, time = time, occasions = occasions, spec = spec,
    layout = layout, design = design, rows = rows, unit = unit, groups = groups,
    kept = kept, time_values = time_values, informative = informative,
    missing = missing, n_observed = n_observed))
}

#' Assemble the fit
#' @param finished From `.lop_finish()`.
#' @param attempts,scores,best The starts, their log likelihoods and the best.
#' @param context What the fit was made from.
#' @return A `latents_occasion_profiles` fit.
#' @noRd
.lop_result <- function(finished, attempts, scores, best, context) {
  spec <- context$spec
  layout <- context$layout
  values <- stats::setNames(finished$values, layout$name)
  n_rows <- length(context$unit)
  occasion <- match(context$time_values, context$occasions)
  posterior <- matrix(NA_real_, n_rows, max(spec$n_profiles))
  invisible(lapply(seq_along(spec$n_profiles), function(t) {
    at <- which(occasion == t & !is.na(context$unit))
    posterior[at, seq_len(spec$n_profiles[[t]])] <<-
      finished$expectation$posterior[[t]][context$unit[at], , drop = FALSE]
  }))
  # One coordinate less than its entries per probability distribution.
  n_parameters <- nrow(layout) - length(unique(stats::na.omit(layout$simplex)))
  log_likelihood <- finished$expectation$log_likelihood
  n_units <- length(context$kept)
  variance_boundary <- any(values[layout$kind == "variance"] <= 2 * spec$min_variance)
  converged <- attempts[[best]]$converged && finished$max_score < 1e-3
  covariance <- if (!is.null(finished$information) && !variance_boundary) {
    .inference_invert(finished$information)
  }
  fit <- structure(list(
    call = context$call, vars = context$vars, id = context$id, time = context$time,
    spec = spec, layout = layout, occasions = context$occasions, coefficients = values,
    parameters = .lop_unpack(finished$values, spec, layout),
    posterior = posterior,
    profile = ifelse(is.na(posterior[, 1L]), NA_integer_,
                     max.col(ifelse(is.na(posterior), -1, posterior), "first")),
    occasion = occasion, time_values = context$time_values,
    group_values = context$groups$values[context$groups$index], unit = context$unit,
    missing = context$missing, n_observations = n_rows,
    # What the likelihood was computed on: each unit's values by occasion.
    data_signature = list(vars = context$vars, levels = spec$levels,
                          units = as.character(context$groups$values[context$kept]),
                          x = lapply(context$design$x, unname),
                          codes = lapply(context$design$codes, unname)),
    n_informative = sum(context$informative), n_units = n_units,
    log_likelihood = log_likelihood, n_parameters = n_parameters,
    aic = -2 * log_likelihood + 2 * n_parameters,
    bic = -2 * log_likelihood + log(n_units) * n_parameters,
    converged = converged, iterations = attempts[[best]]$iterations,
    max_score = finished$max_score, covariance = covariance,
    unit_scores = finished$unit_scores, free = finished$free,
    boundary = layout$name[finished$boundary], variance_boundary = variance_boundary,
    n_best_replicated = sum(scores >= max(scores) -
                              .latents_replication_tolerance(context$n_observed)),
    starts = data.frame(start = seq_along(scores), log_likelihood = scores,
                        converged = vapply(attempts, `[[`, logical(1), "converged"),
                        iterations = vapply(attempts, \(a) as.integer(a$iterations),
                                            integer(1)),
                        selected = seq_along(scores) == best)),
    class = "latents_occasion_profiles")
  if (!converged) {
    warning(warningCondition(sprintf(paste(
      "The fit did not converge: the largest derivative of the log likelihood at the",
      "reported estimates is %.2g. Increase `max_iter` or `n_starts`."), fit$max_score),
      class = "latents_unconverged", call = NULL))
  }
  if (variance_boundary) {
    warning(warningCondition(paste(
      "A variance is at its lower bound `min_variance`: a profile sits on one value of",
      "an indicator. Wald inference is withheld; `variance_model = \"equal\"` gives the",
      "profiles of an occasion one variance."), class = "latents_boundary", call = NULL))
  } else if (is.null(covariance)) {
    warning(warningCondition(paste(
      "The observed information is not positive definite: a parameter is not determined",
      "by these data, and standard errors are withheld."),
      class = "latents_boundary", call = NULL))
  } else if (length(finished$boundary) > 0L) {
    warning(warningCondition(sprintf(paste(
      "%d estimated probabilit%s at zero: %s held there for the standard errors of the",
      "others."), length(finished$boundary),
      if (length(finished$boundary) == 1L) "y is" else "ies are",
      if (length(finished$boundary) == 1L) "it is" else "they are"),
      class = "latents_boundary", call = NULL))
  }
  fit
}

#' Covariance of the reported parameters
#' @param fit A `latents_occasion_profiles` fit.
#' @param type `"observed"`, `"robust"` or `"opg"`.
#' @return A named covariance matrix; raises `latents_boundary_fit` when the
#'   fit has none.
#' @noRd
.lop_vcov <- function(fit, type = "observed") {
  if (is.null(fit$covariance)) {
    stop(errorCondition(paste(
      "This fit has a variance at its bound or an information that is not positive",
      "definite, so it has no Wald covariance."), class = "latents_boundary_fit",
      call = NULL))
  }
  if (!identical(type, "observed")) {
    .inference_require_rank(fit$unit_scores, paste(
      "%d units give scores of rank %d for %d parameters; the robust and outer-product",
      "covariances need at least as many units as parameters. Use the observed",
      "information."), formatted = TRUE)
  }
  meat <- crossprod(fit$unit_scores)
  covariance <- switch(type, observed = fit$covariance,
    robust = .inference_sandwich(fit$covariance, meat, fit$n_units),
    opg = .inference_invert(meat))
  jacobian <- .lop_jacobian(unname(fit$coefficients), fit$layout, fit$free)
  result <- jacobian %*% covariance %*% t(jacobian)
  dimnames(result) <- list(names(fit$coefficients), names(fit$coefficients))
  result
}

#' The share of the units in each profile at each occasion
#' @param parameters A parameter list.
#' @return The model-implied shares, occasion after occasion.
#' @noRd
.lop_prevalence <- function(parameters) {
  unlist(Reduce(\(share, transition) drop(share %*% transition), parameters$transitions,
                accumulate = TRUE, init = parameters$initial))
}

#' Tables of the fit
#' @param fit A `latents_occasion_profiles` fit, or `NULL`.
#' @return Table names, the primary one first.
#' @noRd
.lop_tables <- function(fit = NULL) {
  c("transitions", "prevalence",
    if (is.null(fit) || length(fit$spec$continuous) > 0L) "profiles",
    if (is.null(fit) || length(fit$spec$categorical) > 0L) "responses",
    "coefficients", "assignments", "posteriors", "entropy", "information_criteria",
    "fit", "starts", if (!is.null(fit[["data"]])) "data")
}

#' One table of the fit
#' @param fit A `latents_occasion_profiles` fit.
#' @param what The table's name.
#' @param level,vcov_type Confidence level and covariance type.
#' @return A data frame.
#' @noRd
.lop_table <- function(fit, what, level = 0.95, vcov_type = "observed") {
  layout <- fit$layout
  spec <- fit$spec
  sizes <- spec$n_profiles
  wald <- function(estimate, error, kind, name) {
    # A probability held at zero has no standard error.
    error[!is.na(error) & error <= 0] <- NA_real_
    bounds <- .multilpa_wald_bounds(estimate, error, kind, .inference_critical(level))
    stats::setNames(data.frame(unname(estimate), unname(error), unname(bounds$low),
                               unname(bounds$high)),
                    c(name, "standard_error", "conf_low", "conf_high"))
  }
  covariance <- if (!is.null(fit$covariance) && what %in% c(
    "transitions", "prevalence", "profiles", "responses", "coefficients")) {
    .lop_vcov(fit, vcov_type)
  }
  errors <- if (is.null(covariance)) rep(NA_real_, nrow(layout)) else
    sqrt(pmax(diag(covariance), 0))
  scale <- c(mean = "real", variance = "positive", response = "probability",
             initial = "probability", transition = "probability")
  estimates <- function(kind, name) {
    chosen <- layout$kind == kind
    cbind(layout[chosen, c("occasion", "profile", "item", "category")],
          wald(fit$coefficients[chosen], errors[chosen], rep(scale[[kind]], sum(chosen)), name))
  }
  fitted_rows <- !is.na(fit$unit)
  switch(what,
    transitions = {
      table <- estimates("transition", "probability")
      table <- table[order(table$occasion, table$profile, table$category), ]
      data.frame(occasion = table$occasion, from = table$profile, to = table$category,
                 table[c("probability", "standard_error", "conf_low", "conf_high")],
                 row.names = NULL)
    },
    prevalence = {
      implied <- \(values) .lop_prevalence(.lop_unpack(values, spec, layout))
      values <- unname(fit$coefficients)
      share <- implied(values)
      error <- if (is.null(covariance)) rep(NA_real_, length(share)) else {
        .inference_delta_se(.inference_numeric_jacobian(implied, values), covariance)
      }
      data.frame(occasion = rep(seq_along(sizes), times = sizes),
                 profile = sequence(sizes),
                 wald(share, error, rep("probability", length(share)), "probability"),
                 n_assigned = unlist(lapply(seq_along(sizes), \(t) {
                   tabulate(fit$profile[fit$occasion == t & fitted_rows], sizes[[t]])
                 })), row.names = NULL)
    },
    profiles = {
      means <- estimates("mean", "mean")
      spread <- estimates("variance", "variance")
      at <- match(paste(means$occasion, if (identical(spec$variance_model, "equal")) NA else
                          means$profile, means$item),
                  paste(spread$occasion, spread$profile, spread$item))
      data.frame(occasion = means$occasion, profile = means$profile,
                 indicator = spec$continuous[means$item],
                 means[c("mean", "standard_error", "conf_low", "conf_high")],
                 variance = spread$variance[at],
                 variance_standard_error = spread$standard_error[at], row.names = NULL)
    },
    responses = {
      table <- estimates("response", "probability")
      data.frame(occasion = table$occasion, profile = table$profile,
                 indicator = spec$categorical[table$item],
                 category = mapply(\(item, at) spec$levels[[item]][[at]], table$item,
                                   table$category),
                 table[c("probability", "standard_error", "conf_low", "conf_high")],
                 row.names = NULL)
    },
    coefficients = data.frame(
      parameter = layout$name, block = layout$kind,
      wald(fit$coefficients, errors, scale[layout$kind], "estimate"), row.names = NULL),
    assignments = {
      posterior <- fit$posterior
      added <- stats::setNames(
        data.frame(fit$profile, 1 - posterior[cbind(seq_len(nrow(posterior)), fit$profile)],
                   posterior, row.names = NULL),
        c("profile", "uncertainty", paste0("posterior_profile_", seq_len(ncol(posterior)))))
      frame <- .latents_joinable_data(fit, names(added)) %||% stats::setNames(
        data.frame(fit$group_values, fit$time_values), c(fit$id, fit$time))
      .latents_unmark_data(cbind(frame, added))
    },
    posteriors = {
      cells <- which(!is.na(fit$posterior), arr.ind = TRUE)
      cells <- cells[order(cells[, 1L], cells[, 2L]), , drop = FALSE]
      data.frame(row = cells[, 1L], occasion = fit$occasion[cells[, 1L]],
                 profile = cells[, 2L], posterior = fit$posterior[cells],
                 modal = fit$profile[cells[, 1L]] == cells[, 2L], row.names = NULL)
    },
    entropy = do.call(rbind, lapply(seq_along(sizes), function(t) {
      at <- fit$occasion == t & fitted_rows
      posterior <- fit$posterior[at, seq_len(sizes[[t]]), drop = FALSE]
      total <- -sum(ifelse(posterior > 0, posterior * log(posterior), 0))
      data.frame(occasion = t, n_profiles = sizes[[t]], n_units = sum(at),
                 entropy_sum = total,
                 relative_entropy = if (sizes[[t]] > 1L) {
                   1 - total / (sum(at) * log(sizes[[t]]))
                 } else NA_real_)
    })),
    information_criteria = data.frame(
      log_likelihood = fit$log_likelihood, n_parameters = fit$n_parameters,
      aic = fit$aic, bic = fit$bic),
    fit = data.frame(
      n_profiles = paste(sizes, collapse = ", "), log_likelihood = fit$log_likelihood,
      n_parameters = fit$n_parameters, aic = fit$aic, bic = fit$bic, n_units = fit$n_units,
      n_observations = fit$n_informative, n_occasions = length(sizes),
      converged = fit$converged, n_boundary = length(fit$boundary),
      n_best_replicated = fit$n_best_replicated, max_score = fit$max_score),
    starts = fit$starts,
    data = .latents_unmark_data(.latents_fit_data(fit)))
}

#' Draw from the model: simulate()'s drawer for this class
#' @param object A `latents_occasion_profiles` fit.
#' @param design The fitted data.
#' @return A list with `data`, `profile` and `group_class` (`NULL`).
#' @noRd
.lop_simulate <- function(object, design) {
  parameters <- object$parameters
  spec <- object$spec
  n_units <- object$n_units
  # Each occasion's profile depends on the one before.
  states <- do.call(cbind, Reduce(function(state, transition) {
    .latents_draw_rows(transition[state, , drop = FALSE])
  }, parameters$transitions, accumulate = TRUE,
  init = .latents_draw_rows(matrix(parameters$initial, n_units, length(parameters$initial),
                                   byrow = TRUE))))
  rows <- which(!is.na(object$unit))
  occasion <- object$occasion[rows]
  profile <- rep(NA_integer_, nrow(design))
  profile[rows] <- states[cbind(object$unit[rows], occasion)]
  by_occasion <- function(draw, blank) {
    values <- rep(blank, nrow(design))
    invisible(lapply(seq_along(spec$n_profiles), function(t) {
      at <- rows[occasion == t]
      values[at] <<- draw(t, profile[at])
    }))
    values
  }
  continuous <- lapply(seq_along(spec$continuous), function(item) {
    by_occasion(\(t, state) stats::rnorm(length(state), parameters$means[[t]][state, item],
                                         sqrt(parameters$variances[[t]][state, item])), NA_real_)
  })
  categorical <- lapply(seq_along(spec$levels), function(item) {
    codes <- by_occasion(\(t, state) .latents_draw_rows(
      parameters$responses[[t]][[item]][state, , drop = FALSE]), NA_integer_)
    factor(spec$levels[[item]][codes], levels = spec$levels[[item]])
  })
  list(data = as.data.frame(stats::setNames(c(continuous, categorical),
                                            c(spec$continuous, spec$categorical)),
                            optional = TRUE, stringsAsFactors = FALSE),
       profile = profile, group_class = NULL)
}

#' Compare fits with different numbers of profiles by occasion
#' @param fits A list of `latents_occasion_profiles` fits.
#' @param labels Their names.
#' @param test The `test` argument of [compare_models()].
#' @return A `latents_comparison` table, one row per fit.
#' @noRd
.lop_compare <- function(fits, labels, test) {
  if (!identical(test, "none")) {
    .lop_bad_argument(paste(
      "Models with different numbers of profiles are not nested in the regular sense;",
      "compare them on their information criteria (`test = \"none\"`)."))
  }
  if (anyDuplicated(labels)) .lop_bad_argument("Every model needs a distinct name.")
  signature <- \(fit) fit$data_signature
  same <- vapply(fits, \(fit) identical(signature(fit), signature(fits[[1L]])), logical(1))
  if (!all(same)) {
    stop(errorCondition(sprintf(paste(
      "%s %s fitted to different data from %s: information criteria compare models only",
      "on the same indicators and observations."), paste(labels[!same], collapse = ", "),
      if (sum(!same) > 1L) "are" else "is", labels[[1L]]),
      class = "latents_incomparable_models", call = NULL))
  }
  table <- do.call(rbind, Map(function(fit, label) {
    entropy <- .lop_table(fit, "entropy")
    data.frame(model = label, n_profiles = paste(fit$spec$n_profiles, collapse = ", "),
               n_parameters = fit$n_parameters, log_likelihood = fit$log_likelihood,
               aic = fit$aic, bic = fit$bic,
               entropy = min(entropy$relative_entropy, na.rm = TRUE),
               smallest_share = min(.lop_prevalence(fit$parameters)),
               converged = fit$converged, n_best_replicated = fit$n_best_replicated)
  }, fits, labels))
  rownames(table) <- NULL
  table$delta_bic <- table$bic - min(table$bic)
  relative <- exp(-table$delta_bic / 2)
  table$bic_weight <- relative / sum(relative)
  column <- .latents_column
  table <- .latents_table(table, title = "Model comparison", display = list(
    column("Model", "model", "text"), column("Profiles", "n_profiles", "text"),
    column("k", "n_parameters", "integer"), column("LogLik", "log_likelihood"),
    column("BIC", "bic"),
    column(if (isTRUE(l10n_info()$`UTF-8`)) "\u0394BIC" else "dBIC", "delta_bic"),
    column("Weight", "bic_weight", "share"), column("Lowest entropy", "entropy")))
  attr(table, "models") <- stats::setNames(fits, labels)
  class(table) <- c("latents_comparison", class(table))
  table
}

#' @noRd
#' @export
get_results.latents_occasion_profiles <- function(x, what = "transitions", level = 0.95,
                                                  vcov_type = c("observed", "robust", "opg"),
                                                  ...) {
  .latents_require("`level` must be a single finite number in (0, 1)" =
    is.numeric(level) && length(level) == 1L && is.finite(level) && level > 0 && level < 1)
  what <- .multilpa_match_table(what, .lop_tables(x))
  .multilpa_check_table_arguments(what, character(), list(...))
  vcov_type <- .latents_match_arg(vcov_type, c("observed", "robust", "opg"), "vcov_type")
  if (identical(what, "all")) {
    return(lapply(stats::setNames(nm = .lop_tables(x)), \(name) {
      .lop_table(x, name, level, vcov_type)
    }))
  }
  .lop_table(x, what, level, vcov_type)
}

#' @noRd
#' @param row.names The row names of the result, as in the generic.
#' @param optional Unused; part of the generic.
#' @export
as.data.frame.latents_occasion_profiles <- function(x, row.names = NULL, optional = FALSE,
                                                    what = "transitions", ...) {
  if (identical(what, "all")) {
    .lop_bad_argument(paste("`as.data.frame()` returns one table;",
                            "`get_results(x, what = \"all\")` returns them all."))
  }
  result <- .latents_unrounded(get_results.latents_occasion_profiles(x, what = what, ...))
  row.names(result) <- row.names
  result
}

#' @noRd
#' @export
print.latents_occasion_profiles <- function(x, ...) {
  cat(sprintf(paste0(
    "Latent transition model with %s profiles at occasions 1 to %d\n",
    "%d units, %d observations; log-likelihood %.3f, %d parameters, BIC %.3f\n",
    "converged: %s\n"),
    paste(x$spec$n_profiles, collapse = ", "), length(x$spec$n_profiles), x$n_units,
    x$n_informative, x$log_likelihood, x$n_parameters, x$bic,
    if (x$converged) "yes" else "no"))
  cat(paste("Tables: get_results(x, what = ), e.g. \"transitions\", \"prevalence\",",
            sprintf("\"%s\";", if (length(x$spec$continuous) > 0L) "profiles" else "responses"),
            "summary(x).\n"))
  invisible(x)
}

#' @noRd
#' @export
summary.latents_occasion_profiles <- function(object, level = 0.95,
                                              vcov_type = c("observed", "robust", "opg"),
                                              ...) {
  .latents_warn_unused_arguments(list(...), "summary()", "It takes `level` and `vcov_type`.")
  structure(list(fit = object[setdiff(names(object), "data")],
                 tables = get_results.latents_occasion_profiles(
                   object, "all", level = level, vcov_type = vcov_type)),
            class = "summary_latents_occasion_profiles")
}

#' @noRd
#' @export
print.summary_latents_occasion_profiles <- function(x, digits = NULL, rows = 10L, ...) {
  .multilpa_check_print_arguments(digits, rows)
  print.latents_occasion_profiles(x$fit)
  .multilpa_print_tables(x$tables, rows = rows, digits = digits)
  .multilpa_print_table_footer(x$tables)
  invisible(x)
}

#' @noRd
#' @export
get_results.summary_latents_occasion_profiles <- function(x, what = NULL, ...) {
  what <- .multilpa_match_table(what, names(x$tables))
  .multilpa_check_table_arguments(what, character(), list(...))
  if (identical(what, "all")) return(x$tables)
  x$tables[[what]]
}

#' @noRd
#' @param row.names,optional Unused; part of the generic.
#' @export
as.data.frame.summary_latents_occasion_profiles <- function(x, row.names = NULL,
                                                            optional = FALSE, ...) {
  .multilpa_coerce(x, row.names, list(...))
}

#' @noRd
#' @export
coef.latents_occasion_profiles <- function(object, ...) object$coefficients

#' @noRd
#' @param type Covariance type, as `vcov_type`.
#' @export
vcov.latents_occasion_profiles <- function(object, type = c("observed", "robust", "opg"),
                                           ...) {
  .latents_warn_unused_arguments(list(...), "vcov()", "Choose the covariance with `type =`.")
  .lop_vcov(object, .latents_match_arg(type, c("observed", "robust", "opg"), "type"))
}

#' @noRd
#' @export
logLik.latents_occasion_profiles <- function(object, ...) {
  structure(object$log_likelihood, df = object$n_parameters, nobs = object$n_units,
            class = "logLik")
}

#' @noRd
#' @export
nobs.latents_occasion_profiles <- function(object, ...) object$n_units

#' @noRd
#' @export
plot.latents_occasion_profiles <- function(x, main = NULL, subtitle = NULL, ...) {
  .latents_warn_unused_arguments(
    list(...), "plot()",
    "Style the returned plot with ggplot2, for example `+ ggplot2::theme()`.")
  .gg_require()
  frame <- .lop_table(x, "transitions")
  frame$step <- factor(sprintf("Occasion %d to %d", frame$occasion, frame$occasion + 1L))
  frame$from <- factor(frame$from)
  frame$to <- factor(frame$to)
  frame$text_colour <- .gg_ink(.gg_probability_fill(frame$probability))
  ggplot2::ggplot(frame, ggplot2::aes(x = to, y = from, fill = probability)) +
    ggplot2::geom_tile(colour = "white") +
    ggplot2::geom_text(ggplot2::aes(label = sprintf("%.2f", probability),
                                    colour = text_colour), size = 3.2) +
    ggplot2::facet_wrap(~step, scales = "free") +
    ggplot2::scale_colour_identity() +
    .gg_probability_scale("Probability") +
    .gg_theme() +
    ggplot2::labs(x = "To", y = "From") +
    .gg_titles(main, subtitle, "Transition probabilities",
               "Profiles are those of each occasion", NULL)
}
