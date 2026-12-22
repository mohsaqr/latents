# Options of the random-intercept latent transition model.
#
# R/lta-random-intercept.R holds the model with one chain and a measurement
# that is the same at every occasion. This file holds the model with any of
# measurement per occasion (of every indicator or of some), direct effects of
# covariates on indicators, and several group classes of persons, each with
# its own chain. Indicator d of person i in profile s at occasion t has the
# linear predictor
#
#   linear = b[t, s, d] + gamma[t, s, d]' z[i, t] + lambda[d] eta_i,
#
# with b (and an ordinal indicator's category intercepts, a continuous one's
# residual variance) the same at every occasion for an invariant indicator
# and free per occasion otherwise; gamma zero without a direct effect, the
# same in every profile for an effect that is "equal" and free per profile
# for one that is "varying", per occasion where the indicator is. The
# loadings are the same at every occasion: the intercept is the person's, not
# the occasion's. A person belongs to group class g with a probability that
# is a multinomial logit of the group covariates (class 1 the reference),
# and within the class the states follow the class's initial and transition
# logits. With every loading at zero the model is that of `lta()` with the
# same options and no random intercept.
#
# The model is written on the same packed vector, design, forward recursion
# and scores as the model of R/lta-random-intercept.R, whose functions hand
# over to the ones here when the specification carries an `extension`.

#' What a random-intercept transition model has beyond one invariant chain
#'
#' @param n_occasions Number of occasions of the layout.
#' @param items The indicators.
#' @param occasion_items The indicators measured afresh at each occasion.
#' @param effects `NULL`, or the direct effects: a data frame with `item` (the
#'   indicator's position), `column` (the covariate's position in
#'   `covariates`) and `varying` (whether the effect differs by profile).
#' @param covariates The covariates of the direct effects.
#' @param n_group_classes Number of group classes.
#' @param group_terms Names of the columns of the design of the group-class
#'   logits: `"(Intercept)"` and the group covariates.
#' @return A list with the arguments, `per_occasion` (one logical per
#'   indicator) in place of `occasion_items`.
#' @noRd
.lta_rix_extension <- function(n_occasions, items, occasion_items = character(),
                               effects = NULL, covariates = character(),
                               n_group_classes = 1L, group_terms = "(Intercept)") {
  effects <- effects %||% data.frame(item = integer(), column = integer(),
                                     varying = logical())
  stopifnot(
    "`n_occasions` must be a count of at least two" =
      length(n_occasions) == 1L && n_occasions >= 2L,
    "`occasion_items` must be among `items`" = all(occasion_items %in% items),
    "`effects` must give `item`, `column` and `varying`" =
      is.data.frame(effects) && all(c("item", "column", "varying") %in% names(effects)),
    "`effects` must point at an indicator and a covariate" =
      all(effects$item %in% seq_along(items)) &&
      all(effects$column %in% seq_along(covariates)),
    "`n_group_classes` must be a positive count" =
      length(n_group_classes) == 1L && n_group_classes >= 1L,
    "`group_terms` must name the columns of the group design" =
      is.character(group_terms) && length(group_terms) >= 1L)
  list(n_occasions = as.integer(n_occasions), per_occasion = items %in% occasion_items,
       effects = effects, covariates = covariates,
       n_group_classes = as.integer(n_group_classes), group_terms = group_terms)
}

#' Stack data frames, some of them `NULL`
#' @param parts A list of data frames with the same columns, or `NULL`s.
#' @param empty The data frame returned when there is none.
#' @return One data frame.
#' @noRd
.lta_rix_stack <- function(parts, empty) {
  parts <- Filter(Negate(is.null), parts)
  if (length(parts) == 0L) return(empty)
  out <- do.call(rbind, parts)
  row.names(out) <- NULL
  out
}

#' Positions of each block in the packed vector of a model with options
#'
#' The order is that of `.lta_ri_blocks()`, with the direct effects and the
#' group-class logits after it. A block of the measurement holds one
#' parameter per free cell: an invariant indicator has the cells of occasion
#' 1, which serve every occasion. The initial and transition logits are
#' stored a design column at a time, and within a column by group class.
#'
#' @param n_profiles Number of profiles.
#' @param spec Result of `.lta_ri_spec()` with an `extension`.
#' @return A list with the positions `intercepts`, `loadings`, `initial`,
#'   `transition`, `category`, `variance`, `direct` and `group`; `cells`, the
#'   tables of the free cells of the intercepts, category intercepts,
#'   variances and direct effects (`occasion`, `profile`, `item`, `category`,
#'   `column`, `position`; a `profile` of `NA` is every profile);
#'   `intercept_index` and `variance_index` (occasions by profiles by items)
#'   and `direct_index` (by covariates too), the position of the parameter
#'   each cell reads, 0 for none; `category_index` (per ordinal indicator,
#'   occasions by categories but the first); `tabled_slot` (per occasion, the
#'   first occasion with the same parameters of the tabled indicators);
#'   `tabled_effects` (whether a tabled indicator has a direct effect);
#'   `n_initial_terms`, `n_transition_terms`, `free_moves`, `n_profiles` and
#'   `n`.
#' @noRd
.lta_rix_blocks <- function(n_profiles, spec) {
  extension <- spec$extension
  cached <- extension$blocks
  if (!is.null(cached) && cached$n_profiles == n_profiles) return(cached)
  n_items <- spec$n_items
  n_occasions <- extension$n_occasions
  n_classes <- extension$n_group_classes
  per_occasion <- extension$per_occasion
  effects <- extension$effects
  n_covariates <- length(extension$covariates)
  profiles <- seq_len(n_profiles)
  occasions <- seq_len(n_occasions)
  place <- function(cells, offset) {
    cells$position <- offset + seq_len(nrow(cells))
    row.names(cells) <- NULL
    cells
  }
  # Item fastest, then profile, then occasion: at one occasion the order of
  # the model without options.
  grid <- expand.grid(item = seq_len(n_items), profile = profiles, occasion = occasions)
  held <- grid$occasion == 1L | per_occasion[grid$item]
  family <- spec$family[grid$item]
  # An ordinal indicator's last profile is its reference.
  intercept <- place(grid[held & !(family == "ordinal" & grid$profile == n_profiles), ], 0L)
  n_intercepts <- nrow(intercept)
  n_moves <- n_profiles * (n_profiles - 1L)
  origin <- rep(profiles, each = n_profiles - 1L)
  destination <- unlist(lapply(profiles, function(profile) profiles[-profile]))
  n_initial_terms <- length(spec$initial_terms)
  n_transition_terms <- length(spec$transition_terms)
  n_initial <- n_initial_terms * n_classes * (n_profiles - 1L)
  n_transition <- n_transition_terms * n_classes * n_moves
  chain <- n_intercepts + n_items + n_initial + n_transition
  sizes <- ifelse(spec$family == "ordinal", spec$n_categories - 1L, 0L)
  category <- place(.lta_rix_stack(lapply(occasions, function(occasion) {
    .lta_rix_stack(lapply(spec$ordinal, function(item) {
      if (occasion > 1L && !per_occasion[item]) return(NULL)
      data.frame(occasion = occasion, item = item, category = seq_len(sizes[item]) + 1L)
    }), NULL)
  }), data.frame(occasion = integer(), item = integer(), category = integer())), chain)
  equal <- identical(spec$variance_model, "equal")
  variance <- place(grid[held & family == "continuous" & (!equal | grid$profile == 1L), ],
                    chain + nrow(category))
  if (equal) variance$profile <- rep(NA_integer_, nrow(variance))
  measured <- chain + nrow(category) + nrow(variance)
  # By effect, then occasion, then profile.
  direct <- place(.lta_rix_stack(lapply(seq_len(nrow(effects)), function(effect) {
    item <- effects$item[effect]
    expand.grid(profile = if (effects$varying[effect]) profiles else NA_integer_,
                occasion = if (per_occasion[item]) occasions else 1L,
                item = item, column = effects$column[effect])
  }), data.frame(profile = integer(), occasion = integer(), item = integer(),
                 column = integer())), measured)
  n_group <- (n_classes - 1L) * length(extension$group_terms)
  # The cells a parameter serves: every occasion of an invariant indicator,
  # every profile of a parameter the profiles share.
  served <- function(cells) {
    .lta_rix_stack(lapply(seq_len(nrow(cells)), function(row) {
      cell <- cells[row, , drop = FALSE]
      expand.grid(occasion = if (per_occasion[cell$item]) cell$occasion else occasions,
                  profile = if (is.na(cell$profile)) profiles else cell$profile,
                  item = cell$item, column = cell$column %||% NA_integer_,
                  position = cell$position)
    }), data.frame(occasion = integer(), profile = integer(), item = integer(),
                   column = integer(), position = integer()))
  }
  spread <- function(cells) {
    index <- array(0L, c(n_occasions, n_profiles, n_items))
    reach <- served(cells)
    index[cbind(reach$occasion, reach$profile, reach$item)] <- reach$position
    index
  }
  direct_index <- array(0L, c(n_occasions, n_profiles, n_items, max(1L, n_covariates)))
  reach <- served(direct)
  direct_index[cbind(reach$occasion, reach$profile, reach$item, reach$column)] <-
    reach$position
  category_index <- lapply(seq_len(n_items), function(item) {
    if (sizes[item] == 0L) return(NULL)
    index <- matrix(category$position[category$item == item], ncol = sizes[item],
                    byrow = TRUE)
    if (per_occasion[item]) index else index[rep(1L, n_occasions), , drop = FALSE]
  })
  tabled_effects <- any(effects$item %in% spec$tabled)
  list(intercepts = intercept$position, loadings = n_intercepts + seq_len(n_items),
       initial = n_intercepts + n_items + seq_len(n_initial),
       transition = n_intercepts + n_items + n_initial + seq_len(n_transition),
       n_initial_terms = n_initial_terms, n_transition_terms = n_transition_terms,
       category = category$position, variance = variance$position,
       direct = direct$position, group = measured + nrow(direct) + seq_len(n_group),
       free_moves = (destination - 1L) * n_profiles + origin,
       cells = list(intercept = intercept, category = category, variance = variance,
                    direct = direct),
       intercept_index = spread(intercept), variance_index = spread(variance),
       direct_index = direct_index, category_index = category_index,
       tabled_slot = if (any(per_occasion[spec$tabled]) || tabled_effects) occasions else
         rep(1L, n_occasions),
       tabled_effects = tabled_effects, n_profiles = as.integer(n_profiles),
       n = measured + nrow(direct) + n_group)
}

#' Names of the packed parameters of a model with options
#'
#' Those of `.lta_ri_names()`, with `occasion_t` before the profile of a
#' parameter that is measured per occasion (`intercept.occasion_2.profile_1.u1`),
#' `group_class_g` before the cell of an initial or transition logit when
#' there are several group classes (`transition.group_class_2.profile_1->profile_2`),
#' the direct effects (`direct.u1.z`, `direct.profile_1.u1.z`) and the
#' group-class logits against the first class (`group.group_class_2`,
#' `group.w.group_class_2`).
#'
#' @inheritParams .lta_rix_blocks
#' @return A character vector in packing order.
#' @noRd
.lta_rix_names <- function(n_profiles, spec) {
  blocks <- .lta_rix_blocks(n_profiles, spec)
  extension <- spec$extension
  items <- spec$items
  n_classes <- extension$n_group_classes
  profiles <- paste0("profile_", seq_len(n_profiles))
  classes <- if (n_classes > 1L) paste0("group_class_", seq_len(n_classes), ".") else ""
  prefix <- function(cells) {
    paste0(ifelse(extension$per_occasion[cells$item],
                  sprintf("occasion_%d.", cells$occasion), ""),
           ifelse(is.na(cells$profile %||% NA_integer_), "",
                  paste0(profiles[cells$profile %||% 1L], ".")))
  }
  moves <- unlist(lapply(seq_len(n_profiles), function(origin) {
    sprintf("%s->%s", profiles[origin], profiles[-origin])
  }))
  by_term <- function(kind, terms, cells) {
    unlist(lapply(terms, function(term) {
      sprintf("%s.%s%s", kind,
              if (identical(term, "(Intercept)")) "" else paste0(term, "."), cells)
    }))
  }
  cells <- blocks$cells
  c(sprintf("%s.%s%s", ifelse(spec$family[cells$intercept$item] == "ordinal",
                              "location", "intercept"),
            prefix(cells$intercept), items[cells$intercept$item]),
    sprintf("loading.%s", items),
    by_term("initial", spec$initial_terms,
            paste0(rep(classes, each = n_profiles - 1L), profiles[-n_profiles])),
    by_term("transition", spec$transition_terms,
            paste0(rep(classes, each = length(moves)), moves)),
    sprintf("category.%s%s.%d", prefix(cells$category), items[cells$category$item],
            cells$category$category),
    sprintf("log_variance.%s%s", prefix(cells$variance), items[cells$variance$item]),
    sprintf("direct.%s%s.%s", prefix(cells$direct), items[cells$direct$item],
            extension$covariates[cells$direct$column]),
    if (n_classes > 1L) {
      by_term("group", extension$group_terms, paste0("group_class_", seq_len(n_classes)[-1L]))
    })
}

#' Unpack the parameter vector of a model with options
#'
#' @param theta Packed parameters.
#' @inheritParams .lta_rix_blocks
#' @return What `.lta_ri_unpack()` returns, read at occasion 1 and group
#'   class 1, and with it `occasions` (per occasion: `intercepts`, `category`,
#'   `variance`, and `direct`, profiles by items by covariates, `NULL` without
#'   effects), `classes` (per group class: `intercepts`,
#'   `initial_coefficients` and `transition_coefficients`, as
#'   `.lta_ri_chain()` reads them) and `group_coefficients` (group design
#'   columns by classes but the first).
#' @noRd
.lta_rix_unpack <- function(theta, n_profiles, spec) {
  blocks <- .lta_rix_blocks(n_profiles, spec)
  stopifnot("`theta` must hold one value per parameter" =
              is.numeric(theta) && length(theta) == blocks$n)
  extension <- spec$extension
  n_items <- spec$n_items
  n_classes <- extension$n_group_classes
  n_covariates <- length(extension$covariates)
  values <- c(0, unname(theta))
  at <- function(index) array(values[index + 1L], dim(index))
  intercepts <- at(blocks$intercept_index)
  variance <- spec$min_variance + exp(at(blocks$variance_index))
  variance[blocks$variance_index == 0L] <- NA_real_
  direct <- at(blocks$direct_index)
  occasions <- lapply(seq_len(extension$n_occasions), function(occasion) {
    list(intercepts = matrix(intercepts[occasion, , ], n_profiles, n_items),
         category = lapply(blocks$category_index, function(index) {
           if (!is.null(index)) c(0, values[index[occasion, ] + 1L])
         }),
         variance = matrix(variance[occasion, , ], n_profiles, n_items),
         direct = if (n_covariates > 0L) {
           array(direct[occasion, , , ], c(n_profiles, n_items, n_covariates))
         })
  })
  n_moves <- length(blocks$free_moves)
  initial <- matrix(unname(theta[blocks$initial]), blocks$n_initial_terms,
                    n_classes * (n_profiles - 1L), byrow = TRUE)
  transition <- matrix(unname(theta[blocks$transition]), blocks$n_transition_terms,
                       n_classes * n_moves, byrow = TRUE)
  classes <- lapply(seq_len(n_classes), function(class) {
    list(intercepts = occasions[[1L]]$intercepts,
         initial_coefficients =
           initial[, (class - 1L) * (n_profiles - 1L) + seq_len(n_profiles - 1L), drop = FALSE],
         transition_coefficients =
           transition[, (class - 1L) * n_moves + seq_len(n_moves), drop = FALSE])
  })
  log_softmax <- function(logits) logits - max(logits) - log(sum(exp(logits - max(logits))))
  transition_logits <- matrix(0, n_profiles, n_profiles)
  transition_logits[blocks$free_moves] <- classes[[1L]]$transition_coefficients[1L, ]
  c(classes[[1L]],
    list(loadings = unname(theta[blocks$loadings]),
         log_initial = log_softmax(c(classes[[1L]]$initial_coefficients[1L, ], 0)),
         log_transition = t(apply(transition_logits, 1L, log_softmax)),
         category = occasions[[1L]]$category, variance = occasions[[1L]]$variance,
         occasions = occasions, classes = classes,
         group_coefficients = matrix(unname(theta[blocks$group]),
                                     length(extension$group_terms), n_classes - 1L,
                                     byrow = TRUE)))
}

#' Pack the parameters of a model with options
#'
#' @inheritParams .lta_rix_blocks
#' @param occasions Per occasion, a list with `intercepts` (profiles by
#'   items), `category` (per indicator, the category intercepts with the
#'   first at zero) and `variance` (profiles by items, above the bound).
#' @param loadings One loading per indicator.
#' @param initial_logits,move_logits The chain's logits: a row per design
#'   column, the columns by group class and then profile or move.
#' @param direct `NULL` (every effect zero), or the effects, occasions by
#'   profiles by items by covariates.
#' @param group_logits `NULL` (zero), or the group-class logits, group design
#'   columns by classes but the first.
#' @return The named packed vector.
#' @noRd
.lta_rix_pack <- function(n_profiles, spec, occasions, loadings, initial_logits,
                          move_logits, direct = NULL, group_logits = NULL) {
  blocks <- .lta_rix_blocks(n_profiles, spec)
  cells <- blocks$cells
  theta <- numeric(blocks$n)
  of_cells <- function(table, name) {
    vapply(seq_len(nrow(table)), function(row) {
      profile <- if (is.na(table$profile[row])) 1L else table$profile[row]
      occasions[[table$occasion[row]]][[name]][profile, table$item[row]]
    }, numeric(1))
  }
  theta[blocks$intercepts] <- of_cells(cells$intercept, "intercepts")
  theta[blocks$loadings] <- loadings
  theta[blocks$initial] <- as.vector(t(initial_logits))
  theta[blocks$transition] <- as.vector(t(move_logits))
  theta[blocks$category] <- vapply(seq_len(nrow(cells$category)), function(row) {
    cell <- cells$category[row, ]
    occasions[[cell$occasion]]$category[[cell$item]][cell$category]
  }, numeric(1))
  theta[blocks$variance] <- log(of_cells(cells$variance, "variance") - spec$min_variance)
  if (!is.null(direct)) {
    theta[blocks$direct] <- direct[cbind(
      cells$direct$occasion, ifelse(is.na(cells$direct$profile), 1L, cells$direct$profile),
      cells$direct$item, cells$direct$column)]
  }
  if (!is.null(group_logits)) theta[blocks$group] <- as.vector(t(group_logits))
  stats::setNames(theta, .lta_rix_names(n_profiles, spec))
}

#' The log probabilities of the group classes of every pattern
#' @param parameters Unpacked parameters.
#' @param design Result of `.lta_ri_design()`.
#' @return Patterns by group classes; one column of zeros with one class.
#' @noRd
.lta_rix_log_group <- function(parameters, design) {
  n_classes <- design$spec$extension$n_group_classes
  if (n_classes == 1L) return(matrix(0, design$n_units, 1L))
  logits <- cbind(0, design$extension$group %*% parameters$group_coefficients)
  logits - .latents_log_sum_exp(logits)
}

#' The shift of every indicator's linear predictor by the direct effects
#' @param parameters Unpacked parameters.
#' @param design Result of `.lta_ri_design()`.
#' @param occasion,profile The occasion and the profile.
#' @return Patterns by items, or `NULL` without direct effects.
#' @noRd
.lta_rix_offset <- function(parameters, design, occasion, profile) {
  effects <- parameters$occasions[[occasion]]$direct
  if (is.null(effects)) return(NULL)
  design$extension$direct[[occasion]] %*%
    t(matrix(effects[profile, , ], dim(effects)[2L], dim(effects)[3L]))
}

#' Likelihood of every pattern of a model with options, the intercept held
#'
#' As `.lta_ri_forward()`: each pattern is paired with each column of `eta`.
#' The log densities are built an occasion at a time from the parameters of
#' that occasion and the pattern's covariates there; the cost of the binary,
#' ordinal and count indicators is computed once for occasions that share
#' their parameters and have no direct effect. The recursion is run once per
#' group class, and the classes are mixed with their probabilities.
#'
#' @param parameters Unpacked parameters.
#' @param design Result of `.lta_ri_design()`.
#' @param eta Patterns-by-columns matrix of values of the intercept.
#' @return A list with `log_likelihood` (patterns by columns) and what
#'   `.lta_rix_moments()` needs: `linear` (per occasion slot and profile,
#'   pairs by tabled items), `emission`, `within`, `unit`, `effect`,
#'   `classes` (per group class, its `chain` and `pass`), `log_scaled` (per
#'   pair) and `class_posterior` (pairs by group classes).
#' @noRd
.lta_rix_forward <- function(parameters, design, eta) {
  spec <- design$spec
  blocks <- .lta_rix_blocks(nrow(parameters$intercepts), spec)
  n_profiles <- blocks$n_profiles
  profiles <- seq_len(n_profiles)
  occasions <- seq_len(design$n_occasions)
  unit <- rep(seq_len(design$n_units), ncol(eta))
  effect <- as.vector(eta)
  n_rows <- length(effect)
  tabled <- spec$tabled
  gaussian <- spec$gaussian
  has_tabled <- length(tabled) > 0L
  shifted <- if (has_tabled) outer(effect, parameters$loadings[tabled])
  offsets <- lapply(occasions, function(occasion) {
    lapply(profiles, function(profile) {
      .lta_rix_offset(parameters, design, occasion, profile)
    })
  })
  # The linear predictors and costs of the tabled indicators, per distinct
  # slot: an occasion with the parameters of an earlier one, and no direct
  # effect, reads that occasion's.
  slots <- unique(blocks$tabled_slot)
  linear <- if (has_tabled) lapply(slots, function(occasion) {
    current <- parameters$occasions[[occasion]]
    lapply(profiles, function(profile) {
      out <- sweep(shifted, 2L, current$intercepts[profile, tabled], "+")
      shift <- offsets[[occasion]][[profile]]
      if (blocks$tabled_effects) out + shift[unit, tabled, drop = FALSE] else out
    })
  })
  cost <- lapply(seq_along(linear), function(slot) {
    lapply(linear[[slot]], .lta_ri_cost, spec = spec,
           parameters = parameters$occasions[[slots[slot]]])
  })
  cost_of <- function(slot, observed = NULL) {
    matrix(vapply(cost[[slot]], function(block) {
      if (is.null(observed)) rowSums(block) else rowSums(observed * block)
    }, numeric(n_rows)), n_rows, n_profiles)
  }
  complete_cost <- lapply(seq_along(slots), function(slot) {
    if (has_tabled && any(design$complete[blocks$tabled_slot == slots[slot]])) cost_of(slot)
  })
  slope <- parameters$loadings[gaussian]
  log_density <- lapply(occasions, function(occasion) {
    current <- parameters$occasions[[occasion]]
    scored <- design$scored[[occasion]]
    responses <- scored[, tabled, drop = FALSE]
    level <- responses %*% t(current$intercepts[, tabled, drop = FALSE])
    if (blocks$tabled_effects) {
      level <- level + vapply(profiles, function(profile) {
        rowSums(responses * offsets[[occasion]][[profile]][, tabled, drop = FALSE])
      }, numeric(design$n_units))
    }
    codes <- design$codes[[occasion]]
    level <- level + Reduce(`+`, lapply(seq_along(spec$ordinal), function(index) {
      # Position 1 is a missing response, which contributes nothing.
      c(0, current$category[[spec$ordinal[index]]])[codes[, index] + 1L]
    }), numeric(design$n_units))
    first <- matrix(drop(responses %*% parameters$loadings[tabled]), design$n_units,
                    n_profiles)
    second <- matrix(0, design$n_units, n_profiles)
    if (length(gaussian) > 0L) {
      seen <- design$observed[[occasion]][, gaussian, drop = FALSE]
      response <- scored[, gaussian, drop = FALSE]
      # Per profile: the constant, linear and quadratic coefficients of the
      # log density in the intercept.
      parts <- lapply(profiles, function(profile) {
        precision <- 1 / current$variance[profile, gaussian]
        centre <- matrix(current$intercepts[profile, gaussian], design$n_units,
                         length(gaussian), byrow = TRUE)
        shift <- offsets[[occasion]][[profile]]
        if (!is.null(shift)) centre <- centre + shift[, gaussian, drop = FALSE]
        residual <- seen * (response - centre)
        list(constant = drop(-0.5 * (residual^2 %*% precision +
                                       seen %*% (log(2 * pi) - log(precision)))),
             first = drop(residual %*% (precision * slope)),
             second = drop(-0.5 * seen %*% (precision * slope^2)))
      })
      gather <- function(name) {
        matrix(vapply(parts, `[[`, numeric(design$n_units), name), design$n_units,
               n_profiles)
      }
      level <- level + gather("constant")
      first <- first + gather("first")
      second <- gather("second")
    }
    value <- level[unit, , drop = FALSE] + effect * first[unit, , drop = FALSE] +
      effect^2 * second[unit, , drop = FALSE]
    if (!has_tabled) return(value)
    slot <- match(blocks$tabled_slot[occasion], slots)
    value - if (design$complete[occasion]) complete_cost[[slot]] else {
      cost_of(slot, design$observed[[occasion]][unit, tabled, drop = FALSE])
    }
  })
  maxima <- lapply(log_density, .multilpa_row_max)
  emission <- Map(function(block, top) block - top, log_density, maxima)
  within <- design$within[unit, , drop = FALSE]
  classes <- lapply(parameters$classes, function(class) {
    chain <- .lta_ri_chain(class, design$chain)
    list(chain = chain, pass = .lta_ri_recursion(
      emission, within,
      if (nrow(chain$initial) == 1L) {
        matrix(chain$initial, n_rows, n_profiles, byrow = TRUE)
      } else chain$initial[unit, , drop = FALSE],
      lapply(chain$transition, function(move) {
        if (ncol(move) == n_profiles) move else move[unit, , drop = FALSE]
      })))
  })
  log_group <- .lta_rix_log_group(parameters, design)
  joint <- matrix(vapply(seq_along(classes), function(class) {
    classes[[class]]$pass$log_scaled + log_group[unit, class]
  }, numeric(n_rows)), n_rows, length(classes))
  log_scaled <- .latents_log_sum_exp(joint)
  list(log_likelihood = matrix(log_scaled + Reduce(`+`, maxima), design$n_units,
                               ncol(eta)) + design$constant,
       linear = linear, emission = emission, within = within, unit = unit,
       effect = effect, classes = classes, log_scaled = log_scaled,
       class_posterior = exp(joint - log_scaled))
}

#' Sum the columns of scores that belong to one parameter
#' @param n_units Number of patterns.
#' @param n_parameters Number of parameters.
#' @param parts A list of lists with `values` (patterns by columns) and
#'   `positions` (the parameter of each column, 0 for none).
#' @return Patterns by parameters.
#' @noRd
.lta_rix_collect <- function(n_units, n_parameters, parts) {
  values <- do.call(cbind, lapply(parts, `[[`, "values"))
  positions <- unlist(lapply(parts, `[[`, "positions"))
  stopifnot("every column of scores needs the position of its parameter" =
              length(positions) == ncol(values))
  out <- matrix(0, n_units, n_parameters)
  kept <- positions > 0L
  if (!any(kept)) return(out)
  summed <- rowsum(t(values[, kept, drop = FALSE]), positions[kept], reorder = TRUE)
  out[, as.integer(rownames(summed))] <- t(summed)
  out
}

#' Scores of one group class's chain and its expected moves
#'
#' The chain part of `.lta_ri_moments()`, with each pair weighted by the
#' posterior of its node and of the group class.
#'
#' @param forward Result of `.lta_rix_forward()`.
#' @param class The group class.
#' @param weight Per pair, the posterior weight of the node and the class.
#' @param design Result of `.lta_ri_design()`.
#' @param blocks Result of `.lta_rix_blocks()`.
#' @return A list with `parts` (for `.lta_rix_collect()`), `occupancy` (per
#'   occasion, pairs by profiles), `moves` (per move, patterns by cells,
#'   column-major) and `share` (per pattern, the posterior of the class).
#' @noRd
.lta_rix_chain_moments <- function(forward, class, weight, design, blocks) {
  n_profiles <- blocks$n_profiles
  n_units <- design$n_units
  n_classes <- design$spec$extension$n_group_classes
  profiles <- seq_len(n_profiles)
  unit <- forward$unit
  pass <- forward$classes[[class]]$pass
  chain <- forward$classes[[class]]$chain
  per_unit <- function(values) unname(rowsum(values, unit, reorder = TRUE))
  occupancy <- Map(function(alpha, beta) weight * exp(alpha + beta - pass$log_scaled),
                   pass$alpha, pass$beta)
  origin <- rep(profiles, times = n_profiles)
  destination <- rep(profiles, each = n_profiles)
  by_pattern <- lapply(chain$transition, function(move) {
    if (ncol(move) == n_profiles) {
      matrix(as.vector(move), n_units, n_profiles * n_profiles, byrow = TRUE)
    } else move
  })
  moves <- Map(function(occasion, probability) {
    arriving <- forward$emission[[occasion]] + pass$beta[[occasion]]
    joint <- pass$alpha[[occasion - 1L]][, origin, drop = FALSE] +
      arriving[, destination, drop = FALSE] - pass$log_scaled
    per_unit(weight * forward$within[, occasion] *
               exp(joint + log(probability)[unit, , drop = FALSE]))
  }, seq_len(design$n_occasions)[-1L], by_pattern)
  # A pattern's expected moves less those its origins' probabilities give.
  residual <- Map(function(counted, probability) {
    origin_total <- matrix(vapply(profiles, function(profile) {
      rowSums(counted[, origin == profile, drop = FALSE])
    }, numeric(n_units)), n_units, n_profiles)
    (counted - origin_total[, origin, drop = FALSE] * probability)[
      , blocks$free_moves, drop = FALSE]
  }, moves, by_pattern)
  share <- drop(per_unit(weight))
  first <- per_unit(occupancy[[1L]])
  initial_excess <- first[, -n_profiles, drop = FALSE] - share *
    matrix(chain$initial, n_units, n_profiles,
           byrow = nrow(chain$initial) == 1L)[, -n_profiles, drop = FALSE]
  n_moves <- length(blocks$free_moves)
  # A logit's score is its design column times the excess; the logits of a
  # design column are stored together, by group class.
  list(parts = c(
         lapply(seq_len(blocks$n_initial_terms), function(term) {
           list(values = design$chain$initial[, term] * initial_excess,
                positions = blocks$initial[
                  (term - 1L) * n_classes * (n_profiles - 1L) +
                    (class - 1L) * (n_profiles - 1L) + seq_len(n_profiles - 1L)])
         }),
         lapply(seq_len(blocks$n_transition_terms), function(term) {
           list(values = Reduce(`+`, Map(function(block, part) block[, term] * part,
                                         design$chain$transition, residual)),
                positions = blocks$transition[
                  (term - 1L) * n_classes * n_moves + (class - 1L) * n_moves +
                    seq_len(n_moves)])
         })),
       occupancy = occupancy, moves = moves, share = share)
}

#' Scores and posterior moments of every pattern of a model with options
#'
#' As `.lta_ri_moments()`. The scores of the measurement are computed per
#' occasion and profile, as the score of the cell's linear predictor, and
#' summed over the cells a parameter serves: an invariant intercept over the
#' occasions, a direct effect over the cells it shifts, each times the
#' covariate.
#'
#' @param forward Result of `.lta_rix_forward()`.
#' @param node_posterior Patterns-by-nodes posterior weights of the nodes.
#' @param parameters Unpacked parameters.
#' @param design Result of `.lta_ri_design()`.
#' @return A list with `unit_scores`, `states`, `moves` and
#'   `moves_by_occasion` as `.lta_ri_moments()` returns them (the moves summed
#'   over the group classes), and `extra`, matrices with a row per pattern:
#'   `class_posterior`, and per group class and move the expected moves
#'   (`moves.<class>.<move>`) and per group class the posterior of the first
#'   state (`first.<class>`).
#' @noRd
.lta_rix_moments <- function(forward, node_posterior, parameters, design) {
  spec <- design$spec
  blocks <- .lta_rix_blocks(nrow(parameters$intercepts), spec)
  n_profiles <- blocks$n_profiles
  n_items <- spec$n_items
  n_units <- design$n_units
  n_classes <- spec$extension$n_group_classes
  n_covariates <- length(spec$extension$covariates)
  profiles <- seq_len(n_profiles)
  occasions <- seq_len(design$n_occasions)
  tabled <- spec$tabled
  gaussian <- spec$gaussian
  unit <- forward$unit
  effect <- forward$effect
  node_weight <- as.vector(node_posterior)
  per_unit <- function(values) unname(rowsum(values, unit, reorder = TRUE))
  chains <- lapply(seq_len(n_classes), function(class) {
    .lta_rix_chain_moments(forward, class, node_weight * forward$class_posterior[, class],
                           design, blocks)
  })
  occupancy <- lapply(occasions, function(occasion) {
    Reduce(`+`, lapply(chains, function(chain) chain$occupancy[[occasion]]))
  })
  states <- lapply(occupancy, per_unit)
  shifted_states <- lapply(occupancy, function(occupied) per_unit(effect * occupied))
  second_states <- if (length(gaussian) > 0L) {
    lapply(occupancy, function(occupied) per_unit(effect^2 * occupied))
  }
  slots <- unique(blocks$tabled_slot)
  ordinal_columns <- which(spec$family[tabled] == "ordinal")
  slope <- matrix(parameters$loadings[gaussian], n_units, length(gaussian), byrow = TRUE)
  # Per occasion: the scores of the cells' linear predictors (per profile,
  # patterns by items), of the loadings (patterns by items), of the category
  # intercepts and of the log variances (per profile).
  measured <- lapply(occasions, function(occasion) {
    current <- parameters$occasions[[occasion]]
    scored <- design$scored[[occasion]]
    seen_all <- design$observed[[occasion]]
    slot <- match(blocks$tabled_slot[occasion], slots)
    observed <- if (length(tabled) > 0L && !design$complete[occasion]) {
      seen_all[unit, tabled, drop = FALSE]
    }
    by_profile <- lapply(profiles, function(profile) {
      predictor <- matrix(0, n_units, n_items)
      loading <- matrix(0, n_units, n_items)
      variance <- matrix(0, n_units, n_items)
      category <- NULL
      state <- states[[occasion]][, profile]
      state_shifted <- shifted_states[[occasion]][, profile]
      if (length(tabled) > 0L) {
        exposure <- occupancy[[occasion]][, profile]
        if (!is.null(observed)) exposure <- exposure * observed
        linear <- forward$linear[[slot]][[profile]]
        expected <- exposure * .lta_ri_expected(linear, spec, current)
        predictor[, tabled] <- state * scored[, tabled, drop = FALSE] - per_unit(expected)
        loading[, tabled] <- state_shifted * scored[, tabled, drop = FALSE] -
          per_unit(effect * expected)
        # The expected number of responses in each category but the first.
        category <- lapply(ordinal_columns, function(column) {
          fitted <- .lta_ri_ordinal(linear[, column], current$category[[tabled[column]]])
          per_unit((if (is.null(observed)) exposure else exposure[, column]) *
                     fitted$probabilities[, -1L, drop = FALSE])
        })
      }
      if (length(gaussian) > 0L) {
        precision <- matrix(1 / current$variance[profile, gaussian], n_units,
                            length(gaussian), byrow = TRUE)
        centre <- matrix(current$intercepts[profile, gaussian], n_units,
                         length(gaussian), byrow = TRUE)
        shift <- .lta_rix_offset(parameters, design, occasion, profile)
        if (!is.null(shift)) centre <- centre + shift[, gaussian, drop = FALSE]
        seen <- seen_all[, gaussian, drop = FALSE]
        residual <- seen * (scored[, gaussian, drop = FALSE] - centre)
        state_second <- second_states[[occasion]][, profile]
        predictor[, gaussian] <- precision *
          (state * residual - slope * seen * state_shifted)
        loading[, gaussian] <- precision *
          (state_shifted * residual - slope * seen * state_second)
        # The posterior sum of the squared residuals.
        spread <- state * residual^2 - 2 * slope * residual * state_shifted +
          slope^2 * seen * state_second
        # The variance is the bound plus exp(parameter).
        variance[, gaussian] <- 0.5 * (precision * spread - state * seen) *
          (1 - spec$min_variance * precision)
      }
      list(predictor = predictor, loading = loading, variance = variance,
           category = category)
    })
    chosen <- lapply(seq_along(ordinal_columns), function(index) {
      item <- tabled[ordinal_columns[index]]
      1 * outer(design$codes[[occasion]][, index], seq_len(spec$n_categories[item])[-1L],
                `==`) -
        Reduce(`+`, lapply(by_profile, function(part) part$category[[index]]))
    })
    list(by_profile = by_profile, category = chosen)
  })
  cells <- as.matrix(expand.grid(occasion = occasions, profile = profiles))
  each_cell <- function(make) {
    lapply(seq_len(nrow(cells)), function(row) {
      make(cells[row, "occasion"], cells[row, "profile"],
           measured[[cells[row, "occasion"]]]$by_profile[[cells[row, "profile"]]])
    })
  }
  parts <- c(
    each_cell(function(occasion, profile, part) {
      list(values = part$predictor, positions = blocks$intercept_index[occasion, profile, ])
    }),
    each_cell(function(occasion, profile, part) {
      list(values = part$loading, positions = blocks$loadings)
    }),
    each_cell(function(occasion, profile, part) {
      list(values = part$variance, positions = blocks$variance_index[occasion, profile, ])
    }),
    unlist(lapply(occasions, function(occasion) {
      lapply(seq_along(ordinal_columns), function(index) {
        list(values = measured[[occasion]]$category[[index]],
             positions = blocks$category_index[[tabled[ordinal_columns[index]]]][occasion, ])
      })
    }), recursive = FALSE),
    # A direct effect: the score of the linear predictor times the covariate.
    if (n_covariates > 0L) unlist(lapply(seq_len(n_covariates), function(column) {
      each_cell(function(occasion, profile, part) {
        list(values = design$extension$direct[[occasion]][, column] * part$predictor,
             positions = blocks$direct_index[occasion, profile, , column])
      })
    }), recursive = FALSE),
    unlist(lapply(chains, `[[`, "parts"), recursive = FALSE))
  class_posterior <- matrix(vapply(chains, `[[`, numeric(n_units), "share"), n_units,
                            n_classes)
  if (n_classes > 1L) {
    excess <- class_posterior - exp(.lta_rix_log_group(parameters, design))
    n_terms <- length(spec$extension$group_terms)
    parts <- c(parts, lapply(seq_len(n_terms), function(term) {
      list(values = design$extension$group[, term] * excess[, -1L, drop = FALSE],
           positions = blocks$group[(term - 1L) * (n_classes - 1L) +
                                      seq_len(n_classes - 1L)])
    }))
  }
  moves_by_occasion <- lapply(seq_along(occasions[-1L]), function(move) {
    Reduce(`+`, lapply(chains, function(chain) chain$moves[[move]]))
  })
  by_class <- unlist(lapply(seq_len(n_classes), function(class) {
    stats::setNames(chains[[class]]$moves,
                    sprintf("moves.%d.%d", class, seq_along(chains[[class]]$moves)))
  }), recursive = FALSE)
  list(unit_scores = .lta_rix_collect(n_units, blocks$n, parts), states = states,
       moves = Reduce(`+`, moves_by_occasion), moves_by_occasion = moves_by_occasion,
       extra = c(list(class_posterior = class_posterior), by_class))
}

#' Some patterns of the designs of a model with options
#' @param extension The `extension` of a design: `direct` (per occasion,
#'   patterns by covariates; `NULL` without effects) and `group` (patterns by
#'   group design columns; `NULL` with one group class).
#' @param units Positions of the patterns to keep.
#' @return The designs of those patterns.
#' @noRd
.lta_rix_take <- function(extension, units) {
  if (is.null(extension)) return(NULL)
  list(direct = if (!is.null(extension$direct)) {
         lapply(extension$direct, function(block) block[units, , drop = FALSE])
       },
       group = if (!is.null(extension$group)) extension$group[units, , drop = FALSE])
}

#' Move the direct effects and group logits between the fitted and supplied designs
#'
#' The search runs on covariates that are centred and scaled. For a direct
#' effect the centring moves into the intercepts of the cells it shifts; an
#' ordinal indicator's last profile is the reference of its locations, so
#' its share moves into the category intercepts, by the category's score.
#' The map is linear and the two models are the same.
#'
#' @param theta Packed parameters.
#' @param n_profiles Number of profiles.
#' @param spec Result of `.lta_ri_spec()` with an `extension`.
#' @param chart The charts: `direct` (`centre` and `scale` per covariate, or
#'   `NULL`) and `group` (from `.lta_design_chart()`, or `NULL`).
#' @param direction `"to_raw"` or `"to_chart"`.
#' @return The packed parameters in the other chart.
#' @noRd
.lta_rix_chart_theta <- function(theta, n_profiles, spec, chart,
                                 direction = c("to_raw", "to_chart")) {
  direction <- match.arg(direction)
  blocks <- .lta_rix_blocks(n_profiles, spec)
  to_raw <- identical(direction, "to_raw")
  if (!is.null(chart$group) && length(blocks$group) > 0L) {
    n_terms <- length(spec$extension$group_terms)
    logits <- matrix(theta[blocks$group], n_terms, length(blocks$group) / n_terms,
                     byrow = TRUE)
    theta[blocks$group] <- as.vector(t(.lta_chart_matrix(chart$group, direction) %*% logits))
  }
  if (is.null(chart$direct) || length(blocks$direct) == 0L) return(theta)
  columns <- blocks$cells$direct$column
  if (to_raw) theta[blocks$direct] <- theta[blocks$direct] / chart$direct$scale[columns]
  # What the centres add to the linear predictor of a cell, with the effects
  # in the supplied units.
  values <- c(0, unname(theta))
  shift <- function(occasion, profile, item) {
    Reduce(`+`, lapply(seq_along(chart$direct$centre), function(column) {
      values[blocks$direct_index[cbind(occasion, profile, item, column)] + 1L] *
        chart$direct$centre[column]
    }), numeric(length(occasion)))
  }
  sign <- if (to_raw) -1 else 1
  intercept <- blocks$cells$intercept
  ordinal <- spec$family[intercept$item] == "ordinal"
  reference <- shift(intercept$occasion, rep(n_profiles, nrow(intercept)), intercept$item)
  theta[blocks$intercepts] <- theta[blocks$intercepts] + sign *
    (shift(intercept$occasion, intercept$profile, intercept$item) -
       ifelse(ordinal, reference, 0))
  category <- blocks$cells$category
  theta[blocks$category] <- theta[blocks$category] + sign * (category$category - 1L) *
    shift(category$occasion, rep(n_profiles, nrow(category)), category$item)
  if (!to_raw) theta[blocks$direct] <- theta[blocks$direct] * chart$direct$scale[columns]
  theta
}

#' Read the options of a random-intercept transition model from the data
#'
#' @param data The data.
#' @param vars The indicators.
#' @param layout Sequence layout.
#' @param groups Prepared groups (`index`, `n`, `ids`).
#' @param measurement_model `"invariant"`, `"occasion"` or `"partial"`.
#' @param occasion_items With `"partial"`, the indicators measured per occasion.
#' @param direct_effects,group_covariates,n_group_classes As for [lta()].
#' @param values Rows-by-items matrix of the indicators, `NA` when missing.
#' @param contributing One logical per row, `FALSE` for a row of weight zero.
#' @return `NULL` when no option is asked for; otherwise a list with
#'   `extension` (from `.lta_rix_extension()`), `designs` by person (`direct`:
#'   per occasion, persons by covariates, zero where the person has no row;
#'   `group`: persons by group design columns) and `direct_chart` (`centre`
#'   and `scale` of each covariate over the rows that observe an indicator it
#'   has an effect on). Raises `latents_bad_argument` for group covariates
#'   with one group class and for an effect on a column that is not an
#'   indicator, `latents_bad_data` for a covariate that is absent, not
#'   numeric or not complete, and `latents_bad_covariate` for one that takes
#'   one value.
#' @noRd
.lta_rix_prepare <- function(data, vars, layout, groups, measurement_model,
                             occasion_items, direct_effects, group_covariates,
                             n_group_classes, values, contributing) {
  asked <- !identical(measurement_model, "invariant") || length(direct_effects) > 0L ||
    length(group_covariates) > 0L || n_group_classes > 1L
  if (!asked) return(NULL)
  if (length(group_covariates) > 0L && n_group_classes < 2L) {
    stop(errorCondition(paste(
      "`group_covariates` predict a unit's group class, so they need at least",
      "two group classes (`n_group_classes`)."),
      class = "latents_bad_argument", call = NULL))
  }
  effects <- NULL
  covariates <- character()
  direct <- NULL
  direct_chart <- NULL
  if (length(direct_effects) > 0L) {
    parsed <- .latents_parse_direct_effects(direct_effects)
    unknown <- setdiff(parsed$indicator, vars)
    if (length(unknown) > 0L) {
      stop(errorCondition(sprintf(
        "`direct_effects` names %s, which %s not in `vars`.",
        paste(sprintf("`%s`", unknown), collapse = ", "),
        if (length(unknown) > 1L) "are" else "is"),
        class = "latents_bad_argument", call = NULL))
    }
    covariates <- unique(parsed$covariate)
    usable <- vapply(covariates, function(name) {
      name %in% names(data) && is.numeric(data[[name]]) &&
        all(is.finite(data[[name]][contributing]))
    }, logical(1))
    if (!all(usable)) {
      stop(errorCondition(sprintf(paste(
        "The covariates of `direct_effects` must be numeric columns of `data`",
        "without missing values; %s %s not."),
        paste(sprintf("`%s`", covariates[!usable]), collapse = ", "),
        if (sum(!usable) > 1L) "are" else "is"),
        class = "latents_bad_data", call = NULL))
    }
    effects <- data.frame(item = match(parsed$indicator, vars),
                          column = match(parsed$covariate, covariates),
                          varying = parsed$varying)
    rows <- vapply(covariates, function(name) {
      column <- as.numeric(data[[name]])
      ifelse(contributing, column, 0)
    }, numeric(nrow(data)))
    rows <- matrix(rows, nrow(data), length(covariates), dimnames = list(NULL, covariates))
    # Centre and spread of a covariate over the rows that observe an
    # indicator it shifts.
    read <- vapply(seq_along(covariates), function(column) {
      contributing & rowSums(!is.na(values[, effects$item[effects$column == column],
                                           drop = FALSE])) > 0L
    }, logical(nrow(data)))
    centre <- vapply(seq_along(covariates), function(column) {
      mean(rows[read[, column], column])
    }, numeric(1))
    spread <- vapply(seq_along(covariates), function(column) {
      sqrt(mean((rows[read[, column], column] - centre[column])^2))
    }, numeric(1))
    flat <- !is.finite(spread) | spread <= 0
    if (any(flat)) {
      stop(errorCondition(sprintf(paste(
        "%s %s one value in the rows that observe the indicators of its direct",
        "effects, so the effects cannot be told apart from the profiles'",
        "intercepts."),
        paste(sprintf("`%s`", covariates[flat]), collapse = ", "),
        if (sum(flat) > 1L) "take" else "takes"),
        class = "latents_bad_covariate", call = NULL))
    }
    direct_chart <- list(centre = centre, scale = spread)
    direct <- lapply(seq_len(layout$n_occasions), function(occasion) {
      slot <- layout$slot[, occasion]
      block <- matrix(0, length(slot), length(covariates),
                      dimnames = list(NULL, covariates))
      block[!is.na(slot), ] <- rows[slot[!is.na(slot)], , drop = FALSE]
      block
    })
  }
  group <- if (n_group_classes > 1L) {
    .lta_group_design(data, group_covariates, groups) %||%
      matrix(1, groups$n, 1L, dimnames = list(NULL, "(Intercept)"))
  }
  list(extension = .lta_rix_extension(
         layout$n_occasions, vars,
         switch(measurement_model, occasion = vars, partial = occasion_items, character()),
         effects, covariates, n_group_classes, colnames(group) %||% "(Intercept)"),
       designs = list(direct = direct, group = group), direct_chart = direct_chart)
}

#' The designs of a model with options in the fitting chart
#' @param extension The `extension` of a design (by pattern).
#' @param chart The charts, with `direct` and `group`.
#' @return The designs with the covariates centred and scaled.
#' @noRd
.lta_rix_chart_design <- function(extension, chart) {
  if (!is.null(extension$direct)) {
    extension$direct <- lapply(extension$direct, function(block) {
      sweep(sweep(block, 2L, chart$direct$centre, "-"), 2L, chart$direct$scale, "/")
    })
  }
  if (!is.null(extension$group) && !is.null(chart$group)) {
    covariates <- seq_len(ncol(extension$group)) > chart$group$n_intercepts
    extension$group[, covariates] <- sweep(sweep(
      extension$group[, covariates, drop = FALSE], 2L, chart$group$centre, "-"), 2L,
      chart$group$scale, "/")
  }
  extension
}

#' The model without the intercept, for the starts of a model with options
#'
#' @param baseline The fit of `lta()` with the same options and no random
#'   intercept.
#' @param spec Result of `.lta_ri_spec()` with an `extension`.
#' @param n_profiles Number of profiles.
#' @param chart The charts of the designs.
#' @param levels The categories of the binary and ordinal indicators.
#' @return A list with `occasions` (per occasion: `intercepts`, `category`,
#'   `variance`, in the supplied units), `direct` (occasions by profiles by
#'   items by covariates, supplied units) and the logits in the fitting
#'   chart: `initial_logits`, `move_logits` (a row per design column, columns
#'   by group class and then profile or move) and `group_logits`.
#' @noRd
.lta_rix_baseline <- function(baseline, spec, n_profiles, chart) {
  extension <- spec$extension
  items <- spec$items
  n_items <- spec$n_items
  n_occasions <- extension$n_occasions
  n_classes <- extension$n_group_classes
  per_occasion <- extension$per_occasion
  profiles <- seq_len(n_profiles)
  bound <- function(probability) pmin(pmax(probability, 0.02), 0.98)
  limit <- stats::qlogis(bound(1))
  clip <- function(values) {
    values[!is.finite(values)] <- 0
    pmin(pmax(values, -limit), limit)
  }
  blocks <- baseline[["measurement"]]
  # Partial invariance is fitted on one column per occasion of an indicator
  # measured afresh, named `<indicator>.occasion_<t>`.
  partial <- !is.null(blocks) && length(blocks) == 1L && any(per_occasion)
  column <- function(item, occasion) {
    if (partial && per_occasion[item]) {
      sprintf("%s.occasion_%d", items[item], occasion)
    } else items[item]
  }
  binary <- which(spec$family == "binary")
  binary_columns <- unlist(lapply(binary, function(item) {
    if (partial && per_occasion[item]) {
      sprintf("%s.occasion_%d", items[item], seq_len(n_occasions))
    } else items[item]
  }))
  measurement_at <- function(occasion) {
    if (is.null(blocks)) baseline else blocks[[min(occasion, length(blocks))]]
  }
  occasions <- lapply(seq_len(n_occasions), function(occasion) {
    measurement <- measurement_at(occasion)
    stopifnot("the model without the intercept must hold every binary indicator" =
                length(measurement$response_probabilities) == length(binary_columns))
    responses <- stats::setNames(as.list(measurement$response_probabilities),
                                 binary_columns)
    intercepts <- matrix(vapply(seq_len(n_items), function(item) {
      name <- column(item, occasion)
      switch(spec$family[item],
        binary = stats::qlogis(bound(responses[[name]][, 2L])),
        ordinal = measurement$ordinal_locations[, name],
        count = log(pmax(measurement$count_means[, name], 1e-3)),
        continuous = measurement$means[, name])
    }, numeric(n_profiles)), n_profiles, n_items)
    variance <- matrix(NA_real_, n_profiles, n_items)
    if (length(spec$gaussian) > 0L) {
      variance[, spec$gaussian] <- measurement$variances[
        , vapply(spec$gaussian, column, character(1), occasion = occasion)]
    }
    list(intercepts = intercepts, variance = variance,
         category = lapply(seq_len(n_items), function(item) {
           if (spec$family[item] == "ordinal") {
             c(0, unname(measurement$ordinal_intercepts[[items[item]]]))
           }
         }))
  })
  # The effects that model estimated, by the names it gives them; one it
  # does not hold starts at zero.
  n_covariates <- length(extension$covariates)
  direct <- array(0, c(n_occasions, n_profiles, n_items, max(1L, n_covariates)))
  effects <- extension$effects
  cells <- expand.grid(occasion = seq_len(n_occasions), profile = profiles,
                       effect = seq_len(nrow(effects)))
  found <- vapply(seq_len(nrow(cells)), function(row) {
    effect <- effects[cells$effect[row], ]
    measurement <- measurement_at(cells$occasion[row])
    held <- c(measurement$direct_effects, measurement$location_effects,
              measurement$categorical_effects)
    if (is.null(names(held))) return(0)
    stem <- paste0(items[effect$item], ":")
    covariate <- paste0(":", extension$covariates[effect$column])
    owner <- if (effect$varying) sprintf("profile_%d:", cells$profile[row]) else ""
    matched <- startsWith(names(held), paste0(owner, stem)) & endsWith(names(held), covariate)
    if (sum(matched) == 1L) unname(held[matched]) else 0
  }, numeric(1))
  direct[cbind(cells$occasion, cells$profile, effects$item[cells$effect],
               effects$column[cells$effect])] <- found
  n_moves <- n_profiles * (n_profiles - 1L)
  if (!is.null(baseline$initial_coefficients)) {
    # The logits of the designs as supplied, by design column, then by
    # profile or (destination, origin), then by group class.
    in_chart <- function(coefficients, terms, part) {
      logits <- matrix(as.vector(coefficients), dim(coefficients)[1L])
      logits <- logits[match(terms, dimnames(coefficients)[[1L]]), , drop = FALSE]
      logits[!is.finite(logits)] <- 0
      clip(.lta_chart_matrix(part, "to_chart") %*% logits)
    }
    initial_logits <- in_chart(baseline$initial_coefficients, spec$initial_terms,
                               chart$initial)
    move_logits <- in_chart(baseline$transition_coefficients, spec$transition_terms,
                            chart$transition)
  } else {
    initial <- matrix(bound(.lta_ri_baseline_table(baseline, "initial")$probability),
                      n_profiles, n_classes)
    transition <- array(bound(.lta_ri_baseline_table(baseline, "transitions")$probability),
                        c(n_profiles, n_profiles, n_classes))
    initial_logits <- matrix(as.vector(apply(initial, 2L, function(share) {
      log(share[-n_profiles] / share[n_profiles])
    })), 1L)
    # `transition[to, from, class]`: the table is by class, origin, destination.
    move_logits <- matrix(unlist(lapply(seq_len(n_classes), function(class) {
      lapply(profiles, function(origin) {
        log(transition[-origin, origin, class] / transition[origin, origin, class])
      })
    })), 1L)
  }
  stopifnot("the model without the intercept must hold the chain of every group class" =
              ncol(initial_logits) == n_classes * (n_profiles - 1L) &&
              ncol(move_logits) == n_classes * n_moves)
  group_logits <- if (n_classes > 1L) {
    if (!is.null(baseline$group_coefficients)) {
      clip(.lta_chart_matrix(chart$group, "to_chart") %*% baseline$group_coefficients)
    } else {
      share <- bound(as.numeric(baseline$group_probabilities))
      rbind(log(share[-1L] / share[1L]),
            matrix(0, length(extension$group_terms) - 1L, n_classes - 1L))
    }
  }
  list(occasions = occasions, direct = direct, initial_logits = initial_logits,
       move_logits = move_logits, group_logits = group_logits)
}

#' Starting values for one start of a model with options
#'
#' The starts of `.lta_ri_start()`, from the model without the intercept
#' that has the same options: its measurement at each occasion, its direct
#' effects, and the chain of each group class. What a start changes it
#' changes alike at every occasion.
#'
#' @inheritParams .lta_ri_start
#' @return A named packed parameter vector, for the centred and scaled designs.
#' @noRd
.lta_rix_start <- function(baseline, spec, n_profiles, start_index, chart) {
  n_items <- spec$n_items
  plain <- .lta_rix_baseline(baseline, spec, n_profiles, chart)
  pooled <- Reduce(`+`, lapply(plain$occasions, `[[`, "variance")) / length(plain$occasions)
  spread <- rep(1, n_items)
  spread[spec$gaussian] <- sqrt(colMeans(pooled[, spec$gaussian, drop = FALSE]))
  noise <- function(sd = 1) {
    sweep(matrix(stats::rnorm(n_profiles * n_items, sd = sd), n_profiles, n_items), 2L,
          spread, "*")
  }
  initial_logits <- plain$initial_logits
  move_logits <- plain$move_logits
  group_logits <- plain$group_logits
  slopes <- function(logits, terms, centre) {
    covariate <- !(terms == "(Intercept)" | grepl("^occasion_[0-9]+$", terms))
    logits[covariate, ] <- 0.3 * (logits[covariate, ] - centre)
    logits
  }
  loadings <- rep(1, n_items)
  moved <- function(intercepts) intercepts
  if (start_index == 2L) {
    moved <- function(intercepts) {
      (intercepts + matrix(colMeans(intercepts), n_profiles, n_items, byrow = TRUE)) / 2
    }
    loadings <- rep(2, n_items)
    move_logits <- 0.5 * move_logits
  } else if (start_index > 2L && start_index %% 2L == 1L) {
    drawn <- noise()
    moved <- function(intercepts) intercepts + drawn
    loadings <- exp(stats::runif(n_items, log(0.3), log(3)))
    initial_logits <- initial_logits + stats::rnorm(length(initial_logits), sd = 0.5)
    move_logits <- 0.6 * move_logits + stats::rnorm(length(move_logits), sd = 0.5)
  } else if (start_index > 2L) {
    drawn <- noise(1.5)
    moved <- function(intercepts) {
      matrix(colMeans(intercepts), n_profiles, n_items, byrow = TRUE) + drawn
    }
    loadings <- exp(stats::runif(n_items, log(0.3), log(5)))
    initial_logits <- slopes(
      matrix(stats::rnorm(length(initial_logits)), nrow(initial_logits)),
      spec$initial_terms, 0)
    move_logits <- slopes(
      matrix(stats::rnorm(length(move_logits), mean = -1), nrow(move_logits)),
      spec$transition_terms, -1)
  }
  # A continuous indicator's variance without the intercept is shared out
  # between the intercept and the residual; its loading is in units of its
  # residual standard deviation.
  share <- matrix(1 + loadings^2, n_profiles, n_items, byrow = TRUE)
  residual <- pooled / share
  loadings <- loadings * ifelse(spec$family == "continuous", sqrt(colMeans(residual)), 1)
  occasions <- lapply(plain$occasions, function(occasion) {
    intercepts <- moved(occasion$intercepts)
    variance <- occasion$variance / share
    # A start is strictly above the bound, by at least a hundredth of itself.
    variance <- spec$min_variance + pmax(variance - spec$min_variance, variance / 100)
    # An ordinal indicator's last profile is its reference: a shift of every
    # profile is the same model as a change of the category intercepts.
    category <- lapply(seq_len(n_items), function(item) {
      if (spec$family[item] == "ordinal") {
        occasion$category[[item]] +
          (seq_along(occasion$category[[item]]) - 1) * intercepts[n_profiles, item]
      }
    })
    reference <- ifelse(spec$family == "ordinal", intercepts[n_profiles, ], 0)
    list(intercepts = sweep(intercepts, 2L, reference, "-"), category = category,
         variance = variance)
  })
  theta <- .lta_rix_pack(n_profiles, spec, occasions, loadings, initial_logits,
                         move_logits, plain$direct, group_logits)
  # The measurement and the effects are in the supplied units; the search
  # runs on centred and scaled covariates.
  .lta_rix_chart_theta(theta, n_profiles, spec, list(direct = chart$direct), "to_chart")
}

#' Initial and transition probabilities of a model with options, averaged
#'
#' @param parameters Unpacked parameters.
#' @param design Result of `.lta_ri_design()`, or a list with its `spec`,
#'   `chain`, `extension`, `weights`, `within` and `n_units`.
#' @return What `.lta_ri_chain_average()` returns for the mixture of the
#'   group classes (each class's probabilities averaged over the persons with
#'   their probabilities of the class), and with it `classes` (per group
#'   class, that list) and `group` (the classes' shares of the persons).
#' @noRd
.lta_rix_chain_average <- function(parameters, design) {
  shares <- exp(.lta_rix_log_group(parameters, design))
  classes <- lapply(seq_along(parameters$classes), function(class) {
    .lta_ri_chain_average(parameters$classes[[class]], design$chain,
                          design$weights * shares[, class], design$within)
  })
  group <- colSums(design$weights * shares) / sum(design$weights)
  mixed <- function(parts) Reduce(`+`, Map(`*`, parts, group))
  list(initial = mixed(lapply(classes, `[[`, "initial")),
       transition = lapply(seq_along(classes[[1L]]$transition), function(move) {
         mixed(lapply(classes, function(class) class$transition[[move]]))
       }),
       pooled = mixed(lapply(classes, `[[`, "pooled")), classes = classes, group = group)
}

#' What the fit of a model with options holds beyond the others
#'
#' @param parameters Unpacked parameters, for the designs as supplied.
#' @param design The design as supplied.
#' @param evaluation Result of `.lta_ri_evaluate()` at the estimates.
#' @param context The setup's context.
#' @return A list with `fields` (to add to the fit) and `probabilities` (the
#'   group classes' shares and their initial and transition probabilities,
#'   which a boundary is read from).
#' @noRd
.lta_rix_finish <- function(parameters, design, evaluation, context) {
  spec <- design$spec
  extension <- spec$extension
  n_profiles <- nrow(parameters$intercepts)
  n_classes <- extension$n_group_classes
  profile_names <- paste0("profile_", seq_len(n_profiles))
  class_names <- paste0("group_class_", seq_len(n_classes))
  square <- function(cells) {
    matrix(cells, n_profiles, n_profiles, dimnames = list(profile_names, profile_names))
  }
  fields <- list(
    measurement = context$measurement_model, occasion_items = context$occasion_items,
    direct_effects = context$direct_effects, group_covariates = context$group_covariates,
    n_group_classes = n_classes, extension_design = design$extension,
    measurement_by_occasion = lapply(parameters$occasions, function(occasion) {
      list(intercepts = structure(occasion$intercepts,
                                  dimnames = list(profile_names, spec$items)),
           category_intercepts = stats::setNames(occasion$category, spec$items),
           variances = structure(occasion$variance,
                                 dimnames = list(profile_names, spec$items)))
    }))
  if (n_classes == 1L) return(list(fields = fields, probabilities = NULL))
  averaged <- .lta_rix_chain_average(parameters, design)
  posterior <- evaluation$extra$class_posterior
  n_moves <- design$n_occasions - 1L
  counts <- lapply(seq_len(n_classes), function(class) {
    lapply(seq_len(n_moves), function(move) {
      square(colSums(design$weights *
                       evaluation$extra[[sprintf("moves.%d.%d", class, move)]]))
    })
  })
  group_posteriors <- posterior[design$pattern_of_group, , drop = FALSE]
  dimnames(group_posteriors) <- list(NULL, class_names)
  # The classes pooled by their expected moves, as the other transition
  # fits pool them; a row no one is expected to leave keeps the mixture.
  pooled_counts <- Reduce(`+`, lapply(counts, function(class) Reduce(`+`, class)))
  totals <- rowSums(pooled_counts)
  pooled <- averaged$pooled
  pooled[totals > 0, ] <- (pooled_counts / ifelse(totals > 0, totals, 1))[
    totals > 0, , drop = FALSE]
  fields <- c(fields, list(
    group_probabilities = stats::setNames(averaged$group, class_names),
    group_posteriors = group_posteriors,
    group_classes = max.col(group_posteriors, ties.method = "first"),
    transition_probabilities = square(pooled),
    class_initial_probabilities = stats::setNames(lapply(averaged$classes, function(class) {
      stats::setNames(class$initial, profile_names)
    }), class_names),
    class_transition_probabilities = stats::setNames(lapply(averaged$classes, function(class) {
      square(class$pooled)
    }), class_names),
    class_transition_counts = stats::setNames(lapply(counts, function(class) {
      Reduce(`+`, class)
    }), class_names),
    class_transition_counts_by_occasion = stats::setNames(counts, class_names)))
  list(fields = fields,
       probabilities = c(averaged$group, unlist(lapply(averaged$classes, function(class) {
         c(class$initial, unlist(class$transition))
       }))))
}

#' The reported quantities of a model with options
#'
#' Those of `.lta_ri_derived()`: the measurement at each occasion for an
#' indicator measured per occasion (at covariate values of zero where the
#' indicator has a direct effect), and with several group classes their
#' shares and each class's initial and transition probabilities.
#'
#' @param fit A `multilpa_ri_lta` fit with options.
#' @return As `.lta_ri_derived()`; `layout` has `group_class` too, `NA` with
#'   one group class.
#' @noRd
.lta_rix_derived <- function(fit) {
  n_profiles <- fit$n_profiles
  profiles <- seq_len(n_profiles)
  spec <- fit$spec
  extension <- spec$extension
  n_classes <- extension$n_group_classes
  by_occasion <- isTRUE(fit$by_occasion)
  moves <- if (by_occasion) seq_len(fit$n_occasions - 1L) else 1L
  design <- list(spec = spec, chain = fit$chain, extension = fit$extension_design,
                 weights = fit$pattern_weights, within = fit$pattern_within,
                 n_units = length(fit$pattern_weights))
  rows <- function(kind, profile, item = NA_integer_, category = NA_integer_,
                   scale = "probability", occasion = NA_integer_,
                   group_class = NA_integer_) {
    n_rows <- length(profile)
    data.frame(kind = rep(kind, n_rows), profile = profile,
               item = rep_len(item, n_rows), category = rep_len(category, n_rows),
               scale = rep(scale, n_rows), occasion = rep_len(occasion, n_rows),
               group_class = rep_len(group_class, n_rows))
  }
  points <- seq(-8, 8, length.out = 1601L)
  weight <- stats::dnorm(points) * (points[2L] - points[1L])
  class_label <- function(class) if (n_classes > 1L) class else NA_integer_
  chain_entries <- unlist(lapply(seq_len(n_classes), function(class) {
    list(
      list(rows = rows("transition",
                       rep(rep(profiles, times = n_profiles), times = length(moves)),
                       category = rep(rep(profiles, each = n_profiles), times = length(moves)),
                       occasion = if (by_occasion) rep(moves + 1L, each = n_profiles^2) else
                         NA_integer_, group_class = class_label(class)),
           value = function(parameters, averaged) {
             if (by_occasion) unlist(lapply(averaged$classes[[class]]$transition, as.vector)) else
               as.vector(averaged$classes[[class]]$pooled)
           }),
      list(rows = rows("initial", profiles, group_class = class_label(class)),
           value = function(parameters, averaged) averaged$classes[[class]]$initial))
  }), recursive = FALSE)
  group_entry <- if (n_classes > 1L) list(list(
    rows = rows("group", rep(NA_integer_, n_classes), group_class = seq_len(n_classes)),
    value = function(parameters, averaged) averaged$group))
  # An invariant indicator is reported once, at no occasion.
  measured <- unlist(lapply(seq_len(spec$n_items), function(item) {
    unlist(lapply(if (extension$per_occasion[item]) seq_len(extension$n_occasions) else
      NA_integer_, function(occasion) {
        at <- if (is.na(occasion)) 1L else occasion
        loading <- function(parameters) parameters$loadings[item]
        intercept <- function(parameters) parameters$occasions[[at]]$intercepts[, item]
        switch(spec$family[item],
          binary = list(list(
            rows = rows("response", profiles, item, 2L, occasion = occasion),
            value = function(parameters, averaged) {
              as.vector(.lta_ri_marginal_probability(
                matrix(intercept(parameters), n_profiles, 1L), loading(parameters)))
            })),
          ordinal = list(list(
            rows = rows("ordinal", rep(profiles, each = spec$n_categories[item]), item,
                        rep(seq_len(spec$n_categories[item]), times = n_profiles),
                        occasion = occasion),
            value = function(parameters, averaged) {
              as.vector(vapply(profiles, function(profile) {
                fitted <- .lta_ri_ordinal(
                  intercept(parameters)[profile] + loading(parameters) * points,
                  parameters$occasions[[at]]$category[[item]])
                drop(weight %*% fitted$probabilities)
              }, numeric(spec$n_categories[item])))
            })),
          count = list(list(
            rows = rows("count_mean", profiles, item, scale = "positive",
                        occasion = occasion),
            value = function(parameters, averaged) {
              exp(intercept(parameters) + loading(parameters)^2 / 2)
            })),
          continuous = list(
            list(rows = rows("mean", profiles, item, scale = "real", occasion = occasion),
                 value = function(parameters, averaged) intercept(parameters)),
            list(rows = rows("variance", profiles, item, scale = "positive",
                             occasion = occasion),
                 value = function(parameters, averaged) {
                   parameters$occasions[[at]]$variance[, item]
                 })))
      }), recursive = FALSE)
  }), recursive = FALSE)
  entries <- c(chain_entries, group_entry, measured)
  list(layout = do.call(rbind, lapply(entries, `[[`, "rows")),
       transform = function(theta) {
         parameters <- .lta_ri_unpack(theta, n_profiles, spec)
         averaged <- .lta_rix_chain_average(parameters, design)
         unlist(lapply(entries, function(entry) entry$value(parameters, averaged)),
                use.names = FALSE)
       })
}

#' Names of the tables a model with options adds
#' @param fit A `multilpa_ri_lta` fit.
#' @return `"direct_effects"` with direct effects; `"group_classes"` and
#'   `"group_coefficients"` with several group classes.
#' @noRd
.lta_rix_tables <- function(fit) {
  extension <- fit$spec$extension
  c(if (nrow(extension$effects %||% data.frame()) > 0L) "direct_effects",
    if (isTRUE(extension$n_group_classes > 1L)) c("group_classes", "group_coefficients"))
}

#' Build one table of a fit with options
#'
#' @param fit A `multilpa_ri_lta` fit with options.
#' @param what Table name.
#' @param inference Result of `.lta_ri_inference()`, or `NULL` for a table
#'   without standard errors.
#' @return A data frame, or `NULL` for a table that is built as for a fit
#'   without options. The measurement tables have `occasion` first when an
#'   indicator is measured per occasion (`NA` for an invariant one); the
#'   tables of the chain have `group_class` first with several classes.
#' @noRd
.lta_rix_table <- function(fit, what, inference) {
  spec <- fit$spec
  extension <- spec$extension
  n_profiles <- fit$n_profiles
  n_classes <- extension$n_group_classes
  items <- fit$vars
  blocks <- .lta_ri_blocks(n_profiles, spec)
  measured <- c("standard_error", "conf_low", "conf_high")
  derived <- function(kind, name) {
    cells <- inference$derived[inference$derived$kind == kind, , drop = FALSE]
    names(cells)[match("estimate", names(cells))] <- name
    cells
  }
  category_label <- function(item, position) {
    vapply(seq_along(item), function(row) {
      fit$categorical_levels[[items[item[row]]]][position[row]]
    }, character(1))
  }
  occasion <- function(cells) {
    if (any(extension$per_occasion)) data.frame(occasion = cells$occasion)
  }
  frame <- function(...) {
    data.frame(Filter(Negate(is.null), list(...)), row.names = NULL, check.names = FALSE)
  }
  wald <- c("estimate", "standard_error", "statistic", "p_value", "conf_low", "conf_high")
  switch(what,
    transitions = {
      if (n_classes == 1L) return(NULL)
      cells <- derived("transition", "probability")
      names(cells)[match(c("profile", "category"), names(cells))] <- c("from", "to")
      by_occasion <- isTRUE(fit$by_occasion)
      cells <- cells[order(cells$group_class, cells$occasion, cells$from, cells$to), ]
      counts <- unlist(lapply(seq_len(n_classes), function(class) {
        if (by_occasion) fit$class_transition_counts_by_occasion[[class]] else
          list(fit$class_transition_counts[[class]])
      }), recursive = FALSE)
      frame(cells["group_class"], if (by_occasion) cells["occasion"],
            cells[c("from", "to", "probability", measured)],
            data.frame(
              expected_count = unlist(lapply(counts, function(count) as.vector(t(count)))),
              origin_expected_count = unlist(lapply(counts, function(count) {
                rep(rowSums(count), each = n_profiles)
              })),
              stable = cells$from == cells$to))
    },
    initial = {
      if (n_classes == 1L) return(NULL)
      cells <- derived("initial", "probability")
      frame(cells[c("group_class", "profile", "probability", measured)])
    },
    responses = {
      second <- derived("response", "probability")
      first <- second
      first$probability <- 1 - second$probability
      first$conf_low <- 1 - second$conf_high
      first$conf_high <- 1 - second$conf_low
      first$category <- 1L
      table <- rbind(first, second)
      table <- table[order(table$item, table$occasion, table$category, table$profile), ]
      frame(occasion(table), data.frame(
        profile = table$profile, indicator = items[table$item],
        category = category_label(table$item, table$category)),
        table[c("probability", measured)])
    },
    ordinal = {
      table <- derived("ordinal", "probability")
      frame(occasion(table), data.frame(
        profile = table$profile, indicator = items[table$item],
        category = category_label(table$item, table$category)),
        table[c("probability", measured)])
    },
    count_means = {
      table <- derived("count_mean", "mean")
      frame(occasion(table), data.frame(profile = table$profile,
                                        indicator = items[table$item]),
            table[c("mean", measured)])
    },
    profiles = {
      table <- derived("mean", "mean")
      spread <- derived("variance", "variance")
      frame(occasion(table), data.frame(profile = table$profile,
                                        indicator = items[table$item]),
            table[c("mean", measured)],
            data.frame(variance = spread$variance,
                       variance_standard_error = spread$standard_error))
    },
    direct_effects = {
      cells <- blocks$cells$direct
      frame(data.frame(
        occasion = ifelse(extension$per_occasion[cells$item], cells$occasion, NA_integer_),
        profile = cells$profile, indicator = items[cells$item],
        covariate = extension$covariates[cells$column]),
        inference$coefficients[blocks$direct, wald])
    },
    group_classes = {
      cells <- derived("group", "probability")
      frame(cells[c("group_class", "probability", measured)],
            data.frame(count = {
              weight <- fit$sampling_weights %||% rep(1, nrow(fit$group_posteriors))
              unname(colSums(fit$group_posteriors * weight))
            }))
    },
    group_coefficients = {
      terms <- extension$group_terms
      frame(data.frame(
        group_class = rep(seq_len(n_classes)[-1L], times = length(terms)),
        reference = 1L, term = rep(terms, each = n_classes - 1L)),
        inference$coefficients[blocks$group, wald])
    },
    coefficients = frame(data.frame(
      parameter = names(fit$coefficients),
      block = rep(c("intercept", "loading", "initial", "transition", "category",
                    "variance", "direct", "group"),
                  lengths(blocks[c("intercepts", "loadings", "initial", "transition",
                                   "category", "variance", "direct", "group")]))),
      inference$coefficients),
    NULL)
}

#' Draw from a random-intercept transition model with options
#'
#' Each person's group class is drawn from the person's class probabilities
#' and the states from that class's chain; each indicator from its family at
#' the linear predictor of its occasion, profile and covariates.
#'
#' @param object A `multilpa_ri_lta` fit with options.
#' @param design The fitted data.
#' @return A list with `data` (the indicators), `profile` (each row's state)
#'   and `group_class` (each row's group class, `NULL` with one).
#' @noRd
.lta_rix_simulate <- function(object, design) {
  spec <- object$spec
  extension <- spec$extension
  n_profiles <- object$n_profiles
  n_classes <- extension$n_group_classes
  parameters <- .lta_ri_unpack(object$coefficients, n_profiles, spec)
  layout <- .multilpa_sequence_layout(object$group_index, object$time_values,
                                      object$n_groups, object$occasions)
  n_groups <- nrow(layout$slot)
  pattern <- object$pattern_of_group
  eta <- stats::rnorm(n_groups)
  shares <- exp(.lta_rix_log_group(parameters, list(
    spec = spec, extension = object$extension_design,
    n_units = length(object$pattern_weights))))
  class <- .latents_draw_rows(shares[pattern, , drop = FALSE])
  chains <- lapply(parameters$classes, .lta_ri_chain, chain = object$chain)
  # A person's probabilities in the person's class: rows of the class's.
  of_class <- function(read) {
    Reduce(function(out, index) {
      out[class == index, ] <- read(chains[[index]])[class == index, , drop = FALSE]
      out
    }, seq_len(n_classes)[-1L], read(chains[[1L]]))
  }
  states <- matrix(NA_integer_, n_groups, layout$n_occasions)
  states[, 1L] <- .latents_draw_rows(of_class(function(chain) {
    if (nrow(chain$initial) == 1L) {
      matrix(chain$initial, n_groups, n_profiles, byrow = TRUE)
    } else chain$initial[pattern, , drop = FALSE]
  }))
  # Each occasion's state depends on the previous one: the draw is
  # vectorized over persons and sequential over occasions.
  invisible(lapply(seq_len(layout$n_occasions)[-1L], function(t) {
    origin <- states[, t - 1L]
    states[, t] <<- .latents_draw_rows(of_class(function(chain) {
      move <- chain$transition[[t - 1L]]
      if (ncol(move) == n_profiles) return(move[origin, , drop = FALSE])
      matrix(move[cbind(rep(pattern, times = n_profiles),
                        (rep(seq_len(n_profiles), each = n_groups) - 1L) * n_profiles +
                          rep(origin, times = n_profiles))], n_groups, n_profiles)
    }))
  }))
  observed <- !is.na(layout$slot)
  rows <- layout$slot[observed]
  n_rows <- nrow(design)
  place <- function(values) {
    out <- integer(n_rows)
    out[rows] <- values[observed]
    out
  }
  profile <- place(states)
  person <- place(row(layout$slot))
  occasion <- place(col(layout$slot))
  linear <- matrix(0, n_rows, spec$n_items)
  variance <- matrix(NA_real_, n_rows, spec$n_items)
  invisible(lapply(seq_len(layout$n_occasions), function(t) {
    at <- which(occasion == t)
    if (length(at) == 0L) return(NULL)
    current <- parameters$occasions[[t]]
    linear[at, ] <<- current$intercepts[profile[at], , drop = FALSE] +
      outer(eta[person[at]], parameters$loadings)
    variance[at, ] <<- current$variance[profile[at], , drop = FALSE]
    if (is.null(current$direct)) return(NULL)
    covariates <- object$extension_design$direct[[t]][pattern[person[at]], , drop = FALSE]
    linear[at, ] <<- linear[at, ] + Reduce(`+`, lapply(seq_len(ncol(covariates)), function(column) {
      covariates[, column] * matrix(current$direct[profile[at], , column], length(at),
                                    spec$n_items)
    }))
  }))
  data <- design[spec$items]
  invisible(lapply(seq_len(spec$n_items), function(item) {
    name <- spec$items[item]
    eta_item <- linear[, item]
    categories <- lapply(parameters$occasions, function(current) current$category[[item]])
    drawn <- switch(spec$family[item],
      binary = 1L + stats::rbinom(n_rows, 1L, stats::plogis(eta_item)),
      ordinal = {
        out <- integer(n_rows)
        invisible(lapply(seq_len(layout$n_occasions), function(t) {
          at <- which(occasion == t)
          if (length(at) == 0L) return(NULL)
          out[at] <<- .latents_draw_rows(
            .lta_ri_ordinal(eta_item[at], categories[[t]])$probabilities)
        }))
        out
      },
      count = stats::rpois(n_rows, exp(eta_item)),
      continuous = stats::rnorm(n_rows, eta_item, sqrt(variance[, item])))
    if (spec$family[item] %in% c("binary", "ordinal")) {
      labels <- object$categorical_levels[[name]]
      drawn <- factor(labels[drawn], levels = labels)
    }
    data[[name]] <<- .latents_simulated_column(drawn, design[[name]])
  }))
  list(data = data, profile = profile,
       group_class = if (n_classes > 1L) class[person])
}

#' One network per group class of a random-intercept transition fit
#'
#' Each group class's transition matrix and initial distribution, averaged
#' over the random intercept. With transitions per occasion or transition
#' covariates a class has no single matrix, and the call is refused as for
#' the other transition fits.
#'
#' @param x A `multilpa_ri_lta` fit.
#' @param label The stem of the networks' names.
#' @param ... Passed to `tna::tna()`.
#' @return A `group_tna` object with one network per group class.
#' @noRd
#' @export
get_group_tna.multilpa_ri_lta <- function(x, label = "Group class", ...) {
  .multilpa_require_tna()
  .latents_require("`label` must be a single string" =
                     is.character(label) && length(label) == 1L && !is.na(label))
  if (isTRUE(x$by_occasion) || length(x$transition_covariates) > 0L) {
    .lta_refuse_tna("get_group_tna()")
  }
  # As get_tna(): the stayer class has no transitions, and a second-order
  # chain no first-order network.
  if (isTRUE(x$mover_stayer)) {
    stop(errorCondition(paste(
      "get_group_tna() gives one network per group class of the fitted",
      "transitions, which are the movers' alone; the stayer class has none."),
      class = "latents_unsupported_tna", call = NULL))
  }
  if (identical(x$order, 2L)) {
    stop(errorCondition(paste(
      "get_group_tna() gives networks of first-order transitions; a second-order",
      "chain has none. Read get_results(fit, \"second_order_transitions\")."),
      class = "latents_unsupported_tna", call = NULL))
  }
  one <- is.null(x$class_transition_probabilities)
  transitions <- if (one) list(x$transition_probabilities) else x$class_transition_probabilities
  initial <- if (one) list(x$initial_probabilities) else x$class_initial_probabilities
  states <- rownames(transitions[[1L]])
  names <- .latents_names(x, "groups", sprintf("%s %d", label, seq_along(transitions)))
  models <- stats::setNames(Map(function(probabilities, first) {
    tna::tna(probabilities, inits = stats::setNames(as.numeric(first), states), ...)
  }, transitions, initial), names)
  .multilpa_as_group_tna(models, label = label)
}
