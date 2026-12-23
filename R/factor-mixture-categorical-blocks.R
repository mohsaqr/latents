# The random-effect latent class model with a second level: repeated blocks
# of binary items, the same items measured on several occasions (or by
# several raters) for each subject.
#
# Within profile k subject i has a factor f_i ~ N(0, psi) and, on each block
# b, a block factor g_ib ~ N(0, omega), independent of f_i and of each other.
# Item j of block b, at position l of the block, responds by
#
#   logit P(u_ij = 2 | f, g, k) = lambda_l (f_i + g_ib) - tau_kj,
#
# its loading shared by the items at that position in every block (the same
# item on every occasion) and in every profile, its threshold free in every
# profile. With free loadings psi = 1; with Rasch loadings every loading is
# one and psi is free. This is randomLCA's `randomLCA(random = TRUE, level2 =
# TRUE)` (Beath, 2017), whose linear predictor is outcomex_kj + lambda_l (b_i
# + tau c_ib) with b and c standard normal: its loadings are lambda_l, its
# `taucoef` is sqrt(omega), its outcome logits are -tau_kj, and its
# `constload = TRUE` is Rasch loadings, its one loading sqrt(psi) and its
# taucoef sqrt(omega / psi). Without blocks the model is the one-level
# random-effect latent class model of Qu, Tan and Kutner (1996).
#
# The blocks are independent given f, so each pattern's likelihood in a
# profile is a nested integral over standard normal eta and w:
#
#   L_ik = int phi(eta) prod_b [ int phi(w) prod_(j in b)
#            p(u_ij | lambda_l (sqrt(psi) eta + sqrt(omega) w), tau_kj) dw ] d eta.
#
# The outer integral is the adaptive rule of R/quadrature.R, its nodes placed
# at each pattern's posterior of eta in each profile; the inner one is an
# equally spaced rule on w from -8 to 8, with as many nodes as the outer one
# (a block's few items leave w's posterior broad). With both sets of nodes
# held in standard units, every parameter but the profile logits acts
# through the linear predictors, and the score is Fisher's identity on the
# nested posterior: the profile and outer node, then each block's inner node.
#
# The fit runs through the engine of R/factor-mixture-categorical.R, whose
# placement, evaluation, integration error and EM hand over to the
# functions here when the specification has blocks (`spec$blocks`): its
# random starts and screening, Newton finish on the marginal likelihood,
# settling of the rule, boundary handling and assembly are those of the
# one-level model. In place of EM the starts climb by quasi-Newton runs
# (`stats::nlminb()`) on the likelihood with the nodes held, the nodes placed
# again between runs.
#
# Beath, K. J. (2017). randomLCA: An R package for latent class with random
# effects analysis. Journal of Statistical Software, 81(13), 1-25.
# Qu, Y., Tan, M., & Kutner, M. H. (1996). Random effects models in latent
# class analysis for evaluating accuracy of diagnostic tests. Biometrics, 52,
# 797-810.

#' The reach of the inner rule, in standard deviations of the block factor
#' @noRd
.fmb_inner_reach <- 8

#' Quasi-Newton iterations between two placements of the nodes
#' @noRd
.fmb_cycle <- 50L

#' Check the blocks of `vars` against the indicators and the switches
#'
#' @param blocks The caller's `vars` as a list: at least two character
#'   vectors of the same length, each naming the indicators of one block in
#'   the same order, so that position `l` of every block is the same item.
#' @param vars The indicators, the blocks in order.
#' @param categorical The binary indicators.
#' @param switches `loadings`, `intercepts` and `factor_variances`, matched.
#' @return The blocks as positions in `vars`: a list of integer vectors,
#'   with the caller's names. Raises `latents_bad_argument` for blocks that
#'   are not of that form, that hold an indicator not in `categorical`, and
#'   with switches other than thresholds in every profile, loadings
#'   `"equal"` or `"rasch"` and factor variances `"equal"`.
#' @noRd
.fmb_blocks <- function(blocks, vars, categorical, switches) {
  .latents_require(
    "`vars` as a list must hold at least two blocks: character vectors of indicator names" =
      is.list(blocks) && length(blocks) >= 2L &&
      all(vapply(blocks, \(block) is.character(block) && length(block) >= 1L &&
                   !anyNA(block), logical(1))),
    "Every block of `vars` must hold the same number of indicators, the same item at each position" =
      length(unique(lengths(blocks))) == 1L,
    "The indicators of blocks are binary: name every one in `categorical`" =
      all(vars %in% categorical),
    "With blocks every profile has its own thresholds: `intercepts = \"varying\"`" =
      identical(switches$intercepts, "varying"),
    "With blocks a loading is shared by profiles and blocks: `loadings = \"equal\"` or `\"rasch\"`" =
      switches$loadings %in% c("equal", "rasch"),
    "With blocks the factor variance is the same in every profile: `factor_variances = \"equal\"`" =
      identical(switches$factor_variances, "equal"))
  lapply(blocks, \(block) match(block, vars))
}

#' The inner rule that goes with an outer one
#' @param rule Result of `.quadrature_rule()`.
#' @return A list with `nodes` (on standard normal `w`), `log_weight` (the
#'   log of the spacing times the standard normal density) and `spacing`.
#' @noRd
.fmb_inner <- function(rule) {
  inner <- .quadrature_rule(length(rule$nodes), reach = .fmb_inner_reach)
  list(nodes = inner$nodes, spacing = inner$spacing,
       log_weight = log(inner$spacing) + stats::dnorm(inner$nodes, log = TRUE))
}

#' The block integrals of some patterns in one profile
#'
#' @param parameters Unpacked parameters (with `block_variances`).
#' @param spec Result of `.fmc_spec()` with blocks.
#' @param values Patterns-by-indicators matrix of category codes (1, 2) or
#'   `NA`.
#' @param eta Patterns-by-nodes matrix of the outer nodes, standard units.
#' @param profile The profile.
#' @param inner Result of `.fmb_inner()`.
#' @param scores Whether to return the pieces of the score.
#' @return A list with `log_value`, the patterns-by-nodes matrix of `sum_b
#'   log int phi(w) prod_(j in b) p(u_ij | eta, w) dw`, and with `scores`
#'   `items`: per indicator, `first` and `weighted` (patterns by nodes), the
#'   inner posterior means of `d log p / d x` and of `w d log p / d x`, `x`
#'   the indicator's logit.
#' @noRd
.fmb_nested <- function(parameters, spec, values, eta, profile, inner, scores = FALSE) {
  n_units <- nrow(eta)
  n_outer <- ncol(eta)
  cells <- n_units * n_outer
  subject <- sqrt(parameters$variances[profile])
  block <- sqrt(parameters$block_variances)
  # The factor value at every (pattern, outer node) row and inner node
  # column: sqrt(psi) eta + sqrt(omega) w.
  z <- outer(as.vector(subject * eta), block * inner$nodes, `+`)
  inner_weight <- matrix(inner$log_weight, cells, length(inner$nodes), byrow = TRUE)
  per_block <- lapply(spec$blocks, function(items) {
    pieces <- lapply(items, function(item) {
      # With s = 1 for a response of 2 and -1 for 1, log p(u | x) is
      # log plogis(s x) and its derivative in x is s (1 - plogis(s x)); a
      # missing response (s = 0) contributes nothing.
      response <- values[, item]
      sign <- rep(ifelse(is.na(response), 0, 2 * response - 3), times = n_outer)
      x <- parameters$loadings[profile, item] * z - parameters$thresholds[[item]][profile, 1L]
      log_density <- stats::plogis(sign * x, log.p = TRUE) * abs(sign)
      list(item = item, sign = sign, log_density = log_density)
    })
    joint <- Reduce(`+`, lapply(pieces, `[[`, "log_density")) + inner_weight
    log_integral <- .latents_log_sum_exp(joint)
    result <- list(log_integral = log_integral)
    if (!scores) return(result)
    posterior <- exp(joint - log_integral)
    moments <- cbind(1, inner$nodes)
    result$items <- lapply(pieces, function(piece) {
      slope <- posterior * (-piece$sign * expm1(piece$log_density))
      reduced <- slope %*% moments
      list(item = piece$item, first = matrix(reduced[, 1L], n_units, n_outer),
           weighted = matrix(reduced[, 2L], n_units, n_outer))
    })
    result
  })
  log_value <- matrix(Reduce(`+`, lapply(per_block, `[[`, "log_integral")), n_units, n_outer)
  result <- list(log_value = log_value)
  if (scores) {
    items <- unlist(lapply(per_block, `[[`, "items"), recursive = FALSE)
    result$items <- items[order(vapply(items, `[[`, integer(1), "item"))]
  }
  result
}

#' Patterns evaluated at once, so that a block's arrays stay small
#' @param n_outer,n_inner Nodes of the two rules.
#' @param n_patterns Number of patterns.
#' @return A list of row sets.
#' @noRd
.fmb_chunks <- function(n_outer, n_inner, n_patterns) {
  size <- max(1L, .fmc_block_cells %/% (n_outer * n_inner))
  split(seq_len(n_patterns), (seq_len(n_patterns) - 1L) %/% size)
}

#' The log of the block integrals of every pattern in one profile
#' @inheritParams .fmb_nested
#' @return The patterns-by-nodes matrix `log_value` of `.fmb_nested()`.
#' @noRd
.fmb_log_value <- function(parameters, spec, values, eta, profile, inner) {
  chunks <- .fmb_chunks(ncol(eta), length(inner$nodes), nrow(eta))
  do.call(rbind, lapply(chunks, function(rows) {
    .fmb_nested(parameters, spec, values[rows, , drop = FALSE], eta[rows, , drop = FALSE],
                profile, inner)$log_value
  }))
}

#' The nodes of every pattern in every profile at a given location
#' @param parameters Unpacked parameters.
#' @param spec Result of `.fmc_spec()` with blocks.
#' @param location A location on `eta`, patterns stacked by profile.
#' @param rule The outer rule.
#' @param n_patterns Number of patterns.
#' @param inner_rule The rule whose node count the inner rule takes.
#' @return A list with `location`, `eta` (per profile, patterns by nodes),
#'   `f` (the subject factor at them), `log_weight` (per profile: the log of
#'   each node's spacing times its standard normal density), `log_spacing`
#'   (per profile, one value per pattern, in units of `f`), `n_nodes` and
#'   `inner` (from `.fmb_inner()`).
#' @noRd
.fmb_grid <- function(parameters, spec, location, rule, n_patterns, inner_rule = rule) {
  grid <- .quadrature_grid(location, rule)
  profiles <- seq_len(spec$n_profiles)
  rows_of <- function(profile) (profile - 1L) * n_patterns + seq_len(n_patterns)
  spread <- sqrt(parameters$variances)
  eta <- lapply(profiles, function(profile) grid$eta[rows_of(profile), , drop = FALSE])
  list(location = location, eta = eta,
       f = lapply(profiles, function(profile) spread[profile] * eta[[profile]]),
       log_weight = lapply(profiles, function(profile) {
         grid$log_weight[rows_of(profile), , drop = FALSE]
       }),
       log_spacing = lapply(profiles, function(profile) {
         log(spread[profile] * location$scale[rows_of(profile)] * rule$spacing)
       }),
       n_nodes = length(rule$nodes), inner = .fmb_inner(inner_rule))
}

#' Place each pattern's outer nodes in each profile
#'
#' The counterpart of `.fmc_place()`: the outer nodes of every (pattern,
#' profile) pair are placed at its posterior of the standardized subject
#' factor, the block factors integrated out.
#' @param theta,spec,design,rule,start As for `.fmc_place()`.
#' @return As `.fmb_grid()`.
#' @noRd
.fmb_place <- function(theta, spec, design, rule, start = NULL) {
  parameters <- .fmc_unpack(theta, spec)
  n_patterns <- design$n_patterns
  profiles <- seq_len(spec$n_profiles)
  inner <- .fmb_inner(rule)
  rows_of <- function(profile) (profile - 1L) * n_patterns + seq_len(n_patterns)
  log_conditional <- function(eta) {
    do.call(rbind, lapply(profiles, function(profile) {
      .fmb_log_value(parameters, spec, design$values, eta[rows_of(profile), , drop = FALSE],
                     profile, inner)
    })) |>
      pmax(-.Machine$double.xmax / 4)
  }
  usable <- !is.null(start) && length(start$centre) == n_patterns * spec$n_profiles
  location <- .quadrature_locate(log_conditional, n_patterns * spec$n_profiles, rule,
                                 start = if (usable) start)
  .fmb_grid(parameters, spec, location, rule, n_patterns)
}

#' The marginal likelihood of some patterns on given nodes
#' @param parameters Unpacked parameters.
#' @param spec Result of `.fmc_spec()` with blocks.
#' @param values The patterns' coded responses.
#' @param grid A grid from `.fmb_grid()`, cut to the patterns (`eta` and
#'   `log_weight` per profile).
#' @param scores Whether to compute the scores.
#' @return As `.fmc_evaluate()`, for these patterns.
#' @noRd
.fmb_evaluate_rows <- function(parameters, spec, values, grid, scores) {
  profiles <- seq_len(spec$n_profiles)
  nested <- lapply(profiles, function(profile) {
    .fmb_nested(parameters, spec, values, grid$eta[[profile]], profile, grid$inner, scores)
  })
  joint <- lapply(profiles, function(profile) {
    parameters$log_pi[profile] + grid$log_weight[[profile]] + nested[[profile]]$log_value
  })
  broken <- vapply(joint, function(block) anyNA(block) || any(block == Inf), logical(1))
  if (any(broken)) {
    stop(errorCondition(
      "The conditional likelihood is not finite at a quadrature point.",
      class = "latents_vanished_density", call = NULL))
  }
  log_likelihood <- .latents_log_sum_exp(do.call(cbind, joint))
  if (any(!is.finite(log_likelihood))) {
    stop(errorCondition(
      "A response pattern has no density at any quadrature point.",
      class = "latents_vanished_density", call = NULL))
  }
  posterior <- lapply(joint, function(block) exp(block - log_likelihood))
  n_rows <- length(log_likelihood)
  profile_posterior <- matrix(vapply(posterior, rowSums, numeric(n_rows)), n_rows,
                              spec$n_profiles)
  result <- list(log_likelihood = log_likelihood, posterior = posterior,
                 profile_posterior = profile_posterior)
  if (!scores) return(result)
  pi <- exp(parameters$log_pi)
  subject <- sqrt(parameters$variances)
  block <- sqrt(parameters$block_variances)
  # Fisher's identity: every parameter but the logits enters through the
  # logit x = lambda (sqrt(psi) eta + sqrt(omega) w) - tau, whose derivative
  # is -1 in tau, the factor value in lambda, lambda sqrt(omega) w / 2 in
  # log omega and lambda sqrt(psi) eta / 2 in log psi.
  contributions <- unlist(lapply(profiles, function(profile) {
    weight <- posterior[[profile]]
    eta <- grid$eta[[profile]]
    logit <- list(list(index = spec$logit_index[profile],
                       value = profile_posterior[, profile] - pi[profile]))
    item_part <- unlist(lapply(nested[[profile]]$items, function(piece) {
      item <- piece$item
      loading <- parameters$loadings[profile, item]
      list(
        list(index = spec$threshold_index[[item]][profile, 1L],
             value = -rowSums(weight * piece$first)),
        list(index = spec$loading_index[profile, item],
             value = rowSums(weight * (subject[profile] * eta * piece$first +
                                         block * piece$weighted))),
        list(index = spec$block_variance_index,
             value = loading * block / 2 * rowSums(weight * piece$weighted)),
        list(index = spec$variance_index[profile],
             value = loading * subject[profile] / 2 * rowSums(weight * eta * piece$first)))
    }), recursive = FALSE)
    c(logit, item_part)
  }), recursive = FALSE)
  contributions <- Filter(function(piece) !is.na(piece$index), contributions)
  index <- vapply(contributions, `[[`, integer(1), "index")
  values <- matrix(vapply(contributions, `[[`, numeric(n_rows), "value"), n_rows,
                   length(contributions))
  result$scores <- values %*% (outer(index, seq_len(spec$n), `==`) + 0)
  colnames(result$scores) <- spec$names
  result
}

#' The marginal likelihood on placed nodes, with its posterior and scores
#'
#' The counterpart of `.fmc_evaluate()`, evaluated on blocks of patterns so
#' that the memory in use does not grow with their number.
#' @param theta,spec,design,grid,scores As for `.fmc_evaluate()`; `grid`
#'   from `.fmb_place()` or `.fmb_grid()`.
#' @return As `.fmc_evaluate()`: `log_likelihood` per pattern, `posterior`
#'   (per profile, patterns by outer nodes), `profile_posterior` and, with
#'   `scores`, the patterns-by-parameters `scores`.
#' @noRd
.fmb_evaluate <- function(theta, spec, design, grid, scores = TRUE) {
  parameters <- .fmc_unpack(theta, spec)
  profiles <- seq_len(spec$n_profiles)
  chunks <- .fmb_chunks(grid$n_nodes, length(grid$inner$nodes), design$n_patterns)
  parts <- lapply(chunks, function(rows) {
    part <- list(eta = lapply(grid$eta, function(block) block[rows, , drop = FALSE]),
                 log_weight = lapply(grid$log_weight, function(block) block[rows, , drop = FALSE]),
                 inner = grid$inner)
    .fmb_evaluate_rows(parameters, spec, design$values[rows, , drop = FALSE], part, scores)
  })
  stack <- function(name) do.call(rbind, lapply(parts, `[[`, name))
  result <- list(
    log_likelihood = unlist(lapply(parts, `[[`, "log_likelihood"), use.names = FALSE),
    posterior = lapply(profiles, function(profile) {
      do.call(rbind, lapply(parts, function(part) part$posterior[[profile]]))
    }),
    profile_posterior = stack("profile_posterior"))
  if (scores) result$scores <- stack("scores")
  result
}

#' The integration error of a rule at a point
#'
#' The counterpart of `.fmc_quadrature_error()`, for the two rules. The
#' refinement is taken for each rule with the other held: the outer rule
#' doubled and doubled again at the same placement, then the inner one, and
#' the two successive changes of each pattern's log likelihood are added
#' over both. The bound from the spacing charges each pattern in each
#' profile `2 exp(-2 pi^2 / (s h))` for the outer rule (`s` the steepest
#' slope of an item in the subject factor's standard units, `h` the
#' pattern's spacing there) and the same for each block's inner rule (`s` in
#' the block factor's standard units), by its posterior weight in the
#' profile (Trefethen & Weideman, 2014).
#' @param at Result of `.fmc_at()` on blocks.
#' @param theta,spec,design As for `.fmb_evaluate()`.
#' @param rule The outer rule `at` was evaluated on.
#' @return A single non-negative number, with the attributes `refinement`
#'   and `spacing`.
#' @references Trefethen, L. N., & Weideman, J. A. C. (2014). The
#'   exponentially convergent trapezoidal rule. SIAM Review, 56, 385-458.
#' @noRd
.fmb_quadrature_error <- function(at, theta, spec, design, rule) {
  parameters <- .fmc_unpack(theta, spec)
  location <- at$grid$location
  base <- at$evaluation$log_likelihood
  summed <- function(outer_rule, inner_rule) {
    grid <- .fmb_grid(parameters, spec, location, outer_rule, design$n_patterns, inner_rule)
    .fmb_evaluate(theta, spec, design, grid, scores = FALSE)$log_likelihood
  }
  doubled <- .quadrature_double(rule)
  finest <- .quadrature_double(doubled)
  change <- function(first, second) {
    sum(design$weights * (abs(base - first) + abs(first - second)))
  }
  refinement <- change(summed(doubled, rule), summed(finest, rule)) +
    change(summed(rule, doubled), summed(rule, finest))
  slope <- max(abs(parameters$loadings))
  charge <- function(reach) ifelse(reach > 0, 2 * exp(-2 * pi^2 / reach), 0)
  inner_reach <- slope * sqrt(parameters$block_variances) * at$grid$inner$spacing
  n_patterns <- design$n_patterns
  bound <- vapply(seq_len(spec$n_profiles), function(profile) {
    rows <- (profile - 1L) * n_patterns + seq_len(n_patterns)
    charge(slope * sqrt(parameters$variances[profile]) * location$scale[rows] * rule$spacing) +
      length(spec$blocks) * charge(inner_reach)
  }, numeric(n_patterns))
  bound <- matrix(bound, n_patterns, spec$n_profiles)
  spacing <- sum(design$weights * rowSums(at$evaluation$profile_posterior * bound))
  structure(max(refinement, spacing), refinement = refinement, spacing = spacing)
}

#' Latent class iterations of a start with blocks
#' @noRd
.fmb_start_iterations <- 25L

#' Starting values for one start of the model with blocks
#'
#' The model nests the latent class model (no factor at either level), and
#' a start is taken from it, as randomLCA's are (Beath, 2017): the random
#' soft partition of `.fmc_start()` is improved by `.fmb_start_iterations` EM
#' iterations of the latent class model of the items (closed form; a missing
#' response left out, a half added to each response count), each profile's
#' thresholds are read off its response proportions, and both factors start
#' weak: free loadings between 0.1 and 0.5 (Rasch loadings: a factor
#' variance between 0.01 and 0.25), the block variance between a quarter of
#' the subject factor's and all of it. The latent class iterations take most
#' partitions of a data set to one point, so the starts are told apart by a
#' normal perturbation of every threshold, its standard deviation drawn for
#' each start between 0 and 0.75 (Mplus perturbs its one set of starting
#' values in the same way): some starts are nearly the latent class model's,
#' others lie well around it.
#'
#' The starts of `.fmc_start()`, whose profiles differ by the partition's
#' noise only and whose factor is strong, do not serve here: the items of a
#' subject share a factor that can take up the difference between the
#' profiles (a normal factor in place of a mixture of two), and a climb from
#' profiles that are nearly the same ends where they are the same, a
#' stationary point of this likelihood that is not its maximum (on the kit's
#' simulated-c data 20 of 22 such starts; equivalence/lca-level2). From
#' profiles as far apart as the latent class model puts them, with the
#' factors weak, the profiles keep the first claim on the associations.
#' @param spec,design As for `.fmc_start()`, with blocks.
#' @return A named packed vector.
#' @references Beath, K. J. (2017). randomLCA: An R package for latent class
#'   with random effects analysis. Journal of Statistical Software, 81(13),
#'   1-25.
#' @noRd
.fmb_start <- function(spec, design) {
  n_profiles <- spec$n_profiles
  n_patterns <- design$n_patterns
  shares <- matrix(stats::rexp(n_patterns * n_profiles)^2, n_patterns, n_profiles)
  shares <- shares / rowSums(shares)
  seen <- !is.na(design$values)
  second <- (seen & design$values == 2) + 0
  second[!seen] <- 0
  first <- seen - second
  moments <- function(shares) {
    weighted <- design$weights * shares
    list(pi = colSums(weighted) / sum(weighted),
         # Profiles by items: the proportion of the second category.
         response = (crossprod(weighted, second) + 0.5) / (crossprod(weighted, seen + 0) + 1))
  }
  latent_class <- function(shares, iteration) {
    current <- moments(shares)
    log_joint <- sweep(second %*% t(log(current$response)) +
                         first %*% t(log1p(-current$response)), 2L, log(current$pi), `+`)
    exp(log_joint - .latents_log_sum_exp(log_joint))
  }
  final <- moments(Reduce(latent_class, seq_len(.fmb_start_iterations), shares))
  spread <- stats::runif(1L, 0, 0.75)
  # Profiles by items.
  moved <- -stats::qlogis(final$response) +
    matrix(stats::rnorm(n_profiles * spec$n_items, 0, spread), n_profiles, spec$n_items)
  thresholds <- lapply(seq_len(spec$n_items), function(item) {
    matrix(moved[, item], n_profiles, 1L)
  })
  subject <- if (spec$rasch) stats::runif(1L, 0.1, 0.5)^2 else 1
  .fmc_pack(spec, list(
    pi = final$pi, thresholds = thresholds,
    loadings = if (spec$rasch) matrix(1, n_profiles, spec$n_items) else
      matrix(stats::runif(n_profiles * spec$n_items, 0.1, 0.5), n_profiles, spec$n_items),
    means = rep(0, n_profiles), variances = rep(subject, n_profiles),
    block_variances = subject * stats::runif(1L, 0.25, 1)))
}

#' Climb from one start: quasi-Newton runs with the nodes held
#'
#' Stands in for `.fmc_em()`, with its arguments and value. Each run of
#' `stats::nlminb()` maximizes the likelihood on the nodes placed for the
#' current point, its analytic score the gradient and the lower bounds of
#' `.fmc_lower()` held; the nodes are then placed again and the likelihood
#' summed there. A run whose new placement lowers the likelihood is not
#' taken, and the climb stops; it also stops once a run gains less than
#' `tolerance`. The iterations counted are those of the runs.
#' @param theta,spec,design,rule,max_iter,tolerance,min_factor_variance,location
#'   As for `.fmc_em()`.
#' @return As `.fmc_em()`.
#' @noRd
.fmb_ascent <- function(theta, spec, design, rule, max_iter, tolerance,
                        min_factor_variance, location = NULL) {
  lower <- .fmc_lower(spec, min_factor_variance)
  theta <- pmax(theta, lower)
  at <- .fmc_at(theta, spec, design, rule, start = location, scores = FALSE)
  state <- list(theta = theta, at = at, converged = FALSE, iterations = 0L,
                history = at$log_likelihood)
  # A recursion on the last point; bounded by `max_iter` iterations of the
  # runs.
  while (!state$converged && state$iterations < max_iter) {
    grid <- state$at$grid
    memory <- new.env(parent = emptyenv())
    # The value and the gradient come from one evaluation, kept for the
    # point it was made at.
    evaluated <- function(point) {
      if (!identical(point, memory$point)) {
        memory$point <- point
        memory$result <- tryCatch({
          evaluation <- .fmc_evaluate(stats::setNames(point, names(theta)), spec, design,
                                      grid, scores = TRUE)
          list(value = -sum(design$weights * evaluation$log_likelihood),
               gradient = -colSums(design$weights * evaluation$scores))
        }, latents_vanished_density = function(condition) {
          list(value = Inf, gradient = rep(NA_real_, length(point)))
        })
      }
      memory$result
    }
    # Several factors: longer runs (`.fmq_cycle`), see there.
    steps <- min(if (isTRUE(spec$multi)) .fmq_cycle else .fmb_cycle,
                 max_iter - state$iterations)
    run <- stats::nlminb(unname(state$theta), function(point) evaluated(point)$value,
                         function(point) evaluated(point)$gradient, lower = lower,
                         control = list(iter.max = steps, eval.max = 2L * steps + 10L,
                                        rel.tol = 1e-14))
    state$iterations <- state$iterations + max(1L, as.integer(run$iterations))
    candidate <- stats::setNames(pmax(run$par, lower), names(theta))
    proposal <- tryCatch(
      .fmc_at(candidate, spec, design, rule, start = grid$location, scores = FALSE),
      latents_vanished_density = function(condition) list(log_likelihood = -Inf))
    gain <- proposal$log_likelihood - state$at$log_likelihood
    if (!is.finite(gain) || gain < 0) break
    state$theta <- candidate
    state$at <- proposal
    state$history <- c(state$history, proposal$log_likelihood)
    state$converged <- gain < tolerance
  }
  list(theta = state$theta, log_likelihood = state$at$log_likelihood,
       converged = state$converged, iterations = state$iterations,
       history = state$history, location = state$at$grid$location)
}
