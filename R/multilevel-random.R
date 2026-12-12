# Mixtures with normal random effects at the cluster level.
#
# Units i (rows, or persons) belong to clusters j. Each unit has a latent
# class k; a cluster may have a group class g and has standard normal random
# effects u_j: u_c on the class logits and u_y on the outcome's intercept.
# Given (g, u) the units of a cluster are independent:
#
#   log pi_ik(g, u) = eta_ik - log sum_k' exp(eta_ik'),
#   eta_ik          = gamma_gk + z_i' a_k + lambda_k (u_c + w_j' b),
#
# with the reference class's eta zero (gamma, a and lambda zero there), and
# the measurement density f_ik(u_y) of the unit's data in class k, the sum of
# the densities of the model's blocks (categorical indicators, normal
# indicators, a normal regression whose mean carries tau u_y). The cluster's
# likelihood is
#
#   L_j = sum_g omega_g integral phi(u) prod_{i in j} sum_k pi_ik f_ik du,
#
# a one- or two-dimensional integral for each cluster and group class,
# approximated by adaptive Gauss-Hermite quadrature (R/quadrature-multi.R):
# the rule is centred at the mode of the integrand and scaled by its
# curvature there, cluster by cluster. This is the parametric multilevel
# latent class model (Vermunt, 2003, equation 5 with a one-factor structure
# on the random class logits; Asparouhov & Muthen, 2008) and the two-level
# regression mixture with a random intercept (Muthen & Asparouhov, 2009).
#
# The loadings lambda and tau are standard deviations with a free sign: the
# likelihood is even in each random effect, so (lambda, u_c) and (-lambda,
# -u_c) are one model, and a variance of zero is the interior point 0.
#
# References:
#   Asparouhov, T., & Muthen, B. (2008). Multilevel mixture models. In G. R.
#     Hancock & K. M. Samuelsen (Eds.), Advances in latent variable mixture
#     models (pp. 27-51). Information Age.
#   Muthen, B., & Asparouhov, T. (2009). Multilevel regression mixture
#     analysis. Journal of the Royal Statistical Society A, 172, 639-657.
#   Vermunt, J. K. (2003). Multilevel latent class models. Sociological
#     Methodology, 33, 213-239.

# ---------------------------------------------------------------------------
# Measurement blocks
#
# A block is a list with `names` (its parameters), `lower` (their lower
# bounds), `log_density(par, shift)` (units by classes) and
# `scores(par, weight, shift)` (units by parameters: the derivative of
# sum_k weight_ik log f_ik). A block with `shifted = TRUE` takes the random
# intercept: `shift` is added to its mean, and `shift_derivatives(par, shift)`
# gives the first and second derivatives of log f_ik in the shift.

#' Categorical indicators: one multinomial per indicator and class
#'
#' The logits of the categories against the first, per class.
#' @param codes Units-by-indicators integer codes from 1, `NA` for missing.
#' @param levels A named list: each indicator's category labels.
#' @param n_classes Number of classes.
#' @return A block.
#' @noRd
.mlr_block_categorical <- function(codes, levels, n_classes) {
  items <- names(levels)
  n_units <- nrow(codes)
  n_categories <- lengths(levels)
  classes <- seq_len(n_classes)
  sizes <- n_classes * (n_categories - 1L)
  offsets <- cumsum(c(0L, sizes))
  # Per indicator, classes by categories after the first.
  index <- lapply(seq_along(items), function(d) {
    matrix(offsets[d] + seq_len(sizes[d]), n_classes)
  })
  names <- unlist(lapply(seq_along(items), function(d) {
    as.vector(outer(classes, levels[[d]][-1L], function(k, level) {
      sprintf("response.%s.class_%d.%s", items[d], k, level)
    }))
  }))
  log_probabilities <- function(par) {
    lapply(seq_along(items), function(d) {
      logits <- cbind(0, matrix(par[index[[d]]], n_classes))
      logits - .latents_log_sum_exp(logits)
    })
  }
  layout <- do.call(rbind, lapply(seq_along(items), function(d) {
    data.frame(block = "response", class = rep(classes, n_categories[d] - 1L),
               term = rep(sprintf("%s:%s", items[d], levels[[d]][-1L]), each = n_classes))
  }))
  list(
    kind = "categorical", names = names, lower = rep(-Inf, length(names)), layout = layout,
    shifted = FALSE, items = items, levels = levels, index = index,
    log_probabilities = log_probabilities,
    log_density = function(par, shift = NULL) {
      tables <- log_probabilities(par)
      Reduce(`+`, lapply(seq_along(items), function(d) {
        out <- t(tables[[d]])[codes[, d], , drop = FALSE]
        out[is.na(codes[, d]), ] <- 0
        out
      }))
    },
    scores = function(par, weight, shift = NULL) {
      tables <- log_probabilities(par)
      do.call(cbind, lapply(seq_along(items), function(d) {
        observed <- !is.na(codes[, d])
        do.call(cbind, lapply(seq_len(n_categories[d] - 1L), function(category) {
          chosen <- as.numeric(codes[, d] %in% (category + 1L))
          vapply(classes, function(k) {
            weight[, k] * (chosen - observed * exp(tables[[d]][k, category + 1L]))
          }, numeric(n_units))
        }))
      }))
    })
}

#' Normal indicators, independent within a class
#'
#' A mean per class and indicator, and the logarithm of a standard deviation
#' per class and indicator (`"varying"`) or per indicator (`"equal"`).
#' @param values Units-by-indicators numeric matrix, `NA` for missing.
#' @param n_classes Number of classes.
#' @param variance_model `"varying"` or `"equal"`.
#' @param min_variance Smallest variance.
#' @return A block.
#' @noRd
.mlr_block_gaussian <- function(values, n_classes, variance_model, min_variance) {
  items <- colnames(values)
  n_units <- nrow(values)
  n_items <- length(items)
  classes <- seq_len(n_classes)
  varying <- identical(variance_model, "varying")
  mean_index <- matrix(seq_len(n_classes * n_items), n_classes)
  n_sd <- if (varying) n_classes * n_items else n_items
  sd_index <- matrix(n_classes * n_items + if (varying) seq_len(n_sd) else
    rep(seq_len(n_items), each = n_classes), n_classes)
  names <- c(
    as.vector(outer(classes, items, function(k, item) sprintf("mean.%s.class_%d", item, k))),
    if (varying) as.vector(outer(classes, items, function(k, item) {
      sprintf("log_sd.%s.class_%d", item, k)
    })) else sprintf("log_sd.%s", items))
  observed <- !is.na(values)
  filled <- values
  filled[!observed] <- 0
  # The standardized residual of every unit in class k, zero where missing.
  residual <- function(par, k) {
    spread <- exp(par[sd_index[k, ]])
    list(z = sweep(sweep(filled, 2L, par[mean_index[k, ]]), 2L, spread, `/`) * observed,
         spread = spread)
  }
  layout <- data.frame(
    block = rep(c("mean", "log_sd"), c(n_classes * n_items, n_sd)),
    class = c(rep(classes, n_items), if (varying) rep(classes, n_items) else
      rep(NA_integer_, n_items)),
    term = c(rep(items, each = n_classes), if (varying) rep(items, each = n_classes) else
      items))
  list(
    kind = "gaussian", names = names, shifted = FALSE, items = items, layout = layout,
    varying = varying,
    lower = c(rep(-Inf, n_classes * n_items), rep(log(min_variance) / 2, n_sd)),
    mean_index = mean_index, sd_index = sd_index,
    log_density = function(par, shift = NULL) {
      vapply(classes, function(k) {
        at <- residual(par, k)
        drop(-at$z^2 %*% rep(0.5, n_items)) -
          drop(observed %*% (log(at$spread) + log(2 * pi) / 2))
      }, numeric(n_units)) |> matrix(nrow = n_units)
    },
    scores = function(par, weight, shift = NULL) {
      pieces <- lapply(classes, function(k) {
        at <- residual(par, k)
        list(mean = weight[, k] * sweep(at$z, 2L, at$spread, `/`),
             spread = weight[, k] * (at$z^2 - observed))
      })
      # Column-major over (class, indicator), as the indices are.
      means <- do.call(cbind, lapply(seq_len(n_items), function(d) {
        vapply(pieces, function(piece) piece$mean[, d], numeric(n_units))
      }))
      spreads <- if (varying) {
        do.call(cbind, lapply(seq_len(n_items), function(d) {
          vapply(pieces, function(piece) piece$spread[, d], numeric(n_units))
        }))
      } else Reduce(`+`, lapply(pieces, `[[`, "spread"))
      cbind(matrix(means, nrow = n_units), matrix(spreads, nrow = n_units))
    })
}

#' A normal regression of one outcome per unit
#'
#' Coefficients per class on `x`, shared coefficients on `common`, and the
#' logarithm of a residual standard deviation per class or one for all.
#' @param y Outcome, one per unit.
#' @param x Units-by-terms design of the class-specific coefficients.
#' @param common Units-by-terms design of the shared coefficients.
#' @param offset One per unit.
#' @param n_classes Number of classes.
#' @param variance `"varying"` or `"equal"`.
#' @param min_variance Smallest residual variance.
#' @return A block, `shifted`.
#' @noRd
.mlr_block_regression <- function(y, x, common, offset, n_classes, variance,
                                  min_variance) {
  n_units <- length(y)
  classes <- seq_len(n_classes)
  p <- ncol(x)
  varying <- identical(variance, "varying")
  beta_index <- matrix(seq_len(p * n_classes), p)
  common_index <- p * n_classes + seq_len(ncol(common))
  n_sd <- if (varying) n_classes else 1L
  sd_index <- p * n_classes + ncol(common) + if (varying) classes else rep(1L, n_classes)
  names <- c(
    as.vector(outer(colnames(x), classes, function(term, k) {
      sprintf("coefficient.%s.class_%d", term, k)
    })),
    if (ncol(common)) sprintf("coefficient.%s", colnames(common)),
    if (varying) sprintf("log_sd.class_%d", classes) else "log_sd")
  residual <- function(par, shift) {
    shared <- offset + (shift %||% 0) +
      if (ncol(common)) drop(common %*% par[common_index]) else 0
    y - shared - x %*% matrix(par[beta_index], p)
  }
  layout <- data.frame(
    block = rep(c("coefficient", "log_sd"), c(p * n_classes + ncol(common), n_sd)),
    class = c(rep(classes, each = p), rep(NA_integer_, ncol(common)),
              if (varying) classes else NA_integer_),
    term = c(rep(colnames(x), n_classes), colnames(common), rep("(residual)", n_sd)))
  list(
    kind = "regression", names = names, shifted = TRUE, layout = layout,
    varying = varying,
    lower = c(rep(-Inf, p * n_classes + ncol(common)), rep(log(min_variance) / 2, n_sd)),
    beta_index = beta_index, common_index = common_index, sd_index = sd_index,
    terms = colnames(x), common_terms = colnames(common), residual = residual,
    log_density = function(par, shift = NULL) {
      spread <- exp(par[sd_index])
      z <- sweep(residual(par, shift), 2L, spread, `/`)
      sweep(-z^2 / 2, 2L, log(spread) + log(2 * pi) / 2)
    },
    scores = function(par, weight, shift = NULL) {
      spread <- exp(par[sd_index])
      z <- sweep(residual(par, shift), 2L, spread, `/`)
      slope <- weight * sweep(z, 2L, spread, `/`)
      betas <- do.call(cbind, lapply(classes, function(k) x * slope[, k]))
      shared <- if (ncol(common)) common * rowSums(slope)
      spreads <- weight * (z^2 - 1)
      cbind(betas, shared, if (varying) spreads else rowSums(spreads))
    },
    shift_derivatives = function(par, shift) {
      spread <- exp(par[sd_index])
      r <- residual(par, shift)
      list(first = sweep(r, 2L, spread^2, `/`),
           second = matrix(-1 / spread^2, n_units, n_classes, byrow = TRUE))
    })
}

# ---------------------------------------------------------------------------
# Specification and parameters

#' The specification of a cluster random-effect mixture
#'
#' @param blocks A list of measurement blocks.
#' @param cluster Integer cluster index of each unit, 1 to the number of
#'   clusters, every cluster present.
#' @param n_classes,n_group_classes Numbers of classes and group classes.
#' @param covariates Units-by-terms membership covariates (no intercept).
#' @param factor_covariates Units-by-terms covariates of the random effect on
#'   the class logits, constant within clusters (no intercept).
#' @param random_membership Whether the class logits have a random effect.
#' @param random_intercept Whether the shifted block has a random intercept.
#' @param integration_points Quadrature points per random effect.
#' @param reference The class whose logit is zero.
#' @return The specification, with the positions of every parameter block in
#'   the packed vector (`index`), their `names` and `lower` bounds.
#' @noRd
.mlr_spec <- function(blocks, cluster, n_classes, n_group_classes = 1L,
                      covariates = NULL, factor_covariates = NULL,
                      random_membership = FALSE, random_intercept = FALSE,
                      integration_points = 15L, reference = 1L) {
  n_units <- length(cluster)
  n_clusters <- max(cluster)
  covariates <- covariates %||% matrix(0, n_units, 0L)
  factor_covariates <- factor_covariates %||% matrix(0, n_units, 0L)
  shifted <- which(vapply(blocks, function(block) isTRUE(block$shifted), logical(1)))
  stopifnot(
    "every cluster must have a unit" =
      identical(sort(unique(cluster)), seq_len(n_clusters)),
    "a random membership effect needs two classes" =
      !random_membership || n_classes >= 2L,
    "a random intercept needs one block that takes it" =
      !random_intercept || length(shifted) == 1L,
    "the covariates of the random effect need the random effect" =
      random_membership || ncol(factor_covariates) == 0L,
    "`reference` must be a class" = reference %in% seq_len(n_classes))
  free <- setdiff(seq_len(n_classes), reference)
  n_free <- length(free)
  groups <- seq_len(n_group_classes)
  sizes <- c(group = n_group_classes - 1L, intercepts = n_group_classes * n_free,
             slopes = ncol(covariates) * n_free,
             loadings = if (random_membership) n_free else 0L,
             factor_slopes = ncol(factor_covariates),
             tau = as.integer(random_intercept),
             vapply(blocks, function(block) length(block$names), integer(1)))
  ends <- cumsum(sizes)
  positions <- Map(function(end, size) seq_len(size) + end - size, ends, sizes)
  index <- positions[1:6]
  names(index) <- names(sizes)[1:6]
  index$blocks <- unname(positions[-(1:6)])
  group_tag <- function(g) {
    if (n_group_classes > 1L) sprintf(".group_class_%d", g) else rep("", length(g))
  }
  names <- c(
    if (n_group_classes > 1L) sprintf("group.(Intercept).group_class_%d", groups[-1L]),
    as.vector(outer(groups, free, function(g, k) {
      sprintf("membership.(Intercept).class_%d%s", k, group_tag(g))
    })),
    as.vector(outer(colnames(covariates), free, function(term, k) {
      sprintf("membership.%s.class_%d", term, k)
    })),
    if (random_membership) sprintf("random.membership.class_%d", free),
    sprintf("random.membership.%s", colnames(factor_covariates)),
    if (random_intercept) "random.intercept",
    unlist(lapply(blocks, `[[`, "names")))
  n_random <- as.integer(random_membership) + as.integer(random_intercept)
  list(blocks = blocks, cluster = cluster, n_units = n_units, n_clusters = n_clusters,
       n_classes = as.integer(n_classes), n_group_classes = as.integer(n_group_classes),
       covariates = covariates, factor_covariates = factor_covariates,
       random_membership = random_membership, random_intercept = random_intercept,
       n_random = n_random, shifted = if (length(shifted)) shifted else NA_integer_,
       reference = as.integer(reference), free = free, index = index, names = names,
       lower = c(rep(-Inf, ends[[6L]]), unlist(lapply(blocks, `[[`, "lower"))),
       integration_points = as.integer(integration_points),
       rule = if (n_random > 0L) .agh_rule(integration_points, n_random, prune = 1e-12))
}

#' The parameter blocks of a packed vector
#' @param spec Result of `.mlr_spec()`.
#' @param theta The packed vector.
#' @return A list: `log_group` (log group-class probabilities), `intercepts`
#'   (group classes by classes), `slopes` (terms by classes), `loadings` (one
#'   per class), `factor_slopes`, `tau` and `blocks`.
#' @noRd
.mlr_unpack <- function(spec, theta) {
  index <- spec$index
  group <- c(0, theta[index$group])
  intercepts <- matrix(0, spec$n_group_classes, spec$n_classes)
  intercepts[, spec$free] <- theta[index$intercepts]
  slopes <- matrix(0, ncol(spec$covariates), spec$n_classes)
  slopes[, spec$free] <- theta[index$slopes]
  loadings <- rep(0, spec$n_classes)
  loadings[spec$free] <- if (spec$random_membership) theta[index$loadings] else 0
  list(log_group = group - .latents_log_sum_exp(matrix(group, 1L)),
       intercepts = intercepts, slopes = slopes, loadings = loadings,
       factor_slopes = theta[index$factor_slopes],
       tau = if (spec$random_intercept) theta[[index$tau]] else 0,
       blocks = lapply(index$blocks, function(positions) theta[positions]))
}

#' What an evaluation computes once per parameter vector
#' @param spec,parts The specification and the unpacked parameters.
#' @return A list with `fixed` (the units' covariate part of the logits),
#'   `factor_mean` (the random effect's mean, per unit) and `base` (the log
#'   density of the blocks that carry no random effect, units by classes).
#' @noRd
.mlr_context <- function(spec, parts) {
  n <- spec$n_units
  zero <- matrix(0, n, spec$n_classes)
  plain <- setdiff(seq_along(spec$blocks),
                   if (spec$random_intercept) spec$shifted else integer())
  list(fixed = if (ncol(spec$covariates)) spec$covariates %*% parts$slopes else zero,
       factor_mean = if (ncol(spec$factor_covariates)) {
         drop(spec$factor_covariates %*% parts$factor_slopes)
       } else rep(0, n),
       base = Reduce(`+`, lapply(plain, function(b) {
         spec$blocks[[b]]$log_density(parts$blocks[[b]])
       }), zero))
}

#' The units' class probabilities and densities at one value of the effects
#'
#' @param spec,parts,context The specification, parameters and context.
#' @param g The group class.
#' @param effects A list with `membership` and `intercept`: each unit's
#'   cluster's standard normal effect, or `NULL` for an effect the model
#'   does not have.
#' @return A list with `log_prior` and `joint` (units by classes), `marginal`
#'   (log sum_k pi f, per unit), `factor` (the random effect on the logits
#'   with its mean) and `shift` (tau u_y).
#' @noRd
.mlr_units <- function(spec, parts, context, g, effects) {
  factor <- if (spec$random_membership) effects$membership + context$factor_mean
  eta <- context$fixed + rep(parts$intercepts[g, ], each = spec$n_units)
  if (spec$random_membership) eta <- eta + outer(factor, parts$loadings)
  log_prior <- eta - .latents_log_sum_exp(eta)
  shift <- if (spec$random_intercept) parts$tau * effects$intercept
  log_density <- if (spec$random_intercept) {
    context$base + spec$blocks[[spec$shifted]]$log_density(
      parts$blocks[[spec$shifted]], shift)
  } else context$base
  joint <- log_prior + log_density
  list(log_prior = log_prior, joint = joint, marginal = .latents_log_sum_exp(joint),
       factor = factor, shift = shift)
}

#' Rows of the cluster-and-group-class units that belong to group class g
#' @noRd
.mlr_rows <- function(spec, g) (g - 1L) * spec$n_clusters + seq_len(spec$n_clusters)

#' The effects of every unit from a matrix of cluster effects
#' @param spec The specification.
#' @param u Clusters-by-effects matrix, or a list of one vector per effect.
#' @return The `effects` list of `.mlr_units()`.
#' @noRd
.mlr_effects <- function(spec, u) {
  column <- function(a) if (is.list(u)) u[[a]] else u[, a]
  list(membership = if (spec$random_membership) column(1L)[spec$cluster],
       intercept = if (spec$random_intercept) column(spec$n_random)[spec$cluster])
}

#' Sum the rows of a vector or matrix within clusters
#' @noRd
.mlr_cluster_sum <- function(spec, values) {
  unname(rowsum(values, spec$cluster, reorder = TRUE))
}

# ---------------------------------------------------------------------------
# Quadrature

#' Derivatives of the clusters' log likelihoods in the random effects
#'
#' With p_ik the unit's class posterior at u, A_a the derivative of
#' log pi_ik + log f_ik in effect a and B_a its second derivative, the
#' unit's log marginal has gradient g_a = sum_k p_ik A_a and Hessian
#' sum_k p_ik (B_ab + A_a A_b) - g_a g_b. On the logits A = lambda_k -
#' sum_k' pi_ik' lambda_k' and B = -Var_pi(lambda); on the outcome
#' A = tau d log f / d shift and B = tau^2 d2 log f / d shift^2. The
#' fallback curvature, -sum_k p_ik B, is positive semidefinite where the
#' exact one may not be (a mixture's posterior need not be log-concave).
#' @param spec,parts,context The specification, parameters and context.
#' @return A function of the units-by-effects matrix for `.agh_mode()`; its
#'   units are the clusters of group class 1, then those of group class 2, ...
#' @noRd
.mlr_derivatives <- function(spec, parts, context) {
  q <- spec$n_random
  pairs <- expand.grid(a = seq_len(q), b = seq_len(q))
  one_group <- function(g, u) {
    effects <- .mlr_effects(spec, u)
    at <- .mlr_units(spec, parts, context, g, effects)
    posterior <- exp(at$joint - at$marginal)
    first <- list()
    second <- list()
    if (spec$random_membership) {
      prior <- exp(at$log_prior)
      mean_loading <- drop(prior %*% parts$loadings)
      first[[1L]] <- outer(-mean_loading, parts$loadings, `+`)
      spread <- drop(prior %*% parts$loadings^2) - mean_loading^2
      second[[1L]] <- matrix(-spread, spec$n_units, spec$n_classes)
    }
    if (spec$random_intercept) {
      slope <- spec$blocks[[spec$shifted]]$shift_derivatives(
        parts$blocks[[spec$shifted]], at$shift)
      first[[q]] <- parts$tau * slope$first
      second[[q]] <- parts$tau^2 * slope$second
    }
    gradient <- vapply(first, function(a) rowSums(posterior * a), numeric(spec$n_units)) |>
      matrix(nrow = spec$n_units)
    hessian <- vapply(seq_len(nrow(pairs)), function(r) {
      a <- pairs$a[r]
      b <- pairs$b[r]
      curvature <- if (a == b) second[[a]] else 0
      rowSums(posterior * (curvature + first[[a]] * first[[b]])) - gradient[, a] * gradient[, b]
    }, numeric(spec$n_units)) |> matrix(nrow = spec$n_units)
    expected <- vapply(seq_len(nrow(pairs)), function(r) {
      if (pairs$a[r] == pairs$b[r]) -rowSums(posterior * second[[pairs$a[r]]]) else
        rep(0, spec$n_units)
    }, numeric(spec$n_units)) |> matrix(nrow = spec$n_units)
    list(value = drop(.mlr_cluster_sum(spec, at$marginal)),
         gradient = .mlr_cluster_sum(spec, gradient),
         information = -.mlr_cluster_sum(spec, hessian),
         fallback = .mlr_cluster_sum(spec, expected))
  }
  function(u) {
    found <- lapply(seq_len(spec$n_group_classes), function(g) {
      one_group(g, u[.mlr_rows(spec, g), , drop = FALSE])
    })
    bind <- function(field) do.call(rbind, lapply(found, `[[`, field))
    list(value = unlist(lapply(found, `[[`, "value")), gradient = bind("gradient"),
         information = bind("information"), fallback = bind("fallback"))
  }
}

#' Place every cluster's nodes in every group class
#' @param spec The specification.
#' @param theta The packed vector.
#' @param start Starting modes (the `mode` of an earlier call), or `NULL`.
#' @return The nodes of `.agh_nodes()` with `mode`, `unit_converged` and
#'   `converged`; without random effects, one node of weight one.
#' @noRd
.mlr_locate <- function(spec, theta, start = NULL) {
  n_rows <- spec$n_clusters * spec$n_group_classes
  if (spec$n_random == 0L) {
    return(list(u = list(), log_weight = matrix(0, n_rows, 1L), mode = NULL,
                unit_converged = rep(TRUE, n_rows), converged = TRUE))
  }
  parts <- .mlr_unpack(spec, theta)
  located <- .agh_mode(.mlr_derivatives(spec, parts, .mlr_context(spec, parts)),
                       start %||% matrix(0, n_rows, spec$n_random))
  c(.agh_nodes(located$mode, located$factor, spec$rule),
    located[c("mode", "unit_converged", "converged")])
}

#' The log likelihood, posteriors and scores at given nodes
#'
#' With rho_jgm the posterior weight of group class g and node m in cluster
#' j, the score of the cluster is the posterior mean of the complete-data
#' score (Fisher's identity). The derivative of a unit's log prior in the
#' logit of class k is p_ik - pi_ik =: d_ik, so the intercepts take d, the
#' slopes d z, the loadings d (u_c + w' b), the slopes of the random effect
#' (sum_k d_ik lambda_k) w, tau the unit's slope in the shift times u_y, and
#' each block its own score with weights rho p.
#' @param spec The specification.
#' @param theta The packed vector.
#' @param nodes Result of `.mlr_locate()`.
#' @param scores Whether to compute the scores and posteriors.
#' @return A list with `log_likelihood` and `cluster_log_likelihood`; with
#'   `scores`, also `scores` (clusters by parameters), `class_posterior`
#'   (units by classes), `group_posterior` (clusters by group classes),
#'   `joint_posterior` (per group class, units by classes: the unit's class
#'   and its cluster's group class together) and `random_mean` and
#'   `random_sd` (clusters by effects, in standard units).
#' @noRd
.mlr_evaluate <- function(spec, theta, nodes, scores = FALSE) {
  parts <- .mlr_unpack(spec, theta)
  context <- .mlr_context(spec, parts)
  n_groups <- spec$n_group_classes
  n_clusters <- spec$n_clusters
  n_nodes <- ncol(nodes$log_weight)
  groups <- seq_len(n_groups)
  at <- function(g, m) {
    rows <- .mlr_rows(spec, g)
    .mlr_units(spec, parts, context, g,
               .mlr_effects(spec, lapply(nodes$u, function(u) u[rows, m])))
  }
  conditional <- vapply(seq_len(n_nodes), function(m) {
    unlist(lapply(groups, function(g) .mlr_cluster_sum(spec, at(g, m)$marginal)))
  }, numeric(n_clusters * n_groups)) |> matrix(ncol = n_nodes)
  marginal <- .agh_marginal(conditional, nodes$log_weight)
  by_group <- matrix(marginal$log_likelihood, n_clusters, n_groups) +
    rep(parts$log_group, each = n_clusters)
  cluster_log_likelihood <- .latents_log_sum_exp(by_group)
  out <- list(log_likelihood = sum(cluster_log_likelihood),
              cluster_log_likelihood = cluster_log_likelihood)
  if (!scores) return(out)
  group_posterior <- exp(by_group - cluster_log_likelihood)
  zero <- matrix(0, spec$n_units, spec$n_classes)
  shifted <- if (spec$random_intercept) spec$blocks[[spec$shifted]]
  total <- list(by_group = rep(list(zero), n_groups), loading = zero,
                tau = rep(0, spec$n_units),
                shifted = if (!is.null(shifted)) {
                  matrix(0, spec$n_units, length(shifted$names))
                },
                moment = matrix(0, n_clusters, spec$n_random),
                square = matrix(0, n_clusters, spec$n_random),
                joint = rep(list(zero), n_groups))
  # A loop on purpose: each node's units-by-classes weights are added to the
  # running totals and dropped; mapping over the nodes would hold all of
  # them (group classes x nodes x units x classes) before summing.
  for (g in groups) {
    rows <- .mlr_rows(spec, g)
    for (m in seq_len(n_nodes)) {
      cell <- at(g, m)
      rho <- group_posterior[, g] * marginal$posterior[rows, m]
      weight <- rho[spec$cluster]
      posterior <- exp(cell$joint - cell$marginal)
      residual <- weight * (posterior - exp(cell$log_prior))
      total$by_group[[g]] <- total$by_group[[g]] + residual
      total$joint[[g]] <- total$joint[[g]] + weight * posterior
      if (spec$random_membership) total$loading <- total$loading + residual * cell$factor
      if (spec$random_intercept) {
        block_par <- parts$blocks[[spec$shifted]]
        slope <- shifted$shift_derivatives(block_par, cell$shift)$first
        total$tau <- total$tau + weight * rowSums(posterior * slope) *
          nodes$u[[spec$n_random]][rows, m][spec$cluster]
        total$shifted <- total$shifted +
          shifted$scores(block_par, weight * posterior, cell$shift)
      }
      if (spec$n_random > 0L) {
        value <- vapply(nodes$u, function(u) u[rows, m], numeric(n_clusters)) |>
          matrix(nrow = n_clusters)
        total$moment <- total$moment + rho * value
        total$square <- total$square + rho * value^2
      }
    }
  }
  residual <- Reduce(`+`, total$by_group)
  class_posterior <- Reduce(`+`, total$joint)
  free <- spec$free
  unit_scores <- cbind(
    # Intercepts: group classes within each free class, as the index is.
    do.call(cbind, lapply(free, function(k) {
      vapply(total$by_group, function(d) d[, k], numeric(spec$n_units))
    })),
    do.call(cbind, lapply(free, function(k) spec$covariates * residual[, k])),
    if (spec$random_membership) total$loading[, free, drop = FALSE],
    spec$factor_covariates * drop(residual %*% parts$loadings),
    if (spec$random_intercept) total$tau,
    do.call(cbind, lapply(seq_along(spec$blocks), function(b) {
      if (spec$random_intercept && b == spec$shifted) return(total$shifted)
      spec$blocks[[b]]$scores(parts$blocks[[b]], class_posterior)
    })))
  cluster_scores <- cbind(
    if (n_groups > 1L) {
      group_posterior[, -1L, drop = FALSE] -
        rep(exp(parts$log_group)[-1L], each = n_clusters)
    },
    .mlr_cluster_sum(spec, unit_scores))
  colnames(cluster_scores) <- spec$names
  c(out, list(scores = cluster_scores, class_posterior = class_posterior,
              group_posterior = group_posterior, joint_posterior = total$joint,
              random_mean = total$moment,
              random_sd = sqrt(pmax(total$square - total$moment^2, 0))))
}

#' The adaptive log likelihood as a function of the packed vector
#'
#' At every vector the nodes are placed afresh at the clusters' posterior
#' modes there; the modes of the last finite evaluation start the next
#' search. The contract of `.gi_adaptive()`, so `.gi_stationarity()` and the
#' differenced gradient and curvature of R/growth-integrated.R apply.
#' @param spec The specification.
#' @param modes Starting modes, or `NULL`.
#' @return A function of the packed vector and `scores`, returning
#'   `.mlr_evaluate()`'s list with the `nodes`, or `NULL` where the
#'   likelihood is not finite.
#' @noRd
.mlr_adaptive <- function(spec, modes = NULL) {
  warm <- new.env()
  warm$modes <- modes
  function(theta, scores = FALSE) {
    result <- tryCatch({
      nodes <- .mlr_locate(spec, theta, start = warm$modes)
      c(.mlr_evaluate(spec, theta, nodes, scores = scores), list(nodes = nodes))
    }, latents_vanished_density = function(condition) NULL)
    if (is.null(result) || !is.finite(result$log_likelihood) ||
        (scores && any(!is.finite(result$scores)))) return(NULL)
    warm$modes <- result$nodes$mode
    result
  }
}

# ---------------------------------------------------------------------------
# Estimation

#' Maximize the adaptive log likelihood from one starting vector
#'
#' As `.gi_maximize()`: quasi-Newton (L-BFGS-B) on the adaptive log
#' likelihood with the score at the placed nodes as its gradient, judged by
#' the gain a Newton step would still make with the differenced gradient and
#' curvature of the adaptive log likelihood itself (`.gi_stationarity()`),
#' and continued by up to ten such Newton steps while the gain exceeds `tol`
#' per unit.
#' @param spec The specification.
#' @param theta Starting vector.
#' @param tol Convergence tolerance per unit.
#' @param max_iter Maximum quasi-Newton iterations.
#' @param polish Whether to judge and polish the result; `FALSE` for a
#'   screened start, which is then not converged.
#' @return A list with `theta`, `log_likelihood`, `converged`, `gain`,
#'   `modes` and `modes_unconverged`.
#' @noRd
.mlr_maximize <- function(spec, theta, tol, max_iter = 500L, polish = TRUE) {
  scale <- spec$n_units
  lower <- spec$lower
  parscale <- rep(1, length(theta))
  theta <- pmax(theta, lower)
  adaptive <- .mlr_adaptive(spec)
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
  if (is.null(adaptive(theta))) {
    stop(errorCondition("The likelihood is not finite at the starting values.",
                        class = "latents_vanished_density", call = NULL))
  }
  finish <- .latents_quasi_newton(theta, lower, function(v) evaluate(v)$value,
                                  function(v) evaluate(v)$gradient, tol, control,
                                  scale = scale, parscale = parscale)
  theta <- finish$par
  if (!polish) {
    final <- adaptive(theta)
    return(list(theta = theta, log_likelihood = final$log_likelihood, converged = FALSE,
                gain = NA_real_, modes = final$nodes$mode,
                modes_unconverged = sum(!final$nodes$unit_converged)))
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
  modes_unconverged <- sum(!final$nodes$unit_converged)
  list(theta = theta, log_likelihood = final$log_likelihood,
       converged = state$gain <= threshold && modes_unconverged == 0L,
       gain = state$gain, modes = final$nodes$mode,
       modes_unconverged = modes_unconverged)
}

#' The random-effect coordinates of a packed vector
#' @param spec The specification.
#' @return Their positions: the loadings and tau.
#' @noRd
.mlr_random_positions <- function(spec) c(spec$index$loadings, spec$index$tau)

#' Starting vectors around the model without random effects
#'
#' The first start is the maximum of the model without random effects with
#' every random effect's standard deviation at `spread`; the others move
#' every coordinate by normal noise (a tenth of a unit, the random effects'
#' standard deviations drawn afresh with either sign, so loadings of
#' opposite signs are tried).
#' @param spec The specification.
#' @param base The packed vector of the model without random effects, the
#'   random-effect coordinates at zero.
#' @param spread One starting standard deviation per random-effect
#'   coordinate.
#' @param n_starts Number of perturbed starts.
#' @return A list of packed vectors, the first unperturbed.
#' @noRd
.mlr_starts <- function(spec, base, spread, n_starts) {
  random <- .mlr_random_positions(spec)
  first <- base
  first[random] <- spread
  c(list(first), lapply(seq_len(n_starts), function(start) {
    moved <- base + stats::rnorm(length(base), sd = 0.1)
    moved[random] <- spread * stats::rnorm(length(random), sd = 1.5)
    pmax(moved, spec$lower)
  }))
}

#' Fit a cluster random-effect mixture from several starts
#'
#' Every start runs `screen_iter` quasi-Newton iterations; the first start
#' and the best others (a quarter of them, at least two) are then run to
#' convergence. The reported start is the highest log likelihood among the
#' converged ones (among all when none converged).
#' @param spec The specification.
#' @param starts A list of starting vectors.
#' @param tol,max_iter Convergence tolerance per unit and iteration limit.
#' @param screen_iter Iterations of the screening run.
#' @return A list with `theta`, `log_likelihood`, `converged`, `gain`,
#'   `modes`, `starts` (one row per start) and `n_best_replicated`.
#' @noRd
.mlr_search <- function(spec, starts, tol, max_iter, screen_iter = 20L) {
  attempt <- function(theta, polish, iterations) {
    tryCatch(.mlr_maximize(spec, theta, tol, iterations, polish = polish),
             latents_vanished_density = function(condition) NULL)
  }
  n <- length(starts)
  screened <- if (n > 1L) lapply(starts[-1L], attempt, polish = FALSE,
                                 iterations = screen_iter) else list()
  value <- vapply(screened, function(run) run$log_likelihood %||% -Inf, numeric(1))
  n_kept <- min(length(screened), max(2L, ceiling(length(screened) / 4)))
  kept <- order(-value)[seq_len(n_kept)]
  kept <- kept[is.finite(value[kept])]
  finished <- c(list(attempt(starts[[1L]], TRUE, max_iter)),
                lapply(screened[kept], function(run) attempt(run$theta, TRUE, max_iter)))
  origin <- c(1L, kept + 1L)
  final <- vapply(finished, function(run) run$log_likelihood %||% -Inf, numeric(1))
  done <- vapply(finished, function(run) isTRUE(run$converged), logical(1))
  if (!any(is.finite(final))) {
    stop(errorCondition("No start gave a finite likelihood.",
                        class = "latents_no_converge", call = NULL))
  }
  eligible <- if (any(done)) done else is.finite(final)
  best <- which(eligible)[which.max(final[eligible])]
  tolerance <- 1e-6 * spec$n_units
  table <- data.frame(
    start = seq_len(n), stage = "screened",
    log_likelihood = c(NA_real_, value), converged = FALSE, selected = FALSE)
  table$stage[origin] <- "finished"
  table$log_likelihood[origin] <- final
  table$converged[origin] <- done
  table$selected[origin[best]] <- TRUE
  c(finished[[best]],
    list(starts = table,
         n_best_replicated = sum(is.finite(final) & final >= final[best] - tolerance),
         replication_tolerance = tolerance))
}

#' Assemble the fit at the chosen vector: posteriors, accuracy, boundary
#'
#' The integration's accuracy is the change of the log likelihood under a
#' rule with four more points per random effect, the nodes placed afresh
#' (as R/growth-integrated.R). A model whose random effects have no spread
#' (every loading, or tau, within 1e-3 of zero) is at the boundary of its
#' variance: those coordinates are held and have no standard error.
#' @param spec The specification.
#' @param found Result of `.mlr_search()`.
#' @param scale The size below which each random-effect coordinate counts as
#'   zero, in order of `.mlr_random_positions()`.
#' @return The fit's engine fields.
#' @noRd
.mlr_assemble <- function(spec, found, scale) {
  theta <- stats::setNames(found$theta, spec$names)
  # One sign per effect: the first free loading, and tau, are not negative.
  if (spec$random_membership) {
    positions <- spec$index$loadings
    lead <- theta[[positions[which.max(abs(theta[positions]))]]]
    if (lead < 0) {
      theta[positions] <- -theta[positions]
      theta[spec$index$factor_slopes] <- -theta[spec$index$factor_slopes]
      found$modes[, 1L] <- -found$modes[, 1L]
    }
  }
  if (spec$random_intercept && theta[[spec$index$tau]] < 0) {
    theta[spec$index$tau] <- -theta[[spec$index$tau]]
    found$modes[, spec$n_random] <- -found$modes[, spec$n_random]
  }
  nodes <- .mlr_locate(spec, theta, start = found$modes)
  evaluation <- .mlr_evaluate(spec, theta, nodes, scores = TRUE)
  quadrature_change <- 0
  if (spec$n_random > 0L) {
    finer <- spec
    finer$rule <- .agh_rule(spec$integration_points + 4L, spec$n_random, prune = 1e-12)
    check <- .mlr_evaluate(finer, theta, .mlr_locate(finer, theta, start = nodes$mode))
    quadrature_change <- check$log_likelihood - evaluation$log_likelihood
    if (abs(quadrature_change) > .gi_quadrature_tolerance()) {
      warning(warningCondition(sprintf(paste(
        "%d quadrature points per random effect are too few here: %d points",
        "change the log likelihood at the estimates by %.3g, so the estimates",
        "are those of the rule more than of the model. Raise `integration_points`."),
        spec$integration_points, spec$integration_points + 4L, quadrature_change),
        class = "latents_quadrature_inaccurate", call = NULL))
    }
  }
  held <- character()
  if (spec$random_membership &&
      all(abs(theta[spec$index$loadings]) < scale[seq_along(spec$index$loadings)])) {
    held <- c(held, spec$names[c(spec$index$loadings, spec$index$factor_slopes)])
  }
  if (spec$random_intercept && abs(theta[[spec$index$tau]]) < scale[[length(scale)]]) {
    held <- c(held, spec$names[spec$index$tau])
  }
  floor <- spec$names[is.finite(spec$lower) & theta <= spec$lower + 1e-6]
  if (length(held) || length(floor)) {
    warning(warningCondition(sprintf(paste(
      "%s: a boundary fit. A random effect without spread has a variance of",
      "zero, on the boundary of its range; these parameters have no standard",
      "error, and a likelihood-ratio test of the variance is not chi-square."),
      paste(c(if (length(held)) sprintf("%s %s zero", paste(held, collapse = ", "),
                                        if (length(held) == 1L) "is" else "are"),
              if (length(floor)) sprintf("%s %s on a lower bound",
                                         paste(floor, collapse = ", "),
                                         if (length(floor) == 1L) "is" else "are")),
            collapse = "; ")),
      class = "latents_random_boundary", call = NULL))
  }
  modes_unconverged <- sum(!nodes$unit_converged)
  c(evaluation, list(
    spec = spec, theta = theta, nodes = nodes, n_parameters = length(theta),
    converged = isTRUE(found$converged) && modes_unconverged == 0L, gain = found$gain,
    modes_unconverged = modes_unconverged, held = c(held, floor),
    boundary = length(held) + length(floor) > 0L, starts = found$starts,
    n_best_replicated = found$n_best_replicated,
    replication_tolerance = found$replication_tolerance,
    quadrature_change = quadrature_change))
}

#' Observed information of a cluster random-effect mixture
#'
#' Minus the Jacobian of the score of the adaptive log likelihood by central
#' differences (the nodes re-placed at every differenced point, so the
#' dependence of the score on where the nodes sit is in it), each
#' coordinate's step a thousandth of its standard-error scale.
#' @param fit The assembled fit.
#' @return The information matrix of every coordinate, named.
#' @noRd
.mlr_information <- function(fit) {
  theta <- fit$theta
  adaptive <- .mlr_adaptive(fit$spec, fit$nodes$mode)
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

#' Covariance of the estimates of a cluster random-effect mixture
#'
#' `"observed"` is the inverse observed information; `"robust"` the sandwich
#' with the clusters' scores and the factor G / (G - 1), the clusters being
#' the independent units; `"opg"` the inverse cross-product of the clusters'
#' scores. Held coordinates (a random effect without spread, a variance on
#' its floor) have no variance.
#' @param fit The assembled fit, with `information`.
#' @param type `"observed"`, `"robust"` or `"opg"`.
#' @return A named covariance matrix, `NA` in held coordinates.
#' @noRd
.mlr_covariance <- function(fit, type = c("observed", "robust", "opg")) {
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
