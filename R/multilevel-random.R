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
    # The logits of a class and indicator one of whose category
    # probabilities is below `smallest`: a logit against the first category
    # runs off when its own category or the first empties.
    extreme = function(par, smallest, posterior = NULL) {
      unlist(lapply(log_probabilities(par), function(table) {
        empty <- table < log(smallest)
        as.vector(empty[, -1L, drop = FALSE] | empty[, 1L])
      }))
    },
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
    # The mean of every unit in every class (units by classes): simulate().
    mean = function(par, shift = NULL) y - residual(par, shift),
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

#' A trajectory: the repeated measures of one outcome per unit
#'
#' The unit is a person with several rows; its density in class k is the
#' product over its rows of the class's regression of the outcome on time,
#' without random effects within the class (a latent class growth model).
#' The regression is the single-outcome engine's, of any of its families
#' without random effects: its packed coefficients, thresholds and scale
#' parameters are the block's.
#' @param outcome The engine's specification of the outcome on its rows, with
#'   `unit_index` (the unit of each row, every unit present) and the classes
#'   of the mixture (as `.mvr_spec()` builds an outcome).
#' @param template A parameter list of the outcome with the right shapes.
#' @return A block; `unpack(par)` gives the outcome's parameter list and
#'   `extreme(par, smallest, posterior)` the coordinates without a finite
#'   maximum at the units-by-classes posteriors `posterior`.
#' @noRd
.mlr_block_trajectory <- function(outcome, template) {
  full <- .mixture_pack(outcome, template)
  own <- .mvr_own(outcome, names(full))
  names <- names(full)[own]
  n_classes <- outcome$n_classes
  unpack <- function(par) {
    full[own] <- par
    .mixture_unpack(outcome, full, template)
  }
  lower <- rep(-Inf, length(names))
  lower[startsWith(names, "log_sigma.")] <- 0.5 * log(outcome$min_variance)
  lower[startsWith(names, "log_dispersion.")] <- log(.latents_min_dispersion)
  classed <- grepl("^[a-z_]+\\.class_[0-9]+(\\.|$)", names)
  of_class <- rep(NA_integer_, length(names))
  of_class[classed] <- as.integer(sub("^[a-z_]+\\.class_([0-9]+).*$", "\\1", names[classed]))
  rest <- sub("^[a-z_]+\\.(class_[0-9]+|common|all)\\.?", "", names)
  kind <- sub("\\..*$", "", names)
  layout <- data.frame(
    block = ifelse(kind == "coefficient", "coefficient",
                   ifelse(kind %in% c("threshold", "log_threshold_gap"), "threshold", kind)),
    class = of_class,
    term = ifelse(kind == "log_threshold_gap", paste0("log_gap:", rest),
                  ifelse(nzchar(rest), rest, "(residual)")))
  no_prior <- matrix(0, outcome$n, n_classes)
  located <- kind %in% c("threshold", "log_threshold_gap") |
    (kind == "coefficient" & rest == "(Intercept)")
  list(
    kind = "trajectory", names = paste0("trajectory.", names), shifted = FALSE,
    layout = layout, lower = lower, family = outcome$family, outcome = outcome,
    unpack = unpack,
    # The coordinates of a class in which the outcome separates, as the
    # several-outcome route finds it (`.mvr_separated_classes()`): a category
    # empty in the class (a binary class of one value, an ordinal category
    # never taken, a class of zero counts) or a linear predictor beyond the
    # bound (separation along time). Its coefficients and thresholds. A
    # class without an intercept or thresholds of its own (the reference
    # class under shared thresholds) empties a category through the shared
    # thresholds, against which every class's intercept is measured: those
    # are held with it.
    extreme = function(par, smallest, posterior) {
      empty <- .mvr_separated_classes(outcome, unpack(par), posterior)
      held <- of_class %in% which(empty) & kind %in% c("coefficient", "threshold",
                                                       "log_threshold_gap")
      anchored <- vapply(which(empty), function(k) any(located & of_class %in% k),
                         logical(1))
      if (!all(anchored)) held <- held | located
      held
    },
    log_density = function(par, shift = NULL) {
      unname(rowsum(.mixture_log_density(outcome, unpack(par)), outcome$unit_index,
                    reorder = TRUE))
    },
    scores = function(par, weight, shift = NULL) {
      rows <- .mixture_unit_scores(
        outcome, unpack(par),
        list(tau = weight[outcome$unit_index, , drop = FALSE], log_prior = no_prior))
      unname(rowsum(rows[, own, drop = FALSE], outcome$unit_index, reorder = TRUE))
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
       rule = if (n_random > 0L) .agh_rule(integration_points, n_random))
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
#'
#' The rule of a cluster is centred at the mode its Newton search reaches. A
#' specification marked `multimodal` (`.mlr_mode_check()` decides) is
#' integrated over every mode instead (`.mlr_locate_modes()`).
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
  if (isTRUE(spec$multimodal)) return(.mlr_locate_modes(spec, theta, start))
  parts <- .mlr_unpack(spec, theta)
  located <- .agh_mode(.mlr_derivatives(spec, parts, .mlr_context(spec, parts)),
                       start %||% matrix(0, n_rows, spec$n_random))
  c(.agh_nodes(located$mode, located$factor, spec$rule),
    located[c("mode", "unit_converged", "converged")])
}

# ---------------------------------------------------------------------------
# Integrands with more than one mode
#
# A cluster's integrand is a product over its units of mixtures over the
# classes. With a random intercept each class configuration of the units
# contributes a normal component in u_y, Delta tau / (sigma sqrt(sigma^2 +
# n tau^2)) posterior standard deviations from its neighbour (Delta the
# distance of two class means): small clusters with well separated classes
# (dyads, twins) have several modes many standard deviations apart, and a
# rule centred on one of them misses the others whatever its number of
# points. Such an integrand is integrated with the mixture of the normal
# approximations at its modes as the proposal,
#
#   q(u) = sum_s alpha_s N(u; m_s, C_s C_s'),  alpha_s ~ exp(h(m_s)) |C_s|,
#   L    = sum_s alpha_s integral N(u; m_s, C_s C_s') [exp(h(u)) / q(u)] du,
#
# each term by the Gauss-Hermite rule at its own mode. With one mode this is
# the adaptive rule; where the integrand is the mixture itself (one unit,
# equal variances) the bracket is constant and the rule exact. The modes are
# found from a scan of h over a fixed grid of the standard normal effects,
# independent of where an earlier search ended.

#' The grid of a scan for modes
#'
#' Per effect, equally spaced points over [-6, 6]. The curvature of h is at
#' most 1 + n kappa (kappa the largest curvature one unit adds: a quarter of
#' the squared range of the loadings for the class logits, tau^2 over the
#' smallest residual variance for the outcome), so no mode is narrower than
#' s = (1 + n kappa)^(-1/2); a spacing of 2 s leaves h at the grid point
#' nearest a mode within 1/2 of its peak. The points per effect are capped
#' (81 with one effect, 25 with two), where a scan is coarser than that.
#' @param spec,parts The specification and the unpacked parameters.
#' @return A matrix of grid points, one row per point and one column per
#'   effect, with the attribute `"points"` (the points per effect).
#' @noRd
.mlr_scan_grid <- function(spec, parts) {
  largest <- max(tabulate(spec$cluster, spec$n_clusters))
  kappa <- c(
    if (spec$random_membership) diff(range(parts$loadings))^2 / 4,
    if (spec$random_intercept) {
      block <- spec$blocks[[spec$shifted]]
      parts$tau^2 * max(-block$shift_derivatives(parts$blocks[[spec$shifted]], 0)$second)
    })
  narrowest <- 1 / sqrt(1 + largest * kappa)
  cap <- if (spec$n_random == 1L) 81L else 25L
  points <- pmin(cap, pmax(5L, as.integer(ceiling(6 / narrowest)) + 1L))
  axes <- lapply(points, function(m) seq(-6, 6, length.out = m))
  grid <- as.matrix(expand.grid(axes, KEEP.OUT.ATTRS = FALSE))
  dimnames(grid) <- NULL
  attr(grid, "points") <- points
  grid
}

#' Starting points of the mode searches of every cluster and group class
#'
#' h (the cluster's log likelihood given the effects, plus the log prior
#' density up to its constant) on the grid; the grid points no lower than
#' their neighbours and within 35 of the row's highest are the candidates,
#' the highest four kept.
#' @param spec,parts,context The specification, parameters and context.
#' @return A list of rows-by-effects matrices of starting values, best
#'   first, `NA` where a row has no such candidate; the rows are the clusters
#'   of group class 1, then of group class 2, ...
#' @noRd
.mlr_scan <- function(spec, parts, context) {
  grid <- .mlr_scan_grid(spec, parts)
  points <- attr(grid, "points")
  n_rows <- spec$n_clusters * spec$n_group_classes
  q <- spec$n_random
  surface <- vapply(seq_len(nrow(grid)), function(m) {
    u <- matrix(grid[m, ], spec$n_clusters, q, byrow = TRUE)
    effects <- .mlr_effects(spec, u)
    unlist(lapply(seq_len(spec$n_group_classes), function(g) {
      .mlr_cluster_sum(spec, .mlr_units(spec, parts, context, g, effects)$marginal)
    })) - sum(grid[m, ]^2) / 2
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

#' The log density of a normal with a batched Cholesky factor of its precision
#' @param u A list of one rows-by-nodes matrix per coordinate.
#' @param mode Rows-by-q means.
#' @param factor Rows-by-q^2 lower factors R, the precision being R R'.
#' @return Rows-by-nodes log densities.
#' @noRd
.mlr_log_normal <- function(u, mode, factor) {
  q <- ncol(mode)
  at <- function(a, b) a + (b - 1L) * q
  # (R' d)_a = sum_{b >= a} R_ba d_b.
  square <- Reduce(`+`, lapply(seq_len(q), function(a) {
    Reduce(`+`, lapply(seq.int(a, q), function(b) {
      factor[, at(b, a)] * (u[[b]] - mode[, b])
    }))^2
  }))
  rowSums(log(factor[, at(seq_len(q), seq_len(q)), drop = FALSE])) -
    q * log(2 * pi) / 2 - square / 2
}

#' How far points are from a mode, in the standard deviations of its rule
#' @param points Rows-by-q points.
#' @param search A mode search: `mode` and `factor` (R, the curvature R R').
#' @return One distance per row: the length of R'(point - mode).
#' @noRd
.mlr_mode_distance <- function(points, search) {
  q <- ncol(points)
  at <- function(a, b) a + (b - 1L) * q
  difference <- points - search$mode
  sqrt(Reduce(`+`, lapply(seq_len(q), function(a) {
    Reduce(`+`, lapply(seq.int(a, q), function(b) {
      search$factor[, at(b, a)] * difference[, b]
    }))^2
  })))
}

#' Place every cluster's nodes at every mode of its integrand
#'
#' The mode the Newton search reaches from `start` (or zero), and the modes
#' reached from the candidates of `.mlr_scan()`; a search that did not
#' converge, or ended within a thousandth of a standard deviation of an
#' earlier mode, adds nothing. A row with one mode has the adaptive rule's
#' nodes and weights exactly; a row with several has the nodes of every
#' mode's rule, weighted against the mixture of their normal approximations.
#' @inheritParams .mlr_locate
#' @return As `.mlr_locate()`, the nodes of the modes side by side (a mode a
#'   row does not have with weight zero), with `n_modes`, the modes of each
#'   row; `mode` is the first search's.
#' @noRd
.mlr_locate_modes <- function(spec, theta, start = NULL) {
  n_rows <- spec$n_clusters * spec$n_group_classes
  q <- spec$n_random
  parts <- .mlr_unpack(spec, theta)
  context <- .mlr_context(spec, parts)
  derivatives <- .mlr_derivatives(spec, parts, context)
  first <- .agh_mode(derivatives, start %||% matrix(0, n_rows, q))
  searches <- c(list(first), lapply(.mlr_scan(spec, parts, context), function(from) {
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
  log_weight <- placed[[1L]]$log_weight
  u <- placed[[1L]]$u
  if (length(searches) > 1L) {
    at <- function(a, b) a + (b - 1L) * q
    # Laplace's mass of each mode, as a share of the row's.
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
      own <- if (s == 1L) placed[[1L]]$log_weight else matrix(-Inf, n_rows, n_nodes)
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
        nodes
      }))
    })
  }
  list(u = u, log_weight = log_weight, mode = first$mode,
       unit_converged = first$unit_converged, converged = first$converged,
       n_modes = n_modes)
}

#' Whether the rule centred on one mode misses others
#'
#' The check does not depend on where the adaptive rule sits: the log
#' likelihood at `theta` under the rule over every mode found by the scan,
#' less its value under the rule centred on one mode.
#' @param spec The specification, not marked `multimodal`.
#' @param theta The packed vector.
#' @param single The log likelihood under the rule centred on one mode.
#' @param start The modes of that rule.
#' @return A list with `n_multimodal` (rows with more than one mode) and
#'   `change`.
#' @noRd
.mlr_mode_check <- function(spec, theta, single, start = NULL) {
  if (spec$n_random == 0L) return(list(n_multimodal = 0L, change = 0))
  spec$multimodal <- TRUE
  nodes <- .mlr_locate(spec, theta, start)
  n_multimodal <- sum(nodes$n_modes > 1L)
  list(n_multimodal = n_multimodal,
       change = if (n_multimodal == 0L) 0 else
         .mlr_evaluate(spec, theta, nodes)$log_likelihood - single)
}

#' The change in log likelihood at which one mode's rule is given up
#' @noRd
.mlr_mode_tolerance <- function() 1e-6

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
#'
#' The rule centred on one mode is checked against the rule over every mode
#' (`.mlr_mode_check()`) at the starting vector and where the search ends;
#' when they differ by more than `.mlr_mode_tolerance()` the search runs, or
#' runs again from where it ended, with the rule over every mode.
#' @param spec The specification.
#' @param theta Starting vector.
#' @param tol Convergence tolerance per unit.
#' @param max_iter Maximum quasi-Newton iterations.
#' @param polish Whether to judge and polish the result; `FALSE` for a
#'   screened start, which is then not converged.
#' @return A list with `theta`, `log_likelihood`, `converged`, `gain`,
#'   `modes`, `modes_unconverged` and `multimodal` (whether the rule over
#'   every mode was used).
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
  first <- adaptive(theta)
  if (is.null(first)) {
    stop(errorCondition("The likelihood is not finite at the starting values.",
                        class = "latents_vanished_density", call = NULL))
  }
  misses <- function(at) {
    !isTRUE(spec$multimodal) &&
      abs(.mlr_mode_check(spec, theta, at$log_likelihood, at$nodes$mode)$change) >
      .mlr_mode_tolerance()
  }
  if (misses(first)) {
    spec$multimodal <- TRUE
    adaptive <- .mlr_adaptive(spec)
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
    return(.mlr_maximize(spec, theta, tol, max_iter, polish))
  }
  modes_unconverged <- sum(!final$nodes$unit_converged)
  list(theta = theta, log_likelihood = final$log_likelihood,
       converged = state$gain <= threshold && modes_unconverged == 0L,
       gain = state$gain, modes = final$nodes$mode,
       modes_unconverged = modes_unconverged, multimodal = isTRUE(spec$multimodal))
}

#' The random-effect coordinates of a packed vector
#' @param spec The specification.
#' @return Their positions: the loadings and tau.
#' @noRd
.mlr_random_positions <- function(spec) c(spec$index$loadings, spec$index$tau)

#' Starting vectors of a cluster random-effect mixture
#'
#' Four kinds, in this order:
#' * `"baseline"`: the maximum of the model without random effects with every
#'   random effect's standard deviation at `spread`;
#' * `"perturbed"` (`n_starts` of them): every coordinate of it moved by
#'   normal noise (a tenth of a unit), the standard deviations drawn afresh
#'   with either sign, so loadings of opposite signs are tried;
#' * `"wide"` (half as many): noise of half a unit and standard deviations of
#'   two to several times `spread`, a start in which the clusters differ much;
#' * the `alternatives`, starting vectors of the entry point unperturbed and
#'   named by their kind (`"centred"`: the classes of the cluster-centred
#'   outcome, their separation between clusters given to the random
#'   intercept).
#' The first two kinds draw the random numbers they drew before the others
#' existed, which are drawn after them.
#' @param spec The specification.
#' @param base The packed vector of the model without random effects, the
#'   random-effect coordinates at zero.
#' @param spread One starting standard deviation per random-effect
#'   coordinate.
#' @param n_starts Number of perturbed starts.
#' @param alternatives A named list of further starting vectors.
#' @return A list with `theta` (the vectors) and `kind`.
#' @noRd
.mlr_starts <- function(spec, base, spread, n_starts, alternatives = list()) {
  random <- .mlr_random_positions(spec)
  first <- base
  first[random] <- spread
  perturbed <- lapply(seq_len(n_starts), function(start) {
    moved <- base + stats::rnorm(length(base), sd = 0.1)
    moved[random] <- spread * stats::rnorm(length(random), sd = 1.5)
    pmax(moved, spec$lower)
  })
  n_wide <- if (length(random)) as.integer(ceiling(n_starts / 2)) else 0L
  wide <- lapply(seq_len(n_wide), function(start) {
    moved <- base + stats::rnorm(length(base), sd = 0.5)
    size <- 2 + abs(stats::rnorm(length(random), sd = 1.5))
    moved[random] <- spread * size * sample(c(-1, 1), length(random), replace = TRUE)
    pmax(moved, spec$lower)
  })
  if (n_starts == 0L) alternatives <- list()
  list(theta = c(list(first), perturbed, wide, unname(alternatives)),
       kind = c("baseline", rep("perturbed", n_starts), rep("wide", n_wide),
                names(alternatives)))
}

#' Fit a cluster random-effect mixture from several starts
#'
#' Every perturbed and wide start runs `screen_iter` quasi-Newton iterations;
#' the baseline start, the best perturbed ones (a quarter of them, at least
#' two), the best wide ones (a quarter, at least one) and the alternatives
#' are then run to convergence. The reported start is chosen as in the other
#' fits (`.multilpa_select_start()`): `select_start = "likelihood"` takes the
#' highest log likelihood whether or not that start converged, `"converged"`
#' the highest among the converged ones. The choice is made among the
#' baseline and perturbed starts first; a start of another kind is reported
#' only when it ends higher by more than the replication tolerance
#' (`.mixture_pick_start()`).
#' @param spec The specification.
#' @param starts Result of `.mlr_starts()`.
#' @param tol,max_iter Convergence tolerance per unit and iteration limit.
#' @param select_start `"likelihood"` or `"converged"`.
#' @param screen_iter Iterations of the screening run.
#' @return The chosen start's list of `.mlr_maximize()` with `starts` (one
#'   row per start), `n_best_replicated` (the finished starts within the
#'   replication tolerance of the reported log likelihood, itself included),
#'   `replication_tolerance` and `passed_over` (the highest log likelihood
#'   among finished starts above the reported one, or `NA`).
#' @noRd
.mlr_search <- function(spec, starts, tol, max_iter, select_start = "likelihood",
                        screen_iter = 20L) {
  attempt <- function(theta, polish, iterations) {
    tryCatch(.mlr_maximize(spec, theta, tol, iterations, polish = polish),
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

#' The model whose random effect on the class logits has no residual spread
#'
#' eta = gamma + lambda_k (u + w'b) without u is a model without that random
#' effect whose logits have the slopes lambda_k b on the cluster covariates.
#' @param spec The specification, with covariates of the random effect.
#' @param theta The packed vector.
#' @return A list with the `spec` of that model and its `theta`.
#' @noRd
.mlr_without_residual <- function(spec, theta) {
  parts <- .mlr_unpack(spec, theta)
  terms <- colnames(spec$factor_covariates)
  reduced <- .mlr_spec(
    spec$blocks, spec$cluster, spec$n_classes, spec$n_group_classes,
    covariates = cbind(spec$covariates, spec$factor_covariates),
    random_membership = FALSE, random_intercept = spec$random_intercept,
    integration_points = spec$integration_points, reference = spec$reference)
  reduced$multimodal <- spec$multimodal
  moved <- stats::setNames(rep(0, length(reduced$names)), reduced$names)
  shared <- intersect(reduced$names, spec$names)
  moved[shared] <- theta[match(shared, spec$names)]
  products <- outer(parts$factor_slopes, parts$loadings[spec$free])
  moved[as.vector(outer(terms, spec$free, function(term, k) {
    sprintf("membership.%s.class_%d", term, k)
  }))] <- as.vector(products)
  list(spec = reduced, theta = moved)
}

#' Assemble the fit at the chosen vector: posteriors, accuracy, boundary
#'
#' The integration's accuracy is the change of the log likelihood under a
#' rule with four more points per random effect, the nodes placed afresh
#' (as R/growth-integrated.R). Both rules are whole product rules: a node of
#' an adaptive rule contributes w_m / phi(t_m) times the integrand, which is
#' not small where the Gauss-Hermite weight w_m is, so no node is dropped
#' (`.agh_rule()`, `prune`). Whether the rule covers every mode of the
#' clusters' integrands was settled by the search (`.mlr_maximize()`).
#'
#' A random effect is at the boundary of its variance when the log
#' likelihood with its standard deviations at zero, the other estimates as
#' they are, is within `threshold` of the maximum: the gain below which the
#' search stops, so a standard deviation the search could not tell from zero
#' is reported as zero whatever its size. Those coordinates are set to zero
#' and held, without a standard error. When the effect has covariates and it
#' is only its residual spread that the likelihood does not need (lambda
#' towards zero, b diverging, lambda b finite), lambda and b are not
#' identified and the fit is refused.
#' @param spec The specification.
#' @param found Result of `.mlr_search()`.
#' @param threshold The gain in log likelihood below which the search stops
#'   (`.gi_gain_tolerance()`).
#' @return The fit's engine fields.
#' @noRd
.mlr_assemble <- function(spec, found, threshold) {
  theta <- stats::setNames(found$theta, spec$names)
  spec$multimodal <- isTRUE(found$multimodal)
  # One sign per effect: the largest loading, and tau, are not negative.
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
  value <- function(spec, theta) {
    .mlr_evaluate(spec, theta, .mlr_locate(spec, theta))$log_likelihood
  }
  maximum <- .mlr_evaluate(spec, theta,
                           .mlr_locate(spec, theta, start = found$modes))$log_likelihood
  without <- function(positions) value(spec, replace(theta, positions, 0))
  held <- character()
  if (spec$random_membership) {
    positions <- c(spec$index$loadings, spec$index$factor_slopes)
    if (maximum - without(positions) <= threshold) {
      theta[positions] <- 0
      held <- c(held, spec$names[positions])
    } else if (length(spec$index$factor_slopes)) {
      reduced <- .mlr_without_residual(spec, theta)
      if (maximum - value(reduced$spec, reduced$theta) <= threshold) {
        stop(errorCondition(sprintf(paste(
          "The random effect on the class logits has no spread left beside its",
          "covariates (%s): its loadings go to zero and the covariates' slopes",
          "to infinity with their products finite (%s), so neither is",
          "identified. Without residual spread the covariates act on the",
          "logits directly: fit them as membership covariates of the model",
          "without `random_membership`."),
          paste(colnames(spec$factor_covariates), collapse = ", "),
          paste(sprintf("%.3g", outer(theta[spec$index$factor_slopes],
                                      theta[spec$index$loadings])), collapse = ", ")),
          class = "latents_not_identified", call = NULL))
      }
    }
  }
  if (spec$random_intercept && maximum - without(spec$index$tau) <= threshold) {
    theta[spec$index$tau] <- 0
    held <- c(held, spec$names[spec$index$tau])
  }
  nodes <- .mlr_locate(spec, theta, start = if (length(held) == 0L) found$modes)
  evaluation <- .mlr_evaluate(spec, theta, nodes, scores = TRUE)
  quadrature_change <- 0
  mode_change <- 0
  if (spec$n_random > 0L) {
    finer <- spec
    finer$rule <- .agh_rule(spec$integration_points + 4L, spec$n_random)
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
  # Clusters with more than one mode in some group class.
  n_multimodal <- length(unique(
    (which((nodes$n_modes %||% 1L) > 1L) - 1L) %% spec$n_clusters))
  if (spec$multimodal) {
    single <- spec
    single$multimodal <- FALSE
    mode_change <- evaluation$log_likelihood - value(single, theta)
    # The fit already integrates over every mode; the warning is for a
    # difference of the size `latents_quadrature_inaccurate` reports.
    if (abs(mode_change) > .gi_quadrature_tolerance()) warning(warningCondition(sprintf(paste(
      "The integrand of %d of %d clusters has more than one mode in the random",
      "effects (small clusters, classes far apart): a rule centred on one mode",
      "differs by %.3g in the log likelihood at the estimates. These clusters",
      "are integrated over all their modes."),
      n_multimodal, spec$n_clusters, mode_change),
      class = "latents_quadrature_multimodal", call = NULL))
  }
  floor <- spec$names[is.finite(spec$lower) & theta <= spec$lower + 1e-6]
  # A category expected less than a hundredth of once among all the units
  # (in a trajectory: expected and seen less than that in a class).
  emptied <- unlist(lapply(seq_along(spec$blocks), function(b) {
    block <- spec$blocks[[b]]
    if (is.null(block$extreme)) return(character())
    block$names[block$extreme(theta[spec$index$blocks[[b]]], 0.01 / spec$n_units,
                              evaluation$class_posterior)]
  }))
  if (length(emptied)) {
    warning(warningCondition(sprintf(paste(
      "%s: response probabilities estimated at 0 or 1 (or a class's counts at",
      "zero). These parameters have no finite maximum; they are reported as",
      "the search left them, without standard errors."),
      paste(emptied, collapse = ", ")),
      class = "latents_boundary", call = NULL))
  }
  if (length(held) || length(floor)) {
    warning(warningCondition(sprintf(paste(
      "%s: a boundary fit. A random effect without spread has a variance of",
      "zero, on the boundary of its range; these parameters have no standard",
      "error, and a likelihood-ratio test of the variance is not chi-square."),
      paste(c(if (length(held)) sprintf(
        "%s %s zero (the log likelihood without %s is within %.1g of the maximum)",
        paste(held, collapse = ", "), if (length(held) == 1L) "is" else "are",
        if (length(held) == 1L) "it" else "them", threshold),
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
    modes_unconverged = modes_unconverged, held = c(held, floor, emptied),
    boundary = length(held) + length(floor) + length(emptied) > 0L, starts = found$starts,
    n_best_replicated = found$n_best_replicated,
    replication_tolerance = found$replication_tolerance,
    passed_over = found$passed_over,
    quadrature_change = quadrature_change, n_multimodal = n_multimodal,
    mode_change = mode_change,
    null_log_likelihood = value(spec, replace(theta, c(.mlr_random_positions(spec),
                                                      spec$index$factor_slopes), 0))))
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
