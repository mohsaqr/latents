# Growth mixture models of binary, ordinal, count and censored outcomes:
# mixture_regression(random =) with a family other than "gaussian".
#
# Within class k, person i's outcomes y_ij have the class's regression family
# (logit or probit, cumulative logit or probit, Poisson, negative binomial,
# zero-inflated, censored normal) with linear predictor
#
#   eta_ijk = x_ij' beta_k + c_ij' beta_c + z_ij' b_i,   b_i ~ N(0, G_k),
#
# so the class density of person i is the integral over b_i of the product of
# the row densities (Muthen and Shedden, 1999; Muthen, 2004; Proust-Lima,
# Philipps and Liquet, 2017). With b = L_k u, u ~ N(0, I) and L_k the Cholesky
# factor of G_k, the integral is taken by adaptive Gauss-Hermite quadrature
# (R/quadrature-multi.R): each person's nodes sit at the mode of its class
# posterior of u and are spread by the inverse curvature there.
#
# Estimation is quasi-Newton on the quadrature sum with the nodes held fixed
# in u (rounds), the nodes re-placed at the new estimate between rounds until
# the log likelihood stops changing: the quasi-Newton part of Mplus's EM + QN
# (ALGORITHM = INTEGRATION) and the second phase of GLMMadaptive. With the
# nodes fixed, the score is analytic in every coordinate that enters the
# linear predictor (the coefficients and the Cholesky factors: d eta / d L_k =
# z u'), by Fisher's identity the node- and class-posterior-weighted
# derivative of the row densities; the few family coordinates (thresholds,
# dispersions, inflation, residual variances) are differenced row by row at
# the same linear predictors. Standard errors are the inverse of the numerical
# Jacobian of that score at the final nodes, through the inference service.
#
# Starting values come from the latent class growth model of the same family
# (mixture_regression() without `random`): its distinct maxima, each given a
# small random-effect covariance, are refined, and the highest log likelihood
# is reported.
#
# References:
#   Muthen, B., & Shedden, K. (1999). Finite mixture modeling with mixture
#     outcomes using the EM algorithm. Biometrics, 55, 463-469.
#   Muthen, B. (2004). Latent variable analysis: Growth mixture modeling and
#     related techniques for longitudinal data. In D. Kaplan (Ed.), Handbook
#     of quantitative methodology for the social sciences (pp. 345-368). Sage.
#   Pinheiro, J. C., & Bates, D. M. (1995). Approximations to the
#     log-likelihood function in the nonlinear mixed-effects model. Journal
#     of Computational and Graphical Statistics, 4, 12-35.
#   Proust-Lima, C., Philipps, V., & Liquet, B. (2017). Estimation of extended
#     mixed models using latent classes and latent processes: The R package
#     lcmm. Journal of Statistical Software, 78(2), 1-56.

#' Families whose growth mixture integrates the random effects numerically
#' @noRd
.gi_families <- function() {
  c("binomial", "poisson", "negative_binomial", "zero_inflated_poisson",
    "zero_inflated_negative_binomial", "ordinal", "censored_normal")
}

#' Default number of quadrature points per random effect
#'
#' Fifteen for one random effect (Mplus's default), eleven for two (121
#' nodes) and seven for three (343): adaptive placement makes the error fall
#' geometrically with the points, and `get_results(fit, "fit")` reports the
#' change of the log likelihood under a finer rule.
#' @param n_random Number of random effects.
#' @noRd
.gi_default_points <- function(n_random) c(15L, 11L, 7L)[n_random]

#' Refuse what the integrated growth mixture does not cover
#' @return `NULL`, invisibly; raises `latents_bad_argument` or
#'   `latents_unsupported_weights`.
#' @noRd
.gi_check_arguments <- function(family, random_covariance, cluster, weights,
                                known_class, residual_correlation, constraints,
                                integration_points) {
  bad <- function(message) {
    stop(errorCondition(message, class = "latents_bad_argument", call = NULL))
  }
  if (!family %in% .gi_families()) {
    bad(sprintf(paste(
      "Random effects within classes are not implemented for `family = \"%s\"`;",
      "they are for the gaussian, binomial, poisson, negative binomial,",
      "zero-inflated, ordinal and censored normal families."), family))
  }
  refused <- c(
    cluster = !is.null(cluster), known_class = !is.null(known_class),
    residual_correlation = !identical(residual_correlation, "none"),
    constraints = !is.null(constraints),
    `random_covariance = "proportional"` = identical(random_covariance, "proportional"))
  if (any(refused)) {
    bad(sprintf(paste(
      "A growth mixture of a %s outcome integrates its random effects",
      "numerically and does not take %s; these need the gaussian family."),
      family, paste0("`", names(refused)[refused], "`", collapse = ", ")))
  }
  if (!is.null(weights)) {
    .latents_refuse_weights(sprintf("a growth mixture of a %s outcome", family))
  }
  if (!is.null(integration_points) &&
      !(is.numeric(integration_points) && length(integration_points) == 1L &&
        is.finite(integration_points) && integration_points == round(integration_points) &&
        integration_points >= 3 && integration_points <= 50)) {
    # The nodes are held fixed within a round: one node (the Laplace
    # approximation) then leaves the random-effect scale unpenalized, and two
    # do not settle; three or more do.
    bad("`integration_points` must be NULL or a single whole number from 3 to 50.")
  }
  invisible(NULL)
}

#' The specification of an integrated growth mixture
#'
#' @param spec The regression specification with `random_design` (and, for
#'   occasion variances, `occasion_index`).
#' @param random_covariance,random_diagonal As in [mixture_regression()].
#' @param integration_points Points per random effect, or `NULL`.
#' @return `spec` with `random_covariance`, `random_diagonal`, `n_random`,
#'   `integration_points` and `rule`.
#' @noRd
.gi_spec <- function(spec, random_covariance, random_diagonal, integration_points) {
  n_random <- ncol(spec$random_design)
  if (n_random > 3L) {
    stop(errorCondition(sprintf(paste(
      "%d random effects: numerical integration is implemented for one to three",
      "(an intercept, a slope and a quadratic term)."), n_random),
      class = "latents_bad_argument", call = NULL))
  }
  if (.growth_is_occasion(spec) &&
      !(.mixture_normal(spec$family) || .mixture_overdispersed(spec$family))) {
    stop(errorCondition(paste(
      "Occasion-specific variances need a family with a variance or a dispersion:",
      "the censored normal or negative binomial families."),
      class = "latents_bad_argument", call = NULL))
  }
  spec$random_covariance <- random_covariance
  spec$random_diagonal <- random_diagonal
  spec$n_random <- n_random
  spec$integration_points <- as.integer(integration_points %||% .gi_default_points(n_random))
  spec$rule <- .agh_rule(spec$integration_points, n_random, prune = 1e-12)
  spec$integrated <- TRUE
  spec
}

#' The specification with every row repeated once per quadrature node
#'
#' Row j of node m is row `(m - 1) n + j`, so a rows-by-nodes matrix read by
#' column is in this order.
#' @param spec The integrated specification.
#' @param n_nodes Number of nodes.
#' @noRd
.gi_expand <- function(spec, n_nodes) {
  if (n_nodes == 1L) return(spec)
  rows <- rep(seq_len(spec$n), n_nodes)
  out <- spec
  by_row <- function(value) if (length(value) == spec$n) value[rows] else value
  out$y <- spec$y[rows]
  out$trials <- by_row(spec$trials)
  out$log_normalizer <- by_row(spec$log_normalizer)
  if (!is.null(spec$inflation_x)) out$inflation_x <- spec$inflation_x[rows, , drop = FALSE]
  if (!is.null(spec$occasion_index)) out$occasion_index <- spec$occasion_index[rows]
  out$n <- length(rows)
  out
}

#' The specification the packing of the base parameters reads
#'
#' Occasion variances are packed apart; the base packing sees one shared
#' variance, whose coordinate is then dropped.
#' @noRd
.gi_pack_spec <- function(spec) {
  if (.growth_is_occasion(spec)) spec$variance <- "equal"
  spec
}

#' Variances or dispersions of every row and class
#' @param spec The (expanded) specification.
#' @param params The parameter list.
#' @param eta Rows-by-classes linear predictors, for the shape.
#' @return A rows-by-classes matrix.
#' @noRd
.gi_dispersion <- function(spec, params, eta) {
  if (.growth_is_occasion(spec)) {
    return(params$occasion_variance[spec$occasion_index, , drop = FALSE])
  }
  matrix(params$sigma2, nrow(eta), ncol(eta), byrow = TRUE)
}

#' Censored-normal (Tobit) log density and derivatives with row variances
#'
#' As `.mixture_censored_pieces()`, with a variance per row and class.
#' @return A list of rows-by-classes matrices `log_density`, `gradient` and
#'   `weight` (minus the second derivative in eta).
#' @references Tobin, J. (1958). Estimation of relationships for limited
#'   dependent variables. Econometrica, 26(1), 24-36.
#' @noRd
.gi_censored <- function(spec, params, eta, derivatives = TRUE) {
  sigma <- sqrt(.gi_dispersion(spec, params, eta))
  y <- matrix(spec$y, nrow(eta), ncol(eta))
  standardized <- (y - eta) / sigma
  out <- list(log_density = -0.5 * log(2 * pi) - log(sigma) - standardized^2 / 2,
              gradient = standardized / sigma, weight = 1 / sigma^2)
  sides <- list(list(rows = spec$y <= spec$bounds[["lower"]], sign = -1,
                     point = function(rows) (spec$bounds[["lower"]] -
                                               eta[rows, , drop = FALSE]) /
                       sigma[rows, , drop = FALSE]),
                list(rows = spec$y >= spec$bounds[["upper"]], sign = 1,
                     point = function(rows) (eta[rows, , drop = FALSE] -
                                               spec$bounds[["upper"]]) /
                       sigma[rows, , drop = FALSE]))
  Reduce(function(pieces, side) {
    rows <- side$rows
    if (!any(rows)) return(pieces)
    a <- side$point(rows)
    pieces$log_density[rows, ] <- stats::pnorm(a, log.p = TRUE)
    if (derivatives) {
      s <- sigma[rows, , drop = FALSE]
      excess <- .mixture_mills_excess(a)
      mills <- excess - a
      pieces$gradient[rows, ] <- side$sign * mills / s
      pieces$weight[rows, ] <- mills * excess / s^2
    }
    pieces
  }, sides, out)
}

#' Log density of the count part with row dispersions
#' @noRd
.gi_count_log_density <- function(spec, params, eta) {
  if (.mixture_overdispersed(spec$family)) {
    return(.mixture_negative_binomial_log_density(spec$y, exp(eta),
                                                  .gi_dispersion(spec, params, eta)))
  }
  matrix(stats::dpois(spec$y, exp(eta), log = TRUE), nrow(eta), ncol(eta))
}

#' Row log densities at given linear predictors
#' @param spec The (expanded) specification.
#' @param params The parameter list.
#' @param eta Rows-by-classes linear predictors, random effects included.
#' @return A rows-by-classes matrix.
#' @noRd
.gi_log_density <- function(spec, params, eta) {
  y <- spec$y
  switch(spec$family,
    binomial = if (.mixture_probit(spec)) {
      .mixture_probit_pieces(y, spec$trials, eta, derivatives = FALSE)$log_density +
        spec$log_normalizer
    } else y * eta - spec$trials * .mixture_log1pexp(eta) + spec$log_normalizer,
    poisson = ,
    negative_binomial = .gi_count_log_density(spec, params, eta),
    zero_inflated_poisson = ,
    zero_inflated_negative_binomial = .mixture_zero_inflated_log_density(
      y, .gi_count_log_density(spec, params, eta),
      .mixture_inflation_probability(spec, params)),
    ordinal = .ordinal_log_density(spec, params, eta),
    censored_normal = .gi_censored(spec, params, eta, derivatives = FALSE)$log_density)
}

#' First derivative of the row log densities in eta and a positive weight
#'
#' The gradient is exact. The weight is minus the second derivative, except
#' for the zero-inflated families, whose weight is that of the count part for
#' the rows not in the structural zero: it only places the quadrature nodes.
#' @inheritParams .gi_log_density
#' @return A list of rows-by-classes matrices `gradient` and `weight`.
#' @noRd
.gi_eta_derivatives <- function(spec, params, eta) {
  y <- spec$y
  negative_binomial <- function(count_state = 1) {
    mu <- exp(eta)
    size <- 1 / .gi_dispersion(spec, params, eta)
    list(gradient = count_state * size * (y - mu) / (size + mu),
         weight = count_state * size * mu * (size + y) / (size + mu)^2)
  }
  switch(spec$family,
    binomial = if (.mixture_probit(spec)) {
      .mixture_probit_pieces(y, spec$trials, eta)[c("gradient", "weight")]
    } else {
      p <- stats::plogis(eta)
      list(gradient = y - spec$trials * p, weight = spec$trials * p * (1 - p))
    },
    poisson = {
      mu <- exp(eta)
      list(gradient = y - mu, weight = mu)
    },
    negative_binomial = negative_binomial(),
    zero_inflated_poisson = ,
    zero_inflated_negative_binomial = {
      count_state <- 1 - .mixture_structural_zero(
        y, .gi_count_log_density(spec, params, eta),
        .mixture_inflation_probability(spec, params))
      if (.mixture_overdispersed(spec$family)) negative_binomial(count_state) else {
        mu <- exp(eta)
        list(gradient = count_state * (y - mu), weight = count_state * mu)
      }
    },
    ordinal = {
      d <- .ordinal_derivatives(spec, params, eta)
      list(gradient = -(d$upper + d$lower),
           weight = pmax(-(d$upper_upper + d$lower_lower + 2 * d$upper_lower), 0))
    },
    censored_normal = .gi_censored(spec, params, eta)[c("gradient", "weight")])
}

#' The latent structure of an integrated growth mixture: classes of persons
#' @noRd
.gi_structure <- function(spec) {
  list(nesting = "observation", n_classes = spec$n_classes, n = spec$n_groups,
       w = spec$w, intercept_only = spec$intercept_only, sampling_weights = NULL,
       row_weights = NULL)
}

#' Random-effect Cholesky factors of every class
#' @return A list of K lower-triangular q x q matrices.
#' @noRd
.gi_factors <- function(spec, params) {
  if (identical(spec$random_covariance, "equal")) {
    rep(list(params$random_factor[[1L]]), spec$n_classes)
  } else params$random_factor
}

# ---------------------------------------------------------------------------
# Packing

#' Names and layout of the estimation vector
#'
#' The base coordinates of the regression mixture (`.mixture_pack()`: class
#' and common coefficients, the family's coordinates, the membership logits),
#' less a shared variance replaced by occasion variances, then the occasion
#' log standard deviations (censored normal) or log dispersions (negative
#' binomial), then the log-Cholesky coordinates of each random-effect
#' covariance, named as in the Gaussian growth mixture.
#' @return A list with `base_names`, `dropped` (the base coordinate replaced
#'   by occasion variances, or 0), `occasion_names` and `random_names`.
#' @noRd
.gi_layout <- function(spec, params) {
  base_names <- names(.mixture_pack(.gi_pack_spec(spec), params))
  occasion <- .growth_is_occasion(spec)
  dropped <- if (occasion) {
    which(base_names %in% c("log_sigma.all", "log_dispersion.all"))
  } else 0L
  prefix <- if (.mixture_normal(spec$family)) "log_sigma" else "log_dispersion"
  occasion_names <- if (!occasion) character() else {
    labels <- sprintf("occasion_%d", seq_along(spec$occasion_levels))
    if (identical(spec$variance, "occasion")) sprintf("%s.%s", prefix, labels) else
      as.vector(outer(labels, paste0("class_", seq_len(spec$n_classes)),
                      function(o, k) sprintf("%s.%s.%s", prefix, k, o)))
  }
  terms <- colnames(spec$random_design)
  owners <- if (identical(spec$random_covariance, "equal")) "shared" else
    paste0("class_", seq_len(spec$n_classes))
  pairs <- which(lower.tri(diag(length(terms))), arr.ind = TRUE)
  random_names <- unlist(lapply(owners, function(owner) {
    c(sprintf("random.log_cholesky.%s.%s:%s", owner, terms, terms),
      if (!isTRUE(spec$random_diagonal) && nrow(pairs) > 0L)
        sprintf("random.cholesky.%s.%s:%s", owner, terms[pairs[, 1L]], terms[pairs[, 2L]]))
  }))
  list(base_names = base_names, dropped = dropped, occasion_names = occasion_names,
       random_names = random_names)
}

#' Pack an integrated growth-mixture parameter list
#' @noRd
.gi_pack <- function(spec, params) {
  layout <- .gi_layout(spec, params)
  base <- .mixture_pack(.gi_pack_spec(spec), params)
  if (layout$dropped > 0L) base <- base[-layout$dropped]
  occasion <- if (length(layout$occasion_names) == 0L) numeric() else {
    values <- if (identical(spec$variance, "occasion")) params$occasion_variance[, 1L] else
      as.vector(params$occasion_variance)
    if (.mixture_normal(spec$family)) 0.5 * log(values) else log(values)
  }
  # One factor when the covariance is shared, one per class otherwise.
  random <- unlist(lapply(params$random_factor, function(factor) {
    c(log(diag(factor)),
      if (!isTRUE(spec$random_diagonal)) factor[lower.tri(factor)])
  }))
  stats::setNames(c(base, occasion, random),
                  c(names(base), layout$occasion_names, layout$random_names))
}

#' Unpack an estimation vector
#' @param template A parameter list with every field's shape.
#' @noRd
.gi_unpack <- function(spec, theta, template) {
  layout <- .gi_layout(spec, template)
  n_base <- length(layout$base_names) - (layout$dropped > 0L)
  n_occasion <- length(layout$occasion_names)
  base <- theta[seq_len(n_base)]
  if (layout$dropped > 0L) base <- append(base, 0, after = layout$dropped - 1L)
  params <- .mixture_unpack(.gi_pack_spec(spec), unname(base), template)
  if (n_occasion > 0L) {
    values <- theta[n_base + seq_len(n_occasion)]
    values <- if (.mixture_normal(spec$family)) exp(2 * values) else exp(values)
    params$occasion_variance[] <- if (identical(spec$variance, "occasion")) {
      rep(values, spec$n_classes)
    } else values
    params$sigma2[] <- colMeans(params$occasion_variance)
  }
  q <- spec$n_random
  per <- if (isTRUE(spec$random_diagonal)) q else q * (q + 1L) / 2L
  random <- unname(theta[n_base + n_occasion + seq_len(length(theta) - n_base - n_occasion)])
  n_matrices <- length(random) / per
  params$random_factor <- lapply(seq_len(n_matrices), function(m) {
    values <- random[(m - 1L) * per + seq_len(per)]
    factor <- diag(exp(values[seq_len(q)]), q)
    if (per > q) factor[lower.tri(factor)] <- values[-seq_len(q)]
    factor
  })
  params
}

#' Random-effect covariance matrices from the factors
#' @return A list of q x q matrices, one per class (or one, shared).
#' @noRd
.gi_covariances <- function(params) lapply(params$random_factor, tcrossprod)

# ---------------------------------------------------------------------------
# Quadrature nodes

#' Place every person's nodes in every class
#'
#' The modes and curvatures of all persons in all classes are found together:
#' person i of class k is unit `(k - 1) N + i`.
#' @param spec The integrated specification.
#' @param params The parameter list.
#' @param start Units-by-q starting modes, or `NULL` for zeros.
#' @return A list with `u` (q units-by-nodes matrices), `log_weight`, `mode`
#'   and `converged`.
#' @noRd
.gi_locate <- function(spec, params, start = NULL) {
  n_persons <- spec$n_groups
  n_classes <- spec$n_classes
  q <- spec$n_random
  group <- spec$group_index
  z <- spec$random_design
  eta0 <- .mixture_linear_predictors(spec, params)
  factors <- .gi_factors(spec, params)
  block <- function(k) (k - 1L) * n_persons + seq_len(n_persons)
  derivatives <- function(u) {
    eta <- eta0
    invisible(lapply(seq_len(n_classes), function(k) {
      b <- u[block(k), , drop = FALSE] %*% t(factors[[k]])
      eta[, k] <<- eta[, k] + rowSums(z * b[group, , drop = FALSE])
    }))
    density <- .gi_log_density(spec, params, eta)
    pieces <- .gi_eta_derivatives(spec, params, eta)
    value <- as.vector(rowsum(density, group, reorder = TRUE))
    gradient <- do.call(rbind, lapply(seq_len(n_classes), function(k) {
      rowsum(z * pieces$gradient[, k], group, reorder = TRUE) %*% factors[[k]]
    }))
    pairs <- expand.grid(a = seq_len(q), b = seq_len(q))
    information <- do.call(rbind, lapply(seq_len(n_classes), function(k) {
      zwz <- vapply(seq_len(nrow(pairs)), function(r) {
        rowsum(z[, pairs$a[r]] * z[, pairs$b[r]] * pieces$weight[, k], group,
               reorder = TRUE)[, 1L]
      }, numeric(n_persons))
      matrix(zwz, n_persons, q * q) %*% kronecker(factors[[k]], factors[[k]])
    }))
    list(value = value, gradient = matrix(gradient, ncol = q),
         information = matrix(information, ncol = q * q))
  }
  start <- start %||% matrix(0, n_persons * n_classes, q)
  located <- .agh_mode(derivatives, start)
  nodes <- .agh_nodes(located$mode, located$factor, spec$rule)
  c(nodes, list(mode = located$mode, converged = located$converged))
}

# ---------------------------------------------------------------------------
# Likelihood and scores at fixed nodes

#' The linear predictors of every row, node and class
#' @return A list with `eta` ((n M)-by-K, row j of node m at `(m - 1) n + j`)
#'   and `b` (per class, the q persons-by-nodes matrices of b = L u).
#' @noRd
.gi_node_predictors <- function(spec, params, nodes) {
  n_persons <- spec$n_groups
  q <- spec$n_random
  group <- spec$group_index
  z <- spec$random_design
  eta0 <- .mixture_linear_predictors(spec, params)
  factors <- .gi_factors(spec, params)
  columns <- lapply(seq_len(spec$n_classes), function(k) {
    rows <- (k - 1L) * n_persons + seq_len(n_persons)
    u <- lapply(nodes$u, function(values) values[rows, , drop = FALSE])
    b <- lapply(seq_len(q), function(a) {
      Reduce(`+`, lapply(seq_len(a), function(c) factors[[k]][a, c] * u[[c]]))
    })
    random <- Reduce(`+`, lapply(seq_len(q), function(a) z[, a] * b[[a]][group, , drop = FALSE]))
    list(eta = as.vector(eta0[, k] + random), u = u)
  })
  list(eta = do.call(cbind, lapply(columns, `[[`, "eta")),
       u = lapply(columns, `[[`, "u"))
}

#' Log likelihood (and per-person scores) at fixed nodes
#'
#' @param spec The integrated specification.
#' @param params The parameter list.
#' @param nodes Result of `.gi_locate()`.
#' @param scores Whether to compute the per-person scores.
#' @param expanded The specification expanded to the nodes (`.gi_expand()`).
#' @return A list with `log_likelihood`, `unit_log_likelihood`, `posterior`
#'   (persons by classes), `log_density` (persons by classes), `node_posterior`
#'   (per class, persons by nodes), `structure` and, with `scores`, `scores`
#'   (persons by coordinates).
#' @noRd
.gi_evaluate <- function(spec, params, nodes, scores = FALSE,
                         expanded = .gi_expand(spec, ncol(nodes$log_weight))) {
  n <- spec$n
  n_persons <- spec$n_groups
  n_classes <- spec$n_classes
  n_nodes <- ncol(nodes$log_weight)
  group <- spec$group_index
  predictors <- .gi_node_predictors(spec, params, nodes)
  density <- .gi_log_density(expanded, params, predictors$eta)
  by_person <- function(values) rowsum(matrix(values, n, n_nodes), group, reorder = TRUE)
  marginals <- lapply(seq_len(n_classes), function(k) {
    rows <- (k - 1L) * n_persons + seq_len(n_persons)
    .agh_marginal(by_person(density[, k]), nodes$log_weight[rows, , drop = FALSE])
  })
  log_density <- vapply(marginals, `[[`, numeric(n_persons), "log_likelihood") |>
    matrix(n_persons, n_classes)
  structure <- .gi_structure(spec)
  mixing <- .mixture_structure_expectation(structure, params, log_density)
  out <- list(log_likelihood = mixing$log_likelihood,
              unit_log_likelihood = mixing$unit_log_likelihood,
              posterior = mixing$tau, log_density = log_density,
              node_posterior = lapply(marginals, `[[`, "posterior"),
              structure = mixing)
  if (!scores) return(out)
  out$scores <- .gi_scores(spec, params, nodes, expanded, predictors, density, out)
  out
}

#' Per-person scores at fixed nodes
#'
#' By Fisher's identity the score of a person's log likelihood is the
#' posterior expectation, over classes and nodes, of the derivative of the
#' complete-data log likelihood. Coefficients and Cholesky factors enter the
#' linear predictor (d eta / d L_k[a, c] = z_a u_c) and are analytic; the
#' family coordinates are differenced at the fixed linear predictors.
#' @noRd
.gi_scores <- function(spec, params, nodes, expanded, predictors, density, evaluation) {
  theta <- .gi_pack(spec, params)
  n <- spec$n
  n_persons <- spec$n_groups
  n_classes <- spec$n_classes
  n_nodes <- ncol(nodes$log_weight)
  q <- spec$n_random
  group <- spec$group_index
  z <- spec$random_design
  posterior <- evaluation$posterior
  scores <- matrix(0, n_persons, length(theta), dimnames = list(NULL, names(theta)))
  gradient <- .gi_eta_derivatives(expanded, params, predictors$eta)$gradient
  # Per class: the derivative in eta weighted by the class and node posteriors.
  weighted <- lapply(seq_len(n_classes), function(k) {
    matrix(gradient[, k], n, n_nodes) *
      (evaluation$node_posterior[[k]] * posterior[, k])[group, , drop = FALSE]
  })
  row_sums <- lapply(weighted, rowSums)
  p <- ncol(spec$x)
  if (p > 0L) {
    scores[, seq_len(p * n_classes)] <- do.call(cbind, lapply(seq_len(n_classes), function(k) {
      rowsum(spec$x * row_sums[[k]], group, reorder = TRUE)
    }))
  }
  if (ncol(spec$z) > 0L) {
    scores[, p * n_classes + seq_len(ncol(spec$z))] <-
      rowsum(spec$z * Reduce(`+`, row_sums), group, reorder = TRUE)
  }
  # Cholesky coordinates: per class, then summed when the matrix is shared.
  factors <- .gi_factors(spec, params)
  entries <- rbind(cbind(seq_len(q), seq_len(q)),
                   if (!isTRUE(spec$random_diagonal) && q > 1L)
                     which(lower.tri(diag(q)), arr.ind = TRUE))
  per_class <- lapply(seq_len(n_classes), function(k) {
    values <- vapply(seq_len(nrow(entries)), function(r) {
      a <- entries[r, 1L]
      c <- entries[r, 2L]
      along <- rowSums(weighted[[k]] * predictors$u[[k]][[c]][group, , drop = FALSE])
      rowsum(z[, a] * along, group, reorder = TRUE)[, 1L]
    }, numeric(n_persons))
    values <- matrix(values, n_persons, nrow(entries))
    # Log-diagonal coordinates: d / d log L_aa = L_aa d / d L_aa.
    values[, seq_len(q)] <- sweep(values[, seq_len(q), drop = FALSE], 2L,
                                  diag(factors[[k]]), "*")
    values
  })
  random_at <- which(startsWith(names(theta), "random."))
  scores[, random_at] <- if (identical(spec$random_covariance, "equal")) {
    Reduce(`+`, per_class)
  } else do.call(cbind, per_class)
  structure_scores <- .mixture_structure_scores(.gi_structure(spec), evaluation$structure)
  structure_at <- which(startsWith(names(theta), "membership."))
  if (length(structure_at)) scores[, structure_at] <- structure_scores
  # Family coordinates: analytic scores in the family's natural parameters,
  # carried to the estimation coordinates by the Jacobian of the unpacking,
  # which involves no data.
  analytic <- c(seq_len(p * n_classes + ncol(spec$z)), random_at, structure_at)
  family_at <- setdiff(seq_along(theta), analytic)
  if (length(family_at)) {
    node_weight <- lapply(seq_len(n_classes), function(k) {
      (evaluation$node_posterior[[k]] * posterior[, k])[group, , drop = FALSE]
    })
    natural <- .gi_natural_scores(spec, expanded, params, predictors$eta, node_weight)
    jacobian <- .inference_numeric_jacobian(function(v) {
      moved <- theta
      moved[family_at] <- v
      .gi_family_natural(spec, .gi_unpack(spec, moved, params))
    }, unname(theta[family_at]))
    scores[, family_at] <- natural %*% jacobian
  }
  scores
}

# ---------------------------------------------------------------------------
# Maximization

#' Lower bounds of the estimation vector
#'
#' A random-effect standard deviation (the log diagonal of its Cholesky
#' factor) above 1e-4 on the link scale, a dispersion above 1e-8 and a
#' residual variance above the floor `min_variance`.
#' @noRd
.gi_lower <- function(spec, theta) {
  lower <- rep(-Inf, length(theta))
  at <- function(prefix) startsWith(names(theta), prefix)
  lower[at("random.log_cholesky.")] <- log(1e-4)
  lower[at("log_dispersion.")] <- log(1e-8)
  lower[at("log_sigma.")] <- 0.5 * log(spec$min_variance)
  lower
}

#' Quasi-Newton rounds on the quadrature sum, re-placing the nodes between them
#'
#' Within a round the nodes are fixed in the standard random effects u, so
#' the objective is smooth and its gradient analytic; between rounds they
#' move to the new posterior modes. The rounds stop when re-placing the nodes
#' changes the log likelihood by no more than `tol` per observation.
#'
#' @param spec The integrated specification.
#' @param params Starting parameter list.
#' @param tol Convergence tolerance per observation.
#' @param max_rounds Maximum number of rounds.
#' @param max_iter Maximum quasi-Newton iterations per round.
#' @return A list with `params`, `nodes`, `log_likelihood`, `converged`,
#'   `rounds` and `iterations`.
#' @noRd
.gi_maximize <- function(spec, params, tol, max_rounds = 30L, max_iter = 500L) {
  scale <- spec$n
  nodes <- .gi_locate(spec, params)
  expanded <- .gi_expand(spec, ncol(nodes$log_weight))
  current <- .gi_evaluate(spec, params, nodes, expanded = expanded)$log_likelihood
  rounds <- 0L
  iterations <- 0L
  converged <- FALSE
  while (rounds < max_rounds && !converged) {
    rounds <- rounds + 1L
    theta <- .gi_pack(spec, params)
    held <- nodes
    # The objective and its gradient share one evaluation per point.
    last <- new.env()
    evaluate <- function(v) {
      if (!identical(last$theta, v)) {
        point <- .gi_unpack(spec, v, params)
        result <- tryCatch(
          .gi_evaluate(spec, point, held, scores = TRUE, expanded = expanded),
          latents_vanished_density = function(condition) NULL)
        last$theta <- v
        last$value <- if (is.null(result) || !is.finite(result$log_likelihood)) Inf else
          -result$log_likelihood
        last$gradient <- if (is.null(result)) rep(0, length(v)) else -colSums(result$scores)
      }
      last
    }
    finish <- .latents_quasi_newton(
      theta, .gi_lower(spec, theta), function(v) evaluate(v)$value,
      function(v) evaluate(v)$gradient, tol,
      list(maxit = max_iter, factr = 1e3, pgtol = 0), scale = scale)
    iterations <- iterations + 1L
    if (finish$improved) params <- .gi_unpack(spec, finish$par, params)
    nodes <- .gi_locate(spec, params, start = nodes$mode)
    updated <- .gi_evaluate(spec, params, nodes, expanded = expanded)$log_likelihood
    converged <- finish$converged && abs(updated - current) <= tol * scale
    current <- updated
  }
  list(params = params, nodes = nodes, log_likelihood = current,
       converged = converged, rounds = rounds)
}

# ---------------------------------------------------------------------------
# Starts, selection and the fit

#' Starting random-effect and occasion parameters from a model without them
#'
#' A random-effect covariance of half a unit on the link scale for the
#' intercept (half the residual variance for a censored outcome, whose
#' residual then keeps the other half), and for every other random term the
#' variance that gives it a quarter of the intercept's spread over the
#' term's range of values; occasion variances start at the shared one.
#' @param spec The integrated specification.
#' @param params Parameters of the latent class growth model.
#' @return The parameter list with `random_factor` and, for occasion
#'   variances, `occasion_variance`.
#' @noRd
.gi_start_params <- function(spec, params) {
  normal <- .mixture_normal(spec$family)
  level <- if (normal) mean(params$sigma2) / 2 else 0.5
  if (normal) params$sigma2 <- params$sigma2 / 2
  spread <- apply(spec$random_design, 2L, stats::var)
  intercept <- colnames(spec$random_design) == "(Intercept)"
  variances <- ifelse(intercept | spread <= 0, level,
                      level / 4 / pmax(spread, .Machine$double.eps))
  n_matrices <- if (identical(spec$random_covariance, "equal")) 1L else spec$n_classes
  params$random_factor <- rep(list(diag(sqrt(variances), spec$n_random)), n_matrices)
  if (.growth_is_occasion(spec)) {
    params$occasion_variance <- matrix(mean(params$sigma2),
                                       length(spec$occasion_levels), spec$n_classes)
  }
  params
}

#' The latent class growth specification that seeds the starts
#' @noRd
.gi_seed_spec <- function(spec) {
  seed <- spec
  if (.growth_is_occasion(seed)) seed$variance <- "equal"
  seed$acceleration <- "squarem"
  seed
}

#' Relabel the classes of an integrated growth-mixture parameter list
#' @noRd
.gi_permute <- function(spec, params, order) {
  out <- .mixture_permute(.gi_pack_spec(spec), params, order)
  if (identical(spec$random_covariance, "varying")) {
    out$random_factor <- params$random_factor[order]
  }
  if (!is.null(params$occasion_variance)) {
    out$occasion_variance <- params$occasion_variance[, order, drop = FALSE]
  }
  out
}

#' Fit an integrated growth mixture: seeds, refinement, selection
#'
#' @param spec The integrated specification.
#' @param n_starts,max_iter,tol,select_start,search As in
#'   [mixture_regression()].
#' @return An unclassed list of the fit's pieces (see
#'   `.gi_assemble()`).
#' @noRd
#' A random perturbation of a start
#'
#' Mplus-style random starting values around a latent class growth maximum:
#' each class coefficient moves by a normal draw scaled by the spread of that
#' coefficient over the classes (0.5 where the classes agree), each class
#' intercept of the membership model by a standard normal draw, and the
#' random-effect factors by a common factor between exp(-0.7) and exp(0.7).
#' @param spec The integrated specification.
#' @param params A start (from `.gi_start_params()`).
#' @return The perturbed start.
#' @noRd
.gi_perturb <- function(spec, params) {
  k <- spec$n_classes
  if (k > 1L && length(params$beta) > 0L) {
    spread <- apply(params$beta, 1L, stats::sd)
    spread[!is.finite(spread) | spread <= 0] <- 0.5
    params$beta <- params$beta +
      matrix(stats::rnorm(length(params$beta)), nrow(params$beta)) * spread
  }
  if (k > 1L) params$gamma[1L, -1L] <- params$gamma[1L, -1L] + stats::rnorm(k - 1L)
  scale <- exp(stats::runif(1L, -0.7, 0.7))
  params$random_factor <- lapply(params$random_factor, function(factor) factor * scale)
  params
}

.gi_fit <- function(spec, n_starts, max_iter, tol, select_start, search) {
  seed_spec <- .gi_seed_spec(spec)
  seeds <- .mixture_run_starts(seed_spec, n_starts, max_iter, tol, search)
  seed_ll <- vapply(seeds, function(r) r$expectation$log_likelihood, numeric(1))
  usable <- which(is.finite(seed_ll) &
                    !vapply(seeds, `[[`, logical(1), "degenerate"))
  if (length(usable) == 0L) {
    stop(errorCondition(sprintf(paste(
      "Every one of the %d starts of the model without random effects",
      "degenerated: a class emptied. Fewer classes or more starts may help."),
      length(seeds)), class = "latents_no_valid_start", call = NULL))
  }
  # The distinct maxima, best first: two seeds within the replication
  # tolerance are one maximum and are refined once.
  tolerance <- .latents_replication_tolerance(spec$n)
  ranked <- usable[order(-seed_ll[usable])]
  distinct <- Reduce(function(kept, i) {
    if (any(abs(seed_ll[kept] - seed_ll[i]) <= tolerance)) kept else c(kept, i)
  }, ranked[-1L], ranked[1L])
  n_refined <- max(1L, ceiling(n_starts / 4))
  refined_at <- utils::head(distinct, n_refined)
  # The latent class growth maxima are often one: the remaining refinements
  # start from random perturbations of them, in turn (Mplus's random starts).
  perturbed_of <- rep_len(refined_at, n_refined - length(refined_at))
  starts_params <- c(
    lapply(refined_at, function(i) .gi_start_params(spec, seeds[[i]]$params)),
    lapply(perturbed_of, function(i) {
      .gi_perturb(spec, .gi_start_params(spec, seeds[[i]]$params))
    }))
  refined <- lapply(starts_params, function(start) {
    tryCatch(.gi_maximize(spec, start, tol, max_iter = max_iter),
             latents_vanished_density = function(condition) NULL)
  })
  final_ll <- vapply(refined, function(r) if (is.null(r)) -Inf else r$log_likelihood,
                     numeric(1))
  if (!any(is.finite(final_ll))) {
    stop(errorCondition(paste(
      "No start reached a finite integrated log likelihood: the random effects",
      "drove a density to zero at every start."),
      class = "latents_no_valid_start", call = NULL))
  }
  converged <- vapply(refined, function(r) isTRUE(r$converged), logical(1))
  best <- .multilpa_select_start(final_ll, converged, select_start)
  chosen <- refined[[best]]
  # One row per seed of the model without random effects, then one per
  # perturbed start (`perturbed_from` names its seed).
  rows <- c(refined_at, seq_along(perturbed_of) + length(seeds))
  starts <- data.frame(
    start = seq_len(length(seeds) + length(perturbed_of)),
    kind = c(vapply(seeds, `[[`, character(1), "kind"),
             rep("perturbed", length(perturbed_of))),
    perturbed_from = c(rep(NA_integer_, length(seeds)), as.integer(perturbed_of)),
    seed_log_likelihood = c(seed_ll, rep(NA_real_, length(perturbed_of))),
    refined = FALSE, log_likelihood = NA_real_, converged = NA, rounds = NA_integer_,
    selected = FALSE)
  starts$refined[rows] <- TRUE
  starts$log_likelihood[rows] <- final_ll
  starts$converged[rows] <- converged
  starts$rounds[rows] <- vapply(refined, function(r) {
    if (is.null(r)) NA_integer_ else as.integer(r$rounds)
  }, integer(1))
  starts$selected[rows[best]] <- TRUE
  if (!chosen$converged) {
    warning(warningCondition(paste(
      "The selected start did not converge: re-placing the quadrature nodes",
      "still changed the log likelihood, or the quasi-Newton search stopped",
      "early. Raise `max_iter` or `integration_points`."),
      class = "latents_unconverged", call = NULL))
  }
  replicated <- sum(abs(final_ll - chosen$log_likelihood) <= tolerance)
  .gi_assemble(spec, chosen, starts, replicated, tolerance)
}

#' Order the classes, evaluate at the final nodes and assemble the fit
#' @noRd
.gi_assemble <- function(spec, chosen, starts, replicated, tolerance) {
  evaluation <- .gi_evaluate(spec, chosen$params, chosen$nodes)
  sizes <- colSums(evaluation$posterior)
  tie_break <- if (nrow(chosen$params$beta) > 0L) chosen$params$beta[1L, ] else
    chosen$params$thresholds[1L, ]
  order <- order(-round(sizes, 8), tie_break)
  params <- .gi_permute(spec, chosen$params, order)
  nodes <- .gi_locate(spec, params)
  evaluation <- .gi_evaluate(spec, params, nodes)
  theta <- .gi_pack(spec, params)
  boundary <- names(theta)[theta <= .gi_lower(spec, theta) + 1e-6]
  if (length(boundary)) {
    warning(warningCondition(sprintf(paste(
      "%s %s on %s lower bound (a random-effect standard deviation of 1e-4,",
      "or a variance or dispersion at its floor): a boundary fit, with no",
      "standard error for %s."), paste(boundary, collapse = ", "),
      if (length(boundary) == 1L) "is" else "are",
      if (length(boundary) == 1L) "its" else "their",
      if (length(boundary) == 1L) "it" else "them"),
      class = "latents_random_boundary", call = NULL))
  }
  # The accuracy of the integration: the log likelihood under a rule with
  # four more points per random effect, nodes placed afresh.
  finer <- spec
  finer$rule <- .agh_rule(spec$integration_points + 4L, spec$n_random, prune = 1e-12)
  check <- .gi_evaluate(finer, params, .gi_locate(finer, params))$log_likelihood
  list(spec = spec, params = params, nodes = nodes, evaluation = evaluation,
       log_likelihood = evaluation$log_likelihood, n_parameters = length(theta),
       converged = chosen$converged, rounds = chosen$rounds, starts = starts,
       boundary = boundary, n_best_replicated = replicated,
       replication_tolerance = tolerance,
       quadrature_change = check - evaluation$log_likelihood)
}

# ---------------------------------------------------------------------------
# Inference

#' Covariance of the integrated growth-mixture estimates
#'
#' The observed information is minus the Jacobian of the total score at the
#' final nodes, by central differences with each coordinate's step a
#' thousandth of its standard-error scale (as for the Gaussian growth
#' mixture); the robust covariance is the sandwich with the persons'
#' scores (CR1), and the OPG the inverse cross-product of the scores.
#' Coordinates on a lower bound are held there and have no variance.
#' @param fit The assembled fit.
#' @param vcov_type `"observed"`, `"robust"` or `"opg"`.
#' @return A list with `theta`, `vcov`, `vcov_type`, `information` and
#'   `score_norm`.
#' @noRd
.gi_inference <- function(fit, vcov_type = c("observed", "robust", "opg")) {
  vcov_type <- .latents_match_formal(vcov_type)
  spec <- fit$spec
  params <- fit$params
  nodes <- fit$nodes
  expanded <- .gi_expand(spec, ncol(nodes$log_weight))
  theta <- .gi_pack(spec, params)
  scores <- .gi_evaluate(spec, params, nodes, scores = TRUE, expanded = expanded)$scores
  n_units <- nrow(scores)
  if (identical(vcov_type, "robust")) {
    .multilpa_require_clusters(n_units, length(theta), "A robust growth covariance",
                               unit = "independent units")
  }
  total <- function(v) {
    colSums(.gi_evaluate(spec, .gi_unpack(spec, v, params), nodes, scores = TRUE,
                         expanded = expanded)$scores)
  }
  information <- if (identical(vcov_type, "opg")) crossprod(scores) else
    .inference_score_information(total, theta, 1e-3, scheme = "central",
                                 h_rule = "scaled", scale = 1 / sqrt(colSums(scores^2)))
  dimnames(information) <- list(names(theta), names(theta))
  free <- !names(theta) %in% fit$boundary
  inverse <- matrix(0, length(theta), length(theta))
  inverse[free, free] <- .mixture_invert(information[free, free, drop = FALSE])
  vcov <- inverse
  if (identical(vcov_type, "robust")) {
    vcov[free, free] <- .inference_sandwich(inverse[free, free, drop = FALSE],
                                            crossprod(scores[, free, drop = FALSE]),
                                            n_units)
  }
  dimnames(vcov) <- list(names(theta), names(theta))
  list(theta = theta, vcov = .growth_unreported_held(vcov, fit$boundary),
       vcov_type = vcov_type, information = information,
       score_norm = max(abs(colSums(scores))))
}

#' The natural family parameters: thresholds, log variances or dispersions,
#' inflation logits and slopes
#'
#' The parameters the row densities read directly, in a fixed order: the
#' threshold matrix by column (ordinal); the log variance (censored normal)
#' or log dispersion (negative binomial) of every class, or of every
#' occasion and class; the inflation logit of every class and the inflation
#' slopes (zero-inflated).
#' @noRd
.gi_family_natural <- function(spec, params) {
  dispersion <- .mixture_normal(spec$family) || .mixture_overdispersed(spec$family)
  c(if (identical(spec$family, "ordinal")) as.vector(params$thresholds),
    if (dispersion) {
      log(if (.growth_is_occasion(spec)) as.vector(params$occasion_variance) else
        params$sigma2)
    },
    if (.mixture_zero_inflated(spec$family)) {
      c(stats::qlogis(params$inflation),
        if (.mixture_inflation_regressed(spec)) params$inflation_slopes)
    })
}

#' Per-person scores in the natural family parameters at fixed nodes
#'
#' @param spec The integrated specification; `expanded` repeats its rows
#'   over the nodes.
#' @param eta The (n M)-by-K linear predictors.
#' @param node_weight Per class, the rows-by-nodes products of the class and
#'   node posteriors of each row's person.
#' @return Persons by natural parameters, in `.gi_family_natural()` order.
#' @noRd
.gi_natural_scores <- function(spec, expanded, params, eta, node_weight) {
  n <- spec$n
  n_classes <- spec$n_classes
  n_nodes <- ncol(node_weight[[1L]])
  group <- spec$group_index
  # Posterior expectation over the nodes of a row derivative, per class.
  collapse <- function(values, k) rowSums(matrix(values, n, n_nodes) * node_weight[[k]])
  person <- function(values) rowsum(values, group, reorder = TRUE)
  blocks <- list()
  if (identical(spec$family, "ordinal")) {
    d <- .ordinal_derivatives(expanded, params, eta)
    n_thresholds <- nrow(params$thresholds)
    blocks$thresholds <- do.call(cbind, lapply(seq_len(n_classes), function(k) {
      upper <- collapse(d$upper[, k], k)
      lower <- collapse(d$lower[, k], k)
      person(vapply(seq_len(n_thresholds), function(c) {
        upper * (spec$y == c) + lower * (spec$y - 1L == c)
      }, numeric(n)))
    }))
  }
  if (.mixture_normal(spec$family) || .mixture_overdispersed(spec$family)) {
    row_score <- .gi_log_dispersion_scores(expanded, params, eta)
    occasion <- .growth_is_occasion(spec)
    n_slots <- if (occasion) length(spec$occasion_levels) else 1L
    blocks$dispersion <- do.call(cbind, lapply(seq_len(n_classes), function(k) {
      expected <- collapse(row_score[, k], k)
      slot <- if (occasion) spec$occasion_index else rep(1L, n)
      person(vapply(seq_len(n_slots), function(s) expected * (slot == s), numeric(n)))
    }))
  }
  if (.mixture_zero_inflated(spec$family)) {
    probability <- .mixture_inflation_probability(expanded, params)
    zero_density <- exp(.gi_count_log_density(expanded, params, eta))
    zero <- expanded$y == 0
    row_score <- -probability
    row_score[zero, ] <- (probability * (1 - probability) * (1 - zero_density) /
                            (probability + (1 - probability) * zero_density))[zero, ]
    expected <- vapply(seq_len(n_classes), function(k) collapse(row_score[, k], k),
                       numeric(n))
    expected <- matrix(expected, n, n_classes)
    blocks$inflation <- person(expected)
    if (.mixture_inflation_regressed(spec)) {
      blocks$slopes <- person(spec$inflation_x * rowSums(expected))
    }
  }
  do.call(cbind, unname(blocks))
}

#' Row derivatives of the log density in the log variance or log dispersion
#' @return A rows-by-classes matrix.
#' @noRd
.gi_log_dispersion_scores <- function(spec, params, eta) {
  dispersion <- .gi_dispersion(spec, params, eta)
  if (.mixture_normal(spec$family)) {
    # d / d log sigma^2 = (z^2 - 1) / 2 inside the bounds and -a lambda / 2
    # at a bound (a the standardized bound, lambda its inverse Mills ratio).
    sigma <- sqrt(dispersion)
    standardized <- (spec$y - eta) / sigma
    out <- (standardized^2 - 1) / 2
    sides <- list(list(rows = spec$y <= spec$bounds[["lower"]], sign = 1,
                       bound = spec$bounds[["lower"]]),
                  list(rows = spec$y >= spec$bounds[["upper"]], sign = -1,
                       bound = spec$bounds[["upper"]]))
    return(Reduce(function(current, side) {
      if (!any(side$rows)) return(current)
      a <- side$sign * (side$bound - eta[side$rows, , drop = FALSE]) /
        sigma[side$rows, , drop = FALSE]
      current[side$rows, ] <- -a * (.mixture_mills_excess(a) - a) / 2
      current
    }, sides, out))
  }
  mu <- exp(eta)
  # The stable derivative takes one dispersion per column: apply it to the
  # rows of each distinct dispersion of each class.
  score <- matrix(0, nrow(eta), ncol(eta))
  invisible(lapply(seq_len(ncol(eta)), function(k) {
    distinct <- unique(dispersion[, k])
    slot <- match(dispersion[, k], distinct)
    lapply(seq_along(distinct), function(s) {
      rows <- which(slot == s)
      score[rows, k] <<- .latents_negative_binomial_dispersion_derivatives(
        spec$y[rows], matrix(mu[rows, k], ncol = 1L), distinct[[s]])$score[, 1L]
    })
  }))
  if (.mixture_zero_inflated(spec$family)) {
    share <- .mixture_structural_zero(spec$y, .gi_count_log_density(spec, params, eta),
                                      .mixture_inflation_probability(spec, params))
    score <- (1 - share) * score
  }
  score
}
