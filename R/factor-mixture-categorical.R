# Factor mixture models of categorical indicators: mixture IRT, the mixed
# Rasch model and the random-effect latent class model.
#
# Within profile k a continuous factor f has a normal distribution with mean
# alpha_k and variance psi_k, and indicator j responds to the linear predictor
# lambda_kj f:
#
#   binary and ordinal, cumulative:  P(u > c | f) = F(lambda_kj f - tau_kjc)
#   ordinal, adjacent categories:    log P(u = c + 1 | f) / P(u = c | f)
#                                      = lambda_kj f - tau_kjc
#   count:                           u | f ~ Poisson(exp(nu_kj + lambda_kj f))
#
# with F the logistic distribution function: Mplus's threshold
# parameterization (a binary item has logit P(u = 2) = lambda f - tau), the
# graded response model and the generalized partial credit model within each
# profile. The indicators are independent given the profile and the factor.
# The factor is integrated out of every response pattern by the adaptive
# quadrature of R/quadrature.R, separately in each profile, and the profiles
# are summed:
#
#   L_i = sum_k pi_k integral N(f; alpha_k, psi_k) prod_j p(u_ij | f, k) df.
#
# One engine fits the restrictions that name the models:
#
# * mixture IRT (Mplus UG ex7.27; Mislevy & Verhelst, 1990): thresholds,
#   loadings and factor variance in every profile, factor means zero;
# * the mixed Rasch model (Rost, 1990), by marginal maximum likelihood with a
#   normal factor in each profile: every loading one;
# * the random-effect latent class model (Qu, Tan & Kutner, 1996; randomLCA
#   with `random = TRUE`): thresholds in every profile, loadings the same in
#   every profile (or not: randomLCA's `constload = FALSE`) and a standard
#   normal factor;
# * with thresholds equal across the profiles and factor means free, a
#   mixture of normal distributions of one IRT trait.
#
# Estimation: EM over the profiles and the factor together (Bock & Aitkin,
# 1981, with the profiles added): the E-step gives each pattern a posterior
# over (profile, node) pairs; the M-step is closed form for the profile
# proportions and the factor's mean and variance, and a Newton step on each
# indicator's own expected log likelihood for its thresholds and loadings (a
# generalized EM step). The nodes are placed again for each pattern and
# profile after every M-step, and a step that lowers the marginal likelihood
# there is halved. The start that wins is finished by Newton steps on the
# marginal likelihood, whose score is Fisher's identity on the nodes, and
# whose information (a difference quotient of the score) gives the standard
# errors.
#
# The search runs on a working scale (`.fmc_working()`): cumulative
# thresholds as a first one and log gaps, so that they cannot cross, with
# the log gaps and the log factor variances bounded below. A parameter on a
# bound, a response probability of zero in a profile and an empty profile
# are at the edge of their range: held, with the errors of the others
# conditional on them (R/factor-mixture-bounds.R).
#
# The integral is settled by `.fmc_quadrature_error()`: two successive
# doublings of the nodes and a bound from their spacing against the steepest
# response curve (Trefethen & Weideman, 2014).
#
# Bock, R. D., & Aitkin, M. (1981). Marginal maximum likelihood estimation of
# item parameters: Application of an EM algorithm. Psychometrika, 46, 443-459.
# Mislevy, R. J., & Verhelst, N. (1990). Modeling item responses when
# different subjects employ different solution strategies. Psychometrika, 55,
# 195-215.
# Qu, Y., Tan, M., & Kutner, M. H. (1996). Random effects models in latent
# class analysis for evaluating accuracy of diagnostic tests. Biometrics, 52,
# 797-810.
# Rost, J. (1990). Rasch models in latent classes: An integration of two
# approaches to item analysis. Applied Psychological Measurement, 14, 271-282.
# Trefethen, L. N., & Weideman, J. A. C. (2014). The exponentially convergent
# trapezoidal rule. SIAM Review, 56, 385-458.

# ---------------------------------------------------------------------------
# The parameters.

#' The parameters of a categorical factor mixture model and where they sit
#'
#' The packed vector holds, in order: the profile logits against the first
#' profile; each indicator's thresholds (a count's log-mean intercept), by
#' indicator, then profile, then threshold; the free loadings, by indicator
#' and then profile; the free factor means; the free log factor variances.
#'
#' Which are free follows from the switches:
#' * `intercepts`: `"varying"` gives each profile its own thresholds and fixes
#'   every factor mean at zero; `"equal"` shares the thresholds and frees the
#'   factor means of every profile but the first.
#' * `loadings`: `"equal"` (one loading per indicator), `"varying"` (one per
#'   indicator and profile) or `"rasch"` (every loading one).
#' * `factor_variances`: with free loadings, `"equal"` fixes the variance at
#'   one in every profile, and `"varying"` frees it in every profile and fixes
#'   the first indicator's loading at one instead (Mplus's parameterization);
#'   with Rasch loadings, `"equal"` is one free variance and `"varying"` one
#'   per profile.
#'
#' @param items Indicator names.
#' @param family `"binary"`, `"ordinal"` or `"count"` per indicator.
#' @param n_categories Categories per indicator (`NA` for a count).
#' @param n_profiles Number of profiles.
#' @param loadings,intercepts,factor_variances The switches, matched.
#' @param ordinal_model `"adjacent"` or `"cumulative"`.
#' @param blocks `NULL`, or the blocks of a two-level model (from
#'   `.fmb_blocks()`): positions in `items`, one vector per block, position
#'   `l` of every block the same item. Each free loading is then shared by
#'   the items at one position (named after the first block's item), and the
#'   block factor's log variance, `log_block_variance.shared`, is packed
#'   last.
#' @return A list with the arguments, `n` (the number of parameters),
#'   `names`, `logit_index` (one per profile, `NA` for the first),
#'   `threshold_index` (per indicator, profiles by thresholds),
#'   `loading_index` (profiles by indicators, `NA` where fixed),
#'   `mean_index` and `variance_index` (one per profile, `NA` where fixed),
#'   `block` (the block of each parameter), `n_thresholds`, `ordered_groups`
#'   (the positions of each set of ordered cumulative thresholds) and
#'   `working` (`FALSE`: the vector holds the thresholds themselves; see
#'   `.fmc_working()`); with blocks also `blocks`, `block_of` and
#'   `block_position` (per item) and `block_variance_index`.
#' @noRd
.fmc_spec <- function(items, family, n_categories, n_profiles,
                      loadings = "equal", intercepts = "varying",
                      factor_variances = "equal", ordinal_model = "adjacent",
                      blocks = NULL) {
  stopifnot(
    "`items` must name the indicators" = is.character(items) && length(items) >= 1L,
    "`family` must give a known family per indicator" =
      length(family) == length(items) && all(family %in% c("binary", "ordinal", "count")),
    "`n_categories` must give at least two categories per categorical indicator" =
      length(n_categories) == length(items) &&
      all(n_categories[family != "count"] >= 2L),
    "`n_profiles` must be a positive whole number" =
      length(n_profiles) == 1L && n_profiles >= 1 && n_profiles == round(n_profiles),
    "`loadings` must be \"equal\", \"varying\" or \"rasch\"" =
      loadings %in% c("equal", "varying", "rasch"),
    "`intercepts` must be \"varying\" or \"equal\"" = intercepts %in% c("varying", "equal"),
    "`factor_variances` must be \"equal\" or \"varying\"" =
      factor_variances %in% c("equal", "varying"),
    "`ordinal_model` must be \"adjacent\" or \"cumulative\"" =
      ordinal_model %in% c("adjacent", "cumulative"))
  n_profiles <- as.integer(n_profiles)
  n_items <- length(items)
  profiles <- paste0("profile_", seq_len(n_profiles))
  n_thresholds <- as.integer(ifelse(family == "count", 1L, n_categories - 1L))
  shared_thresholds <- identical(intercepts, "equal")
  rasch <- identical(loadings, "rasch")
  reference <- !rasch && identical(factor_variances, "varying")
  owner <- function(shared) if (shared) rep("shared", n_profiles) else profiles
  # Each block is a profiles-by-cells layout of labels: the same label in
  # every row is a shared parameter, `NA` a fixed one.
  logit_labels <- c(NA, sprintf("logit.%s", profiles[-1L]))
  threshold_labels <- lapply(seq_len(n_items), function(item) {
    who <- owner(shared_thresholds)
    if (family[item] == "count") {
      return(matrix(sprintf("intercept.%s.%s", who, items[item]), n_profiles, 1L))
    }
    outer(who, seq_len(n_thresholds[item]), function(holder, cut) {
      sprintf("threshold.%s.%s.%d", holder, items[item], cut)
    })
  })
  loading_labels <- if (rasch) {
    matrix(NA_character_, n_profiles, n_items)
  } else {
    labels <- outer(owner(identical(loadings, "equal")), items,
                    function(who, item) sprintf("loading.%s.%s", who, item))
    if (reference) labels[, 1L] <- NA_character_
    labels
  }
  if (!is.null(blocks)) {
    # The items at one position of the blocks share a loading.
    block_of <- rep(seq_along(blocks), lengths(blocks))[order(unlist(blocks))]
    block_position <- sequence(lengths(blocks))[order(unlist(blocks))]
    if (!rasch) {
      loading_labels[] <- rep(sprintf("loading.shared.%s", items[blocks[[1L]][block_position]]),
                              each = n_profiles)
    }
  }
  block_labels <- if (!is.null(blocks)) "log_block_variance.shared"
  mean_labels <- if (shared_thresholds) c(NA, sprintf("factor_mean.%s", profiles[-1L])) else
    rep(NA_character_, n_profiles)
  variance_labels <- if (rasch || reference) {
    sprintf("log_factor_variance.%s",
            owner(rasch && identical(factor_variances, "equal")))
  } else rep(NA_character_, n_profiles)
  # The packed order: logits, thresholds by indicator, loadings by indicator,
  # means, variances, the block variance. Within a block, labels in
  # first-appearance order.
  ordered <- c(logit_labels,
               unlist(lapply(threshold_labels, function(block) as.vector(t(block)))),
               as.vector(loading_labels), mean_labels, variance_labels, block_labels)
  names <- unique(ordered[!is.na(ordered)])
  position <- function(labels) {
    index <- match(labels, names)
    if (is.matrix(labels)) matrix(index, nrow(labels), ncol(labels)) else index
  }
  prefix <- sub("\\..*$", "", names)
  block <- c(logit = "logit", threshold = "threshold", intercept = "threshold",
             loading = "loading", factor_mean = "factor_mean",
             log_block_variance = "block_variance",
             log_factor_variance = "factor_variance")[prefix]
  stopifnot("every parameter belongs to one block" = !anyNA(block))
  threshold_index <- lapply(threshold_labels, position)
  # The ordered thresholds: one group of positions per cumulative-logit
  # indicator of three or more categories and holder (profile, or shared).
  ordered <- family == "ordinal" & identical(ordinal_model, "cumulative") &
    n_thresholds >= 2L
  ordered_groups <- unlist(lapply(which(ordered), function(item) {
    rows <- unique(threshold_index[[item]])
    lapply(seq_len(nrow(rows)), function(row) rows[row, ])
  }), recursive = FALSE)
  spec <- list(items = items, family = family, n_categories = as.integer(n_categories),
               n_profiles = n_profiles, n_items = n_items, n_thresholds = n_thresholds,
               loadings = loadings, intercepts = intercepts,
               factor_variances = factor_variances, ordinal_model = ordinal_model,
               reference = reference, rasch = rasch, names = names, n = length(names),
               block = unname(block), working = FALSE, ordered_groups = ordered_groups %||% list(),
               logit_index = position(logit_labels),
               threshold_index = threshold_index,
               loading_index = position(loading_labels),
               mean_index = position(mean_labels),
               variance_index = position(variance_labels))
  if (is.null(blocks)) return(spec)
  c(spec, list(blocks = blocks, block_of = block_of, block_position = block_position,
               block_variance_index = position(block_labels)))
}

#' Unpack a parameter vector
#' @param theta The packed parameters.
#' @param spec Result of `.fmc_spec()`.
#' @return A list with `log_pi` (one per profile), `thresholds` (per
#'   indicator, profiles by thresholds), `loadings` (profiles by indicators),
#'   `means` and `variances` (one per profile); with blocks also
#'   `block_variances` (one value).
#' @noRd
.fmc_unpack <- function(theta, spec) {
  if (isTRUE(spec$multi)) return(.fmq_unpack(theta, spec))
  stopifnot("`theta` must hold one value per parameter" =
              is.numeric(theta) && length(theta) == spec$n)
  theta <- unname(.fmc_natural(theta, spec))
  take <- function(index, fixed) {
    values <- theta[index]
    values[is.na(index)] <- fixed
    if (is.matrix(index)) matrix(values, nrow(index), ncol(index)) else values
  }
  logits <- take(spec$logit_index, 0)
  parameters <- list(log_pi = logits - .fmc_log_sum(logits),
                     thresholds = lapply(spec$threshold_index, take, fixed = 0),
                     loadings = take(spec$loading_index, 1),
                     means = take(spec$mean_index, 0),
                     variances = exp(take(spec$variance_index, 0)))
  if (!is.null(spec$block_variance_index)) {
    parameters$block_variances <- exp(theta[spec$block_variance_index])
  }
  parameters
}

#' Pack parameter blocks into one named vector
#' @param spec Result of `.fmc_spec()`.
#' @param parameters A list as `.fmc_unpack()` returns, with `pi` (profile
#'   proportions) in place of `log_pi` (and `block_variances` with blocks).
#' @return The named packed vector; a shared parameter takes the first
#'   profile's value.
#' @noRd
.fmc_pack <- function(spec, parameters) {
  if (isTRUE(spec$multi)) return(.fmq_pack(spec, parameters))
  cells <- rbind(
    data.frame(index = spec$logit_index, value = log(parameters$pi / parameters$pi[1L])),
    do.call(rbind, Map(function(index, values) {
      data.frame(index = as.vector(index), value = as.vector(values))
    }, spec$threshold_index, parameters$thresholds)),
    data.frame(index = as.vector(spec$loading_index), value = as.vector(parameters$loadings)),
    data.frame(index = spec$mean_index, value = parameters$means),
    data.frame(index = spec$variance_index, value = log(parameters$variances)))
  if (!is.null(spec$block_variance_index)) {
    cells <- rbind(cells, data.frame(index = spec$block_variance_index,
                                     value = log(parameters$block_variances)))
  }
  cells <- cells[!is.na(cells$index) & !duplicated(cells$index), , drop = FALSE]
  stopifnot("every parameter must be given a value" =
              setequal(cells$index, seq_len(spec$n)) && !anyNA(cells$value))
  theta <- numeric(spec$n)
  theta[cells$index] <- cells$value
  theta <- stats::setNames(theta, spec$names)
  if (isTRUE(spec$working)) .fmc_to_working(theta, spec) else theta
}

# ---------------------------------------------------------------------------
# The working scale: ordered thresholds as a first one and log gaps.

#' The specification on the scale the model is maximized on
#'
#' The thresholds of a cumulative-logit indicator must rise, `tau_1 < tau_2 <
#' ...`, and nothing in the likelihood holds them in order where a profile
#' has no response in the category between two of them: the two outer
#' categories are then fitted best by thresholds that cross, and the
#' "probabilities" add to more than one. The search therefore runs on the
#' first threshold and the logs of the gaps, `tau_m = tau_1 + sum_(j <= m)
#' exp(g_j)` (as `.lta_ordered_chart()` and the ordinal mixture regression
#' do), with each log gap bounded below by `.ordinal_min_log_gap`: a gap that
#' ends there is a category of probability zero, a boundary. Every other
#' parameter is its own working value; a free log factor variance is bounded
#' below by the log of `min_variance`. The fit reports the thresholds.
#' @param spec Result of `.fmc_spec()`.
#' @return `spec` with `working = TRUE`: `.fmc_unpack()` then reads a vector
#'   on the working scale.
#' @noRd
.fmc_working <- function(spec) {
  spec$working <- TRUE
  spec
}

#' Positions of the log gaps in a packed vector
#' @param spec Result of `.fmc_spec()`.
#' @return An integer vector (empty when no thresholds are ordered).
#' @noRd
.fmc_gap_positions <- function(spec) {
  as.integer(unlist(lapply(spec$ordered_groups, function(group) group[-1L])))
}

#' A working vector as thresholds
#' @param theta A packed vector, on the working scale when `spec$working`.
#' @param spec Result of `.fmc_spec()` or `.fmc_working()`.
#' @return The packed vector holding the thresholds themselves.
#' @noRd
.fmc_natural <- function(theta, spec) {
  if (isTRUE(spec$multi)) return(.fmq_natural(theta, spec))
  if (!isTRUE(spec$working) || length(spec$ordered_groups) == 0L) return(theta)
  Reduce(function(current, group) {
    current[group] <- theta[[group[1L]]] + c(0, cumsum(exp(theta[group[-1L]])))
    current
  }, spec$ordered_groups, theta)
}

#' Thresholds as a working vector
#'
#' Thresholds out of order, or closer than the smallest gap, are given that
#' gap.
#' @param theta A packed vector of thresholds and the other parameters.
#' @param spec Result of `.fmc_spec()`.
#' @return The vector on the working scale.
#' @noRd
.fmc_to_working <- function(theta, spec) {
  if (isTRUE(spec$multi)) return(.fmq_to_working(theta, spec))
  Reduce(function(current, group) {
    current[group[-1L]] <- pmax(log(pmax(diff(theta[group]), 0)), .ordinal_min_log_gap)
    current
  }, spec$ordered_groups, theta)
}

#' Derivatives of the thresholds in the working vector
#' @param theta A packed vector on the working scale.
#' @param spec Result of `.fmc_working()`.
#' @return The square matrix of `d natural / d working`, rows the reported
#'   parameters; the identity outside the ordered thresholds.
#' @noRd
.fmc_jacobian <- function(theta, spec) {
  if (isTRUE(spec$multi)) return(.fmq_jacobian(theta, spec))
  jacobian <- diag(spec$n)
  if (!isTRUE(spec$working)) return(jacobian)
  Reduce(function(current, group) {
    size <- length(group)
    scale <- c(1, exp(unname(theta[group[-1L]])))
    current[group, group] <- (row(diag(size)) >= col(diag(size))) *
      matrix(scale, size, size, byrow = TRUE)
    current
  }, spec$ordered_groups, jacobian)
}

#' Lower bounds of a packed vector
#' @param spec Result of `.fmc_spec()` or `.fmc_working()`.
#' @param min_factor_variance Lower bound of a free factor variance.
#' @return One bound per parameter, `-Inf` where there is none.
#' @noRd
.fmc_lower <- function(spec, min_factor_variance) {
  lower <- rep(-Inf, spec$n)
  lower[stats::na.omit(unique(spec$variance_index))] <- log(min_factor_variance)
  lower[spec$block_variance_index] <- log(min_factor_variance)
  if (isTRUE(spec$working)) lower[.fmc_gap_positions(spec)] <- .ordinal_min_log_gap
  if (isTRUE(spec$multi)) {
    # Several factors: on the working scale the bounded values are the logs
    # of the diagonal of a covariance matrix's Cholesky factor, standard
    # deviations.
    lower[.fmq_scale_positions(spec)] <-
      log(min_factor_variance) / (if (isTRUE(spec$working)) 2 else 1)
  }
  lower
}

#' Log of a sum of exponentials, of a vector
#' @param values A numeric vector.
#' @return A single number.
#' @noRd
.fmc_log_sum <- function(values) {
  top <- max(values)
  if (!is.finite(top)) return(top)
  top + log(sum(exp(values - top)))
}

# ---------------------------------------------------------------------------
# The indicators' densities.

#' The log density of one indicator along its linear predictor, with derivatives
#'
#' The derivatives are taken in the indicator's local parameters: the linear
#' predictor `lambda f` first, then its thresholds (a count's intercept).
#'
#' @param family `"binary"`, `"ordinal"` or `"count"`.
#' @param ordinal_model `"adjacent"` or `"cumulative"`; a binary indicator is
#'   the same under both.
#' @param response One response per pattern: a category code from 1, a
#'   count, or `NA`.
#' @param linear Patterns-by-nodes matrix of `lambda f`.
#' @param thresholds The indicator's thresholds in the profile (a count's
#'   intercept).
#' @param order `0` for the log density only, `1` with the first derivatives,
#'   `2` with the second as well.
#' @return A list with `log_density` (patterns by nodes, zero where the
#'   response is missing) and, by `order`, `first` (a list of matrices, one
#'   per local parameter) and `second` (a list of lists: `second[[a]][[b]]`).
#' @noRd
.fmc_density <- function(family, ordinal_model, response, linear, thresholds,
                         order = 0L) {
  observed <- !is.na(response)
  code <- ifelse(observed, response, 1)
  result <- if (identical(family, "count")) {
    .fmc_count_density(code, linear, thresholds, order)
  } else if (identical(family, "binary")) {
    .fmc_binary_density(code, linear, thresholds, order)
  } else if (identical(ordinal_model, "cumulative")) {
    .fmc_cumulative_density(code, linear, thresholds, order)
  } else {
    .fmc_adjacent_density(code, linear, thresholds, order)
  }
  # A missing response contributes nothing: its rows are set to zero (not
  # multiplied by it, which an infinite value at a node would survive as NaN).
  mask <- function(block) {
    block[!observed, ] <- 0
    block
  }
  result$log_density <- mask(result$log_density)
  if (order >= 1L) result$first <- lapply(result$first, mask)
  if (order >= 2L) result$second <- lapply(result$second, function(row) lapply(row, mask))
  result
}

#' `log(1 + exp(x))` without overflow
#' @noRd
.fmc_log1pexp <- function(x) pmax(x, 0) + log1p(exp(-abs(x)))

#' A symmetric list of lists from its upper triangle
#' @param size Number of local parameters.
#' @param entry A function of two positions `a <= b` returning a matrix.
#' @return `second[[a]][[b]]`, the same matrix at `[[b]][[a]]`.
#' @noRd
.fmc_symmetric <- function(size, entry) {
  upper <- lapply(seq_len(size), function(a) {
    lapply(seq_len(size), function(b) if (a <= b) entry(a, b))
  })
  lapply(seq_len(size), function(a) {
    lapply(seq_len(size), function(b) if (a <= b) upper[[a]][[b]] else upper[[b]][[a]])
  })
}

#' The logit model of a binary indicator: `logit P(u = 2) = lambda f - tau`
#' @inheritParams .fmc_density
#' @param code Category codes, one per pattern.
#' @noRd
.fmc_binary_density <- function(code, linear, thresholds, order) {
  x <- linear - thresholds[1L]
  y <- code - 1
  log_density <- y * x - .fmc_log1pexp(x)
  if (order < 1L) return(list(log_density = log_density))
  probability <- stats::plogis(x)
  residual <- y - probability
  result <- list(log_density = log_density, first = list(residual, -residual))
  if (order < 2L) return(result)
  spread <- probability * (1 - probability)
  result$second <- list(list(-spread, spread), list(spread, -spread))
  result
}

#' The cumulative logit model of an ordinal indicator
#'
#' A response in category `c` lies between the cut points `a = lambda f -
#' tau_(c-1)` (infinite for the first category) and `b = lambda f - tau_c`
#' (minus infinity for the last), `d = a - b` the gap between the two
#' thresholds: `P = F(a) - F(b) = F(a) (1 - F(b)) (1 - exp(-d))`, so
#'
#'   log P = log F(a) + log(1 - F(b)) + log(1 - exp(-d)),
#'
#' three terms with no cancellation between them, whatever the gap and
#' however far out the cut points are (`.ordinal_log1mexp()`). The
#' derivatives follow term by term, with `v(x) = F(x) (1 - F(x))`,
#' `r = 1 / expm1(d)` and `g = exp(-d) / (1 - exp(-d))^2`:
#'
#'   d/d(lambda f) = (1 - F(a)) - F(b)
#'   d/d tau_(c-1) = -(1 - F(a)) - r         d/d tau_c = F(b) + r
#'   second: (lambda f)^2: -v(a) - v(b); with tau_(c-1): v(a); with tau_c: v(b)
#'           tau_(c-1)^2: -v(a) - g; tau_c^2: -v(b) - g; mixed: g.
#'
#' Thresholds out of order (a gap that is not positive) give a log density
#' of minus infinity where a response lies between them.
#' @inheritParams .fmc_binary_density
#' @noRd
.fmc_cumulative_density <- function(code, linear, thresholds, order) {
  n_cuts <- length(thresholds)
  shape <- function(value) matrix(value, nrow(linear), ncol(linear))
  # The response has a cut point above (`a`) unless it is the first category
  # and one below (`b`) unless it is the last; recycled down the columns.
  has_a <- code > 1L
  has_b <- code <= n_cuts
  inside <- has_a & has_b
  upper_tau <- c(0, thresholds)[code]
  lower_tau <- c(thresholds, 0)[code]
  a <- linear - upper_tau
  b <- linear - lower_tau
  gap <- ifelse(inside, lower_tau - upper_tau, 1)
  log_density <- shape(-.fmc_log1pexp(-a) * has_a - .fmc_log1pexp(b) * has_b +
                         inside * .ordinal_log1mexp(gap))
  if (order < 1L) return(list(log_density = log_density))
  above_a <- shape(stats::plogis(a, lower.tail = FALSE) * has_a)
  below_b <- shape(stats::plogis(b) * has_b)
  # 1 / expm1(gap), without the overflow of a wide gap.
  decay <- exp(-gap)
  ratio <- inside * decay / -expm1(-gap)
  below <- lapply(seq_len(n_cuts), function(cut) code - 1L == cut)
  above <- lapply(seq_len(n_cuts), function(cut) code == cut)
  at_lower <- -above_a - ratio
  at_upper <- below_b + ratio
  result <- list(log_density = log_density,
                 first = c(list(above_a - below_b), lapply(seq_len(n_cuts), function(cut) {
                   at_lower * below[[cut]] + at_upper * above[[cut]]
                 })))
  if (order < 2L) return(result)
  spread_a <- shape(stats::dlogis(a) * has_a)
  spread_b <- shape(stats::dlogis(b) * has_b)
  curve <- inside * decay / expm1(-gap)^2
  # Local parameter 1 is the linear predictor; 1 + m is threshold m, the
  # lower threshold of a response m + 1 and the upper one of a response m.
  result$second <- .fmc_symmetric(n_cuts + 1L, function(i, j) {
    if (i == 1L && j == 1L) return(-spread_a - spread_b)
    if (i == 1L) return(spread_a * below[[j - 1L]] + spread_b * above[[j - 1L]])
    m <- i - 1L
    n <- j - 1L
    if (m == n) return((-spread_a - curve) * below[[m]] + (-spread_b - curve) * above[[m]])
    if (n == m + 1L) return(shape(curve * above[[n]]))
    shape(0)
  })
  result
}

#' The adjacent-category logit model of an ordinal indicator
#'
#' `log P(c) = (c - 1) lambda f - sum_(m < c) tau_m - log normaliser`: the
#' generalized partial credit model, an exponential family in the statistics
#' `T = (c - 1, -1(c > 1), ..., -1(c > C - 1))`, so the gradient is `T - E T`
#' and the Hessian `-Cov T`.
#' @inheritParams .fmc_binary_density
#' @noRd
.fmc_adjacent_density <- function(code, linear, thresholds, order) {
  scores <- seq_len(length(thresholds) + 1L) - 1L
  offsets <- c(0, -cumsum(thresholds))
  logits <- lapply(seq_along(scores), function(category) {
    scores[category] * linear + offsets[category]
  })
  top <- Reduce(pmax, logits)
  normaliser <- top + log(Reduce(`+`, lapply(logits, function(value) exp(value - top))))
  log_density <- scores[code] * linear + offsets[code] - normaliser
  if (order < 1L) return(list(log_density = log_density))
  probabilities <- lapply(logits, function(value) exp(value - normaliser))
  n_stats <- length(scores)
  # The statistics of each category: its score, then -1(c > m) per cut.
  statistic <- function(index, category) {
    if (index == 1L) scores[category] else -(category > index - 1L)
  }
  moment <- function(index) {
    Reduce(`+`, lapply(seq_along(scores), function(category) {
      statistic(index, category) * probabilities[[category]]
    }))
  }
  means <- lapply(seq_len(n_stats), moment)
  result <- list(log_density = log_density,
                 first = lapply(seq_len(n_stats), function(index) {
                   statistic(index, code) - means[[index]]
                 }))
  if (order < 2L) return(result)
  result$second <- .fmc_symmetric(n_stats, function(i, j) {
    product <- Reduce(`+`, lapply(seq_along(scores), function(category) {
      statistic(i, category) * statistic(j, category) * probabilities[[category]]
    }))
    -(product - means[[i]] * means[[j]])
  })
  result
}

#' The Poisson model of a count: `log E u = nu + lambda f`
#'
#' The log density is `stats::dpois(log = TRUE)`, which keeps its precision
#' for counts and means of any size (`u nu - exp(nu) - lgamma(u + 1)` loses
#' every digit near `u = 1e15`). Where the mean overflows the density is
#' zero, a log of minus infinity, and the derivatives (which only ever meet
#' a posterior weight of zero there) are those at a mean of 1e150;
#' where the mean underflows to zero the log density is `u (nu + lambda f) -
#' lgamma(u + 1)`.
#' @inheritParams .fmc_binary_density
#' @param code The counts.
#' @noRd
.fmc_count_density <- function(code, linear, thresholds, order) {
  predictor <- linear + thresholds[1L]
  mean <- exp(predictor)
  log_density <- matrix(stats::dpois(rep(code, times = ncol(linear)), mean, log = TRUE),
                        nrow(linear), ncol(linear))
  vanished <- mean <= 0
  if (any(vanished)) {
    log_density[vanished] <- (code * predictor - lgamma(code + 1))[vanished]
  }
  if (order < 1L) return(list(log_density = log_density))
  mean <- pmin(mean, 1e150)
  residual <- code - mean
  result <- list(log_density = log_density, first = list(residual, residual))
  if (order < 2L) return(result)
  result$second <- list(list(-mean, -mean), list(-mean, -mean))
  result
}

# ---------------------------------------------------------------------------
# The response patterns and the integration.

#' Reduce the rows to their distinct response patterns
#' @param values Rows-by-indicators matrix: category codes from 1, counts,
#'   or `NA`.
#' @param row_weights `NULL`, or one sampling weight per row.
#' @return A list with `values` (patterns by indicators), `weights` (rows,
#'   or summed sampling weights, per pattern), `squared_weights` (the sum of
#'   the squared weights per pattern, for the sandwich), `pattern_of_row`,
#'   `n_patterns` and `n_rows`.
#' @noRd
.fmc_design <- function(values, row_weights = NULL) {
  stopifnot("`values` must be a numeric matrix" = is.matrix(values) && is.numeric(values))
  row_weights <- row_weights %||% rep(1, nrow(values))
  # Each column is coded by the position of its values among its distinct
  # ones (`match()` compares numbers exactly, and `NA` with `NA`), and the
  # columns are folded in one at a time, the pattern so far and the next
  # code renumbered together: no value is ever written out as text, and no
  # code exceeds the number of rows.
  pattern_of_row <- Reduce(function(pattern, column) {
    code <- match(values[, column], unique(values[, column]))
    combined <- (pattern - 1) * max(code, 1L) + code
    match(combined, unique(combined))
  }, seq_len(ncol(values)), rep(1L, nrow(values)))
  first <- match(seq_len(max(pattern_of_row)), pattern_of_row)
  list(values = values[first, , drop = FALSE],
       weights = as.vector(rowsum(row_weights, pattern_of_row, reorder = TRUE)),
       squared_weights = as.vector(rowsum(row_weights^2, pattern_of_row, reorder = TRUE)),
       pattern_of_row = pattern_of_row, n_patterns = length(first),
       n_rows = nrow(values))
}

#' The log likelihood of every pattern in one profile at given factor values
#' @param profile The profile.
#' @param parameters Unpacked parameters.
#' @param spec Result of `.fmc_spec()`.
#' @param design Result of `.fmc_design()`.
#' @param f Patterns-by-nodes matrix of factor values.
#' @return The patterns-by-nodes matrix of `sum_j log p(u_ij | f)`.
#' @noRd
.fmc_conditional <- function(profile, parameters, spec, design, f) {
  Reduce(`+`, lapply(seq_len(spec$n_items), function(item) {
    .fmc_density(spec$family[item], spec$ordinal_model, design$values[, item],
                 parameters$loadings[profile, item] * f,
                 parameters$thresholds[[item]][profile, ])$log_density
  }))
}

#' Place each pattern's nodes in each profile
#'
#' The factor is standardized in each profile, `f = alpha_k + sqrt(psi_k)
#' eta`, and the nodes of every (pattern, profile) pair are placed on `eta`
#' at its own posterior mean and spread (`.quadrature_locate()`). The nodes
#' are then fixed in the units of `f`: the score and the M-step treat them
#' as given points carrying the weight `h N(f; alpha_k, psi_k)`, `h` their
#' spacing in those units.
#'
#' @param theta,spec,design As for `.fmc_evaluate()`.
#' @param rule Result of `.quadrature_rule()`.
#' @param start An earlier location on `eta`, or `NULL`.
#' @return A list with `location` (on `eta`, patterns stacked by profile),
#'   `f` (per profile, patterns by nodes) and `log_spacing` (per profile, one
#'   value per pattern).
#' @noRd
.fmc_place <- function(theta, spec, design, rule, start = NULL) {
  if (!is.null(spec$blocks)) return(.fmb_place(theta, spec, design, rule, start))
  if (isTRUE(spec$multi)) return(.fmq_place(theta, spec, design, rule, start))
  parameters <- .fmc_unpack(theta, spec)
  n_patterns <- design$n_patterns
  profiles <- seq_len(spec$n_profiles)
  spread <- sqrt(parameters$variances)
  rows_of <- function(profile) (profile - 1L) * n_patterns + seq_len(n_patterns)
  log_conditional <- function(eta) {
    do.call(rbind, lapply(profiles, function(profile) {
      f <- parameters$means[profile] + spread[profile] * eta[rows_of(profile), , drop = FALSE]
      .fmc_conditional(profile, parameters, spec, design, f)
    })) |>
      # A density of zero at a node (a count's mean that overflows) is a log
      # of minus infinity; the locator sums finite numbers, and the largest
      # negative one stands for it there. `NaN` passes through and is refused.
      pmax(-.Machine$double.xmax / 4)
  }
  usable <- !is.null(start) && length(start$centre) == n_patterns * spec$n_profiles
  location <- .quadrature_locate(log_conditional, n_patterns * spec$n_profiles, rule,
                                 start = if (usable) start)
  eta <- .quadrature_grid(location, rule)$eta
  list(location = location,
       f = lapply(profiles, function(profile) {
         parameters$means[profile] + spread[profile] * eta[rows_of(profile), , drop = FALSE]
       }),
       log_spacing = lapply(profiles, function(profile) {
         log(spread[profile] * location$scale[rows_of(profile)] * rule$spacing)
       }),
       n_nodes = length(rule$nodes))
}

#' The joint log density of the patterns, the profiles and the nodes
#'
#' One indicator at a time, so that no more than one patterns-by-nodes
#' matrix per profile is kept.
#' @param parameters Unpacked parameters.
#' @param spec,design,grid As for `.fmc_evaluate()`.
#' @return A list of patterns-by-nodes matrices, one per profile: `log pi_k +
#'   log N(f; alpha_k, psi_k) + log h + sum_j log p(u_ij | f, k)`. A density
#'   of zero at a node is `-Inf`; a value that is not a number, or a pattern
#'   with no density at any node of any profile, raises
#'   `latents_vanished_density`.
#' @noRd
.fmc_joint <- function(parameters, spec, design, grid) {
  joint <- lapply(seq_len(spec$n_profiles), function(profile) {
    f <- grid$f[[profile]]
    prior <- stats::dnorm(f, parameters$means[profile],
                          sqrt(parameters$variances[profile]), log = TRUE) +
      grid$log_spacing[[profile]]
    parameters$log_pi[profile] + prior +
      .fmc_conditional(profile, parameters, spec, design, f)
  })
  broken <- vapply(joint, function(block) anyNA(block) || any(block == Inf), logical(1))
  if (any(broken)) {
    stop(errorCondition(
      "The conditional likelihood is not finite at a quadrature point.",
      class = "latents_vanished_density", call = NULL))
  }
  joint
}

#' The marginal likelihood on placed nodes, with its posterior and scores
#'
#' The scores are assembled one indicator and one profile at a time: each
#' indicator's derivatives are reduced to one column per parameter as soon
#' as they are computed, so the memory in use is a few patterns-by-nodes
#' matrices beside the posterior, whatever the number of indicators.
#'
#' @param theta The packed parameters.
#' @param spec Result of `.fmc_spec()`.
#' @param design Result of `.fmc_design()`.
#' @param grid Result of `.fmc_place()`.
#' @param scores Whether to compute the patterns' scores.
#' @return A list with `log_likelihood` (per pattern), `posterior` (per
#'   profile, patterns by nodes: the joint posterior of the profile and the
#'   node), `profile_posterior` (patterns by profiles) and, with `scores`,
#'   `scores` (patterns by parameters, in the vector's own scale: the
#'   working one when `spec$working`).
#' @noRd
.fmc_evaluate <- function(theta, spec, design, grid, scores = TRUE) {
  if (!is.null(spec$blocks)) return(.fmb_evaluate(theta, spec, design, grid, scores))
  if (isTRUE(spec$multi)) return(.fmq_evaluate(theta, spec, design, grid, scores))
  parameters <- .fmc_unpack(theta, spec)
  profiles <- seq_len(spec$n_profiles)
  items <- seq_len(spec$n_items)
  joint <- .fmc_joint(parameters, spec, design, grid)
  log_likelihood <- .latents_log_sum_exp(do.call(cbind, joint))
  if (any(!is.finite(log_likelihood))) {
    stop(errorCondition(
      "A response pattern has no density at any quadrature point.",
      class = "latents_vanished_density", call = NULL))
  }
  posterior <- lapply(joint, function(block) exp(block - log_likelihood))
  profile_posterior <- vapply(posterior, rowSums, numeric(design$n_patterns))
  profile_posterior <- matrix(profile_posterior, design$n_patterns, spec$n_profiles)
  result <- list(log_likelihood = log_likelihood, posterior = posterior,
                 profile_posterior = profile_posterior)
  if (!scores) return(result)
  pi <- exp(parameters$log_pi)
  # Fisher's identity: each pattern's score is the posterior mean of the
  # complete-data score over its (profile, node) pairs. Each contribution is
  # one column with the position of the parameter it belongs to; shared
  # parameters collect the contributions of every profile.
  contributions <- unlist(lapply(profiles, function(profile) {
    weight <- posterior[[profile]]
    f <- grid$f[[profile]]
    centred <- f - parameters$means[profile]
    variance <- parameters$variances[profile]
    factor_part <- list(
      list(index = spec$logit_index[profile],
           value = profile_posterior[, profile] - pi[profile]),
      list(index = spec$mean_index[profile],
           value = rowSums(weight * centred) / variance),
      list(index = spec$variance_index[profile],
           value = rowSums(weight * (centred^2 / (2 * variance) - 0.5))))
    item_part <- unlist(lapply(items, function(item) {
      density <- .fmc_density(spec$family[item], spec$ordinal_model, design$values[, item],
                              parameters$loadings[profile, item] * f,
                              parameters$thresholds[[item]][profile, ], order = 1L)
      c(list(list(index = spec$loading_index[profile, item],
                  value = rowSums(weight * f * density$first[[1L]]))),
        Map(function(index, slope) list(index = index, value = rowSums(weight * slope)),
            spec$threshold_index[[item]][profile, ], density$first[-1L]))
    }), recursive = FALSE)
    c(factor_part, item_part)
  }), recursive = FALSE)
  contributions <- Filter(function(piece) !is.na(piece$index), contributions)
  index <- vapply(contributions, `[[`, integer(1), "index")
  values <- vapply(contributions, `[[`, numeric(design$n_patterns), "value")
  values <- matrix(values, design$n_patterns, length(contributions))
  mapping <- outer(index, seq_len(spec$n), `==`) + 0
  result$scores <- values %*% mapping
  # The chain rule to the working scale, where the vector is on it.
  if (isTRUE(spec$working) && length(spec$ordered_groups) > 0L) {
    result$scores <- result$scores %*% .fmc_jacobian(theta, spec)
  }
  colnames(result$scores) <- spec$names
  result
}

#' The log likelihood and score with the nodes placed for `theta`
#' @param theta,spec,design As for `.fmc_evaluate()`.
#' @param rule Result of `.quadrature_rule()`.
#' @param start An earlier location, or `NULL`.
#' @param scores Whether to compute the scores.
#' @return A list with `log_likelihood` (total), `score` (total, named, with
#'   `scores`), `evaluation` and `grid`.
#' @noRd
.fmc_at <- function(theta, spec, design, rule, start = NULL, scores = TRUE) {
  grid <- .fmc_place(theta, spec, design, rule, start)
  evaluation <- .fmc_evaluate(theta, spec, design, grid, scores = scores)
  list(log_likelihood = sum(design$weights * evaluation$log_likelihood),
       score = if (scores) colSums(design$weights * evaluation$scores),
       evaluation = evaluation, grid = grid)
}

#' The integration error of a rule at a point
#'
#' Two estimates, and the larger of them.
#'
#' The first is by refinement. The same placement is summed with twice and
#' with four times the nodes, and the two successive changes of each
#' pattern's log likelihood are added. One doubling alone can be fooled: the
#' error of an equally spaced sum is a Fourier series in the position of the
#' nodes against the integrand's steepest edge, a doubling removes the odd
#' harmonics, and at a phase where the first harmonic vanishes the sum and
#' its doubling agree to the last digit while both carry the second harmonic
#' (a binary item of loading 30 and threshold 14.0206 against a standard
#' normal factor: 41 and 81 nodes agree to 2e-16, 1.6e-4 from the integral).
#' The second doubling removes that harmonic and shows it.
#'
#' The second is a bound from the spacing. Along the factor an indicator's
#' response curve is analytic in a strip of half-width `pi / s` about the
#' real line, `s` its steepest slope in the linear predictor's factor: the
#' loading for a binary or cumulative item, the loading times the highest
#' score for adjacent categories, twice the loading for a count. A sum of
#' spacing `h` then has a relative error of the order of `2 exp(-2 pi^2 /
#' (s h))` (Trefethen & Weideman, 2014, theorem 5.1), which is charged to
#' each pattern in each profile by the profile's posterior weight. It holds
#' the spacing below the width of the steepest item wherever the pattern has
#' mass, whether or not the refinements happen to agree.
#'
#' The refinement is evaluated on blocks of patterns, so the memory it takes
#' does not grow with their number.
#' @param at Result of `.fmc_at()`.
#' @param theta,spec,design As for `.fmc_evaluate()`.
#' @param rule The rule `at` was evaluated on.
#' @return A single non-negative number, with the attributes `refinement`
#'   and `spacing` (the two estimates).
#' @references Trefethen, L. N., & Weideman, J. A. C. (2014). The
#'   exponentially convergent trapezoidal rule. SIAM Review, 56, 385-458.
#' @noRd
.fmc_quadrature_error <- function(at, theta, spec, design, rule) {
  if (!is.null(spec$blocks)) return(.fmb_quadrature_error(at, theta, spec, design, rule))
  if (isTRUE(spec$multi)) return(.fmq_quadrature_error(at, theta, spec, design, rule))
  parameters <- .fmc_unpack(theta, spec)
  finest <- .quadrature_double(.quadrature_double(rule))
  n_fine <- length(finest$nodes)
  n_patterns <- design$n_patterns
  block_size <- max(1L, .fmc_block_cells %/% (n_fine * spec$n_profiles))
  blocks <- split(seq_len(n_patterns), (seq_len(n_patterns) - 1L) %/% block_size)
  # The rule of `2^level` times the spacing is every `2^level`-th node of
  # the finest one, each carrying that many times its weight.
  thinned <- function(joint, stride) {
    keep <- seq(1L, n_fine, by = stride)
    .latents_log_sum_exp(do.call(cbind, lapply(joint, function(block) {
      block[, keep, drop = FALSE]
    }))) + log(stride)
  }
  refinement <- sum(vapply(blocks, function(rows) {
    part <- .fmc_subset(design, at$grid$location, rows, spec$n_profiles)
    grid <- .fmc_place_at(theta, spec, part$design, part$location, finest)
    joint <- .fmc_joint(parameters, spec, part$design, grid)
    levels <- vapply(c(4L, 2L, 1L), function(stride) thinned(joint, stride),
                     numeric(length(rows)))
    levels <- matrix(levels, length(rows), 3L)
    sum(part$design$weights * (abs(levels[, 1L] - levels[, 2L]) +
                                 abs(levels[, 2L] - levels[, 3L])))
  }, numeric(1)))
  slope <- .fmc_steepest(parameters, spec)
  bound <- vapply(seq_len(spec$n_profiles), function(profile) {
    reach <- slope[profile] * exp(at$grid$log_spacing[[profile]])
    ifelse(reach > 0, 2 * exp(-2 * pi^2 / reach), 0)
  }, numeric(n_patterns))
  bound <- matrix(bound, n_patterns, spec$n_profiles)
  spacing <- sum(design$weights * rowSums(at$evaluation$profile_posterior * bound))
  structure(max(refinement, spacing), refinement = refinement, spacing = spacing)
}

#' Cells of a patterns-by-nodes-by-profiles block evaluated at once
#' @noRd
.fmc_block_cells <- 2e6L

#' The steepest slope of the indicators' response curves in each profile
#' @param parameters Unpacked parameters.
#' @param spec Result of `.fmc_spec()`.
#' @return One value per profile: the largest, over the indicators, of the
#'   absolute loading times the indicator's steepness (the highest score of
#'   an adjacent-category item, two for a count, one otherwise).
#' @noRd
.fmc_steepest <- function(parameters, spec) {
  adjacent <- spec$family == "ordinal" & identical(spec$ordinal_model, "adjacent")
  steepness <- ifelse(adjacent, spec$n_categories - 1, ifelse(spec$family == "count", 2, 1))
  apply(abs(parameters$loadings), 1L, function(loading) max(loading * steepness))
}

#' Some patterns of a design, with their nodes' locations
#' @param design Result of `.fmc_design()`.
#' @param location A location on `eta`, patterns stacked by profile.
#' @param rows The patterns.
#' @param n_profiles Number of profiles.
#' @return A list with `design` and `location`, of those patterns.
#' @noRd
.fmc_subset <- function(design, location, rows, n_profiles) {
  stacked <- as.vector(outer(rows, (seq_len(n_profiles) - 1L) * design$n_patterns, `+`))
  list(design = list(values = design$values[rows, , drop = FALSE],
                     weights = design$weights[rows], n_patterns = length(rows)),
       location = list(centre = location$centre[stacked], scale = location$scale[stacked]))
}

#' Nodes of a rule at a given location, without placing them again
#' @param theta,spec,design As for `.fmc_place()`.
#' @param location A location on `eta`.
#' @param rule A quadrature rule.
#' @return As `.fmc_place()`.
#' @noRd
.fmc_place_at <- function(theta, spec, design, location, rule) {
  parameters <- .fmc_unpack(theta, spec)
  n_patterns <- design$n_patterns
  spread <- sqrt(parameters$variances)
  eta <- .quadrature_grid(location, rule)$eta
  rows_of <- function(profile) (profile - 1L) * n_patterns + seq_len(n_patterns)
  profiles <- seq_len(spec$n_profiles)
  list(location = location,
       f = lapply(profiles, function(profile) {
         parameters$means[profile] + spread[profile] * eta[rows_of(profile), , drop = FALSE]
       }),
       log_spacing = lapply(profiles, function(profile) {
         log(spread[profile] * location$scale[rows_of(profile)] * rule$spacing)
       }),
       n_nodes = length(rule$nodes))
}

# ---------------------------------------------------------------------------
# EM.

#' One indicator's expected complete-data log likelihood, gradient and Hessian
#'
#' The M-step objective of the indicator's thresholds and loadings, with the
#' posterior and the nodes held: `sum_i w_i sum_(k,q) r_ikq log p(u_ij |
#' lambda_kj f_ikq; tau_kj)`. In profile `k` the local parameters are the
#' loading (which multiplies `f` into the linear predictor) and the
#' thresholds; each maps to a position of the packed vector, or to none when
#' it is fixed.
#' @param values The values of the indicator's free parameters.
#' @param positions Their positions in the packed vector.
#' @param theta The packed vector the others are read from.
#' @param item The indicator.
#' @param spec,design,grid As for `.fmc_evaluate()`.
#' @param posterior From `.fmc_evaluate()`.
#' @param order `0` for the value, `2` with the gradient and Hessian.
#' @return A list with `value` and, by `order`, `gradient` and `hessian` (in
#'   the order of `positions`, on the working scale when `spec$working`).
#' @noRd
.fmc_item_objective <- function(values, positions, theta, item, spec, design, grid,
                                posterior, order = 2L) {
  theta[positions] <- values
  parameters <- .fmc_unpack(theta, spec)
  parts <- lapply(seq_len(spec$n_profiles), function(profile) {
    f <- grid$f[[profile]]
    density <- .fmc_density(spec$family[item], spec$ordinal_model, design$values[, item],
                            parameters$loadings[profile, item] * f,
                            parameters$thresholds[[item]][profile, ], order = order)
    weight <- design$weights * posterior[[profile]]
    value <- sum(weight * density$log_density)
    if (order < 1L) return(list(value = value))
    # The loading's derivatives carry a factor f per order; the local
    # parameters map to positions, a fixed one (position `NA`) to none.
    multiplier <- c(list(f), rep(list(1), length(density$first) - 1L))
    gradient <- vapply(seq_along(density$first), function(a) {
      sum(weight * multiplier[[a]] * density$first[[a]])
    }, numeric(1))
    local <- length(density$first)
    hessian <- matrix(vapply(seq_len(local * local), function(cell) {
      a <- (cell - 1L) %% local + 1L
      b <- (cell - 1L) %/% local + 1L
      sum(weight * multiplier[[a]] * multiplier[[b]] * density$second[[a]][[b]])
    }, numeric(1)), local, local)
    index <- c(spec$loading_index[profile, item], spec$threshold_index[[item]][profile, ])
    mapping <- outer(positions, index, function(at, to) !is.na(to) & at == to) + 0
    list(value = value, gradient = as.vector(mapping %*% gradient),
         hessian = mapping %*% hessian %*% t(mapping))
  })
  result <- list(value = sum(vapply(parts, `[[`, numeric(1), "value")))
  if (order < 1L) return(result)
  gradient <- Reduce(`+`, lapply(parts, `[[`, "gradient"))
  hessian <- Reduce(`+`, lapply(parts, `[[`, "hessian"))
  gaps <- positions %in% .fmc_gap_positions(spec)
  if (isTRUE(spec$working) && any(gaps)) {
    # The chain rule to the first threshold and the log gaps: a threshold's
    # second derivative in a log gap is the gap again, so the Hessian gains
    # the gradient on the diagonal of the gaps.
    jacobian <- .fmc_jacobian(theta, spec)[positions, positions, drop = FALSE]
    gradient <- as.vector(crossprod(jacobian, gradient))
    hessian <- crossprod(jacobian, hessian %*% jacobian) + diag(gradient * gaps, length(positions))
  }
  c(result, list(gradient = gradient, hessian = hessian))
}

#' The move of a Newton step inside lower bounds
#'
#' A parameter at its bound whose derivative points out of the parameter
#' space is held (the active set of a projected Newton method; Bertsekas,
#' 1982); the others take the Newton move of their own block of the
#' curvature, shifted until it is positive definite where it is not (a
#' Levenberg step).
#' @param values Current values.
#' @param gradient The gradient of the objective to raise.
#' @param curvature Minus its Hessian (or an information matrix).
#' @param lower Lower bounds, `-Inf` where there is none.
#' @param shift The relative size of the shift of a curvature that is not
#'   positive definite.
#' @return A list with `move` (zero for a held parameter) and `held`.
#' @references Bertsekas, D. P. (1982). Projected Newton methods for
#'   optimization problems with simple constraints. SIAM Journal on Control
#'   and Optimization, 20, 221-246.
#' @noRd
.fmc_bounded_move <- function(values, gradient, curvature, lower, shift = 1e-4) {
  held <- values <= lower & gradient < 0
  move <- numeric(length(values))
  if (all(held)) return(list(move = move, held = held))
  block <- curvature[!held, !held, drop = FALSE]
  block <- (block + t(block)) / 2
  spectrum <- eigen(block, symmetric = TRUE, only.values = TRUE)$values
  size <- max(1, abs(diag(block)))
  if (min(spectrum) <= 1e-8 * size) {
    block <- block + diag(abs(min(spectrum)) + shift * size, nrow(block))
  }
  move[!held] <- solve(block, gradient[!held])
  list(move = move, held = held)
}

#' A Newton step that raises the objective
#'
#' The move of `.fmc_bounded_move()`, cut at the bounds and halved until the
#' objective rises.
#' @param objective A function of the values and an order, returning
#'   `value` and, at order 2, `gradient` and `hessian`.
#' @param values Current values.
#' @param lower Their lower bounds.
#' @return The new values (the old ones if no step raised the objective).
#' @noRd
.fmc_newton_step <- function(objective, values, lower = rep(-Inf, length(values))) {
  current <- objective(values, 2L)
  if (!is.finite(current$value) || any(!is.finite(current$hessian))) return(values)
  move <- .fmc_bounded_move(values, current$gradient, -current$hessian, lower)$move
  # Step halving: each trial halves the last move; bounded at ten.
  halvings <- 0L
  repeat {
    proposal <- pmax(values + move, lower)
    trial <- objective(proposal, 0L)
    if (is.finite(trial$value) && trial$value >= current$value) return(proposal)
    halvings <- halvings + 1L
    if (halvings > 10L) return(values)
    move <- move / 2
  }
}

#' One M-step
#'
#' The profile proportions and the factor's means and variances in closed
#' form (the weighted moments of the nodes), then one Newton step for each
#' indicator's thresholds and loadings.
#' @param theta,spec,design,grid As for `.fmc_evaluate()`.
#' @param evaluation From `.fmc_evaluate()`.
#' @param min_factor_variance Lower bound of a free factor variance.
#' @return The new packed vector.
#' @noRd
.fmc_mstep <- function(theta, spec, design, grid, evaluation, min_factor_variance) {
  profiles <- seq_len(spec$n_profiles)
  weights <- design$weights
  lower <- .fmc_lower(spec, min_factor_variance)
  sizes <- colSums(weights * evaluation$profile_posterior)
  theta[spec$logit_index[-1L]] <- log(sizes[-1L] / sizes[1L])
  moment <- function(profile, power, centre = 0) {
    sum(weights * evaluation$posterior[[profile]] * (grid$f[[profile]] - centre)^power)
  }
  means <- vapply(profiles, function(profile) {
    if (is.na(spec$mean_index[profile])) 0 else moment(profile, 1) / sizes[profile]
  }, numeric(1))
  free_means <- !is.na(spec$mean_index)
  theta[spec$mean_index[free_means]] <- means[free_means]
  free_variances <- !is.na(spec$variance_index)
  if (any(free_variances)) {
    spread <- vapply(profiles, function(profile) moment(profile, 2, means[profile]),
                     numeric(1))
    # A shared variance pools its profiles' second moments.
    pooled <- rowsum(cbind(spread, sizes)[free_variances, , drop = FALSE],
                     spec$variance_index[free_variances])
    theta[as.integer(rownames(pooled))] <-
      log(pmax(pooled[, 1L] / pooled[, 2L], min_factor_variance))
  }
  Reduce(function(current, item) {
    positions <- sort(unique(stats::na.omit(c(as.vector(spec$threshold_index[[item]]),
                                              spec$loading_index[, item]))))
    objective <- function(values, order) {
      .fmc_item_objective(values, positions, current, item, spec, design, grid,
                          evaluation$posterior, order)
    }
    current[positions] <- .fmc_newton_step(objective, unname(current[positions]),
                                           lower[positions])
    current
  }, seq_len(spec$n_items), theta)
}

#' Run EM from one start
#'
#' Each iteration takes the M-step of the current nodes and posterior, then
#' places the nodes again and sums the marginal likelihood at the new
#' parameters. The M-step raises the expected log likelihood on the nodes it
#' was given, which the next placement need not preserve (with a loading
#' near 110 the likelihood fell by 8, 12 and 13 in successive iterations):
#' a step that lowers the marginal likelihood is halved, towards the last
#' iterate, until it does not, and EM stops where no part of it does. The
#' parameters returned are always the ones the returned log likelihood was
#' summed at, and no iterate has a lower one than its predecessor.
#' @param theta Starting values (named).
#' @param spec,design As for `.fmc_evaluate()`.
#' @param rule Result of `.quadrature_rule()`.
#' @param max_iter Maximum number of iterations; at zero the start is
#'   evaluated and returned.
#' @param tolerance Gain of the log likelihood below which EM has converged.
#' @param min_factor_variance Lower bound of a free factor variance.
#' @param location An earlier location of the nodes, or `NULL`.
#' @return A list with `theta`, `log_likelihood` (at `theta`), `converged`,
#'   `iterations`, `history` (the log likelihood at the start and after each
#'   iteration) and `location`.
#' @noRd
.fmc_em <- function(theta, spec, design, rule, max_iter, tolerance,
                    min_factor_variance, location = NULL) {
  if (!is.null(spec$blocks) || isTRUE(spec$multi)) {
    return(.fmb_ascent(theta, spec, design, rule, max_iter, tolerance,
                       min_factor_variance, location))
  }
  at <- .fmc_at(theta, spec, design, rule, start = location, scores = FALSE)
  state <- list(theta = theta, at = at, converged = FALSE, iterations = 0L,
                history = at$log_likelihood)
  # EM is a recursion on the last iterate; bounded by `max_iter`.
  while (!state$converged && state$iterations < max_iter) {
    target <- .fmc_mstep(state$theta, spec, design, state$at$grid, state$at$evaluation,
                         min_factor_variance)
    trial <- function(candidate) {
      tryCatch(c(.fmc_at(candidate, spec, design, rule, start = state$at$grid$location,
                         scores = FALSE), list(theta = candidate)),
               latents_vanished_density = function(condition) list(log_likelihood = -Inf))
    }
    proposal <- trial(target)
    halvings <- 0L
    # Step halving: each trial halves the last move; bounded at eight.
    while (proposal$log_likelihood < state$at$log_likelihood && halvings < 8L) {
      halvings <- halvings + 1L
      proposal <- trial(state$theta + (target - state$theta) / 2^halvings)
    }
    gain <- proposal$log_likelihood - state$at$log_likelihood
    if (gain < 0) break
    state$theta <- proposal$theta
    state$at <- proposal
    state$iterations <- state$iterations + 1L
    state$history <- c(state$history, proposal$log_likelihood)
    state$converged <- gain < tolerance
  }
  list(theta = state$theta, log_likelihood = state$at$log_likelihood,
       converged = state$converged, iterations = state$iterations,
       history = state$history, location = state$at$grid$location)
}

# ---------------------------------------------------------------------------
# Starts, the Newton finish and the search.

#' Starting values for one start
#'
#' A random soft partition of the patterns (each pattern's shares drawn from
#' a flat Dirichlet distribution and squared, so the profiles differ), from
#' which each profile's thresholds are read off its weighted response
#' proportions (a half added to every category); free loadings between 0.5
#' and 1.5, free factor variances between 0.5 and 2 and free factor means
#' standard normal. With blocks the start is `.fmb_start()`'s.
#' @param spec,design As for `.fmc_evaluate()`.
#' @return A named packed vector.
#' @noRd
.fmc_start <- function(spec, design) {
  if (!is.null(spec$blocks)) return(.fmb_start(spec, design))
  if (isTRUE(spec$multi)) return(.fmq_start(spec, design))
  n_profiles <- spec$n_profiles
  shares <- matrix(stats::rexp(design$n_patterns * n_profiles)^2,
                   design$n_patterns, n_profiles)
  shares <- shares / rowSums(shares)
  weighted <- design$weights * shares
  thresholds <- .fmc_start_thresholds(spec, design, weighted)
  sizes <- colSums(weighted)
  start <- list(pi = sizes / sum(sizes), thresholds = thresholds,
                loadings = matrix(stats::runif(n_profiles * spec$n_items, 0.5, 1.5),
                                  n_profiles, spec$n_items),
                means = c(0, stats::rnorm(n_profiles - 1L)),
                variances = stats::runif(n_profiles, 0.5, 2))
  .fmc_pack(spec, start)
}

#' Starting thresholds from a soft partition of the patterns
#' @param spec,design As for `.fmc_start()`.
#' @param weighted Patterns-by-profiles weights: each pattern's rows times
#'   its share of each profile.
#' @return Per indicator, a profiles-by-thresholds matrix (a count's log
#'   mean), read off each profile's weighted response proportions with a
#'   half added to every category; with shared thresholds, off the whole
#'   sample's.
#' @noRd
.fmc_start_thresholds <- function(spec, design, weighted) {
  n_profiles <- spec$n_profiles
  pooled <- identical(spec$intercepts, "equal")
  lapply(seq_len(spec$n_items), function(item) {
    response <- design$values[, item]
    observed <- !is.na(response)
    profile_values <- function(weight) {
      if (identical(spec$family[item], "count")) {
        return(log(max(sum(weight[observed] * response[observed]) /
                         sum(weight[observed]), 0.05)))
      }
      counts <- vapply(seq_len(spec$n_categories[item]), function(category) {
        sum(weight[observed & response == category])
      }, numeric(1)) + 0.5
      if (identical(spec$family[item], "ordinal") &&
          identical(spec$ordinal_model, "adjacent")) {
        return(log(counts[-length(counts)] / counts[-1L]))
      }
      cumulative <- cumsum(counts) / sum(counts)
      stats::qlogis(cumulative[-length(cumulative)])
    }
    rows <- lapply(seq_len(n_profiles), function(profile) {
      profile_values(if (pooled) design$weights else weighted[, profile])
    })
    matrix(unlist(rows), n_profiles, spec$n_thresholds[item], byrow = TRUE)
  })
}

#' Newton steps on the marginal likelihood
#'
#' The information is the central difference of the total score with the
#' nodes held where they are (`.inference_score_information()`). Each step
#' is the bounded move of `.fmc_bounded_move()`: a log factor variance or a
#' log gap at its lower bound whose score points below it is held there,
#' and the others move by their own block of the information; the step is
#' cut at the bounds and halved until the log likelihood, with the nodes
#' placed again, does not fall by more than the rule's own noise. The steps
#' stop once every score of a parameter that is not held is below
#' `score_tolerance`.
#' @param theta Starting values (named).
#' @param spec,design As for `.fmc_evaluate()`.
#' @param rule Result of `.quadrature_rule()`.
#' @param location An earlier location, or `NULL`.
#' @param max_steps Maximum number of steps; at zero the point is evaluated.
#' @param score_tolerance The steps stop once every free score is below it.
#' @param lower Lower bounds of the parameters.
#' @param scheme `"central"` or `"forward"` differences of the score.
#' @param information Whether to return the information at the last point.
#' @param edge `NULL`, or a function of a point giving the parameters at the
#'   edge of their range there (`.fmc_edge()`): the information is that of
#'   the others.
#' @return A list with `theta`, `at` (from `.fmc_at()`), `steps`,
#'   `max_score` (the largest absolute score of a parameter not held at a
#'   bound), `held` (which parameters are) and `information` (at the last
#'   point, zero in the rows and columns of the parameters at a bound or at
#'   the edge; `NULL` when not asked for, and when that of the others is not
#'   finite and positive definite).
#' @noRd
.fmc_newton <- function(theta, spec, design, rule, location, max_steps,
                        score_tolerance = 1e-7, lower = rep(-Inf, length(theta)),
                        scheme = c("central", "forward"), information = TRUE,
                        edge = NULL) {
  scheme <- match.arg(scheme)
  total_score <- function(candidate, grid) {
    evaluation <- .fmc_evaluate(candidate, spec, design, grid)
    stats::setNames(colSums(design$weights * evaluation$scores), names(candidate))
  }
  # The information by differences of the score: central differences for
  # the reported fit; forward ones, half the evaluations, for the steps of
  # the search, where only the direction is needed. Where a difference step
  # meets no density there is none: Newton's method stops there and the fit
  # reports its score.
  information_at <- function(point, at) {
    result <- tryCatch(if (identical(scheme, "central")) {
      .inference_score_information(function(candidate) total_score(candidate, at$grid),
                                   point, step = 1e-4, scheme = "central", h_rule = "plus1")
    } else {
      base <- total_score(point, at$grid)
      columns <- vapply(seq_along(point), function(j) {
        h <- 1e-5 * (1 + abs(point[[j]]))
        moved <- point
        moved[j] <- moved[j] + h
        (total_score(moved, at$grid) - base) / h
      }, numeric(length(point)))
      -(columns + t(columns)) / 2
    }, latents_vanished_density = function(condition) NULL)
    if (is.null(result) || any(!is.finite(result))) return(NULL)
    result
  }
  # The information of the parameters that are not held.
  free_information <- function(point, at, out) {
    found <- tryCatch(.inference_score_information(function(free) {
      total_score(replace(point, !out, free), at$grid)[!out]
    }, point[!out], step = 1e-4, scheme = "central", h_rule = "plus1"),
    latents_vanished_density = function(condition) NULL)
    if (is.null(found) || any(!is.finite(found))) return(NULL)
    full <- matrix(0, length(point), length(point),
                   dimnames = list(names(point), names(point)))
    full[!out, !out] <- found
    full
  }
  positive <- function(matrix) {
    if (is.null(matrix)) return(FALSE)
    values <- eigen(matrix, symmetric = TRUE, only.values = TRUE)$values
    min(values) > .fmc_singular_ratio * max(values)
  }
  held_at <- function(point, at) point <= lower & at$score < 0
  free_score <- function(point, at) max(abs(at$score[!held_at(point, at)]), 0)
  trial <- function(candidate, at) {
    tryCatch(.fmc_at(candidate, spec, design, rule, start = at$grid$location),
             latents_vanished_density = function(condition) list(log_likelihood = -Inf))
  }
  theta <- pmax(theta, lower)
  at <- .fmc_at(theta, spec, design, rule, start = location)
  current <- NULL
  steps <- 0L
  improving <- TRUE
  # Newton's method is a recursion on the current point; bounded by
  # `max_steps`.
  while (improving && steps < max_steps && free_score(theta, at) > score_tolerance) {
    current <- information_at(theta, at)
    if (is.null(current)) break
    move <- .fmc_bounded_move(theta, at$score, current, lower, shift = 1e-3)$move
    proposal <- trial(pmax(theta + move, lower), at)
    halvings <- 0L
    # Step halving: each trial halves the last move.
    while (proposal$log_likelihood < at$log_likelihood - 1e-9 && halvings < 10L) {
      halvings <- halvings + 1L
      move <- move / 2
      proposal <- trial(pmax(theta + move, lower), at)
    }
    improving <- proposal$log_likelihood >= at$log_likelihood - 1e-9
    if (improving) {
      theta <- pmax(theta + move, lower)
      at <- proposal
      steps <- steps + 1L
      current <- NULL
    }
  }
  held <- held_at(theta, at)
  out <- held | if (is.null(edge)) FALSE else edge(theta)
  last <- if (information && !any(out)) current %||% information_at(theta, at) else
    if (information && !all(out)) free_information(theta, at, out)
  proper <- positive(if (is.null(last)) NULL else last[!out, !out, drop = FALSE])
  list(theta = theta, at = at, steps = steps, max_score = free_score(theta, at),
       held = held, information = if (proper) last)
}

#' The smallest ratio of the information's eigenvalues that counts as rank
#'
#' The information is a difference quotient of scores summed on nodes: its
#' eigenvalues carry a relative noise near 1e-8, so a smallest one below
#' that fraction of the largest cannot be told from zero.
#' @noRd
.fmc_singular_ratio <- 1e-8

#' The size a rule is reported and compared by
#' @param rule An equally spaced rule (`.quadrature_rule()`), or with several
#'   factors a product or Monte Carlo rule (`.agh_rule()`,
#'   `.agh_rule_monte_carlo()`).
#' @return The nodes of an equally spaced rule; the points per factor of a
#'   product rule; the draws of a Monte Carlo rule.
#' @noRd
.fmc_rule_size <- function(rule) {
  if (is.null(rule$n_random)) length(rule$nodes) else rule$n_points
}

#' The size of the next finer rule
#' @param rule A rule, as for `.fmc_rule_size()`.
#' @return `2 n - 1` for an equally spaced rule of `n` nodes; with several
#'   factors `.fmq_finer_size()`.
#' @noRd
.fmc_finer_size <- function(rule) {
  if (is.null(rule$n_random)) 2L * length(rule$nodes) - 1L else .fmq_finer_size(rule)
}

#' The next finer rule
#' @param rule A rule, as for `.fmc_rule_size()`.
#' @return The rule of `.fmc_finer_size()`.
#' @noRd
.fmc_finer <- function(rule) {
  if (is.null(rule$n_random)) .quadrature_double(rule) else .fmq_finer(rule)
}

#' The rule of a given size
#' @param size A size, as `.fmc_rule_size()` reports it.
#' @param rule The fit's first rule, which says what kind of rule it is.
#' @return The rule of that kind and size.
#' @noRd
.fmc_rule_sized <- function(size, rule) {
  if (is.null(rule$n_random)) return(.quadrature_rule(size))
  if (identical(rule$method, "montecarlo") || size == rule$n_points) return(rule)
  .agh_rule(size, rule$n_random)
}

#' Newton steps a start may take on one rule during the search
#'
#' Thirty with one factor. With several factors ten: each step differences
#' the score once per parameter on a product rule, a start near a regular
#' maximum is there in fewer (none to seven in the kit
#' fmm-categorical-multifactor), and a start that runs off to a boundary
#' took all thirty on each rule without converging. The selected start's
#' final steps (`.fmc_settle()`) are thirty for every model.
#' @param spec The fit's specification.
#' @return A whole number.
#' @noRd
.fmc_search_steps <- function(spec) if (isTRUE(spec$multi)) 10L else 30L

#' Fit one start: EM, then Newton steps
#' @param theta Starting values.
#' @param context The fit's settings (`spec`, `design`, `rule`, `max_iter`,
#'   `em_tolerance`, `min_factor_variance`, `lower`, `score_tolerance`).
#' @param iterations EM iterations allowed (fewer while screening).
#' @param finish Whether to take the Newton steps.
#' @param location An earlier location, or `NULL`.
#' @return A list with `theta`, `log_likelihood` (at `theta`), `converged`,
#'   `iterations`, `newton_steps`, `max_score`, `location` and `history`.
#'   With `max_iter = 0` the start is evaluated and nothing is moved.
#' @noRd
.fmc_run_start <- function(theta, context, iterations, finish, location = NULL) {
  em <- .fmc_em(theta, context$spec, context$design, context$rule, iterations,
                context$em_tolerance, context$min_factor_variance, location)
  if (!finish) {
    return(c(em[c("theta", "log_likelihood", "iterations", "location", "history")],
             list(converged = FALSE, newton_steps = 0L, max_score = NA_real_)))
  }
  # On too coarse a rule the quadrature sum can be raised by sharpening the
  # response curves between the nodes, an error of integration rather than a
  # better fit: while the rule's error is above the search's accuracy, EM and
  # the Newton steps go on with twice the nodes, up to `search_nodes`. A
  # start still unsettled there is not counted as converged.
  estimated <- context$max_iter > 0L
  state <- list(rule = context$rule, theta = em$theta, location = em$location,
                iterations = em$iterations, history = em$history, steps = 0L,
                error = Inf)
  repeat {
    newton <- .fmc_newton(state$theta, context$spec, context$design, state$rule,
                          state$location,
                          max_steps = if (estimated) .fmc_search_steps(context$spec) else 0L,
                          score_tolerance = context$score_tolerance, lower = context$lower,
                          scheme = "forward", information = FALSE)
    error <- .fmc_quadrature_error(newton$at, newton$theta, context$spec,
                                   context$design, state$rule)
    state$theta <- newton$theta
    state$location <- newton$at$grid$location
    state$steps <- state$steps + newton$steps
    state$history <- c(state$history, newton$at$log_likelihood)
    finer <- .fmc_finer_size(state$rule)
    if (!estimated || error <= context$search_accuracy || finer > context$search_nodes) break
    # Several factors: a finer rule that does not halve the error is not
    # converging (`.fmq_stalled()`), and the start is left unsettled.
    if (.fmq_stalled(context$spec, error, state$error)) break
    state$error <- error
    state$rule <- .fmc_finer(state$rule)
    more <- .fmc_em(state$theta, context$spec, context$design, state$rule,
                    max(0L, iterations - state$iterations), context$em_tolerance,
                    context$min_factor_variance, state$location)
    state$theta <- more$theta
    state$location <- more$location
    state$iterations <- state$iterations + more$iterations
    state$history <- c(state$history, more$history)
  }
  list(theta = state$theta, log_likelihood = newton$at$log_likelihood,
       quadrature_error = as.numeric(error), n_nodes = .fmc_rule_size(state$rule),
       converged = estimated && newton$max_score <= context$score_tolerance &&
         error <= context$search_accuracy,
       iterations = state$iterations, newton_steps = state$steps,
       max_score = newton$max_score, location = state$location,
       history = state$history)
}

#' A categorical factor mixture's replicate start: the full-sample estimates
#'
#' The fit's estimates (thresholds themselves) are put on the working scale
#' and run through the screening EM iterations.
#' @param context The replicate's settings.
#' @param attempt The search's wrapper of one run.
#' @return The screened run from the estimates, or `NULL`: outside a
#'   replicate's fit, for a model that is not the fit's or is not estimated
#'   (`max_iter = 0`), and where the run from the estimates fails; the
#'   replicate then has the starts of the fit.
#' @noRd
.fmc_replicate_start <- function(context, attempt) {
  fit <- .latents_replicate_warm("latents_fmm_categorical")
  if (is.null(fit) || is.null(fit$coefficients) || context$max_iter <= 0L) return(NULL)
  spec <- context$spec
  same <- function(name) identical(spec[[name]], fit$spec[[name]])
  if (!all(vapply(c("names", "family", "n_categories", "ordinal_model", "ordered_groups",
                    "blocks"), same, logical(1)))) return(NULL)
  run <- tryCatch({
    theta <- pmax(.fmc_to_working(fit$coefficients, spec), context$lower)
    stopifnot(all(is.finite(theta)))
    attempt(function() {
      .fmc_run_start(theta, context, min(context$screen_iter, context$max_iter),
                     finish = FALSE)
    })
  }, error = \(condition) NULL)
  if (is.null(run) || !is.null(run$error) || !isTRUE(is.finite(run$log_likelihood))) {
    return(NULL)
  }
  .latents_replicate_taken()
  run
}

#' The emEM search over random starts
#'
#' `n_screen` random starts run `screen_iter` EM iterations each; the
#' `n_starts` whose parameters then have the highest log likelihoods continue
#' EM until an iteration gains less than `em_tolerance`, and are finished by
#' Newton steps (Mplus's `STARTS = n_screen n_starts; STITERATIONS =
#' screen_iter`, with Newton steps in place of Mplus's quasi-Newton). A start
#' that fails (a likelihood that vanishes at every node) is recorded with its
#' message.
#' @param context The fit's settings.
#' @return A list with `attempts` (the finished starts), `table` (one row per
#'   screened start) and `best` (the position of the selected attempt).
#'   Raises `latents_failed_starts` when no start can be reported.
#' @noRd
.fmc_search <- function(context) {
  attempt <- function(run) {
    tryCatch(run(), latents_vanished_density = function(condition) {
      list(error = conditionMessage(condition))
    })
  }
  # A replicate of a fit (replicate weights, a bootstrap sample, a Monte
  # Carlo draw) has one start, the fit's estimates (R/replicate-weights.R);
  # its profiles keep the numbers of the fit's.
  warm <- .fmc_replicate_start(context, attempt)
  screened <- if (!is.null(warm)) list(warm) else lapply(seq_len(context$n_screen), function(start) {
    attempt(function() {
      .fmc_run_start(.fmc_start(context$spec, context$design), context,
                     min(context$screen_iter, context$max_iter), finish = FALSE)
    })
  })
  screen_value <- vapply(screened, function(entry) {
    entry$log_likelihood %||% NA_real_
  }, numeric(1))
  ranked <- order(-screen_value, seq_along(screen_value), na.last = NA)
  kept <- utils::head(ranked, context$n_starts)
  finished <- lapply(kept, function(start) {
    entry <- screened[[start]]
    attempt(function() {
      .fmc_run_start(entry$theta, context,
                     max(0L, context$max_iter - entry$iterations), finish = TRUE,
                     location = entry$location)
    })
  })
  value <- vapply(finished, function(entry) entry$log_likelihood %||% NA_real_, numeric(1))
  converged <- vapply(finished, function(entry) isTRUE(entry$converged), logical(1))
  settled <- vapply(finished, function(entry) {
    isTRUE(entry$quadrature_error <= context$search_accuracy)
  }, logical(1))
  # Converged starts first; else those whose integral is settled; else any.
  eligible <- if (identical(context$select_start, "converged") && any(converged)) {
    converged
  } else if (any(settled & !is.na(value))) settled & !is.na(value) else !is.na(value)
  if (!any(eligible)) {
    messages <- unique(unlist(lapply(c(screened, finished), `[[`, "error")))
    stop(errorCondition(sprintf(
      "Every start failed: %s", paste(messages %||% "no start finished.", collapse = " ")),
      class = c("latents_all_starts_failed", "latents_failed_starts"), call = NULL))
  }
  best <- which(eligible)[which.max(value[eligible])]
  table <- data.frame(
    start = seq_along(screened), screen_log_likelihood = screen_value,
    log_likelihood = NA_real_, converged = FALSE, iterations = NA_integer_,
    newton_steps = NA_integer_, quadrature_error = NA_real_,
    error = vapply(screened, function(entry) {
      entry$error %||% NA_character_
    }, character(1)), selected = FALSE)
  table$log_likelihood[kept] <- value
  table$converged[kept] <- converged
  table$iterations[kept] <- vapply(finished, function(entry) {
    as.integer(entry$iterations %||% NA_integer_)
  }, integer(1))
  table$newton_steps[kept] <- vapply(finished, function(entry) {
    as.integer(entry$newton_steps %||% NA_integer_)
  }, integer(1))
  table$quadrature_error[kept] <- vapply(finished, function(entry) {
    entry$quadrature_error %||% NA_real_
  }, numeric(1))
  table$error[kept] <- vapply(finished, function(entry) entry$error %||% NA_character_,
                              character(1))
  table$selected[kept[best]] <- TRUE
  list(attempts = finished, table = table, best = best)
}

#' Settle the integration of the selected start and finish it
#'
#' The rule is doubled, from the placement at hand, until its error
#' (`.fmc_quadrature_error()`) is below `accuracy`; on the settled rule the
#' Newton steps are taken again, so that the reported maximum and its
#' information are those of the settled integral. With `max_iter = 0`
#' nothing is moved.
#'
#' Each bounded parameter that is not held at its bound is then tried
#' there: on the log scale the score of a variance or a gap vanishes as the
#' parameter does, so Newton's method can stop short of a maximum that lies
#' on the bound. Where the log likelihood at the bound is no lower, the
#' parameter is put there and the others are maximized again.
#' @param attempt The selected attempt.
#' @param context The fit's settings.
#' @return A list with `theta`, `at`, `information`, `max_score`, `held`,
#'   `edge` (`.fmc_edge()`), `newton_steps`, `n_nodes` and `quadrature_error`.
#' @noRd
.fmc_settle <- function(attempt, context) {
  spec <- context$spec
  design <- context$design
  rule <- if (is.null(attempt$n_nodes)) context$rule else
    .fmc_rule_sized(attempt$n_nodes, context$rule)
  theta <- attempt$theta
  at <- .fmc_at(theta, spec, design, rule, start = attempt$location, scores = FALSE)
  error <- .fmc_quadrature_error(at, theta, spec, design, rule)
  # Each doubling starts from the last placement; bounded by `max_nodes`.
  previous <- Inf
  while (error > context$accuracy && .fmc_finer_size(rule) <= context$max_nodes &&
         !.fmq_stalled(spec, error, previous)) {
    previous <- error
    rule <- .fmc_finer(rule)
    at <- .fmc_at(theta, spec, design, rule, start = at$grid$location, scores = FALSE)
    error <- .fmc_quadrature_error(at, theta, spec, design, rule)
  }
  estimated <- context$max_iter > 0L
  edge <- function(point) .fmc_edge(point, spec, context$min_factor_variance)
  finish <- function(point, location, tolerance = context$score_tolerance) {
    .fmc_newton(point, spec, design, rule, location,
                max_steps = if (estimated) 30L else 0L,
                score_tolerance = tolerance, lower = context$lower,
                edge = if (estimated) function(point) edge(point)$held)
  }
  newton <- finish(theta, at$grid$location)
  steps <- newton$steps
  # A probability on its way to zero is followed there, so that the edge is
  # recognized whatever the sample size.
  if (estimated && .fmc_running_off(newton$theta, spec, design,
                                    newton$at$evaluation$profile_posterior,
                                    newton$at$score)) {
    newton <- finish(newton$theta, newton$at$grid$location, context$score_tolerance / 1e4)
    steps <- steps + newton$steps
  }
  if (estimated) {
    # The bounds, and a correlation near one on its way there.
    bound <- if (isTRUE(spec$multi)) {
      .fmq_correlation_bound(newton$theta, spec, context$min_factor_variance)
    } else rep(NA_real_, length(newton$theta))
    bound <- ifelse(is.finite(context$lower), context$lower, bound)
    bounded <- which(is.finite(bound) & !newton$held)
    moved <- Reduce(function(state, position) {
      candidate <- state$theta
      candidate[position] <- bound[position]
      value <- tryCatch(
        .fmc_at(candidate, spec, design, rule, start = newton$at$grid$location,
                scores = FALSE)$log_likelihood,
        latents_vanished_density = function(condition) -Inf)
      if (value >= state$value) list(theta = candidate, value = value) else state
    }, bounded, list(theta = newton$theta, value = newton$at$log_likelihood))
    if (!identical(moved$theta, newton$theta)) {
      newton <- finish(moved$theta, newton$at$grid$location)
      steps <- steps + newton$steps
    }
  }
  list(theta = newton$theta, at = newton$at, information = newton$information,
       max_score = newton$max_score, held = newton$held, edge = edge(newton$theta),
       newton_steps = steps, n_nodes = .fmc_rule_size(rule),
       quadrature_error = as.numeric(.fmc_quadrature_error(newton$at, newton$theta, spec,
                                                           design, rule)))
}

#' Turn a free loading's sign so that the loadings sum to a positive number
#'
#' With the factor's variance fixed at one and its means at zero, the
#' likelihood is the same when a profile's loadings all change sign (and the
#' factor with them); with shared loadings and free factor means, when every
#' loading and every factor mean does. A reference loading or Rasch loadings
#' leave no sign free.
#' @param theta The packed vector.
#' @param spec Result of `.fmc_spec()`.
#' @return `theta`, with each free sign turned positive.
#' @noRd
.fmc_canonical_sign <- function(theta, spec) {
  if (isTRUE(spec$multi)) return(.fmq_canonical_sign(theta, spec))
  if (spec$rasch || spec$reference) return(theta)
  groups <- if (identical(spec$loadings, "varying")) {
    lapply(seq_len(spec$n_profiles), function(profile) {
      stats::na.omit(spec$loading_index[profile, ])
    })
  } else list(c(stats::na.omit(spec$loading_index[1L, ]), stats::na.omit(spec$mean_index)))
  Reduce(function(current, positions) {
    loadings <- intersect(positions, which(spec$block == "loading"))
    if (sum(current[loadings]) < 0) current[positions] <- -current[positions]
    current
  }, groups, theta)
}

#' Whether a model of categorical indicators is locally identified
#'
#' Complete responses to categorical indicators fall in a finite table, and
#' the model is a map from its parameters to the table's probabilities. It
#' is locally identified where the Jacobian of that map has full column rank
#' (Goodman, 1974; McHugh, 1956), and the rank at a generic point is the
#' rank almost everywhere: it is computed at one fixed point with unequal
#' values in every block, from the scores of every cell (`P_c d log P_c / d
#' theta`, on 81 nodes). A count of parameters against cells does not see
#' the deficiency: three binary items in two Rasch profiles with equal
#' thresholds have six parameters and seven free cells, and a Jacobian of
#' rank five, because a Rasch profile's table depends on the factor only
#' through the distribution of the total score.
#'
#' Checked for tables of up to 4096 cells; models with a count indicator
#' (whose table is not finite) and larger tables are not judged, nor are
#' those `.fmq_jacobian_rank()` leaves out with several factors. A model
#' that is not judged is fitted, and its fit says that it was not
#' (`identification_checked`): no rank is not a rank that passed.
#' @param spec Result of `.fmc_spec()`.
#' @return Invisibly, whether the model was judged. Raises
#'   `latents_not_identified` when the Jacobian is rank deficient.
#' @references Goodman, L. A. (1974). Exploratory latent structure analysis
#'   using both identifiable and unidentifiable models. Biometrika, 61,
#'   215-231.
#'
#'   McHugh, R. B. (1956). Efficient estimation and local identification in
#'   latent class analysis. Psychometrika, 21, 331-347.
#' @noRd
.fmc_check_identified <- function(spec) {
  rank <- .fmc_jacobian_rank(spec)
  if (is.na(rank) || rank >= spec$n) return(invisible(!is.na(rank)))
  stop(errorCondition(sprintf(paste(
    "This model is not identified: its %d parameters move the probabilities",
    "of the response patterns in only %d directions, so different parameter",
    "values give the same likelihood. Restrict it (fewer profiles, equal",
    "factor variances) or add indicators."), spec$n, rank),
    class = c("latents_not_identified", "latents_unidentified"), call = NULL))
}

#' Rank of the Jacobian of the response table's probabilities
#' @param spec Result of `.fmc_spec()`.
#' @param max_cells The largest table judged.
#' @return The rank at a generic point, or `NA` when the table is not finite
#'   or has more than `max_cells` cells.
#' @noRd
.fmc_jacobian_rank <- function(spec, max_cells = 4096L) {
  if (isTRUE(spec$multi)) return(.fmq_jacobian_rank(spec))
  if (any(spec$family == "count") || sum(log2(spec$n_categories)) > log2(max_cells)) {
    return(NA_integer_)
  }
  cells <- as.matrix(expand.grid(lapply(spec$n_categories, seq_len)))
  design <- .fmc_design(matrix(as.numeric(cells), nrow(cells), spec$n_items))
  # A fixed point with no two values alike: sines of whole numbers.
  wave <- function(size, shift) sin(seq_len(size) + shift)
  n_profiles <- spec$n_profiles
  theta <- .fmc_pack(spec, list(
    pi = (2 + wave(n_profiles, 0.5)) / sum(2 + wave(n_profiles, 0.5)),
    thresholds = lapply(seq_len(spec$n_items), function(item) {
      cuts <- spec$n_thresholds[item]
      rows <- lapply(seq_len(n_profiles), function(profile) {
        0.7 * wave(1L, 3 * item + 7 * profile) +
          cumsum(c(0, 0.6 + 0.3 * wave(cuts - 1L, item + 5 * profile)))
      })
      matrix(unlist(rows), n_profiles, cuts, byrow = TRUE)
    }),
    loadings = matrix(1 + 0.4 * wave(n_profiles * spec$n_items, 11), n_profiles, spec$n_items),
    means = c(0, 0.8 * wave(n_profiles - 1L, 17)),
    variances = 1 + 0.5 * wave(n_profiles, 23), block_variances = 0.6))
  # A nested integral (blocks) on 31 nodes a side: the rank needs the
  # directions, not the last digits.
  at <- .fmc_at(theta, spec, design, .quadrature_rule(if (is.null(spec$blocks)) 81L else 31L))
  jacobian <- exp(at$evaluation$log_likelihood) * at$evaluation$scores
  singular <- svd(jacobian, nu = 0L, nv = 0L)$d
  sum(singular > 1e-7 * singular[1L])
}

#' Refuse a fit whose working memory is out of reach
#'
#' The engine keeps a handful of patterns-by-nodes matrices for each profile
#' (the nodes, the joint log density, the posterior) and a few more while an
#' indicator's derivatives are reduced; the indicators themselves are taken
#' one at a time. The estimate is for the search's finest rule.
#' @param n_patterns Number of distinct response patterns.
#' @param n_nodes Nodes of the starting rule.
#' @param n_profiles Number of profiles.
#' @param limit The largest estimate accepted, in bytes.
#' @return The estimate in bytes, invisibly. Raises `latents_memory_required`
#'   (fields `required` and `limit`, in bytes) above the limit.
#' @noRd
.fmc_check_memory <- function(n_patterns, n_nodes, n_profiles,
                              limit = getOption("latents.fmm_memory_limit", 16 * 2^30)) {
  required <- 8 * as.numeric(n_patterns) * (4 * (n_nodes - 1) + 1) * (3 * n_profiles + 6)
  if (required > limit) {
    stop(errorCondition(sprintf(paste(
      "%s distinct response patterns in %d profiles need about %.1f GiB of",
      "working memory (the limit is %.1f GiB, option `latents.fmm_memory_limit`,",
      "in bytes). Indicators with fewer distinct values give fewer patterns."),
      format(n_patterns, big.mark = ","), n_profiles, required / 2^30, limit / 2^30),
      class = "latents_memory_required", required = required, limit = limit, call = NULL))
  }
  invisible(required)
}

#' Fit a factor mixture model of categorical indicators
#'
#' @param data,vars,n_profiles As for [fmm()].
#' @param switches `loadings`, `intercepts` and `factor_variances`, matched.
#' @param categorical,ordinal,count The indicators of each kind.
#' @param controls The fitting controls, checked.
#' @param call The public call.
#' @return A `latents_fmm_categorical` fit.
#' @noRd
.fmc_fit <- function(data, vars, n_profiles, switches, categorical, ordinal, count,
                     controls, call) {
  categorical <- intersect(vars, categorical)
  ordinal <- intersect(vars, ordinal)
  count <- intersect(vars, count)
  continuous <- setdiff(vars, c(categorical, ordinal, count))
  if (length(continuous) > 0L) {
    stop(errorCondition(sprintf(paste(
      "A factor mixture model of categorical indicators takes every indicator",
      "in `categorical`, `ordinal` or `count`; %s %s in none. Continuous",
      "indicators are fitted by fmm() without those arguments."),
      .latents_name_list(continuous), if (length(continuous) == 1L) "is" else "are"),
      class = "latents_bad_argument", call = NULL))
  }
  missing <- controls$missing
  measurement <- .multilpa_prepare_indicators(data, vars, categorical, missing, 1e-10,
                                              other = c(ordinal, count))
  wide <- measurement$n_categories != 2L
  if (any(wide)) {
    stop(errorCondition(sprintf(paste(
      "An indicator in `categorical` must have two categories here; %s %s more.",
      "Name an ordered one in `ordinal`."),
      .latents_name_list(names(measurement$n_categories)[wide]),
      if (sum(wide) == 1L) "has" else "have"),
      class = "latents_bad_data", call = NULL))
  }
  extra <- .latents_prepare_extra(data, ordinal, count, missing)
  family <- ifelse(vars %in% categorical, "binary",
                   ifelse(vars %in% ordinal, "ordinal", "count"))
  n_categories <- rep(NA_integer_, length(vars))
  n_categories[family == "binary"] <- 2L
  n_categories[family == "ordinal"] <- lengths(extra$ordinal_levels)[vars[family == "ordinal"]]
  values <- matrix(vapply(seq_along(vars), function(item) {
    name <- vars[item]
    as.numeric(switch(family[item], binary = measurement$codes[, name],
                      ordinal = extra$ordinal[, name], count = extra$count[, name]))
  }, numeric(nrow(data))), nrow(data), length(vars), dimnames = list(NULL, vars))
  levels <- stats::setNames(lapply(seq_along(vars), function(item) {
    switch(family[item], binary = measurement$encoded$levels[[vars[item]]],
           ordinal = extra$ordinal_levels[[vars[item]]], count = NULL)
  }), vars)
  informative <- rowSums(!is.na(values)) > 0L
  .fmm_check_profile_count(values[informative, , drop = FALSE], n_profiles)
  if (sum(informative) < 2L) {
    stop(errorCondition("Fewer than two rows observe an indicator.",
                        class = "latents_bad_data", call = NULL))
  }
  multi <- !is.null(controls$factors)
  spec <- if (multi) {
    .fmq_spec(vars, family, n_categories, n_profiles,
              loadings = switches$loadings, intercepts = switches$intercepts,
              factor_variances = switches$factor_variances,
              ordinal_model = controls$ordinal_model, factors = controls$factors)
  } else {
    .fmc_spec(vars, family, n_categories, n_profiles,
              loadings = switches$loadings, intercepts = switches$intercepts,
              factor_variances = switches$factor_variances,
              ordinal_model = controls$ordinal_model, blocks = controls$blocks)
  }
  # Categorical indicators have a finite number of response patterns, one
  # fixed by the others; no more parameters than that can be told apart.
  if (!any(family == "count") && log2(spec$n + 1) > sum(log2(n_categories))) {
    stop(errorCondition(sprintf(paste(
      "These indicators have %.0f free response patterns, fewer than the %d",
      "parameters of this model."), prod(n_categories) - 1, spec$n),
      class = "latents_unidentified", call = NULL))
  }
  controls$identification_checked <- .fmc_check_identified(spec)
  design <- .fmc_design(values[informative, , drop = FALSE])
  # Several factors: the nodes of a block of patterns are laid out when the
  # block is evaluated (`.fmq_evaluate()`), so no array grows with the data.
  if (!multi) .fmc_check_memory(design$n_patterns, controls$n_nodes, n_profiles)
  n_observed <- sum(!is.na(values))
  spec <- .fmc_working(spec)
  rule <- if (multi) {
    .fmq_rule(controls$integration, spec$n_factors, controls$seed, design$n_patterns)
  } else .quadrature_rule(controls$n_nodes)
  # A Monte Carlo rule has no finer rule to settle on: its error is the
  # Monte Carlo standard error of the log likelihood, held to the tolerance
  # of the other Monte Carlo fits.
  monte_carlo <- identical(rule$method, "montecarlo")
  context <- list(
    spec = spec, design = design, rule = rule,
    lower = .fmc_lower(spec, controls$min_variance),
    max_iter = controls$max_iter, n_starts = controls$n_starts,
    n_screen = controls$n_screen, screen_iter = controls$screen_iter,
    select_start = controls$select_start,
    # Several factors: the quasi-Newton runs that stand in for EM go on until
    # one gains less than a thousandth (`.fmq_cycle`).
    em_tolerance = if (multi) 1e-3 else 0.05,
    score_tolerance = controls$tol * max(1, n_observed),
    min_factor_variance = controls$min_variance,
    accuracy = if (monte_carlo) .gi_monte_carlo_tolerance() else 1e-9 * max(1, n_observed),
    search_accuracy = if (monte_carlo) .gi_monte_carlo_tolerance() else
      1e-7 * max(1, n_observed),
    # A nested integral (blocks) costs the square of the nodes: its ladder
    # (31, 61, 121) stops sooner. Several factors: points per factor, within
    # the product rules' budgets of nodes.
    search_nodes = if (multi) .fmq_points_within(spec$n_factors, .fmq_search_budget()) else
      if (is.null(spec$blocks)) 161L else 61L,
    max_nodes = if (multi) .fmq_points_within(spec$n_factors, .gi_product_nodes()) else
      if (is.null(spec$blocks)) 321L else 121L)
  .latents_local_seed(controls$seed)
  search <- .fmc_search(context)
  selected <- search$attempts[[search$best]]
  # A sign turned is a reflection of the factor: the nodes are placed afresh.
  turned <- .fmc_canonical_sign(selected$theta, spec)
  if (!identical(turned, selected$theta)) {
    selected$theta <- turned
    selected$location <- NULL
  }
  settled <- .fmc_settle(selected, context)
  .fmc_assemble(settled, search, context, list(
    call = call, data = data, vars = vars, values = values, levels = levels,
    informative = informative, n_observed = n_observed, controls = controls))
}

#' The largest difference between two profiles that counts as none
#'
#' In the units of the packed parameters (logits and log variances). The
#' Newton steps leave a climb that ended where two profiles are the same
#' within 1e-6 of it; profiles a thousandth of a logit apart cannot be told
#' from one profile by any data the engine fits.
#' @noRd
.fmc_coincidence <- 1e-3

#' The pairs of profiles whose parameters are the same
#'
#' A model of `k` profiles holds the model of `k - 1` as the points where
#' two profiles have the same thresholds, loadings, factor mean and factor
#' variance: the likelihood there does not depend on how the two share their
#' proportion, and the point is stationary for the larger model wherever it
#' is for the smaller one. A climb can end there (R/factor-mixture-
#' categorical-blocks.R, `.fmb_start()`), with every derivative zero.
#' @param parameters Result of `.fmc_unpack()`.
#' @param tolerance The largest absolute difference of a parameter between
#'   two profiles that are the same.
#' @return A two-column integer matrix, one row per pair of profiles that
#'   coincide (no rows when none do, or with one profile).
#' @noRd
.fmc_coincident <- function(parameters, tolerance = .fmc_coincidence) {
  stopifnot("`tolerance` must be a single positive number" =
              is.numeric(tolerance) && length(tolerance) == 1L && tolerance > 0)
  # Several factors have a covariance matrix in place of the variance.
  if (!is.null(parameters$covariances)) return(.fmq_coincident(parameters, tolerance))
  # Profiles by profile-specific values; a shared parameter has the same
  # value in every row and decides nothing.
  n_profiles <- nrow(parameters$thresholds[[1L]])
  by_profile <- function(block) if (!is.null(block)) matrix(block, n_profiles)
  values <- cbind(do.call(cbind, parameters$thresholds), by_profile(parameters$loadings),
                  by_profile(parameters$means), log(parameters$variances))
  none <- matrix(integer(), 0L, 2L)
  if (n_profiles < 2L) return(none)
  pairs <- t(utils::combn(n_profiles, 2L))
  same <- vapply(seq_len(nrow(pairs)), function(row) {
    max(abs(values[pairs[row, 1L], ] - values[pairs[row, 2L], ])) <= tolerance
  }, logical(1))
  pairs[same, , drop = FALSE]
}

#' Assemble the fitted model
#' @param settled From `.fmc_settle()`.
#' @param search From `.fmc_search()`.
#' @param context The fit's settings.
#' @param inputs The call, data, indicators, coded values, category labels,
#'   informative rows, number of observed values and controls.
#' @return A `latents_fmm_categorical` fit.
#' @noRd
.fmc_assemble <- function(settled, search, context, inputs) {
  working <- context$spec
  design <- context$design
  # The fit reports the thresholds themselves: the vector, the scores and
  # the information leave the working scale by its Jacobian.
  spec <- working
  spec$working <- FALSE
  theta <- .fmc_natural(settled$theta, working)
  parameters <- .fmc_unpack(theta, spec)
  reported <- function(scores, information) {
    if (length(working$ordered_groups) == 0L && !isTRUE(working$multi)) {
      return(list(scores = scores, information = information))
    }
    # Factors correlated at one (a partial correlation whose hyperbolic
    # tangent is one in doubles) leave a column of zeros: the reported value
    # no longer moves with the working one, and the inverse is that of the
    # other coordinates.
    jacobian <- .fmc_jacobian(settled$theta, working)
    inverse <- tryCatch(solve(jacobian), error = function(condition) {
      parts <- svd(jacobian)
      kept <- parts$d > 1e-12 * parts$d[1L]
      parts$v[, kept, drop = FALSE] %*% (t(parts$u[, kept, drop = FALSE]) / parts$d[kept])
    })
    list(scores = if (!is.null(scores)) {
      structure(scores %*% inverse, dimnames = dimnames(scores))
    }, information = if (!is.null(information)) {
      structure(crossprod(inverse, information %*% inverse), dimnames = dimnames(information))
    })
  }
  n_profiles <- spec$n_profiles
  profile_names <- paste0("profile_", seq_len(n_profiles))
  evaluation <- settled$at$evaluation
  grid <- settled$at$grid
  n_rows <- nrow(inputs$values)
  rows <- which(inputs$informative)
  pattern <- design$pattern_of_row
  posteriors <- matrix(NA_real_, n_rows, n_profiles,
                       dimnames = list(NULL, profile_names))
  posteriors[rows, ] <- evaluation$profile_posterior[pattern, , drop = FALSE]
  multi <- isTRUE(spec$multi)
  # The factor's posterior mean and spread, over the profiles and the nodes.
  factor_scores <- if (multi) {
    .fmq_factor_scores(evaluation, spec, rows, pattern, n_rows)
  } else {
    factor_mean <- Reduce(`+`, Map(function(weight, f) rowSums(weight * f),
                                   evaluation$posterior, grid$f))
    factor_square <- Reduce(`+`, Map(function(weight, f) rowSums(weight * f^2),
                                     evaluation$posterior, grid$f))
    scores <- data.frame(
      estimate = rep(NA_real_, n_rows), standard_deviation = rep(NA_real_, n_rows))
    scores$estimate[rows] <- factor_mean[pattern]
    scores$standard_deviation[rows] <- sqrt(pmax(factor_square - factor_mean^2, 0))[pattern]
    scores
  }
  modal <- rep(NA_integer_, n_rows)
  modal[rows] <- max.col(posteriors[rows, , drop = FALSE], ties.method = "first")
  log_likelihood <- settled$at$log_likelihood
  n_parameters <- spec$n
  n <- length(rows)
  classified <- posteriors[rows, , drop = FALSE]
  entropy_sum <- -sum(ifelse(classified > 0, classified * log(classified), 0))
  pi <- exp(parameters$log_pi)
  replication_tolerance <- .latents_replication_tolerance(inputs$n_observed)
  values <- search$table$log_likelihood
  # The parameters at the edge of their range (R/factor-mixture-bounds.R):
  # held, and the information that of the others.
  edge <- settled$edge
  at_edge <- edge$rows$parameter[edge$rows$edge]
  probability_boundary <- "probability" %in% at_edge
  variance_boundary <- any(c("factor variance", "correlation",
                             "variance beyond the other factors'") %in% at_edge)
  gaps <- .fmc_gap_positions(working)
  threshold_boundary <- any(settled$theta[gaps] <= .ordinal_min_log_gap + 0.01)
  # A category that no member of a profile gives, or a count that is zero
  # there: the threshold or intercept beside it has no finite maximum.
  response_boundary <- any(startsWith(at_edge, "threshold") |
                             at_edge %in% c("count mean", "factor mean"))
  estimated <- context$max_iter > 0L
  block_variance_boundary <- !is.null(spec$block_variance_index) && "variance" %in% at_edge
  # Two profiles with the same parameters: the model with one profile fewer,
  # where the proportions of the two are not determined. No parameter is at
  # the edge of its range there, and none has a standard error.
  coincident <- .fmc_coincident(parameters)
  coincident_profiles <- nrow(coincident) > 0L
  if (coincident_profiles) settled["information"] <- list(NULL)
  at_bound <- length(at_edge) > 0L || coincident_profiles
  singular <- estimated && !coincident_profiles && is.null(settled$information) &&
    !all(edge$held)
  settled_rule <- settled$quadrature_error <= context$accuracy
  stationary <- settled$max_score <= context$score_tolerance
  converged <- estimated && stationary && settled_rule
  natural <- reported(evaluation$scores, settled$information)
  fit <- structure(list(
    call = inputs$call, vars = inputs$vars, spec = spec, family = spec$family,
    categorical = inputs$vars[spec$family == "binary"],
    ordinal = inputs$vars[spec$family == "ordinal"],
    count = inputs$vars[spec$family == "count"],
    ordinal_model = spec$ordinal_model, categorical_levels = inputs$levels,
    loadings_model = spec$loadings, intercepts = spec$intercepts,
    factor_variances = spec$factor_variances,
    n_profiles = n_profiles, n_observations = n_rows, n_informative = n,
    informative = inputs$informative, missing = inputs$controls$missing,
    coefficients = theta, parameters = parameters,
    profile_probabilities = stats::setNames(pi, profile_names),
    posteriors = posteriors, profiles = modal, factor_scores = factor_scores,
    information = natural$information, pattern_scores = natural$scores,
    edge = if (at_bound) c(edge, if (!is.null(settled$information)) list(
      covariance = .fmc_edge_covariance(settled, working))),
    pattern_weights = design$weights, pattern_squared_weights = design$squared_weights,
    design = design,
    log_likelihood = log_likelihood, n_parameters = n_parameters,
    aic = -2 * log_likelihood + 2 * n_parameters,
    bic = -2 * log_likelihood + log(n) * n_parameters,
    sabic = -2 * log_likelihood + log((n + 2) / 24) * n_parameters,
    entropy_sum = entropy_sum,
    relative_entropy = if (n_profiles > 1L) 1 - entropy_sum / (n * log(n_profiles)) else NA_real_,
    converged = converged, max_score = settled$max_score,
    newton_steps = settled$newton_steps, n_nodes = settled$n_nodes,
    quadrature_error = settled$quadrature_error, quadrature_accuracy = context$accuracy,
    starts = search$table, n_failed_starts = sum(!is.na(search$table$error)),
    # Counted around the start that is reported, which need not be the
    # highest: a higher one did not converge.
    n_best_replicated = sum(!is.na(values) &
                              abs(values - values[which(search$table$selected)[1L]]) <=
                              replication_tolerance),
    replication_tolerance = replication_tolerance,
    boundary = at_bound || singular,
    probability_boundary = probability_boundary, variance_boundary = variance_boundary,
    threshold_boundary = threshold_boundary, response_boundary = response_boundary,
    coincident_profiles = coincident_profiles, coincident_pairs = coincident,
    singular_information = singular,
    n_starts = context$n_starts, n_screen = context$n_screen,
    screen_iter = context$screen_iter, max_iter = context$max_iter,
    tol = inputs$controls$tol, min_variance = context$min_factor_variance,
    select_start = context$select_start, seed = inputs$controls$seed),
    class = "latents_fmm_categorical")
  if (!is.null(spec$blocks)) {
    fit$blocks <- lapply(spec$blocks, function(block) inputs$vars[block])
    fit$block_variance_boundary <- block_variance_boundary
  }
  if (multi) {
    fit$n_factors <- spec$n_factors
    fit$factor_names <- spec$factor_names
    fit$factor_indicators <- if (!is.null(spec$sets)) {
      stats::setNames(lapply(spec$sets, function(set) inputs$vars[set]), spec$factor_names)
    }
    fit$integration <- if (identical(context$rule$method, "montecarlo")) "montecarlo" else
      "gauss_hermite"
  }
  # Whether the response table was asked if it can tell the parameters apart
  # (`.fmc_check_identified()`).
  fit$identification_checked <- isTRUE(inputs$controls$identification_checked)
  .fmc_warn(fit, context)
  table <- search$table
  # A start whose integral is not settled is above the reported one only where
  # it is by more than the error of that integral.
  above <- table$log_likelihood - table$quadrature_error > log_likelihood
  fit$passed_over <- .latents_passed_over(table$log_likelihood, table$converged,
                                          above %in% TRUE & converged, log_likelihood,
                                          replication_tolerance)
  .latents_keep_data(fit, inputs$data)
}

#' The conditional covariance of the reported parameters of a fit at the edge
#' @param settled From `.fmc_settle()`, with an information.
#' @param working The specification on the working scale.
#' @return The inverse information of the parameters that are not held,
#'   zeros elsewhere, carried to the thresholds themselves.
#' @noRd
.fmc_edge_covariance <- function(settled, working) {
  free <- !(settled$held | settled$edge$held)
  covariance <- matrix(0, length(free), length(free))
  covariance[free, free] <- .inference_invert(settled$information[free, free, drop = FALSE])
  if (length(working$ordered_groups) == 0L && !isTRUE(working$multi)) return(covariance)
  jacobian <- .fmc_jacobian(settled$theta, working)
  unname(jacobian %*% covariance %*% t(jacobian))
}

#' Raise the warnings a categorical factor mixture fit calls for
#' @param fit The assembled fit.
#' @param context The fit's settings.
#' @return `NULL`, invisibly.
#' @noRd
.fmc_warn <- function(fit, context) {
  if (fit$n_failed_starts > 0L) {
    warning(warningCondition(sprintf(paste(
      "%d of %d starts failed; read their messages with",
      "get_results(fit, \"starts\")."), fit$n_failed_starts, nrow(fit$starts)),
      class = "latents_failed_starts", call = NULL))
  }
  if (context$max_iter > 0L && fit$max_score > context$score_tolerance) {
    warning(warningCondition(sprintf(paste(
      "The largest derivative of the log likelihood at the reported estimates",
      "is %.2g, not zero: they are not at a maximum. Increase max_iter or",
      "n_starts."), fit$max_score), class = "latents_unconverged", call = NULL))
  }
  if (fit$quadrature_error > fit$quadrature_accuracy) {
    unsettled <- if (identical(fit$integration, "montecarlo")) {
      sprintf(paste(
        "The Monte Carlo integration is not accurate here: the log likelihood at the",
        "estimates has a Monte Carlo standard error of %.2g with %d draws (above %g).",
        "Raise the draws (`integration_points = c(montecarlo = n)`)."),
        fit$quadrature_error, fit$n_nodes, fit$quadrature_accuracy)
    } else if (identical(fit$integration, "gauss_hermite")) {
      sprintf(paste(
        "The log likelihood still moves by %.2g between %d Gauss-Hermite points per",
        "factor and the next finer rule; the integral over the factors is not settled."),
        fit$quadrature_error, fit$n_nodes)
    } else {
      sprintf(paste(
        "The log likelihood still moves by %.2g when the %d quadrature nodes are",
        "doubled; the integral over the factor is not settled."),
        fit$quadrature_error, fit$n_nodes)
    }
    warning(warningCondition(unsettled, class = c("latents_quadrature", "latents_unconverged"), call = NULL))
  }
  if (fit$coincident_profiles) {
    pairs <- fit$coincident_pairs
    warning(warningCondition(sprintf(paste(
      "Profiles %s have the same parameters: the search ended where they",
      "coincide, which is the model with %d %s. The proportions of the two are",
      "not determined there, and Wald inference is withheld. Fit fewer",
      "profiles, or search from more starts (`n_starts`, `n_screen`)."),
      paste(sprintf("%d and %d", pairs[, 1L], pairs[, 2L]), collapse = ", "),
      fit$n_profiles - 1L, if (fit$n_profiles == 2L) "profile" else "profiles"),
      class = c("latents_coincident_profiles", "latents_boundary"), call = NULL))
  }
  .latents_bound_warning(
    .fmc_bounds(fit),
    isTRUE(fit$converged) && !fit$singular_information && !fit$coincident_profiles,
    advice = if (fit$probability_boundary) "A profile is empty: fit fewer profiles.")
  if (fit$singular_information) {
    # The class of the other engines, beside the one it had here.
    warning(warningCondition(paste(
      "The observed information is not positive definite: a parameter is not",
      "determined by these data, and standard errors are withheld."),
      class = c("latents_unidentified", "latents_boundary"), call = NULL))
  }
  invisible(NULL)
}

# ---------------------------------------------------------------------------
# The entry from fmm().

#' The fitting controls of a factor mixture model of categorical indicators
#' @return A character vector of argument names.
#' @noRd
.fmc_controls <- function(multi = FALSE) {
  c("n_starts", "n_screen", "screen_iter", "seed", "max_iter", "tol",
    "min_variance", "missing", "ordinal_model", "select_start",
    if (multi) "integration_points")
}

#' The factors of a categorical factor mixture model
#' @param n_factors,vars As for [fmm()].
#' @param blocks `NULL`, or the blocks of repeated items.
#' @param switches `loadings`, `intercepts` and `factor_variances`, matched.
#' @return `NULL` for `n_factors = 1`, the model of one factor; otherwise
#'   the result of `.latents_fmm_factors()`. Raises `latents_bad_argument`
#'   for an `n_factors` that is neither a count nor a list of indicator
#'   sets, for several factors with blocks and for Rasch loadings without
#'   the indicators of each factor, and `latents_unidentified` for sets that
#'   identify no model.
#' @noRd
.fmc_factors <- function(n_factors, vars, blocks, switches) {
  if (identical(switches$factor_variances, "uncorrelated")) {
    .latents_require(
      "`factor_variances = \"uncorrelated\"` belongs to a confirmatory model with two or more factors: name the indicators of each in `n_factors`, a list. A single factor has no correlations, and those of an exploratory model depend on its rotation." =
        is.list(n_factors) && length(n_factors) >= 2L,
      "`factor_variances = \"uncorrelated\"` frees the loadings; Rasch loadings take \"equal\" or \"varying\"" =
        !identical(switches$loadings, "rasch"))
  }
  if (!is.list(n_factors) && is.numeric(n_factors) && length(n_factors) == 1L &&
      isTRUE(n_factors == 1)) {
    return(NULL)
  }
  factors <- .latents_fmm_factors(n_factors, vars)
  .latents_require(
    "Blocks of repeated items have one subject factor: `n_factors = 1`" = is.null(blocks),
    "`loadings = \"rasch\"` with several factors needs the indicators of each: `n_factors = list(f1 = ..., f2 = ...)`" =
      !identical(switches$loadings, "rasch") || !is.null(factors$sets))
  factors
}

#' Check the arguments of a categorical factor mixture model and fit it
#'
#' Called by [fmm()] when `categorical`, `ordinal` or `count` is given.
#' @param data,vars,n_profiles,n_factors As for [fmm()].
#' @param switches `loadings`, `intercepts` and `factor_variances`, matched.
#' @param variance_given Whether the caller gave `variance_model`, which has
#'   no meaning without unique variances.
#' @param categorical,ordinal,count The indicators of each kind.
#' @param controls The arguments in `...`.
#' @param call The public call.
#' @param blocks `NULL`, or the caller's `vars` when it is a list of blocks
#'   of repeated binary items (`.fmb_blocks()`).
#' @param rotation `fmm()`'s `rotation`: the rotation of an exploratory model
#'   of several factors (R/factor-rotation-categorical.R).
#' @return A `latents_fmm_categorical` fit.
#' @noRd
.fmc_entry <- function(data, vars, n_profiles, n_factors, switches, variance_given,
                       categorical, ordinal, count, controls, call, blocks = NULL,
                       rotation = "none") {
  kinds <- list(categorical = categorical, ordinal = ordinal, count = count)
  .latents_require(
    "`categorical`, `ordinal` and `count` must be character vectors of names in `vars`" =
      all(vapply(kinds, function(names) {
        is.character(names) && !anyNA(names) && all(names %in% vars)
      }, logical(1))),
    "An indicator can be named in only one of `categorical`, `ordinal` and `count`" =
      !anyDuplicated(unlist(kinds, use.names = FALSE)))
  factors <- .fmc_factors(n_factors, vars, blocks, switches)
  .latents_require(
    "`variance_model` sets unique variances, which categorical indicators do not have" =
      !variance_given,
    "`factor_variances = \"zero\"` leaves no factor; a latent class model of these indicators is lca()" =
      !identical(switches$factor_variances, "zero"),
    "Equal intercepts need loadings that are equal (or Rasch) in every profile: the factor means would not be on one scale" =
      !(identical(switches$intercepts, "equal") && identical(switches$loadings, "varying")))
  rotation <- .rotation_categorical_spec(rotation, vars, factors, switches, n_profiles,
                                         controls$seed)
  if (length(controls) > 0L &&
      (is.null(names(controls)) || any(!nzchar(names(controls))))) {
    stop(errorCondition("Every argument in `...` must be named.",
                        class = "latents_bad_argument", call = NULL))
  }
  repeated <- unique(names(controls)[duplicated(names(controls))])
  if (length(repeated) > 0L) {
    stop(errorCondition(sprintf(
      "%s %s given more than once in `...`.",
      paste(sprintf("`%s`", repeated), collapse = ", "),
      if (length(repeated) == 1L) "is" else "are"),
      class = "latents_bad_argument", call = NULL))
  }
  taken <- .fmc_controls(multi = !is.null(factors))
  refused <- setdiff(names(controls), taken)
  if (length(refused) > 0L) {
    stop(errorCondition(sprintf(paste(
      "`fmm()` with categorical indicators%s does not take %s. It takes the",
      "controls %s."),
      if ("integration_points" %in% refused) " and one factor (`n_factors = 1`)" else "",
      paste(sprintf("`%s`", refused), collapse = ", "),
      paste(sprintf("`%s`", taken), collapse = ", ")),
      class = "latents_bad_argument", call = NULL))
  }
  if (!is.null(factors)) {
    controls$integration <- .fmq_integration(controls$integration_points,
                                             factors$n_factors)
    controls$factors <- factors
  }
  whole <- function(value, lowest) {
    is.numeric(value) && length(value) == 1L && is.finite(value) &&
      value == round(value) && value >= lowest
  }
  controls$n_starts <- controls$n_starts %||% 4L
  .latents_require("`n_starts` must be a single whole number of at least 1" =
                     whole(controls$n_starts, 1))
  controls$n_screen <- controls$n_screen %||% (5L * controls$n_starts)
  controls$screen_iter <- controls$screen_iter %||% 10L
  controls$max_iter <- controls$max_iter %||% 1000L
  controls$tol <- controls$tol %||% 1e-8
  controls$min_variance <- controls$min_variance %||% 1e-4
  controls$missing <- .latents_match_arg(controls$missing, c("error", "fiml"), "missing")
  controls$ordinal_model <- .latents_match_arg(controls$ordinal_model,
                                               c("adjacent", "cumulative"), "ordinal_model")
  controls$select_start <- .latents_match_arg(controls$select_start,
                                              c("converged", "likelihood"), "select_start")
  .latents_require(
    "`n_screen` must be a single whole number no smaller than `n_starts`" =
      whole(controls$n_screen, controls$n_starts),
    "`screen_iter` must be a single whole number of at least 1" =
      whole(controls$screen_iter, 1),
    "`max_iter` must be a single whole number, zero or above" = whole(controls$max_iter, 0),
    "`tol` must be a single positive number" =
      is.numeric(controls$tol) && length(controls$tol) == 1L &&
      is.finite(controls$tol) && controls$tol > 0,
    "`min_variance` must be a single positive number" =
      is.numeric(controls$min_variance) && length(controls$min_variance) == 1L &&
      is.finite(controls$min_variance) && controls$min_variance > 0)
  .multilpa_check_seed(controls$seed)
  controls[c("n_starts", "n_screen", "screen_iter", "max_iter")] <-
    lapply(controls[c("n_starts", "n_screen", "screen_iter", "max_iter")], as.integer)
  if (!is.null(blocks)) {
    controls$blocks <- .fmb_blocks(blocks, vars, categorical, switches)
  }
  # Blocks: the outer rule of a nested integral, whose 21 nodes are too few
  # for the search (an error of 5e-3 on a design of the kit, 5e-7 at 31).
  controls$n_nodes <- if (is.null(controls$blocks)) 41L else 31L
  fit <- .fmc_fit(data, vars, n_profiles, switches, categorical, ordinal, count, controls,
                  call)
  .rotation_categorical_fit(fit, rotation)
}
