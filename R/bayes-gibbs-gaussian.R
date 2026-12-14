# Bayesian latent profile analysis by Gibbs sampling, `lpa(estimator = "bayes")`.
#
# Gaussian indicators, uncorrelated within a profile, each profile with its
# own means and variances (the structure "VVI", the default of `lpa()`).
# Priors: sizes ~ Dirichlet(class_prior); each mean ~ N(m, v); each variance
# ~ inverse gamma(a, b), all independent (the "weak" prior set of the
# bayes-oracles kit, Mplus's N(m, v) and IG(a, b)). The full conditionals,
# given the sampled classes, with n the units of class k observing item j,
# s their sum and q their sum of squares:
#   mean      ~ N((m / v + s / sigma2) / (1 / v + n / sigma2), 1 / (1 / v + n / sigma2))
#   variance  ~ IG(a + n / 2, b + (q - 2 mu s + n mu^2) / 2)
# A missing value adds nothing to n, s or q (missing at random).
# Relabelling, summaries and diagnostics are those of R/bayes-gibbs.R.

#' The pieces of a Gaussian data matrix the sampler reuses every sweep
#' @param y Numeric matrix, units by items, `NA` for a missing value.
#' @return A list with `value` (missing set to zero), `square` and `observed`
#'   (zeros and ones).
#' @noRd
.latents_gibbs_gaussian_data <- function(y) {
  stopifnot("`y` must be a numeric matrix" = is.matrix(y) && is.numeric(y))
  observed <- !is.na(y)
  value <- y
  value[!observed] <- 0
  list(value = value, square = value^2, observed = observed + 0)
}

#' Full conditional of class membership, Gaussian indicators
#'
#' @param parts The list of `.latents_gibbs_gaussian_data()`.
#' @param sizes Class sizes.
#' @param means,variances Classes-by-items matrices.
#' @return A list with `probabilities` (units by classes) and the observed-data
#'   `log_likelihood`.
#' @noRd
.latents_gibbs_gaussian_membership <- function(parts, sizes, means, variances) {
  # -1/2 [ log(2 pi sigma2) + (y - mu)^2 / sigma2 ], summed over the observed
  # items, expanded so that one matrix product serves all units and classes.
  log_density <- -0.5 * (
    tcrossprod(parts$observed, log(2 * pi * variances) + means^2 / variances) +
      tcrossprod(parts$square, 1 / variances) -
      2 * tcrossprod(parts$value, means / variances))
  log_joint <- log_density + rep(log(sizes), each = nrow(log_density))
  highest <- apply(log_joint, 1L, max)
  scaled <- exp(log_joint - highest)
  total <- rowSums(scaled)
  list(probabilities = scaled / total,
       log_likelihood = sum(highest + log(total)))
}

#' Parameters of the Gaussian full conditionals
#'
#' @param parts The list of `.latents_gibbs_gaussian_data()`.
#' @param membership The class of every unit.
#' @param n_classes Number of classes.
#' @param means,variances The current classes-by-items values: the means'
#'   conditional uses `variances`, the variances' conditional uses `means`.
#' @param mean_prior A list with `mean` and `variance`, one per item.
#' @param variance_prior A list with `shape` and `scale`, one per item.
#' @return A list with `count` (units per class), `mean_location`,
#'   `mean_variance`, `variance_shape` and `variance_scale`, each classes by
#'   items.
#' @noRd
.latents_gibbs_gaussian_conditional <- function(parts, membership, n_classes,
                                                means, variances, mean_prior,
                                                variance_prior) {
  indicator <- matrix(0, nrow(parts$value), n_classes)
  indicator[cbind(seq_len(nrow(parts$value)), membership)] <- 1
  count <- crossprod(indicator, parts$observed)
  total <- crossprod(indicator, parts$value)
  squares <- crossprod(indicator, parts$square)
  prior_mean <- rep(mean_prior$mean, each = n_classes)
  prior_variance <- rep(mean_prior$variance, each = n_classes)
  precision <- 1 / prior_variance + count / variances
  list(count = tabulate(membership, n_classes),
       mean_location = (prior_mean / prior_variance + total / variances) / precision,
       mean_variance = 1 / precision,
       variance_shape = rep(variance_prior$shape, each = n_classes) + count / 2,
       variance_scale = rep(variance_prior$scale, each = n_classes) +
         (squares - 2 * means * total + count * means^2) / 2)
}

#' Run one chain of the latent profile Gibbs sampler
#'
#' @param parts The list of `.latents_gibbs_gaussian_data()`.
#' @param n_classes Number of classes.
#' @param n_iter,burn_in,thin Sweeps, sweeps discarded, and the thinning step.
#' @param class_prior Dirichlet parameter of the class sizes.
#' @param mean_prior,variance_prior The priors, as in
#'   `.latents_gibbs_gaussian_conditional()`.
#' @param centre,spread The items' means and variances, for the start.
#' @return A list with `draws` (kept sweeps by parameters: sizes, then means,
#'   then variances, each classes by items column by column) and
#'   `log_likelihood`.
#' @noRd
.latents_gibbs_gaussian_chain <- function(parts, n_classes, n_iter, burn_in, thin,
                                          class_prior, mean_prior, variance_prior,
                                          centre, spread) {
  n_items <- ncol(parts$value)
  kept <- seq.int(burn_in + thin, n_iter, by = thin)
  slot <- match(seq_len(n_iter), kept)
  draws <- matrix(NA_real_, length(kept), n_classes * (1L + 2L * n_items))
  log_likelihood <- rep(NA_real_, length(kept))
  # The start: class means scattered around the items' means by one standard
  # deviation, the items' variances, equal sizes. Chains start apart.
  sizes <- rep(1 / n_classes, n_classes)
  variances <- matrix(rep(spread, each = n_classes), n_classes)
  means <- matrix(rep(centre, each = n_classes) +
                    stats::rnorm(n_classes * n_items) * sqrt(variances), n_classes)
  # A `for` loop over sweeps is the algorithm: a Markov chain, each sweep
  # drawn given the one before it. Everything inside a sweep is vectorised
  # over units, classes and items.
  for (sweep in seq_len(n_iter)) {
    conditional <- .latents_gibbs_gaussian_membership(parts, sizes, means, variances)
    if (sweep > 1L && !is.na(slot[sweep - 1L])) {
      log_likelihood[slot[sweep - 1L]] <- conditional$log_likelihood
    }
    membership <- .latents_draw_rows(conditional$probabilities)
    for_means <- .latents_gibbs_gaussian_conditional(
      parts, membership, n_classes, means, variances, mean_prior, variance_prior)
    sizes <- .latents_gibbs_dirichlet(matrix(class_prior + for_means$count, 1L),
                                      rep(1L, n_classes))[1L, ]
    means <- matrix(stats::rnorm(n_classes * n_items, for_means$mean_location,
                                 sqrt(for_means$mean_variance)), n_classes)
    for_variances <- .latents_gibbs_gaussian_conditional(
      parts, membership, n_classes, means, variances, mean_prior, variance_prior)
    variances <- matrix(
      for_variances$variance_scale /
        pmax(stats::rgamma(n_classes * n_items, for_variances$variance_shape),
             .Machine$double.xmin), n_classes)
    if (!is.na(slot[sweep])) draws[slot[sweep], ] <- c(sizes, means, variances)
  }
  log_likelihood[length(kept)] <- .latents_gibbs_gaussian_membership(
    parts, sizes, means, variances)$log_likelihood
  list(draws = draws, log_likelihood = log_likelihood)
}

#' Validate a prior given as two numbers, or one pair for every item
#' @param value `NULL`, or a numeric vector of two finite numbers, the second
#'   positive (and the first, for an inverse gamma).
#' @param argument The argument's name.
#' @param first_positive Whether the first number must be positive.
#' @return `NULL` or the two numbers.
#' @noRd
.latents_bayes_pair <- function(value, argument, first_positive) {
  if (is.null(value)) return(NULL)
  valid <- is.numeric(value) && length(value) == 2L && all(is.finite(value)) &&
    value[[2L]] > 0 && (!first_positive || value[[1L]] > 0)
  if (!valid) {
    stop(errorCondition(sprintf(
      "`%s` must be NULL or two numbers, %s.", argument,
      if (first_positive) "a positive shape and a positive scale" else
        "a mean and a positive variance"),
      class = "latents_bad_argument", call = NULL))
  }
  as.numeric(value)
}

#' Fit a latent profile model by Gibbs sampling
#'
#' The engine behind `lpa(estimator = "bayes")`.
#'
#' @param data,vars As in [lpa()].
#' @param n_classes The number of profiles.
#' @param n_chains,n_iter,burn_in,thin,seed,class_prior,pivot,call As in
#'   `.latents_bayes_lca()`.
#' @param mean_prior `NULL` (default): every mean is N(the indicator's mean,
#'   100 times the indicator's variance). Or `c(mean, variance)`, for every
#'   indicator.
#' @param variance_prior `NULL` (default): every variance is inverse
#'   gamma(1, the indicator's variance). Or `c(shape, scale)`.
#' @return An object of class `latents_bayes`.
#' @noRd
.latents_bayes_lpa <- function(data, vars, n_classes, n_chains = 4L,
                               n_iter = 2000L, burn_in = floor(n_iter / 2),
                               thin = 1L, seed = NULL, class_prior = 1,
                               mean_prior = NULL, variance_prior = NULL,
                               pivot = c("ml", "map"), call = NULL) {
  settings <- .latents_bayes_settings(data, vars, n_classes, n_chains, n_iter,
                                      burn_in, thin, seed, class_prior, pivot)
  mean_prior <- .latents_bayes_pair(mean_prior, "mean_prior", first_positive = FALSE)
  variance_prior <- .latents_bayes_pair(variance_prior, "variance_prior",
                                        first_positive = TRUE)
  numeric_columns <- vapply(data[vars], is.numeric, logical(1))
  if (!all(numeric_columns)) {
    stop(errorCondition(sprintf(
      "`estimator = \"bayes\"` of `lpa()` needs numeric indicators; %s not.",
      paste(sprintf("`%s` is", vars[!numeric_columns]), collapse = ", ")),
      class = "latents_bad_argument", call = NULL))
  }
  y <- as.matrix(data[vars])
  storage.mode(y) <- "double"
  n_classes <- settings$n_classes
  n_items <- length(vars)
  centre <- colMeans(y, na.rm = TRUE)
  spread <- apply(y, 2L, stats::var, na.rm = TRUE)
  if (anyNA(spread) || any(spread <= 0)) {
    stop(errorCondition(
      "Every indicator needs at least two observed values that differ.",
      class = "latents_bad_argument", call = NULL))
  }
  prior_means <- list(
    mean = if (is.null(mean_prior)) centre else rep(mean_prior[[1L]], n_items),
    variance = if (is.null(mean_prior)) 100 * spread else rep(mean_prior[[2L]], n_items))
  prior_variances <- list(
    shape = rep(if (is.null(variance_prior)) 1 else variance_prior[[1L]], n_items),
    scale = if (is.null(variance_prior)) spread else rep(variance_prior[[2L]], n_items))
  settings$mean_prior <- prior_means
  settings$variance_prior <- prior_variances
  parts <- .latents_gibbs_gaussian_data(y)

  # The pivot is found before the sampler's seed is set, so the ML search
  # does not move the chains' stream.
  pivot_means <- if (identical(settings$pivot, "ml")) {
    pivot_fit <- lpa(data, vars, n_profiles = n_classes, seed = seed %||% 1L,
                     missing = if (anyNA(y)) "fiml" else "error")
    unname(as.matrix(pivot_fit$means))
  }

  .latents_local_seed(seed)
  chains <- lapply(seq_len(settings$n_chains), function(chain) {
    .latents_gibbs_gaussian_chain(parts, n_classes, settings$n_iter,
                                  settings$burn_in, settings$thin,
                                  settings$class_prior, prior_means,
                                  prior_variances, centre, spread)
  })

  classes <- seq_len(n_classes)
  block <- n_classes * n_items
  labels <- data.frame(
    parameter = rep(c("class_size", "mean", "variance"), c(n_classes, block, block)),
    class = c(classes, rep(classes, times = 2L * n_items)),
    indicator = c(rep(NA_character_, n_classes), rep(rep(vars, each = n_classes), 2L)),
    category = NA_character_, stringsAsFactors = FALSE)
  mean_columns <- n_classes + seq_len(block)
  variance_columns <- n_classes + block + seq_len(block)
  log_prior <- function(raw) {
    prior_mean <- rep(prior_means$mean, each = n_classes)
    prior_sd <- sqrt(rep(prior_means$variance, each = n_classes))
    shape <- rep(prior_variances$shape, each = n_classes)
    scale <- rep(prior_variances$scale, each = n_classes)
    lgamma(n_classes * settings$class_prior) -
      n_classes * lgamma(settings$class_prior) +
      (settings$class_prior - 1) * rowSums(log(raw[, classes, drop = FALSE])) +
      apply(raw, 1L, function(draw) {
        variance <- draw[variance_columns]
        sum(stats::dnorm(draw[mean_columns], prior_mean, prior_sd, log = TRUE)) +
          sum(shape * log(scale) - lgamma(shape) - (shape + 1) * log(variance) -
                scale / variance)
      })
  }
  .latents_bayes_result(
    chains, settings, log_prior = log_prior, pivot = pivot_means,
    columns = mean_columns, scale = sqrt(spread), labels = labels,
    conditional = function(draw) {
      .latents_gibbs_gaussian_membership(
        parts, draw[classes], matrix(draw[mean_columns], n_classes),
        matrix(draw[variance_columns], n_classes))$probabilities
    },
    model = "lpa", vars = vars,
    priors = if (is.null(mean_prior) && is.null(variance_prior)) {
      sprintf(paste("class sizes Dirichlet(%s), means N(indicator mean, 100 x",
                    "indicator variance), variances inverse gamma(1, indicator variance)"),
              format(settings$class_prior))
    } else {
      sprintf("class sizes Dirichlet(%s), means %s, variances %s",
              format(settings$class_prior),
              if (is.null(mean_prior)) "N(indicator mean, 100 x indicator variance)" else
                sprintf("N(%s, %s)", format(mean_prior[[1L]]), format(mean_prior[[2L]])),
              if (is.null(variance_prior)) "inverse gamma(1, indicator variance)" else
                sprintf("inverse gamma(%s, %s)", format(variance_prior[[1L]]),
                        format(variance_prior[[2L]])))
    },
    call = call)
}
