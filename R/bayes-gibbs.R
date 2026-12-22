# Bayesian latent class analysis by Gibbs sampling, `lca(estimator = "bayes")`.
#
# The model is the latent class model of `lca()`: class sizes pi, and for each
# class and item a vector of response probabilities. The priors are conjugate:
# pi ~ Dirichlet(class_prior), each response vector ~ Dirichlet(item_prior)
# (a Beta for a binary item). The sampler augments the data with each unit's
# class (Tanner & Wong 1987; Diebolt & Robert 1994) and alternates two full
# conditionals:
#   class of unit i      ~ Categorical(pi_k * prod_j theta_kj[y_ij])
#   pi                   ~ Dirichlet(class_prior + units per class)
#   theta_kj             ~ Dirichlet(item_prior + responses of class k to item j)
# A missing response adds nothing to either conditional (missing at random).
#
# Label switching is not prevented while sampling: every kept draw is
# relabelled afterwards to a pivot with the package's own matcher
# (`.multilpa_match_order()`, the one behind `align_labels()`), and the share
# of relabelled draws is reported per chain.

#' Refuse a value that is not a single whole number in a range
#' @param value The value.
#' @param argument Its name, for the message.
#' @param lower The smallest value accepted.
#' @return The value as an integer.
#' @noRd
.latents_bayes_count <- function(value, argument, lower = 1L) {
  valid <- is.numeric(value) && length(value) == 1L && is.finite(value) &&
    value >= lower && abs(value - round(value)) < sqrt(.Machine$double.eps)
  if (!valid) {
    stop(errorCondition(sprintf(
      "`%s` must be a single whole number of at least %d.", argument, lower),
      class = "latents_bad_argument", call = NULL))
  }
  as.integer(round(value))
}

#' Refuse a prior parameter that is not a single positive number
#' @param value The value.
#' @param argument Its name, for the message.
#' @return The value.
#' @noRd
.latents_bayes_positive <- function(value, argument) {
  valid <- is.numeric(value) && length(value) == 1L && is.finite(value) && value > 0
  if (!valid) {
    stop(errorCondition(sprintf(
      "`%s` must be a single positive number (a Dirichlet parameter).", argument),
      class = "latents_bad_argument", call = NULL))
  }
  as.numeric(value)
}

#' One-hot design of a categorical code matrix
#'
#' One column per item category, the items side by side; a missing response
#' is a row of zeros in its item's columns, so it adds nothing to a log
#' density or to a count.
#'
#' @param codes Integer matrix of category codes, units by items.
#' @param n_categories Number of categories of each item.
#' @return A units-by-`sum(n_categories)` matrix of zeros and ones, with the
#'   attribute `"item"`: the item of each column.
#' @noRd
.latents_gibbs_design <- function(codes, n_categories) {
  stopifnot("`codes` must be an integer matrix" = is.matrix(codes),
            "one category count per item is required" =
              length(n_categories) == ncol(codes))
  offsets <- cumsum(c(0L, n_categories[-length(n_categories)]))
  columns <- codes + rep(offsets, each = nrow(codes))
  observed <- !is.na(codes)
  design <- matrix(0, nrow(codes), sum(n_categories))
  design[cbind(row(codes)[observed], columns[observed])] <- 1
  attr(design, "item") <- rep(seq_along(n_categories), times = n_categories)
  design
}

#' Full conditional of class membership
#'
#' P(class k | responses, parameters) for every unit at once: the class size
#' times the product of the response probabilities of the unit's observed
#' responses, normalised over the classes, formed on the log scale.
#'
#' @param design The one-hot design of `.latents_gibbs_design()`.
#' @param sizes Class sizes, summing to one.
#' @param probabilities Classes-by-columns response probabilities, in the
#'   design's column order.
#' @return A list with `probabilities` (units by classes, rows summing to one)
#'   and `log_likelihood` (the observed-data log likelihood at the parameters).
#' @noRd
.latents_gibbs_membership <- function(design, sizes, probabilities) {
  log_joint <- tcrossprod(design, log(probabilities)) +
    rep(log(sizes), each = nrow(design))
  highest <- apply(log_joint, 1L, max)
  scaled <- exp(log_joint - highest)
  total <- rowSums(scaled)
  list(probabilities = scaled / total,
       log_likelihood = sum(highest + log(total)))
}

#' Parameters of the Dirichlet full conditionals
#'
#' @param design The one-hot design.
#' @param membership The class of every unit.
#' @param n_classes Number of classes.
#' @param class_prior,item_prior The Dirichlet parameters of the priors.
#' @return A list with `classes` (one parameter per class) and `items`
#'   (classes by design columns): the prior parameter plus the count.
#' @noRd
.latents_gibbs_conditional <- function(design, membership, n_classes,
                                       class_prior, item_prior) {
  indicator <- matrix(0, nrow(design), n_classes)
  indicator[cbind(seq_len(nrow(design)), membership)] <- 1
  list(classes = class_prior + tabulate(membership, n_classes),
       items = item_prior + crossprod(indicator, design))
}

#' Draw Dirichlet vectors, one per class and item
#'
#' Independent gamma variates normalised within each item's columns. A gamma
#' variate that underflows to zero is raised to the smallest positive double,
#' so that the log of a response probability stays finite.
#'
#' @param shape Classes-by-columns matrix of Dirichlet parameters.
#' @param item The item of each column.
#' @return A matrix of the same shape whose rows sum to one within each item.
#' @noRd
.latents_gibbs_dirichlet <- function(shape, item) {
  draws <- matrix(pmax(stats::rgamma(length(shape), shape), .Machine$double.xmin),
                  nrow(shape), ncol(shape))
  totals <- t(rowsum(t(draws), item, reorder = FALSE))
  draws / totals[, item, drop = FALSE]
}

#' Run one chain of the latent class Gibbs sampler
#'
#' @param design The one-hot design.
#' @param n_classes Number of classes.
#' @param n_iter,burn_in,thin Sweeps, sweeps discarded, and the thinning step.
#' @param class_prior,item_prior Dirichlet parameters.
#' @return A list with `draws` (kept sweeps by parameters: the class sizes,
#'   then the classes-by-columns response probabilities column by column) and
#'   `log_likelihood` (one per kept sweep).
#' @noRd
.latents_gibbs_chain <- function(design, n_classes, n_iter, burn_in, thin,
                                 class_prior, item_prior) {
  item <- attr(design, "item")
  kept <- seq.int(burn_in + thin, n_iter, by = thin)
  slot <- match(seq_len(n_iter), kept)
  draws <- matrix(NA_real_, length(kept), n_classes * (1L + ncol(design)))
  log_likelihood <- rep(NA_real_, length(kept))
  # The start is a draw from the prior of the response probabilities, with
  # equal class sizes: chains start apart, which is what R-hat needs.
  sizes <- rep(1 / n_classes, n_classes)
  probabilities <- .latents_gibbs_dirichlet(
    matrix(item_prior, n_classes, ncol(design)), item)
  # A `for` loop over sweeps is the algorithm: a Markov chain, each sweep
  # drawn given the one before it. Everything inside a sweep is vectorised
  # over units, classes and items.
  for (sweep in seq_len(n_iter)) {
    conditional <- .latents_gibbs_membership(design, sizes, probabilities)
    # The likelihood computed here belongs to the parameters of the previous
    # sweep, so it is stored with that sweep's draw.
    if (sweep > 1L && !is.na(slot[sweep - 1L])) {
      log_likelihood[slot[sweep - 1L]] <- conditional$log_likelihood
    }
    membership <- .latents_draw_rows(conditional$probabilities)
    shape <- .latents_gibbs_conditional(design, membership, n_classes,
                                        class_prior, item_prior)
    sizes <- .latents_gibbs_dirichlet(matrix(shape$classes, 1L),
                                      rep(1L, n_classes))[1L, ]
    probabilities <- .latents_gibbs_dirichlet(shape$items, item)
    if (!is.na(slot[sweep])) draws[slot[sweep], ] <- c(sizes, probabilities)
  }
  log_likelihood[length(kept)] <-
    .latents_gibbs_membership(design, sizes, probabilities)$log_likelihood
  list(draws = draws, log_likelihood = log_likelihood)
}

#' Log prior density of every draw
#'
#' @param draws Draws by parameters, as `.latents_gibbs_chain()` stores them.
#' @param n_classes Number of classes.
#' @param n_categories Categories per item.
#' @param class_prior,item_prior Dirichlet parameters.
#' @return One log density per draw.
#' @noRd
.latents_gibbs_log_prior <- function(draws, n_classes, n_categories,
                                     class_prior, item_prior) {
  classes <- seq_len(n_classes)
  constant <- lgamma(n_classes * class_prior) - n_classes * lgamma(class_prior) +
    n_classes * sum(lgamma(n_categories * item_prior) -
                      n_categories * lgamma(item_prior))
  constant +
    (class_prior - 1) * rowSums(log(draws[, classes, drop = FALSE])) +
    (item_prior - 1) * rowSums(log(draws[, -classes, drop = FALSE]))
}

#' Relabel every draw to a pivot
#'
#' Each draw takes the class order whose signature (response probabilities,
#' or class means in units of the indicators' standard deviations) is nearest
#' the pivot's, found by `.multilpa_match_order()`, the matcher that
#' `align_labels()`, the bootstrap and multiple-imputation pooling use.
#'
#' @param draws Draws by parameters; every parameter block has one row per
#'   class, stored column by column, the class sizes first.
#' @param pivot Classes-by-features signature of the pivot.
#' @param columns The columns of `draws` that hold the signature (default:
#'   all but the class sizes).
#' @param scale One divisor per feature, applied to the pivot and the draws.
#' @return A list with the relabelled `draws` and `orders` (draws by classes:
#'   new class `j` of a draw is its sampled class `orders[, j]`).
#' @noRd
.latents_gibbs_relabel <- function(draws, pivot,
                                   columns = seq.int(nrow(pivot) + 1L, ncol(draws)),
                                   scale = rep(1, ncol(pivot))) {
  n_classes <- nrow(pivot)
  stopifnot("the pivot must have one row per class and one column per feature" =
              length(columns) == length(pivot) && length(scale) == ncol(pivot))
  divisor <- rep(scale, each = n_classes)
  reference <- pivot / divisor
  position <- matrix(seq_len(ncol(draws)), n_classes)
  orders <- t(vapply(seq_len(nrow(draws)), function(draw) {
    .multilpa_match_order(reference,
                          matrix(draws[draw, columns] / divisor, n_classes))
  }, integer(n_classes)))
  if (n_classes == 1L) orders <- matrix(1L, nrow(draws), 1L)
  relabelled <- t(vapply(seq_len(nrow(draws)), function(draw) {
    draws[draw, as.vector(position[orders[draw, ], ])]
  }, numeric(ncol(draws))))
  list(draws = relabelled, orders = orders)
}

#' Split every chain in two halves
#' @param x Iterations-by-chains matrix of one parameter's draws.
#' @return A matrix with twice the chains and half the iterations; the middle
#'   iteration of an odd number is dropped.
#' @noRd
.latents_mcmc_split <- function(x) {
  n <- nrow(x)
  if (n < 2L) return(x)
  half <- n / 2
  cbind(x[seq_len(floor(half)), , drop = FALSE],
        x[seq.int(ceiling(half + 1), n), , drop = FALSE])
}

#' Split R-hat, the potential scale reduction factor
#'
#' Gelman and Rubin's (1992) factor on chains split in halves (Gelman et al.
#' 2013, section 11.4): `sqrt((B / W + n - 1) / n)`, with `B` the variance of
#' the chain means times `n`, `W` the mean within-chain variance and `n` the
#' iterations per split chain.
#'
#' @param x Iterations-by-chains matrix of one parameter's draws.
#' @return The factor, or `NA` when the draws do not vary or are too few.
#' @noRd
.latents_mcmc_rhat <- function(x) {
  x <- .latents_mcmc_split(as.matrix(x))
  n <- nrow(x)
  if (n < 2L || ncol(x) < 2L || anyNA(x)) return(NA_real_)
  within <- mean(apply(x, 2L, stats::var))
  if (!is.finite(within) || within <= 0) return(NA_real_)
  between <- n * stats::var(colMeans(x))
  sqrt((between / within + n - 1) / n)
}

#' Effective sample size of a posterior mean
#'
#' The number of chains times iterations divided by the integrated
#' autocorrelation time, on chains split in halves. Autocorrelations combine
#' the chains (Gelman et al. 2013, eq. 11.7), their sum is truncated at the
#' first pair of lags whose sum is not positive and made monotone (Geyer
#' 1992), with the correction for antithetic chains of Vehtari et al. (2021).
#'
#' @param x Iterations-by-chains matrix of one parameter's draws.
#' @return The effective sample size, or `NA` when the draws do not vary or
#'   are fewer than three per split chain.
#' @noRd
.latents_mcmc_ess <- function(x) {
  x <- .latents_mcmc_split(as.matrix(x))
  n <- nrow(x)
  chains <- ncol(x)
  if (n < 3L || anyNA(x)) return(NA_real_)
  # Biased autocovariance (divisor n) of every chain at every lag, by FFT.
  padded <- stats::nextn(2L * n)
  autocovariance <- apply(x, 2L, function(chain) {
    centred <- c(chain - mean(chain), rep(0, padded - n))
    Re(stats::fft(Mod(stats::fft(centred))^2, inverse = TRUE))[seq_len(n)] /
      (padded * n)
  })
  mean_variance <- mean(autocovariance[1L, ]) * n / (n - 1)
  variance <- mean_variance * (n - 1) / n
  if (chains > 1L) variance <- variance + stats::var(colMeans(x))
  if (!is.finite(variance) || variance <= 0) return(NA_real_)
  correlation <- 1 - (mean_variance - rowMeans(autocovariance)) / variance
  correlation[1L] <- 1
  # Pairs of lags (0, 1), (2, 3), ...: the sum stops at the first pair whose
  # sum is not positive, or at the last pair the series allows.
  last_start <- 2L * ceiling(max(n - 5L, 0L) / 2)
  starts <- seq.int(0L, last_start, by = 2L)
  starts <- starts[starts + 2L <= n]
  even <- correlation[starts + 1L]
  pair <- even + correlation[starts + 2L]
  stop_at <- which(!(pair > 0))
  stop_at <- if (length(stop_at) > 0L) stop_at[[1L]] else length(pair)
  summed <- if (stop_at > 1L) sum(cummin(pair[seq_len(stop_at - 1L)])) else 0
  tail <- if (isTRUE(pair[stop_at] >= 0) || isTRUE(even[stop_at] > 0)) {
    even[stop_at]
  } else 0
  total <- chains * n
  time <- max(-1 + 2 * summed + tail, 1 / log10(total))
  total / time
}

#' Posterior summary of every parameter
#'
#' @param draws Relabelled draws by parameters.
#' @param chain The chain of each draw.
#' @param labels Data frame with one row per parameter: `parameter`, `class`,
#'   `indicator`, `category`.
#' @return `labels` with `mean`, `median`, `sd`, `lower`, `upper`, `rhat`
#'   and `ess`.
#' @noRd
.latents_bayes_summary <- function(draws, chain, labels) {
  n_chains <- length(unique(chain))
  by_chain <- function(column) matrix(draws[, column], ncol = n_chains)
  columns <- seq_len(ncol(draws))
  quantiles <- apply(draws, 2L, stats::quantile, probs = c(0.025, 0.5, 0.975),
                     names = FALSE)
  cbind(labels, data.frame(
    mean = colMeans(draws),
    median = quantiles[2L, ],
    sd = apply(draws, 2L, stats::sd),
    lower = quantiles[1L, ],
    upper = quantiles[3L, ],
    rhat = vapply(columns, function(column) .latents_mcmc_rhat(by_chain(column)),
                  numeric(1)),
    ess = vapply(columns, function(column) .latents_mcmc_ess(by_chain(column)),
                 numeric(1))))
}

#' Posterior class probabilities of every unit
#'
#' The membership probabilities averaged over the relabelled draws
#' (Rao-Blackwellised: the conditional probabilities, not the sampled
#' classes).
#'
#' @param draws Relabelled draws by parameters.
#' @param conditional A function of one draw (a parameter vector) returning
#'   the units-by-classes membership probabilities at it.
#' @return A units-by-classes matrix whose rows sum to one.
#' @noRd
.latents_bayes_membership <- function(draws, conditional) {
  total <- conditional(draws[1L, ])
  # A `for` loop accumulates one units-by-classes matrix per draw; applying
  # over draws would hold draws x units x classes numbers at once.
  for (draw in seq_len(nrow(draws))[-1L]) {
    total <- total + conditional(draws[draw, ])
  }
  total / nrow(draws)
}

#' The largest or smallest defined diagnostic
#' @param value R-hat or effective sample sizes; a parameter that does not
#'   vary (one class) has none.
#' @param extreme `max` or `min`.
#' @return The extreme of the finite values, or `NA` when there is none.
#' @noRd
.latents_bayes_extreme <- function(value, extreme) {
  value <- value[is.finite(value)]
  if (length(value) == 0L) NA_real_ else extreme(value)
}

#' Run `lca(estimator = "bayes")`
#'
#' Refuses the arguments of the maximum likelihood engine, which the sampler
#' does not have, by name and with the package's condition class.
#'
#' @param data,vars,n_classes As in [lca()].
#' @param arguments The call's further arguments, as a named list.
#' @param refused Named logical: features of `lca()` given in the call that
#'   the sampler does not support.
#' @param call The `lca()` or `lpa()` call.
#' @param engine The sampler: `.latents_bayes_lca` or `.latents_bayes_lpa`.
#' @return An object of class `latents_bayes`.
#' @noRd
.latents_bayes_dispatch <- function(data, vars, n_classes, arguments, refused, call,
                                    engine = .latents_bayes_lca) {
  accepted <- setdiff(names(formals(engine)),
                      c("data", "vars", "n_classes", "call"))
  unknown <- setdiff(names(arguments), accepted)
  if (any(refused) || length(unknown) > 0L || is.null(names(arguments)) && length(arguments) > 0L) {
    stop(errorCondition(sprintf(
      "`estimator = \"bayes\"` does not take %s. It takes %s.",
      paste(sprintf("`%s`", c(names(refused)[refused], unknown)), collapse = ", "),
      paste(sprintf("`%s`", accepted), collapse = ", ")),
      class = "latents_bad_argument", call = NULL))
  }
  # The call is attached afterwards: `do.call()` would evaluate a call object
  # passed as an argument.
  fit <- do.call(engine, c(list(data = data, vars = vars, n_classes = n_classes),
                           arguments))
  fit$call <- call
  fit
}

#' Validate the sampler's settings
#'
#' @param vars,data The indicator names and the data.
#' @param n_classes,n_chains,n_iter,burn_in,thin,seed,class_prior,pivot As in
#'   `.latents_bayes_lca()`.
#' @return A list of the validated settings.
#' @noRd
.latents_bayes_settings <- function(data, vars, n_classes, n_chains, n_iter,
                                    burn_in, thin, seed, class_prior, pivot) {
  if (!is.character(vars) || length(vars) < 1L || anyNA(vars) ||
      anyDuplicated(vars) > 0L || !all(vars %in% names(data))) {
    stop(errorCondition(
      "`vars` must name distinct indicator columns of `data`.",
      class = "latents_bad_argument", call = NULL))
  }
  settings <- list(
    n_classes = .latents_bayes_count(n_classes, "n_classes"),
    n_chains = .latents_bayes_count(n_chains, "n_chains"),
    n_iter = .latents_bayes_count(n_iter, "n_iter", lower = 2L),
    burn_in = .latents_bayes_count(burn_in, "burn_in", lower = 0L),
    thin = .latents_bayes_count(thin, "thin"),
    class_prior = .latents_bayes_positive(class_prior, "class_prior"),
    pivot = .latents_match_arg(pivot, c("ml", "map"), "pivot"))
  if (settings$burn_in + 4L * settings$thin > settings$n_iter) {
    stop(errorCondition(
      "`n_iter` must leave at least four kept sweeps after `burn_in` and `thin`.",
      class = "latents_bad_argument", call = NULL))
  }
  .multilpa_check_seed(seed)
  c(settings, list(seed = seed))
}

#' Relabel, summarise and assemble the chains of a sampler
#'
#' @param chains One list per chain with `draws` and `log_likelihood`.
#' @param settings The validated settings.
#' @param log_prior A function of the draws matrix giving one log prior
#'   density per draw.
#' @param pivot The classes-by-features signature of the ML solution, or
#'   `NULL` for the draw of highest posterior density.
#' @param columns,scale The signature's columns in a draw and its divisors.
#' @param labels One row per parameter: `parameter`, `class`, `indicator`,
#'   `category`.
#' @param conditional A function of one draw giving the units-by-classes
#'   membership probabilities.
#' @param model `"lca"`, `"lpa"` or `"lta"`.
#' @param vars The indicator names.
#' @param priors One line describing the priors, for `print()`.
#' @param call The call to record.
#' @param class_columns The columns of a draw that hold one row per class
#'   (default: all of them); the signature's `columns` lie among them.
#' @param transition_columns The columns that hold a classes-by-classes
#'   matrix, column by column, whose rows and columns are both relabelled
#'   (a transition matrix), or several such matrices one after another; none
#'   by default. Any other column is kept as drawn (a parameter shared by the
#'   classes).
#' @param shares `NULL`, or draws by classes: the share of the data sampled
#'   in each class, relabelled like the draws and used for the smallest
#'   class of a chain in place of the first parameter block.
#' @param draw_names `NULL`, or the names of the columns of the draws.
#' @param second_level `NULL`, or the second level of classes of a two-level
#'   model, relabelled after the first: a list with `n` (the number of group
#'   classes), `columns` (the columns of a group-classes-by-classes matrix,
#'   column by column, whose columns follow the classes' order and whose rows
#'   are the group classes' signature), `size_columns` (the group class
#'   sizes), `pivot` (group classes by classes, or `NULL` for the draw of
#'   highest posterior density) and `shares` (draws by group classes: the
#'   share of the groups sampled in each).
#' @param after_relabel `NULL`, or a function of the draws relabelled so far,
#'   the draws as sampled and the orders (draws by classes) that returns the
#'   draws with the columns relabelled that the rules above do not cover
#'   (logit coefficients, which change with the reference class).
#' @return An object of class `latents_bayes`.
#' @noRd
.latents_bayes_result <- function(chains, settings, log_prior, pivot, columns, scale,
                                  labels, conditional, model, vars, priors, call,
                                  class_columns = NULL, transition_columns = integer(),
                                  shares = NULL, draw_names = NULL,
                                  second_level = NULL, after_relabel = NULL) {
  n_classes <- settings$n_classes
  classes <- seq_len(n_classes)
  raw <- do.call(rbind, lapply(chains, `[[`, "draws"))
  class_columns <- class_columns %||% seq_len(ncol(raw))
  kept <- nrow(chains[[1L]]$draws)
  chain <- rep(seq_len(settings$n_chains), each = kept)
  log_posterior <- unlist(lapply(chains, `[[`, "log_likelihood")) + log_prior(raw)
  pivot <- pivot %||% matrix(raw[which.max(log_posterior), columns], n_classes)
  relabelled <- .latents_gibbs_relabel(raw[, class_columns, drop = FALSE], pivot,
                                       columns, scale)
  draws <- raw
  draws[, class_columns] <- relabelled$draws
  if (length(transition_columns) > 0L) {
    # New entry (i, j) of a draw's matrix is its sampled entry
    # (order[i], order[j]); the matrix is stored column by column.
    from <- relabelled$orders[, rep(classes, times = n_classes), drop = FALSE]
    to <- relabelled$orders[, rep(classes, each = n_classes), drop = FALSE]
    stopifnot("the transition columns hold whole matrices" =
                length(transition_columns) %% n_classes^2 == 0L)
    # The same permutation in every matrix: the position within a matrix,
    # moved on by the matrices before it.
    within <- (to - 1L) * n_classes + from
    offsets <- seq.int(0L, length(transition_columns) - n_classes^2, by = n_classes^2)
    draws[, transition_columns] <- matrix(
      raw[, transition_columns, drop = FALSE][cbind(
        rep(seq_len(nrow(raw)), times = length(transition_columns)),
        as.vector(within) + rep(offsets, each = length(within)))], nrow(raw))
  }
  group_orders <- NULL
  if (!is.null(second_level)) {
    n_second <- second_level$n
    # The draw of highest posterior density is its own pivot at the first
    # level, so its group classes are the pivot as they were drawn.
    second_pivot <- second_level$pivot %||%
      matrix(raw[which.max(log_posterior), second_level$columns], n_second)
    second <- t(vapply(seq_len(nrow(raw)), function(draw) {
      signature <- matrix(raw[draw, second_level$columns],
                          n_second)[, relabelled$orders[draw, ], drop = FALSE]
      order <- .multilpa_match_order(second_pivot, signature)
      c(order, signature[order, ], raw[draw, second_level$size_columns][order])
    }, numeric(n_second * (n_classes + 2L))))
    group_orders <- matrix(as.integer(second[, seq_len(n_second)]), nrow(raw))
    draws[, second_level$columns] <-
      second[, n_second + seq_len(n_second * n_classes), drop = FALSE]
    draws[, second_level$size_columns] <-
      second[, n_second * (n_classes + 1L) + seq_len(n_second), drop = FALSE]
  }
  if (!is.null(after_relabel)) draws <- after_relabel(draws, raw, relabelled$orders)
  sizes <- if (is.null(shares)) draws[, classes, drop = FALSE] else {
    matrix(shares[cbind(rep(seq_len(nrow(raw)), times = n_classes),
                        as.vector(relabelled$orders))], nrow(raw))
  }
  colnames(draws) <- draw_names %||% ifelse(
    is.na(labels$indicator), sprintf("%s[%d]", labels$parameter, labels$class),
    ifelse(is.na(labels$category),
           sprintf("%s[%d,%s]", labels$parameter, labels$class, labels$indicator),
           sprintf("%s[%d,%s,%s]", labels$parameter, labels$class, labels$indicator,
                   labels$category)))
  parameters <- .latents_bayes_summary(draws, chain, labels)
  rownames(parameters) <- NULL

  membership <- .latents_bayes_membership(draws, conditional)
  posteriors <- data.frame(row = seq_len(nrow(membership)),
                           class = max.col(membership, ties.method = "first"),
                           membership)
  names(posteriors) <- c("row", "class", sprintf("probability_%d", classes))

  identity <- matrix(classes, nrow(draws), n_classes, byrow = TRUE)
  moved <- rowSums(relabelled$orders != identity) > 0L
  order_key <- apply(relabelled$orders, 1L, paste, collapse = "-")
  # Within a chain, the draws that left the labelling the chain mostly sat in.
  switched <- unlist(lapply(split(order_key, chain), function(key) {
    key != names(which.max(table(key)))
  }), use.names = FALSE)
  chain_table <- data.frame(
    chain = seq_len(settings$n_chains),
    draws = kept,
    relabelled = as.vector(tapply(moved, chain, mean)),
    switched = as.vector(tapply(switched, chain, mean)),
    smallest_class = vapply(seq_len(settings$n_chains), function(one) {
      min(colMeans(sizes[chain == one, , drop = FALSE]))
    }, numeric(1)),
    log_posterior = as.vector(tapply(log_posterior, chain, mean)))
  moved_groups <- NULL
  if (!is.null(group_orders)) {
    second <- seq_len(second_level$n)
    moved_groups <- rowSums(group_orders != matrix(second, nrow(draws), length(second),
                                                   byrow = TRUE)) > 0L
    group_sizes <- matrix(second_level$shares[cbind(
      rep(seq_len(nrow(raw)), times = length(second)), as.vector(group_orders))],
      nrow(raw))
    chain_table <- cbind(
      chain_table[c("chain", "draws", "relabelled", "switched", "smallest_class")],
      relabelled_groups = as.vector(tapply(moved_groups, chain, mean)),
      smallest_group_class = vapply(seq_len(settings$n_chains), function(one) {
        min(colMeans(group_sizes[chain == one, , drop = FALSE]))
      }, numeric(1)),
      chain_table["log_posterior"])
  }

  fit <- structure(list(
    parameters = parameters, posteriors = posteriors, chains = chain_table,
    draws = data.frame(chain = chain,
                       iteration = rep(seq.int(settings$burn_in + settings$thin,
                                               settings$n_iter, by = settings$thin),
                                       times = settings$n_chains),
                       log_posterior = log_posterior, draws, check.names = FALSE),
    relabelled = mean(moved), pivot = settings$pivot, model = model,
    n_classes = n_classes, vars = vars, n = nrow(membership),
    settings = settings, priors = priors, call = call), class = "latents_bayes")
  if (!is.null(moved_groups)) fit$relabelled_groups <- mean(moved_groups)
  worst <- .latents_bayes_extreme(parameters$rhat, max)
  if (is.finite(worst) && worst > 1.1) {
    warning(warningCondition(sprintf(paste(
      "The chains have not converged: the largest R-hat is %.2f (above 1.1).",
      "Run more sweeps (`n_iter`) or a longer `burn_in`."), worst),
      class = "latents_no_converge", call = NULL))
  }
  fit
}

#' Fit a latent class model by Gibbs sampling
#'
#' The engine behind `lca(estimator = "bayes")`.
#'
#' @param data,vars,n_classes As in [lca()].
#' @param n_chains Number of chains (default 4), run one after another from
#'   the one `seed`.
#' @param n_iter Sweeps per chain, burn-in included (default 2000).
#' @param burn_in Sweeps discarded at the start of each chain (default half).
#' @param thin Every `thin`-th sweep after the burn-in is kept (default 1).
#' @param seed `NULL`, or a seed; the caller's random stream is restored.
#' @param class_prior,item_prior Dirichlet parameters of the class sizes and
#'   of each class's response probabilities of an item (default 1: uniform).
#' @param pivot `"ml"` (default): draws are relabelled to the maximum
#'   likelihood solution of [lca()]; `"map"`: to the draw with the highest
#'   posterior density.
#' @param call The call to record.
#' @return An object of class `latents_bayes`.
#' @noRd
.latents_bayes_lca <- function(data, vars, n_classes, n_chains = 4L,
                               n_iter = 2000L, burn_in = floor(n_iter / 2),
                               thin = 1L, seed = NULL, class_prior = 1,
                               item_prior = 1, pivot = c("ml", "map"),
                               call = NULL) {
  settings <- .latents_bayes_settings(data, vars, n_classes, n_chains, n_iter,
                                      burn_in, thin, seed, class_prior, pivot)
  item_prior <- .latents_bayes_positive(item_prior, "item_prior")
  settings$item_prior <- item_prior
  n_classes <- settings$n_classes
  class_prior <- settings$class_prior

  encoded <- .multilpa_encode_categorical(data[vars])
  design <- .latents_gibbs_design(encoded$codes, encoded$n_categories)

  # The pivot is found before the sampler's seed is set, so the ML search
  # does not move the chains' stream.
  pivot_probabilities <- if (identical(settings$pivot, "ml")) {
    pivot_fit <- lca(data, vars, n_classes = n_classes, seed = seed %||% 1L,
                     missing = if (anyNA(encoded$codes)) "fiml" else "error")
    unname(do.call(cbind, lapply(pivot_fit$response_probabilities[vars], as.matrix)))
  }

  .latents_local_seed(seed)
  chains <- lapply(seq_len(settings$n_chains), function(chain) {
    .latents_gibbs_chain(design, n_classes, settings$n_iter, settings$burn_in,
                         settings$thin, class_prior, item_prior)
  })

  classes <- seq_len(n_classes)
  item <- attr(design, "item")
  labels <- data.frame(
    parameter = rep(c("class_size", "response_probability"),
                    c(n_classes, n_classes * ncol(design))),
    class = c(classes, rep(classes, times = ncol(design))),
    indicator = c(rep(NA_character_, n_classes), rep(vars[item], each = n_classes)),
    category = c(rep(NA_character_, n_classes),
                 rep(unlist(encoded$levels, use.names = FALSE), each = n_classes)),
    stringsAsFactors = FALSE)
  .latents_bayes_result(
    chains, settings,
    log_prior = function(raw) {
      .latents_gibbs_log_prior(raw, n_classes, encoded$n_categories, class_prior,
                               item_prior)
    },
    pivot = pivot_probabilities,
    columns = seq.int(n_classes + 1L, n_classes * (1L + ncol(design))),
    scale = rep(1, ncol(design)), labels = labels,
    conditional = function(draw) {
      .latents_gibbs_membership(design, draw[classes],
                                matrix(draw[-classes], n_classes))$probabilities
    },
    model = "lca", vars = vars,
    priors = sprintf("class sizes Dirichlet(%s), response probabilities Dirichlet(%s)",
                     format(class_prior), format(item_prior)),
    call = call)
}

#' @noRd
#' @export
print.latents_bayes <- function(x, ...) {
  settings <- x$settings
  two_level <- x$model %in% c("multilca", "multilpa")
  cat(sprintf(
    "Bayesian %slatent %s analysis (Gibbs sampling): %d %s, %d indicators, %d %s%s\n",
    if (two_level) "two-level " else "",
    c(lca = "class", lpa = "profile", lta = "transition", multilca = "class",
      multilpa = "profile")[[x$model]],
    x$n_classes, if (identical(x$model, "lta")) "profiles" else "classes",
    length(x$vars), x$n, if (two_level) "rows" else "units",
    if (identical(x$model, "lta")) {
      sprintf(", %d rows, up to %d occasions", x$n_rows, x$n_occasions)
    } else if (two_level) {
      sprintf(", %d group classes of %d groups", x$n_group_classes, x$n_groups)
    } else ""))
  cat(sprintf(
    "%d chains of %d sweeps, burn-in %d, thinning %d: %d draws kept\n",
    settings$n_chains, settings$n_iter, settings$burn_in, settings$thin,
    nrow(x$draws)))
  cat(sprintf("Priors: %s\n", x$priors))
  cat(sprintf("Relabelled to the %s pivot: %.1f%% of the draws\n",
              if (identical(x$pivot, "ml")) "maximum likelihood" else
                "highest posterior density",
              100 * x$relabelled))
  if (two_level) {
    cat(sprintf("Group classes relabelled: %.1f%% of the draws\n",
                100 * x$relabelled_groups))
  }
  cat(sprintf("Largest R-hat %.3f, smallest effective sample size %.0f\n\n",
              .latents_bayes_extreme(x$parameters$rhat, max),
              .latents_bayes_extreme(x$parameters$ess, min)))
  shown <- c("mean", "median", "sd", "lower", "upper", "rhat", "ess")
  sizes <- if (identical(x$model, "lta")) {
    x$parameters[x$parameters$parameter %in% c("initial", "transition"),
                 c("parameter", "class", "to",
                   intersect("occasion", names(x$parameters)), shown)]
  } else if (two_level) {
    x$parameters[x$parameters$parameter %in% c("group_class_size", "class_size"),
                 c("parameter", "group_class", "class", shown)]
  } else x$parameters[x$parameters$parameter == "class_size", c("class", shown)]
  print(sizes, row.names = FALSE, digits = 3L)
  cat("\nas.data.frame() gives every parameter; what = \"posteriors\", \"chains\"",
      "or \"draws\" the other tables.\n")
  if (two_level) {
    cat("get_results(x, \"group_posteriors\") gives the groups' group classes.\n")
  }
  invisible(x)
}

#' @noRd
#' @export
as.data.frame.latents_bayes <- function(x, row.names = NULL, optional = FALSE,
                                        what = c("parameters", "posteriors",
                                                 "chains", "draws"), ...) {
  what <- .latents_match_arg(what, c("parameters", "posteriors", "chains", "draws"))
  x[[what]]
}

#' The group posteriors of a two-level Bayesian fit as a table
#'
#' The table `get_results(fit, "group_posteriors")` gives for a
#' maximum-likelihood two-level fit, without its `log_likelihood` (a sampler
#' has no maximised likelihood of a group).
#'
#' @param x A `latents_bayes` fit of `multilca()` or `multilpa()`.
#' @param format `"long"`: one row per group and group class. `"wide"`: one
#'   row per group.
#' @return A data frame: `group`, `group_size`, `group_class`, `posterior` and
#'   `modal` (long), or `group`, `group_size`, `group_class` (the modal one)
#'   and a column `posterior_group_class_<h>` per group class (wide).
#' @noRd
.latents_bayes_group_posterior_frame <- function(x, format = "long") {
  if (is.null(x$group_posteriors)) {
    stop(errorCondition(paste(
      "`\"group_posteriors\"` is the table of a two-level fit",
      "(`multilca()` or `multilpa()` with `estimator = \"bayes\"`)."),
      class = "latents_bad_argument", call = NULL))
  }
  if (!is.character(format) || length(format) != 1L || !format %in% c("long", "wide")) {
    stop(errorCondition("`format` must be \"long\" or \"wide\".",
                        class = "latents_bad_argument", call = NULL))
  }
  posteriors <- x$group_posteriors
  n_groups <- nrow(posteriors)
  group_classes <- seq_len(ncol(posteriors))
  modal <- max.col(posteriors, ties.method = "first")
  if (identical(format, "long")) {
    return(data.frame(
      group = rep(x$group_values, times = length(group_classes)),
      group_size = rep(x$group_sizes, times = length(group_classes)),
      group_class = rep(group_classes, each = n_groups),
      posterior = as.vector(posteriors),
      modal = rep(group_classes, each = n_groups) == rep(modal, times = length(group_classes)),
      stringsAsFactors = FALSE))
  }
  wide <- as.data.frame(posteriors)
  names(wide) <- sprintf("posterior_group_class_%d", group_classes)
  cbind(data.frame(group = x$group_values, group_size = x$group_sizes, group_class = modal,
                   stringsAsFactors = FALSE), wide)
}

#' @noRd
#' @export
get_results.latents_bayes <- function(x, what = NULL, ...) {
  # The groups' table is asked for as of a maximum-likelihood two-level fit.
  if (identical(what, "group_posteriors")) {
    return(.latents_bayes_group_posterior_frame(x, ...))
  }
  as.data.frame(x, what = what %||% "parameters")
}

#' @noRd
#' @export
summary.latents_bayes <- function(object, ...) {
  object$parameters
}
