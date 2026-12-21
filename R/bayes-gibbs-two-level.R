# Bayesian two-level latent class and profile analysis by Gibbs sampling,
# `multilca(estimator = "bayes")` and `multilpa(estimator = "bayes")`.
#
# The model is the nonparametric two-level model of `multilpa()` (family
# "profiles"): every group belongs to one of H group classes, every row to one
# of K classes, the class proportions differ between the group classes and
# the measurement does not (categorical indicators with free response
# probabilities, Gaussian indicators with class means and variances that
# differ between classes or are shared by them). Priors, all independent:
#   group class sizes               ~ Dirichlet(group_prior)
#   class sizes of a group class    ~ Dirichlet(class_prior), one per group class
#   response probabilities          ~ Dirichlet(item_prior)
#   means, variances                ~ N(m, v), inverse gamma(a, b), as in lpa()
# The sampler augments the data with every group's group class and every
# row's class. Each sweep draws them jointly: the group class of a group with
# the classes of its rows summed out,
#   P(group class h | rows of the group) proportional to
#     size_h * prod_rows sum_k size_hk * f_k(row),
# and then the class of every row given its group's group class,
#   P(class k | row, group class h) proportional to size_hk * f_k(row).
# The parameters follow from their conjugate full conditionals:
#   group class sizes   ~ Dirichlet(group_prior + groups per group class)
#   sizes of class h    ~ Dirichlet(class_prior + rows per class in its groups)
#   measurement         the conditionals of lca() and lpa().
# A missing value adds nothing to a conditional.
#
# Labels switch at both levels and are resolved at both afterwards: every
# draw's classes are matched to the pivot's by the measurement, and then its
# group classes by their class sizes (in the relabelled order of the classes).

#' Run one chain of the two-level Gibbs sampler
#'
#' @param design,parts The categorical design and the Gaussian data, or `NULL`.
#' @param group The group of every row, `1` to `n_groups`.
#' @param n_groups,n_classes,n_group_classes Numbers of groups, classes and
#'   group classes.
#' @param n_iter,burn_in,thin Sweeps, sweeps discarded, and the thinning step.
#' @param priors A list with `group`, `class`, `item` (Dirichlet parameters),
#'   `mean` and `variance` (as in `.latents_gibbs_gaussian_conditional()`).
#' @param equal_variances Whether the classes share each indicator's variance.
#' @param centre,spread The Gaussian indicators' means and variances, for the
#'   start.
#' @return A list with `draws` (kept sweeps by parameters: the response
#'   probabilities, the means and, when they differ between classes, the
#'   variances, each classes by columns; then the class sizes, group classes
#'   by classes, column by column; then the group class sizes; then the shared
#'   variances), `shares` and `group_shares` (kept sweeps by classes and by
#'   group classes: the share of the rows and of the groups sampled in each)
#'   and `log_likelihood`.
#' @noRd
.latents_gibbs_two_level_chain <- function(design, parts, group, n_groups, n_classes,
                                           n_group_classes, n_iter, burn_in, thin,
                                           priors, equal_variances, centre, spread) {
  item <- attr(design, "item")
  n_columns <- if (is.null(design)) 0L else ncol(design)
  n_items <- length(centre)
  n_rows <- length(group)
  kept <- seq.int(burn_in + thin, n_iter, by = thin)
  slot <- match(seq_len(n_iter), kept)
  width <- n_classes * (n_columns + n_items * (2L - equal_variances)) +
    n_group_classes * (n_classes + 1L) + n_items * equal_variances
  draws <- matrix(NA_real_, length(kept), width)
  shares <- matrix(NA_real_, length(kept), n_classes)
  group_shares <- matrix(NA_real_, length(kept), n_group_classes)
  log_likelihood <- rep(NA_real_, length(kept))
  # The start: equal group class sizes, the class sizes of every group class
  # drawn from a uniform Dirichlet, response probabilities drawn from their
  # prior, means scattered around the indicators' means by one standard
  # deviation. Chains start apart.
  group_sizes <- rep(1 / n_group_classes, n_group_classes)
  sizes <- .latents_gibbs_dirichlet(matrix(1, n_group_classes, n_classes),
                                    rep(1L, n_classes))
  probabilities <- if (n_columns > 0L) {
    .latents_gibbs_dirichlet(matrix(priors$item, n_classes, n_columns), item)
  }
  variances <- matrix(rep(spread, each = n_classes), n_classes)
  means <- matrix(rep(centre, each = n_classes) +
                    stats::rnorm(n_classes * n_items) * sqrt(variances), n_classes)
  one_block <- rep(1L, n_classes)
  # A `for` loop over sweeps is the algorithm: a Markov chain, each sweep
  # drawn given the one before it.
  for (sweep in seq_len(n_iter)) {
    weights <- .latents_gibbs_two_level_weights(
      .latents_gibbs_lta_emission(design, parts, probabilities, means, variances),
      group, n_groups, group_sizes, sizes)
    # The likelihood computed here belongs to the parameters of the previous
    # sweep, so it is stored with that sweep's draw.
    if (sweep > 1L && !is.na(slot[sweep - 1L])) {
      log_likelihood[slot[sweep - 1L]] <- weights$log_likelihood
    }
    group_class <- .latents_gibbs_lta_draw(weights$groups)
    membership <- .latents_gibbs_lta_draw(
      weights$density * sizes[group_class[group], , drop = FALSE])
    in_group_class <- tabulate(group_class, n_group_classes)
    group_sizes <- .latents_gibbs_dirichlet(
      matrix(priors$group + in_group_class, 1L), rep(1L, n_group_classes))[1L, ]
    counts <- matrix(tabulate((membership - 1L) * n_group_classes +
                                group_class[group], n_group_classes * n_classes),
                     n_group_classes)
    sizes <- .latents_gibbs_dirichlet(priors$class + counts, one_block)
    measured <- .latents_gibbs_measurement(design, parts, membership, n_classes,
                                           means, variances, priors, equal_variances)
    probabilities <- measured$probabilities
    means <- measured$means
    variances <- measured$variances
    if (!is.na(slot[sweep])) {
      draws[slot[sweep], ] <- c(probabilities, means, if (!equal_variances) variances,
                                sizes, group_sizes,
                                if (equal_variances) variances[1L, ])
      shares[slot[sweep], ] <- tabulate(membership, n_classes) / n_rows
      group_shares[slot[sweep], ] <- in_group_class / n_groups
    }
  }
  log_likelihood[length(kept)] <- .latents_gibbs_two_level_weights(
    .latents_gibbs_lta_emission(design, parts, probabilities, means, variances),
    group, n_groups, group_sizes, sizes)$log_likelihood
  list(draws = draws, shares = shares, group_shares = group_shares,
       log_likelihood = log_likelihood)
}

#' The group classes' weights with the rows' classes summed out
#'
#' @param emission Rows-by-classes log densities.
#' @param group The group of every row, `1` to `n_groups`.
#' @param n_groups Number of groups.
#' @param group_sizes Group class sizes.
#' @param sizes Group-classes-by-classes class sizes, rows summing to one.
#' @return A list with `density` (rows by classes: the densities, each row
#'   divided by its largest), `groups` (groups by group classes: the
#'   probability of each group class given the group's rows) and
#'   `log_likelihood` (the observed-data log likelihood).
#' @noRd
.latents_gibbs_two_level_weights <- function(emission, group, n_groups, group_sizes,
                                             sizes) {
  highest <- .latents_gibbs_lta_row_max(emission)
  density <- exp(emission - highest)
  # log sum_k size_hk f_k(row), rows by group classes, then summed over the
  # rows of every group; the groups are numbered 1 to `n_groups`, so the
  # sorted sums are in the groups' order.
  by_group <- unname(rowsum(log(tcrossprod(density, sizes)), group, reorder = TRUE))
  joint <- by_group + rep(log(group_sizes), each = n_groups)
  top <- .latents_gibbs_lta_row_max(joint)
  scaled <- exp(joint - top)
  total <- rowSums(scaled)
  list(density = density, groups = scaled / total,
       log_likelihood = sum(top + log(total)) + sum(highest))
}

#' The pivot of the two levels, from the maximum likelihood fit
#'
#' @param arguments The arguments of the `multilpa()` call that define the
#'   model.
#' @param categorical,continuous The indicators of each kind, in the sampler's
#'   order.
#' @return A list with `classes` (classes by features: the response
#'   probabilities of the categorical indicators, then the means of the
#'   continuous ones) and `groups` (group classes by classes: the class sizes).
#' @noRd
.latents_bayes_two_level_pivot <- function(arguments, categorical, continuous) {
  fit <- do.call(multilpa, arguments)
  probabilities <- if (length(categorical) > 0L) {
    do.call(cbind, lapply(fit$response_probabilities[categorical], as.matrix))
  }
  means <- if (length(continuous) > 0L) {
    as.matrix(fit$means)[, continuous, drop = FALSE]
  }
  list(classes = unname(cbind(probabilities, means)),
       groups = unname(as.matrix(fit$profile_probabilities)))
}

#' Fit a two-level latent class or profile model by Gibbs sampling
#'
#' The engine behind `multilpa(estimator = "bayes")` and
#' `multilca(estimator = "bayes")`.
#'
#' @param data,vars,id,n_group_classes,variance_model,missing,categorical As
#'   in [multilpa()].
#' @param n_classes The number of classes (`n_profiles`).
#' @param n_chains,n_iter,burn_in,thin,seed,pivot,call As in
#'   `.latents_bayes_lca()`.
#' @param class_prior Dirichlet parameter of the class sizes of every group
#'   class (default 1: uniform).
#' @param group_prior Dirichlet parameter of the group class sizes (default 1).
#' @param item_prior Dirichlet parameter of the response probabilities of a
#'   categorical indicator (default 1).
#' @param mean_prior,variance_prior As in `.latents_bayes_lpa()`.
#' @return An object of class `latents_bayes`.
#' @noRd
.latents_bayes_two_level <- function(data, vars, n_classes, id = NULL,
                                     n_group_classes = 2L,
                                     variance_model = c("varying", "equal"),
                                     missing = c("error", "fiml"),
                                     categorical = character(),
                                     n_chains = 4L, n_iter = 2000L,
                                     burn_in = floor(n_iter / 2), thin = 1L,
                                     seed = NULL, class_prior = 1, group_prior = 1,
                                     item_prior = 1, mean_prior = NULL,
                                     variance_prior = NULL, pivot = c("ml", "map"),
                                     call = NULL) {
  .latents_require(
    "`id` must be a single column name; a two-level model needs the groups the rows are nested in" =
      is.character(id) && length(id) == 1L && !is.na(id),
    "`categorical` must be a character vector of indicator names" =
      is.character(categorical) && !anyNA(categorical))
  variance_model <- .latents_match_arg(variance_model, c("varying", "equal"),
                                       "variance_model")
  missing <- .latents_match_arg(missing, c("error", "fiml"), "missing")
  .multilpa_check_columns(data, vars, id)
  if (anyDuplicated(categorical) || !all(categorical %in% vars)) {
    stop(errorCondition("`categorical` must name distinct indicators listed in `vars`.",
                        class = "latents_bad_categorical", call = NULL))
  }
  settings <- .latents_bayes_settings(data, vars, n_classes, n_chains, n_iter,
                                      burn_in, thin, seed, class_prior, pivot)
  n_classes <- settings$n_classes
  n_group_classes <- .latents_bayes_count(n_group_classes, "n_group_classes")
  settings$n_group_classes <- n_group_classes
  settings$group_prior <- .latents_bayes_positive(group_prior, "group_prior")
  settings$item_prior <- .latents_bayes_positive(item_prior, "item_prior")
  mean_prior <- .latents_bayes_pair(mean_prior, "mean_prior", first_positive = FALSE)
  variance_prior <- .latents_bayes_pair(variance_prior, "variance_prior",
                                        first_positive = TRUE)
  measurement <- .multilpa_prepare_indicators(data, vars, categorical, missing,
                                              formals(multilpa)$min_probability)
  continuous <- measurement$continuous
  groups <- .multilpa_prepare_groups(data[[id]])
  if (n_group_classes > 1L && (n_classes < 2L || groups$n == nrow(data))) {
    stop(errorCondition(paste(
      "More than one group class needs at least two classes and a group with",
      "more than one row: the group classes differ in their class sizes only."),
      class = "latents_unidentified", call = NULL))
  }

  design <- if (length(categorical) > 0L) {
    .latents_gibbs_design(measurement$codes, measurement$n_categories)
  }
  n_columns <- if (is.null(design)) 0L else ncol(design)
  item <- attr(design, "item")
  n_items <- length(continuous)
  parts <- if (n_items > 0L) .latents_gibbs_gaussian_data(measurement$x)
  centre <- colMeans(measurement$x, na.rm = TRUE)
  spread <- apply(measurement$x, 2L, stats::var, na.rm = TRUE)
  if (n_items > 0L && (anyNA(spread) || any(spread <= 0))) {
    stop(errorCondition(
      "Every continuous indicator needs at least two observed values that differ.",
      class = "latents_bad_argument", call = NULL))
  }
  equal_variances <- identical(variance_model, "equal") && n_items > 0L
  priors <- list(
    group = settings$group_prior, class = settings$class_prior,
    item = settings$item_prior,
    mean = list(
      mean = if (is.null(mean_prior)) centre else rep(mean_prior[[1L]], n_items),
      variance = if (is.null(mean_prior)) 100 * spread else rep(mean_prior[[2L]], n_items)),
    variance = list(
      shape = rep(if (is.null(variance_prior)) 1 else variance_prior[[1L]], n_items),
      scale = if (is.null(variance_prior)) spread else rep(variance_prior[[2L]], n_items)))
  settings$mean_prior <- priors$mean
  settings$variance_prior <- priors$variance
  settings$variance_model <- variance_model

  # The pivot is found before the sampler's seed is set, so the ML search
  # does not move the chains' stream.
  pivots <- if (identical(settings$pivot, "ml")) {
    .latents_bayes_two_level_pivot(
      list(data = data, vars = vars, id = id, n_profiles = n_classes,
           n_group_classes = n_group_classes, variance_model = variance_model,
           missing = missing, categorical = categorical, seed = seed %||% 1L),
      categorical, continuous)
  }

  .latents_local_seed(seed)
  chains <- lapply(seq_len(settings$n_chains), function(chain) {
    .latents_gibbs_two_level_chain(design, parts, groups$index, groups$n, n_classes,
                                   n_group_classes, settings$n_iter,
                                   settings$burn_in, settings$thin, priors,
                                   equal_variances, centre, spread)
  })

  classes <- seq_len(n_classes)
  group_classes <- seq_len(n_group_classes)
  block <- n_classes * n_items
  probability_columns <- seq_len(n_classes * n_columns)
  mean_columns <- n_classes * n_columns + seq_len(block)
  class_width <- n_classes * (n_columns + n_items * (2L - equal_variances))
  size_columns <- class_width + seq_len(n_group_classes * n_classes)
  group_columns <- max(size_columns) + group_classes
  variance_columns <- if (equal_variances) max(group_columns) + seq_len(n_items) else {
    n_classes * n_columns + block + seq_len(block)
  }
  missing_text <- NA_character_
  label <- function(parameter, class = NA_integer_, group_class = NA_integer_,
                    indicator = missing_text, category = missing_text) {
    data.frame(parameter = parameter, group_class = group_class, class = class,
               indicator = indicator, category = category, stringsAsFactors = FALSE)
  }
  labels <- rbind(
    if (n_columns > 0L) {
      label("response_probability", rep(classes, times = n_columns),
            indicator = rep(categorical[item], each = n_classes),
            category = rep(unlist(measurement$encoded$levels, use.names = FALSE),
                           each = n_classes))
    },
    if (n_items > 0L) {
      label("mean", rep(classes, times = n_items),
            indicator = rep(continuous, each = n_classes))
    },
    if (n_items > 0L && !equal_variances) {
      label("variance", rep(classes, times = n_items),
            indicator = rep(continuous, each = n_classes))
    },
    label("class_size", rep(classes, each = n_group_classes),
          group_class = rep(group_classes, times = n_classes)),
    label("group_class_size", group_class = group_classes),
    if (equal_variances) label("variance", indicator = continuous))
  draw_names <- ifelse(
    labels$parameter == "class_size",
    sprintf("class_size[%d,%d]", labels$group_class, labels$class),
    ifelse(labels$parameter == "group_class_size",
           sprintf("group_class_size[%d]", labels$group_class),
           ifelse(is.na(labels$class), sprintf("variance[%s]", labels$indicator),
                  ifelse(is.na(labels$category),
                         sprintf("%s[%d,%s]", labels$parameter, labels$class,
                                 labels$indicator),
                         sprintf("%s[%d,%s,%s]", labels$parameter, labels$class,
                                 labels$indicator, labels$category)))))

  weights_at <- function(draw) {
    variances <- if (n_items == 0L) matrix(0, n_classes, 0L) else if (equal_variances) {
      matrix(draw[variance_columns], n_classes, n_items, byrow = TRUE)
    } else matrix(draw[variance_columns], n_classes)
    emission <- .latents_gibbs_lta_emission(
      design, parts, if (n_columns > 0L) matrix(draw[probability_columns], n_classes),
      matrix(draw[mean_columns], n_classes), variances)
    sizes <- matrix(draw[size_columns], n_group_classes)
    weights <- .latents_gibbs_two_level_weights(emission, groups$index, groups$n,
                                                draw[group_columns], sizes)
    c(weights, list(sizes = sizes))
  }
  log_dirichlet_constant <- function(parameter, size) {
    lgamma(size * parameter) - size * lgamma(parameter)
  }
  log_prior <- function(raw) {
    density <- log_dirichlet_constant(priors$group, n_group_classes) +
      (priors$group - 1) * rowSums(log(raw[, group_columns, drop = FALSE])) +
      n_group_classes * log_dirichlet_constant(priors$class, n_classes) +
      (priors$class - 1) * rowSums(log(raw[, size_columns, drop = FALSE]))
    if (n_columns > 0L) {
      density <- density +
        n_classes * sum(log_dirichlet_constant(priors$item, measurement$n_categories)) +
        (priors$item - 1) * rowSums(log(raw[, probability_columns, drop = FALSE]))
    }
    if (n_items > 0L) {
      times <- if (equal_variances) 1L else n_classes
      shape <- rep(priors$variance$shape, each = times)
      scale <- rep(priors$variance$scale, each = times)
      prior_mean <- rep(priors$mean$mean, each = n_classes)
      prior_sd <- sqrt(rep(priors$mean$variance, each = n_classes))
      density <- density + apply(raw, 1L, function(draw) {
        variance <- draw[variance_columns]
        sum(stats::dnorm(draw[mean_columns], prior_mean, prior_sd, log = TRUE)) +
          sum(shape * log(scale) - lgamma(shape) - (shape + 1) * log(variance) -
                scale / variance)
      })
    }
    density
  }
  describe <- function(prior, default, template) {
    if (is.null(prior)) default else sprintf(template, format(prior[[1L]]),
                                             format(prior[[2L]]))
  }
  fit <- .latents_bayes_result(
    chains, settings, log_prior = log_prior, pivot = pivots$classes,
    columns = c(probability_columns, mean_columns),
    scale = c(rep(1, n_columns), sqrt(spread)), labels = labels,
    conditional = function(draw) {
      # P(class | the group's rows): the classes given each group class,
      # weighted by the group classes' probabilities for the row's group.
      weights <- weights_at(draw)
      Reduce(`+`, lapply(group_classes, function(group_class) {
        joint <- weights$density * rep(weights$sizes[group_class, ],
                                       each = nrow(weights$density))
        weights$groups[groups$index, group_class] * joint / rowSums(joint)
      }))
    },
    model = if (n_items == 0L) "multilca" else "multilpa", vars = vars,
    priors = paste(c(
      sprintf("group class sizes Dirichlet(%s), class sizes of a group class Dirichlet(%s)",
              format(priors$group), format(priors$class)),
      if (n_columns > 0L) sprintf("response probabilities Dirichlet(%s)",
                                  format(priors$item)),
      if (n_items > 0L) sprintf(
        "means %s, variances %s",
        describe(mean_prior, "N(indicator mean, 100 x indicator variance)", "N(%s, %s)"),
        describe(variance_prior, "inverse gamma(1, indicator variance)",
                 "inverse gamma(%s, %s)"))), collapse = ", "),
    call = call, class_columns = seq_len(class_width),
    shares = do.call(rbind, lapply(chains, `[[`, "shares")),
    draw_names = draw_names,
    second_level = list(
      n = n_group_classes, columns = size_columns, size_columns = group_columns,
      pivot = pivots$groups,
      shares = do.call(rbind, lapply(chains, `[[`, "group_shares"))))
  # The posteriors are one row per row of the data, its group named beside
  # it; the groups' own table follows.
  fit$posteriors <- cbind(
    fit$posteriors["row"],
    stats::setNames(data.frame(data[[id]], stringsAsFactors = FALSE), id),
    fit$posteriors[setdiff(names(fit$posteriors), "row")])
  relabelled <- as.matrix(fit$draws[draw_names])
  group_membership <- .latents_bayes_membership(relabelled, function(draw) {
    weights_at(draw)$groups
  })
  group_posteriors <- data.frame(groups$values,
                                 max.col(group_membership, ties.method = "first"),
                                 group_membership, stringsAsFactors = FALSE)
  names(group_posteriors) <- c(id, "group_class",
                               sprintf("probability_%d", group_classes))
  fit$group_posteriors <- group_posteriors
  fit$n <- nrow(data)
  fit$n_groups <- groups$n
  fit$n_group_classes <- n_group_classes
  fit
}
