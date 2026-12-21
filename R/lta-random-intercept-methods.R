# Tables and methods of a random-intercept transition fit.

#' Names of the tables a random-intercept transition fit offers
#' @param fit A `multilpa_ri_lta` fit, or `NULL` for the tables of any fit.
#' @return A character vector; the first is the primary table. A fit has the
#'   measurement tables of the kinds of indicator it holds: `"responses"`
#'   (binary), `"ordinal"`, `"count_means"` and `"profiles"` (continuous).
#' @noRd
.lta_ri_tables <- function(fit = NULL) {
  family <- if (is.null(fit)) c("binary", "ordinal", "count", "continuous") else
    fit$spec$family
  measurement <- c(binary = "responses", ordinal = "ordinal", count = "count_means",
                   continuous = "profiles")
  c("transitions", if (identical(fit$order, 2L)) "second_order_transitions",
    "initial", if (isTRUE(fit$mover_stayer)) "group_classes",
    unname(measurement[names(measurement) %in% family]),
    "loadings", if (!is.null(fit)) .lta_rix_tables(fit), "coefficients",
    "random_intercepts", "assignments", "posteriors",
    "entropy", "information_criteria", "fit", "starts",
    if (!is.null(fit[["data"]])) "data")
}

#' Covariance of the packed parameters
#'
#' @param fit A `multilpa_ri_lta` fit.
#' @param type `"observed"` (inverse observed information), `"robust"` (the
#'   sandwich with the persons as clusters) or `"opg"` (inverse outer product
#'   of the persons' scores). A fit with sampling weights is a pseudo
#'   likelihood fit: it has the sandwich only.
#' @param defaulted Whether the caller left the type at its default; a
#'   weighted fit then takes the sandwich.
#' @return A named covariance matrix. Raises `latents_boundary_fit` when the
#'   fit is at a boundary or its information is not positive definite, and
#'   `latents_unsupported_weights` for another type than the sandwich asked
#'   of a weighted fit.
#' @noRd
.lta_ri_vcov <- function(fit, type = c("observed", "robust", "opg"),
                         defaulted = FALSE) {
  type <- .latents_weighted_vcov(.latents_is_weighted(fit), match.arg(type), defaulted)
  if (identical(fit$max_iter, 0L)) {
    stop(errorCondition(paste(
      "This fit was not estimated (`max_iter = 0`), so it has no covariance",
      "of its parameters."), class = "latents_boundary_fit", call = NULL))
  }
  if (isTRUE(fit$boundary) || is.null(fit$information)) {
    stop(errorCondition(paste(
      "This fit is at a boundary, or its observed information is not positive",
      "definite, so it has no Wald covariance."),
      class = "latents_boundary_fit", call = NULL))
  }
  bread <- .inference_invert(fit$information)
  # The persons' weighted scores: a pattern's score, once per person, times
  # the person's weight, so the squares of the weights add up.
  meat <- crossprod(sqrt(fit$pattern_square_weights %||% fit$pattern_weights) *
                      fit$unit_scores)
  if (!identical(type, "observed")) {
    .inference_require_rank(fit$unit_scores, paste(
      "%d distinct response patterns give scores of rank %d for %d parameters;",
      "the robust and outer-product covariances need at least as many",
      "patterns as parameters. Use the observed information."), formatted = TRUE)
  }
  covariance <- switch(type,
    observed = bread,
    robust = .inference_sandwich(bread, meat, fit$group_sample_size),
    opg = .inference_invert(meat))
  dimnames(covariance) <- list(names(fit$coefficients), names(fit$coefficients))
  covariance
}

#' The reported quantities that are functions of the packed parameters
#'
#' Transition and initial probabilities; for a binary or ordinal indicator
#' the category probabilities in each profile, averaged over the intercept;
#' for a count its mean averaged over the intercept, `exp(b + lambda^2 / 2)`;
#' for a continuous indicator its mean and residual variance.
#'
#' @param fit A `multilpa_ri_lta` fit.
#' @return A list with `layout`, a data frame with one row per quantity
#'   (`kind`, `profile`, `item` and `category` as positions, and `scale`, the
#'   scale its interval is formed on), and `transform`, a function of a
#'   packed vector returning the quantities in that order.
#' @noRd
.lta_ri_derived <- function(fit) {
  if (!is.null(fit$spec$extension)) return(.lta_rix_derived(fit))
  n_profiles <- fit$n_profiles
  profiles <- seq_len(n_profiles)
  spec <- fit$spec
  rows <- function(kind, profile, item, category = NA_integer_, scale = "probability",
                   occasion = NA_integer_) {
    # A kind the fit has no indicator of gives no rows.
    n_rows <- length(profile)
    data.frame(kind = rep(kind, n_rows), profile = profile,
               item = rep_len(item, n_rows), category = rep_len(category, n_rows),
               scale = rep(scale, n_rows), occasion = rep_len(occasion, n_rows))
  }
  # Transitions per move, or under a covariate: a matrix for each occasion
  # moved into, averaged over the persons who make the move.
  by_occasion <- isTRUE(fit$by_occasion)
  moves <- if (by_occasion) seq_len(fit$n_occasions - 1L) else 1L
  binary <- which(spec$family == "binary")
  counted <- which(spec$family == "count")
  layout <- do.call(rbind, c(
    list(rows("transition", rep(rep(profiles, times = n_profiles), times = length(moves)),
              NA_integer_, rep(rep(profiles, each = n_profiles), times = length(moves)),
              occasion = if (by_occasion) rep(moves + 1L, each = n_profiles^2) else
                NA_integer_),
         rows("initial", profiles, NA_integer_),
         # At order 2 the moves after the first: `item` is the profile
         # before, `profile` the current one and `category` the destination.
         if (identical(fit$order, 2L)) {
           rows("transition2", rep(rep(profiles, times = n_profiles), times = n_profiles),
                rep(rep(profiles, each = n_profiles), times = n_profiles),
                rep(profiles, each = n_profiles^2))
         },
         # With a stayer class: the shares of movers and stayers, and the
         # stayers' initial distribution.
         if (isTRUE(fit$mover_stayer)) {
           rbind(rows("group_class", 1:2, NA_integer_),
                 rows("stayer_initial", profiles, NA_integer_))
         },
         rows("response", rep(profiles, times = length(binary)),
              rep(binary, each = n_profiles), 2L)),
    lapply(spec$ordinal, function(item) {
      categories <- seq_len(spec$n_categories[item])
      rows("ordinal", rep(profiles, each = length(categories)), item,
           rep(categories, times = n_profiles))
    }),
    list(rows("count_mean", rep(profiles, times = length(counted)),
              rep(counted, each = n_profiles), scale = "positive"),
         rows("mean", rep(profiles, times = length(spec$gaussian)),
              rep(spec$gaussian, each = n_profiles), scale = "real"),
         rows("variance", rep(profiles, times = length(spec$gaussian)),
              rep(spec$gaussian, each = n_profiles), scale = "positive"))))
  points <- seq(-8, 8, length.out = 1601L)
  weight <- stats::dnorm(points) * (points[2L] - points[1L])
  transform <- function(theta) {
    parameters <- .lta_ri_unpack(theta, n_profiles, spec)
    ordinal <- unlist(lapply(spec$ordinal, function(item) {
      # Profiles in turn, each with its categories.
      as.vector(vapply(profiles, function(profile) {
        fitted <- .lta_ri_ordinal(
          parameters$intercepts[profile, item] + parameters$loadings[item] * points,
          parameters$category[[item]])
        drop(weight %*% fitted$probabilities)
      }, numeric(spec$n_categories[item])))
    }))
    averaged <- if (!is.null(fit$chain)) {
      .lta_ri_chain_average(parameters, fit$chain, fit$pattern_weights,
                            fit$pattern_within)
    }
    c(if (by_occasion) unlist(lapply(averaged$transition, as.vector)) else
        as.vector(averaged$pooled %||% exp(parameters$log_transition)),
      averaged$initial %||% exp(parameters$log_initial),
      # Pairs by destinations, the pair of `i` and `j` in row (i - 1) K + j.
      if (!is.null(parameters$log_second)) as.vector(exp(parameters$log_second)),
      if (isTRUE(fit$mover_stayer)) {
        exp(c(parameters$log_classes, parameters$log_stayer_initial))
      },
      as.vector(.lta_ri_marginal_probability(
        parameters$intercepts[, binary, drop = FALSE], parameters$loadings[binary])),
      ordinal,
      as.vector(exp(sweep(parameters$intercepts[, counted, drop = FALSE], 2L,
                          parameters$loadings[counted]^2 / 2, "+"))),
      as.vector(parameters$intercepts[, spec$gaussian, drop = FALSE]),
      as.vector(parameters$variance[, spec$gaussian, drop = FALSE]))
  }
  list(layout = layout, transform = transform)
}

#' Estimates, standard errors and intervals of the reported quantities
#'
#' @param fit A `multilpa_ri_lta` fit.
#' @param level Confidence level.
#' @param vcov_type Covariance type, as for `.lta_ri_vcov()`.
#' @return A list with `coefficients` (the packed parameters) and `derived`
#'   (the quantities of `.lta_ri_derived()`, delta method, beside their
#'   layout), each a data frame with `estimate`, `standard_error`,
#'   `statistic`, `p_value`, `conf_low` and `conf_high`. Standard errors are
#'   `NA` when the fit has no Wald covariance.
#' @noRd
.lta_ri_inference <- function(fit, level, vcov_type, defaulted = FALSE) {
  derived <- .lta_ri_derived(fit)
  theta <- fit$coefficients
  values <- derived$transform(theta)
  # The type is checked whether or not the fit has a covariance: a type a
  # weighted fit does not offer is refused, not answered with `NA`.
  vcov_type <- .latents_weighted_vcov(.latents_is_weighted(fit), vcov_type, defaulted)
  available <- !isTRUE(fit$boundary) && !is.null(fit$information)
  covariance <- if (available) .lta_ri_vcov(fit, vcov_type)
  standard_error <- if (available) sqrt(diag(covariance)) else rep(NA_real_, length(theta))
  derived_error <- if (available) {
    .inference_delta_se(
      .inference_numeric_jacobian(derived$transform, theta, scale = standard_error),
      covariance)
  } else rep(NA_real_, length(values))
  wald <- function(estimate, error, kind) {
    table <- .inference_wald(unname(estimate), unname(error), level)
    bounds <- .multilpa_wald_bounds(table$estimate, table$std_error, kind,
                                    .inference_critical(level))
    data.frame(estimate = table$estimate, standard_error = table$std_error,
               statistic = table$statistic, p_value = table$p_value,
               conf_low = bounds$low, conf_high = bounds$high)
  }
  list(coefficients = wald(theta, standard_error, rep("real", length(theta))),
       derived = cbind(derived$layout,
                       wald(values, derived_error, derived$layout$scale)))
}

#' Build one table of a random-intercept transition fit
#' @param fit A `multilpa_ri_lta` fit.
#' @param what Table name.
#' @param level,vcov_type Confidence level and covariance type of the tables
#'   that carry standard errors.
#' @return A data frame.
#' @noRd
.lta_ri_table <- function(fit, what, level = 0.95, vcov_type = "observed",
                          defaulted = FALSE) {
  n_profiles <- fit$n_profiles
  profiles <- seq_len(n_profiles)
  items <- fit$vars
  spec <- fit$spec
  inference <- if (what %in% c("transitions", "second_order_transitions", "initial",
                               "group_classes", "responses", "ordinal",
                               "count_means", "profiles", "loadings",
                               "coefficients", "direct_effects", "group_classes",
                               "group_coefficients")) {
    .lta_ri_inference(fit, level, vcov_type, defaulted)
  }
  # A model with options builds the tables its options change.
  if (!is.null(spec$extension)) {
    table <- .lta_rix_table(fit, what, inference)
    if (!is.null(table)) return(table)
  }
  interval <- c("estimate", "standard_error", "conf_low", "conf_high")
  # The rows of one kind of derived quantity, the estimate under its name.
  derived <- function(kind, name) {
    cells <- inference$derived[inference$derived$kind == kind, , drop = FALSE]
    names(cells)[match("estimate", names(cells))] <- name
    cells
  }
  measured <- c("standard_error", "conf_low", "conf_high")
  category_label <- function(item, position) {
    vapply(seq_along(item), function(row) {
      fit$categorical_levels[[items[item[row]]]][position[row]]
    }, character(1))
  }
  blocks <- .lta_ri_blocks(n_profiles, spec)
  switch(what,
    transitions = {
      # One row per move, by origin and then destination, as in the table of
      # the other transition fits; the cells are stored column by column.
      cells <- derived("transition", "probability")
      names(cells)[match(c("profile", "category"), names(cells))] <- c("from", "to")
      if (!isTRUE(fit$by_occasion)) {
        cells <- cells[order(cells$from, cells$to), ]
        return(data.frame(cells[c("from", "to", "probability", measured)],
                          expected_count = as.vector(t(fit$transition_counts)),
                          origin_expected_count = rowSums(fit$transition_counts)[cells$from],
                          stable = cells$from == cells$to, row.names = NULL))
      }
      # One block per occasion moved into, as the other transition fits
      # give them.
      cells <- cells[order(cells$occasion, cells$from, cells$to), ]
      counts <- fit$transition_counts_by_occasion
      data.frame(cells[c("occasion", "from", "to", "probability", measured)],
                 expected_count = unlist(lapply(counts, function(count) as.vector(t(count)))),
                 origin_expected_count = unlist(lapply(counts, function(count) {
                   rep(rowSums(count), each = n_profiles)
                 })),
                 stable = cells$from == cells$to, row.names = NULL)
    },
    second_order_transitions = {
      # One row per profile before, current profile and destination, as in
      # the table of the other transition fits.
      cells <- derived("transition2", "probability")
      names(cells)[match(c("item", "profile", "category"), names(cells))] <-
        c("previous", "from", "to")
      pair <- (cells$previous - 1L) * n_profiles + cells$from
      table <- data.frame(
        cells[c("previous", "from", "to", "probability", measured)],
        expected_count = fit$second_order_counts[cbind(pair, cells$to)],
        origin_expected_count = rowSums(fit$second_order_counts)[pair],
        stable = cells$from == cells$to, row.names = NULL)
      table[order(table$previous, table$from, table$to), , drop = FALSE] |>
        `rownames<-`(NULL)
    },
    group_classes = {
      # The share of each class and, for the stayers, the posterior count.
      shares <- derived("group_class", "probability")
      weight <- fit$sampling_weights %||% rep(1, fit$n_groups)
      staying <- sum((weight * fit$stayer_posteriors)[!is.na(fit$stayer_posteriors)])
      total <- sum(weight[!is.na(fit$stayer_posteriors)])
      data.frame(group_class = c("movers", "stayers"),
                 shares[c("probability", measured)],
                 count = c(total - staying, staying), row.names = NULL)
    },
    initial = if (isTRUE(fit$mover_stayer)) {
      # The movers' initial distribution, then the stayers'.
      cells <- rbind(derived("initial", "probability"),
                     derived("stayer_initial", "probability"))
      data.frame(group_class = rep(c("movers", "stayers"), each = n_profiles),
                 cells[c("profile", "probability", measured)], row.names = NULL)
    } else data.frame(
      derived("initial", "probability")[c("profile", "probability", measured)],
      prevalence = {
        # Of the sample: each row by its person's sampling weight.
        weight <- (fit$sampling_weights[fit$group_index] %||%
                     rep(1, fit$n_observations))[fit$informative]
        unname(colSums(fit$subject_posteriors[fit$informative, , drop = FALSE] *
                         weight) / sum(weight))
      },
      row.names = NULL),
    responses = {
      second <- derived("response", "probability")
      first <- second
      first$probability <- 1 - second$probability
      first$conf_low <- 1 - second$conf_high
      first$conf_high <- 1 - second$conf_low
      first$category <- 1L
      # By indicator, category and profile, as in the other fits' table.
      table <- rbind(first, second)
      table <- table[order(table$item, table$category, table$profile), ]
      data.frame(profile = table$profile, indicator = items[table$item],
                 category = category_label(table$item, table$category),
                 table[c("probability", measured)], row.names = NULL)
    },
    ordinal = {
      table <- derived("ordinal", "probability")
      data.frame(profile = table$profile, indicator = items[table$item],
                 category = category_label(table$item, table$category),
                 table[c("probability", measured)], row.names = NULL)
    },
    count_means = {
      table <- derived("count_mean", "mean")
      data.frame(profile = table$profile, indicator = items[table$item],
                 table[c("mean", measured)], row.names = NULL)
    },
    profiles = {
      table <- derived("mean", "mean")
      spread <- derived("variance", "variance")
      data.frame(profile = table$profile, indicator = items[table$item],
                 table[c("mean", measured)], variance = spread$variance,
                 variance_standard_error = spread$standard_error, row.names = NULL)
    },
    loadings = data.frame(indicator = items,
                          inference$coefficients[blocks$loadings, ],
                          row.names = NULL),
    coefficients = data.frame(
      parameter = names(fit$coefficients),
      block = rep(c("intercept", "loading", "initial", "transition", "category",
                    "variance", "stayer", "transition2"),
                  lengths(blocks[c("intercepts", "loadings", "initial", "transition",
                                   "category", "variance", "stayer", "second")])),
      inference$coefficients, row.names = NULL),
    random_intercepts = stats::setNames(
      data.frame(fit$group_values, fit$random_intercepts, row.names = NULL),
      c(fit$id, names(fit$random_intercepts))),
    assignments = {
      # A row that is not classified has no modal posterior either.
      modal <- cbind(seq_len(fit$n_observations), fit$subject_profiles)
      added <- stats::setNames(
        data.frame(fit$subject_profiles, 1 - fit$subject_posteriors[modal],
                   unname(fit$subject_posteriors), row.names = NULL),
        c("profile", "uncertainty", paste0("posterior_profile_", profiles)))
      frame <- .latents_joinable_data(fit, names(added)) %||% stats::setNames(
        data.frame(fit$group_values[fit$group_index], fit$time_values),
        c(fit$id, fit$time))
      .latents_unmark_data(cbind(frame, added))
    },
    posteriors = data.frame(
      row = rep(seq_len(fit$n_observations), times = n_profiles),
      group = rep(fit$group_index, times = n_profiles),
      profile = rep(profiles, each = fit$n_observations),
      posterior = as.vector(fit$subject_posteriors),
      modal = rep(fit$subject_profiles, times = n_profiles) ==
        rep(profiles, each = fit$n_observations)),
    entropy = {
      classified <- fit$subject_posteriors[fit$informative, , drop = FALSE]
      entropy_sum <- -sum(ifelse(classified > 0, classified * log(classified), 0))
      data.frame(level = "individuals", n_classes = n_profiles,
                 n_units = nrow(classified), entropy_sum = entropy_sum,
                 relative_entropy = 1 - entropy_sum / (nrow(classified) * log(n_profiles)))
    },
    information_criteria = data.frame(
      log_likelihood = fit$log_likelihood, n_parameters = fit$n_parameters,
      aic = fit$aic, bic_groups = fit$bic, bic_individual = fit$bic_individual),
    fit = data.frame(
      n_profiles = n_profiles, log_likelihood = fit$log_likelihood,
      n_parameters = fit$n_parameters, aic = fit$aic, bic = fit$bic,
      bic_individual = fit$bic_individual, n_groups = fit$n_groups,
      n_observations = fit$n_observations, n_occasions = fit$n_occasions,
      converged = fit$converged, boundary = fit$boundary,
      n_best_replicated = fit$n_best_replicated, n_nodes = fit$n_nodes,
      quadrature_error = fit$quadrature_error, max_score = fit$max_score,
      lta_log_likelihood = fit$baseline$log_likelihood,
      lta_n_parameters = fit$baseline$n_parameters,
      lta_converged = fit$baseline$converged),
    starts = fit$starts,
    data = .latents_unmark_data(.latents_fit_data(fit)))
}

#' @noRd
#' @export
get_results.multilpa_ri_lta <- function(x, what = "transitions", level = 0.95,
                                        vcov_type = c("observed", "robust", "opg"),
                                        ...) {
  .latents_require("`level` must be a single finite number in (0, 1)" =
    is.numeric(level) && length(level) == 1L && is.finite(level) && level > 0 && level < 1)
  what <- .multilpa_match_table(what, .lta_ri_tables(x))
  .multilpa_check_table_arguments(what, character(), list(...))
  defaulted <- missing(vcov_type)
  vcov_type <- .latents_match_arg(vcov_type, c("observed", "robust", "opg"), "vcov_type")
  if (identical(what, "all")) {
    return(stats::setNames(lapply(.lta_ri_tables(x), function(name) {
      .lta_ri_table(x, name, level, vcov_type, defaulted)
    }), .lta_ri_tables(x)))
  }
  .lta_ri_table(x, what, level, vcov_type, defaulted)
}

#' @noRd
#' @param row.names The row names of the result, as in the generic.
#' @param optional Unused; part of the generic.
#' @export
as.data.frame.multilpa_ri_lta <- function(x, row.names = NULL, optional = FALSE,
                                          what = "transitions", ...) {
  if (identical(what, "all")) {
    stop(errorCondition(paste(
      "`as.data.frame()` returns one table; `get_results(x, what = \"all\")`",
      "returns them all."), class = "latents_bad_argument", call = NULL))
  }
  result <- .latents_unrounded(get_results.multilpa_ri_lta(x, what = what, ...))
  row.names(result) <- row.names
  result
}

#' @noRd
#' @export
print.multilpa_ri_lta <- function(x, ...) {
  described <- c(
    if (identical(x$transitions %||% "homogeneous", "homogeneous")) {
      "homogeneous transitions"
    } else "transitions per occasion",
    if (length(x$transition_covariates) > 0L) "transition covariates",
    if (length(x$initial_covariates) > 0L) "initial covariates",
    if (isTRUE(x$mover_stayer)) "a stayer class",
    if (identical(x$order, 2L)) "second order",
    if (identical(x$measurement, "occasion")) "measurement per occasion",
    if (identical(x$measurement, "partial")) "partial measurement invariance",
    if (length(x$direct_effects) > 0L) "direct effects",
    if (isTRUE(x$n_group_classes > 1L)) sprintf("%d group classes", x$n_group_classes),
    if (length(x$group_covariates) > 0L) "group covariates")
  cat(sprintf(paste0(
    "Latent transition model with a random intercept: %d profiles ",
    "(", paste(described, collapse = ", "), ")\n",
    "%d groups, %d observations, %d occasions; log-likelihood %.3f, ",
    "%d parameters, BIC %.3f\n",
    "Without the random intercept: log-likelihood %.3f, %d parameters\n",
    "converged: %s; %d quadrature nodes\n"),
    x$n_profiles, x$n_groups, x$n_observations, x$n_occasions, x$log_likelihood,
    x$n_parameters, x$bic, x$baseline$log_likelihood, x$baseline$n_parameters,
    if (x$converged) "yes" else "no", x$n_nodes))
  .latents_print_weights(x)
  cat(sprintf(paste("Tables: get_results(x, what = ), e.g. \"transitions\",",
                    "\"loadings\", \"%s\"; summary(x).\n"), .lta_ri_tables(x)[3L]))
  invisible(x)
}

#' Summary of a random-intercept transition fit
#'
#' @param object A `multilpa_ri_lta` fit.
#' @param ... `level` and `vcov_type`, for the tables with standard errors;
#'   anything else raises `latents_bad_argument`.
#' @return A `summary_multilpa_ri_lta` object holding every table of the fit.
#' @noRd
#' @export
summary.multilpa_ri_lta <- function(object, ...) {
  extra <- list(...)
  supplied <- names(extra) %||% rep("", length(extra))
  .multilpa_reject_extra_arguments(
    extra[is.na(match(supplied, c("level", "vcov_type")))], "summary()",
    "A transition fit's summary takes `level` and `vcov_type`.")
  structure(list(
    n_profiles = object$n_profiles, n_groups = object$n_groups,
    n_observations = object$n_observations, n_occasions = object$n_occasions,
    n_parameters = object$n_parameters, log_likelihood = object$log_likelihood,
    aic = object$aic, bic = object$bic, bic_individual = object$bic_individual,
    converged = object$converged, boundary = object$boundary,
    n_nodes = object$n_nodes, baseline = object$baseline,
    tables = do.call(get_results.multilpa_ri_lta, c(list(object, "all"), extra))),
    class = "summary_multilpa_ri_lta")
}

#' @noRd
#' @export
print.summary_multilpa_ri_lta <- function(x, digits = NULL, rows = 10L, ...) {
  .latents_require("`x` must be a `summary_multilpa_ri_lta` object" =
                     inherits(x, "summary_multilpa_ri_lta"))
  .multilpa_check_print_arguments(digits, rows)
  cat(sprintf("Latent transition model with a random intercept: %d profiles\n",
              x$n_profiles))
  cat(sprintf("Observations: %d; groups: %d; up to %d occasions\n",
              x$n_observations, x$n_groups, x$n_occasions))
  cat(sprintf("Parameters: %d; converged: %s; quadrature nodes: %d\n",
              x$n_parameters, x$converged, x$n_nodes))
  cat(sprintf("Log likelihood: %.6f; AIC: %.3f\nBIC (groups): %.3f; BIC (individuals): %.3f\n",
              x$log_likelihood, x$aic, x$bic, x$bic_individual))
  cat(sprintf("Without the random intercept: log likelihood %.6f, %d parameters\n",
              x$baseline$log_likelihood, x$baseline$n_parameters))
  if (!isTRUE(x$converged)) cat("WARNING: best start did not converge.\n")
  if (isTRUE(x$boundary)) cat("WARNING: the fit is at a boundary.\n")
  .multilpa_print_tables(x$tables, rows = rows, digits = digits)
  .multilpa_print_table_footer(x$tables)
  invisible(x)
}

#' @noRd
#' @export
get_results.summary_multilpa_ri_lta <- function(x, what = NULL, ...) {
  what <- .multilpa_match_table(what, names(x$tables))
  .multilpa_check_table_arguments(what, character(), list(...))
  if (identical(what, "all")) return(x$tables)
  x$tables[[what]]
}

#' @noRd
#' @param row.names,optional Unused; part of the generic.
#' @export
as.data.frame.summary_multilpa_ri_lta <- function(x, row.names = NULL,
                                                  optional = FALSE, ...) {
  .multilpa_coerce(x, row.names, list(...))
}

#' @noRd
#' @export
coef.multilpa_ri_lta <- function(object, ...) object$coefficients

#' @noRd
#' @param type Covariance type, as `vcov_type`.
#' @export
vcov.multilpa_ri_lta <- function(object, type = c("observed", "robust", "opg"), ...) {
  .latents_warn_unused_arguments(list(...), "vcov()",
                                 "Choose the covariance with `type =`.")
  defaulted <- missing(type)
  .lta_ri_vcov(object, .latents_match_formal(type), defaulted)
}

#' @noRd
#' @export
logLik.multilpa_ri_lta <- function(object, ...) {
  structure(object$log_likelihood, df = object$n_parameters,
            nobs = object$group_sample_size, class = "logLik")
}

#' @noRd
#' @export
nobs.multilpa_ri_lta <- function(object, ...) object$group_sample_size

#' @noRd
#' @export
plot.multilpa_ri_lta <- function(x, main = NULL, subtitle = NULL, ...) {
  .latents_warn_unused_arguments(
    list(...), "plot()",
    "Style the returned plot with ggplot2, for example `+ ggplot2::theme()`.")
  .gg_require()
  frame <- .lta_ri_table(x, "transitions")
  frame$from <- factor(frame$from)
  frame$to <- factor(frame$to)
  # The same white-to-blue probability ramp and legible ink as the other
  # transition fits' view.
  frame$text_colour <- .gg_ink(.gg_probability_fill(frame$probability))
  ggplot2::ggplot(frame, ggplot2::aes(x = to, y = from, fill = probability)) +
    ggplot2::geom_tile(colour = "white") +
    ggplot2::geom_text(ggplot2::aes(label = sprintf("%.2f", probability),
                                    colour = text_colour), size = 3.2) +
    ggplot2::scale_colour_identity() +
    .gg_probability_scale("Probability") +
    .gg_theme() +
    ggplot2::labs(x = "To", y = "From") +
    .gg_titles(main, subtitle, "Transition probabilities",
               "With a random intercept for each unit", NULL)
}

# One group class and homogeneous transitions: the fitted matrix is the
# network, with nothing to pool. Transitions per occasion, or under a
# covariate, are pooled by their expected moves, as the other transition
# fits' are.
#' @noRd
#' @export
get_tna.multilpa_ri_lta <- function(x, ...) {
  .multilpa_require_tna()
  if (isTRUE(x$mover_stayer)) {
    stop(errorCondition(paste(
      "get_tna() gives one network of the fitted transitions, which are the",
      "movers' alone; the stayer class has none."),
      class = "latents_unsupported_tna", call = NULL))
  }
  if (identical(x$order, 2L)) {
    stop(errorCondition(paste(
      "get_tna() gives one network of first-order transitions; a second-order",
      "chain has none. Read get_results(fit, \"second_order_transitions\")."),
      class = "latents_unsupported_tna", call = NULL))
  }
  totals <- rowSums(x$transition_counts)
  if (any(totals <= 0)) {
    .multilpa_warn_tna_empty_rows(
      "the rows of get_results(fit, \"transitions\") whose `origin_expected_count` is 0")
  }
  states <- rownames(x$transition_probabilities)
  probabilities <- x$transition_probabilities
  if (isTRUE(x$by_occasion) || isTRUE(x$n_group_classes > 1L)) {
    probabilities[totals > 0, ] <- (x$transition_counts / ifelse(totals > 0, totals, 1))[
      totals > 0, , drop = FALSE]
  }
  tna::tna(probabilities,
           inits = stats::setNames(as.numeric(x$initial_probabilities), states), ...)
}
