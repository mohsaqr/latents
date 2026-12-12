# Tables and methods of a cluster random-effect mixture
# (`latents_multilevel_random`, R/multilevel-random.R).

utils::globalVariables(c("cluster_rank", "effect", "effect_low", "effect_high",
                         "effect_kind"))

#' Names of the tables a cluster random-effect mixture offers
#' @param fit A `latents_multilevel_random` fit.
#' @return A character vector; the first is the primary table.
#' @noRd
.mlr_tables <- function(fit) {
  c("coefficients", "random_effects", "membership", "classes",
    if (length(fit$categorical)) "responses", if (length(fit$continuous)) "profiles",
    if (identical(fit$kind, "regression")) "residual_variances",
    if (fit$n_group_classes > 1L) "group_classes",
    "clusters", "assignments", "posteriors", "entropy", "information_criteria", "fit",
    "starts", if (!is.null(fit[["data"]])) "data")
}

#' Where each packed parameter sits
#' @param spec The specification.
#' @return A data frame with one row per parameter: `parameter`, `block`
#'   (`"group"`, `"membership"`, `"random"` or a measurement block's), `class`,
#'   `group_class` and `term`.
#' @noRd
.mlr_layout <- function(spec) {
  groups <- seq_len(spec$n_group_classes)
  free <- spec$free
  several <- spec$n_group_classes > 1L
  terms <- colnames(spec$covariates)
  rows <- function(block, class, group_class, term) {
    data.frame(block = rep(block, length(term)), class = as.integer(class),
               group_class = as.integer(group_class), term = term)
  }
  engine <- rbind(
    rows("group", rep(NA, length(groups) - 1L), groups[-1L],
         rep("(Intercept)", length(groups) - 1L)),
    rows("membership", rep(free, each = length(groups)),
         if (several) rep(groups, length(free)) else rep(NA, length(free)),
         rep("(Intercept)", length(groups) * length(free))),
    rows("membership", rep(free, each = length(terms)), rep(NA, length(terms) * length(free)),
         rep(terms, length(free))),
    if (spec$random_membership) rows("random", free, rep(NA, length(free)),
                                     rep("membership", length(free))),
    rows("random", rep(NA, ncol(spec$factor_covariates)),
         rep(NA, ncol(spec$factor_covariates)), colnames(spec$factor_covariates)),
    if (spec$random_intercept) rows("random", NA, NA, "intercept"))
  measured <- do.call(rbind, lapply(spec$blocks, function(block) {
    data.frame(block = block$layout$block, class = block$layout$class,
               group_class = NA_integer_, term = block$layout$term)
  }))
  data.frame(parameter = spec$names, rbind(engine, measured), row.names = NULL)
}

#' The model-implied class proportions
#'
#' The units' class probabilities averaged over the units, the group classes
#' and the random effect on the logits (61 Gauss-Hermite points for the
#' standard normal weight).
#' @param spec The specification.
#' @param theta A packed vector.
#' @return One proportion per class.
#' @noRd
.mlr_class_proportions <- function(spec, theta) {
  parts <- .mlr_unpack(spec, theta)
  context <- .mlr_context(spec, parts)
  rule <- if (spec$random_membership) .agh_hermite(61L) else list(nodes = 0, weights = 1)
  cells <- expand.grid(m = seq_along(rule$nodes), g = seq_len(spec$n_group_classes))
  Reduce(`+`, lapply(seq_len(nrow(cells)), function(cell) {
    g <- cells$g[cell]
    eta <- context$fixed + rep(parts$intercepts[g, ], each = spec$n_units) +
      outer(rule$nodes[cells$m[cell]] + context$factor_mean, parts$loadings)
    exp(parts$log_group[g]) * rule$weights[cells$m[cell]] *
      colMeans(exp(eta - .latents_log_sum_exp(eta)))
  }))
}

#' The derived quantities of a fit and their transformation
#' @param fit A `latents_multilevel_random` fit.
#' @return A list with `layout` (one row per quantity: `kind`, `class`,
#'   `term`, `scale`) and `transform`, a function of a packed vector.
#' @noRd
.mlr_derived <- function(fit) {
  spec <- fit$spec
  classes <- seq_len(spec$n_classes)
  frame <- function(kind, class, term, scale) {
    data.frame(kind = rep(kind, length(term)), class = as.integer(class), term = term,
               scale = rep(scale, length(term)))
  }
  block_layout <- function(block) {
    switch(block$kind,
      categorical = do.call(rbind, lapply(seq_along(block$items), function(d) {
        levels <- block$levels[[d]]
        frame("response", rep(classes, each = length(levels)),
              rep(sprintf("%s:%s", block$items[d], levels), length(classes)), "probability")
      })),
      gaussian = frame("sd", rep(classes, each = length(block$items)),
                       rep(block$items, length(classes)), "positive"),
      regression = rbind(frame("residual_sd", classes, rep("(residual)", length(classes)),
                               "positive"),
                         frame("residual_variance", classes,
                               rep("(residual)", length(classes)), "positive")))
  }
  block_values <- function(block, par) {
    switch(block$kind,
      categorical = unlist(lapply(block$log_probabilities(par), function(table) {
        as.vector(t(exp(table)))
      })),
      gaussian = as.vector(t(matrix(exp(par[block$sd_index]), spec$n_classes))),
      regression = c(exp(par[block$sd_index]), exp(2 * par[block$sd_index])))
  }
  layout <- rbind(
    frame("proportion", classes, rep(NA_character_, length(classes)), "probability"),
    if (spec$n_group_classes > 1L) {
      frame("group_proportion", seq_len(spec$n_group_classes),
            rep(NA_character_, spec$n_group_classes), "probability")
    },
    if (spec$random_membership) frame("variance", spec$free,
                                      rep("membership", length(spec$free)), "positive"),
    if (spec$random_intercept) frame("variance", NA, "intercept", "positive"),
    do.call(rbind, lapply(spec$blocks, block_layout)))
  transform <- function(theta) {
    parts <- .mlr_unpack(spec, theta)
    c(.mlr_class_proportions(spec, theta),
      if (spec$n_group_classes > 1L) exp(parts$log_group),
      if (spec$random_membership) theta[spec$index$loadings]^2,
      if (spec$random_intercept) theta[[spec$index$tau]]^2,
      unlist(Map(block_values, spec$blocks, parts$blocks)))
  }
  list(layout = layout, transform = transform)
}

#' Whether a fit has a Wald covariance
#' @noRd
.mlr_has_covariance <- function(fit) isTRUE(fit$converged) && !is.null(fit$information)

#' Estimates, standard errors and intervals of parameters and derived
#' quantities
#'
#' A fit that did not converge has no standard errors; a held coordinate (a
#' random effect without spread) has none, and neither has a quantity that
#' depends on it.
#' @param fit A `latents_multilevel_random` fit.
#' @param level Confidence level.
#' @param vcov_type `"observed"`, `"robust"` or `"opg"`.
#' @return A list with `coefficients` and `derived`, each with `estimate`,
#'   `standard_error`, `statistic`, `p_value`, `conf_low` and `conf_high`.
#' @noRd
.mlr_wald <- function(fit, level, vcov_type) {
  theta <- fit$theta
  available <- .mlr_has_covariance(fit)
  covariance <- if (available) .mlr_covariance(fit, vcov_type)
  standard_error <- if (available) sqrt(pmax(diag(covariance), 0)) else
    rep(NA_real_, length(theta))
  derived <- .mlr_derived(fit)
  values <- derived$transform(theta)
  derived_error <- rep(NA_real_, length(values))
  if (available) {
    jacobian <- .inference_numeric_jacobian(derived$transform, unname(theta),
                                            scale = standard_error)
    held <- is.na(standard_error)
    known <- covariance
    known[is.na(known)] <- 0
    derived_error <- .inference_delta_se(jacobian, known)
    # A quantity that moves with a held coordinate has no standard error.
    derived_error[rowSums(abs(jacobian[, held, drop = FALSE])) > 1e-3] <- NA_real_
    derived_error[derived$layout$kind == "variance" &
                    rep(length(fit$held) > 0L, length(values)) &
                    values < 1e-5] <- NA_real_
  }
  wald <- function(estimate, error, kind) {
    table <- .inference_wald(unname(estimate), unname(error), level)
    bounds <- .multilpa_wald_bounds(table$estimate, table$std_error, kind,
                                    .inference_critical(level))
    data.frame(estimate = table$estimate, standard_error = table$std_error,
               statistic = table$statistic, p_value = table$p_value,
               conf_low = bounds$low, conf_high = bounds$high)
  }
  list(coefficients = wald(theta, standard_error, rep("real", length(theta))),
       derived = cbind(derived$layout, wald(values, derived_error, derived$layout$scale)))
}

#' The information criteria of a cluster random-effect mixture
#'
#' The wide layout of the other fits: `_groups` counts the clusters, the
#' independent units, and `_individual` the units that observe something.
#' @param fit A `latents_multilevel_random` fit.
#' @return A one-row data frame.
#' @noRd
.mlr_criteria <- function(fit) {
  q <- fit$n_parameters
  deviance <- -2 * fit$log_likelihood
  entropy <- if (fit$n_classes > 1L) fit$entropy_sum else 0
  scaled <- function(n) {
    c(bic = q * log(n), sabic = q * log((n + 2) / 24), caic = q * (log(n) + 1),
      awe = 2 * q * (1.5 + log(n)) + 2 * entropy, icl = q * log(n) + 2 * entropy,
      clc = 2 * entropy)
  }
  wide <- c(stats::setNames(deviance + scaled(fit$n_clusters),
                            paste0(names(scaled(1)), "_groups")),
            stats::setNames(deviance + scaled(fit$n_informative),
                            paste0(names(scaled(1)), "_individual")))
  data.frame(log_likelihood = fit$log_likelihood, n_parameters = q,
             aic = deviance + 2 * q, kic = deviance + 3 * (q + 1), aic3 = deviance + 3 * q,
             as.list(wide[.multilpa_enumeration_criteria()[-(1:3)]]))
}

#' The likelihood-ratio comparison with the model without random effects
#'
#' The statistic is twice the gain in log likelihood. A single variance
#' tested at zero is on the boundary of its range: the statistic is then a
#' 50:50 mixture of zero and a chi-square with one degree of freedom (Self &
#' Liang, 1987; Stram & Lee, 1994), which the p-value uses. With more than
#' one added parameter the reference distribution is not a single such
#' mixture and no p-value is given.
#' @param fit A `latents_multilevel_random` fit.
#' @return A list with `statistic`, `df` and `p_value`.
#' @references Self, S. G., & Liang, K.-Y. (1987). Asymptotic properties of
#'   maximum likelihood estimators and likelihood ratio tests under
#'   nonstandard conditions. Journal of the American Statistical Association,
#'   82, 605-610. Stram, D. O., & Lee, J. W. (1994). Variance components
#'   testing in the longitudinal mixed effects model. Biometrics, 50,
#'   1171-1177.
#' @noRd
.mlr_variance_test <- function(fit) {
  statistic <- max(2 * (fit$log_likelihood - fit$baseline$log_likelihood), 0)
  df <- fit$n_parameters - fit$baseline$n_parameters
  list(statistic = statistic, df = df,
       p_value = if (df == 1L) stats::pchisq(statistic, 1, lower.tail = FALSE) / 2 else
         NA_real_)
}

#' One table of a cluster random-effect mixture
#' @param fit A `latents_multilevel_random` fit.
#' @param what Table name.
#' @param level,vcov_type Confidence level and covariance type.
#' @return A data frame; the class column is named `profile` for a profile
#'   or latent class model and `class` for a regression.
#' @noRd
.mlr_table <- function(fit, what, level = 0.95, vcov_type = "observed") {
  spec <- fit$spec
  noun <- fit$class_noun
  classes <- seq_len(fit$n_classes)
  measured <- c("estimate", "standard_error", "statistic", "p_value", "conf_low",
                "conf_high")
  needs_inference <- c("coefficients", "random_effects", "membership", "classes",
                       "responses", "profiles", "residual_variances", "group_classes")
  inference <- if (what %in% needs_inference) .mlr_wald(fit, level, vcov_type)
  layout <- .mlr_layout(spec)
  coefficients <- if (!is.null(inference)) cbind(layout, inference$coefficients)
  named <- function(frame) {
    names(frame)[names(frame) == "class"] <- noun
    row.names(frame) <- NULL
    frame
  }
  derived <- function(kind) inference$derived[inference$derived$kind %in% kind, , drop = FALSE]
  split_term <- function(term) {
    cut <- regexpr(":[^:]*$", term)
    list(indicator = substr(term, 1L, cut - 1L), category = substr(term, cut + 1L, nchar(term)))
  }
  posterior_names <- paste0("posterior_", noun, "_", classes)
  switch(what,
    coefficients = named(coefficients),
    random_effects = {
      loading <- coefficients[coefficients$block == "random" &
                                coefficients$term %in% c("membership", "intercept"), ,
                              drop = FALSE]
      variance <- derived("variance")
      named(data.frame(
        effect = loading$term, class = loading$class, standard_deviation = loading$estimate,
        standard_deviation_error = loading$standard_error, variance = variance$estimate,
        standard_error = variance$standard_error, conf_low = variance$conf_low,
        conf_high = variance$conf_high))
    },
    membership = {
      rows <- coefficients$block == "membership" |
        (coefficients$block == "random" &
           !coefficients$term %in% c("membership", "intercept"))
      named(data.frame(
        coefficients[rows, c("class", "group_class", "term"), drop = FALSE],
        effect = ifelse(coefficients$block[rows] == "random", "random_effect", "logit"),
        coefficients[rows, measured, drop = FALSE]))
    },
    classes = {
      cells <- derived("proportion")
      informative <- fit$informative
      named(data.frame(
        class = classes, probability = cells$estimate,
        cells[c("standard_error", "conf_low", "conf_high")],
        expected_size = colSums(fit$class_posterior[informative, , drop = FALSE]),
        n_assigned = tabulate(fit$classes[informative], fit$n_classes)))
    },
    responses = {
      cells <- derived("response")
      term <- split_term(cells$term)
      named(data.frame(class = cells$class, indicator = term$indicator,
                       category = term$category, probability = cells$estimate,
                       cells[c("standard_error", "conf_low", "conf_high")]))
    },
    profiles = {
      means <- coefficients[coefficients$block == "mean", , drop = FALSE]
      spread <- derived("sd")
      at <- match(paste(means$class, means$term), paste(spread$class, spread$term))
      named(data.frame(
        class = means$class, indicator = means$term, mean = means$estimate,
        mean_error = means$standard_error, mean_low = means$conf_low,
        mean_high = means$conf_high, sd = spread$estimate[at],
        sd_error = spread$standard_error[at]))
    },
    residual_variances = {
      spread <- derived("residual_sd")
      variance <- derived("residual_variance")
      named(data.frame(class = spread$class, sd = spread$estimate,
                       sd_error = spread$standard_error, variance = variance$estimate,
                       standard_error = variance$standard_error,
                       conf_low = variance$conf_low, conf_high = variance$conf_high))
    },
    group_classes = {
      cells <- derived("group_proportion")
      data.frame(group_class = cells$class, probability = cells$estimate,
                 cells[c("standard_error", "conf_low", "conf_high")],
                 expected_size = colSums(fit$group_posterior), row.names = NULL)
    },
    clusters = {
      frame <- stats::setNames(data.frame(fit$cluster_values), fit$id)
      frame$n_units <- tabulate(spec$cluster, spec$n_clusters)
      if (fit$n_group_classes > 1L) {
        frame$group_class <- max.col(fit$group_posterior, ties.method = "first")
        frame[paste0("posterior_group_class_", seq_len(fit$n_group_classes))] <-
          as.data.frame(fit$group_posterior)
      }
      if (spec$random_membership) {
        frame$membership_effect <- fit$random_mean[, 1L]
        frame$membership_effect_sd <- fit$random_sd[, 1L]
      }
      if (spec$random_intercept) {
        tau <- fit$theta[[spec$index$tau]]
        frame$intercept_effect <- tau * fit$random_mean[, spec$n_random]
        frame$intercept_effect_sd <- abs(tau) * fit$random_sd[, spec$n_random]
      }
      frame$log_likelihood <- fit$cluster_log_likelihood
      frame
    },
    assignments = {
      modal <- cbind(seq_len(fit$n_observations), fit$classes)
      added <- stats::setNames(
        data.frame(fit$classes, 1 - fit$class_posterior[modal], unname(fit$class_posterior),
                   row.names = NULL),
        c(noun, "uncertainty", posterior_names))
      added[!fit$informative, ] <- NA
      frame <- .latents_joinable_data(fit, names(added))
      if (!is.null(frame) && !is.null(fit$kept_rows)) {
        frame <- .latents_mark_data(frame[fit$kept_rows, , drop = FALSE], names(frame))
        row.names(frame) <- NULL
      }
      .latents_unmark_data(cbind(frame %||% data.frame(row = seq_len(fit$n_observations)),
                                 added))
    },
    posteriors = named(data.frame(
      row = rep(seq_len(fit$n_observations), times = fit$n_classes),
      class = rep(classes, each = fit$n_observations),
      posterior = as.vector(fit$class_posterior),
      modal = rep(fit$classes, times = fit$n_classes) ==
        rep(classes, each = fit$n_observations))),
    entropy = data.frame(n_classes = fit$n_classes, n_units = fit$n_informative,
                         entropy_sum = fit$entropy_sum,
                         relative_entropy = fit$relative_entropy),
    information_criteria = .mlr_criteria(fit),
    fit = {
      test <- .mlr_variance_test(fit)
      data.frame(
        n_classes = fit$n_classes, n_group_classes = fit$n_group_classes,
        random_membership = spec$random_membership,
        random_intercept = spec$random_intercept,
        log_likelihood = fit$log_likelihood, n_parameters = fit$n_parameters,
        aic = fit$aic, bic = fit$bic, bic_individual = fit$bic_individual,
        sabic = fit$sabic, n_observations = fit$n_informative,
        n_clusters = fit$n_clusters, converged = fit$converged, boundary = fit$boundary,
        n_best_replicated = fit$n_best_replicated,
        integration_points = spec$integration_points,
        quadrature_change = fit$quadrature_change,
        baseline_log_likelihood = fit$baseline$log_likelihood,
        lr_statistic = test$statistic, lr_df = test$df, lr_p_value = test$p_value)
    },
    starts = fit$starts,
    data = .latents_unmark_data(.latents_fit_data(fit)))
}

#' @noRd
#' @export
get_results.latents_multilevel_random <- function(x, what = "coefficients", level = 0.95,
                                                  vcov_type = c("observed", "robust",
                                                                "opg"), ...) {
  .latents_require("`level` must be a single finite number in (0, 1)" =
    is.numeric(level) && length(level) == 1L && is.finite(level) && level > 0 && level < 1)
  what <- .multilpa_match_table(what, .mlr_tables(x))
  .multilpa_check_table_arguments(what, character(), list(...))
  vcov_type <- .latents_match_arg(vcov_type, c("observed", "robust", "opg"), "vcov_type")
  if (identical(what, "all")) {
    return(stats::setNames(lapply(.mlr_tables(x), function(name) {
      .mlr_table(x, name, level, vcov_type)
    }), .mlr_tables(x)))
  }
  .mlr_table(x, what, level, vcov_type)
}

#' @noRd
#' @param row.names The row names of the result, as in the generic.
#' @param optional Unused; part of the generic.
#' @export
as.data.frame.latents_multilevel_random <- function(x, row.names = NULL, optional = FALSE,
                                                    what = "coefficients", ...) {
  if (identical(what, "all")) {
    stop(errorCondition(paste(
      "`as.data.frame()` returns one table; `get_results(x, what = \"all\")`",
      "returns them all."), class = "latents_bad_argument", call = NULL))
  }
  result <- get_results.latents_multilevel_random(x, what = what, ...)
  row.names(result) <- row.names
  result
}

#' A model's name in words
#' @param x A `latents_multilevel_random` fit or its summary.
#' @return A single string.
#' @noRd
.mlr_model_name <- function(x) {
  effects <- c(if (isTRUE(x$random_membership)) "the class logits",
               if (isTRUE(x$random_intercept)) "the outcome's intercept")
  sprintf("%s with a normal random effect of the clusters on %s: %d %s%s",
          if (identical(x$kind, "regression")) "Two-level mixture regression" else
            "Multilevel latent class model",
          paste(effects, collapse = " and "), x$n_classes,
          if (identical(x$kind, "regression")) "classes" else "profiles",
          if (x$n_group_classes > 1L) sprintf(", %d group classes", x$n_group_classes) else "")
}

#' The header fields a print or summary needs
#' @noRd
.mlr_header <- function(x) {
  list(kind = x$kind, n_classes = x$n_classes, n_group_classes = x$n_group_classes,
       random_membership = x$spec$random_membership,
       random_intercept = x$spec$random_intercept, n_observations = x$n_informative,
       n_clusters = x$n_clusters, n_parameters = x$n_parameters,
       log_likelihood = x$log_likelihood, aic = x$aic, bic = x$bic,
       bic_individual = x$bic_individual, converged = x$converged, boundary = x$boundary,
       n_best_replicated = x$n_best_replicated,
       integration_points = x$spec$integration_points,
       quadrature_change = x$quadrature_change,
       baseline_log_likelihood = x$baseline$log_likelihood)
}

#' @noRd
#' @export
print.latents_multilevel_random <- function(x, ...) {
  header <- .mlr_header(x)
  cat(.mlr_model_name(header), "\n", sep = "")
  cat(sprintf(paste0(
    "%d observations in %d clusters; log-likelihood %.3f, %d parameters, ",
    "BIC (clusters) %.3f\n",
    "converged: %s; %d adaptive quadrature points per random effect; ",
    "without random effects the log-likelihood is %.3f\n"),
    header$n_observations, header$n_clusters, header$log_likelihood, header$n_parameters,
    header$bic, if (header$converged) "yes" else "no", header$integration_points,
    header$baseline_log_likelihood))
  variances <- .mlr_derived(x)
  shown <- variances$layout$kind == "variance"
  cat("Random-effect variances:",
      paste(sprintf("%s%s %.3f", variances$layout$term[shown],
                    ifelse(is.na(variances$layout$class[shown]), "",
                           sprintf(" (%s %d)", x$class_noun, variances$layout$class[shown])),
                    variances$transform(x$theta)[shown]), collapse = "; "), "\n")
  cat("Class proportions:",
      paste(sprintf("%.3f", .mlr_class_proportions(x$spec, x$theta)), collapse = " "), "\n")
  cat("Tables: get_results(x, \"random_effects\"), \"coefficients\", \"classes\",",
      "\"clusters\", ...; summary(x).\n")
  invisible(x)
}

#' @noRd
#' @export
summary.latents_multilevel_random <- function(object, ...) {
  extra <- list(...)
  supplied <- names(extra) %||% rep("", length(extra))
  .multilpa_reject_extra_arguments(
    extra[is.na(match(supplied, c("level", "vcov_type")))], "summary()",
    "This fit's summary takes `level` and `vcov_type`.")
  structure(c(.mlr_header(object), list(
    tables = do.call(get_results.latents_multilevel_random,
                     c(list(object, "all"), extra)))),
    class = "summary_latents_multilevel_random")
}

#' @noRd
#' @export
print.summary_latents_multilevel_random <- function(x, digits = 4L, rows = 10L, ...) {
  .multilpa_check_print_arguments(digits, rows)
  cat(.mlr_model_name(x), "\n", sep = "")
  cat(sprintf(paste0("Observations: %d in %d clusters; parameters: %d; converged: %s; ",
                     "quadrature points: %d\n"),
              x$n_observations, x$n_clusters, x$n_parameters, x$converged,
              x$integration_points))
  cat(sprintf("Log likelihood: %.6f; AIC: %.3f; BIC (clusters): %.3f; BIC (units): %.3f\n",
              x$log_likelihood, x$aic, x$bic, x$bic_individual))
  cat(sprintf("Log likelihood without random effects: %.6f\n", x$baseline_log_likelihood))
  cat(sprintf("Starts reaching the best log likelihood: %d\n", x$n_best_replicated))
  if (!isTRUE(x$converged)) cat("WARNING: the fit did not converge.\n")
  if (isTRUE(x$boundary)) cat("WARNING: the fit is at a boundary.\n")
  .multilpa_print_tables(x$tables, rows = rows, digits = digits)
  .multilpa_print_table_footer(x$tables)
  invisible(x)
}

#' @noRd
#' @export
get_results.summary_latents_multilevel_random <- function(x, what = NULL, ...) {
  what <- .multilpa_match_table(what, names(x$tables))
  .multilpa_check_table_arguments(what, character(), list(...))
  if (identical(what, "all")) return(x$tables)
  x$tables[[what]]
}

#' @noRd
#' @param row.names,optional As in the generic.
#' @export
as.data.frame.summary_latents_multilevel_random <- function(x, row.names = NULL,
                                                            optional = FALSE,
                                                            what = NULL, ...) {
  result <- get_results.summary_latents_multilevel_random(x, what = what, ...)
  if (!is.data.frame(result)) {
    stop(errorCondition(paste(
      "`as.data.frame()` returns one table; `get_results(x, what = \"all\")`",
      "returns them all."), class = "latents_bad_argument", call = NULL))
  }
  row.names(result) <- row.names
  result
}

#' @noRd
#' @export
coef.latents_multilevel_random <- function(object, ...) object$theta

#' @noRd
#' @param type Covariance type, as `vcov_type`.
#' @export
vcov.latents_multilevel_random <- function(object, type = c("observed", "robust", "opg"),
                                           ...) {
  .latents_warn_unused_arguments(list(...), "vcov()",
                                 "Choose the covariance with `type =`.")
  type <- .latents_match_formal(type)
  if (!isTRUE(object$converged)) {
    stop(errorCondition(paste(
      "This fit did not converge: its estimates are not at a maximum, so the",
      "information there is not the covariance of an estimator. Refit with more",
      "iterations or starts."), class = "latents_no_converge", call = NULL))
  }
  .mlr_covariance(object, type)
}

#' @noRd
#' @export
logLik.latents_multilevel_random <- function(object, ...) {
  structure(object$log_likelihood, df = object$n_parameters,
            nobs = object$n_informative, class = "logLik")
}

#' @noRd
#' @export
nobs.latents_multilevel_random <- function(object, ...) object$n_informative

#' @noRd
#' @export
plot.latents_multilevel_random <- function(x, main = NULL, subtitle = NULL, ...) {
  .latents_warn_unused_arguments(
    list(...), "plot()",
    "Style the returned plot with ggplot2, for example `+ ggplot2::theme()`.")
  .gg_require()
  clusters <- .mlr_table(x, "clusters")
  kinds <- c(if (x$spec$random_membership) "membership",
             if (x$spec$random_intercept) "intercept")
  labels <- c(membership = "Class logits (standard units)",
              intercept = "Outcome intercept")
  frame <- do.call(rbind, lapply(kinds, function(kind) {
    value <- clusters[[paste0(kind, "_effect")]]
    spread <- clusters[[paste0(kind, "_effect_sd")]]
    data.frame(effect_kind = labels[[kind]], cluster_rank = rank(value, ties.method = "first"),
               effect = value, effect_low = value - stats::qnorm(0.975) * spread,
               effect_high = value + stats::qnorm(0.975) * spread)
  }))
  frame$effect_kind <- factor(frame$effect_kind, levels = unname(labels[kinds]))
  ggplot2::ggplot(frame, ggplot2::aes(x = cluster_rank, y = effect, colour = effect_kind,
                                      shape = effect_kind)) +
    ggplot2::geom_hline(yintercept = 0, colour = "#999999") +
    ggplot2::geom_linerange(ggplot2::aes(ymin = effect_low, ymax = effect_high),
                            alpha = 0.5) +
    ggplot2::geom_point(size = 1.8) +
    ggplot2::facet_wrap(ggplot2::vars(effect_kind), scales = "free_y", ncol = 1L) +
    ggplot2::scale_colour_manual(values = rep_len(.gg_class_palette, length(kinds))) +
    ggplot2::scale_shape_manual(values = c(16L, 17L)[seq_along(kinds)]) +
    .gg_theme() +
    ggplot2::theme(legend.position = "none") +
    ggplot2::labs(x = "Cluster, ordered by its effect",
                  y = "Posterior mean and 95% interval") +
    .gg_titles(main, subtitle, "Random effects of the clusters",
               .mlr_model_name(.mlr_header(x)), NULL)
}
