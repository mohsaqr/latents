# Comparing latent transition models: simulation from a fitted model, the
# nesting rule, the parametric bootstrap likelihood-ratio test, and
# enumeration over numbers of profiles and group classes.

#' The lta() arguments that define a transition fit, so it can be refitted
#' @noRd
.lta_arguments <- function(fit) {
  if (inherits(fit, "multilpa_lta")) return(fit$arguments)
  stopifnot(inherits(fit, "multilpa_transitions"))
  list(vars = fit$vars, id = fit$id, time = fit$time,
       n_profiles = fit$n_profiles, n_group_classes = fit$n_group_classes,
       variance_model = fit$variance_model, categorical = fit$categorical,
       occasions = fit$occasions, transitions = "homogeneous",
       transition_covariates = character(), initial_covariates = character(),
       measurement = "invariant", order = 1L, mover_stayer = FALSE,
       missing = fit$missing, covariance_model = fit$covariance_model,
       model = fit$covariance_structure,
       min_variance = fit$min_variance, min_probability = fit$min_probability,
       drop_empty = fit$drop_empty %||% TRUE,
       acceleration = fit$acceleration %||% "squarem",
       known_class = fit$known_class$variable,
       constraints = fit$transition_constraints$table)
}

#' Refuse a transition fit the bootstrap cannot simulate from and refit
#'
#' The simulator draws group classes from their marginal probabilities and
#' indicators from the data's own columns without direct effects, and the
#' refit does not carry these options, so a fit with group covariates, direct
#' effects or partial invariance is refused. Group classes of clusters are
#' drawn from each cluster's own probabilities, its `group_covariates` kept
#' as fitted (R/lta-group-constraints.R), so those fits are simulated.
#' @param fit A transition fit.
#' @return `NULL`, invisibly; raises `latents_unsupported_bootstrap`.
#' @noRd
.lta_check_simulable <- function(fit) {
  if (!inherits(fit, "multilpa_lta")) return(invisible(NULL))
  options <- c(group_covariates = !is.null(fit$group_coefficients) &&
                 is.null(fit$designs$cluster),
               direct_effects = .lta_has_direct(fit),
               partial_invariance = identical(fit$measurement_model, "partial"))
  if (any(options)) {
    stop(errorCondition(sprintf(paste(
      "bootstrap_lrt() cannot yet simulate from and refit a transition fit with",
      "%s; compare the fits with compare_models() instead."),
      gsub("_", " ", paste(names(options)[options], collapse = " and "))),
      class = c("latents_unsupported_bootstrap", "latents_bad_argument"), call = NULL))
  }
  invisible(NULL)
}

#' A transition fit in the general engine's parameterization
#'
#' Homogeneous fits carry probabilities; they are turned into the same
#' logits the general engine uses (initial: reference last profile;
#' transitions: reference staying), on an intercept-only design.
#' @return A list with `parameters` (natural means), `designs`, `layout`,
#'   `occasion_of_row`, `n_profiles`, `vars`, `continuous`, `categorical`.
#' @noRd
.lta_general_view <- function(fit, data) {
  if (inherits(fit, "multilpa_lta")) {
    .lta_check_simulable(fit)
    return(list(parameters = list(measurement = fit$measurement,
                                  initial = fit$initial_coefficients,
                                  transition = fit$transition_coefficients,
                                  transition2 = fit$second_order_coefficients,
                                  group_probabilities = fit$group_probabilities,
                                  group_coefficients = fit$group_coefficients,
                                  stayer = fit$stayer),
                designs = fit$designs, layout = fit$layout,
                occasion_of_row = fit$occasion_of_row, n_profiles = fit$n_profiles,
                vars = fit$vars, continuous = fit$continuous,
                categorical = fit$categorical, codes = fit$codes))
  }
  K <- fit$n_profiles # nolint: object_name_linter. The number of profiles.
  layout <- .multilpa_sequence_layout(fit$group_index, fit$time_values, fit$n_groups,
                                      fit$occasions)
  occasion_of_row <- integer(length(fit$group_index))
  occasion_of_row[layout$slot[!is.na(layout$slot)]] <- col(layout$slot)[!is.na(layout$slot)]
  designs <- .lta_designs(layout, NULL, NULL, "homogeneous")
  initial <- array(vapply(seq_len(fit$n_group_classes), function(h) {
    p <- fit$initial_probabilities[h, ]
    log(p[-K] / p[K])
  }, numeric(K - 1L)), c(1L, K - 1L, fit$n_group_classes))
  transition <- array(vapply(seq_len(fit$n_group_classes), function(h) {
    vapply(seq_len(K), function(k) {
      row <- fit$transition_probabilities[k, , h]
      log(row[setdiff(seq_len(K), k)] / row[k])
    }, numeric(K - 1L))
  }, numeric((K - 1L) * K)), c(1L, K - 1L, K, fit$n_group_classes))
  block <- list(means = fit$means, variances = fit$variances)
  if (identical(fit$covariance_model, "full")) block$covariances <- fit$covariances
  if (!is.null(fit$response_probabilities)) {
    block$response_probabilities <- fit$response_probabilities
  }
  list(parameters = list(measurement = list(block), initial = initial,
                         transition = transition, transition2 = NULL,
                         group_probabilities = fit$group_probabilities),
       designs = designs, layout = layout, occasion_of_row = occasion_of_row,
       n_profiles = K, vars = fit$vars, continuous = fit$continuous,
       categorical = fit$categorical, codes = fit$categorical_data)
}

#' Simulate indicators from a fitted transition model, keeping the data's
#' groups, occasions and covariates (the model conditions on them)
#' @param fit A `multilpa_transitions` or `multilpa_lta` fit.
#' @param data The data it was fitted to.
#' @return `data` with the indicator columns replaced.
#' @noRd
.lta_simulate <- function(fit, data) {
  .lta_simulate_truth(fit, data)$data
}

#' The draw of `.lta_simulate()`, with the states and classes it drew
#' @inheritParams .lta_simulate
#' @param carry_missing Whether the data's missing indicator values are
#'   carried into the draw, as a bootstrap of a FIML fit needs; [simulate()]
#'   draws every value.
#' @return A list with `data` (as `.lta_simulate()`), `profile` (each row's
#'   state) and `group_class` (each row's group class, known or drawn).
#' @noRd
.lta_simulate_truth <- function(fit, data, carry_missing = TRUE) {
  view <- .lta_general_view(fit, data)
  p <- view$parameters
  K <- view$n_profiles # nolint: object_name_linter. The number of profiles.
  layout <- view$layout
  n_groups <- nrow(layout$slot)
  n_classes <- length(p$group_probabilities)
  # Known classes are observed: each unit keeps its own, as its data does.
  # A class of clusters is drawn once per cluster (R/lta-group-constraints.R).
  cluster <- if (inherits(fit, "multilpa_lta")) fit$designs$cluster
  # With `group_covariates` each cluster has its own class probabilities.
  classes <- if (inherits(fit, "multilpa_known_transitions")) fit$known_class$index else
    if (!is.null(cluster) && !is.null(p$group_coefficients)) {
      .latents_draw_rows(exp(.lta_log_prior(view$designs$group, p, n_groups))[
        cluster$first, , drop = FALSE])[cluster$index]
    } else if (!is.null(cluster)) {
      sample.int(n_classes, cluster$n, replace = TRUE,
                 prob = p$group_probabilities)[cluster$index]
    } else sample.int(n_classes, n_groups, replace = TRUE, prob = p$group_probabilities)
  states <- matrix(NA_integer_, n_groups, layout$n_occasions)
  # Each occasion's state depends on the previous one(s); the draw is
  # vectorized over groups and sequential over occasions.
  invisible(lapply(seq_len(n_classes), function(h) {
    members <- which(classes == h)
    if (length(members) == 0L) return(NULL)
    initial <- exp(.lta_log_initial(view$designs$initial[members, , drop = FALSE],
                                    matrix(p$initial[, , h], ncol(view$designs$initial))))
    states[members, 1L] <<- .latents_draw_rows(initial)
    lapply(seq_len(layout$n_occasions)[-1L], function(t) {
      if (isTRUE(p$stayer[h])) {
        states[members, t] <<- states[members, t - 1L]
        return(NULL)
      }
      second <- !is.null(p$transition2) && t >= 3L
      if (second) {
        log_p <- .lta_log_transition2(
          view$designs$transition[[t - 1L]][members, , drop = FALSE],
          array(p$transition2[, , , h], dim(p$transition2)[1:3]))
        pair <- (states[members, t - 2L] - 1L) * K + states[members, t - 1L]
        rows <- t(vapply(seq_along(members), function(i) log_p[i, pair[i], ],
                         numeric(K)))
      } else {
        log_p <- .lta_log_transition(
          view$designs$transition[[t - 1L]][members, , drop = FALSE],
          array(p$transition[, , , h], dim(p$transition)[1:3]))
        origin <- states[members, t - 1L]
        rows <- t(vapply(seq_along(members), function(i) log_p[i, origin[i], ],
                         numeric(K)))
      }
      states[members, t] <<- .latents_draw_rows(matrix(exp(rows), length(members)))
    })
  }))
  profile <- integer(nrow(data))
  observed <- !is.na(layout$slot)
  profile[layout$slot[observed]] <- states[observed]
  occasion <- view$occasion_of_row
  simulated <- data
  invisible(lapply(seq_along(p$measurement), function(b) {
    rows <- if (length(p$measurement) == 1L) seq_len(nrow(data)) else which(occasion == b)
    block <- p$measurement[[b]]
    drawn <- .lta_draw_continuous(block, profile[rows], view$continuous)
    lapply(view$continuous, function(v) simulated[[v]][rows] <<- drawn[, v])
    lapply(seq_along(view$categorical), function(i) {
      v <- view$categorical[i]
      codes <- view$codes[, i]
      # Each code's value as it appears in the data, in the data's type.
      value_of_code <- data[[v]][match(seq_len(max(codes, na.rm = TRUE)), codes)]
      drawn <- .latents_draw_rows(
        block$response_probabilities[[i]][profile[rows], , drop = FALSE])
      simulated[[v]][rows] <<- value_of_code[drawn]
    })
    if (!is.null(fit$extra_data)) {
      drawn <- .latents_draw_extra(
        c(block, list(extra_data = .latents_extra_rows(fit$extra_data, rows))),
        profile[rows])
      lapply(names(drawn), function(v) {
        simulated[[v]][rows] <<- .latents_as_column_type(drawn[[v]], data[[v]])
      })
    }
  }))
  # Missing values stay where the data had them (FIML fits).
  if (carry_missing) simulated <- .multilpa_carry_missingness(simulated, data, view$vars)
  group_of_row <- integer(nrow(data))
  group_of_row[layout$slot[observed]] <- row(layout$slot)[observed]
  list(data = simulated, profile = profile, group_class = classes[group_of_row])
}

#' Draw continuous indicators given each row's profile
#'
#' Diagonal fits draw each indicator independently, in the order the package
#' always has, so seeded results are unchanged. A fit that carries full
#' covariance matrices draws each profile's rows as the profile mean plus
#' standard normals times the upper Cholesky factor of its covariance.
#'
#' @param block A measurement block: `means` and `variances` (profiles by
#'   indicators) and, for a full-covariance fit, `covariances` (indicators by
#'   indicators by profiles).
#' @param profile The profile of every row to draw.
#' @param continuous The continuous indicator names.
#' @return A rows-by-indicators matrix with those column names.
#' @noRd
.lta_draw_continuous <- function(block, profile, continuous) {
  n <- length(profile)
  if (is.null(block$covariances)) {
    return(vapply(continuous, function(v) {
      stats::rnorm(n, block$means[profile, v], sqrt(block$variances[profile, v]))
    }, numeric(n)) |> matrix(n, length(continuous), dimnames = list(NULL, continuous)))
  }
  noise <- matrix(stats::rnorm(n * length(continuous)), n, length(continuous))
  correlated <- Reduce(function(drawn, k) {
    rows <- which(profile == k)
    if (length(rows) == 0L) return(drawn)
    # General fits store the array unnamed, in `continuous` order.
    covariance <- block$covariances[, , k]
    if (!is.null(rownames(covariance))) covariance <- covariance[continuous, continuous]
    factor <- chol(covariance)
    drawn[rows, ] <- noise[rows, , drop = FALSE] %*% factor
    drawn
  }, sort(unique(profile)), noise)
  structure(correlated + block$means[profile, continuous, drop = FALSE],
            dimnames = list(NULL, continuous))
}

#' Is one measurement model nested in another?
#'
#' Invariant measurement is nested in every other but perfect, and every
#' other in occasion-specific measurement; partial invariance is nested in
#' partial invariance freeing at least its indicators. Perfect measurement
#' (no measurement parameters) is nested only in itself.
#' @param a,b The `measurement` arguments of the two fits: `"invariant"`,
#'   `"occasion"`, `"perfect"` or `list(occasion = items)`.
#' @return `TRUE` or `FALSE`.
#' @noRd
.lta_measurement_nested <- function(a, b) {
  a <- a %||% "invariant"
  b <- b %||% "invariant"
  if (identical(a, "perfect") || identical(b, "perfect")) {
    return(identical(a, "perfect") && identical(b, "perfect"))
  }
  if (identical(a, "invariant") || identical(b, "occasion")) return(TRUE)
  if (identical(a, "occasion") || identical(b, "invariant")) return(FALSE)
  all(unlist(a) %in% unlist(b))
}

#' Is one transition model nested in another?
#'
#' Every option may only be relaxed from the null to the alternative: at most
#' as many profiles and group classes; homogeneous inside occasion-varying
#' transitions and invariant inside occasion-specific measurement; first
#' order inside second; covariate sets included; equal inside varying
#' variances.
#' @noRd
.lta_nested <- function(null, alternative) {
  a <- .lta_arguments(null)
  b <- .lta_arguments(alternative)
  rank <- function(value, order) match(value, order)
  structure_for <- function(a) a$model %||%
    .multilpa_resolve_structure(a$variance_model, a$covariance_model %||% "diagonal")
  covariance_nested <- all(vapply(seq_len(3L), function(position) {
    rank(substr(structure_for(a), position, position), c("I", "E", "V")) <=
      rank(substr(structure_for(b), position, position), c("I", "E", "V"))
  }, logical(1)))
  identical(a$vars, b$vars) && identical(a$id, b$id) && identical(a$time, b$time) &&
    identical(a$known_class, b$known_class) &&
    identical(null$known_class$index, alternative$known_class$index) &&
    identical(null$weights, alternative$weights) &&
    isTRUE(all.equal(unname(null$sampling_weights),
                     unname(alternative$sampling_weights), tolerance = 1e-12)) &&
    identical(a$categorical %||% character(), b$categorical %||% character()) &&
    identical(a$occasions %||% "observed", b$occasions %||% "observed") &&
    identical(a$missing %||% "error", b$missing %||% "error") && covariance_nested &&
    identical(a$min_variance, b$min_variance) &&
    identical(a$min_probability, b$min_probability) &&
    a$n_profiles <= b$n_profiles && a$n_group_classes <= b$n_group_classes &&
    rank(a$transitions, c("homogeneous", "occasion")) <=
      rank(b$transitions, c("homogeneous", "occasion")) &&
    .lta_measurement_nested(a$measurement, b$measurement) &&
    all(a$group_covariates %in% b$group_covariates) &&
    .lta_direct_nested(null, alternative) &&
    a$order <= b$order &&
    isTRUE(a$mover_stayer) <= isTRUE(b$mover_stayer) &&
    all(a$transition_covariates %in% b$transition_covariates) &&
    all(a$initial_covariates %in% b$initial_covariates) &&
    identical(a$ordinal %||% character(), b$ordinal %||% character()) &&
    identical(a[["count"]] %||% character(), b[["count"]] %||% character()) &&
    identical(a$count_model %||% "poisson", b$count_model %||% "poisson") &&
    identical(a$censored %||% character(), b$censored %||% character()) &&
    identical(a$censoring, b$censoring) &&
    identical(a$ordinal_model %||% "adjacent", b$ordinal_model %||% "adjacent") &&
    identical(a$link %||% "logit", b$link %||% "logit") &&
    rank(a$count_dispersion %||% "varying", c("equal", "varying")) <=
      rank(b$count_dispersion %||% "varying", c("equal", "varying")) &&
    identical(.lta_ordinal_levels(null), .lta_ordinal_levels(alternative)) &&
    # Probability tables of the homogeneous model here; logit equalities and
    # clusters by their own rule (R/lta-group-constraints.R).
    .lta_constraints_nested(if (is.null(null$ties)) a$constraints,
                            if (is.null(alternative$ties)) b$constraints,
                            if (isTRUE(a$n_profiles == b$n_profiles)) a$n_profiles) &&
    identical(a$cluster, b$cluster) && .lta_ties_nested(null, alternative)
}

#' The ordinal categories of a transition fit, `NULL` when it has none
#'
#' A fit without ordinal, count or censored indicators has no extra carrier
#' (`NULL`), and one that carries only direct effects an empty list: the same
#' absence, which comparisons must not read as a difference.
#' @param fit A transition fit.
#' @return A named list of category labels, or `NULL`.
#' @noRd
.lta_ordinal_levels <- function(fit) {
  levels <- fit$extra_data$ordinal_levels
  if (length(levels) == 0L) NULL else levels
}

#' Are one transition fit's direct effects among another's?
#'
#' The rule of the profile models (`.latents_lrt_effects_nested()`), on each
#' carrier: an effect is nested in the same effect, shared or varying by
#' profile, among more effects of the alternative (`y ~ z` in `y ~ z + w`, in
#' `list("y ~ z" = "varying")`, and no effect in any).
#' @param null,alternative Transition fits.
#' @return A single logical.
#' @noRd
.lta_direct_nested <- function(null, alternative) {
  all(vapply(c("direct", "item_direct", "location_direct"), function(carrier) {
    .latents_lrt_effects_nested(null$extra_data[[carrier]]$effects,
                                alternative$extra_data[[carrier]]$effects,
                                .lta_arguments(alternative)$n_profiles)
  }, logical(1)))
}

#' The covariates of a transition fit's direct effects, by carrier
#' @param fit A transition fit.
#' @return A list of rows-by-covariates matrices in the covariates' own
#'   units, named by carrier; empty without direct effects.
#' @noRd
.lta_direct_covariates <- function(fit) {
  carriers <- c("direct", "item_direct", "location_direct")
  Filter(Negate(is.null), stats::setNames(lapply(carriers, function(carrier) {
    fit$extra_data[[carrier]]$covariates
  }), carriers))
}

#' A caller's data with the columns a partial-invariance fit was fitted on
#'
#' The fit holds one copy per occasion of each indicator measured afresh
#' (`.lta_expand_partial()`); the caller's data holds the indicators. The
#' copies are made again, at the fit's occasions.
#' @param fit A `multilpa_lta` fit.
#' @param data A data frame with the fit's rows and its supplied indicators.
#' @return `data`, with the expanded columns of a partial-invariance fit;
#'   unchanged for any other fit.
#' @noRd
.lta_fitted_columns <- function(fit, data) {
  if (is.null(fit$partial_map)) return(data)
  a <- .lta_arguments(fit)
  .lta_expand_partial(data, a$vars, a$categorical %||% character(),
                      a$measurement$occasion, fit$occasion_of_row, character(),
                      .multilpa_contributing_rows(data, fit$weights))$data
}

#' Refit a transition model's specification to (simulated) data
#'
#' `NULL` for `n_starts`, `max_iter` or `tol` takes the fit's own, with its
#' search (see `.latents_refit_controls()`).
#' @noRd
.lta_refit <- function(fit, data, n_starts = NULL, max_iter = NULL, tol = NULL,
                       seed = NULL, n_profiles = NULL) {
  a <- .lta_arguments(fit)
  # A Monte Carlo study refits the specification with other numbers of profiles.
  if (!is.null(n_profiles)) a$n_profiles <- n_profiles
  control <- .latents_refit_controls(fit, n_starts, max_iter, tol)
  # The states of a perfect-measurement chain are the fit's, whether or not a
  # simulated or resampled panel visits every one of them.
  if (isTRUE(fit$perfect)) {
    data[[a$vars]] <- .latents_declare_levels(
      data[[a$vars]], fit$categorical_levels[[1L]], a$vars,
      .multilpa_contributing_rows(data, fit$weights))
  }
  # A known-class fit's group classes are its known classes, refitted as such.
  lta(data, a$vars, a$id, n_profiles = a$n_profiles, time = a$time,
      n_group_classes = if (is.null(a$known_class)) a$n_group_classes else 1L,
      known_class = a$known_class, variance_model = a$variance_model,
      categorical = a$categorical %||% character(), occasions = a$occasions,
      transitions = a$transitions, transition_covariates = a$transition_covariates,
      initial_covariates = a$initial_covariates, measurement = a$measurement,
      group_covariates = a$group_covariates %||% character(),
      direct_effects = a$direct_effects %||% character(),
      order = a$order, mover_stayer = isTRUE(a$mover_stayer), model = a$model,
      missing = a$missing %||% "error", covariance_model = a$covariance_model %||% "diagonal",
      ordinal = a$ordinal %||% character(), count = a$count %||% character(),
      count_model = a$count_model %||% "poisson",
      count_dispersion = a$count_dispersion %||% "varying", weights = fit$weights,
      censored = a$censored %||% character(),
      censoring = .latents_refit_censoring(fit),
      ordinal_model = a$ordinal_model %||% "adjacent", link = a$link %||% "logit",
      n_starts = control$n_starts, max_iter = control$max_iter,
      tol = control$tol, min_variance = a$min_variance,
      min_probability = a$min_probability, seed = seed,
      drop_empty = a$drop_empty %||% TRUE, search = control$search,
      n_screen = control$n_screen, screen_iter = control$screen_iter,
      select_start = control$select_start,
      acceleration = a$acceleration %||% "squarem", constraints = a$constraints,
      cluster = a$cluster)
}

#' Verify original indicators, occasions and covariate designs of an LTA fit
#' @param fit A fitted transition model.
#' @param data Its original data frame.
#' @return `NULL`, invisibly; refuses mismatched fitting data.
#' @noRd
.lta_check_data <- function(fit, data) {
  a <- .lta_arguments(fit)
  direct <- .lta_direct_covariates(fit)
  required <- c(a$vars, a$id, a$time, a$transition_covariates, a$initial_covariates,
                a$group_covariates, unlist(lapply(direct, colnames)), fit$weights)
  refuse <- function() stop(errorCondition(
    "`data` must reproduce the indicators, groups, occasions and covariates of the fit.",
    class = "latents_bad_inference_data", call = NULL))
  if (!is.data.frame(data) || nrow(data) != fit$n_observations ||
      !all(required %in% names(data))) refuse()
  if (!is.null(fit$weights)) {
    supplied_weights <- tryCatch(.latents_sampling_weights(
      data, fit$weights, fit$group_index, fit$n_groups), error = function(error) refuse())
    if (!isTRUE(all.equal(unname(supplied_weights), unname(fit$sampling_weights),
                          tolerance = 1e-12))) refuse()
  }
  contributing <- if (is.null(fit$sampling_weights)) NULL else
    unname(fit$sampling_weights)[fit$group_index] > 0
  if (!inherits(fit, "multilpa_lta")) {
    .multilpa_check_transition_data(fit, data)
    if (length(fit$categorical) &&
        !identical(.multilpa_encode_categorical(data[fit$categorical], contributing)$levels,
                   fit$categorical_levels)) refuse()
    if (!identical(.multilpa_time_values(data, a$time, a$id, a$vars),
                   fit$time_values)) refuse()
    return(invisible(NULL))
  }
  groups <- .multilpa_prepare_groups(data[[a$id]])
  time_values <- .multilpa_time_values(data, a$time, a$id, a$vars)
  layout <- .multilpa_sequence_layout(groups$index, time_values, groups$n, a$occasions)
  designs <- .lta_designs(layout, .lta_covariate_matrix(data, a$transition_covariates),
                         .lta_covariate_matrix(data, a$initial_covariates), a$transitions)
  # The group-class design is part of the fit's designs; data that cannot
  # give one (a covariate changing within a unit) is not the fit's data.
  designs$group <- tryCatch(
    .lta_group_design(data, a$group_covariates %||% character(), groups),
    latents_bad_data = function(condition) refuse(),
    latents_bad_covariate = function(condition) refuse())
  # The covariates of the direct effects, row by row in their own units.
  direct_same <- all(vapply(names(direct), function(carrier) {
    columns <- data[colnames(direct[[carrier]])]
    all(vapply(columns, is.numeric, logical(1))) &&
      isTRUE(all.equal(as.matrix(columns), direct[[carrier]], check.attributes = FALSE,
                       tolerance = 0))
  }, logical(1)))
  if (!direct_same) refuse()
  # A partial-invariance fit is held against the columns it was fitted on.
  data <- tryCatch(.lta_fitted_columns(fit, data),
                   latents_bad_data = function(condition) refuse(),
                   latents_bad_categorical = function(condition) refuse())
  x <- sweep(as.matrix(data[fit$continuous]), 2L, fit$centers, "-")
  encoded <- if (!length(fit$categorical)) NULL else
    .multilpa_encode_categorical(data[fit$categorical], contributing)
  codes <- encoded$codes
  extra <- .latents_prepare_extra(data, fit$ordinal, fit$count, a$missing,
                                  contributing = contributing,
                                  censored = fit$censored %||% character(),
                                  censoring = fit$extra_data$censoring)
  same <- function(left, right) isTRUE(all.equal(left, right, check.attributes = FALSE,
                                                tolerance = 0))
  if (!identical(groups$ids, fit$group_ids) || !identical(groups$index, fit$group_index) ||
      !identical(time_values, fit$time_values) || !identical(layout, fit$layout) ||
      !identical(encoded$levels, fit$categorical_levels) || !same(designs, fit$designs[intersect(names(fit$designs),
                                                c("initial", "transition", "group"))]) ||
      !.lta_same_clusters(fit, data, groups) ||
      !same(x, fit$x) || !same(codes, fit$codes) ||
      !identical(if (length(extra$ordinal_levels) > 0L) extra$ordinal_levels,
                 .lta_ordinal_levels(fit)) ||
      !same(extra$ordinal, fit$extra_data$ordinal) ||
      !same(extra$count, fit$extra_data$count) ||
      !same(extra$censored, fit$extra_data$censored)) refuse()
  invisible(NULL)
}

#' Parametric bootstrap likelihood-ratio test between nested transition fits
#' @noRd
.lta_bootstrap_lrt <- function(null_model, alternative_model, data, iter, n_starts,
                               max_iter, tol, seed, call) {
  positive_integer <- function(value) is.numeric(value) && length(value) == 1L &&
    is.finite(value) && value >= 1 && value <= .Machine$integer.max && value == floor(value)
  .latents_require("`iter` must be a positive integer" = positive_integer(iter),
            "`n_starts` must be a positive integer" =
              is.null(n_starts) || positive_integer(n_starts),
            "`max_iter` must be a nonnegative integer" =
              is.null(max_iter) || positive_integer(max_iter + 1),
            "`tol` must be a positive finite number" = is.null(tol) ||
              (is.numeric(tol) && length(tol) == 1L && is.finite(tol) && tol > 0))
  .lta_check_simulable(null_model)
  .lta_check_simulable(alternative_model)
  if (is.null(data)) {
    stop(errorCondition(paste(
      "bootstrap_lrt() for transition models needs `data`: the simulation keeps",
      "its groups, occasions and covariates."), class = "latents_bad_argument",
      call = NULL))
  }
  # As compare_models() and the profile families' bootstrap_lrt() refuse it:
  # the two fits must count their sample alike (TRANS-9).
  if (!identical(.lta_arguments(null_model)$drop_empty %||% TRUE,
                 .lta_arguments(alternative_model)$drop_empty %||% TRUE)) {
    stop(errorCondition(
      "The two transition fits were made with different `drop_empty`.",
      class = "latents_incomparable_models", call = NULL))
  }
  if (!.lta_nested(null_model, alternative_model)) {
    stop(errorCondition(paste(
      "The null transition model must be nested in the alternative: same",
      "indicators, groups and occasions, and every option at most as free."),
      class = "latents_bad_argument", call = NULL))
  }
  if (!isTRUE(null_model$converged) || !isTRUE(alternative_model$converged)) {
    stop(errorCondition("Both fits must have converged.",
                        class = "latents_no_converge", call = NULL))
  }
  lapply(list(null_model, alternative_model), .lta_check_data, data = data)
  # Whether the null can be simulated from is a property of the fit, not of a
  # replicate: refuse here, or every replicate fails and the classed refusal
  # surfaces only as a generic failed-replicates warning.
  .lta_general_view(null_model, data)
  .multilpa_check_seed(seed)
  .latents_local_seed(seed)
  # Each model is refitted as it was fitted (see `.latents_refit_controls()`).
  refit_tol <- max(.latents_refit_controls(null_model, n_starts, max_iter, tol)$tol,
                   .latents_refit_controls(alternative_model, n_starts, max_iter, tol)$tol)
  reversal_window <- 100 * refit_tol * (1 + abs(null_model$log_likelihood))
  observed <- 2 * (alternative_model$log_likelihood - null_model$log_likelihood)
  if (observed < -reversal_window) {
    stop(errorCondition(sprintf(paste(
      "Alternative has lower likelihood by %.3g; improve its optimization first."),
      -observed), class = "latents_reversed_likelihood", call = NULL))
  }
  observed <- max(0, observed)
  replicates <- .latents_blrt_replicates(iter, function(i) {
    simulated <- .lta_simulate(null_model, data)
    # The null model is refitted from the values that generated the data,
    # where the engine takes such a start and it converges
    # (`.latents_bootstrap_refit()`, as the profile families' test does);
    # the alternative has the starts of the fit.
    models <- list(
      .latents_bootstrap_refit(null_model, function() {
        .lta_refit(null_model, simulated, n_starts, max_iter, tol)
      })$fit,
      .lta_refit(alternative_model, simulated, n_starts, max_iter, tol))
    statistic <- 2 * (models[[2L]]$log_likelihood - models[[1L]]$log_likelihood)
    list(statistic = statistic,
         valid = all(vapply(models, function(m) isTRUE(m$converged), logical(1))) &&
           statistic >= -reversal_window,
         boundary = any(vapply(models, function(m) isTRUE(m$boundary), logical(1))),
         logits_settled = NA, null_replications = NA_integer_,
         alternative_replications = NA_integer_)
  }, muffle_warnings = TRUE)
  tally <- .latents_blrt_p_value(replicates, observed, iter)
  describe <- function(fit) {
    a <- .lta_arguments(fit)
    paste(c(sprintf("lta with %d profiles", a$n_profiles),
            if (isTRUE(a$mover_stayer)) "stayer class",
            if (a$order >= 2L) "second order",
            if (!identical(a$transitions, "homogeneous")) "occasion transitions",
            if (length(a$transition_covariates)) paste("transitions on",
                                                        paste(a$transition_covariates, collapse = "+")),
            if (length(a$initial_covariates)) paste("initial on",
                                                     paste(a$initial_covariates, collapse = "+")),
            if (identical(a$measurement, "perfect")) "perfect measurement" else
              if (is.list(a$measurement)) "partially invariant measurement" else
                if (!identical(a$measurement, "invariant")) "occasion measurement"),
          collapse = ", ")
  }
  result <- list(statistic = observed, p_value = tally$p_value,
                 monte_carlo_se = tally$monte_carlo_se,
                 iter = iter, n_valid = tally$n_valid, n_invalid = tally$n_invalid,
                 replicates = replicates,
                 fixed = character(),
                 null_profiles = .lta_arguments(null_model)$n_profiles,
                 null_group_classes = .lta_arguments(null_model)$n_group_classes,
                 alternative_profiles = .lta_arguments(alternative_model)$n_profiles,
                 alternative_group_classes = .lta_arguments(alternative_model)$n_group_classes,
                 null_family = describe(null_model),
                 alternative_family = describe(alternative_model), call = call)
  class(result) <- "multilpa_bootstrap_lrt"
  result
}

#' Enumerate transition models over numbers of profiles and group classes
#' @noRd
.lta_enumerate <- function(data, vars, id, time, n_profiles, n_group_classes,
                           model, seed, extra, call, cores = 1L,
                           verbose = FALSE) {
  # These arguments also travel in the candidate closure on socket workers.
  force(data)
  force(vars)
  force(id)
  force(time)
  force(n_profiles)
  force(n_group_classes)
  force(model)
  force(seed)
  force(extra)
  force(call)
  force(cores)
  worker_report <- .latents_worker_reporter()
  on.exit(worker_report$signal(), add = TRUE)
  unknown <- setdiff(names(extra), setdiff(names(formals(lta)),
                                           c("data", "vars", "id", "time", "n_profiles",
                                             "n_group_classes", "seed", "model",
                                             "estimator", "...")))
  if (length(unknown) > 0L) {
    stop(errorCondition(sprintf("%s %s not an argument of lta().",
                                paste(sprintf("`%s`", unknown), collapse = ", "),
                                if (length(unknown) == 1L) "is" else "are"),
                        class = "latents_bad_argument", call = NULL))
  }
  # A sampling design (R/survey-design.R) changes the variance only: the
  # candidates are fitted without it, to the rows of the subpopulation when
  # one is named, and each is given the design afterwards, as lta() does.
  if (!is.null(extra$replicate_weights) || !is.null(extra$replicate_scale)) {
    stop(errorCondition(paste(
      "`enumerate_classes()` does not take `replicate_weights`: they give the",
      "covariance of one model's estimates, and the candidates are compared on",
      "their likelihoods. Pass them to lta() for the model chosen."),
      class = "latents_bad_argument", call = NULL))
  }
  design <- extra[intersect(names(extra), c("strata", "fpc", "subpopulation"))]
  design <- design[!vapply(design, is.null, logical(1))]
  sampled_data <- data
  domain <- NULL
  if (length(design) > 0L) {
    domain <- .latents_design_columns(data, design$strata, design$fpc,
                                      design$subpopulation)
    if (!is.null(extra$random_logits)) .latents_refuse_design("`random_logits`")
    if (any(n_group_classes != 1)) {
      .latents_refuse_design(
        "more than one group class (the design is that of `n_group_classes = 1`)")
    }
    if (!is.null(domain)) data <- sampled_data[domain, , drop = FALSE]
  }
  fitted_extra <- extra[setdiff(names(extra), c("strata", "fpc", "subpopulation"))]
  if (!is.null(extra$known_class)) {
    stop(errorCondition(paste(
      "`enumerate_classes()` does not enumerate transition models with",
      "`known_class`: fit each number of profiles with lta(known_class = ) and",
      "compare them with compare_models()."),
      class = "latents_bad_argument", call = NULL))
  }
  if (!isFALSE(extra$random_intercept %||% FALSE)) {
    stop(errorCondition(paste(
      "`enumerate_classes()` does not take `random_intercept` yet; fit each",
      "number of profiles with `lta(random_intercept = TRUE)`."),
      class = "latents_bad_argument", call = NULL))
  }
  if (!identical(extra$time_model %||% "discrete", "discrete")) {
    stop(errorCondition(paste(
      "`enumerate_classes()` does not take `time_model` yet; fit each number",
      "of profiles with `lta(time_model = \"continuous\")`."),
      class = "latents_bad_argument", call = NULL))
  }
  whole_numbers <- function(value) is.numeric(value) && length(value) > 0L &&
    all(is.finite(value)) && all(value == floor(value))
  .latents_require(
    "`n_profiles` must be one or more whole numbers" = whole_numbers(n_profiles),
    "`n_group_classes` must be one or more whole numbers of at least one" =
      whole_numbers(n_group_classes) && all(n_group_classes >= 1))
  if (any(n_profiles < 2)) {
    stop(errorCondition("Transition models need at least two profiles.",
                        class = "latents_bad_transition", call = NULL))
  }
  models <- if (is.null(model)) NA_character_ else model
  grid <- expand.grid(n_profiles = unique(n_profiles),
                      n_group_classes = unique(n_group_classes), model = models,
                      stringsAsFactors = FALSE)
  indices <- seq_len(nrow(grid))
  costs <- grid$n_group_classes * grid$n_profiles^2
  started <- proc.time()[["elapsed"]]
  # Each candidate seeds its own draws, so its setup gives the same plan on a
  # worker as here. Only forced EM inputs and one start travel to a worker
  # for fitting, never a finaliser.
  setup_tasks <- lapply(indices, function(i) {
    model_i <- if (is.na(grid$model[i])) NULL else grid$model[i]
    fit_call <- .latents_candidate_call("lta", call$data, c(
      list(vars = vars, id = id, time = time, n_profiles = grid$n_profiles[i],
           n_group_classes = grid$n_group_classes[i], seed = seed,
           model = model_i), extra))
    list(candidate = i, arguments = c(
      list(data = data, vars = vars, id = id, time = time,
           n_profiles = grid$n_profiles[i], n_group_classes = grid$n_group_classes[i],
           seed = seed, model = model_i, call = fit_call), fitted_extra))
  })
  .latents_pool_progress(verbose, "Preparing %s on %s.",
                         .latents_count(length(indices), "candidate"),
                         .latents_count(min(cores, length(indices)), "worker"))
  candidates <- worker_report$collect(function() .latents_pool_setup(
    setup_tasks, .lta_setup_task, costs, cores, distribute = !is.null(seed)))
  # emEM has two flat, dynamically balanced phases. The protected first
  # start and likelihood ranking use the same helpers as a direct lta fit.
  screen_tasks <- .lta_start_tasks(candidates, "screen")
  if (length(screen_tasks)) {
    .latents_pool_progress(verbose, "Screening %s on %s.",
                           .latents_count(length(screen_tasks), "start"),
                           .latents_count(min(cores, length(screen_tasks)), "worker"))
  }
  screened <- worker_report$collect(function() .lta_pool_phase(
    screen_tasks, costs, cores, nrow(grid)))
  ranked <- lapply(indices, function(i) {
    plan <- candidates[[i]]$value
    .latents_collect_conditions(function() tryCatch({
      if (inherits(plan, "error") || is.null(plan$screen)) NULL else
        .latents_rank_screened(lapply(screened[[i]], `[[`, "value"),
                                plan$n_starts, plan$screen)
    }, error = .lta_candidate_error))
  })
  final_tasks <- .lta_start_tasks(candidates, "final", screened, ranked)
  .latents_pool_progress(verbose, "Fitting %s on %s.",
                         .latents_count(length(final_tasks), "start"),
                         .latents_count(min(cores, max(1L, length(final_tasks))), "worker"))
  finished <- worker_report$collect(function() .lta_pool_phase(
    final_tasks, costs, cores, nrow(grid)))
  on.exit(.latents_pool_progress(verbose, "Done in %s.", .latents_format_duration(
    proc.time()[["elapsed"]] - started)), add = TRUE)
  finals <- lapply(indices, function(i) {
    plan <- candidates[[i]]$value
    .latents_collect_conditions(function() tryCatch({
      if (inherits(plan, "error")) stop(plan)
      if (inherits(ranked[[i]]$value, "error")) stop(ranked[[i]]$value)
      attempts <- lapply(finished[[i]], `[[`, "value")
      found <- if (is.null(plan$screen)) {
        .latents_select_starts(attempts, plan$select_start, tie = plan$tie)
      } else {
        .latents_select_screened(lapply(screened[[i]], `[[`, "value"),
                                  attempts, ranked[[i]]$value$finalists,
                                  ranked[[i]]$value$screened_scores,
                                  plan$select_start, tie = plan$tie)
      }
      .lta_finish_plan(plan, found)
    }, error = function(error) {
      if (!inherits(plan, "error")) .lta_report_failed_plan(plan, error)
      .lta_candidate_error(error)
    }))
  })
  # A defect of the shared input (a misspelled `time` column, say) fails every
  # candidate alike; it is raised, as lta() raises it, rather than returned
  # as a grid of NA rows (API-2).
  .latents_refuse_shared_data_error(lapply(finals, `[[`, "value"))
  runs <- lapply(indices, function(i) {
    final <- finals[[i]]
    conditions <- c(candidates[[i]]$conditions,
                    unlist(lapply(screened[[i]], `[[`, "conditions"), recursive = FALSE),
                    ranked[[i]]$conditions,
                    unlist(lapply(finished[[i]], `[[`, "conditions"), recursive = FALSE),
                    final$conditions)
    .latents_signal_conditions(conditions)
    warnings <- vapply(Filter(function(condition) inherits(condition, "warning"),
                               conditions), conditionMessage, character(1))
    failed <- inherits(final$value, "error")
    fit <- if (failed) NULL else if (length(design) == 0L) final$value else
      .lta_attach_design(final$value, sampled_data, design$strata, design$fpc,
                         design$subpopulation, domain, extra$cluster)
    error_text <- if (failed) conditionMessage(final$value) else NA_character_
    # Weighted for a weighted fit, as every other classification estimate is.
    entropy <- if (is.null(fit)) NA_real_ else
      .multilpa_level_relative_entropy(fit, "individuals")
    row <- data.frame(
      n_profiles = grid$n_profiles[i], n_group_classes = grid$n_group_classes[i],
      model = grid$model[i],
      log_likelihood = if (is.null(fit)) NA_real_ else fit$log_likelihood,
      n_parameters = if (is.null(fit)) NA_integer_ else as.integer(fit$n_parameters),
      aic = if (is.null(fit)) NA_real_ else fit$aic,
      bic = if (is.null(fit)) NA_real_ else fit$bic,
      bic_individual = if (is.null(fit)) NA_real_ else fit$bic_individual,
      entropy = entropy,
      converged = !is.null(fit) && isTRUE(fit$converged),
      boundary = if (is.null(fit)) NA else .latents_boundary_active(fit),
      n_best_replicated = if (is.null(fit)) NA_integer_ else fit$n_best_replicated,
      warnings = paste(unique(warnings), collapse = "; "), error = error_text,
      stringsAsFactors = FALSE)
    list(fit = fit, row = row)
  })
  table <- do.call(rbind, lapply(runs, `[[`, "row"))
  rownames(table) <- NULL
  result <- structure(list(table = table, fits = lapply(runs, `[[`, "fit"),
                           call = call), class = "latents_transition_enumeration")
  names(result$fits) <- .latents_candidate_names(result)
  result
}

#' @noRd
#' @export
get_results.latents_transition_enumeration <- function(
    x, what = c("candidates", "best", "all", "tree"),
    criterion = c("bic", "aic", "bic_individual"), ...) {
  # Classed refusals (`latents_bad_argument`), as every fit's tables refuse
  # an unknown name, not match.arg()'s plain error.
  what <- .latents_match_formal(what)
  if (identical(what, "tree")) return(.latents_tree_results(x, list(...)))
  criterion <- .latents_match_formal(criterion)
  .latents_warn_unused_arguments(list(...), "get_results()",
                                 "An enumeration's tables take only `what` and `criterion`.")
  table <- .latents_named_table(x)
  .latents_grid_result_tables(table, what, criterion)
}

#' @noRd
#' @param row.names,optional Unused; part of the generic.
#' @export
as.data.frame.latents_transition_enumeration <- function(x, row.names = NULL,
                                                         optional = FALSE, ...) {
  .latents_named_table(x)
}

#' @noRd
#' @export
print.latents_transition_enumeration <- function(x, ...) {
  table <- .latents_named_table(x)
  cat(sprintf("Transition-model enumeration: %d candidates%s\n", nrow(table),
              .latents_enumeration_type_label(x)))
  print(table[, c("candidate", "n_profiles", "n_group_classes", "model",
                  "log_likelihood", "n_parameters", "bic", "aic", "entropy",
                  "converged", "boundary")] |> .latents_result())
  # A failed candidate is an NA row; say so, as the profile grid does (API-2).
  failed <- !is.na(table$error)
  if (any(failed)) {
    cat(sprintf(paste("%s failed to fit; the `error` column of",
                      "as.data.frame(x) gives the reason.\n"),
                .latents_n(sum(failed), "candidate")))
  }
  cat("Pick one by its name: get_candidate(x, \"<candidate>\").\n")
  invisible(x)
}

#' @noRd
#' @param object A `latents_transition_enumeration` result.
#' @export
summary.latents_transition_enumeration <- function(object, ...) {
  # A dropped argument used to vanish without a word (review 2026-10-27, API-4).
  .latents_warn_unused_arguments(list(...), "summary()", .multilpa_summary_advice())
  .latents_named_table(object)
}

#' @noRd
#' @export
plot.latents_transition_enumeration <-function(x, criterion = c("bic", "aic",
                                                                 "bic_individual"),
                                                main = NULL, subtitle = NULL,
                                                ..., what = NULL) {
  stopifnot("`x` must be a `latents_transition_enumeration` grid" =
              inherits(x, "latents_transition_enumeration"))
  .latents_plot_former_grid(x, what, !is.null(what),
                            # Released position two; without it (or `what`) the
                            # grid summary is drawn, every criterion a panel.
                            if (missing(criterion)) NULL else criterion,
                            main, subtitle,
                            list(...))
}
