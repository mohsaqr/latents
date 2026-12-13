# Measurement and membership options of the general transition engine:
#
# * partial measurement invariance (`measurement = list(occasion = items)`):
#   the listed indicators are measured afresh at each occasion, the others
#   keep one definition throughout. Under local independence an indicator
#   whose parameters differ by occasion is the same model as one indicator
#   per occasion, observed only at its own occasion: the other occasions'
#   copies are missing and integrate out of the density. So the engine fits
#   one invariant block on the indicators so expanded, under full
#   information, exactly as Mplus fits occasion-specific thresholds on the
#   wide data;
# * perfect measurement (`measurement = "perfect"`): the one categorical
#   indicator is the profile, so the chain is a manifest Markov chain on the
#   observed states, and with group classes a mixture of Markov chains
#   (Poulsen 1990; seqHMM's `build_mm()` and `build_mmm()`; Latent GOLD's
#   perfect states);
# * group-class covariates (`group_covariates =`): the group class of each
#   unit follows a multinomial logit on unit-level covariates, group class 1
#   the reference (a mixture latent Markov model with concomitant variables,
#   Vermunt, Tran and Magidson 2008);
# * direct effects (`direct_effects =`): covariates moving indicators within
#   every profile, the carriers of `multilpa()` (R/direct-effects.R,
#   R/direct-categorical.R, R/direct-location.R), read at each row.
#
# Poulsen, C. S. (1990). Mixed Markov and latent Markov modelling applied to
# brand choice behaviour. International Journal of Research in Marketing, 7,
# 5-19.
# Vermunt, J. K., Tran, B., & Magidson, J. (2008). Latent class models in
# longitudinal research. In S. Menard (Ed.), Handbook of longitudinal
# research (pp. 373-385). Elsevier.

#' Measurement and membership options of a latent transition model
#'
#' Seven options of [lta()] change what the profiles are measured with or who
#' belongs to which group class: partial measurement invariance, perfect
#' measurement, covariates of the group classes, direct effects on the
#' indicators, known classes, group classes of clusters, and logits held
#' equal across group classes. All but known classes are fitted by the
#' general engine and return a `multilpa_lta` fit.
#'
#' @section Partial measurement invariance:
#' `measurement = list(occasion = c("y1", "y2"))` estimates the parameters of
#' the listed indicators separately at each occasion and keeps those of the
#' others equal throughout, so the profiles are anchored by the invariant
#' indicators while the listed ones may drift. Under local independence this
#' is the model of one indicator per occasion observed only at its own
#' occasion, which is how it is fitted (the expanded indicators are
#' integrated out where they are not observed, whatever `missing` says about
#' the data's own gaps). The listed indicators are continuous or
#' categorical; the covariances diagonal (`model = "EEI"` or `"VVI"` too).
#' `"profiles"` and `"responses"` give an occasion-specific indicator one
#' row per occasion, with its `occasion`; `coef()` names it `y1.occasion_2`.
#' A categorical indicator keeps its categories at every occasion: one
#' nobody takes at an occasion has a response probability at its floor there
#' (a boundary, as under `measurement = "occasion"`). The fit is compared,
#' refitted and checked against data in the indicators as supplied, and
#' `plot(fit, what = "profiles")` draws each indicator once, one panel per
#' occasion.
#' Refused (`latents_bad_argument`) for an indicator not in `vars`, an
#' ordinal, count or censored listed indicator, full covariances or
#' `direct_effects`; (`latents_bad_data`) when no row observes a listed
#' indicator at some occasion.
#'
#' @section Perfect measurement:
#' `measurement = "perfect"` takes one indicator, the observed state, whose
#' categories (in level order) are the profiles, so `n_profiles` is their
#' number. The model is then a Markov chain on the observed sequences, and
#' with `n_group_classes` above 1 a mixture of Markov chains (seqHMM's
#' `build_mm()` and `build_mmm()`, LMest's `lmestMc()`, Latent GOLD's perfect
#' states). With one group class the estimates are the observed initial and
#' transition proportions. A missing state is a step of the chain without
#' an observation (under `missing = "fiml"`). There is no measurement
#' parameter: `"responses"` shows each profile's own category with
#' probability one. Covariates, second order, stayers, weights and decoding
#' apply as for any `multilpa_lta` fit; a bootstrap refit keeps the fit's
#' states when a resampled or simulated panel misses one. Under
#' `transitions = "occasion"` the logits of a move out of a state nobody is in
#' before that move are not identified: they are fixed at zero and not counted
#' (`latents_empty_transition_row`). Refused (`latents_bad_argument`)
#' with more than one indicator, an ordinal, count or censored one,
#' `n_profiles` other than its number of categories, full covariances or
#' `direct_effects`.
#'
#' @section Group-class covariates:
#' `group_covariates` makes each unit's group class a multinomial logit on
#' covariates that describe the unit: \eqn{P(h \mid w) \propto \exp(\gamma_{0h}
#' + w' \gamma_h)}, group class 1 the reference (a mixture latent Markov model
#' with concomitant variables). The covariates are read at the unit's first
#' row and must be the same at all its rows; factors are expanded as for
#' `transition_covariates`. With `mover_stayer = TRUE` the stayers are one of
#' the classes predicted. `"group_coefficients"` holds the logits, one row
#' per group class but the first and design term, with Wald standard errors
#' (`parameter_inference()` block `"group"`, reported by the case bootstrap
#' too); `"group_classes"` the average class probabilities, weighted by
#' `weights`. A covariate that separates the classes sends a logit to infinity:
#' the fit is a boundary fit (`latents_boundary`) and Wald inference is refused
#' (`latents_boundary_fit`). On a panel too short to identify the group classes
#' by itself (two occasions, say) the membership model can identify them, when
#' the covariates take at least as many distinct value combinations as there
#' are group classes and design columns together; with fewer the fit is
#' refused (`latents_unidentified`). Refused (`latents_bad_argument`) with one
#' group class; (`latents_bad_data`) for a covariate that changes within a
#' unit; (`latents_bad_covariate`) for a constant or collinear one.
#'
#' @section Direct effects:
#' `direct_effects` moves an indicator with a covariate in every profile, as
#' under [multilpa()] (differential item functioning): the mean of a
#' continuous indicator, the logits of a categorical one (one effect per
#' category against the first), the predictor of an ordinal or count one. A
#' term is `"y ~ z"` (several covariates `"y ~ z + w"`); a list
#' `list("y ~ z" = "varying")` gives each profile its own effect. The
#' covariate is read at each row, so it may change over occasions; under
#' `measurement = "occasion"` every occasion has its own effects. The means
#' are reported at a covariate value of zero. `"direct_effects"` holds the
#' estimates with Wald standard errors. Refused (`latents_bad_argument`)
#' with full covariances or a `model` other than EEI or VVI, perfect
#' measurement or partial invariance; (`latents_bad_data`) for a covariate
#' that is constant where its indicator is observed; (`latents_not_identified`)
#' for covariates of one indicator that are collinear there, and under
#' `measurement = "occasion"` for a covariate that is constant, or covariates
#' that are collinear, in the rows of one occasion.
#'
#' @section Known classes:
#' With `known_class`, a unit of known class `h` has the likelihood
#' \eqn{P(h) \sum_s P(s_1 \mid h) \prod_t P(s_t \mid s_{t-1}, h)
#' \prod_t f(y_t \mid s_t)}, Mplus User's Guide example 8.13: the group
#' classes of the basic model with observed membership. `P(h)` is the
#' observed proportion; as in Mplus the log likelihood includes the known
#' classes' term \eqn{\sum_h n_h \log(n_h / n)} and the parameters their
#' `H - 1` logits. The fit is a `multilpa_known_transitions`, whose
#' tables say `known_class` (the column's values) where a basic fit says
#' `group_class`, with `"known_classes"` added. Refused
#' (`latents_bad_argument`) with `n_group_classes` above 1,
#' `random_intercept` or an option of the general engine; refused
#' (`latents_bad_data`) when a unit's known class varies or a known class
#' has no more units with an observed indicator than profiles. It is
#' compared only with fits of the same known classes ([compare_models()]);
#' [bootstrap_lrt()] simulates and refits it keeping every unit's known
#' class; [enumerate_classes()] does not take `known_class`.
#'
#' @section Group classes of clusters:
#' With `cluster`, the units (`id`) are nested in clusters and a group class
#' is a class of clusters: every unit of a cluster is in the cluster's class
#' (a two-level transition model with a between-level class, Mplus
#' `BETWEEN = cb` under `TYPE = TWOLEVEL MIXTURE`, User's Guide example
#' 10.13). A cluster of units \eqn{i} has the likelihood \eqn{\sum_h P(h \mid w)
#' \prod_i L_i(h)}, \eqn{L_i(h)} the unit's transition likelihood in class
#' \eqn{h}. `group_covariates` then describe the cluster; `"group_classes"`
#' gives the classes' shares and expected numbers of clusters, the group row
#' of `"entropy"` is over the clusters, and the units' posteriors
#' (`"assignments"`) are their cluster's. Clusters of several units identify
#' their class on a panel of two occasions: the short-panel check of the
#' group classes is waived when the clusters of two or more units hold more
#' than half of the units. The robust (sandwich) covariance takes the
#' clusters as the independent units; BIC counts the units, as Mplus does.
#' With one group class `cluster` changes neither the estimates nor the
#' likelihood and only makes the clusters the units of the robust
#' covariance; that fit is the null model for the number of cluster-level
#' classes, in [bootstrap_lrt()] and in `enumerate_classes(n_group_classes =
#' 1:3, cluster = )`. [simulate()], [monte_carlo()] and [bootstrap_lrt()]
#' draw one class per cluster, from the cluster's own probabilities under
#' `group_covariates`, which are kept as fitted; their `n` counts clusters,
#' each drawn with all its units. [get_viterbi()] decodes a cluster's class
#' and its units' paths together (`path_probability` is the cluster's).
#' `compare_models(test = "lrt")` refers twice the difference in log
#' likelihood to the chi-square distribution, which holds when the cluster's
#' class carries all the dependence within a cluster; the scaled test
#' (`"scaled_lrt"`, Mplus's with MLR) is not available for transition models.
#' Refused (`latents_bad_argument`) with `mover_stayer`, `weights`,
#' `random_intercept`, `known_class` or continuous time; (`latents_bad_data`)
#' for a cluster or a group covariate that changes within a unit or a
#' cluster; [get_filtered()] (`latents_unsupported_decoding`) and the case
#' bootstrap (`latents_unsupported_bootstrap`) refuse such a fit.
#'
#' @section Logits held equal across group classes:
#' By default every group class has its own initial and transition logits.
#' With two or more group classes, `constraints` is a table of the logits
#' the classes share, one row per logit or set of logits:
#' `parameter` (`"initial"`, `"transition"` or `"destination"`), `equal` (a
#' name), and optionally `from`, `to` (profile numbers), `term` (a column of
#' the logit design: `"(Intercept)"` or a covariate, as
#' `"initial_coefficients"` names it) and `group_class`; a column left out
#' or `NA` means every one. A row holds each logit it names equal across the
#' group classes it names (all of them without `group_class`; rows with the
#' same `equal` and different `group_class` equate some), so
#' `data.frame(parameter = "transition", equal = "classes")` lets the group
#' class act on the initial state only, and
#' `data.frame(parameter = c("initial", "transition"), term = "x", equal =
#' "classes")` on the intercepts but not on the effects of `x`. A
#' `"destination"` row gives a transition covariate one effect \eqn{g_l} on
#' the log odds of each destination against the last profile, the same from
#' every origin and in every group class (Mplus `c2 ON x` in `%OVERALL%`); on
#' this package's logits, whose reference is staying, the effect on the move
#' from \eqn{k} to \eqn{l} is \eqn{g_l - g_k}. Logits held equal are
#' estimated together, count once in the parameters and criteria, and have
#' one standard error; `"constraints"` lists them with their estimates, and
#' [compare_models()] takes a model as nested in one that holds fewer logits
#' equal. A logit cannot be fixed at a value.
#'
#' A table of logits never links different logits: rows sharing a name in
#' `equal` are one equality per logit, each across the group classes. With
#' one group class a table of probabilities ([latents-constraints]) does link
#' the probabilities that share a name (`from = c(1, 2), to = c(2, 1), equal
#' = "sym"`: the two moves equally likely). So that no table means one model
#' with one group class and another with several, a table that is complete as
#' a table of probabilities (every row one probability, by `to` and for a
#' transition `from`, no `term` or `group_class` column) and has a name
#' shared by rows is refused with group classes (`latents_bad_constraints`):
#' give every row its own name to hold each of those logits equal across the
#' classes; probabilities equal to each other within a class are not
#' available with group classes. In the other direction, a table with a
#' `term` or `group_class` column or a `"destination"` row is a table of
#' logits with one group class too, where its equalities across classes hold
#' by themselves: one table then serves every number of group classes.
#'
#' Equalities that leave two group classes with all their logits equal make
#' them one class and are refused (`latents_unidentified`). The logits of an
#' origin no unit leaves are flat: under equalities they are estimated when
#' held equal to a logit of an occupied origin, and otherwise fixed at zero,
#' not counted and flagged `estimated = FALSE`
#' (`latents_empty_transition_row`). Refused (`latents_bad_constraints`) for
#' a table that names an unknown term, profile or group class, a logit
#' twice, or a logit in one group class only; (`latents_bad_argument`) with
#' `transitions = "occasion"`, `order = 2` or `mover_stayer`.
#'
#' @return Nothing; this page documents arguments of [lta()].
#' @seealso [lta()], [get_viterbi()], [latents-conditions].
#' @name lta-options
NULL

#' Read a list `measurement` naming the occasion-specific indicators
#'
#' @param measurement The `measurement` argument of [lta()].
#' @param vars The indicators.
#' @return `NULL` for a character `measurement`; otherwise a list with
#'   `items` (the occasion-specific indicators, `NULL` when none or all are)
#'   and `model` (`"invariant"`, `"occasion"` or `"partial"`).
#' @noRd
.lta_partial_items <- function(measurement, vars) {
  if (!is.list(measurement)) return(NULL)
  items <- measurement$occasion
  well_formed <- identical(names(measurement), "occasion") && is.character(items) &&
    !anyNA(items) && !anyDuplicated(items)
  if (!well_formed) {
    stop(errorCondition(paste(
      "A list `measurement` names the indicators measured afresh at each",
      "occasion: `measurement = list(occasion = c(\"y1\", \"y2\"))`, a",
      "character vector without missing or repeated names."),
      class = "latents_bad_argument", call = NULL))
  }
  unknown <- setdiff(items, vars)
  if (length(unknown) > 0L) {
    stop(errorCondition(sprintf(
      "`measurement$occasion` names %s, which %s not in `vars`.",
      paste(sprintf("`%s`", unknown), collapse = ", "),
      if (length(unknown) > 1L) "are" else "is"),
      class = "latents_bad_argument", call = NULL))
  }
  if (length(items) == 0L) return(list(items = NULL, model = "invariant"))
  if (setequal(items, vars)) return(list(items = NULL, model = "occasion"))
  list(items = items, model = "partial")
}

#' Expand occasion-specific indicators into one column per occasion
#'
#' @param data The data.
#' @param vars,categorical The indicators and the categorical ones.
#' @param items The occasion-specific indicators.
#' @param occasion_of_row Each row's occasion on the layout.
#' @param other The ordinal, count and censored indicators, which cannot be
#'   occasion-specific here.
#' @param contributing One logical per row, `FALSE` for a row of sampling
#'   weight zero.
#' @details A categorical indicator is one item at every occasion: each of
#'   its copies keeps the item's whole category set
#'   (`.latents_declare_levels()`), so a category nobody takes at one
#'   occasion has a response probability at its floor there (a boundary, as
#'   under `measurement = "occasion"`) rather than a copy with fewer
#'   categories, and an occasion at which one category is observed is fitted.
#' @return A list with `data` (the expanded columns added), `vars`,
#'   `categorical` and `map` (one row per expanded column: `column`,
#'   `indicator`, `occasion`).
#' @noRd
.lta_expand_partial <- function(data, vars, categorical, items, occasion_of_row, other,
                                contributing = rep(TRUE, nrow(data))) {
  refused <- intersect(items, other)
  if (length(refused) > 0L) {
    stop(errorCondition(sprintf(paste(
      "Partial measurement invariance takes continuous and categorical",
      "indicators; %s %s ordinal, count or censored. Fit it with",
      "`measurement = \"occasion\"`, or keep it invariant."),
      paste(sprintf("`%s`", refused), collapse = ", "),
      if (length(refused) > 1L) "are" else "is"),
      class = "latents_bad_argument", call = NULL))
  }
  occasions <- sort(unique(occasion_of_row))
  map <- expand.grid(occasion = occasions, indicator = items, stringsAsFactors = FALSE)
  map$column <- sprintf("%s.occasion_%d", map$indicator, map$occasion)
  clashes <- intersect(map$column, names(data))
  if (length(clashes) > 0L) {
    stop(errorCondition(sprintf(paste(
      "`data` already has a column named %s, which the occasion-specific",
      "indicators would use."), paste(sprintf("`%s`", clashes), collapse = ", ")),
      class = "latents_bad_data", call = NULL))
  }
  item_levels <- lapply(stats::setNames(nm = intersect(items, categorical)), function(item) {
    as.character(.multilpa_categorical_levels(data[[item]], item,
                                              contributing = contributing))
  })
  expanded <- lapply(seq_len(nrow(map)), function(i) {
    item <- map$indicator[[i]]
    values <- data[[item]]
    values[occasion_of_row != map$occasion[[i]]] <- NA
    if (is.null(item_levels[[item]])) return(values)
    .latents_declare_levels(values, item_levels[[item]], item, contributing)
  })
  names(expanded) <- map$column
  # An occasion at which nobody observes an indicator leaves its column
  # empty, so its parameters would not be identified.
  empty <- vapply(expanded, function(values) all(is.na(values)), logical(1))
  if (any(empty)) {
    stop(errorCondition(sprintf(paste(
      "No row observes %s, so its occasion-specific parameters are not",
      "identified; keep the indicator invariant."),
      paste(sprintf("`%s` at occasion %d", map$indicator[empty], map$occasion[empty]),
            collapse = ", ")),
      class = "latents_bad_data", call = NULL))
  }
  data[map$column] <- expanded
  new_vars <- unlist(lapply(vars, function(v) if (v %in% items) map$column[map$indicator == v] else v))
  new_categorical <- unlist(lapply(categorical, function(v) {
    if (v %in% items) map$column[map$indicator == v] else v
  }))
  list(data = data, vars = new_vars, categorical = new_categorical %||% character(),
       map = map[, c("column", "indicator", "occasion")])
}

#' Refuse options perfect measurement does not take
#' @param vars,categorical,other The indicators, the categorical ones, and the
#'   ordinal, count and censored ones.
#' @param conflicts Named logical of options that cannot be combined.
#' @return `NULL`, invisibly; raises `latents_bad_argument`.
#' @noRd
.lta_check_perfect <- function(vars, other, conflicts) {
  if (length(vars) != 1L || length(other) > 0L) {
    stop(errorCondition(paste(
      "`measurement = \"perfect\"` takes one indicator, the observed state, whose",
      "categories are the profiles; it cannot be ordinal, count or censored."),
      class = "latents_bad_argument", call = NULL))
  }
  if (any(conflicts)) {
    stop(errorCondition(sprintf(
      "`measurement = \"perfect\"` has no measurement model to combine with %s.",
      paste(names(conflicts)[conflicts], collapse = ", ")),
      class = "latents_bad_argument", call = NULL))
  }
  invisible(NULL)
}

#' The fixed measurement block of perfect measurement
#' @param n_profiles Number of profiles (the observed categories).
#' @return A block with no continuous indicator and no free parameter.
#' @noRd
.lta_perfect_block <- function(n_profiles) {
  list(means = matrix(0, n_profiles, 0L), variances = matrix(1, n_profiles, 0L))
}

#' The unit-level design of the group-class logits
#'
#' @param data The data.
#' @param covariates The `group_covariates` columns.
#' @param groups Prepared groups (`index`, `n`, `ids`).
#' @return A units by (1 + covariate columns) matrix, `"(Intercept)"` first;
#'   `NULL` without covariates. Raises `latents_bad_data` for a covariate that
#'   changes within a unit.
#' @noRd
.lta_group_design <- function(data, covariates, groups) {
  if (length(covariates) == 0L) return(NULL)
  rows <- .lta_covariate_matrix(data, covariates)
  first <- match(seq_len(groups$n), groups$index)
  varying <- vapply(seq_len(ncol(rows)), function(column) {
    any(abs(rows[, column] - rows[first[groups$index], column]) >
          sqrt(.Machine$double.eps) * pmax(1, abs(rows[, column])))
  }, logical(1))
  if (any(varying)) {
    stop(errorCondition(sprintf(paste(
      "`group_covariates` describe the unit, so they must be the same at every",
      "occasion of a unit; %s changes within units. Use `initial_covariates`",
      "or `transition_covariates` for a covariate that changes."),
      paste(sprintf("`%s`", colnames(rows)[varying]), collapse = ", ")),
      class = "latents_bad_data", call = NULL))
  }
  cbind(matrix(1, groups$n, 1L, dimnames = list(NULL, "(Intercept)")),
        rows[first, , drop = FALSE])
}

#' Log group-class probabilities of every unit
#' @param design The group design, or `NULL`.
#' @param parameters Parameters with `group_probabilities` and, with a design,
#'   `group_coefficients` (design columns by classes 2..H).
#' @param n_groups Number of units.
#' @return A units by classes matrix.
#' @noRd
.lta_log_prior <- function(design, parameters, n_groups) {
  if (is.null(design) || is.null(parameters$group_coefficients)) {
    return(matrix(log(parameters$group_probabilities), n_groups,
                  length(parameters$group_probabilities), byrow = TRUE))
  }
  # .multilpa_log_softmax() puts its reference category last; here it is
  # group class 1.
  log_p <- .multilpa_log_softmax(design, parameters$group_coefficients)
  cbind(log_p[, ncol(log_p)], log_p[, -ncol(log_p), drop = FALSE])
}

#' Group-class shares implied by the group-class logits
#'
#' With `group_covariates` every unit has its own class probabilities; the
#' shares reported are their average over the units, each with its sampling
#' weight. They are a function of the logits, never a parameter of their own:
#' EM, its acceleration and the quasi-Newton finish all derive them here.
#' @param design The group design.
#' @param coefficients Design columns by classes 2..H.
#' @param unit_weights One weight per unit, or `NULL` for equal weights.
#' @return The shares, one per group class.
#' @noRd
.lta_group_shares <- function(design, coefficients, unit_weights = NULL) {
  prior <- exp(.lta_log_prior(design, list(group_coefficients = coefficients),
                              nrow(design)))
  unit_weights <- unit_weights %||% rep(1, nrow(prior))
  stopifnot("`unit_weights` must hold one weight per unit" =
              length(unit_weights) == nrow(prior) && sum(unit_weights) > 0)
  colSums(prior * unit_weights) / sum(unit_weights)
}

#' M-step of the group-class logits
#' @param design The group design (fitting chart).
#' @param posteriors Units by classes posteriors (weighted counts).
#' @param coefficients The current coefficients.
#' @return The updated coefficients.
#' @noRd
.lta_update_group <- function(design, posteriors, coefficients) {
  counts <- cbind(posteriors[, -1L, drop = FALSE], posteriors[, 1L])
  keep <- rowSums(counts) > 0
  .multilpa_weighted_logits(design[keep, , drop = FALSE], counts[keep, , drop = FALSE],
                            coefficients)$coefficients
}

#' Add `direct_effects` to the extra carrier of a transition fit
#'
#' The parsing and the three carriers of `multilpa()`: effects on ordinal and
#' count indicators move their class predictor, effects on categorical
#' indicators their logits, effects on continuous indicators their means.
#' @param data,vars,measurement,extra,weights,n_profiles The fit's inputs.
#' @param ordinal,count,censored,categorical The indicators by kind.
#' @param conflicts Named logical of options that cannot be combined.
#' @return The extra carrier with the effects.
#' @noRd
.lta_add_direct <- function(data, direct_effects, vars, measurement, extra, weights,
                            n_profiles, ordinal, count, categorical, conflicts) {
  if (length(direct_effects) == 0L) return(extra)
  if (any(conflicts)) {
    stop(errorCondition(sprintf(
      "`direct_effects` in lta() are not combined with %s.",
      paste(names(conflicts)[conflicts], collapse = ", ")),
      class = "latents_bad_argument", call = NULL))
  }
  terms <- .latents_parse_direct_effects(direct_effects)
  contributing <- .multilpa_contributing_rows(data, weights)
  take <- function(rows) {
    kept <- terms[rows, , drop = FALSE]
    row.names(kept) <- NULL
    kept
  }
  on_location <- terms$indicator %in% c(ordinal, count)
  on_categorical <- terms$indicator %in% categorical
  on_continuous <- !on_location & !on_categorical
  if (any(on_continuous)) {
    extra <- .latents_add_direct(extra, .latents_prepare_direct(
      data, take(on_continuous), vars, measurement$continuous, n_profiles))
  }
  if (any(on_location)) {
    extra <- .latents_add_location_direct(extra, .latents_prepare_location_direct(
      data, take(on_location), vars, extra, contributing = contributing,
      n_profiles = n_profiles))
  }
  if (any(on_categorical)) {
    extra <- .latents_add_categorical_direct(extra, .latents_prepare_categorical_direct(
      data, take(on_categorical), vars, measurement$codes, measurement$encoded$levels,
      contributing = contributing, n_profiles = n_profiles))
  }
  extra
}

#' Refuse occasion-specific direct effects an occasion does not identify
#'
#' Under `measurement = "occasion"` every occasion has its own direct
#' effects, so each needs what the invariant model needs once: in the rows of
#' that occasion that observe the indicator (with a positive weight), a
#' covariate that takes more than one value, and covariates of one indicator
#' that are not collinear with each other and a constant. A covariate held
#' at one value at some occasion has no effect there to estimate: the
#' occasion's profile means absorb it, and the slope was counted and printed
#' at whatever value the optimizer left.
#' @param extra The extra carrier, covariates in their own units.
#' @param x,codes Continuous and categorical indicators, rows by indicators.
#' @param occasion_of_row Each row's occasion.
#' @param row_weights `NULL`, or each row's sampling weight.
#' @return `NULL`, invisibly; raises `latents_not_identified`.
#' @noRd
.lta_check_direct_occasions <- function(extra, x, codes, occasion_of_row,
                                        row_weights = NULL) {
  carriers <- Filter(Negate(is.null),
                     extra[c("direct", "item_direct", "location_direct")])
  if (length(carriers) == 0L) return(invisible(NULL))
  indicators <- cbind(x, codes, extra$ordinal, extra$count, extra$censored)
  weighted <- if (is.null(row_weights)) rep(TRUE, nrow(indicators)) else row_weights > 0
  occasions <- sort(unique(occasion_of_row[occasion_of_row > 0L]))
  # One row per carrier, effect and occasion at which the indicator is seen.
  cells <- do.call(rbind, lapply(carriers, function(carrier) {
    effects <- unique(carrier$effects[c("indicator", "covariate", "covariate_column")])
    do.call(rbind, lapply(occasions, function(occasion) {
      do.call(rbind, lapply(seq_len(nrow(effects)), function(i) {
        rows <- occasion_of_row == occasion & weighted &
          !is.na(indicators[, effects$indicator[[i]]])
        if (!any(rows)) return(NULL)
        data.frame(indicator = effects$indicator[[i]], covariate = effects$covariate[[i]],
                   occasion = occasion,
                   constant = length(unique(
                     carrier$covariates[rows, effects$covariate_column[[i]]])) < 2L,
                   stringsAsFactors = FALSE)
      }))
    }))
  }))
  flat <- cells[cells$constant, , drop = FALSE]
  if (nrow(flat) > 0L) {
    stop(errorCondition(sprintf(paste(
      "Under `measurement = \"occasion\"` every occasion has its own direct",
      "effects, and %s cannot be told apart from the profile means there: the",
      "covariate takes one value in the rows of that occasion that observe the",
      "indicator (with a positive weight). Use invariant measurement, or drop",
      "the effect."),
      paste(sprintf("\"%s ~ %s\" at occasion %d", flat$indicator, flat$covariate,
                    flat$occasion), collapse = ", ")),
      class = "latents_not_identified", call = NULL))
  }
  # Several covariates of one indicator, occasion by occasion.
  invisible(lapply(carriers, function(carrier) {
    lapply(occasions, function(occasion) {
      .latents_check_direct_rank(carrier$covariates, carrier$effects, function(indicator) {
        occasion_of_row == occasion & weighted & !is.na(indicators[, indicator])
      })
    })
  }))
  invisible(NULL)
}

#' Starting group-class logits: the start's class shares, no covariate effect
#' @param start A start from `.lta_initialize()`.
#' @param design The group design, or `NULL`.
#' @return `start`, with `group_coefficients` when there is a design.
#' @noRd
.lta_start_group <- function(start, design) {
  if (is.null(design)) return(start)
  shares <- start$group_probabilities
  coefficients <- matrix(0, ncol(design), length(shares) - 1L,
                         dimnames = list(colnames(design), NULL))
  coefficients[1L, ] <- log(shares[-1L] / shares[1L])
  start$group_coefficients <- coefficients
  start
}

#' Record the options of this file on a fitted transition model
#'
#' @param result The fit from `.lta_result()`.
#' @param perfect Whether measurement is perfect.
#' @param partial_map `NULL`, or the map of expanded occasion-specific columns.
#' @param original `NULL`, or under partial invariance what the caller
#'   supplied: `vars`, `categorical`, `missing`, `x` (the continuous
#'   indicators, rows by indicators) and `labels` (the categorical ones as
#'   labels, or `NULL`).
#' @param group_covariates,direct_effects,occasion_items The arguments.
#' @return `result`, with the arguments a refit needs and, under perfect
#'   measurement, the identity response probabilities that define the
#'   profiles. A partial-invariance fit is fitted on expanded columns, which
#'   stay in `continuous`, `categorical`, `x` and `codes`; everything a
#'   caller's data is held against (`vars`, `arguments` and
#'   `partial_original`) is in the indicators as supplied.
#' @noRd
.lta_record_options <- function(result, perfect, partial_map, original,
                                group_covariates, direct_effects, occasion_items) {
  result$group_covariates <- group_covariates
  result$arguments$group_covariates <- group_covariates
  result$arguments$direct_effects <- direct_effects
  if (isTRUE(perfect)) {
    # The states are the profiles: shown, simulated from and labelled as
    # response probabilities that are one on the profile's own category.
    profile_names <- paste0("profile_", seq_len(result$n_profiles))
    identity <- diag(result$n_profiles)
    dimnames(identity) <- list(profile_names, result$categorical_levels[[1L]])
    result$measurement <- lapply(result$measurement, function(block) {
      block$response_probabilities <- stats::setNames(list(identity), result$categorical)
      block
    })
  }
  if (!is.null(partial_map)) {
    result$partial_map <- partial_map
    result$partial_original <- original
    result$vars <- original$vars
    result$arguments$vars <- original$vars
    result$arguments$categorical <- original$categorical
    result$arguments$missing <- original$missing
    result$arguments$measurement <- list(occasion = occasion_items)
    result$measurement_model <- "partial"
  }
  result
}

#' Does a transition fit carry direct effects?
#' @param fit A `multilpa_lta` fit, or `NULL`.
#' @return A single logical.
#' @noRd
.lta_has_direct <- function(fit) {
  extra <- fit$extra_data
  !is.null(extra$direct) || !is.null(extra$item_direct) || !is.null(extra$location_direct)
}

#' The group-class logit coefficients of a transition fit
#' @param fit A `multilpa_lta` fit with `group_covariates`.
#' @param level,vcov_type As for the coefficient tables.
#' @return One row per group class (but the first) and design term:
#'   `group_class`, `reference`, `term`, `estimate` and the Wald columns.
#' @noRd
.lta_group_table <- function(fit, level, vcov_type) {
  table <- .lta_coefficient_table(fit, "group", level, vcov_type)
  names(table)[names(table) == "profile"] <- "reference"
  table
}

#' The direct effects of a transition fit, with Wald columns
#' @param fit A `multilpa_lta` fit with `direct_effects`.
#' @param level,vcov_type As for the coefficient tables.
#' @return One row per measurement block and effect: `occasion` (`NA` under
#'   invariant measurement), `profile` (`"shared"`, or the profile of a
#'   class-varying effect), `indicator` (with the category whose logit
#'   against the first it moves, for a categorical indicator), `covariate`,
#'   `estimate`, `standard_error`, `statistic`, `p_value`, `conf_low`,
#'   `conf_high`.
#' @noRd
.lta_direct_table <- function(fit, level, vcov_type) {
  names_all <- .lta_names(fit)
  selected <- startsWith(names_all, "direct_effect.")
  inference <- tryCatch(.lta_inference(fit, vcov_type), error = function(condition) {
    refusals <- c("latents_unsupported_inference", "latents_no_converge",
                  "latents_boundary_fit", "latents_singular_information",
                  "latents_too_few_groups")
    if (!inherits(condition, refusals)) stop(condition)
    .multilpa_notice(sprintf("No standard errors in this table: %s",
                             conditionMessage(condition)),
                     class = "latents_no_standard_errors")
    NULL
  })
  labels <- .lta_direct_labels(fit)
  stopifnot("the direct-effect labels must follow the coefficient names" =
              identical(labels$name, names_all[selected]))
  block <- labels$block
  estimate <- .lta_theta(fit)[selected]
  se <- if (is.null(inference)) rep(NA_real_, sum(selected)) else
    sqrt(pmax(diag(inference$vcov)[selected], 0))
  z <- .inference_critical(level, "one_minus")
  occasion <- rep(NA_integer_, length(block))
  by_occasion <- block != "all"
  occasion[by_occasion] <- as.integer(sub("^occasion_", "", block[by_occasion]))
  data.frame(occasion = occasion,
             profile = labels$profile, indicator = labels$indicator,
             covariate = labels$covariate,
             estimate = unname(estimate), standard_error = unname(se),
             statistic = unname(estimate / se),
             p_value = unname(2 * stats::pnorm(-abs(estimate / se))),
             conf_low = unname(estimate - z * se), conf_high = unname(estimate + z * se),
             row.names = NULL, stringsAsFactors = FALSE)
}

#' The labels of a transition fit's direct effects, in coefficient order
#'
#' Read from the carriers, in the order `.lta_extra_names()` names them
#' (ordinal and count, categorical, continuous, block by block), so an
#' indicator or covariate whose name holds a dot keeps it: splitting the
#' coefficient name on "." reported `y.1 ~ z` as indicator `y`, covariate
#' `1.z`.
#' @param fit A `multilpa_lta` fit with `direct_effects`.
#' @return One row per coefficient: `name`, `block` (`"all"` or
#'   `"occasion_t"`), `profile`, `indicator`, `covariate`.
#' @noRd
.lta_direct_labels <- function(fit) {
  extra <- fit$extra_data
  profiles <- paste0("profile_", seq_len(fit$n_profiles))
  blocks <- if (length(fit$measurement) == 1L) "all" else
    paste0("occasion_", seq_along(fit$measurement))
  carrier <- function(effects, outcome) {
    if (is.null(effects)) return(NULL)
    class <- effects$class %||% rep(NA_integer_, nrow(effects))
    data.frame(profile = ifelse(is.na(class), "shared", profiles[pmax(class, 1L)]),
               indicator = outcome, covariate = effects$covariate,
               stringsAsFactors = FALSE)
  }
  item <- extra$item_direct$effects
  one_block <- rbind(
    carrier(extra$location_direct$effects, extra$location_direct$effects$indicator),
    carrier(item, if (!is.null(item)) paste0(item$indicator, ":", item$category)),
    carrier(extra$direct$effects, extra$direct$effects$indicator))
  labels <- do.call(rbind, lapply(blocks, function(block) {
    cbind(block = rep(block, nrow(one_block)), one_block, stringsAsFactors = FALSE)
  }))
  labels$name <- paste("direct_effect", labels$block, labels$profile, labels$indicator,
                       labels$covariate, sep = ".")
  row.names(labels) <- NULL
  labels
}

#' Show expanded occasion-specific indicators under their own names
#' @param fit A `multilpa_lta` fit.
#' @param table A table with `occasion` and `indicator` columns.
#' @return `table`, the expanded columns of partial invariance named by their
#'   indicator and occasion.
#' @noRd
.lta_partial_relabel <- function(fit, table) {
  map <- fit$partial_map
  if (is.null(map) || is.null(table) || nrow(table) == 0L) return(table)
  at <- match(table$indicator, map$column)
  expanded <- !is.na(at)
  table$occasion[expanded] <- as.integer(map$occasion[at[expanded]])
  table$indicator[expanded] <- map$indicator[at[expanded]]
  table
}
